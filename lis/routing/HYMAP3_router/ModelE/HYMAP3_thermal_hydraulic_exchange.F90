!ag(22Dec2026) HYMAP3/ModelE exact hydraulic event translator.
!ag This translation never changes hydraulic variables; the caller owns
!ag river/floodplain redistribution and signed river/floodplain discharges.
!ag A signed edge means the donor is set by the *flow direction*, not
!ag by the fixed downstream graph. No energy is created by reversing flow.
module HYMAP3_thermal_hydraulic_exchange
  use, intrinsic :: iso_fortran_env, only: real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  integer, parameter :: dp=real64
  real(dp),parameter :: EPSV=2.0e-6_dp
  public :: thermal_extract_hypsometric_exchange, thermal_make_advection_edges, & !ag
       thermal_limit_donor_discharge !ag
contains
  subroutine thermal_extract_hypsometric_exchange(river_before,flood_before, &
       river_after,flood_after,riv_to_fld,status,stage_roundoff) !ag
    real(dp),intent(in)::river_before(:),flood_before(:),river_after(:),flood_after(:)
    real(dp),intent(out)::riv_to_fld(:)
    real(dp),intent(out),optional::stage_roundoff(:,:) !ag REAL32 hypsometry residual, (2,n).
    integer,intent(out)::status
    integer::n,i
    real(dp)::dr,df,scale
    status=1;riv_to_fld=0._dp
    n=size(river_before)
    if(present(stage_roundoff))then !ag
       if(any(shape(stage_roundoff)/=[2,n]))return !ag
       stage_roundoff=0._dp !ag
    endif !ag
    if(size(flood_before)/=n.or.size(river_after)/=n.or. &
       size(flood_after)/=n.or.size(riv_to_fld)/=n)return
    if(.not.all(ieee_is_finite(river_before)).or..not.all(ieee_is_finite(flood_before)).or. &
       .not.all(ieee_is_finite(river_after)).or..not.all(ieee_is_finite(flood_after)))return
    if(any(river_before<0._dp).or.any(flood_before<0._dp).or. &
       any(river_after<0._dp).or.any(flood_after<0._dp))return
    do i=1,n
       !ag Positive => river -> floodplain; negative => floodplain -> river.
       !ag HYMAP3_calc_fldstg_lev redistributes total storage, but
       !ag any other untracked mass change must fail, not be classified
       !ag as river-floodplain exchange.
       dr=river_before(i)-river_after(i)
       df=flood_after(i)-flood_before(i)
       scale=max(1._dp,river_before(i)+flood_before(i))
       if(abs(dr-df)>EPSV*scale)return
       !ag Keep the smaller compartment exact; REAL32 sum/repartition can
       !ag round the larger compartment by a few ULPs. An average transfer
       !ag wrongly deposits half of that error in the shallow river.
       if(max(river_before(i),river_after(i))<= & !ag
            max(flood_before(i),flood_after(i)))then !ag
          riv_to_fld(i)=dr !ag River transfer is exact from storage snapshots.
          if(present(stage_roundoff))stage_roundoff(2,i)=df-dr !ag
       else !ag
          riv_to_fld(i)=df !ag Floodplain transfer exact from snapshots.
          if(present(stage_roundoff))stage_roundoff(1,i)=df-dr !ag
       endif !ag
    enddo
    status=0
  end subroutine thermal_extract_hypsometric_exchange

  !ag Convert signed HyMAP river/floodplain volumes to donor/receiver
  !ag lists consumed by thermal_advance. The graph contains 1-based
  !ag indices. outlet(i)=0 means reach has downstream neighbor; nonzero
  !ag means the link reaches an external boundary. A 0 donor/receiver
  !ag means the external boundary, not a valid cell index.
  !ag In MPI, call on a GLOBAL graph with global signed discharges, never
  !ag on an incomplete local subgraph. Management/reservoir diversions
  !ag require additional named edges beyond this basic translator.
  subroutine thermal_make_advection_edges(next,outlet,q_riv,q_fld,dt, &
       donor,receiver,component,volume,status)
    integer,intent(in)::next(:),outlet(:)
    real(dp),intent(in)::q_riv(:),q_fld(:),dt
    integer,allocatable,intent(out)::donor(:),receiver(:),component(:)
    real(dp),allocatable,intent(out)::volume(:)
    integer,intent(out)::status
    integer::i,c,n,j,src,dst
    real(dp)::q
    status=1;n=size(next)
    if(n<1.or.size(outlet)/=n.or.size(q_riv)/=n.or.size(q_fld)/=n)return
    if(.not.ieee_is_finite(dt).or.dt<=0._dp)return
    if(.not.all(ieee_is_finite(q_riv)).or..not.all(ieee_is_finite(q_fld)))return
    !ag Outlet downstream IDs may be a missing-data sentinel. Only
    !ag interior links need a valid downstream reach identifier.
    do i=1,n !ag
       if(outlet(i)==0)then !ag
          if(next(i)<1.or.next(i)>n.or.next(i)==i)return !ag
       endif !ag
    enddo !ag
    allocate(donor(2*n),receiver(2*n),component(2*n),volume(2*n))
    j=0
    do i=1,n
       do c=1,2
          q=q_riv(i)
          if(c==2)q=q_fld(i)
          if(q==0._dp)cycle
          if(outlet(i)==0)then
             if(next(i)<1.or.next(i)>n.or.next(i)==i)return
             dst=next(i)
          else
             dst=0
          endif
          src=i
          if(q<0._dp)then
             src=dst;dst=i
          endif
          j=j+1
          donor(j)=src;receiver(j)=dst;component(j)=c
          volume(j)=abs(q)*dt
       enddo
    enddo
    donor=donor(:j);receiver=receiver(:j);component=component(:j);volume=volume(:j)
    status=0
  end subroutine thermal_make_advection_edges
  !ag A *single* native reach may be the donor to several negative-flow
  !ag upstream tributaries. The per-edge local-inertia limit alone allows
  !ag their SUM to overdraw that reach. Limit the aggregate donor volume
  !ag before native inflows/storage are computed; conserve both sides of
  !ag every link by modifying the signed link discharge itself.
  !ag The synchronous hydraulic step uses storage at its beginning;
  !ag runoff is added only AFTER network routing. No donor may spend
  !ag runoff or neighboring inflow before that storage update.
  subroutine thermal_limit_donor_discharge(dt,storage,next,outlet, & !ag
       river_q,flood_q,nlimited,removed_m3,status,why) !ag
    use, intrinsic :: iso_fortran_env, only: real32 !ag
    real(dp),intent(in)::dt,storage(:,:) !ag Storage (2,n) after stage [m3].
    integer,intent(in)::next(:),outlet(:) !ag Downstream local index, outlet flag.
    real(real32),intent(inout)::river_q(:),flood_q(:) !ag Signed native m3/s.
    integer,intent(out)::nlimited,status !ag
    real(dp),intent(out)::removed_m3 !ag Total trimmed link volumes [m3].
    character(*),intent(out)::why !ag
    integer,allocatable::donor(:) !ag One edge per source reach.
    real(dp),allocatable::outgoing(:) !ag Combined outgoing m3 per donor.
    real(dp)::original_q,limited_q,ratio,limit_m3,new_q !ag
    integer::c,n,i,d !ag
    status=1;nlimited=0;removed_m3=0._dp;why='invalid donor-limiter input' !ag
    n=size(next) !ag
    if(any(shape(storage)/=[2,n]))return !ag
    if(size(outlet)/=n.or.size(river_q)/=n.or.size(flood_q)/=n)return !ag
    if(.not.ieee_is_finite(dt).or.dt<=0._dp)return !ag
    if(.not.all(ieee_is_finite(storage)).or.any(storage<0._dp))return !ag
    if(.not.all(ieee_is_finite(river_q)).or. & !ag
         .not.all(ieee_is_finite(flood_q)))return !ag
    allocate(donor(n),outgoing(n)) !ag
    do c=1,2 !ag
       donor=0;outgoing=0._dp !ag
       do i=1,n !ag
          original_q=real(river_q(i),dp) !ag
          if(c==2)original_q=real(flood_q(i),dp) !ag
          if(original_q==0._dp)cycle !ag
          if(outlet(i)==0)then !ag
             if(next(i)<1.or.next(i)>n.or.next(i)==i)then !ag
                why='donor limiter found an invalid downstream reach';return !ag
             endif !ag
             d=i !ag Positive river flow: reach i is donor.
             if(original_q<0._dp)d=next(i) !ag Reverse flow: downstream donor.
          else !ag
             d=i !ag Normal outlet discharge consumes local water.
             if(original_q<0._dp)d=0 !ag Reverse outlet flow enters domain.
          endif !ag
          donor(i)=d !ag
          if(d>0)outgoing(d)=outgoing(d)+abs(original_q)*dt !ag
       enddo !ag
       do d=1,n !ag
          if(outgoing(d)<=storage(c,d))cycle !ag
          if(outgoing(d)<=0._dp)cycle !ag
          ratio=max(0._dp,storage(c,d)/outgoing(d)) !ag
          limit_m3=0._dp !ag
          do i=1,n !ag
             if(donor(i)/=d)cycle !ag
             original_q=real(river_q(i),dp) !ag
             if(c==2)original_q=real(flood_q(i),dp) !ag
             limited_q=original_q*ratio !ag
             !ag Round the capped discharge toward zero when REAL32
             !ag nearest rounding would slightly exceed its REAL64 budget.
             new_q=real(real(limited_q,real32),dp) !ag
             if(abs(new_q)>abs(limited_q))then !ag
                if(new_q>0._dp)then !ag
                   new_q=real(nearest(real(new_q,real32),-1._real32),dp) !ag
                else if(new_q<0._dp)then !ag
                   new_q=real(nearest(real(new_q,real32),1._real32),dp) !ag
                endif !ag
             endif !ag
             if(c==1)river_q(i)=real(new_q,real32) !ag
             if(c==2)flood_q(i)=real(new_q,real32) !ag
             limit_m3=limit_m3+abs(new_q)*dt !ag
          enddo !ag
          !ag Accumulated REAL32 truncation may still be a few ULPs
          !ag different; reject any excess above a bounded float allowance.
          if(limit_m3>storage(c,d)+ & !ag
               4._dp*real(epsilon(1._real32),dp)* & !ag
               max(1._dp,storage(c,d)))then !ag
             why='donor-limited outgoing volume exceeds available water';return !ag
          endif !ag
          removed_m3=removed_m3+outgoing(d)-limit_m3 !ag
          nlimited=nlimited+1 !ag
       enddo !ag
    enddo !ag
    status=0;why='ok' !ag
  end subroutine thermal_limit_donor_discharge !ag

end module HYMAP3_thermal_hydraulic_exchange
