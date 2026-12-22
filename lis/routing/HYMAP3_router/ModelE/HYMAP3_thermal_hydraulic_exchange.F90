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
  public :: thermal_extract_hypsometric_exchange, thermal_make_advection_edges
contains
  subroutine thermal_extract_hypsometric_exchange(river_before,flood_before, &
       river_after,flood_after,riv_to_fld,status)
    real(dp),intent(in)::river_before(:),flood_before(:),river_after(:),flood_after(:)
    real(dp),intent(out)::riv_to_fld(:)
    integer,intent(out)::status
    integer::n,i
    real(dp)::dr,df,scale
    status=1;riv_to_fld=0._dp
    n=size(river_before)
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
       riv_to_fld(i)=0.5_dp*(dr+df)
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
    if(any(next<0).or.any(next>n))return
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
end module HYMAP3_thermal_hydraulic_exchange
