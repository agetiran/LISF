!ag(23Dec2026) Conservative, unit-explicit water/enthalpy coupling kernels.
!ag Internal energy reference: liquid water at 0 C = 0 J; solid ice at
!ag 0 C has specific enthalpy -LF. This module DOES NOT create heat from
!ag air temperature or infer a drainage temperature when none is supplied.
module HYMAP3_ModelE_couplingLedgerMod !ag
  use, intrinsic :: iso_fortran_env, only: real64 !ag
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite !ag
  implicit none !ag
  private !ag
  integer, parameter :: dp=real64 !ag
  real(dp), parameter, public :: MDE_RHO=1000._dp, MDE_CP=4185._dp, & !ag
       MDE_LF=334000._dp !ag
  public :: HYMAP3_ModelE_runoff_volheat, HYMAP3_ModelE_split_runoff_reservoir !ag
  public :: HYMAP3_ModelE_pair_transfer, HYMAP3_ModelE_partition_runoff !ag
contains !ag
  !ag Translate distinct Noah-MP runoff mass fluxes and *provided*
  !ag source temperatures into water volumes and enthalpies for one LIS step.
  !ag q(1,:)=Qs and q(2,:)=Qsb in kg m-2 s-1; temperature in K.
  !ag Use HYMAP_grid_area (m2) to convert both contributions consistently.
  !ag Frozen source water is NOT accepted as pure liquid without an ice flux.
  subroutine HYMAP3_ModelE_runoff_volheat(q_kgm2s,temperature_k,local_area_m2, & !ag
       dt_s,input_volume_m3,input_heat_j,status,why) !ag
    real(dp),intent(in)::q_kgm2s(:,:),temperature_k(:,:),local_area_m2(:),dt_s !ag
    real(dp),intent(out)::input_volume_m3(:,:),input_heat_j(:,:) !ag
    integer,intent(out)::status !ag
    character(*),intent(out)::why !ag
    integer::n,i,c !ag
    status=1;why='invalid ModelE Qs/Qsb dimensions';input_volume_m3=0._dp;input_heat_j=0._dp !ag
    n=size(local_area_m2) !ag
    if(n==0.or.any(shape(q_kgm2s)/=[2,n]).or.any(shape(temperature_k)/=[2,n]))return !ag
    if(any(shape(input_volume_m3)/=[2,n]).or.any(shape(input_heat_j)/=[2,n]))return !ag
    why='invalid Noah-MP Qs/Qsb flux or source temperature' !ag
    if(.not.ieee_is_finite(dt_s).or.dt_s<=0._dp)return !ag
    if(.not.all(ieee_is_finite(q_kgm2s)).or. & !ag
         .not.all(ieee_is_finite(local_area_m2)))return !ag
    if(any(q_kgm2s<0._dp).or.any(local_area_m2<=0._dp))return !ag
    do i=1,n !ag
       do c=1,2 !ag
          if(q_kgm2s(c,i)==0._dp)cycle !ag
          if(.not.ieee_is_finite(temperature_k(c,i)).or. & !ag
               temperature_k(c,i)<273.15_dp.or.temperature_k(c,i)>373.15_dp)then !ag
             why='liquid runoff cannot use subfreezing or boiling source temperature';return !ag
          endif !ag
       enddo !ag
    enddo !ag
    do i=1,n !ag
       do c=1,2 !ag
          if(q_kgm2s(c,i)<=0._dp)cycle !ag
          input_volume_m3(c,i)=q_kgm2s(c,i)*local_area_m2(i)*dt_s/MDE_RHO !ag
          input_heat_j(c,i)=MDE_RHO*MDE_CP*input_volume_m3(c,i)* & !ag
               (temperature_k(c,i)-273.15_dp) !ag
       enddo !ag
    enddo !ag
    if(.not.all(ieee_is_finite(input_volume_m3)).or. & !ag
         .not.all(ieee_is_finite(input_heat_j)))then !ag
       input_volume_m3=0._dp;input_heat_j=0._dp !ag
       why='runoff water/enthalpy conversion overflow';return !ag
    endif !ag
    status=0;why='ok' !ag
  end subroutine HYMAP3_ModelE_runoff_volheat !ag

  !ag Reconcile enthalpy with the EXACT Qs and Qsb reservoir water volumes
  !ag and releases already calculated by HYMAP3_linear_reservoir_lis.
  !ag This does not replace or re-evaluate the hydraulic reservoir equations.
  !ag Dimensions (2,n), Qs and Qsb independently. Simultaneous mixing occurs
  !ag after input and BEFORE the actual hydraulic release, as in HyMAP.
  !ag State changes only if every reach passes the audit; rollback on error.
  subroutine HYMAP3_ModelE_split_runoff_reservoir(old_volume_m3,old_heat_j, & !ag
       input_volume_m3,input_heat_j,release_volume_m3,new_volume_m3, & !ag
       new_heat_j,release_heat_j,status,why) !ag
    real(dp),intent(in)::old_volume_m3(:,:),old_heat_j(:,:), & !ag
         input_volume_m3(:,:),input_heat_j(:,:), & !ag
         release_volume_m3(:,:),new_volume_m3(:,:) !ag
    real(dp),intent(out)::new_heat_j(:,:),release_heat_j(:,:) !ag
    integer,intent(out)::status !ag
    character(*),intent(out)::why !ag
    real(dp)::available,frac,tol !ag
    integer::i,c,n !ag
    status=1;why='invalid Qs/Qsb reservoir array dimensions' !ag
    new_heat_j=0._dp;release_heat_j=0._dp !ag
    n=size(old_volume_m3,2) !ag
    if(any(shape(old_volume_m3)/=[2,n]).or.n<1)return !ag
    if(any(shape(old_heat_j)/=[2,n]).or.any(shape(input_volume_m3)/=[2,n]).or. & !ag
         any(shape(input_heat_j)/=[2,n]).or. & !ag
         any(shape(release_volume_m3)/=[2,n]).or. & !ag
         any(shape(new_volume_m3)/=[2,n]))return !ag
    if(any(shape(new_heat_j)/=[2,n]).or.any(shape(release_heat_j)/=[2,n]))return !ag
    why='nonfinite or negative Qs/Qsb water or enthalpy' !ag
    if(.not.all(ieee_is_finite(old_volume_m3)).or. & !ag
         .not.all(ieee_is_finite(old_heat_j)).or. & !ag
         .not.all(ieee_is_finite(input_volume_m3)).or. & !ag
         .not.all(ieee_is_finite(input_heat_j)).or. & !ag
         .not.all(ieee_is_finite(release_volume_m3)).or. & !ag
         .not.all(ieee_is_finite(new_volume_m3)))return !ag
    if(any(old_volume_m3<0._dp).or.any(input_volume_m3<0._dp).or. & !ag
         any(release_volume_m3<0._dp).or.any(new_volume_m3<0._dp))return !ag
    if(any(old_heat_j<0._dp).or.any(input_heat_j<0._dp))return !ag
    do i=1,n !ag
       do c=1,2 !ag
          available=old_volume_m3(c,i)+input_volume_m3(c,i) !ag
          if(old_volume_m3(c,i)==0._dp.and.old_heat_j(c,i)/=0._dp)then !ag
             why='Qs/Qsb reservoir contains heat without stored water';return !ag
          endif !ag
          if(input_volume_m3(c,i)==0._dp.and.input_heat_j(c,i)/=0._dp)then !ag
             why='Qs/Qsb input contains heat without runoff water';return !ag
          endif !ag
          tol=3.e-6_dp*max(1._dp,available) !ag REAL32 HyMAP storage tolerance
          if(abs(available-release_volume_m3(c,i)-new_volume_m3(c,i))>tol)then !ag
             why='hydraulic Qs/Qsb reservoir water budget not closed';return !ag
          endif !ag
          if(release_volume_m3(c,i)>available+tol)then !ag
             why='Qs/Qsb release exceeds available reservoir water';return !ag
          endif !ag
          if(available<=0._dp)then !ag
             if(old_heat_j(c,i)+input_heat_j(c,i)>0._dp)then !ag
                why='Q reservoir has heat but no water';return !ag
             endif !ag
             cycle !ag
          endif !ag
          if(old_heat_j(c,i)+input_heat_j(c,i)> & !ag
               MDE_RHO*MDE_CP*100._dp*available)then !ag
             why='unphysical Qs/Qsb source enthalpy';return !ag
          endif !ag
          if(new_volume_m3(c,i)==0._dp)then !ag
             frac=1._dp !ag Prevent residual heat in numerically emptied reservoir.
          else !ag
             frac=max(0._dp,min(1._dp,release_volume_m3(c,i)/available)) !ag
          endif !ag
          release_heat_j(c,i)=frac*(old_heat_j(c,i)+input_heat_j(c,i)) !ag
          new_heat_j(c,i)=(old_heat_j(c,i)+input_heat_j(c,i))-release_heat_j(c,i) !ag
       enddo !ag
    enddo !ag
    status=0;why='ok' !ag
  end subroutine HYMAP3_ModelE_split_runoff_reservoir !ag

  !ag Assign separate heat contributions ONLY when observed runoff volumes
  !ag are routed to liquid river/floodplain recipient volumes. Fraction to
  !ag floodplain is hydraulic-model-derived and supplied by caller.
  subroutine HYMAP3_ModelE_partition_runoff(release_volume_m3,release_heat_j, & !ag
       flood_fraction,recipient_volume_m3,recipient_heat_j,status,why) !ag
    real(dp),intent(in)::release_volume_m3(:,:),release_heat_j(:,:),flood_fraction(:) !ag
    real(dp),intent(out)::recipient_volume_m3(:,:),recipient_heat_j(:,:) !ag
    integer,intent(out)::status !ag
    character(*),intent(out)::why !ag
    integer::n,i !ag
    real(dp)::vf,hf !ag
    status=1;why='invalid Qs/Qsb partition dimensions' !ag
    n=size(flood_fraction);recipient_volume_m3=0._dp;recipient_heat_j=0._dp !ag
    if(any(shape(release_volume_m3)/=[2,n]).or. & !ag
         any(shape(release_heat_j)/=[2,n]).or. & !ag
         any(shape(recipient_volume_m3)/=[2,n]).or. & !ag
         any(shape(recipient_heat_j)/=[2,n]))return !ag
    if(.not.all(ieee_is_finite(flood_fraction)).or. & !ag
         .not.all(ieee_is_finite(release_volume_m3)).or. & !ag
         .not.all(ieee_is_finite(release_heat_j)))return !ag
    if(any(flood_fraction<0._dp).or.any(flood_fraction>1._dp).or. & !ag
         any(release_volume_m3<0._dp).or.any(release_heat_j<0._dp))return !ag
    do i=1,n !ag
       vf=sum(release_volume_m3(:,i));hf=sum(release_heat_j(:,i)) !ag
       recipient_volume_m3(2,i)=vf*flood_fraction(i) !ag
       recipient_volume_m3(1,i)=vf-recipient_volume_m3(2,i) !ag
       recipient_heat_j(2,i)=hf*flood_fraction(i) !ag
       recipient_heat_j(1,i)=hf-recipient_heat_j(2,i) !ag
    enddo !ag
    status=0;why='ok' !ag
  end subroutine HYMAP3_ModelE_partition_runoff !ag

  !ag Equal-and-opposite transfer of liquid water and its sensible enthalpy
  !ag between a river/floodplain reservoir and an explicitly represented
  !ag Noah-MP receiving reservoir. transfer>0 means from A to B.
  !ag This must NOT be disguised as atmospheric precipitation.
  subroutine HYMAP3_ModelE_pair_transfer(vol_a,heat_a,vol_b,heat_b, & !ag
       transfer_m3,temperature_source_k,status,why) !ag
    real(dp),intent(inout)::vol_a,heat_a,vol_b,heat_b !ag
    real(dp),intent(in)::transfer_m3,temperature_source_k !ag
    integer,intent(out)::status !ag
    character(*),intent(out)::why !ag
    real(dp)::va,ha,vb,hb,v,htransfer,available,src_heat !ag
    status=1;why='invalid ModelE two-way water/energy transfer' !ag
    if(.not.ieee_is_finite(vol_a).or..not.ieee_is_finite(heat_a).or. & !ag
         .not.ieee_is_finite(vol_b).or..not.ieee_is_finite(heat_b).or. & !ag
         .not.ieee_is_finite(transfer_m3).or..not.ieee_is_finite(temperature_source_k))return !ag
    if(min(vol_a,vol_b,heat_a,heat_b)<0._dp)return !ag
    va=vol_a;ha=heat_a;vb=vol_b;hb=heat_b;v=abs(transfer_m3) !ag
    if(v==0._dp)then !ag
       status=0;why='ok';return !ag
    endif !ag
    if(transfer_m3>0._dp)then !ag
       available=va;src_heat=ha !ag
    else !ag
       available=vb;src_heat=hb !ag
    endif !ag
    if(v>available+1.e-12_dp*max(1._dp,available))then !ag
       why='two-way transfer exceeds donor storage';return !ag
    endif !ag
    if(available<=0._dp)return !ag
    !ag temperature_source_k is diagnostic input checked against the donor
    !ag mixing temperature. It must not override the donor's enthalpy.
    if(temperature_source_k<273.15_dp.or.temperature_source_k>373.15_dp)then !ag
       why='two-way liquid transfer requires a liquid source temperature';return !ag
    endif !ag
    if(abs(temperature_source_k-(273.15_dp+src_heat/(MDE_RHO*MDE_CP*available)))>1.e-4_dp)then !ag
       why='two-way transfer donor temperature/enthalpy mismatch';return !ag
    endif !ag
    htransfer=v/available*src_heat !ag
    if(transfer_m3>0._dp)then !ag
       va=va-v;ha=ha-htransfer;vb=vb+v;hb=hb+htransfer !ag
    else !ag
       vb=vb-v;hb=hb-htransfer;va=va+v;ha=ha+htransfer !ag
    endif !ag
    if(va< -1.e-12_dp.or.vb< -1.e-12_dp.or.ha< -1.e-4_dp.or.hb< -1.e-4_dp)then !ag
       why='two-way transfer produced a negative physical state';return !ag
    endif !ag
    vol_a=max(0._dp,va);heat_a=max(0._dp,ha) !ag
    vol_b=max(0._dp,vb);heat_b=max(0._dp,hb) !ag
    status=0;why='ok' !ag
  end subroutine HYMAP3_ModelE_pair_transfer !ag
end module HYMAP3_ModelE_couplingLedgerMod !ag
