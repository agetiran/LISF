!ag(23Dec2026) ModelE -> Noah-MP two-way surface-water withdrawal.
!ag This is a non-atmospheric liquid-water transfer, not a precipitation flux.
module HYMAP3_ModelE_returnExchangeMod !ag
  use, intrinsic :: iso_fortran_env, only: real64,real32 !ag
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite !ag
  implicit none !ag
  private !ag
  real(real64),parameter :: dpRho=1000._real64,dpCp=4185._real64 !ag
  public :: HYMAP3_ModelE_withdraw_floodwater !ag
contains !ag
  !ag Floodplain-only seepage. Units: conductivity m s-1, wet area m2,
  !ag hydraulic storage m3, water enthalpy J relative to liquid water at 0 C.
  !ag The actual REAL32 hydraulic withdrawal is used in the heat transfer.
  !ag The receiver gets depth and enthalpy per LOCAL HyMAP grid area.
  subroutine HYMAP3_ModelE_withdraw_floodwater(dt,conductivity,area_cell, & !ag
       area_wetted,fldsto,layer_volume,layer_heat,return_depth,return_heat, & !ag
       status,why,available_depth) !ag
    real(real64),intent(in)::dt,conductivity,area_cell(:),area_wetted(:) !ag
    real(real64),intent(in),optional::available_depth(:) !ag
    real(real32),intent(inout)::fldsto(:) !ag
    real(real64),intent(inout)::layer_volume(:,:),layer_heat(:,:) !ag
    real(real64),intent(out)::return_depth(:),return_heat(:) !ag
    integer,intent(out)::status !ag
    character(*),intent(out)::why !ag
    integer::i,n !ag
    real(real64)::v0,vthermal,vrequested,vnew,removed,fac,h0,hremoved !ag
    status=1;why='ModelE two-way surface-water transfer invalid dimensions' !ag
    n=size(fldsto);return_depth=0._real64;return_heat=0._real64 !ag
    if(size(area_cell)/=n.or.size(area_wetted)/=n.or. & !ag
         size(return_depth)/=n.or.size(return_heat)/=n.or. & !ag
         any(shape(layer_volume)/=[2,n]).or.any(shape(layer_heat)/=[2,n]))return !ag
    if(present(available_depth))then !ag
       if(size(available_depth)/=n)return !ag
       if(.not.all(ieee_is_finite(available_depth)))return !ag
       if(any(available_depth<0._real64))return !ag
    endif !ag
    why='ModelE two-way transfer invalid physical inputs' !ag
    if(.not.ieee_is_finite(dt).or..not.ieee_is_finite(conductivity))return !ag
    if(dt<=0._real64.or.conductivity<0._real64)return !ag
    if(.not.all(ieee_is_finite(area_cell)).or. & !ag
         .not.all(ieee_is_finite(area_wetted)).or. & !ag
         .not.all(ieee_is_finite(fldsto)).or. & !ag
         .not.all(ieee_is_finite(layer_volume)).or. & !ag
         .not.all(ieee_is_finite(layer_heat)))return !ag
    if(any(area_cell<=0._real64).or.any(area_wetted<0._real64).or. & !ag
         any(fldsto<0._real32).or.any(layer_volume<0._real64).or. & !ag
         any(layer_heat<0._real64))return !ag
    !ag Validate all donors before modifying anything, keeping failure atomic.
    do i=1,n !ag
       v0=real(fldsto(i),real64);vthermal=sum(layer_volume(:,i)) !ag
       if(abs(v0-vthermal)>3.e-6_real64*max(1._real64,v0))then !ag
          write(why,'(a,i0)') 'ModelE flood hydraulic/thermal storage differs at reach ',i !ag
          return !ag
       endif !ag
       if(vthermal<=0._real64.and.sum(layer_heat(:,i))/=0._real64)then !ag
          why='ModelE flood heat without liquid water';return !ag
       endif !ag
       if(vthermal>0._real64)then !ag
          if(sum(layer_heat(:,i))>45._real64*dpRho*dpCp*vthermal)then !ag
             why='ModelE flood liquid enthalpy exceeds 45 C';return !ag
          endif !ag
       endif !ag
    enddo !ag
    do i=1,n !ag
       v0=real(fldsto(i),real64);vthermal=sum(layer_volume(:,i)) !ag
       if(v0<=0._real64.or.vthermal<=0._real64.or. & !ag
            area_wetted(i)<=0._real64.or.conductivity==0._real64)cycle !ag
       vrequested=min(v0,conductivity*min(area_wetted(i),area_cell(i))*dt) !ag
       if(present(available_depth)) & !ag
            vrequested=min(vrequested,available_depth(i)*area_cell(i)) !ag
       if(.not.ieee_is_finite(vrequested))then !ag
          why='ModelE seepage flux overflow';status=2;return !ag
       endif !ag
       vnew=real(max(0._real32,real(max(0._real64,v0-vrequested),real32)),real64) !ag
       removed=max(0._real64,v0-vnew) !ag
       if(removed<=0._real64)cycle !ag
       fac=min(1._real64,removed/vthermal) !ag
       h0=sum(layer_heat(:,i)) !ag
       hremoved=fac*h0 !ag
       layer_volume(:,i)=layer_volume(:,i)*(1._real64-fac) !ag
       layer_heat(:,i)=layer_heat(:,i)*(1._real64-fac) !ag
       !ag Reconcile the thermo volume to the actual REAL32 hydraulic residual.
       if(vnew>0._real64.and.sum(layer_volume(:,i))>0._real64)then !ag
          fac=vnew/sum(layer_volume(:,i)) !ag
          layer_volume(:,i)=layer_volume(:,i)*fac !ag
          !ag Leave the mixed temperature unchanged under rounding reconciliation.
          layer_heat(:,i)=layer_heat(:,i)*fac !ag
       else !ag
          layer_volume(:,i)=0._real64;layer_heat(:,i)=0._real64 !ag
       endif !ag
       fldsto(i)=real(vnew,real32) !ag
       return_depth(i)=removed/area_cell(i) !ag
       !ag For strict two-sided conservation this includes rounding revaluation.
       return_heat(i)=(h0-sum(layer_heat(:,i)))/area_cell(i) !ag
    enddo !ag
    status=0;why='ok' !ag
  end subroutine HYMAP3_ModelE_withdraw_floodwater !ag
end module HYMAP3_ModelE_returnExchangeMod !ag
