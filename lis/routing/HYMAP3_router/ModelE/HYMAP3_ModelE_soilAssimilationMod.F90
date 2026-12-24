!ag(23Dec2026) Conservative, capacity-limited Noah-MP upper-soil infiltration
!ag of physically debited HyMAP floodplain liquid, and bed/soil heat exchange.
module HYMAP3_ModelE_soilAssimilationMod !ag
  use, intrinsic :: iso_fortran_env, only: real64 !ag
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite !ag
  implicit none !ag
  private !ag
  public :: HYMAP3_ModelE_soil_capacity,HYMAP3_ModelE_soil_accept !ag
  real(real64), parameter :: cwat=4.188e6_real64,cice=1.942e6_real64, & !ag
       cair=1005._real64,rho=1000._real64,cp=4185._real64,tzero=273.15_real64 !ag
contains !ag
  pure real(real64) function HYMAP3_ModelE_soil_capacity( & !ag
       dz,smc,sh2o,porosity,csoil) result(cap) !ag
    real(real64),intent(in)::dz,smc,sh2o,porosity,csoil !ag
    cap=dz*(sh2o*cwat+(1._real64-porosity)*csoil+ & !ag
         (porosity-smc)*cair+(smc-sh2o)*cice) !ag
  end function HYMAP3_ModelE_soil_capacity !ag

  !ag All heat terms use sensible energy relative to 273.15K. The water
  !ag transfer is restricted to ice-free soil to avoid bypassing latent heat.
  !ag This method updates Noah soil state only after both models have stepped.
  subroutine HYMAP3_ModelE_soil_accept(dz,porosity,csoil, & !ag
       soil_water,soil_liquid,soil_temperature_k, & !ag
       returned_depth_m,returned_heat_jm2,bed_to_soil_jm2, & !ag
       status,why) !ag
    real(real64),intent(in)::dz,porosity,csoil,returned_depth_m, & !ag
         returned_heat_jm2,bed_to_soil_jm2 !ag
    real(real64),intent(inout)::soil_water,soil_liquid,soil_temperature_k !ag
    integer,intent(out)::status !ag
    character(*),intent(out)::why !ag
    real(real64)::cb,ca,available,h0,h1,tnew,newwater,newliquid,lim !ag
    status=1;why='Nonphysical soil state or ModelE exchange' !ag
    if(.not.ieee_is_finite(dz).or..not.ieee_is_finite(porosity).or. & !ag
         .not.ieee_is_finite(csoil).or..not.ieee_is_finite(soil_water).or. & !ag
         .not.ieee_is_finite(soil_liquid).or. & !ag
         .not.ieee_is_finite(soil_temperature_k).or. & !ag
         .not.ieee_is_finite(returned_depth_m).or. & !ag
         .not.ieee_is_finite(returned_heat_jm2).or. & !ag
         .not.ieee_is_finite(bed_to_soil_jm2))return !ag
    if(dz<=0._real64.or.csoil<=0._real64.or.porosity<=0._real64.or. & !ag
         porosity>=1._real64.or.soil_water<0._real64.or. & !ag
         soil_water>porosity+1.e-6_real64.or.soil_liquid<0._real64.or. & !ag
         soil_liquid>soil_water+1.e-6_real64.or. & !ag
         soil_temperature_k<180._real64.or.soil_temperature_k>370._real64.or. & !ag
         returned_depth_m<0._real64.or.returned_heat_jm2<0._real64)return !ag
    available=max(0._real64,(porosity-soil_water)*dz) !ag
    lim=2.e-7_real64*max(1._real64,available,returned_depth_m) !ag
    if(returned_depth_m>available+lim)then !ag
       why='ModelE flood withdrawal exceeds Noah available pore volume';return !ag
    endif !ag
    if(returned_depth_m<=0._real64.and.returned_heat_jm2/=0._real64)then !ag
       why='ModelE returned heat has no returned liquid water';return !ag
    endif !ag
    if(returned_depth_m>0._real64)then !ag
       if(soil_temperature_k<tzero)then !ag
          why='Frozen Noah soil may not accept unmodeled liquid infiltration';return !ag
       endif !ag
       if(returned_heat_jm2>rho*cp*45._real64*returned_depth_m+lim)then !ag
          why='Returned ModelE liquid enthalpy outside 0..45 C';return !ag
       endif !ag
    endif !ag
    cb=HYMAP3_ModelE_soil_capacity(dz,soil_water,soil_liquid,porosity,csoil) !ag
    newwater=soil_water+returned_depth_m/dz !ag
    newliquid=soil_liquid+returned_depth_m/dz !ag
    ca=HYMAP3_ModelE_soil_capacity(dz,newwater,newliquid,porosity,csoil) !ag
    if(min(cb,ca)<=0._real64)return !ag
    h0=(soil_temperature_k-tzero)*cb !ag
    h1=h0+returned_heat_jm2+bed_to_soil_jm2 !ag
    tnew=tzero+h1/ca !ag
    if(.not.ieee_is_finite(tnew))then !ag
       why='Nonfinite coupled soil final temperature';return !ag
    endif !ag
    !ag Do not silently cross a freezing phase transition that Noah has
    !ag not resolved. This is a deliberate fail-closed coupling guard.
    if(tnew<tzero.and.returned_depth_m>0._real64)then !ag
       why='Infiltration would freeze; Noah latent heat interface required';return !ag
    endif !ag
    if(tnew<180._real64.or.tnew>370._real64)then !ag
       why='Coupled Noah soil temperature outside physical guard';return !ag
    endif !ag
    soil_water=newwater;soil_liquid=newliquid;soil_temperature_k=tnew !ag
    status=0;why='ok' !ag
  end subroutine HYMAP3_ModelE_soil_accept !ag
end module HYMAP3_ModelE_soilAssimilationMod !ag
