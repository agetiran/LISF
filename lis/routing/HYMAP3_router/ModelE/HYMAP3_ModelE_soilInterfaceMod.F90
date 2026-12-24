!ag(23Dec2026) Finite-capacity, equal-and-opposite thermal coupling
!ag between ModelE river/floodplain bed and the Noah-MP upper soil layer.
module HYMAP3_ModelE_soilInterfaceMod !ag
 use, intrinsic :: iso_fortran_env, only: real64 !ag
 use, intrinsic :: ieee_arithmetic, only: ieee_is_finite !ag
 use HYMAP3_ModelE_bedSoilExchangeMod, only: HYMAP3_ModelE_bed_soil_implicit !ag
 implicit none !ag
 private !ag
 public :: HYMAP3_ModelE_exchange_bed_soil !ag
contains !ag
 subroutine HYMAP3_ModelE_exchange_bed_soil(dt,conductance_area, & !ag
      cell_area,river_wet_area,flood_wet_area,soil_temp_k, & !ag
      soil_capacity_area,bed_heat,bed_capacity, & !ag
      soil_heat_delta_area, status,why) !ag
  real(real64),intent(in)::dt,conductance_area,cell_area(:), & !ag
       river_wet_area(:),flood_wet_area(:), & !ag
       soil_temp_k(:),soil_capacity_area(:) !ag
  real(real64),intent(inout)::bed_heat(:,:),bed_capacity(:,:) !ag
  real(real64),intent(out)::soil_heat_delta_area(:) !ag
  integer,intent(out)::status !ag
  character(*),intent(out)::why !ag
  integer::n,i,c,rc !ag
  real(real64)::soil_c,soil_h,initial_h,q,area_contact !ag
  status=1;why='bed/soil interface shape error';soil_heat_delta_area=0._real64 !ag
  n=size(cell_area) !ag
  if(any([size(river_wet_area),size(flood_wet_area),size(soil_temp_k), & !ag
       size(soil_capacity_area),size(soil_heat_delta_area)]/=n).or. & !ag
       any(shape(bed_heat)/=[2,n]).or.any(shape(bed_capacity)/=[2,n]))return !ag
  why='bed/soil interface nonphysical data' !ag
  if(.not.ieee_is_finite(dt).or..not.ieee_is_finite(conductance_area))return !ag
  if(dt<=0._real64.or.conductance_area<0._real64)return !ag
  if(.not.all(ieee_is_finite(cell_area)).or. & !ag
       .not.all(ieee_is_finite(river_wet_area)).or. & !ag
       .not.all(ieee_is_finite(flood_wet_area)).or. & !ag
       .not.all(ieee_is_finite(soil_temp_k)).or. & !ag
       .not.all(ieee_is_finite(soil_capacity_area)).or. & !ag
       .not.all(ieee_is_finite(bed_heat)).or. & !ag
       .not.all(ieee_is_finite(bed_capacity)))return !ag
  if(any(cell_area<=0._real64).or.any(river_wet_area<0._real64).or. & !ag
       any(flood_wet_area<0._real64).or.any(soil_capacity_area<=0._real64).or. & !ag
       any(bed_capacity<0._real64).or. & !ag
       any(soil_temp_k<180._real64).or.any(soil_temp_k>370._real64))return !ag
  if(conductance_area==0._real64)then !ag
     status=0;why='ok';return !ag
  endif !ag
  do i=1,n !ag
     soil_c=soil_capacity_area(i)*cell_area(i) !ag
     soil_h=(soil_temp_k(i)-273.15_real64)*soil_c !ag
     initial_h=soil_h !ag
     do c=1,2 !ag
        if(c==1)then !ag
           area_contact=min(cell_area(i),river_wet_area(i)) !ag
        else !ag
           area_contact=min(max(0._real64,cell_area(i)- & !ag
                min(cell_area(i),river_wet_area(i))),flood_wet_area(i)) !ag
        endif !ag
        if(area_contact<=0._real64.or.bed_capacity(c,i)<=0._real64)cycle !ag
        call HYMAP3_ModelE_bed_soil_implicit(bed_heat(c,i), & !ag
             bed_capacity(c,i),soil_h,soil_c, & !ag
             conductance_area*area_contact,dt,q,rc,why) !ag
        if(rc/=0)return !ag
     enddo !ag
     soil_heat_delta_area(i)=(soil_h-initial_h)/cell_area(i) !ag
  enddo !ag
  status=0;why='ok' !ag
 end subroutine HYMAP3_ModelE_exchange_bed_soil !ag
end module HYMAP3_ModelE_soilInterfaceMod !ag
