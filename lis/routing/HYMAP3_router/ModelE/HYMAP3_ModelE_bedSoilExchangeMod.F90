!ag(23Dec2026) Equal-and-opposite, implicit heat exchange between HyMAP
!ag river/floodplain bed and an explicit Noah-MP soil thermal reservoir.
!ag The caller supplies Noah-MP's state-dependent soil heat capacity and
!ag conductance. This module does not invent a soil temperature or 8C source.
module HYMAP3_ModelE_bedSoilExchangeMod !ag
  use, intrinsic :: iso_fortran_env, only: real64 !ag
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite !ag
  implicit none !ag
  private !ag
  public :: HYMAP3_ModelE_bed_soil_implicit !ag
contains !ag
  !ag Heat reference for both bed and soil: sensible heat relative to 0C.
  !ag G (W K-1) is interface conductance already multiplied by physical area.
  !ag One implicit Euler step guarantees the temperature difference contracts,
  !ag even for very large timestep/very thin thermally active sediment.
  subroutine HYMAP3_ModelE_bed_soil_implicit(bed_heat_j,bed_capacity_jk, & !ag
       soil_heat_j,soil_capacity_jk,conductance_wk,dt_s,heat_to_bed_j,status,why) !ag
    real(real64),intent(inout)::bed_heat_j,soil_heat_j !ag
    real(real64),intent(in)::bed_capacity_jk,soil_capacity_jk,conductance_wk,dt_s !ag
    real(real64),intent(out)::heat_to_bed_j !ag
    integer,intent(out)::status !ag
    character(*),intent(out)::why !ag
    real(real64)::temp_b,temp_s,k,delta,q,bnew,snew !ag
    status=1;why='invalid coupled bed/soil heat state';heat_to_bed_j=0._real64 !ag
    if(.not.ieee_is_finite(bed_heat_j).or..not.ieee_is_finite(soil_heat_j).or. & !ag
         .not.ieee_is_finite(bed_capacity_jk).or. & !ag
         .not.ieee_is_finite(soil_capacity_jk).or. & !ag
         .not.ieee_is_finite(conductance_wk).or..not.ieee_is_finite(dt_s))return !ag
    if(min(bed_capacity_jk,soil_capacity_jk)<=0._real64.or. & !ag
         conductance_wk<0._real64.or.dt_s<=0._real64)return !ag
    temp_b=bed_heat_j/bed_capacity_jk !ag
    temp_s=soil_heat_j/soil_capacity_jk !ag
    if(.not.ieee_is_finite(temp_b).or..not.ieee_is_finite(temp_s))return !ag
    k=conductance_wk*dt_s !ag
    if(.not.ieee_is_finite(k))return !ag
    !ag Stable for any positive heat capacities. Avoid large k*(1/C) overflow
    !ag by computing the equivalent thermal conductance as a bounded ratio.
    delta=temp_s-temp_b !ag
    q=delta*min(k,huge(1._real64)/100._real64) / & !ag
         (1._real64+k/bed_capacity_jk+k/soil_capacity_jk) !ag
    if(.not.ieee_is_finite(q))then !ag
       why='bed/soil heat transfer overflow';return !ag
    endif !ag
    bnew=bed_heat_j+q;snew=soil_heat_j-q !ag
    if(.not.ieee_is_finite(bnew).or..not.ieee_is_finite(snew))then !ag
       why='bed/soil final heat state overflow';return !ag
    endif !ag
    !ag No arbitrary temperature clipping. Soil may be <0C.
    if(abs((bnew+snew)-(bed_heat_j+soil_heat_j))> & !ag
         1.e-12_real64*max(1._real64,abs(bnew),abs(snew)))then !ag
       why='bed/soil exchange does not conserve energy';return !ag
    endif !ag
    bed_heat_j=bnew;soil_heat_j=snew;heat_to_bed_j=q !ag
    status=0;why='ok' !ag
  end subroutine HYMAP3_ModelE_bed_soil_implicit !ag
end module HYMAP3_ModelE_bedSoilExchangeMod !ag
