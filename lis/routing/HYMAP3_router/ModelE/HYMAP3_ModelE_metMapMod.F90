!ag(22Dec2026) Translate actual LIS meteorological fields to ModelE inputs.
!ag This module is independent of ESMF, MPI and LIS tile layout for testing.
module HYMAP3_ModelE_metMapMod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use HYMAP3_thermal_kernel, only: dp,thermal_meteorology,thermal_valid_met
  implicit none
  private
  public :: HYMAP3_ModelE_met_from_fields
contains
  subroutine HYMAP3_ModelE_met_from_fields(fields,met,status,message)
    !ag fields order: Tair[K], Qair[kg/kg], Psurf[Pa], U/V[ m/s ], SW/LW[W/m2]
    real(dp),intent(in) :: fields(:,:)
    type(thermal_meteorology),intent(inout) :: met
    integer,intent(out) :: status
    character(*),intent(out) :: message
    type(thermal_meteorology) :: tmp
    integer :: n
    status=1
    message='Invalid LIS-to-ModelE meteorology dimensions'
    if((size(fields,1)/=7.and.size(fields,1)/=8) .or. size(fields,2)<1)return !ag
    n=size(fields,2)
    message='Nonfinite LIS meteorology'
    if(.not.all(ieee_is_finite(fields)))return
    allocate(tmp%tair_k(n),tmp%qair(n),tmp%psurf_pa(n), &
         tmp%wind_ms(n),tmp%swdown(n),tmp%lwdown(n))
    tmp%tair_k=fields(1,:)
    tmp%qair=fields(2,:)
    tmp%psurf_pa=fields(3,:)
    !ag First average the two wind VECTOR components; then take speed.
    tmp%wind_ms=sqrt(fields(4,:)**2+fields(5,:)**2)
    tmp%swdown=fields(6,:)
    tmp%lwdown=fields(7,:)
    allocate(tmp%snowfall_kgm2s(n)) !ag
    tmp%snowfall_kgm2s=0._dp !ag Optional missing snowfall.
    if(size(fields,1)==8)tmp%snowfall_kgm2s=fields(8,:) !ag
    message='Missing or out-of-range LIS meteorological forcing'
    if(.not.thermal_valid_met(tmp,n))return
    !ag Commit only after every cell passes strict validation.
    met=tmp
    status=0
    message='ok'
  end subroutine HYMAP3_ModelE_met_from_fields
end module HYMAP3_ModelE_metMapMod
