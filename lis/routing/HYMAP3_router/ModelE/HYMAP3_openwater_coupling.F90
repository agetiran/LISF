!ag(22Dec2026) Limited Noah-MP surface flux replacement packet.
!ag No source-code patch to Noah-MP is implied by compiling this module.
!ag Caller MUST substitute Noah-MP land fluxes before updating water/energy
!ag budgets; cannot safely overwrite just postprocessed ET diagnostics.
module HYMAP3_openwater_coupling
  use, intrinsic :: iso_fortran_env, only: real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  integer,parameter :: dp=real64
  real(dp),parameter :: RHO=1000._dp
  public :: openwater_replace_tile_fluxes
contains
  !ag All areas in m2 (LOCAL tile area, not upstream HYMAP_drain_area).
  !ag ET has units kg/m2/s, LE W/m2; HyMAP hydraulic volume loss (m3)
  !ag is applied in HyMAP, NEVER subtracted from Noah-MP soil storage.
  subroutine openwater_replace_tile_fluxes(grid_area,river_area,flood_area, &
       land_et,land_le,river_e,flood_e,river_le,flood_le,dt, &
       tile_et,tile_le,openwater_loss_m3,wetfrac,status)
    real(dp),intent(in)::grid_area,river_area,flood_area,land_et,land_le
    real(dp),intent(in)::river_e,flood_e,river_le,flood_le,dt
    real(dp),intent(out)::tile_et,tile_le,openwater_loss_m3,wetfrac
    integer,intent(out)::status
    real(dp)::dry_area
    status=1;tile_et=0._dp;tile_le=0._dp;openwater_loss_m3=0._dp;wetfrac=0._dp
    if(.not.all(ieee_is_finite([grid_area,river_area,flood_area,land_et,land_le, &
         river_e,flood_e,river_le,flood_le,dt])))return
    if(grid_area<=0._dp.or.dt<=0._dp.or.river_area<0._dp.or.flood_area<0._dp)return
    if(river_area+flood_area>grid_area*(1._dp+1.e-12_dp))return
    if(river_e<0._dp.or.flood_e<0._dp)return !ag condensation not yet supported
    dry_area=max(0._dp,grid_area-river_area-flood_area)
    wetfrac=(river_area+flood_area)/grid_area
    tile_et=(dry_area*land_et+river_area*river_e+flood_area*flood_e)/grid_area
    tile_le=(dry_area*land_le+river_area*river_le+flood_area*flood_le)/grid_area
    openwater_loss_m3=(river_area*river_e+flood_area*flood_e)*dt/RHO
    status=0
  end subroutine
end module HYMAP3_openwater_coupling
