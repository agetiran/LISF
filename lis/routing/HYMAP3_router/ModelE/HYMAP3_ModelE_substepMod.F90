!ag(22Dec2026) ONE thermal entry point for each HyMAP hydraulic substep.
!ag This module owns all ModelE calls; native hydraulic code calls ONLY
!ag HYMAP3_ModelE_step once, after water fluxes and lateral updates.
!ag NO synthetic meteorology, boundary temperatures, or runoff temperatures.
!ag On failure, both thermal state and hydraulic storage are left unchanged.
module HYMAP3_ModelE_substepMod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use HYMAP3_thermal_kernel, only: dp,RHO,CP,RIVER,FLOOD, &
       thermal_state,thermal_meteorology,energy_budget,thermal_init, &
       thermal_valid_met,thermal_predict_evaporation,thermal_advance
  use HYMAP3_thermal_hydraulic_exchange, only: &
       thermal_extract_hypsometric_exchange,thermal_make_advection_edges
  implicit none
  private
  public :: HYMAP3_ModelE_step,HYMAP3_ModelE_context
  type :: HYMAP3_ModelE_context
     type(thermal_state) :: water  !ag Persistent thermal volume and energy.
     type(thermal_meteorology) :: met  !ag Per-reach LIS meteorology.
     real(dp),allocatable :: initial_temp_c(:,:)  !ag (2,n), explicit initialization.
     real(dp),allocatable :: lateral_temp_c(:,:)  !ag (2,n), runoff enthalpy.
     real(dp),allocatable :: external_boundary_temp_c(:,:) !ag (2,n), per outlet reach.
     logical :: restart_loaded=.false. !ag Set only by validated native restart reader.
     integer :: steps=0
  end type
contains
  subroutine HYMAP3_ModelE_step(ctx,dt,initial_water,staged_water, &
       final_water,lateral_m3,river_area,flood_area,river_depth,flood_depth, &
       river_velocity,flood_velocity,river_discharge,flood_discharge, &
       downstream,outlet,budget,status,why)
    type(HYMAP3_ModelE_context),intent(inout)::ctx
    real(dp),intent(in)::dt,initial_water(:,:),staged_water(:,:), &
         lateral_m3(:,:),river_area(:),flood_area(:), &
         river_depth(:),flood_depth(:),river_velocity(:), &
         flood_velocity(:),river_discharge(:),flood_discharge(:)
    real(dp),intent(inout)::final_water(:,:) !ag Applied evaporation returned here only on success.
    integer,intent(in)::downstream(:),outlet(:)
    type(energy_budget),intent(out)::budget
    integer,intent(out)::status
    character(*),intent(out)::why
    type(thermal_state)::candidate
    real(dp),allocatable::areas(:,:),depth(:,:),velocity(:,:),afterevap(:,:), &
         waterloss(:,:),eflux(:,:),latent(:,:),exchange(:),edge_volume(:), &
         boundary_t(:)
    integer,allocatable::donor(:),receiver(:),comp(:)
    integer::i,n,ne,rc
    real(dp)::tol
    budget=energy_budget();status=1;why='invalid ModelE substep contract'
    n=size(initial_water,2)
    if(n<1.or.dt<=0._dp.or..not.ieee_is_finite(dt))return
    if(size(initial_water,1)/=2.or.any(shape(staged_water)/=[2,n]).or. &
         any(shape(final_water)/=[2,n]).or.any(shape(lateral_m3)/=[2,n]))return
    if(any([size(river_area),size(flood_area),size(river_depth),size(flood_depth), &
         size(river_velocity),size(flood_velocity),size(river_discharge), &
         size(flood_discharge),size(downstream),size(outlet)]/=n))return
    if(.not.all(ieee_is_finite(initial_water)).or. &
         .not.all(ieee_is_finite(staged_water)).or. &
         .not.all(ieee_is_finite(final_water)).or. &
         .not.all(ieee_is_finite(lateral_m3)))return
    if(any(initial_water<0._dp).or.any(staged_water<0._dp).or.any(final_water<0._dp))return
    if(.not.thermal_valid_met(ctx%met,n))then
       why='LIS meteorology has not been mapped to ModelE reaches';return
    endif
    if(.not.allocated(ctx%lateral_temp_c))then
       why='Noah-MP runoff temperature/enthalpy has not been supplied';return
    endif
    if(any(shape(ctx%lateral_temp_c)/=[2,n]))then
       why='invalid mapped runoff temperature dimensions';return
    endif
    allocate(areas(2,n),depth(2,n),velocity(2,n))
    areas(1,:)=river_area;areas(2,:)=flood_area
    depth(1,:)=river_depth;depth(2,:)=flood_depth
    velocity(1,:)=river_velocity;velocity(2,:)=flood_velocity
    if(.not.all(ieee_is_finite(areas)).or..not.all(ieee_is_finite(depth)).or. &
         .not.all(ieee_is_finite(velocity)).or.any(areas<0._dp).or.any(depth<0._dp))return
    if(.not.allocated(ctx%water%volume))then
       if(.not.allocated(ctx%initial_temp_c))then
          why='ModelE initial water temperatures are required';return
       endif
       if(any(shape(ctx%initial_temp_c)/=[2,n]))then
          why='ModelE initial water temperature dimensions mismatch';return
       endif
       call thermal_init(candidate,initial_water,depth,velocity,ctx%initial_temp_c,rc,why)
       if(rc/=0)return
    else
       candidate=ctx%water  !ag Deep copy; protects existing state on error.
       if(any(shape(candidate%volume)/=[2,2,n]))then
          why='ModelE persistent volume shape mismatch';return
       endif
    endif
    !ag Stage transfers are measured; never classify an unexplained gain
    !ag or loss as exchange between river and floodplain.
    allocate(exchange(n))
    call thermal_extract_hypsometric_exchange(initial_water(1,:),initial_water(2,:), &
         staged_water(1,:),staged_water(2,:),exchange,rc)
    if(rc/=0)then
       why='HyMAP hypsometric reclassification did not conserve volume';return
    endif
    !ag Full signed network flux, including reverse flow, for this substep.
    call thermal_make_advection_edges(downstream,outlet,river_discharge, &
         flood_discharge,dt,donor,receiver,comp,edge_volume,rc)
    if(rc/=0)then
       why='cannot translate HyMAP signed discharge to heat-advection edges';return
    endif
    ne=size(donor)
    allocate(boundary_t(ne))
    boundary_t=0._dp !ag Used only for outgoing edges (never as inflow).
    if(any(donor==0))then
       if(.not.allocated(ctx%external_boundary_temp_c))then
          why='reverse outlet flow requires specified boundary temperature';return
       endif
       if(any(shape(ctx%external_boundary_temp_c)/=[2,n]))then
          why='reverse outlet temperature must have shape (2,nreach)';return
       endif
       do i=1,ne
          if(donor(i)==0)then
             boundary_t(i)=ctx%external_boundary_temp_c(comp(i),receiver(i))
             if(.not.ieee_is_finite(boundary_t(i)).or.boundary_t(i)<0._dp.or. &
                  boundary_t(i)>45._dp)then
                why='missing or out-of-bounds reverse outlet temperature';return
             endif
          endif
       enddo
    endif
    allocate(waterloss(2,n),eflux(2,n),latent(2,n),afterevap(2,n))
    call thermal_predict_evaporation(candidate,ctx%met,areas,dt,waterloss,eflux,latent,rc,why)
    if(rc/=0)return
    afterevap=final_water-waterloss
    tol=1.e-9_dp
    if(any(afterevap < -tol*max(1._dp,final_water)))then
       why='predicted ModelE evaporation exceeds final hydraulic storage';return
    endif
    where(abs(afterevap)<tol)afterevap=0._dp
    call thermal_advance(candidate,dt,initial_water,afterevap,lateral_m3, &
         ctx%lateral_temp_c,waterloss,areas,depth,velocity,exchange, &
         donor,receiver,comp,edge_volume,boundary_t,ctx%met,budget,rc,why)
    if(rc/=0)return
    !ag Commit only after successful mass and heat closure; no partial update.
    ctx%water=candidate
    ctx%steps=ctx%steps+1
    final_water=afterevap
    status=0;why='ok'
  end subroutine HYMAP3_ModelE_step
end module HYMAP3_ModelE_substepMod
