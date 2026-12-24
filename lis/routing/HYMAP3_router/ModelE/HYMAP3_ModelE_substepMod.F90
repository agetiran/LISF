!ag(22Dec2026) ONE thermal entry point for each HyMAP hydraulic substep.
!ag This module owns all ModelE calls; native hydraulic code calls ONLY
!ag HYMAP3_ModelE_step once, after water fluxes and lateral updates.
!ag NO synthetic meteorology, boundary temperatures, or runoff temperatures.
!ag On failure, both thermal state and hydraulic storage are left unchanged.
module HYMAP3_ModelE_substepMod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use HYMAP3_thermal_kernel, only: dp,RHO,CP,RIVER,FLOOD, &
       thermal_state,thermal_meteorology,energy_budget,thermal_init, &
       thermal_valid_met,thermal_predict_evaporation,thermal_advance,thermal_mpi_edges
  use HYMAP3_ModelE_fullPhysicsMod, only: HYMAP3_ModelE_full_step !ag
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
     real(dp) :: configured_initial_temp_c=-999._dp !ag User-specified cold start.
     real(dp) :: configured_lateral_temp_c=-999._dp !ag User-specified inflow.
     real(dp),allocatable :: history_sum(:,:),history_duration(:,:) !ag(23Dec2026)
     real(dp),allocatable :: qheat_reservoir_j(:,:) !ag (Qs,Qsb,nreach), J.
     integer :: steps=0
  end type
contains
  subroutine HYMAP3_ModelE_step(ctx,dt,initial_water,staged_water, &
       final_water,lateral_m3,river_area,flood_area,river_depth,flood_depth, &
       river_velocity,flood_velocity,river_discharge,flood_discharge, &
       downstream,outlet,budget,status,why,mpi_links,lateral_heat_j)
    type(HYMAP3_ModelE_context),intent(inout)::ctx
    real(dp),intent(in)::dt,initial_water(:,:),staged_water(:,:), &
         lateral_m3(:,:),river_area(:),flood_area(:), &
         river_depth(:),flood_depth(:),river_velocity(:), &
         flood_velocity(:),river_discharge(:),flood_discharge(:)
    real(dp),intent(inout)::final_water(:,:) !ag Applied evaporation returned here only on success.
    integer,intent(in)::downstream(:),outlet(:)
    type(thermal_mpi_edges),intent(in),optional::mpi_links !ag
    real(dp),intent(in),optional::lateral_heat_j(:,:) !ag
    type(energy_budget),intent(out)::budget
    integer,intent(out)::status
    character(*),intent(out)::why
    type(thermal_state)::candidate
    real(dp),allocatable::areas(:,:),depth(:,:),velocity(:,:),afterevap(:,:), &
         waterloss(:,:),implicit_evap(:,:),eflux(:,:),latent(:,:),exchange(:),edge_volume(:), & !ag
         boundary_t(:),stage_roundoff(:,:),qlocal_r(:),qlocal_f(:), & !ag
         lateral_temperature(:,:) !ag
    integer,allocatable::donor(:),receiver(:),comp(:)
    integer::i,n,ne,rc,c,k,kind
    real(dp)::tol,vold,vnew,fac,phase_initial,phase_final, & !ag
         atmosphere_energy,evaporation_enthalpy,snowfall_enthalpy, & !ag
         deep_heat,bed_initial_energy,expected_energy,initial_total !ag
    real(dp),allocatable::phase_water_delta(:,:) !ag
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
    if(.not.allocated(ctx%lateral_temp_c).and..not.present(lateral_heat_j))then !ag
       if(ctx%configured_lateral_temp_c<0._dp.or. & !ag
            ctx%configured_lateral_temp_c>45._dp)then !ag
          why='ModelE lateral enthalpy not supplied or configured';return !ag
       endif !ag
       allocate(ctx%lateral_temp_c(2,n)) !ag
       ctx%lateral_temp_c=ctx%configured_lateral_temp_c !ag
    endif !ag
    allocate(lateral_temperature(2,n));lateral_temperature=0._dp !ag
    if(allocated(ctx%lateral_temp_c))then !ag
       if(any(shape(ctx%lateral_temp_c)/=[2,n]))then !ag
          why='invalid mapped runoff temperature dimensions';return !ag
       endif !ag
       lateral_temperature=ctx%lateral_temp_c !ag
    endif !ag
    if(present(lateral_heat_j))then !ag
       if(any(shape(lateral_heat_j)/=[2,n]))then !ag
          why='invalid Qs/Qsb lateral enthalpy shape';return !ag
       endif !ag
       if(.not.all(ieee_is_finite(lateral_heat_j)))then !ag
          why='nonfinite runoff enthalpy';return !ag
       endif !ag
       do i=1,n !ag
          do c=1,2 !ag
             if(lateral_m3(c,i)<=0._dp)then !ag
                if(abs(lateral_heat_j(c,i))>1.e-8_dp)then !ag
                   why='runoff energy without matching positive water';return !ag
                endif !ag
             else !ag
                lateral_temperature(c,i)=lateral_heat_j(c,i)/ & !ag
                     (RHO*CP*lateral_m3(c,i)) !ag
                if(lateral_temperature(c,i)<0._dp.or. & !ag
                     lateral_temperature(c,i)>45._dp)then !ag
                   why='invalid source runoff enthalpy temperature';return !ag
                endif !ag
             endif !ag
          enddo !ag
       enddo !ag
    endif !ag
    allocate(areas(2,n),depth(2,n),velocity(2,n))
    areas(1,:)=river_area;areas(2,:)=flood_area
    depth(1,:)=river_depth;depth(2,:)=flood_depth
    velocity(1,:)=river_velocity;velocity(2,:)=flood_velocity
    if(.not.all(ieee_is_finite(areas)).or..not.all(ieee_is_finite(depth)).or. &
         .not.all(ieee_is_finite(velocity)).or.any(areas<0._dp).or.any(depth<0._dp))return
    if(.not.allocated(ctx%water%volume))then
       if(.not.allocated(ctx%initial_temp_c))then !ag
          if(ctx%configured_initial_temp_c<0._dp.or. & !ag
               ctx%configured_initial_temp_c>45._dp)then !ag
             why='ModelE initial water temperature not supplied or configured';return !ag
          endif !ag
          allocate(ctx%initial_temp_c(2,n)) !ag
          ctx%initial_temp_c=ctx%configured_initial_temp_c !ag
       endif !ag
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
       !ag Native HyMAP storage is REAL32; thermal volume is REAL64.
       !ag Reconcile ONLY representational rounding, retaining the same
       !ag temperature in each layer. Larger mass errors still abort.
       do i=1,n !ag
          do c=1,2 !ag
             vold=sum(candidate%volume(:,c,i)) !ag
             vnew=initial_water(c,i) !ag
             if(abs(vold-vnew)>8._dp*real(epsilon(1.0),dp)* & !ag
                  max(1._dp,abs(vold),abs(vnew)))then !ag
                write(why,'(a,i0,a,i0)') & !ag
                     'ModelE hydraulic/thermal state drift at reach ',i,' compartment ',c !ag
                return !ag
             endif !ag
             if(vold>0._dp)then !ag
                fac=vnew/vold !ag
                candidate%volume(:,c,i)=candidate%volume(:,c,i)*fac !ag
                candidate%heat(:,c,i)=candidate%heat(:,c,i)*fac !ag
             else if(vnew/=0._dp)then !ag
                why='ModelE cannot create water from REAL32 rounding';return !ag
             endif !ag
          enddo !ag
       enddo !ag
    endif
    !ag Stage transfers are measured; never classify an unexplained gain
    !ag or loss as exchange between river and floodplain.
    allocate(exchange(n),stage_roundoff(2,n)) !ag
    call thermal_extract_hypsometric_exchange(initial_water(1,:),initial_water(2,:), &
         staged_water(1,:),staged_water(2,:),exchange,rc,stage_roundoff) !ag
    if(rc/=0)then
       why='HyMAP hypsometric reclassification did not conserve volume';return
    endif
    !ag Full signed network flux, including reverse flow, for this substep.
    allocate(qlocal_r(n),qlocal_f(n)) !ag
    qlocal_r=river_discharge;qlocal_f=flood_discharge !ag
    if(present(mpi_links))then !ag
       !ag Remote edges are handled by exact two-layer MPI packets, not
       !ag by zero-temperature synthetic external water boundaries.
       do i=1,size(mpi_links%out_src) !ag
          qlocal_r(mpi_links%out_src(i))=0._dp !ag
          qlocal_f(mpi_links%out_src(i))=0._dp !ag
       enddo !ag
    endif !ag
    call thermal_make_advection_edges(downstream,outlet,qlocal_r, &
         qlocal_f,dt,donor,receiver,comp,edge_volume,rc)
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
    !ag All water and heat advection precedes ONE complete thermodynamic
    !ag update. No separate shallow/deep evaporation predictor is used.
    phase_initial=sum(candidate%ice_heat)+sum(candidate%snow_heat)+ & !ag
         sum(candidate%bed_heat) !ag
    allocate(waterloss(2,n),implicit_evap(2,n),eflux(2,n),latent(2,n), & !ag
         afterevap(2,n),phase_water_delta(2,n)) !ag
    waterloss=0._dp;afterevap=final_water !ag
    call thermal_advance(candidate,dt,initial_water,afterevap,lateral_m3, & !ag
         lateral_temperature,waterloss,areas,depth,velocity,exchange, & !ag
         donor,receiver,comp,edge_volume,boundary_t,ctx%met,budget,rc,why, & !ag
         staging_roundoff_m3=stage_roundoff,skip_surface_flux=.true., & !ag
         mpi_links=mpi_links) !ag
    if(rc/=0)return !ag
    call HYMAP3_ModelE_full_step(candidate,ctx%met,areas,dt, & !ag
         phase_water_delta,atmosphere_energy,evaporation_enthalpy, & !ag
         snowfall_enthalpy,deep_heat,bed_initial_energy,rc,why) !ag
    if(rc/=0)return !ag
    afterevap=afterevap+phase_water_delta !ag Liquid to/from ice, snow, vapor.
    tol=8._dp*real(epsilon(1.0),dp) !ag
    if(any(afterevap< -tol))then !ag
       why='ModelE phase changes generated negative hydraulic liquid volume';return !ag
    endif !ag
    where(abs(afterevap)<tol)afterevap=0._dp !ag
    !ag Unified water + ice + snow + finite bed energy audit.
    initial_total=budget%initial_j+phase_initial !ag
    phase_final=sum(candidate%ice_heat)+sum(candidate%snow_heat)+ & !ag
         sum(candidate%bed_heat) !ag
    budget%initial_j=initial_total !ag
    budget%final_j=sum(candidate%heat)+phase_final !ag
    budget%atmospheric_j=atmosphere_energy !ag
    budget%evap_sensible_j=evaporation_enthalpy !ag
    expected_energy=budget%runoff_j-budget%withdrawn_j+budget%boundary_j- & !ag
         budget%outlet_j+budget%roundoff_enthalpy_j+ & !ag
         atmosphere_energy-evaporation_enthalpy+snowfall_enthalpy+ & !ag
         deep_heat+bed_initial_energy !ag
    budget%conservation_residual_j=budget%final_j-budget%initial_j-expected_energy !ag
    if(abs(budget%conservation_residual_j)>1.e-9_dp* & !ag
         max(1._dp,abs(budget%initial_j),abs(budget%final_j), & !ag
         abs(expected_energy)))then !ag
       write(why,'(a,es12.4,a,es12.4)') & !ag
            'ModelE full energy budget closure=',budget%conservation_residual_j, & !ag
            ' allowed=',1.e-9_dp*max(1._dp,abs(budget%initial_j), & !ag
            abs(budget%final_j),abs(expected_energy)) !ag
       return !ag
    endif !ag
    !ag Commit only after successful mass and heat closure; no partial update.
    ctx%water=candidate
    !ag(23Dec2026) Accumulate dt-weighted ModelE history from the committed
    !ag thermal state. A dry water-temperature sample is omitted, while
    !ag mass and energy fluxes include zero-flux dry substeps.
    if(.not.allocated(ctx%history_sum))then !ag
       allocate(ctx%history_sum(16,n),ctx%history_duration(16,n)) !ag
       ctx%history_sum=0._dp;ctx%history_duration=0._dp !ag
    endif !ag
    do i=1,n !ag
       do k=1,16 !ag
          c=1+mod(k+1,2);kind=(k+1)/2 !ag
          select case(kind) !ag
          case(1) !ag
             vnew=sum(candidate%volume(:,c,i)) !ag
             if(vnew<=0._dp)cycle !ag
             vold=sum(candidate%heat(:,c,i))/(RHO*CP*vnew) !ag
          case(2,3) !ag
             if(candidate%volume(kind-1,c,i)<=0._dp)cycle !ag
             vold=candidate%heat(kind-1,c,i)/ & !ag
                  (RHO*CP*candidate%volume(kind-1,c,i)) !ag
          case(4) !ag
             if(candidate%bed_capacity(c,i)<=0._dp)cycle !ag
             vold=candidate%bed_heat(c,i)/candidate%bed_capacity(c,i) !ag
          case(5);vold=candidate%ice_volume(c,i) !ag
          case(6);vold=candidate%snow_volume(c,i) !ag
          case(7);vold=candidate%evap_flux(c,i) !ag
          case(8);vold=candidate%latent_flux(c,i) !ag
          end select !ag
          if(.not.ieee_is_finite(vold))cycle !ag
          ctx%history_sum(k,i)=ctx%history_sum(k,i)+vold*dt !ag
          ctx%history_duration(k,i)=ctx%history_duration(k,i)+dt !ag
       enddo !ag
    enddo !ag
    ctx%steps=ctx%steps+1
    final_water=afterevap
    status=0;why='ok'
  end subroutine HYMAP3_ModelE_step
end module HYMAP3_ModelE_substepMod
