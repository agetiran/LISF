!ag(22Dec2026) CUMULATIVE ModelE/HyMAP thermal kernel; no pre-existing patch required.
!ag Hydraulics authoritative; four conserved V/H states; water loss calculated
!ag here MUST also be applied exactly once by HyMAP hydraulic driver.
module HYMAP3_thermal_kernel
  use, intrinsic :: iso_fortran_env, only: real64,real32 !ag
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use HYMAP_MODELE_LAKES_ADAPT, only: LKMIX
  use HYMAP3_ModelE_crossRankLedgerMod, only: HYMAP3_ModelE_prepare_crossrank, & !ag
       HYMAP3_ModelE_commit_crossrank !ag
  use HYMAP3_ModelE_networkPacketMod, only: HYMAP3_ModelE_network_exchange_packets, & !ag
       HYMAP3_ModelE_packet_totals !ag
  implicit none
  private
  integer,parameter,public :: dp=real64,RIVER=1,FLOOD=2
  real(dp),parameter,public :: RHO=1000._dp,CP=4185._dp,ZERO_K=273.15_dp,MISSING=-9999._dp
  real(dp),parameter :: G=9.80665_dp,ALPHA=2.1e-4_dp,RIC=0.25_dp
  real(dp),parameter :: SIGMA=5.670374419e-8_dp,LV=2.501e6_dp,EPSW=0.97_dp
  real(dp),parameter :: CE=1.3e-3_dp,CH=1.3e-3_dp,CPA=1004._dp,ALBEDO=0.08_dp
  real(dp),parameter :: ZETA=0.35_dp,HCRIT=1._dp,UCRIT=0.15_dp,TOL=1.e-8_dp
  real(dp),parameter,public :: SHALLOW_IMPLICIT_DEPTH=0.10_dp !ag Thermal integration switch, not an area cutoff.
  !ag Distributed hydraulic edge plan; all local indices and peer offsets.
  type,public :: thermal_mpi_edges !ag
     integer :: comm=0 !ag MPI communicator supplied by LIS.
     integer,allocatable :: out_count(:),in_count(:),out_off(:),in_off(:) !ag
     integer,allocatable :: out_src(:),in_dst(:) !ag
     real(dp),allocatable :: out_qdt(:,:),in_qdt(:,:) !ag (compartment,edge) m3
  end type thermal_mpi_edges !ag
  type,public :: thermal_state
     real(dp),allocatable :: volume(:,:,:),heat(:,:,:) ! (upper/deep,river/flood,cell); m3,J
     real(dp),allocatable :: evap_flux(:,:),latent_flux(:,:),mixed_depth(:,:) ! (river/flood,cell)
     real(dp),allocatable :: ice_volume(:,:),snow_volume(:,:) !ag Water equivalent [m3].
     real(dp),allocatable :: ice_heat(:,:),snow_heat(:,:) !ag Phase-inclusive enthalpy [J].
     real(dp),allocatable :: bed_heat(:,:),bed_capacity(:,:),last_wet_area(:,:) !ag Persistent sediment/area.
  end type
  type,public :: thermal_meteorology
     real(dp),allocatable :: tair_k(:),qair(:),psurf_pa(:),wind_ms(:),swdown(:),lwdown(:)
     real(dp),allocatable :: snowfall_kgm2s(:) !ag Optional actual LIS snowfall forcing.
     real(dp) :: bed_equil_depth_m=0.01_dp !ag Default 10 mm; optional LIS setting.
  end type
  type,public :: energy_budget
     real(dp)::initial_j=0,final_j=0,runoff_j=0,withdrawn_j=0
     real(dp)::boundary_j=0,outlet_j=0,evap_sensible_j=0,atmospheric_j=0
     real(dp)::latent_j=0,conservation_residual_j=0,max_water_error_m3=0
     real(dp)::roundoff_water_m3=0._dp,roundoff_enthalpy_j=0._dp !ag REAL32 reconciliation diagnostics
     integer::no_surface_wet_count=0 !ag Wet volume with zero exposed area; no atmosphere flux.
     real(dp)::no_surface_wet_max_m3=0._dp !ag Largest unexposed storage, diagnostic only.
  end type
  public::thermal_init,thermal_advance,thermal_temperature,thermal_bulk_temperature
  public::thermal_openwater_flux,thermal_predict_evaporation,thermal_valid_met
  public::thermal_noah_runoff_temperature,thermal_two_layers
contains
  pure logical function thermal_two_layers(h,u)
    real(dp),intent(in)::h,u
    thermal_two_layers=(h>HCRIT.and.abs(u)<UCRIT)
  end function

  pure real(dp) function temperature(st,k,c,i) result(t)
    type(thermal_state),intent(in)::st
    integer,intent(in)::k,c,i
    t=MISSING
    if(st%volume(k,c,i)>0._dp)t=st%heat(k,c,i)/(RHO*CP*st%volume(k,c,i))
  end function

  function thermal_temperature(st,k,c) result(t)
    type(thermal_state),intent(in)::st
    integer,intent(in)::k,c
    real(dp),allocatable::t(:)
    integer::i
    allocate(t(size(st%volume,3)))
    do i=1,size(t)
       t(i)=temperature(st,k,c,i)
    enddo
  end function

  function thermal_bulk_temperature(st,c) result(t)
    type(thermal_state),intent(in)::st
    integer,intent(in)::c
    real(dp),allocatable::t(:)
    integer::i
    real(dp)::v
    allocate(t(size(st%volume,3)))
    do i=1,size(t)
       v=sum(st%volume(:,c,i));t(i)=MISSING
       if(v>0._dp)t(i)=sum(st%heat(:,c,i))/(RHO*CP*v)
    enddo
  end function

  !ag Initial layer division uses a depth fraction (NOT a fixed 1-m layer).
  !ag ModelE evolves the interface; two-layer mode remains provisional physics.
  subroutine thermal_init(st,water,depth,velocity,initial_t,status,why)
    type(thermal_state),intent(inout)::st
    real(dp),intent(in)::water(:,:),depth(:,:),velocity(:,:),initial_t(:,:)
    integer,intent(out)::status
    character(*),intent(out)::why
    integer::n,i,c
    status=1;why='invalid thermal initialization';n=size(water,2)
    if(n<1.or.size(water,1)/=2)return
    if(any(shape(depth)/=shape(water)).or.any(shape(velocity)/=shape(water)).or. &
       any(shape(initial_t)/=shape(water)))return
    if(.not.all(ieee_is_finite(water)).or..not.all(ieee_is_finite(depth)).or. &
       .not.all(ieee_is_finite(velocity)).or..not.all(ieee_is_finite(initial_t)))return
    if(any(water<0._dp).or.any(depth<0._dp).or.any(initial_t<0._dp).or.any(initial_t>45._dp))return
    if(allocated(st%volume))deallocate(st%volume)
    if(allocated(st%heat))deallocate(st%heat)
    if(allocated(st%evap_flux))deallocate(st%evap_flux,st%latent_flux,st%mixed_depth)
    allocate(st%volume(2,2,n),st%heat(2,2,n), &
         st%evap_flux(2,n),st%latent_flux(2,n),st%mixed_depth(2,n))
    if(allocated(st%ice_volume))deallocate(st%ice_volume,st%snow_volume, & !ag
         st%ice_heat,st%snow_heat,st%bed_heat,st%bed_capacity,st%last_wet_area) !ag
    allocate(st%ice_volume(2,n),st%snow_volume(2,n),st%ice_heat(2,n), & !ag
         st%snow_heat(2,n),st%bed_heat(2,n),st%bed_capacity(2,n), & !ag
         st%last_wet_area(2,n)) !ag
    st%ice_volume=0._dp;st%snow_volume=0._dp !ag
    st%ice_heat=0._dp;st%snow_heat=0._dp !ag
    st%bed_heat=0._dp;st%bed_capacity=0._dp;st%last_wet_area=0._dp !ag
    st%volume=0._dp;st%heat=0._dp;st%evap_flux=MISSING
    st%latent_flux=MISSING;st%mixed_depth=MISSING
    do i=1,n
       do c=1,2
          st%volume(1,c,i)=water(c,i)
          if(thermal_two_layers(depth(c,i),velocity(c,i)))then
             st%volume(1,c,i)=0.5_dp*water(c,i)
             st%volume(2,c,i)=water(c,i)-st%volume(1,c,i)
          endif
          st%heat(:,c,i)=RHO*CP*st%volume(:,c,i)*initial_t(c,i)
          if(water(c,i)>0._dp)st%mixed_depth(c,i)=st%volume(1,c,i)/ &
               max(water(c,i)/max(depth(c,i),0.01_dp),1.e-12_dp)
       enddo
    enddo
    status=0;why='ok'
  end subroutine

  !ag Donor mixing by conserved V/H fractions, no upper-layer-first drainage.
  !ag h_layer stores the actual advected energy from each layer.
  subroutine take(st,c,i,v,v_layer,h_layer,status)
    type(thermal_state),intent(inout)::st
    integer,intent(in)::c,i
    real(dp),intent(in)::v
    real(dp),intent(out)::v_layer(2),h_layer(2)
    integer,intent(out)::status
    real(dp)::total,f
    status=1;v_layer=0._dp;h_layer=0._dp
    total=sum(st%volume(:,c,i))
    if(v<0._dp.or.v>total+TOL*max(1._dp,total))return
    status=0
    if(v<=0._dp.or.total<=0._dp)return
    f=min(1._dp,v/total)
    v_layer=f*st%volume(:,c,i);h_layer=f*st%heat(:,c,i)
    st%volume(:,c,i)=st%volume(:,c,i)-v_layer
    st%heat(:,c,i)=st%heat(:,c,i)-h_layer
  end subroutine

  subroutine give(st,c,i,v_layer,h_layer)
    type(thermal_state),intent(inout)::st
    integer,intent(in)::c,i
    real(dp),intent(in)::v_layer(2),h_layer(2)
    st%volume(:,c,i)=st%volume(:,c,i)+v_layer
    st%heat(:,c,i)=st%heat(:,c,i)+h_layer
  end subroutine

  logical function thermal_valid_met(m,n)
    type(thermal_meteorology),intent(in)::m
    integer,intent(in)::n
    thermal_valid_met=.false.
    if(.not.allocated(m%tair_k).or..not.allocated(m%qair).or. &
       .not.allocated(m%psurf_pa).or..not.allocated(m%wind_ms).or. &
       .not.allocated(m%swdown).or..not.allocated(m%lwdown))return
    if(size(m%tair_k)/=n.or.size(m%qair)/=n.or.size(m%psurf_pa)/=n.or. &
       size(m%wind_ms)/=n.or.size(m%swdown)/=n.or.size(m%lwdown)/=n)return
    if(.not.all(ieee_is_finite(m%tair_k)).or..not.all(ieee_is_finite(m%qair)).or. &
       .not.all(ieee_is_finite(m%psurf_pa)).or..not.all(ieee_is_finite(m%wind_ms)).or. &
       .not.all(ieee_is_finite(m%swdown)).or..not.all(ieee_is_finite(m%lwdown)))return
    if(any(m%tair_k<180._dp).or.any(m%tair_k>340._dp).or. &
       any(m%psurf_pa<30000._dp).or.any(m%psurf_pa>120000._dp).or. &
       any(m%qair<0._dp).or.any(m%qair>0.1_dp).or.any(m%wind_ms<0._dp).or. &
       any(m%wind_ms>100._dp).or.any(m%swdown<0._dp).or.any(m%lwdown<0._dp))return
    if(allocated(m%snowfall_kgm2s))then !ag
       if(size(m%snowfall_kgm2s)/=n)return !ag
       if(.not.all(ieee_is_finite(m%snowfall_kgm2s)).or. & !ag
            any(m%snowfall_kgm2s<0._dp))return !ag
    endif !ag
    thermal_valid_met=.true.
  end function

  !ag PROVISIONAL bulk aerodynamic evaporation, not ModelE ATMOCN driver.
  !ag Calculated from upper WATER temperature, NOT Noah-MP PET or land ET.
  !ag Zero-wind gustiness and coefficients require validation/calibration.
  !ag Signed vapor exchange: positive evaporation removes water/energy;
  !ag negative evaporation deposits dew and releases latent heat. !ag
  !ag Condensate enters at the receiving water surface temperature. !ag
  subroutine thermal_openwater_flux(m,i,tw_c,e_kgm2s,le_wm2,sw_wm2,nonlatent_wm2,status)
    type(thermal_meteorology),intent(in)::m
    integer,intent(in)::i
    real(dp),intent(in)::tw_c
    real(dp),intent(out)::e_kgm2s,le_wm2,sw_wm2,nonlatent_wm2
    integer,intent(out)::status
    real(dp)::es,qs,rho_air,sens,wind
    status=1;e_kgm2s=0._dp;le_wm2=0._dp;sw_wm2=0._dp;nonlatent_wm2=0._dp
    if(tw_c<0._dp.or.tw_c>45._dp)return
    if(.not.ieee_is_finite(tw_c))return
    es=611.2_dp*exp(17.67_dp*tw_c/(tw_c+243.5_dp))
    qs=0.622_dp*es/(m%psurf_pa(i)-0.378_dp*es)
    rho_air=m%psurf_pa(i)/(287.05_dp*m%tair_k(i))
    wind=max(m%wind_ms(i),0.1_dp) !ag numerical low-wind floor: provisional
    e_kgm2s=rho_air*CE*wind*(qs-m%qair(i))
    le_wm2=LV*e_kgm2s
    sens=rho_air*CPA*CH*wind*(tw_c+ZERO_K-m%tair_k(i))
    sw_wm2=(1._dp-ALBEDO)*m%swdown(i)
    nonlatent_wm2=EPSW*(m%lwdown(i)-SIGMA*(tw_c+ZERO_K)**4)-sens
    status=0
  end subroutine

  !ag Call BEFORE HyMAP hydrodynamics, pass predicted volumes to hydraulic
  !ag withdrawal ONCE, and use exactly that volume in thermal_advance.
  !ag This predicts open-water flux; it does not modify water storage.
  subroutine thermal_predict_evaporation(st,met,area,dt,evap_m3,flux_kgm2s,latent_wm2,status,why,shallow_target_water) !ag
    type(thermal_state),intent(in)::st
    type(thermal_meteorology),intent(in)::met
    real(dp),intent(in)::area(:,:),dt
    real(dp),intent(in),optional::shallow_target_water(:,:) !ag Skip flux prediction for implicit thin-water step.
    real(dp),intent(out)::evap_m3(:,:),flux_kgm2s(:,:),latent_wm2(:,:)
    integer,intent(out)::status
    character(*),intent(out)::why
    integer::n,i,c,rc
    real(dp)::t,e,le,sw,ns,v
    status=1;why='bad open-water meteorology';evap_m3=0._dp;flux_kgm2s=0._dp;latent_wm2=0._dp
    if(.not.allocated(st%volume))return
    n=size(st%volume,3)
    if(any(shape(area)/=[2,n]).or.any(shape(evap_m3)/=[2,n]).or. &
       any(shape(flux_kgm2s)/=[2,n]).or.any(shape(latent_wm2)/=[2,n]))return
    if(dt<=0._dp.or..not.thermal_valid_met(met,n))return
    if(.not.all(ieee_is_finite(area)).or.any(area<0._dp))return !ag
    if(present(shallow_target_water))then !ag
       if(any(shape(shallow_target_water)/=[2,n]))return !ag
       if(.not.all(ieee_is_finite(shallow_target_water)))return !ag
       if(any(shallow_target_water<0._dp))return !ag
    endif !ag
    do i=1,n
       do c=1,2
          if(present(shallow_target_water))then !ag
             if(shallow_target_water(c,i)<=0._dp)cycle !ag No water remains after routing.
             if(area(c,i)>0._dp)then !ag
                if(shallow_target_water(c,i)/area(c,i)<=SHALLOW_IMPLICIT_DEPTH)cycle !ag
             endif !ag
          endif !ag
          v=sum(st%volume(:,c,i))
          if(v<=0._dp)cycle
          if(area(c,i)==0._dp)cycle !ag No exposed water surface: zero surface evaporation.
          t=temperature(st,1,c,i)
          if(t<=MISSING)then
             why='upper water temperature is missing';return
          endif
          call thermal_openwater_flux(met,i,t,e,le,sw,ns,rc)
          if(rc/=0)then
             why='cannot calculate open-water flux';return
          endif
          !ag Preserve the signed vapor flux: a negative evaporation value
          !ag is atmospheric condensation and increases HyMAP water storage.
          evap_m3(c,i)=e*area(c,i)*dt/RHO
          if(present(shallow_target_water))then !ag
             !ag Hydraulic lateral/network additions precede evaporation; use
             !ag final pre-evaporation water rather than stale old storage.
             if(evap_m3(c,i)>shallow_target_water(c,i))then !ag
                why='predicted evaporation exceeds post-routing water';return !ag
             endif !ag
          else !ag
             if(evap_m3(c,i)>v)then
                why='predicted evaporation exceeds available water';return
             endif
          endif !ag
          flux_kgm2s(c,i)=e;latent_wm2(c,i)=le
       enddo
    enddo
    status=0;why='ok'
  end subroutine

  !ag Estimate an interface scale using shear/buoyancy competition.  Ri_c
  !ag is a provisional bulk-Richardson scaling, NOT a validated thermocline
  !ag solution. No fixed 1-m upper layer. ModelE LKMIX evolves stratification.
  pure real(dp) function mixed_depth(h,u,delta_t) result(z)
    real(dp),intent(in)::h,u,delta_t
    if(delta_t<=0.1_dp)then
       z=0.5_dp*h !ag neutral initial division only
    else
       z=RIC*u*u/(G*ALPHA*delta_t)
    endif
    z=max(min(0.95_dp*h,z),min(0.05_dp,0.5_dp*h))
  end function

  subroutine thermal_remix(st,c,i,area,h,u,dt,status)
    type(thermal_state),intent(inout)::st
    integer,intent(in)::c,i
    real(dp),intent(in)::area,h,u,dt
    integer,intent(out)::status
    real(dp)::total,t1,t2,z,v1,m(2),e(2),heat_tot,h_mix !ag
    status=1;total=sum(st%volume(:,c,i));heat_tot=sum(st%heat(:,c,i))
    if(total<=0._dp)then
       st%volume(:,c,i)=0._dp;st%heat(:,c,i)=0._dp;status=0;return
    endif
    if(area<=0._dp)then !ag A wet compartment requires physical wet area.
       status=2;return !ag
    endif !ag
    !ag Depth was calculated BEFORE routing/runoff; newly wetted cells may
    !ag have positive post-substep water volume and a stale zero depth.
    !ag Use a conservative mean wet-column depth V/A for thermal mixing ONLY.
    h_mix=h !ag
    if(h_mix<=0._dp)h_mix=total/area !ag
    !ag The hydraulic stage can be stale during ice formation or wet/dry
    !ag transitions. A water column cannot be deeper for mixing than its
    !ag remaining LIQUID volume divided by exposed area.
    h_mix=min(h_mix,total/area) !ag
    if(.not.ieee_is_finite(h_mix).or.h_mix<=0._dp)then !ag
       status=3;return !ag
    endif !ag
    if(.not.thermal_two_layers(h_mix,u))then
       st%volume(1,c,i)=total;st%volume(2,c,i)=0._dp
       st%heat(1,c,i)=heat_tot;st%heat(2,c,i)=0._dp
       status=0;return
    endif
    if(st%volume(2,c,i)<=0._dp.or.st%volume(1,c,i)<=0._dp)then
       !ag Splitting a fully mixed column never changes total enthalpy.
       z=mixed_depth(h_mix,u,0._dp);v1=total*z/h_mix
       st%volume(1,c,i)=v1;st%volume(2,c,i)=total-v1
       st%heat(1,c,i)=heat_tot*v1/total;st%heat(2,c,i)=heat_tot-st%heat(1,c,i)
    endif
    t1=temperature(st,1,c,i);t2=temperature(st,2,c,i)
    z=mixed_depth(h_mix,u,max(0._dp,t1-t2))
    m=RHO*st%volume(:,c,i)/area;e=st%heat(:,c,i)/area
    !ag Before entering the original fixed-form ModelE routine, reject
    !ag nonfinite/negative stratified mass or enthalpy (no silent clipping).
    if(.not.all(ieee_is_finite(m)).or..not.all(ieee_is_finite(e)).or. & !ag
         any(m<0._dp).or.sum(m)<=0._dp)then !ag
       status=7;return !ag
    endif !ag
    call LKMIX(m,e,h_mix,0._dp,0._dp,dt,z) !ag bounded ModelE implicit mixing
    st%volume(:,c,i)=m*area/RHO;st%heat(:,c,i)=e*area
    if(.not.all(ieee_is_finite(st%volume(:,c,i))).or. & !ag
         .not.all(ieee_is_finite(st%heat(:,c,i))))then !ag
       status=6;return !ag
    endif !ag
    if(any(st%volume(:,c,i)<-1.e-10_dp))then !ag
       status=4;return !ag
    endif !ag
    if(abs(sum(st%heat(:,c,i))-heat_tot)>1.e-10_dp*max(1._dp,abs(heat_tot)))then !ag
       status=5;return !ag
    endif !ag
    status=0
  end subroutine

  !ag Implicit one-layer open-water heat/evaporation update for shallow reaches.
  !ag Full HyMAP open-water surface area is maintained. No temperature clipping,
  !ag fabricated water, or discarded water enthalpy. All fluxes use the
  !ag solved water temperature, rather than the old explicit value.
  !ag When all water evaporates, the wet exposure interval ends at dry-out;
  !ag radiation falling on the dry bed thereafter is not a water heat flux.
  subroutine thermal_implicit_shallow(st,met,i,c,a,dt,evap_vol,atmo_j, & !ag
       latent_j,evap_sens_j,status,why) !ag
    type(thermal_state),intent(inout)::st !ag
    type(thermal_meteorology),intent(in)::met !ag
    integer,intent(in)::i,c !ag
    real(dp),intent(in)::a,dt !ag
    real(dp),intent(out)::evap_vol,atmo_j,latent_j,evap_sens_j !ag
    integer,intent(out)::status !ag
    character(*),intent(out)::why !ag
    real(dp)::v0,h0,t0,tend,lo,hi,mid,flo,fhi,fmid,e,le,sw,ns,qnet, & !ag
         duration,dv,ef,lf,swf,nsf,full_flo,full_fhi !ag
    integer::it,rc !ag
    logical::full_bracket,needs_dryout !ag
    status=1;why='invalid shallow thermal state' !ag
    evap_vol=0._dp;atmo_j=0._dp;latent_j=0._dp;evap_sens_j=0._dp !ag
    v0=sum(st%volume(:,c,i));h0=sum(st%heat(:,c,i)) !ag
    if(v0<=0._dp.or.a<=0._dp.or.dt<=0._dp)return !ag
    t0=h0/(RHO*CP*v0) !ag
    if(.not.ieee_is_finite(t0).or.t0<0._dp.or.t0>45._dp)return !ag
    lo=0._dp;hi=45._dp !ag
    call residual(lo,0,flo,rc) !ag
    if(rc/=0)return !ag
    call residual(hi,0,fhi,rc) !ag
    if(rc/=0)return !ag
    full_flo=flo;full_fhi=fhi !ag Preserve full-step residual diagnostics.
    full_bracket=(flo<=0._dp.and.fhi>=0._dp) !ag
    needs_dryout=.false. !ag
    duration=dt !ag
    if(full_bracket)then !ag
       do it=1,68 !ag Monotone full-interval liquid root.
          mid=0.5_dp*(lo+hi) !ag
          call residual(mid,0,fmid,rc) !ag
          if(rc/=0)return !ag
          if(fmid>0._dp)then !ag
             hi=mid !ag
          else !ag
             lo=mid !ag
          endif !ag
          if(hi-lo<=1.e-10_dp)exit !ag
       enddo !ag
       tend=0.5_dp*(lo+hi) !ag
       call thermal_openwater_flux(met,i,tend,e,le,sw,ns,rc) !ag
       if(rc/=0)return !ag
       !ag Signed dv: evaporation positive; condensation negative.
       dv=e*a*dt/RHO !ag
       needs_dryout=(dv>v0) !ag
    else if(full_flo<=0._dp.and.full_fhi<0._dp)then !ag
       !ag Even if a full-interval liquid root is too hot, a tiny wet
       !ag compartment may have evaporated COMPLETELY before dt. Solve the
       !ag physical dry-out branch first, not the fictitious full-time flux.
       needs_dryout=.true. !ag
    else !ag
       call failure_detail('BELOW_ZERO') !ag Missing freezing/ice physics.
       return !ag
    endif !ag
    if(needs_dryout)then !ag
       !ag Solve end-of-wetting temperature and wet duration, conserving
       !ag water and enthalpy. No full-timestep radiation after dry-out.
       lo=0._dp;hi=45._dp !ag
       call residual(lo,1,flo,rc) !ag
       if(rc/=0)return !ag
       call residual(hi,1,fhi,rc) !ag
       if(rc/=0)return !ag
       if(flo>0._dp.or.fhi<0._dp)then !ag
          call failure_detail('DRYOUT_NO_LIQUID_ROOT') !ag
          return !ag
       endif !ag
       do it=1,68 !ag
          mid=0.5_dp*(lo+hi) !ag
          call residual(mid,1,fmid,rc) !ag
          if(rc/=0)return !ag
          if(fmid>0._dp)then !ag
             hi=mid !ag
          else !ag
             lo=mid !ag
          endif !ag
          if(hi-lo<=1.e-10_dp)exit !ag
       enddo !ag
       tend=0.5_dp*(lo+hi) !ag
       call thermal_openwater_flux(met,i,tend,e,le,sw,ns,rc) !ag
       if(rc/=0.or.e<=0._dp)then !ag
          call failure_detail('DRYOUT_NO_EVAPORATION') !ag
          return !ag
       endif !ag
       duration=RHO*v0/(e*a) !ag
       if(duration>dt*(1._dp+1.e-8_dp).or.duration<0._dp)then !ag
          call failure_detail('ABOVE_45') !ag No dry-out within dt.
          return !ag
       endif !ag
       duration=min(dt,duration);dv=v0 !ag
    endif !ag
    qnet=sw+ns-le !ag
    atmo_j=qnet*a*duration !ag
    latent_j=le*a*duration !ag
    evap_sens_j=RHO*CP*dv*tend !ag Signed sensible water enthalpy. !ag
    st%volume(:,c,i)=[max(0._dp,v0-dv),0._dp] !ag Includes condensation. !ag
    st%heat(:,c,i)=[RHO*CP*st%volume(1,c,i)*tend,0._dp] !ag
    if(abs(sum(st%heat(:,c,i))-h0-atmo_j+evap_sens_j)> & !ag
         3.e-9_dp*max(1._dp,abs(h0),abs(atmo_j),abs(evap_sens_j)))then !ag
       why='shallow implicit heat/evaporation conservation failed' !ag
       return !ag
    endif !ag
    evap_vol=dv !ag
    st%evap_flux(c,i)=RHO*dv/(a*dt) !ag
    st%latent_flux(c,i)=LV*st%evap_flux(c,i) !ag
    if(st%volume(1,c,i)>0._dp)then !ag
       st%mixed_depth(c,i)=st%volume(1,c,i)/a !ag
    else !ag
       st%mixed_depth(c,i)=MISSING !ag
    endif !ag
    status=0;why='ok' !ag
  contains !ag
    subroutine failure_detail(cause) !ag
      character(*),intent(in)::cause !ag
      !ag f0/f45 are energy residuals in joules, not temperature changes.
      write(why,'(a,7(a,es11.3))') trim(cause), & !ag
           ' T0_C=',t0,' V_m3=',v0,' A_m2=',a, & !ag
           ' dt_s=',dt,' Tair_K=',met%tair_k(i), & !ag
           ' f0_J=',full_flo,' f45_J=',full_fhi !ag
    end subroutine failure_detail !ag
    subroutine residual(tc,mode,f,code) !ag
      real(dp),intent(in)::tc !ag
      integer,intent(in)::mode !ag 0 full-step; 1 drying-time heat balance.
      real(dp),intent(out)::f !ag
      integer,intent(out)::code !ag
      call thermal_openwater_flux(met,i,tc,ef,lf,swf,nsf,code) !ag
      f=0._dp !ag
      if(code/=0)return !ag
      if(mode==0)then !ag
         f=RHO*CP*v0*(tc-t0)-dt*a*(swf+nsf-lf) !ag
      else !ag
         f=CP*ef*(tc-t0)-(swf+nsf-lf) !ag
      endif !ag
    end subroutine residual !ag
  end subroutine thermal_implicit_shallow !ag

  !ag Edge donor/receiver are explicit IDs, 0 means external boundary.
  !ag edge volumes are POSITIVE; reverse flows reverse IDs. This avoids
  !ag stale direction assumptions under local inertial/backwater conditions.
  !ag river_to_flood is a signed internal transfer AFTER HyMAP hypsometry.
  !ag The caller must expose actual water transfers incl. reservoirs/urban
  !ag operation: unexplained hydraulic changes cause a hard error.
  subroutine thermal_advance(st,dt,oldwater,newwater,lateral_m3,lateral_t, &
       evap_m3,area,depth,velocity,river_to_flood,donor,receiver,edge_comp, &
       edge_m3,boundary_t,met,budget,status,why,implicit_shallow,adaptive_evap_m3, & !ag
       staging_roundoff_m3,skip_surface_flux,mpi_links) !ag
    type(thermal_state),intent(inout)::st
    real(dp),intent(in)::dt,oldwater(:,:),newwater(:,:),lateral_m3(:,:),lateral_t(:,:), &
         evap_m3(:,:),area(:,:),depth(:,:),velocity(:,:),river_to_flood(:), &
         edge_m3(:),boundary_t(:)
    integer,intent(in)::donor(:),receiver(:),edge_comp(:)
    type(thermal_meteorology),intent(in)::met
    type(energy_budget),intent(out)::budget
    integer,intent(out)::status
    character(*),intent(out)::why
    logical,intent(in),optional::skip_surface_flux !ag Full inland physics handles it separately.
    type(thermal_mpi_edges),intent(in),optional::mpi_links !ag
    logical,intent(in),optional::implicit_shallow !ag Opt-in only for new shallow pilot.
    real(dp),intent(out),optional::adaptive_evap_m3(:,:) !ag Actual integrated loss [m3].
    real(dp),intent(in),optional::staging_roundoff_m3(:,:) !ag Bounded native stage rounding [m3].
    logical::use_implicit !ag
    real(dp)::shallow_evap,shallow_atmo,shallow_latent,shallow_sensible !ag
    character(256)::shallow_why !ag
    real(dp),allocatable::outvol(:,:),packetv(:,:,:),packeth(:,:,:)
    real(dp),allocatable::fwd_send(:,:,:),rev_send(:,:,:), & !ag
         fwd_recv(:,:,:),rev_recv(:,:,:) !ag
    real(dp)::mpe_v,mpe_h !ag
    integer::mpi_status !ag
    character(256)::mpi_why !ag
    real(dp)::v,h(2),vout(2),t,sw,ns,le,e,penetrate,diff,tot
    real(dp)::mass_scale,roundtol,fraction,heat_before !ag Precision-limited mass projection
    real(dp)::stage_delta,edge_net !ag Explicit stage-rounding and network diagnostics.
    real(dp)::roundoff_v_layer(2),roundoff_h_layer(2) !ag
    real(dp)::t_before_flux !ag Preserve premixing temperature for failures.
    integer::n,ne,i,c,j,k,rc
    budget=energy_budget();status=1;why='invalid thermal step'
    use_implicit=.false. !ag
    if(present(implicit_shallow))use_implicit=implicit_shallow !ag
    if(use_implicit.and..not.present(adaptive_evap_m3))then !ag
       why='shallow implicit step needs actual evaporation output';return !ag
    endif !ag
    if(present(adaptive_evap_m3))then !ag
       if(any(shape(adaptive_evap_m3)/=shape(newwater)))return !ag
       adaptive_evap_m3=0._dp !ag
    endif !ag
    if(present(staging_roundoff_m3))then !ag
       if(any(shape(staging_roundoff_m3)/=shape(newwater)))return !ag
       if(.not.all(ieee_is_finite(staging_roundoff_m3)))return !ag
    endif !ag
    if(.not.allocated(st%volume).or..not.allocated(st%heat))return
    n=size(st%volume,3);ne=size(donor)
    if(any(shape(st%volume)/=[2,2,n]).or.any(shape(st%heat)/=[2,2,n]))return
    if(any(shape(oldwater)/=[2,n]).or.any(shape(newwater)/=[2,n]).or. &
       any(shape(lateral_m3)/=[2,n]).or.any(shape(lateral_t)/=[2,n]).or. &
       any(shape(evap_m3)/=[2,n]).or.any(shape(area)/=[2,n]).or. &
       any(shape(depth)/=[2,n]).or.any(shape(velocity)/=[2,n]))return
    if(size(river_to_flood)/=n.or.size(receiver)/=ne.or.size(edge_comp)/=ne.or. &
       size(edge_m3)/=ne.or.size(boundary_t)/=ne)return
    if(dt<=0._dp.or..not.thermal_valid_met(met,n))return
    if(.not.all(ieee_is_finite(oldwater)).or..not.all(ieee_is_finite(newwater)).or. &
       .not.all(ieee_is_finite(lateral_m3)).or..not.all(ieee_is_finite(evap_m3)).or. &
       .not.all(ieee_is_finite(area)).or..not.all(ieee_is_finite(depth)).or. &
       .not.all(ieee_is_finite(velocity)).or..not.all(ieee_is_finite(river_to_flood)).or. &
       .not.all(ieee_is_finite(edge_m3)))return
    if(any(oldwater<0._dp).or.any(newwater<0._dp).or. & !ag Signed atmospheric exchange is permitted.
       any(area<0._dp).or.any(depth<0._dp).or.any(edge_m3<0._dp))return
    if(any(donor<0).or.any(donor>n).or.any(receiver<0).or.any(receiver>n).or. &
       any(donor==receiver).or.any(edge_comp<1).or.any(edge_comp>2))return
    if(any(boundary_t<0._dp).or.any(boundary_t>45._dp))return
    if(any(lateral_m3>0._dp.and.(lateral_t<0._dp.or.lateral_t>45._dp)))return
    do i=1,n
       do c=1,2
          v=sum(st%volume(:,c,i))
          if(abs(v-oldwater(c,i))>TOL*max(1._dp,oldwater(c,i)))then
             write(why,'(a,i0,a,i0)')'old-volume mismatch at ',i,' compartment ',c;return
          endif
       enddo
    enddo
    budget%initial_j=sum(st%heat)
    allocate(outvol(2,n),packetv(2,ne,1),packeth(2,ne,1))
    outvol=0._dp;packetv=0._dp;packeth=0._dp
    !ag Lateral runoff and managed withdrawals (signed) take sensible heat.
    do i=1,n
       do c=1,2
          v=lateral_m3(c,i)
          if(v>=0._dp)then
             h(1)=RHO*CP*v*lateral_t(c,i);h(2)=0._dp
             call give(st,c,i,[v,0._dp],h);budget%runoff_j=budget%runoff_j+h(1)
          else
             call take(st,c,i,-v,vout,h,rc)
             if(rc/=0)then
                why='lateral withdrawal exceeds storage';return
             endif
             budget%withdrawn_j=budget%withdrawn_j+sum(h)
          endif
          if(evap_m3(c,i)>=0._dp)then !ag Evaporation takes mass and sensible heat.
             call take(st,c,i,evap_m3(c,i),vout,h,rc)
             if(rc/=0)then
                why='evaporation exceeds storage';return
             endif
             budget%evap_sensible_j=budget%evap_sensible_j+sum(h)
          else !ag Condensation: signed latent flux heats newly deposited water.
             if(sum(st%volume(:,c,i))<=0._dp)then !ag
                why='condensation needs an existing wet surface';return !ag
             endif !ag
             t=temperature(st,1,c,i) !ag Condensate thermal equilibrium at surface.
             if(.not.ieee_is_finite(t).or.t<0._dp.or.t>45._dp)then !ag
                why='condensation surface temperature is invalid';return !ag
             endif !ag
             v=-evap_m3(c,i) !ag Positive deposited volume.
             call give(st,c,i,[v,0._dp],[RHO*CP*v*t,0._dp]) !ag
             budget%evap_sensible_j=budget%evap_sensible_j-RHO*CP*v*t !ag
          endif !ag
       enddo
    enddo
    !ag Explicit signed redistribution, transfers the donor's layer enthalpy.
    do i=1,n
       if(river_to_flood(i)>0._dp)then
          call take(st,RIVER,i,river_to_flood(i),vout,h,rc)
          if(rc/=0)then
             why='river-to-flood transfer exceeds storage';return
          endif
          call give(st,FLOOD,i,vout,h)
       else if(river_to_flood(i)<0._dp)then
          call take(st,FLOOD,i,-river_to_flood(i),vout,h,rc)
          if(rc/=0)then
             why='flood-to-river transfer exceeds storage';return
          endif
          call give(st,RIVER,i,vout,h)
       endif
    enddo
    !ag HYMAP3_calc_fldstg_lev uses REAL32 storage, and independently
    !ag rounds the two post-repartition compartment volumes. Represent its
    !ag explicitly verified small total residual in the LARGER compartment
    !ag before network advection. Preserve layer temperatures and account
    !ag for this numerical mass/enthalpy adjustment in the energy ledger.
    if(present(staging_roundoff_m3))then !ag
       do i=1,n !ag
          do c=1,2 !ag
             stage_delta=staging_roundoff_m3(c,i) !ag
             if(stage_delta==0._dp)cycle !ag
             tot=sum(st%volume(:,c,i)) !ag
             if(tot<=0._dp.or.tot+stage_delta<0._dp)then !ag
                why='stage rounding correction lacks a thermal donor';return !ag
             endif !ag
             heat_before=sum(st%heat(:,c,i)) !ag
             if(stage_delta>0._dp)then !ag
                roundoff_v_layer=st%volume(:,c,i)*stage_delta/tot !ag
                roundoff_h_layer=st%heat(:,c,i)*stage_delta/tot !ag
                call give(st,c,i,roundoff_v_layer,roundoff_h_layer) !ag
             else !ag
                call take(st,c,i,-stage_delta,roundoff_v_layer,roundoff_h_layer,rc) !ag
                if(rc/=0)then !ag
                   why='stage rounding withdrawal exceeded available storage';return !ag
                endif !ag
             endif !ag
             budget%roundoff_water_m3=budget%roundoff_water_m3+abs(stage_delta) !ag
             budget%roundoff_enthalpy_j=budget%roundoff_enthalpy_j+ & !ag
                  sum(st%heat(:,c,i))-heat_before !ag
          enddo !ag
       enddo !ag
    endif !ag
    !ag Prepare all cross-rank parcels after local lateral inflow and
    !ag hypsometry, BEFORE any simultaneous edge withdrawals. Signed
    !ag reverse links withdraw from the downstream donor.
    if(present(mpi_links))then !ag
       allocate(fwd_send(4,2,size(mpi_links%out_src)), & !ag
            rev_send(4,2,size(mpi_links%in_dst)), & !ag
            fwd_recv(4,2,size(mpi_links%in_dst)), & !ag
            rev_recv(4,2,size(mpi_links%out_src))) !ag
       call HYMAP3_ModelE_prepare_crossrank(st%volume,st%heat, & !ag
            mpi_links%out_src,mpi_links%in_dst, & !ag
            mpi_links%out_qdt,mpi_links%in_qdt, & !ag
            fwd_send,rev_send,mpi_status,mpi_why) !ag
       if(mpi_status/=0)then !ag
          why='MPI donor pack: '//trim(mpi_why);return !ag
       endif !ag
       !ag Check all outgoing edges together: local and MPI edges compete
       !ag for the SAME donor water, not separate availability budgets.
       outvol=0._dp !ag Reuse allocated donor-volume workspace.
       do j=1,ne !ag
          if(donor(j)>0)outvol(edge_comp(j),donor(j))= & !ag
               outvol(edge_comp(j),donor(j))+edge_m3(j) !ag
       enddo !ag
       do j=1,size(mpi_links%out_src) !ag
          i=mpi_links%out_src(j) !ag
          do c=1,2 !ag
             outvol(c,i)=outvol(c,i)+max(0._dp,mpi_links%out_qdt(c,j)) !ag
          enddo !ag
       enddo !ag
       do j=1,size(mpi_links%in_dst) !ag
          i=mpi_links%in_dst(j) !ag
          do c=1,2 !ag
             outvol(c,i)=outvol(c,i)+max(0._dp,-mpi_links%in_qdt(c,j)) !ag
          enddo !ag
       enddo !ag
       do i=1,n !ag
          do c=1,2 !ag
             if(outvol(c,i)>sum(st%volume(:,c,i)) + & !ag
                  8._dp*real(epsilon(1._real32),dp)*max(1._dp,outvol(c,i)))then !ag
                why='combined local/MPI donor withdrawals exceed water';return !ag
             endif !ag
          enddo !ag
       enddo !ag
       outvol=0._dp !ag Reset before local edge withdrawals.
    endif !ag
    !ag Simultaneous outgoing edge abstraction prevents edge-order artifacts.
    do j=1,ne
       if(donor(j)>0)outvol(edge_comp(j),donor(j))= &
            outvol(edge_comp(j),donor(j))+edge_m3(j)
    enddo
    do i=1,n
       do c=1,2
          if(outvol(c,i)<=0._dp)cycle
          call take(st,c,i,outvol(c,i),vout,h,rc)
          if(rc/=0)then
             why='outgoing edge abstraction exceeds storage';return
          endif
          do j=1,ne
             if(donor(j)==i.and.edge_comp(j)==c.and.edge_m3(j)>0._dp)then
                packetv(:,j,1)=vout*edge_m3(j)/outvol(c,i)
                packeth(:,j,1)=h*edge_m3(j)/outvol(c,i)
             endif
          enddo
       enddo
    enddo
    do j=1,ne
       if(edge_m3(j)<=0._dp)cycle
       c=edge_comp(j)
       if(donor(j)==0)then
          packetv(:,j,1)=[edge_m3(j),0._dp]
          packeth(:,j,1)=[RHO*CP*edge_m3(j)*boundary_t(j),0._dp]
          budget%boundary_j=budget%boundary_j+sum(packeth(:,j,1))
       endif
       if(receiver(j)>0)then
          call give(st,c,receiver(j),packetv(:,j,1),packeth(:,j,1))
       else
          budget%outlet_j=budget%outlet_j+sum(packeth(:,j,1))
       endif
    enddo
    if(present(mpi_links))then !ag
       call HYMAP3_ModelE_network_exchange_packets(mpi_links%comm, & !ag
            mpi_links%out_count,mpi_links%out_off, & !ag
            mpi_links%in_count,mpi_links%in_off, & !ag
            fwd_send,rev_send,fwd_recv,rev_recv,mpi_status,mpi_why) !ag
       if(mpi_status/=0)then !ag
          why='MPI exchange: '//trim(mpi_why);return !ag
       endif !ag
       !ag Each rank treats MPI sends as outgoing boundary enthalpy, and
       !ag MPI receives as incoming boundary enthalpy. Globally these cancel.
       call HYMAP3_ModelE_packet_totals(fwd_send,mpe_v,mpe_h) !ag
       budget%outlet_j=budget%outlet_j+mpe_h !ag
       call HYMAP3_ModelE_packet_totals(rev_send,mpe_v,mpe_h) !ag
       budget%outlet_j=budget%outlet_j+mpe_h !ag
       call HYMAP3_ModelE_packet_totals(fwd_recv,mpe_v,mpe_h) !ag
       budget%boundary_j=budget%boundary_j+mpe_h !ag
       call HYMAP3_ModelE_packet_totals(rev_recv,mpe_v,mpe_h) !ag
       budget%boundary_j=budget%boundary_j+mpe_h !ag
       call HYMAP3_ModelE_commit_crossrank(st%volume,st%heat, & !ag
            mpi_links%out_src,mpi_links%in_dst, & !ag
            fwd_send,rev_send,fwd_recv,rev_recv,mpi_status,mpi_why) !ag
       if(mpi_status/=0)then !ag
          why='MPI packet commit: '//trim(mpi_why);return !ag
       endif !ag
    endif !ag
    !ag Verify actual HyMAP storage; NEVER invent missing mass/heat.
    do i=1,n
       do c=1,2
          tot=sum(st%volume(:,c,i));diff=newwater(c,i)-tot
          budget%max_water_error_m3=max(budget%max_water_error_m3,abs(diff))
          !ag HyMAP uses REAL32 storage and REAL32 arithmetic for its
          !ag hydraulic fluxes. The thermal ledger uses REAL64, so a
          !ag few REAL32 rounding units are expected, especially where
          !ag opposing inflow/outflow and river/flood exchanges cancel.
          !ag Bound the discrepancy by the scale of ACTUAL known inputs,
          !ag not by a fixed m3 offset or unconstrained hidden inflow.
          mass_scale=max(1._dp,abs(oldwater(c,i)),abs(newwater(c,i)), & !ag
               abs(lateral_m3(c,i)),abs(evap_m3(c,i)),abs(river_to_flood(i))) !ag
          do j=1,ne !ag
             if(edge_comp(j)/=c)cycle !ag
             if(donor(j)==i.or.receiver(j)==i) & !ag
                  mass_scale=max(mass_scale,abs(edge_m3(j))) !ag
          enddo !ag
          roundtol=8._dp*real(epsilon(1._real32),dp)*mass_scale !ag
          if(abs(diff)>roundtol)then !ag
             edge_net=0._dp !ag Diagnose whether remaining error is a hydraulic flux issue.
             do j=1,ne !ag
                if(edge_comp(j)/=c)cycle !ag
                if(receiver(j)==i)edge_net=edge_net+edge_m3(j) !ag
                if(donor(j)==i)edge_net=edge_net-edge_m3(j) !ag
             enddo !ag
             stage_delta=0._dp !ag
             if(present(staging_roundoff_m3))stage_delta=staging_roundoff_m3(c,i) !ag
             write(why,'(a,i0,a,i0,7(a,es12.4))') & !ag
                  'untracked water at cell ',i,' compartment ',c, & !ag
                  ' diff_m3=',diff,' allowance_m3=',roundtol, & !ag
                  ' hydraulic_volume_m3=',newwater(c,i), & !ag
                  ' stage_roundoff_m3=',stage_delta, & !ag
                  ' old_m3=',oldwater(c,i),' lateral_m3=',lateral_m3(c,i), & !ag
                  ' edge_net_m3=',edge_net !ag
             return !ag
          endif !ag
          !ag Align both layers with the EXACT hydraulic REAL32 storage.
          !ag This is a tracked numerical projection, NOT extra runoff.
          !ag Rescale enthalpy with volume, retaining layer temperature.
          if(diff/=0._dp)then !ag
             if(tot<=0._dp.and.newwater(c,i)>0._dp)then !ag
                why='untracked newly wetted cell has no thermal donor';return !ag
             endif !ag
             heat_before=sum(st%heat(:,c,i)) !ag
             if(tot>0._dp)then !ag
                fraction=newwater(c,i)/tot !ag
                st%volume(:,c,i)=st%volume(:,c,i)*fraction !ag
                st%heat(:,c,i)=st%heat(:,c,i)*fraction !ag
             endif !ag
             budget%roundoff_water_m3=budget%roundoff_water_m3+abs(diff) !ag
             budget%roundoff_enthalpy_j=budget%roundoff_enthalpy_j+ & !ag
                  sum(st%heat(:,c,i))-heat_before !ag
             tot=sum(st%volume(:,c,i)) !ag
          endif !ag
          if(tot<=0._dp)then
             st%evap_flux(c,i)=MISSING
             st%latent_flux(c,i)=MISSING
             st%mixed_depth(c,i)=MISSING
             cycle
          endif
          if(area(c,i)==0._dp)then !ag HyMAP may report zero wet area during wetting transitions.
             !ag Retain volume/enthalpy and all routed transfers; A=0 implies
             !ag zero atmospheric heat and evaporation for this substep.
             !ag Track positive wet volume so persistent geometry inconsistencies
             !ag remain identifiable rather than being silently concealed.
             budget%no_surface_wet_count=budget%no_surface_wet_count+1 !ag
             budget%no_surface_wet_max_m3=max(budget%no_surface_wet_max_m3,tot) !ag
             st%evap_flux(c,i)=MISSING !ag No defined W/m2 flux without an area.
             st%latent_flux(c,i)=MISSING !ag
             st%mixed_depth(c,i)=MISSING !ag
             cycle !ag
          endif
          if(present(skip_surface_flux))then !ag
             if(skip_surface_flux)then !ag
                call thermal_remix(st,c,i,area(c,i),depth(c,i),velocity(c,i),dt,rc) !ag
                if(rc/=0)then !ag
                   write(why,'(a,i0,a,i0,a,i0)') & !ag
                        'full ModelE vertical mixing failed cell=',i,' comp=',c,' status=',rc !ag
                   return !ag
                endif !ag
                st%mixed_depth(c,i)=st%volume(1,c,i)/ & !ag
                     max(1.e-12_dp,tot)*max(0._dp,depth(c,i)) !ag
                cycle !ag All surface/phase/bed physics in full solver.
             endif !ag
          endif !ag
          if(use_implicit)then !ag
             if(tot/area(c,i)<=SHALLOW_IMPLICIT_DEPTH.and.evap_m3(c,i)==0._dp)then !ag
                !ag Do not recompute evaporation already predicted for a deep-water step.
                call thermal_implicit_shallow(st,met,i,c,area(c,i),dt, & !ag
                     shallow_evap,shallow_atmo,shallow_latent, & !ag
                     shallow_sensible,rc,shallow_why) !ag
                if(rc/=0)then !ag
                   write(why,'(a,i0,a,i0,2a)')'shallow cell=',i, & !ag
                        ' comp=',c,': ',trim(shallow_why) !ag
                   return !ag
                endif !ag
                adaptive_evap_m3(c,i)=shallow_evap !ag
                budget%atmospheric_j=budget%atmospheric_j+shallow_atmo !ag
                budget%latent_j=budget%latent_j+shallow_latent !ag
                budget%evap_sensible_j=budget%evap_sensible_j+shallow_sensible !ag
                cycle !ag
             endif !ag
          endif !ag
          t=temperature(st,1,c,i)
          if(t<=MISSING)then
             why='upper thermal layer is dry';return
          endif
          t_before_flux=t !ag Capture temperature before atmosphere and mixing.
          call thermal_openwater_flux(met,i,t,e,le,sw,ns,rc)
          if(rc/=0)then
             why='open-water surface flux failed';return
          endif
          !ag Negative e is allowed; the latent term is based on the
          !ag signed mass actually transferred by the hydraulic caller.
          !ag Actual hydraulic evaporation is predicted at the start of
          !ag the routing step; calculate latent heat from THAT exact mass,
          !ag not a recomputed post-routing aerodynamic flux.
          le=LV*RHO*evap_m3(c,i)/(area(c,i)*dt)
          !ag Latent cooling + solar/LW/sensible; sensible enthalpy of the
          !ag removed water was already removed in the water transport step.
          v=dt*area(c,i)*(ns-le)
          penetrate=0._dp
          if(st%volume(2,c,i)>0._dp) &
               penetrate=exp(-max(st%volume(1,c,i),0._dp)/(area(c,i)*ZETA))
          st%heat(1,c,i)=st%heat(1,c,i)+v+dt*area(c,i)*sw*(1._dp-penetrate)
          st%heat(2,c,i)=st%heat(2,c,i)+dt*area(c,i)*sw*penetrate
          st%evap_flux(c,i)=RHO*evap_m3(c,i)/(area(c,i)*dt)
          st%latent_flux(c,i)=le
          budget%latent_j=budget%latent_j+dt*area(c,i)*le
          budget%atmospheric_j=budget%atmospheric_j+dt*area(c,i)*(ns+sw-le)
          call thermal_remix(st,c,i,area(c,i),depth(c,i),velocity(c,i),dt,rc)
          if(rc/=0)then !ag Report exact failed reach/compartment, not a generic error.
             write(why,'(a,i0,a,i0,a,i0,a,es12.4,a,es12.4,a,es12.4)') & !ag
                  'ModelE remix status=',rc,' cell=',i,' comp=',c, & !ag
                  ' depth_m=',depth(c,i),' vol_m3=',tot,' area_m2=',area(c,i) !ag
             return !ag
          endif !ag
          !ag For newly wetted cells the hydraulic depth may still be zero.
          st%mixed_depth(c,i)=merge(depth(c,i),tot/area(c,i),depth(c,i)>0._dp)* & !ag
               st%volume(1,c,i)/max(tot,1.e-12_dp) !ag
          do k=1,2
             if(st%volume(k,c,i)<=0._dp)cycle
             t=temperature(st,k,c,i)
             if(.not.ieee_is_finite(t).or.t<0._dp.or.t>45._dp)then
                !ag Expose both overcooling and overheating before changing physics.
                !ag T_before_flux and Qnet are diagnostic, not a new heat source.
                write(why,'(a,i0,a,i0,a,i0,8(a,es12.4))') & !ag
                     'ModelE T limit cell=',i,' comp=',c,' layer=',k, & !ag
                     ' T_C=',t,' Tprev_C=',t_before_flux, & !ag
                     ' V_m3=',sum(st%volume(:,c,i)), & !ag
                     ' A_m2=',area(c,i),' dt_s=',dt, & !ag
                     ' Qnet_Wm2=',ns+sw-le,' SW_Wm2=',sw, & !ag
                     ' Tair_K=',met%tair_k(i) !ag
                return !ag
             endif
          enddo
       enddo
    enddo
    budget%final_j=sum(st%heat)
    budget%conservation_residual_j=budget%final_j-budget%initial_j-budget%runoff_j+ &
         budget%withdrawn_j-budget%boundary_j+budget%outlet_j+ &
         budget%evap_sensible_j-budget%atmospheric_j- & !ag
         budget%roundoff_enthalpy_j !ag Explicitly account for numerical projection.
    if(abs(budget%conservation_residual_j)>1.e-9_dp* &
       max(1._dp,abs(budget%initial_j),abs(budget%final_j)))then
       why='thermal energy residual exceeds conservation tolerance';return
    endif
    status=0;why='ok'
  end subroutine

  !ag TEMPORARY runoff enthalpy proxy, not closed with Noah-MP soil budget.
  subroutine thermal_noah_runoff_temperature(tsurf_k,tdeep_k,snowmelt_frac,ts_c,tb_c,status)
    real(dp),intent(in)::tsurf_k,tdeep_k,snowmelt_frac
    real(dp),intent(out)::ts_c,tb_c
    integer,intent(out)::status
    status=1;ts_c=MISSING;tb_c=MISSING
    if(.not.ieee_is_finite(tsurf_k).or..not.ieee_is_finite(tdeep_k))return
    if(tsurf_k<ZERO_K.or.tdeep_k<ZERO_K.or.snowmelt_frac<0._dp.or.snowmelt_frac>1._dp)return
    ts_c=max(0._dp,(1._dp-snowmelt_frac)*(tsurf_k-ZERO_K))
    tb_c=max(0._dp,tdeep_k-ZERO_K);status=0
  end subroutine
end module HYMAP3_thermal_kernel
