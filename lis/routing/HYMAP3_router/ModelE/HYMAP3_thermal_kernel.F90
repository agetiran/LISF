!ag(22Dec2026) CUMULATIVE ModelE/HyMAP thermal kernel; no pre-existing patch required.
!ag Hydraulics authoritative; four conserved V/H states; water loss calculated
!ag here MUST also be applied exactly once by HyMAP hydraulic driver.
module HYMAP3_thermal_kernel
  use, intrinsic :: iso_fortran_env, only: real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use HYMAP_MODELE_LAKES_ADAPT, only: LKMIX
  implicit none
  private
  integer,parameter,public :: dp=real64,RIVER=1,FLOOD=2
  real(dp),parameter,public :: RHO=1000._dp,CP=4185._dp,ZERO_K=273.15_dp,MISSING=-9999._dp
  real(dp),parameter :: G=9.80665_dp,ALPHA=2.1e-4_dp,RIC=0.25_dp
  real(dp),parameter :: SIGMA=5.670374419e-8_dp,LV=2.501e6_dp,EPSW=0.97_dp
  real(dp),parameter :: CE=1.3e-3_dp,CH=1.3e-3_dp,CPA=1004._dp,ALBEDO=0.08_dp
  real(dp),parameter :: ZETA=0.35_dp,HCRIT=1._dp,UCRIT=0.15_dp,TOL=1.e-8_dp
  type,public :: thermal_state
     real(dp),allocatable :: volume(:,:,:),heat(:,:,:) ! (upper/deep,river/flood,cell); m3,J
     real(dp),allocatable :: evap_flux(:,:),latent_flux(:,:),mixed_depth(:,:) ! (river/flood,cell)
  end type
  type,public :: thermal_meteorology
     real(dp),allocatable :: tair_k(:),qair(:),psurf_pa(:),wind_ms(:),swdown(:),lwdown(:)
  end type
  type,public :: energy_budget
     real(dp)::initial_j=0,final_j=0,runoff_j=0,withdrawn_j=0
     real(dp)::boundary_j=0,outlet_j=0,evap_sensible_j=0,atmospheric_j=0
     real(dp)::latent_j=0,conservation_residual_j=0,max_water_error_m3=0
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
    thermal_valid_met=.true.
  end function

  !ag PROVISIONAL bulk aerodynamic evaporation, not ModelE ATMOCN driver.
  !ag Calculated from upper WATER temperature, NOT Noah-MP PET or land ET.
  !ag Zero-wind gustiness and coefficients require validation/calibration.
  !ag Outputs signed latent heat W/m2 and kg/m2/s: condensation allowed
  !ag physically, but the v0.3 mass coupler rejects negative flux until
  !ag a condensation-to-surface-water sink/source is implemented.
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
  subroutine thermal_predict_evaporation(st,met,area,dt,evap_m3,flux_kgm2s,latent_wm2,status,why)
    type(thermal_state),intent(in)::st
    type(thermal_meteorology),intent(in)::met
    real(dp),intent(in)::area(:,:),dt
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
    do i=1,n
       do c=1,2
          v=sum(st%volume(:,c,i))
          if(v<=0._dp)cycle
          if(area(c,i)<=0._dp)then
             why='water exists but open-water area is missing';return
          endif
          t=temperature(st,1,c,i)
          if(t<=MISSING)then
             why='upper water temperature is missing';return
          endif
          call thermal_openwater_flux(met,i,t,e,le,sw,ns,rc)
          if(rc/=0)then
             why='cannot calculate open-water flux';return
          endif
          if(e<0._dp)then
             why='condensation is not implemented; cannot silently clip negative evaporation';return
          endif
          evap_m3(c,i)=e*area(c,i)*dt/RHO
          if(evap_m3(c,i)>v)then
             why='predicted evaporation exceeds available water';return
          endif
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
    real(dp)::total,t1,t2,z,v1,m(2),e(2),heat_tot
    status=1;total=sum(st%volume(:,c,i));heat_tot=sum(st%heat(:,c,i))
    if(total<=0._dp)then
       st%volume(:,c,i)=0._dp;st%heat(:,c,i)=0._dp;status=0;return
    endif
    if(h<=0._dp.or.area<=0._dp)return
    if(.not.thermal_two_layers(h,u))then
       st%volume(1,c,i)=total;st%volume(2,c,i)=0._dp
       st%heat(1,c,i)=heat_tot;st%heat(2,c,i)=0._dp
       status=0;return
    endif
    if(st%volume(2,c,i)<=0._dp.or.st%volume(1,c,i)<=0._dp)then
       !ag Splitting a fully mixed column never changes total enthalpy.
       z=mixed_depth(h,u,0._dp);v1=total*z/h
       st%volume(1,c,i)=v1;st%volume(2,c,i)=total-v1
       st%heat(1,c,i)=heat_tot*v1/total;st%heat(2,c,i)=heat_tot-st%heat(1,c,i)
    endif
    t1=temperature(st,1,c,i);t2=temperature(st,2,c,i)
    z=mixed_depth(h,u,max(0._dp,t1-t2))
    m=RHO*st%volume(:,c,i)/area;e=st%heat(:,c,i)/area
    call LKMIX(m,e,h,0._dp,0._dp,dt,z) !ag original ModelE mixing adapted for dynamic MINMLD
    st%volume(:,c,i)=m*area/RHO;st%heat(:,c,i)=e*area
    if(any(st%volume(:,c,i)<-1.e-10_dp))return
    if(abs(sum(st%heat(:,c,i))-heat_tot)>1.e-10_dp*max(1._dp,abs(heat_tot)))return
    status=0
  end subroutine

  !ag Edge donor/receiver are explicit IDs, 0 means external boundary.
  !ag edge volumes are POSITIVE; reverse flows reverse IDs. This avoids
  !ag stale direction assumptions under local inertial/backwater conditions.
  !ag river_to_flood is a signed internal transfer AFTER HyMAP hypsometry.
  !ag The caller must expose actual water transfers incl. reservoirs/urban
  !ag operation: unexplained hydraulic changes cause a hard error.
  subroutine thermal_advance(st,dt,oldwater,newwater,lateral_m3,lateral_t, &
       evap_m3,area,depth,velocity,river_to_flood,donor,receiver,edge_comp, &
       edge_m3,boundary_t,met,budget,status,why)
    type(thermal_state),intent(inout)::st
    real(dp),intent(in)::dt,oldwater(:,:),newwater(:,:),lateral_m3(:,:),lateral_t(:,:), &
         evap_m3(:,:),area(:,:),depth(:,:),velocity(:,:),river_to_flood(:), &
         edge_m3(:),boundary_t(:)
    integer,intent(in)::donor(:),receiver(:),edge_comp(:)
    type(thermal_meteorology),intent(in)::met
    type(energy_budget),intent(out)::budget
    integer,intent(out)::status
    character(*),intent(out)::why
    real(dp),allocatable::outvol(:,:),packetv(:,:,:),packeth(:,:,:)
    real(dp)::v,h(2),vout(2),t,sw,ns,le,e,penetrate,diff,tot
    integer::n,ne,i,c,j,k,rc
    budget=energy_budget();status=1;why='invalid thermal step'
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
    if(any(oldwater<0._dp).or.any(newwater<0._dp).or.any(evap_m3<0._dp).or. &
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
          call take(st,c,i,evap_m3(c,i),vout,h,rc)
          if(rc/=0)then
             why='evaporation exceeds storage';return
          endif
          budget%evap_sensible_j=budget%evap_sensible_j+sum(h)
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
    !ag Verify actual HyMAP storage; NEVER invent missing mass/heat.
    do i=1,n
       do c=1,2
          tot=sum(st%volume(:,c,i));diff=newwater(c,i)-tot
          budget%max_water_error_m3=max(budget%max_water_error_m3,abs(diff))
          if(abs(diff)>TOL*max(1._dp,tot,newwater(c,i)))then
             write(why,'(a,i0,a,i0,a,es12.4)')'untracked water at cell ',i, &
                  ' compartment ',c,': ',diff;return
          endif
          if(tot<=0._dp)then
             st%evap_flux(c,i)=MISSING
             st%latent_flux(c,i)=MISSING
             st%mixed_depth(c,i)=MISSING
             cycle
          endif
          if(area(c,i)<=0._dp)then
             why='wet storage has no wet surface area';return
          endif
          t=temperature(st,1,c,i)
          if(t<=MISSING)then
             why='upper thermal layer is dry';return
          endif
          call thermal_openwater_flux(met,i,t,e,le,sw,ns,rc)
          if(rc/=0)then
             why='open-water surface flux failed';return
          endif
          if(e<0._dp)then
             why='condensation not supported in v0.3';return
          endif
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
          if(rc/=0)then
             why='ModelE mixed-layer remapping failed';return
          endif
          st%mixed_depth(c,i)=depth(c,i)*st%volume(1,c,i)/max(tot,1.e-12_dp)
          do k=1,2
             if(st%volume(k,c,i)<=0._dp)cycle
             t=temperature(st,k,c,i)
             if(.not.ieee_is_finite(t).or.t<0._dp.or.t>45._dp)then
                why='liquid temperature out of bounds; ice physics missing';return
             endif
          enddo
       enddo
    enddo
    budget%final_j=sum(st%heat)
    budget%conservation_residual_j=budget%final_j-budget%initial_j-budget%runoff_j+ &
         budget%withdrawn_j-budget%boundary_j+budget%outlet_j+ &
         budget%evap_sensible_j-budget%atmospheric_j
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
