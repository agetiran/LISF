!ag ModelE-derived inland water energy: conserved enthalpy, liquid/ice/snow,
!ag nonlinear surface exchange, vertical lake mixing (in thermal kernel),
!ag and a finite-capacity conductive bed. No sea-ice or ocean dependency.
!ag Ice and snow volumes are liquid-water equivalents [m3]; all heat [J]
!ag is referenced to liquid water at 0 degrees C. Frozen-water enthalpy
!ag includes -rho*Lf*V, so phase conversion never manufactures heat.
module HYMAP3_ModelE_fullPhysicsMod !ag
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite !ag
  use HYMAP3_thermal_kernel, only: dp,RHO,CP,ZERO_K,thermal_state,thermal_meteorology !ag
  implicit none !ag
  private !ag
  real(dp),parameter :: LF=3.34e5_dp, LV=2.501e6_dp, CI=2100._dp !ag
  real(dp),parameter :: SB=5.670374419e-8_dp, EPS=0.97_dp !ag
  real(dp),parameter :: CPA=1004._dp, CE=1.3e-3_dp, CH=1.3e-3_dp !ag
  real(dp),parameter :: CVBED=2.2e6_dp, DZBED=0.25_dp, KBED=1.5_dp !ag
  real(dp),parameter :: KBOT=0.15_dp, DEEP_T_C=8._dp, RHOICE=917._dp, RHOSNOW=300._dp !ag
  real(dp),parameter :: KICE=2.2_dp, KSNOW=0.30_dp !ag
  public :: HYMAP3_ModelE_full_step, HYMAP3_ModelE_phase_partition !ag
contains !ag
  !ag Equilibrium phase partition with continuous enthalpy across 0 C.
  !ag Melting consumes snow before ice; freezing increases ice mass.
  pure subroutine HYMAP3_ModelE_phase_partition(h,v,previous_ice,previous_snow, & !ag
       vliq,vic,vsn,hliq,hic,hsn,t) !ag
    real(dp),intent(in)::h,v,previous_ice,previous_snow !ag
    real(dp),intent(out)::vliq,vic,vsn,hliq,hic,hsn,t !ag
    real(dp)::vf,phase_h !ag
    vliq=0._dp;vic=0._dp;vsn=0._dp;hliq=0._dp;hic=0._dp;hsn=0._dp;t=0._dp !ag
    if(v<=0._dp)return !ag
    if(h>=0._dp)then !ag
       vliq=v;t=h/(RHO*CP*v);hliq=h;return !ag
    endif !ag
    vf=min(v,-h/(RHO*LF)) !ag
    if(vf<v)then !ag
       t=0._dp !ag
    else !ag
       t=(h+RHO*LF*v)/(RHO*CI*v) !ag
    endif !ag
    vic=min(vf,max(0._dp,previous_ice)+ & !ag
         max(0._dp,vf-max(0._dp,previous_ice)-max(0._dp,previous_snow))) !ag
    vsn=vf-vic !ag
    vliq=max(0._dp,v-vf) !ag
    phase_h=RHO*(-LF+CI*t) !ag
    hic=vic*phase_h;hsn=vsn*phase_h !ag
    hliq=RHO*CP*vliq*max(0._dp,t) !ag
  end subroutine HYMAP3_ModelE_phase_partition !ag

  !ag Nonlinear surface flux: absorbed solar+longwave-sensible-latent.
  !ag Saturation vapor pressure switches between liquid and ice; a frozen
  !ag surface uses latent heat of sublimation and snow/ice albedo.
  subroutine surface_flux(m,i,ts,ice_cover,snow_cover,e,qnet,qnon,latent,status) !ag
    type(thermal_meteorology),intent(in)::m !ag
    integer,intent(in)::i !ag
    real(dp),intent(in)::ts !ag
    logical,intent(in)::ice_cover,snow_cover !ag
    real(dp),intent(out)::e,qnet,qnon,latent !ag
    integer,intent(out)::status !ag
    real(dp)::es,qs,rhoa,w,alpha,lv_eff,sens,expt !ag
    status=1;e=0._dp;qnet=0._dp;qnon=0._dp;latent=0._dp !ag
    if(.not.ieee_is_finite(ts).or.ts< -100._dp.or.ts>98._dp)return !ag
    if(ice_cover)then !ag
       expt=22.46_dp*ts/(ts+272.62_dp) !ag Saturation over ice.
       alpha=0.55_dp;lv_eff=LV+LF !ag
       if(snow_cover)alpha=0.78_dp !ag
    else !ag
       expt=17.67_dp*ts/(ts+243.5_dp) !ag Saturation over water.
       alpha=0.08_dp;lv_eff=LV !ag
    endif !ag
    es=611.2_dp*exp(expt) !ag
    if(m%psurf_pa(i)<=es)return !ag
    qs=0.622_dp*es/(m%psurf_pa(i)-0.378_dp*es) !ag
    rhoa=m%psurf_pa(i)/(287.05_dp*m%tair_k(i)) !ag
    w=max(0.1_dp,m%wind_ms(i)) !ag
    e=rhoa*CE*w*(qs-m%qair(i)) !ag Positive vapor loss; negative deposition.
    latent=lv_eff*e !ag
    sens=rhoa*CPA*CH*w*(ts+ZERO_K-m%tair_k(i)) !ag
    qnon=(1._dp-alpha)*m%swdown(i)+EPS*(m%lwdown(i)-SB*(ts+ZERO_K)**4)-sens !ag
    qnet=qnon-latent !ag
    status=0 !ag
  end subroutine surface_flux !ag

  !ag For ice-covered liquid, derive the insulating surface temperature
  !ag from ice/snow thermal resistance (no artificial area reduction).
  subroutine surface_temperature(m,i,tbulk,a,vi,vs,ts,e,qnet,qnon,lat,rc) !ag
    type(thermal_meteorology),intent(in)::m !ag
    integer,intent(in)::i !ag
    real(dp),intent(in)::tbulk,a,vi,vs !ag
    real(dp),intent(out)::ts,e,qnet,qnon,lat !ag
    integer,intent(out)::rc !ag
    real(dp)::resistance,lo,hi,mid,ft,er,qr,qn,lr !ag
    integer::j !ag
    if(vi+vs<=0._dp.or.a<=0._dp)then !ag
       ts=tbulk;call surface_flux(m,i,ts,.false.,.false.,e,qnet,qnon,lat,rc);return !ag
    endif !ag
    resistance=max(1.e-5_dp,vi*RHO/(RHOICE*a*KICE) + & !ag
         vs*RHO/(RHOSNOW*a*KSNOW)) !ag Units m2 K / W.
    lo=max(-95._dp,min(0._dp,tbulk)-75._dp) !ag
    hi=min(0._dp,tbulk) !ag Melt surface cannot exceed 0 C.
    do j=1,46 !ag
       mid=0.5_dp*(lo+hi) !ag
       call surface_flux(m,i,mid,.true.,vs>0._dp,er,qr,qn,lr,rc) !ag
       if(rc/=0)return !ag
       ft=qr+(tbulk-mid)/resistance !ag Steady surface energy/conduction.
       if(ft>0._dp)then !ag
          lo=mid !ag
       else !ag
          hi=mid !ag
       endif !ag
    enddo !ag
    ts=0.5_dp*(lo+hi) !ag
    call surface_flux(m,i,ts,.true.,vs>0._dp,e,qnet,qnon,lat,rc) !ag
  end subroutine surface_temperature !ag

  !ag Evaluate backward-Euler residual in total active-column enthalpy.
  !ag Vapor changes TOTAL water-equivalent mass; its sensible/phase
  !ag enthalpy is handled separately from latent heat, conserving both.
  subroutine residual(m,i,htrial,h0,v0,iv,sv,a,dt,r,evap_v,qenergy, & !ag
       eflux,latent,ts,phase_t,status) !ag
    type(thermal_meteorology),intent(in)::m !ag
    integer,intent(in)::i !ag
    real(dp),intent(in)::htrial,h0,v0,iv,sv,a,dt !ag
    real(dp),intent(out)::r,evap_v,qenergy,eflux,latent,ts,phase_t !ag
    integer,intent(out)::status !ag
    real(dp)::vl,vi,vs,hl,hi,hs,vfuture,dv,qn,flux,hmass !ag
    status=1;r=0._dp;evap_v=0._dp;qenergy=0._dp;eflux=0._dp;latent=0._dp !ag
    phase_t=0._dp;ts=0._dp !ag
    vfuture=max(1.e-12_dp,v0) !ag
    call HYMAP3_ModelE_phase_partition(htrial,vfuture,iv,sv,vl,vi,vs,hl,hi,hs,phase_t) !ag
    if(phase_t< -94._dp)then !ag
       r=-abs(htrial)-abs(h0)-1._dp;status=0;return !ag
    endif !ag
    call surface_temperature(m,i,phase_t,a,vi,vs,ts,eflux,flux,qn,latent,status) !ag
    if(status/=0)then !ag
       return !ag
    endif !ag
    dv=eflux*a*dt/RHO !ag
    !ag If the full interval would evaporate all storage, retain a bounded
    !ag residual; actual dry-out uses the finite-duration branch in driver.
    if(dv>=0.995_dp*v0)then !ag
       evap_v=dv;r=abs(htrial)+abs(h0)+1._dp !ag Dry-out region brackets root.
       status=0;return !ag
    endif !ag
    evap_v=dv;vfuture=max(1.e-12_dp,v0-dv) !ag
    call HYMAP3_ModelE_phase_partition(htrial,vfuture,iv,sv,vl,vi,vs,hl,hi,hs,phase_t) !ag
    !ag A trial beyond the physically evaluated frozen or boiling range
    !ag still safely brackets the root; do not evaluate saturated vapor there.
    if(phase_t< -94._dp)then !ag
       r=-abs(htrial)-abs(h0)-1._dp;status=0;return !ag
    endif !ag
    if(phase_t>0.985_dp*243.5_dp* & !ag
         log(0.98_dp*m%psurf_pa(i)/611.2_dp)/ & !ag
         (17.67_dp-log(0.98_dp*m%psurf_pa(i)/611.2_dp)))then !ag
       r=abs(htrial)+abs(h0)+1._dp;status=0;return !ag
    endif !ag
    !ag Iterate ice surface after mass/phase update to self-consistency.
    call surface_temperature(m,i,phase_t,a,vi,vs,ts,eflux,flux,qn,latent,status) !ag
    if(status/=0)then !ag
       return !ag
    endif !ag
    dv=eflux*a*dt/RHO;evap_v=dv !ag
    if(vi+vs>0._dp)then !ag
       hmass=RHO*(-LF+CI*ts) !ag Frozen water carried with vapor exchange.
    else !ag
       hmass=RHO*CP*ts !ag Liquid water sensible enthalpy.
    endif !ag
    qenergy=a*dt*flux !ag Includes latent cooling or condensation warming.
    r=htrial-h0-qenergy+evap_v*hmass !ag
    status=0 !ag
  end subroutine residual !ag

  !ag A wet film can freeze during evaporation. If the large implicit
  !ag step straddles both a phase boundary and a dryout event, integrate
  !ag smaller physically resolved intervals, conserving each H and V flux.
  !ag This branch is activated only if the full implicit root is invalid.
  subroutine adaptive_phase_vapor(m,i,vstart,hstart,ice0,snow0,a,dt, & !ag
       bed_temp,hend,evap_sum,qatm_sum,hvap_sum,eavg,latent_avg, & !ag
       bed_extra,bed_atm,status) !ag
    type(thermal_meteorology),intent(in)::m !ag
    integer,intent(in)::i !ag
    real(dp),intent(in)::vstart,hstart,ice0,snow0,a,dt,bed_temp !ag
    real(dp),intent(out)::hend,evap_sum,qatm_sum,hvap_sum,eavg,latent_avg, & !ag
         bed_extra,bed_atm !ag
    integer,intent(out)::status !ag
    real(dp)::v,h,iv,sv,rem,ds,vl,vi,vs,hl,hi,hs,t,ts, & !ag
         e,qn,qnon,lat,vapvol,hspec,heatcap,ddry,wind,rhoa, & !ag
         newv,hnew,tsbed,tiny_dt,tboil,trans,excess,vboil, & !ag
         cb,ci_eff,gbed,qbed !ag
    integer::k,rc !ag
    status=1;hend=hstart;evap_sum=0._dp;qatm_sum=0._dp; & !ag
         hvap_sum=0._dp;eavg=0._dp;latent_avg=0._dp !ag
    bed_extra=0._dp;bed_atm=0._dp !ag
    v=vstart;h=hstart;iv=ice0;sv=snow0;rem=dt !ag
    tiny_dt=dt*1.e-13_dp !ag
    do k=1,10000 !ag
       if(rem<=tiny_dt.or.v<=0._dp)exit !ag
       call HYMAP3_ModelE_phase_partition(h,v,iv,sv,vl,vi,vs,hl,hi,hs,t) !ag
       if(t< -94._dp.and.vi+vs>0._dp)then !ag
          !ag In a vanishing frozen film the bed, not an arbitrary
          !ag -100 C temperature clamp, supplies the missing thermal mass.
          cb=a*DZBED*CVBED;ci_eff=RHO*CI*v !ag
          gbed=KBED*a/DZBED !ag
          qbed=rem*gbed*(bed_temp+bed_extra/cb-t)/ & !ag
               (1._dp+rem*gbed*(1._dp/ci_eff+1._dp/cb)) !ag
          h=h+qbed;bed_extra=bed_extra-qbed;rem=0._dp !ag
          exit !ag
       endif !ag
       !ag Resolve pressure-limited liquid boil-off as a latent vapor source;
       !ag heat cannot remain in zero-mass liquid or exceed boiling forever.
       trans=log(0.98_dp*m%psurf_pa(i)/611.2_dp) !ag
       tboil=0.985_dp*243.5_dp*trans/(17.67_dp-trans) !ag
       if(vi+vs==0._dp.and.t>tboil)then !ag
          excess=max(0._dp,h-RHO*CP*v*tboil) !ag
          if(excess>1.e-11_dp*max(1._dp,abs(h)))then !ag
          vboil=min(v,excess/(RHO*LV)) !ag
          hnew=h-RHO*(LV+CP*tboil)*vboil !ag
          qatm_sum=qatm_sum-RHO*LV*vboil !ag
          hvap_sum=hvap_sum+RHO*CP*tboil*vboil !ag
          latent_avg=latent_avg+RHO*LV*vboil/(a*dt) !ag
          v=v-vboil;h=hnew !ag
          if(v<=0._dp)then !ag
             v=0._dp;hvap_sum=hvap_sum+h !ag Steam sensible energy if all boiled.
             h=0._dp;exit !ag
          endif !ag
          cycle !ag Reevaluate meteorology after mass-consistent vaporization.
          endif !ag
       endif !ag
       call surface_temperature(m,i,t,a,vi,vs,ts,e,qn,qnon,lat,rc) !ag
       if(rc/=0)then !ag
          status=2;return !ag
       endif !ag
       iv=vi;sv=vs !ag
       if(vi+vs>0._dp)then !ag
          hspec=RHO*(-LF+CI*ts) !ag
       else !ag
          hspec=RHO*CP*ts !ag
       endif !ag
       ds=rem !ag
       !ag Restrict changes of stored thermal energy and vapor mass.
       heatcap=RHO*v*max(4._dp*CP,0.12_dp*LF) !ag
       ds=min(ds,0.18_dp*heatcap/max(1.e-40_dp,abs(qn)*a)) !ag
       ddry=huge(1._dp) !ag
       if(e>0._dp)then !ag
          ddry=RHO*v/(e*a) !ag
          ds=min(ds,0.40_dp*ddry) !ag
          !ag Resolve the last microscopic film as a complete event.
          if(ddry<=rem.and.ddry<=1.e-8_dp*dt)ds=ddry !ag
       endif !ag
       if(ds<=0._dp.or..not.ieee_is_finite(ds))then !ag
          status=3;return !ag
       endif !ag
       if(ds<tiny_dt.and.ddry>1.e-8_dp*dt)then !ag
          status=4;return !ag
       endif !ag
       vapvol=e*a*ds/RHO !ag
       if(e>0._dp.and.ds==ddry)vapvol=v !ag
       newv=v-vapvol !ag
       if(newv< -1.e-12_dp*max(1._dp,v))then !ag
          status=5;return !ag
       endif !ag
       newv=max(0._dp,newv) !ag Event root roundoff only.
       hnew=h+qn*a*ds-vapvol*hspec !ag
       if(vi+vs>0._dp)then !ag
          cb=a*DZBED*CVBED;ci_eff=RHO*CI*v !ag
          gbed=KBED*a/DZBED !ag
          qbed=ds*gbed*(bed_temp+bed_extra/cb-t)/ & !ag
               (1._dp+ds*gbed*(1._dp/ci_eff+1._dp/cb)) !ag
          hnew=hnew+qbed;bed_extra=bed_extra-qbed !ag
       endif !ag
       evap_sum=evap_sum+vapvol !ag
       qatm_sum=qatm_sum+qn*a*ds !ag
       hvap_sum=hvap_sum+vapvol*hspec !ag
       latent_avg=latent_avg+lat*ds/dt !ag
       rem=max(0._dp,rem-ds) !ag
       v=newv;h=hnew !ag
       if(v==0._dp)then !ag
          !ag Residual thermal energy of a vanishing film is deposited in
          !ag the bed instead of creating energy or mass from nothing.
          bed_extra=bed_extra+h !ag
          h=0._dp !ag
          exit !ag
       endif !ag
    enddo !ag
    if(rem>tiny_dt.and.v>0._dp)then !ag
       status=6;return !ag
    endif !ag
    if(v==0._dp.and.rem>0._dp)then !ag
       wind=max(0.1_dp,m%wind_ms(i)) !ag
       rhoa=m%psurf_pa(i)/(287.05_dp*m%tair_k(i)) !ag
       tsbed=bed_temp+bed_extra/(a*DZBED*CVBED) !ag
       bed_atm=rem*a*(0.80_dp*m%swdown(i)+ & !ag
            0.96_dp*(m%lwdown(i)-SB*(tsbed+ZERO_K)**4)- & !ag
            rhoa*CPA*CH*wind*(tsbed+ZERO_K-m%tair_k(i))) !ag
       qatm_sum=qatm_sum+bed_atm !ag
    endif !ag
    hend=h;evap_sum=vstart-v !ag
    eavg=RHO*evap_sum/(a*dt) !ag
    status=0 !ag
  end subroutine adaptive_phase_vapor !ag

  !ag Universally implicit single/upper-layer energy and vapor exchange.
  !ag Ice/snow/bed state is persistent; water and ice are never clipped to
  !ag a diagnostic temperature interval. The only upper bound is boiling,
  !ag which presently requires a separate vapor phase (fatal if reached).
  subroutine HYMAP3_ModelE_full_step(st,m,area,dt,dwater,atm_j, & !ag
       mass_enthalpy_j,snow_source_j,deep_boundary_j,bed_initial_j,status,why) !ag
    type(thermal_state),intent(inout)::st !ag
    type(thermal_meteorology),intent(in)::m !ag
    real(dp),intent(in)::area(:,:),dt !ag
    real(dp),intent(out)::dwater(:,:),atm_j,mass_enthalpy_j,snow_source_j,deep_boundary_j,bed_initial_j !ag
    integer,intent(out)::status !ag
    character(*),intent(out)::why !ag
    integer::n,i,c,j,rc,it !ag
    logical::used_adaptive !ag
    real(dp)::v0,iv,sv,h0,hsnow,v_snow_add,tair,sa,lo,hi,rlo,rhi,rmid, & !ag
         hm,evap,flux_j,e,latent,ts,t,water_v,ice_v,snow_v,water_h,ice_h,snow_h, & !ag
         bcap,btemp,bed_conduct,bed_j,deep_j,den,caplower, & !ag
         consumed_h,initial_total,post_total,net_budget, & !ag
         tmp_evap,tmp_flux,tmp_e,tmp_lat,tmp_ts,tmp_t,limit, & !ag
         bed_extra,bed_atm !ag
    status=1;why='invalid full ModelE physics state' !ag
    dwater=0._dp;atm_j=0._dp;mass_enthalpy_j=0._dp; & !ag
         snow_source_j=0._dp;deep_boundary_j=0._dp;bed_initial_j=0._dp !ag
    if(.not.allocated(st%ice_volume).or..not.allocated(st%snow_volume).or. & !ag
         .not.allocated(st%ice_heat).or..not.allocated(st%snow_heat).or. & !ag
         .not.allocated(st%bed_heat).or..not.allocated(st%bed_capacity).or. & !ag
         .not.allocated(st%last_wet_area))return !ag
    n=size(st%volume,3) !ag
    if(any(shape(area)/=[2,n]).or.any(shape(dwater)/=[2,n]))return !ag
    if(.not.all(ieee_is_finite(area)).or.any(area<0._dp).or.dt<=0._dp)return !ag
    initial_total=sum(st%heat)+sum(st%ice_heat)+sum(st%snow_heat)+sum(st%bed_heat) !ag
    do i=1,n !ag
       do c=1,2 !ag
          sa=area(c,i) !ag
          iv=st%ice_volume(c,i);sv=st%snow_volume(c,i) !ag
          if(sa>0._dp)st%last_wet_area(c,i)=sa !ag
          if(sa<=0._dp.and.iv+sv>0._dp)sa=st%last_wet_area(c,i) !ag
          if(sa<=0._dp)cycle !ag No exposed water or persisted ice cover.
          v0=st%volume(1,c,i) !ag Upper liquid mass receives atmospheric flux.
          if(v0+iv+sv<=0._dp)cycle !ag No snow on dry land/water-free channel.
          if(st%bed_capacity(c,i)<=0._dp)then !ag Initialize substrate from water temperature.
             st%bed_capacity(c,i)=sa*DZBED*CVBED !ag
             if(v0>0._dp)then !ag
                st%bed_heat(c,i)=st%bed_capacity(c,i)* & !ag
                     st%heat(1,c,i)/(RHO*CP*v0) !ag
             else !ag
                st%bed_heat(c,i)=st%bed_capacity(c,i)*DEEP_T_C !ag
             endif !ag
             bed_initial_j=bed_initial_j+st%bed_heat(c,i) !ag
             !ag First-time substrate inventory is an explicit external state.
          endif !ag
          tair=m%tair_k(i)-ZERO_K !ag
          v_snow_add=0._dp !ag
          if(allocated(m%snowfall_kgm2s)) & !ag
               v_snow_add=m%snowfall_kgm2s(i)*sa*dt/RHO !ag
          hsnow=RHO*v_snow_add*(-LF+CI*min(0._dp,tair)) !ag
          sv=sv+v_snow_add !ag
          h0=st%heat(1,c,i)+st%ice_heat(c,i)+st%snow_heat(c,i)+hsnow !ag
          snow_source_j=snow_source_j+hsnow !ag
          v0=v0+iv+sv !ag Total near-surface mass including snowfall.
          !ag Numerically bounded bisection in ENTHALPY, not temperature.
          !ag Freezing plateau is continuous and needs no artificial clipping.
          lo=-RHO*(LF+CI*95._dp)*v0 !ag
          !ag Pressure-dependent upper liquid bracket; never evaluate
          !ag saturated vapor pressure above ambient pressure.
          limit=log(0.98_dp*m%psurf_pa(i)/611.2_dp) !ag
          limit=243.5_dp*limit/(17.67_dp-limit) !ag
          hi=RHO*CP*min(96._dp,0.985_dp*limit)*v0 !ag
          call residual(m,i,lo,h0,v0,iv,sv,sa,dt,rlo,tmp_evap, & !ag
               tmp_flux,tmp_e,tmp_lat,tmp_ts,tmp_t,rc) !ag
          if(rc/=0)then !ag
             why='ModelE cannot evaluate cold enthalpy root';return !ag
          endif !ag
          call residual(m,i,hi,h0,v0,iv,sv,sa,dt,rhi,tmp_evap, & !ag
               tmp_flux,tmp_e,tmp_lat,tmp_ts,tmp_t,rc) !ag
          if(rc/=0)then !ag
             why='ModelE cannot evaluate warm enthalpy root';return !ag
          endif !ag
          if(rlo>0._dp.or.rhi<0._dp)then !ag
             write(why,'(a,i0,a,i0,2(a,es12.4))') & !ag
                  'ModelE full enthalpy root unbracketed cell=',i,' comp=',c, & !ag
                  ' rlo_J=',rlo,' rhi_J=',rhi !ag
             return !ag
          endif !ag
          do it=1,80 !ag
             hm=0.5_dp*(lo+hi) !ag
             call residual(m,i,hm,h0,v0,iv,sv,sa,dt,rmid,evap, & !ag
                  flux_j,e,latent,ts,t,rc) !ag
             if(rc/=0)then !ag
                write(why,'(a,i0,a,i0,a,es12.4,a,es12.4,a,es12.4)') & !ag
                     'Nonlinear enthalpy failed cell=',i,' comp=',c, & !ag
                     ' Htrial=',hm,' vol=',v0,' meteor_T=',m%tair_k(i) !ag
                return !ag
             endif !ag
             if(rmid>0._dp)then !ag
                hi=hm !ag
             else !ag
                lo=hm !ag
             endif !ag
             if(abs(hi-lo)<1.e-11_dp*max(1._dp,abs(hm)))exit !ag
          enddo !ag
          hm=0.5_dp*(hi+lo) !ag
          call residual(m,i,hm,h0,v0,iv,sv,sa,dt,rmid,evap, & !ag
               flux_j,e,latent,ts,t,rc) !ag
          if(rc/=0)then !ag
             why='ModelE final nonlinear enthalpy flux failed';return !ag
          endif !ag
          used_adaptive=.false.;bed_extra=0._dp;bed_atm=0._dp !ag
          if(evap>=v0.or.abs(rmid)>1.e-7_dp* & !ag
               max(1._dp,abs(h0),abs(hm),abs(flux_j)))then !ag
             used_adaptive=.true. !ag
             call adaptive_phase_vapor(m,i,v0,h0,iv,sv,sa,dt, & !ag
                  st%bed_heat(c,i)/st%bed_capacity(c,i), & !ag
                  hm,evap,flux_j,consumed_h,e,latent, & !ag
                  bed_extra,bed_atm,rc) !ag
             if(rc/=0)then !ag
                write(why,'(a,i0,a,i0,a,i0,3(a,es12.4))') & !ag
                     'ModelE implicit microsteps failed cell=',i,' comp=',c,' rc=',rc, & !ag
                     ' V=',v0,' H=',h0,' area=',sa !ag




                return !ag
             endif !ag
          endif !ag
          call HYMAP3_ModelE_phase_partition(hm,v0-evap,iv,sv, & !ag
               water_v,ice_v,snow_v,water_h,ice_h,snow_h,t) !ag
          dwater(c,i)=water_v-st%volume(1,c,i) !ag Includes melting/freezing and vapor.
          st%volume(1,c,i)=water_v !ag
          st%heat(1,c,i)=water_h !ag
          st%ice_volume(c,i)=ice_v;st%snow_volume(c,i)=snow_v !ag
          st%ice_heat(c,i)=ice_h;st%snow_heat(c,i)=snow_h !ag
          atm_j=atm_j+flux_j !ag
          if(.not.used_adaptive)then !ag
             if(ice_v+snow_v>0._dp)then !ag
                consumed_h=evap*RHO*(-LF+CI*ts) !ag
             else !ag
                consumed_h=evap*RHO*CP*ts !ag
             endif !ag
          endif !ag
          if(abs(water_h+ice_h+snow_h-h0-flux_j+bed_atm+ & !ag
               consumed_h+bed_extra)> & !ag
               1.e-7_dp*max(1._dp,abs(h0),abs(flux_j),abs(consumed_h)))then !ag
             write(why,'(a,i0,a,i0,6(a,es12.4))') & !ag
                  'ModelE column closure cell=',i,' comp=',c, & !ag
                  ' Hnew=',water_h+ice_h+snow_h,' H0=',h0, & !ag
                  ' Qatm=',flux_j,' Hvap=',consumed_h, & !ag
                  ' Mfinal=',v0-evap,' Etrial=',hm !ag
             return !ag
          endif !ag
          mass_enthalpy_j=mass_enthalpy_j+consumed_h !ag
          st%bed_heat(c,i)=st%bed_heat(c,i)+bed_extra+bed_atm !ag
          st%evap_flux(c,i)=e !ag Signed vapor mass flux kg/m2/s.
          st%latent_flux(c,i)=latent !ag W/m2.
          !ag Implicit equal-and-opposite conductive exchange: water bed.
          !ag Use bottom water layer if stratified, upper otherwise.
          j=1 !ag
          if(st%volume(2,c,i)>0._dp)j=2 !ag
          if(st%volume(j,c,i)>0._dp)then !ag
             caplower=RHO*CP*st%volume(j,c,i) !ag
             bcap=st%bed_capacity(c,i) !ag
             btemp=st%bed_heat(c,i)/bcap !ag
             t=st%heat(j,c,i)/caplower !ag
             bed_conduct=KBED*sa/DZBED !ag
             den=1._dp+dt*bed_conduct*(1._dp/caplower+1._dp/bcap) !ag
             bed_j=dt*bed_conduct*(btemp-t)/den !ag
             st%heat(j,c,i)=st%heat(j,c,i)+bed_j !ag
             st%bed_heat(c,i)=st%bed_heat(c,i)-bed_j !ag
          endif !ag
          !ag Deep-soil boundary is an explicit external energy source.
          btemp=st%bed_heat(c,i)/st%bed_capacity(c,i) !ag
          deep_j=dt*sa*KBOT*(DEEP_T_C-btemp) !ag
          st%bed_heat(c,i)=st%bed_heat(c,i)+deep_j !ag
          deep_boundary_j=deep_boundary_j+deep_j !ag
       enddo !ag
    enddo !ag
    post_total=sum(st%heat)+sum(st%ice_heat)+sum(st%snow_heat)+sum(st%bed_heat) !ag
    !ag Newly allocated bed inventory excluded from this local closure;
    !ag caller incorporates the identified initial bed enthalpy separately.
    net_budget=post_total-initial_total-atm_j+mass_enthalpy_j- & !ag
         snow_source_j-deep_boundary_j !ag
    if(.not.ieee_is_finite(net_budget))then !ag
       why='ModelE full physics energy budget became nonfinite';return !ag
    endif !ag
    if(abs(net_budget-bed_initial_j)>2.e-9_dp* & !ag
         max(1._dp,abs(post_total),abs(initial_total),abs(bed_initial_j)))then !ag
       write(why,'(a,es12.4)') 'ModelE full solver local energy closure=', & !ag
            net_budget-bed_initial_j !ag
       return !ag
    endif !ag
    status=0;why='ok' !ag
  end subroutine HYMAP3_ModelE_full_step !ag
end module HYMAP3_ModelE_fullPhysicsMod !ag
