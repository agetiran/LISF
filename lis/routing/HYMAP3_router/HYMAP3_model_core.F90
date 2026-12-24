!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.8
!
! Copyright (c) 2026 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
!
! !SUBROUTINE: HYMAP3_model_core
!
! !DESCRIPTION:
!
! !REVISION HISTORY:
! 19 Jan 2016: Augusto Getirana, Inclusion of the local inertia formulation
!                                and adaptive time step.
! 13 Apr 2016: Augusto Getirana, Inclusion of option for hybrid runs with a
!                                river flow map.
! 13 May 2019: Augusto Getirana, Fixed reservoir operation module
!  7 Sep 2019: Augusto Getirana,  Added support for 2-way coupling
! 10 Mar 2020: Augusto Getirana, Fixed river/floodplain inflow
! 27 Apr 2020: Augusto Getirana,  Added support for urban drainage
!  8 Apr 2022: Augusto Getirana,  Added support for bifurcation
!
#include "LIS_misc.h"
subroutine HYMAP3_model_core(n, m, it, mis, nseqall, nz, time, dt,  & !ag
     flowmap, linres, evapflag, resopflag, floodflag, dwiflag,   &
     rivout_pre, rivdph_pre, grv,                                &
     fldout_pre, flddph_pre, fldelv1,                            &
     outlet, next, elevtn, nxtdst, grarea,                       &
     fldgrd, fldman, fldhgt, fldstomax,                          &
     rivman, rivelv, rivstomax,                                  &
     rivlen, rivwth, rivhgt, rivare, slpmin,                     &
     trnoff, tbsflw, cntime,                                     &
     runoff0, basflw0, evpdif, rnfdwi_ratio, bsfdwi_ratio,       &
     rivsto, rivdph, rivvel, rivout,evpout,                      &
     fldout, fldsto, flddph, fldvel, fldfrc,                     &
     fldare, sfcelv, roffsto, basfsto, rnfdwi, bsfdwi, surfws,   &
     !urban drainage variables/parameters
     flowtype, drvel, drtotwth, drrad, drman, drslp, drtotlgh,   &
     drnoutlet, drstomax, drout, drsto,                          &
     levhgt, levstomax, fldonlystomax, fldstoatlev)
  ! ================================================
  !HYMAP3 core
  !Augusto Getirana
  !6th Dec 2010
  !LEGOS/CNES, Toulouse, France
  !Adapted for flow routing implementation in LIS 09 Nov 2011
  ! ================================================
  use HYMAP3_bifMod
  use HYMAP3_managMod
  use HYMAP3_modelMod
  use HYMAP3_resopMod
  use HYMAP3_resopMod_Yassin
  use HYMAP3_routingMod
  use HYMAP3_thermal_kernel, only: dp,energy_budget,thermal_mpi_edges !ag
  use HYMAP3_ModelE_substepMod, only: HYMAP3_ModelE_step !ag
  use HYMAP3_ModelE_couplingLedgerMod, only: & !ag
       HYMAP3_ModelE_split_runoff_reservoir !ag
  use HYMAP3_thermal_hydraulic_exchange, only: thermal_limit_donor_discharge !ag
  use HYMAP3_urbanMod
  use LIS_coreMod
  use LIS_logMod
  use LIS_mpiMod

  implicit none

  real*8,  intent(in)  :: time         !current time [year]
  real,    intent(in)  :: dt           !time step length [s]
  integer, intent(in)  :: n
  integer, intent(in)  :: m !ag Thermal ensemble member
  integer, intent(in)  :: it           !sub time step
  integer, intent(in)  :: nseqall      !length of 1D sequence for river
                                       ! and mouth
  integer, intent(in)  :: nz           !number of stages in the sub-grid
                                       ! discretization
  integer, intent(in)  :: linres       !linear reservoir flag:
                                       ! 1 - use linear reservoirs; or
                                       ! 0 - do not use
  integer, intent(in)  :: evapflag     !evaporation flag:
                                       ! 1- do not compute ; or
                                       ! 2 - compute evapotation in floodplains
  integer, intent(in)  :: resopflag    !reservoir operation flag:
                                       ! 1 - simulate reservoirs (it requires
                                       ! additional data)
  integer, intent(in)  :: floodflag    !floodplain dynamics flag:
                                       ! 1 - simulate floodplain dynamics; or
                                       ! 2 - do not simulate floodplain
                                       !   dynamics
  integer, intent(in)  :: dwiflag      !deep water infiltration flag
  real,    intent(in)  :: mis         !real undefined value
  real,    intent(in)  :: grv
  real,    intent(in)  :: slpmin             !minimum river slope [-]
  integer, intent(in)  :: outlet(nseqall)    !outlet flag: 0 - river; 1 - ocean
  integer, intent(in)  :: next(nseqall)         !point downstream horizontal
  real,    intent(in)  :: elevtn(nseqall)       !river bed elevation [m]
  real,    intent(in)  :: nxtdst(nseqall)       !distance to the next grid [m]
  real,    intent(in)  :: grarea(nseqall)       !area of the grid [m^2]
  real,    intent(in)  :: fldgrd(nseqall,nz)    !floodplain gradient [-]
  real,    intent(in)  :: fldman(nseqall)       !maning coefficient for
                                                ! floodplains [-]
  real,    intent(in)  :: fldhgt(nseqall,nz)    !floodplain height [m]
  real,    intent(in)  :: fldstomax(nseqall,nz) !maximum floodplain
                                                ! storage [m3]
  real,    intent(in)  :: rivman(nseqall)       !maning coefficient for
                                                ! rivers [-]
  real,    intent(in)  :: rivelv(nseqall)       !elevation of river bed [m]
  real,    intent(in)  :: rivstomax(nseqall)    !maximum river storage [m3]
  real,    intent(in)  :: rivlen(nseqall)       !river length [m]
  real,    intent(in)  :: rivwth(nseqall)       !river width [m]
  real,    intent(in)  :: rivhgt(nseqall)       !river height [m]
  real,    intent(in)  :: rivare(nseqall)       !river surface area [m2]
  real,    intent(in)  :: trnoff(nseqall)       !runoff   concentration time
                                                ! parameter [day]
  real,    intent(in)  :: tbsflw(nseqall)       !baseflow concentration time
                                                ! parameter [day]
  real,    intent(in)  :: cntime(nseqall)       !concentration time [s]
  real,    intent(inout) :: runoff0(nseqall)      !input runoff [mm.idt-1]
  real,    intent(inout) :: basflw0(nseqall)      !input baseflow [mm.idt-1]
  real,    intent(in)  :: flowmap(nseqall)      !river flow type map:
                                                ! 1 - kinematic;
                                                ! 2 - diffusive;
                                                ! 3 - inertial
  real,    intent(in)  :: evpdif(nseqall)
  real,    intent(in)  :: bsfdwi_ratio(nseqall) !deep water infiltration ratio
                                                ! from baseflow [-]
  real,    intent(in)  :: rnfdwi_ratio(nseqall) !deep water infiltration ratio
                                                ! from surface runoff [-]
  real,    intent(inout) :: roffsto(nseqall) !ag      !runoff   reservoir
                                                ! storage [m3]
  real,    intent(inout) :: basfsto(nseqall) !ag      !baseflow reservoir
                                                ! storage [m3]
  ! Urban network MPI: Storage enters the substep from
  ! the previous state and is read/updated by urban drainage. The original
  ! INTENT(OUT) incorrectly declares it undefined on entry.
  real,    intent(inout) :: rivsto(nseqall)      !river storage [m3]
  real,    intent(inout) :: fldsto(nseqall)       !floodplain storage [m3] !ag
  real,    intent(out) :: surfws(nseqall)       !surface water storage   [mm]
  real,    intent(out) :: rivdph(nseqall)       !river depth [m]
  real,    intent(out) :: rivvel(nseqall)       !river flow velocity [m/s]
  real,    intent(out) :: rivout(nseqall)       !average river outflow  [m3/s]
  real,    intent(out) :: evpout(nseqall)       !effective evaporation from
                                                ! floodplains [m3]
  real,    intent(out) :: fldout(nseqall)       !floodplain outflow  [m3/s]
  real,    intent(out) :: flddph(nseqall)       !floodplain depth [m]
  real,    intent(out) :: fldvel(nseqall)       !floodplain flow velocity [m/s]
  real,    intent(out) :: fldfrc(nseqall)       !area fraction [-]
  real,    intent(out) :: fldare(nseqall)       !flooded area [m2]
  real,    intent(out) :: sfcelv(nseqall)       !water surface elevation [m]
  real,    intent(out) :: rivout_pre(nseqall)   !previous river outflow [m3/s]
  real,    intent(out) :: rivdph_pre(nseqall)   !previous river depth [m]
  real,    intent(out) :: fldout_pre(nseqall)   !previous flood outflow [m3/s]
  real,    intent(out) :: flddph_pre(nseqall)   !previous flood depth [m]
  real,    intent(out) :: fldelv1(nseqall)      !floodplain elevation [m]
  real,    intent(out) :: bsfdwi(nseqall)      !deep water infiltration from
                                               ! baseflow [mm.idt-1]
  real,    intent(out) :: rnfdwi(nseqall)      !deep water infiltration from
                                               ! surface runoff [mm.idt-1]
  
  !urban drainage variables/parameters
  integer, intent(in)  :: flowtype     !urban drainage flag:
                                       ! 4 - compute urban drainage
  real,    intent(in)  :: drvel
  real,    intent(in)  :: drtotwth(nseqall)
  real,    intent(in)  :: drrad
  real,    intent(in)  :: drman
  real,    intent(in)  :: drslp
  real,    intent(in)  :: drtotlgh(nseqall)
  real,    intent(in)  :: drnoutlet(nseqall)
  real,    intent(in)  :: drstomax(nseqall)    !maximum urban drainage water
                                               ! storage capacity [m3]
  real,    intent(inout)    :: drsto(nseqall)  !urban drainage water
                                               ! storage [m3]
  real,    intent(inout)    :: drout(nseqall)   !urban drainage outflow [m3/s]

  !levee parameters
  real,    intent(in)  :: levhgt(nseqall)
  real,    intent(in)  :: levstomax(nseqall)
  real,    intent(in)  :: fldonlystomax(nseqall,nz)
  real,    intent(in)  :: fldstoatlev(nseqall)

  real                 :: flddph1(nseqall)
  real                 :: fldwth(nseqall)
  real                 :: runoff(nseqall)     !runoff+baseflow after linear
                                              ! reservoirs [m3/s]
  real                 :: inflow              !inflow from upstream grid
                                              ! cells [m3/s]
  real                 :: sfcelv0(nseqall)    !averaged floodplain surface
                                              ! elevation [m]
  integer              :: ic,ic_down,icg,icg_down,icg_down1
  real                 :: rivelv_down
  real                 :: rivsto_down
  real                 :: rivdph_down
  real                 :: rivdph_pre_down
  real                 :: fldelv1_down
  real                 :: fldsto_down
  real                 :: flddph1_down
  real                 :: flddph_pre_down
  real, allocatable    :: rivelv_glb(:)
  real, allocatable    :: rivsto_glb(:)
  real, allocatable    :: rivdph_glb(:)
  real, allocatable    :: rivdph_pre_glb(:)
  real, allocatable    :: fldelv1_glb(:)
  real, allocatable    :: fldsto_glb(:)
  real, allocatable    :: flddph1_glb(:)
  real, allocatable    :: flddph_pre_glb(:)
  real, allocatable    :: rivout_glb(:)
  real, allocatable    :: fldout_glb(:)

  real, allocatable    :: runoff_glb(:)

  real                             :: rivinf(nseqall)   !local river
                                                        ! inflow [m3/s]
  real                             :: fldinf(nseqall)   !local floodplain
                                                        ! inflow  [m3/s]
  real, allocatable    :: rivinf_glb(:)   !global river inflow  [m3/s]
  real, allocatable    :: fldinf_glb(:)   !global floodplain inflow  [m3/s]
  integer              :: iloc(1)
  integer              :: status

  real                      :: drinf(nseqall)   !urban drainage inflow  [m3/s]
  real, allocatable    :: drsto_glb(:)  !global urban drainage water
                                        ! storage  [m3]
  real, allocatable    :: drout_glb(:)  !global urban drainage outflow  [m3/s]
  real, allocatable    :: drinf_glb(:)  !global urban drainage inflow  [m3/s]

  !direct insertion
  real                 :: disdif
  real*8               :: disobs

  real*8, allocatable  :: sealevelobs(:)
  integer              :: isea

  real                 :: tmpsto,tmpman,tmpdph,tmpwth,tmpsto_down,tmpdph_down

  integer              :: ibif,ielv
  real                 :: bifsto1,bifsto1_down
  real                 :: bifelv1,sfcelv1,bifout1

  !resop parallel
  integer              :: iresop

  ! Local-inertia slope constraints read from lis.config.
  real :: rslpmax, bckslpmax, fslpmax

  real, allocatable    :: sfcelv_glb(:)

  ! Network MPI: Direct river-link exchanges, one remote
  ! downstream-state slot per cross-processor upstream cell.
  logical              :: use_network_mpi
  ! Network MPI phase 2: Optional operators retain their
  ! established master-side equations, but only touched cells are sent
  ! to/from owners. Historical full-array MPI path remains selectable.
  logical              :: sparse_operator_mpi
  real, allocatable    :: op_states(:,:)
  integer              :: iop, op_gid, ng_operator
  ! Persistent halo resides in HYMAP3_routing_struc(n)%network.
  integer              :: down_slot
  ! MPI numerical parity: Freeze prior-step depths.
  !ag ModelE ledger: start, post-hypsometry, post-network and runoff.
  !ag Every array is created only when the thermodynamics option is on.
  real(dp),allocatable :: me_old(:,:),me_staged(:,:),me_postflow(:,:), &
       me_final(:,:),me_lateral(:,:),me_area_r(:),me_area_f(:) !ag
  type(energy_budget) :: me_budget !ag
  real :: me_geom_rivsto,me_geom_fldsto !ag Geometry-only scratch volumes.
  real,allocatable :: me_before_qr(:),me_before_qf(:) !ag Track edited fluxes/momentum.
  real(dp) :: me_trimmed_m3 !ag Donor-limited volume before routing.
  integer :: me_limited_reaches !ag Number of donor-compartment corrections.
  integer,allocatable :: me_down_local(:),me_out_local(:),me_global_to_local(:) !ag
  type(thermal_mpi_edges) :: me_mpi !ag Distributed thermal network plan.
  real(dp),allocatable :: me_qinput(:,:),me_hinput(:,:), & !ag
       me_qold(:,:),me_qnew(:,:),me_qrelease(:,:), & !ag
       me_hold(:,:),me_hnew(:,:),me_hrelease(:,:),me_lheat(:,:) !ag
  real(dp) :: me_total_positive,me_total_h !ag
  real,allocatable :: me_gqr(:),me_gqf(:),me_gsr(:),me_gsf(:) !ag
  real(dp),allocatable :: me_gstage(:,:) !ag
  integer,allocatable :: me_gnext(:),me_gout(:) !ag
  integer :: me_ng,me_rank,me_k !ag
  integer :: me_gid,me_dest_gid,me_j !ag
  integer :: me_status !ag
  character(256) :: me_reason !ag
  ! Previously, local depths were read directly during the cell loop.
  ! HYMAP3_calc_rivout_iner updates these arrays in place; if a downstream
  ! cell was visited earlier, those reads used time t instead of t-1.
  ! Legacy MPI ALLGATHERV takes a frozen depth-history snapshot before
  ! the loop. Preserve identical old-step values for SAME-RANK links.
  ! Frozen history now uses persistent, per-nest network work arrays.

  ! Obtain each nest's limits once per routing substep.
  rslpmax = HYMAP3_routing_struc(n)%rslpmax
  bckslpmax = HYMAP3_routing_struc(n)%bckslpmax
  fslpmax = HYMAP3_routing_struc(n)%fslpmax

  ! ================================================
  if(HYMAP3_routing_struc(n)%modele_energy_option>=2)then !ag
     !ag Prohibit untracked hydraulic transfers before a single ModelE call.
     if(resopflag/=0.or.HYMAP3_routing_struc(n)%bifflag/=0.or. & !ag
          HYMAP3_routing_struc(n)%managflag/=0.or. & !ag
          HYMAP3_routing_struc(n)%insertflag/=0.or. & !ag
          HYMAP3_routing_struc(n)%sealevelflag/=0.or. & !ag
          flowtype==4.or.dwiflag/=0)then !ag
        write(LIS_logunit,*) '[ERR] ModelE pilot: hydraulic operator lacks a complete heat ledger.' !ag
        call LIS_endrun() !ag
     endif !ag
     allocate(me_old(2,nseqall),me_staged(2,nseqall), & !ag
          me_postflow(2,nseqall),me_final(2,nseqall), & !ag
          me_lateral(2,nseqall),me_area_r(nseqall),me_area_f(nseqall)) !ag
     me_old(1,:)=real(rivsto,dp) !ag
     me_old(2,:)=real(fldsto,dp) !ag
     !ag Heat flux units are J m-2 s-1; the local HYMAP_grid_area
     !ag is the same area that maps Noah-MP Qs/Qsb to routing volume.
     if(.not.allocated(HYMAP3_routing_struc(n)%modele_qs_heat).or. & !ag
          .not.allocated(HYMAP3_routing_struc(n)%modele_qsb_heat))then !ag
        write(LIS_logunit,*) '[ERR] ModelE Qs/Qsb enthalpy forcing missing' !ag
        call LIS_endrun() !ag
     endif !ag
     if(.not.allocated(HYMAP3_routing_struc(n)%modele_ctx))then !ag
        write(LIS_logunit,*) '[ERR] ModelE thermal context unavailable' !ag
        call LIS_endrun() !ag
     endif !ag
     if(.not.allocated(HYMAP3_routing_struc(n)%modele_ctx(m)%qheat_reservoir_j))then !ag
        allocate(HYMAP3_routing_struc(n)%modele_ctx(m)%qheat_reservoir_j(2,nseqall)) !ag
        HYMAP3_routing_struc(n)%modele_ctx(m)%qheat_reservoir_j=0._dp !ag
     endif !ag
     allocate(me_qinput(2,nseqall),me_hinput(2,nseqall), & !ag
          me_qold(2,nseqall),me_qnew(2,nseqall), & !ag
          me_qrelease(2,nseqall),me_hnew(2,nseqall), & !ag
          me_hrelease(2,nseqall),me_lheat(2,nseqall), & !ag
          me_hold(2,nseqall)) !ag
     me_qinput=0._dp;me_hinput=0._dp;me_qold=0._dp !ag
     me_hinput=0._dp;me_qnew=0._dp;me_hnew=0._dp !ag
     me_hrelease=0._dp;me_lheat=0._dp;me_qrelease=0._dp !ag
     me_hold=HYMAP3_routing_struc(n)%modele_ctx(m)%qheat_reservoir_j !ag
     if(linres==1)then !ag
        me_qold(1,:)=real(roffsto,dp) !ag
        me_qold(2,:)=real(basfsto,dp) !ag
     endif !ag
     do ic=1,nseqall !ag
        if(grarea(ic)<=0..or.grarea(ic)==mis)cycle !ag
        if(runoff0(ic)==mis.or.basflw0(ic)==mis)cycle !ag
        me_qinput(1,ic)=max(0._dp,real(runoff0(ic),dp))*grarea(ic)*dt/1000._dp !ag
        me_qinput(2,ic)=max(0._dp,real(basflw0(ic),dp))*grarea(ic)*dt/1000._dp !ag
        me_hinput(1,ic)=real(HYMAP3_routing_struc(n)%modele_qs_heat(ic,1),dp)*grarea(ic)*dt !ag
        me_hinput(2,ic)=real(HYMAP3_routing_struc(n)%modele_qsb_heat(ic,1),dp)*grarea(ic)*dt !ag
        if(any(me_hinput(:,ic)<0._dp).or. & !ag
             any(me_hinput(:,ic)>45._dp*4185000._dp*me_qinput(:,ic)+1.e-7_dp))then !ag
           write(LIS_logunit,*) '[ERR] ModelE Qs/Qsb heat incompatible with volume',ic !ag
           write(LIS_logunit,*) 'Qs/Qsb runoff volumes (m3):',me_qinput(:,ic) !ag
           write(LIS_logunit,*) 'Qs/Qsb runoff heat (J):',me_hinput(:,ic) !ag
           write(LIS_logunit,*) 'Qs/Qsb runoff rates (kg/m2/s):',runoff0(ic),basflw0(ic) !ag
           write(LIS_logunit,*) 'Qs/Qsb heat fluxes (W/m2):', & !ag
                 HYMAP3_routing_struc(n)%modele_qs_heat(ic,1), & !ag
                 HYMAP3_routing_struc(n)%modele_qsb_heat(ic,1) !ag
           !write(LIS_logunit,*) '[ERR] ModelE Qs/Qsb heat incompatible with volume',ic !ag
           call LIS_endrun() !ag
        endif !ag
     enddo !ag
  endif !ag
  !convert units [kg m-2 sec-1] to [m3 sec-1] and aggregate surface
  !runoff and baseflow
  do ic=1,nseqall
     if(runoff0(ic)/=mis.and.basflw0(ic)/=mis.and.grarea(ic)/=mis)then
        runoff(ic)=(runoff0(ic)+basflw0(ic))*grarea(ic)/1e3
     else
        runoff(ic)=0.
     endif
  enddo

  !Deep water infiltration
  if(dwiflag==1)then
     do ic=1,nseqall
        call HYMAP3_dwi(runoff0(ic),basflw0(ic),grarea(ic), &
             rnfdwi_ratio(ic), &
             bsfdwi_ratio(ic),rnfdwi(ic),bsfdwi(ic),runoff(ic))
     enddo
  endif

  !Store runoff and baseflow in linear reservoirs
  if(linres==1)then
     do ic=1,nseqall
        call HYMAP3_linear_reservoir_lis(dt,mis,runoff0(ic),basflw0(ic),&
             grarea(ic),trnoff(ic),tbsflw(ic),cntime(ic),roffsto(ic),&
             basfsto(ic),runoff(ic))
     enddo
  endif

  if(HYMAP3_routing_struc(n)%modele_energy_option>=2)then !ag
     if(linres==1)then !ag
        me_qnew(1,:)=real(roffsto,dp) !ag
        me_qnew(2,:)=real(basfsto,dp) !ag
        me_qrelease=me_qold+me_qinput-me_qnew !ag
        call HYMAP3_ModelE_split_runoff_reservoir(me_qold,me_hold, & !ag
             me_qinput,me_hinput,me_qrelease,me_qnew, & !ag
             me_hnew,me_hrelease,me_status,me_reason) !ag
        if(me_status/=0)then !ag
           write(LIS_logunit,*) '[ERR] ModelE runoff heat reservoir: ',trim(me_reason) !ag
           call LIS_endrun() !ag
        endif !ag
        HYMAP3_routing_struc(n)%modele_ctx(m)%qheat_reservoir_j=me_hnew !ag
     else !ag
        me_hrelease=me_hinput !ag
        me_qrelease=me_qinput !ag
     endif !ag
     do ic=1,nseqall !ag
        if(abs(sum(me_qrelease(:,ic))-real(runoff(ic),dp)*dt)> & !ag
             1.e-5_dp*max(1._dp,sum(me_qrelease(:,ic))))then !ag
           write(LIS_logunit,*) '[ERR] ModelE Q heat/water mismatch in reach',ic !ag
           call LIS_endrun() !ag
        endif !ag
     enddo !ag
  endif !ag

  !ag(22Dec2026) Never invoke the former floodplain evaporation scheme.
  !ag Legacy evaporation is disabled even for direct calls to this routine.
  if(evapflag.ne.0)then
     write(LIS_logunit,*) '[ERR] HYMAP3 legacy open-water evaporation disabled.' !ag
     call LIS_endrun() !ag
  endif

  ! ================================================
  do ic=1,nseqall
     if(outlet(ic)==mis)cycle
     call HYMAP3_calc_fldstg_lev(nz,grarea(ic),rivlen(ic),rivwth(ic), &
          rivstomax(ic),&
          fldstomax(ic,:),fldhgt(ic,:),rivare(ic),levhgt(ic), &
          levstomax(ic),&
          fldonlystomax(ic,:),fldstoatlev(ic),elevtn(ic),&
          rivsto(ic),fldsto(ic),rivdph(ic),flddph(ic),flddph1(ic),&
          fldelv1(ic),&
          fldwth(ic),fldfrc(ic),fldare(ic))
  enddo


  if(HYMAP3_routing_struc(n)%modele_energy_option>=2)then !ag
     me_staged(1,:)=real(rivsto,dp) !ag
     me_staged(2,:)=real(fldsto,dp) !ag
  endif !ag
  ! Network MPI: Unlike the original version, this path
  ! does not allocate or all-gather global state arrays each substep.
  ! The original implementation below is retained *unchanged* as the
  ! selected fallback for reservoir/bifurcation/management operators.
  use_network_mpi = HYMAP3_routing_struc(n)%network_mpi_flag==1
  sparse_operator_mpi=use_network_mpi.and. &
       HYMAP3_routing_struc(n)%network%noperator>0
  if(use_network_mpi)then
     ! MPI numerical parity: Freeze prior-step depths.
     ! Freeze local previous-step depth values BEFORE any cell is advanced.
     ! Cross-rank links already get the correct frozen values in down_halo;
     ! only same-rank links need these two extra snapshots.
     HYMAP3_routing_struc(n)%network%depth_old_riv=rivdph_pre
     HYMAP3_routing_struc(n)%network%depth_old_fld=flddph_pre
     call HYMAP3_network_exchange_downstates(n,rivelv,rivsto,rivdph, &
          rivdph_pre,fldelv1,fldsto,flddph1,flddph_pre, &
          HYMAP3_routing_struc(n)%network%down_halo)
  else
     ! Network MPI: LEGACY GLOBAL MPI PATH (unchanged).
     allocate(rivelv_glb(LIS_rc%glbnroutinggrid(n)))
     allocate(rivsto_glb(LIS_rc%glbnroutinggrid(n)))
     allocate(rivdph_glb(LIS_rc%glbnroutinggrid(n)))
     allocate(rivdph_pre_glb(LIS_rc%glbnroutinggrid(n)))
     allocate(fldelv1_glb(LIS_rc%glbnroutinggrid(n)))
     allocate(fldsto_glb(LIS_rc%glbnroutinggrid(n)))
     allocate(flddph1_glb(LIS_rc%glbnroutinggrid(n)))
     allocate(flddph_pre_glb(LIS_rc%glbnroutinggrid(n)))
     allocate(rivout_glb(LIS_rc%glbnroutinggrid(n)))
     allocate(fldout_glb(LIS_rc%glbnroutinggrid(n)))
     allocate(rivinf_glb(LIS_rc%glbnroutinggrid(n)))
     allocate(fldinf_glb(LIS_rc%glbnroutinggrid(n)))

     call HYMAP3_gather_tiles(n,rivelv,rivelv_glb)
     call HYMAP3_gather_tiles(n,rivsto,rivsto_glb)
     call HYMAP3_gather_tiles(n,rivdph,rivdph_glb)
     call HYMAP3_gather_tiles(n,rivdph_pre,rivdph_pre_glb)
     call HYMAP3_gather_tiles(n,fldelv1,fldelv1_glb)
     call HYMAP3_gather_tiles(n,fldsto,fldsto_glb)
     call HYMAP3_gather_tiles(n,flddph1,flddph1_glb)
     call HYMAP3_gather_tiles(n,flddph_pre,flddph_pre_glb)

     rivinf_glb=0.
     fldinf_glb=0.
  endif

  !urban drainage global variables
  if(flowtype==4)then
     ! Urban network MPI: The original full-domain urban
     ! allocations/gather remain active for network MPI option 0.
     if(.not.use_network_mpi)then
        allocate(drsto_glb(LIS_rc%glbnroutinggrid(n)))
        allocate(drout_glb(LIS_rc%glbnroutinggrid(n)))
        allocate(drinf_glb(LIS_rc%glbnroutinggrid(n)))
        call HYMAP3_gather_tiles(n,drsto,drsto_glb)
        drout_glb=0.
        drinf_glb=0.
     endif
  endif
  !================================================
  !get sealevel at outlets
  if(HYMAP3_routing_struc(n)%sealevelflag==1)then
     if(allocated(sealevelobs))deallocate(sealevelobs)
     allocate(sealevelobs(HYMAP3_routing_struc(n)%nsealevel))
     do isea=1,HYMAP3_routing_struc(n)%nsealevel
        call HYMAP3_resop_inter(time,HYMAP3_routing_struc(n)%ntsealevel, &
             HYMAP3_routing_struc(n)%tsealevel(isea,:),     &
             dble(HYMAP3_routing_struc(n)%sealevel(isea,:)),&
             mis,sealevelobs(isea))
     enddo
  endif
  !================================================
  do ic=1,nseqall
     ! Network MPI: Avoid repeating global x/y lookup
     ! for active network MPI; the legacy lookup stays in fallback.
     if(use_network_mpi)then
        icg=HYMAP3_routing_struc(n)%network%local2gl(ic)
     else
        call HYMAP3_map_l2g_index(n, ic,icg)
     endif
     icg_down=HYMAP3_routing_struc(n)%next_glb(icg)
     if(outlet(ic)==0)then
        ! Network MPI: Obtain downstream stage/storage
        ! from the owning rank. Cross-rank edges use the reverse halo;
        ! local edges directly access local arrays. LEGACY below retained.
        if(use_network_mpi)then
           down_slot=HYMAP3_routing_struc(n)%network%remote_down_slot(ic)
           if(down_slot>0)then
              rivelv_down= &
                   HYMAP3_routing_struc(n)%network%down_halo(1,down_slot)
              rivsto_down= &
                   HYMAP3_routing_struc(n)%network%down_halo(2,down_slot)
              rivdph_down= &
                   HYMAP3_routing_struc(n)%network%down_halo(3,down_slot)
              rivdph_pre_down= &
                   HYMAP3_routing_struc(n)%network%down_halo(4,down_slot)
              fldelv1_down= &
                   HYMAP3_routing_struc(n)%network%down_halo(5,down_slot)
              fldsto_down= &
                   HYMAP3_routing_struc(n)%network%down_halo(6,down_slot)
              flddph1_down= &
                   HYMAP3_routing_struc(n)%network%down_halo(7,down_slot)
              flddph_pre_down= &
                   HYMAP3_routing_struc(n)%network%down_halo(8,down_slot)
           else
              ic_down=HYMAP3_routing_struc(n)%network% &
                   gl2local(icg_down)
              rivelv_down=rivelv(ic_down)
              rivsto_down=rivsto(ic_down)
              rivdph_down=rivdph(ic_down)
              ! MPI numerical parity: Freeze prior-step depths.
              ! Live-array reads can use already-updated
              ! depth history depending on cell ordering.
              ! Read frozen start-of-substep values, matching the legacy
              ! global gather and the cross-rank halo state exchange.
              rivdph_pre_down= &
                   HYMAP3_routing_struc(n)%network%depth_old_riv(ic_down)
              fldelv1_down=fldelv1(ic_down)
              fldsto_down=fldsto(ic_down)
              flddph1_down=flddph1(ic_down)
              flddph_pre_down= &
                   HYMAP3_routing_struc(n)%network%depth_old_fld(ic_down)
           endif
        else
           rivelv_down=rivelv_glb(icg_down)
           rivsto_down=rivsto_glb(icg_down)
           rivdph_down=rivdph_glb(icg_down)
           rivdph_pre_down=rivdph_pre_glb(icg_down)
           fldelv1_down=fldelv1_glb(icg_down)
           fldsto_down=fldsto_glb(icg_down)
           flddph1_down=flddph1_glb(icg_down)
           flddph_pre_down=flddph_pre_glb(icg_down)
        endif
     elseif(outlet(ic)>0)then
        rivelv_down=min(-1.,rivelv(ic)-slpmin*nxtdst(ic))
        fldelv1_down=rivelv_down
        rivdph_pre_down=max(0.,-rivelv_down)
        flddph_pre_down=rivdph_pre_down
        rivdph_down=max(0.,-rivelv_down)
        flddph1_down=rivdph_down
        rivsto_down=1e20
        fldsto_down=1e20
        ! ================================================
        !temporary solution to speed up the run
        !get sealevel at outlets
        if(HYMAP3_routing_struc(n)%sealevelflag==1.and. &
             HYMAP3_routing_struc(n)%outletid(ic)/= &
             HYMAP3_routing_struc(n)%imis)then
           isea=HYMAP3_routing_struc(n)%outletid(ic)
           rivdph_down=max(0.,sealevelobs(isea)-rivelv_down)
           flddph1_down=max(0.,sealevelobs(isea)-fldelv1_down)
           rivdph_pre_down=rivdph_down
           flddph_pre_down=flddph1_down
        endif
     ! ================================================
     else
        write(LIS_logunit,*)"[ERR] Wrong outlet id",outlet(ic)
        call LIS_endrun()
     endif
     ! ================================================
     if(flowmap(ic)==1)then
        !Calculate river flow based on the kinematic wave equation
        call HYMAP3_calc_rivout_kine(outlet(ic),dt,rivelv(ic), &
             rivelv_down,nxtdst(ic),&
             rivwth(ic),sfcelv(ic),rivlen(ic),rivman(ic),slpmin, &
             rivsto(ic),rivdph(ic),rivout(ic),rivvel(ic))
        !Calculate floodplain
        if(floodflag==1)then
           !Calculate floodplain flow based on the kinematic wave equation
           call HYMAP3_calc_rivout_kine(outlet(ic),dt,fldelv1(ic), &
                fldelv1_down,&
                nxtdst(ic),fldwth(ic),sfcelv(ic),rivlen(ic),fldman(ic), &
                slpmin,&
                fldsto(ic),flddph1(ic),fldout(ic),fldvel(ic))
        elseif(floodflag==0)then
           !No floodplain dynamics
           call HYMAP3_no_floodplain_flow(fldelv1(ic),flddph1(ic), &
                fldout(ic),&
                fldvel(ic),sfcelv0(ic),fldout_pre(ic),flddph_pre(ic))
        else
           write(LIS_logunit,*) &
                "[ERR] HYMAP3 floodplain dynamics: unknown value"
           call LIS_endrun()
        endif
     elseif(flowmap(ic)==2.or.flowmap(ic)==3)then
        !Add option to merge the computation of river and
        !floodplain dynamics
        if(floodflag==2)then
           call HYMAP3_merge_river_floodplain(rivsto(ic),rivman(ic), &
                rivdph(ic),rivwth(ic),&
                fldsto(ic),fldman(ic),flddph1(ic),rivlen(ic), &
                rivdph_down,rivsto_down,fldsto_down,&
                tmpsto,tmpman,tmpdph,tmpwth,tmpsto_down,tmpdph_down)
           !Calculate river flow based on the local inertia wave equation
           call HYMAP3_calc_rivout_iner(time,ic,2,rslpmax,bckslpmax,mis,&
                outlet(ic),dt,rivelv(ic),rivelv_down,&
                elevtn(ic),nxtdst(ic), tmpwth,tmpsto,tmpsto_down,&
                tmpdph,tmpdph_down,rivlen(ic),tmpman,&
                grv,rivout(ic),rivvel(ic),sfcelv(ic), &
                rivout_pre(ic),rivdph_pre(ic),rivdph_pre_down)
           !No floodplain dynamics
           call HYMAP3_no_floodplain_flow(fldelv1(ic),flddph1(ic),&
                fldout(ic),fldvel(ic),sfcelv0(ic),fldout_pre(ic),&
                flddph_pre(ic))
        else
           !Calculate river flow based on the local inertia wave equation
           call HYMAP3_calc_rivout_iner(time,ic,1,rslpmax,bckslpmax,mis,&
                outlet(ic),dt,rivelv(ic),rivelv_down,&
                elevtn(ic),nxtdst(ic), rivwth(ic),rivsto(ic),rivsto_down,&
                rivdph(ic),rivdph_down,rivlen(ic),rivman(ic),&
                grv,rivout(ic),rivvel(ic),sfcelv(ic), &
                rivout_pre(ic),rivdph_pre(ic),rivdph_pre_down)

           !Calculate floodplain
           if(floodflag==1)then
              !Calculate floodplain flow based on the local inertia wave
              !equation
              call HYMAP3_calc_rivout_iner(time,ic,2,fslpmax,-fslpmax, &
                   rivout(ic),outlet(ic),dt,fldelv1(ic),fldelv1_down,&
                   elevtn(ic),nxtdst(ic),fldwth(ic),fldsto(ic),&
                   fldsto_down,&
                   flddph1(ic),flddph1_down,rivlen(ic),fldman(ic),&
                   grv,fldout(ic),fldvel(ic),sfcelv0(ic),  &
                   fldout_pre(ic),flddph_pre(ic),flddph_pre_down)
           elseif(floodflag==0)then
              !No floodplain dynamics
              call HYMAP3_no_floodplain_flow(fldelv1(ic),flddph1(ic),&
                   fldout(ic),fldvel(ic),sfcelv0(ic),fldout_pre(ic),&
                   flddph_pre(ic))
           else
              write(LIS_logunit,*)"HYMAP3 floodplain dynamics: unknown value"
              call LIS_endrun()
           endif
        endif
     !Urban flood modeling
     elseif(flowmap(ic)==4)then
        !compute urban drainage outflow
        call HYMAP3_calc_urb_drain_out(dt,drrad,drman,drslp,drstomax(ic),&
             drtotlgh(ic),drnoutlet(ic),drsto(ic),drout(ic))

        !Calculate river flow based on the local inertia wave equation
        call HYMAP3_calc_rivout_iner(time,ic,1,rslpmax,bckslpmax,mis, &
             outlet(ic),dt,rivelv(ic),rivelv_down,&
             elevtn(ic),nxtdst(ic), rivwth(ic),rivsto(ic),rivsto_down,&
             rivdph(ic),rivdph_down,rivlen(ic),rivman(ic),&
             grv,rivout(ic),rivvel(ic),sfcelv(ic), &
             rivout_pre(ic),rivdph_pre(ic),rivdph_pre_down)

        !Calculate floodplain flow based on the local inertia wave equation
        call HYMAP3_calc_rivout_iner(time,ic,2,fslpmax,-fslpmax, &
             rivout(ic),outlet(ic),dt,fldelv1(ic),fldelv1_down,&
             elevtn(ic),nxtdst(ic),fldwth(ic),fldsto(ic),fldsto_down,&
             flddph1(ic),flddph1_down,rivlen(ic),fldman(ic),&
             grv,fldout(ic),fldvel(ic),sfcelv0(ic),  &
             fldout_pre(ic),flddph_pre(ic),flddph_pre_down)!,&
        !Urban flood modeling over kinematic-dominated flow (use
        !kinematic wave)
     elseif(flowmap(ic)==5)then
        !compute urban drainage outflow
        call HYMAP3_calc_urb_drain_out(dt,drrad,drman,drslp,drstomax(ic),&
             drtotlgh(ic),drnoutlet(ic),drsto(ic),drout(ic))

        !Calculate river flow based on the kinematic wave equation
        call HYMAP3_calc_rivout_kine(outlet(ic),dt,rivelv(ic), &
             rivelv_down,nxtdst(ic),&
             rivwth(ic),sfcelv(ic),rivlen(ic),rivman(ic),slpmin, &
             rivsto(ic),rivdph(ic),rivout(ic),rivvel(ic))

        !Calculate floodplain flow based on the kinematic wave equation
        call HYMAP3_calc_rivout_kine(outlet(ic),dt,fldelv1(ic), &
             fldelv1_down,&
             nxtdst(ic),fldwth(ic),sfcelv(ic),rivlen(ic),fldman(ic), &
             slpmin,&
             fldsto(ic),flddph1(ic),fldout(ic),fldvel(ic))
     else
        write(LIS_logunit,*) &
             "HYMAP3 routing method: unknown value", ic, flowmap(ic)
        call LIS_endrun()
     endif
  enddo
  ! ================================================

  ! Network MPI: Exchange only the cross-rank outflows;
  ! tributary sums retain the global source-cell addition order.
  if(use_network_mpi)then
     call HYMAP3_network_accumulate_inflows(n,rivout,fldout,rivinf,fldinf)
  else
     ! Network MPI: LEGACY GATHER + GLOBAL ACCUMULATION.
     call HYMAP3_gather_tiles(n,rivout,rivout_glb)
     call HYMAP3_gather_tiles(n,fldout,fldout_glb)
     call HYMAP3_gather_tiles(n,rivdph_pre,rivdph_pre_glb)

     !get global grid inflow
     do icg=1,LIS_rc%glbnroutinggrid(n)
        if(HYMAP3_routing_struc(n)%outlet_glb(icg)==0)then
           icg_down=HYMAP3_routing_struc(n)%next_glb(icg)
           rivinf_glb(icg_down)=rivinf_glb(icg_down)+rivout_glb(icg)
           fldinf_glb(icg_down)=fldinf_glb(icg_down)+fldout_glb(icg)
        endif
     enddo
     call HYMAP3_map_g2l(n, rivinf_glb,rivinf)
     call HYMAP3_map_g2l(n, fldinf_glb,fldinf)
  endif
  ! Network MPI phase 2: Original optional operators need
  ! values only at dam, bifurcation, management and insertion locations.
  ! Gather those cells to rank 0 with point-to-point MPI, not full arrays.
  ! Root-only arrays keep the original global indexing/physics unchanged.
  if(sparse_operator_mpi)then
     allocate(op_states(11,HYMAP3_routing_struc(n)%network%noperator))
     call HYMAP3_network_operator_gather(n,rivelv,rivdph,rivdph_pre, &
          rivsto,fldsto,runoff,sfcelv,rivout,fldout,rivinf,fldinf,op_states)
     if(LIS_masterproc)then
        ng_operator=LIS_rc%glbnroutinggrid(n)
        allocate(rivelv_glb(ng_operator),rivdph_glb(ng_operator))
        allocate(rivdph_pre_glb(ng_operator))
        allocate(rivsto_glb(ng_operator),fldsto_glb(ng_operator))
        allocate(rivout_glb(ng_operator),fldout_glb(ng_operator))
        allocate(rivinf_glb(ng_operator),fldinf_glb(ng_operator))
        ! Network MPI phase 2: Do not zero entire global
        ! arrays: only mapped operator cells are ever read or modified.
        ! Each required value is populated below, reducing memory traffic
        ! from O(global cells) to O(operator cells) per routing substep.
        if(resopflag>0)then
           allocate(runoff_glb(ng_operator))
           if(resopflag==2)allocate(sfcelv_glb(ng_operator))
        endif
        do iop=1,HYMAP3_routing_struc(n)%network%noperator
           op_gid=HYMAP3_routing_struc(n)%network%op_gid(iop)
           rivelv_glb(op_gid)=op_states(1,iop)
           rivdph_glb(op_gid)=op_states(2,iop)
           rivdph_pre_glb(op_gid)=op_states(3,iop)
           rivsto_glb(op_gid)=op_states(4,iop)
           fldsto_glb(op_gid)=op_states(5,iop)
           if(resopflag>0)then
              runoff_glb(op_gid)=op_states(6,iop)
              if(resopflag==2)sfcelv_glb(op_gid)=op_states(7,iop)
           endif
           rivout_glb(op_gid)=op_states(8,iop)
           fldout_glb(op_gid)=op_states(9,iop)
           rivinf_glb(op_gid)=op_states(10,iop)
           fldinf_glb(op_gid)=op_states(11,iop)
        enddo
     endif
     deallocate(op_states)
  endif

  ! ================================================
  ! river bifurcation
  if(HYMAP3_routing_struc(n)%bifflag==1)then
     ! Network MPI phase 2: The original loop executed on
     ! all ranks, with only master changes broadcast to the flow fields.
     ! Under network MPI the master alone performs those SAME equations.
     if(.not.use_network_mpi.or.LIS_masterproc)then
        do ibif=1,HYMAP3_routing_struc(n)%nbif
           icg=HYMAP3_routing_struc(n)%bifloc(ibif,1)
           icg_down=HYMAP3_routing_struc(n)%bifloc(ibif,2)
           HYMAP3_routing_struc(n)%bifout(ibif)=0.
           do ielv=1,HYMAP3_routing_struc(n)%nbifelv
              bifelv1=HYMAP3_routing_struc(n)%bifelv(ibif)+ &
                   HYMAP3_routing_struc(n)%bifdelv(ielv)
              sfcelv1=rivelv_glb(icg)+rivdph_glb(icg)
              if(HYMAP3_routing_struc(n)%bifwth(ibif,ielv)>0.and. &
                   sfcelv1>bifelv1)then
                 bifsto1=max(0.,rivsto_glb(icg)+fldsto_glb(icg)- &
                      HYMAP3_routing_struc(n)%bifsto(ibif,ielv)-&
                      (rivout_glb(icg)+fldout_glb(icg)+ &
                      HYMAP3_routing_struc(n)%bifout(ibif))*dt)
                 bifsto1_down=max(0.,rivsto_glb(icg_down)+ &
                      fldsto_glb(icg_down)-(max(0.,rivout_glb(icg_down))+&
                      max(0.,fldout_glb(icg_down)))*dt)
                 call HYMAP3_calc_bifout_iner(dt,rivelv_glb(icg),&
                      rivelv_glb(icg_down),&
                      bifelv1,HYMAP3_routing_struc(n)%biflen(ibif),&
                      HYMAP3_routing_struc(n)%bifwth(ibif,ielv),bifsto1,&
                      bifsto1_down,rivdph_glb(icg),rivdph_glb(icg_down),&
                      HYMAP3_routing_struc(n)%bifman(ielv),grv,bifout1, &
                      HYMAP3_routing_struc(n)%bifout_pre(ibif),&
                      rivdph_pre_glb(icg),rivdph_pre_glb(icg_down))
                 HYMAP3_routing_struc(n)%bifout(ibif)= &
                      HYMAP3_routing_struc(n)%bifout(ibif)+bifout1
              endif
           enddo
           rivout_glb(icg)=rivout_glb(icg)+ &
                HYMAP3_routing_struc(n)%bifout(ibif)
           rivinf_glb(icg_down)=rivinf_glb(icg_down)+ &
                HYMAP3_routing_struc(n)%bifout(ibif)
        enddo
     endif
     ! Network MPI phase 2: Full-domain broadcast remains
     ! unchanged in legacy mode. Network mode defers sparse scatter until
     ! all operators have run, preserving their original sequence.
     if(.not.use_network_mpi)then
#if (defined SPMD)
        call MPI_BCAST(rivout_glb, &
             LIS_rc%glbnroutinggrid(n), &
             MPI_REAL,0, &
             LIS_mpi_comm, status)

        call MPI_BCAST(rivinf_glb, &
             LIS_rc%glbnroutinggrid(n), &
             MPI_REAL,0, &
             LIS_mpi_comm, status)
#endif
        call HYMAP3_map_g2l(n, rivout_glb,rivout)
        call HYMAP3_map_g2l(n, rivinf_glb,rivinf)
     endif ! Network MPI phase 2: legacy bifurcation communication
  endif
  ! ================================================
  !Urban flood modeling
  if(flowtype==4)then
     ! Urban network MPI: Exchange only cross-processor drainage links.
     ! Select sparse drainage transfer or the active legacy fallback.
     if(use_network_mpi)then
        ! Only cross-processor drainage links exchange outflow. The
        ! receiving rank adds drainage and river inflow in global order.
        call HYMAP3_network_accumulate_urban(n,drout,drinf,rivinf)
     else
        ! Urban network MPI: Unmodified legacy MPI fallback.
        call HYMAP3_gather_tiles(n,drout,drout_glb)
        if(LIS_masterproc) then
           !get global grid inflow
           do icg=1,LIS_rc%glbnroutinggrid(n)
              icg_down=HYMAP3_routing_struc(n)%next_glb(icg)
              if(icg_down>0)then
                 if(HYMAP3_routing_struc(n)%droutlet_glb(icg)==0)then
                    drinf_glb(icg_down)=drinf_glb(icg_down)+drout_glb(icg)
                 else
                    rivinf_glb(icg_down)=rivinf_glb(icg_down)+drout_glb(icg)
                 endif
              endif
           enddo
        endif
#if (defined SPMD)
        call MPI_BCAST(drinf_glb, &
             LIS_rc%glbnroutinggrid(n), &
             MPI_REAL,0, &
             LIS_mpi_comm, status)
#endif
        call HYMAP3_map_g2l(n, drinf_glb,drinf)
        ! Urban network MPI: Water-balance correction in
        ! LEGACY mode: the original code increased rivinf_glb on root
        ! for drains entering rivers, but never distributed that change.
#if (defined SPMD)
        call MPI_BCAST(rivinf_glb, &
             LIS_rc%glbnroutinggrid(n), &
             MPI_REAL,0,LIS_mpi_comm,status)
#endif
        call HYMAP3_map_g2l(n,rivinf_glb,rivinf)
     endif

     !Update water storage in urban drainage network
     do ic=1,nseqall
        if(flowmap(ic)==4)then
           call HYMAP3_calc_urban_drain_stonxt(dt,drvel,drtotwth(ic), &
                drstomax(ic),drout(ic),drinf(ic),rivdph(ic),drsto(ic), &
                rivsto(ic))
        endif
     enddo

  endif
  ! ================================================
  !reservoir simulation
  if(HYMAP3_routing_struc(n)%resopflag>0)then
     if(.not.use_network_mpi)then
        allocate(runoff_glb(LIS_rc%glbnroutinggrid(n)))
        call HYMAP3_gather_tiles(n,runoff,runoff_glb)
        call HYMAP3_gather_tiles(n,rivsto,rivsto_glb)
        call HYMAP3_gather_tiles(n,fldsto,fldsto_glb)
        ! MPI collectives must be called by all ranks, outside the reservoir
        ! loop.
        if(HYMAP3_routing_struc(n)%resopflag==2)then
           allocate(sfcelv_glb(LIS_rc%glbnroutinggrid(n)))
           call HYMAP3_gather_tiles(n,sfcelv,sfcelv_glb)
        endif
     endif

     ! Apply all reservoir operations once on the global master arrays.
     ! Global indices are valid even when the master owns neither local cell.
     if(LIS_masterproc)then
        do iresop=1,HYMAP3_routing_struc(n)%nresop
           icg=HYMAP3_routing_struc(n)%resoploc_glb(iresop)
           icg_down=HYMAP3_routing_struc(n)%resoploc_dwn_glb(iresop)
           inflow=rivinf_glb(icg)+fldinf_glb(icg)
           rivout_glb(icg)=rivout_glb(icg)+fldout_glb(icg)
           rivinf_glb(icg_down)=rivinf_glb(icg_down)+fldinf_glb(icg_down)
           fldout_glb(icg)=0.
           fldinf_glb(icg_down)=0.
           if(HYMAP3_routing_struc(n)%resopflag==1)then
              call HYMAP3_resop_main_glb(mis,nz,time,dt,inflow,&
                   rivsto_glb(icg),&
                   fldsto_glb(icg),&
                   runoff_glb(icg),&
                   rivelv_glb(icg_down),&
                   rivdph_glb(icg_down),&
                   HYMAP3_routing_struc(n)%elevtn_resop(iresop),&
                   HYMAP3_routing_struc(n)%fldhgt_resop(iresop,:),&
                   HYMAP3_routing_struc(n)%fldstomax_resop(iresop,:),&
                   HYMAP3_routing_struc(n)%grarea_resop(iresop),&
                   HYMAP3_routing_struc(n)%rivstomax_resop(iresop),&
                   HYMAP3_routing_struc(n)%rivelv_resop(iresop),&
                   HYMAP3_routing_struc(n)%rivlen_resop(iresop),&
                   HYMAP3_routing_struc(n)%rivwth_resop(iresop),&
                   HYMAP3_routing_struc(n)%resoptype(iresop),&
                   HYMAP3_routing_struc(n)%ntresop,&
                   HYMAP3_routing_struc(n)%tresopalt(iresop,:),&
                   HYMAP3_routing_struc(n)%resopalt(iresop,:),&
                   HYMAP3_routing_struc(n)%resopoutmin(iresop),&
                   rivout_glb(icg),&
                   rivinf_glb(icg_down))
           elseif(HYMAP3_routing_struc(n)%resopflag==2)then
              call HYMAP3_resop_main_glb_Yassin(mis,nz,time,dt,inflow,&
                   rivsto_glb(icg),&
                   fldsto_glb(icg),&
                   runoff_glb(icg),&
                   sfcelv_glb(icg),&
                   HYMAP3_routing_struc(n)%maxsto_resop(iresop),&
                   HYMAP3_routing_struc(n)%inidis_resop(iresop),&
                   HYMAP3_routing_struc(n)%inisto_resop(iresop),&
                   HYMAP3_routing_struc(n)%dwndis_resop(iresop),&
                   HYMAP3_routing_struc(n)%deadis_resop(iresop),&
                   HYMAP3_routing_struc(n)%minsto_mo_resop(iresop,:),&
                   HYMAP3_routing_struc(n)%nupsto_mo_resop(iresop,:),&
                   HYMAP3_routing_struc(n)%uppsto_mo_resop(iresop,:),&
                   HYMAP3_routing_struc(n)%mindis_mo_resop(iresop,:),&
                   HYMAP3_routing_struc(n)%nupdis_mo_resop(iresop,:),&
                   HYMAP3_routing_struc(n)%uppdis_mo_resop(iresop,:),&
                   HYMAP3_routing_struc(n)%ncurve_resop(iresop),&
                   HYMAP3_routing_struc(n)%elev_curve_resop( &
                   iresop,1:HYMAP3_routing_struc(n)%ncurve_resop(iresop)),&
                   HYMAP3_routing_struc(n)%vol_curve_resop( &
                   iresop,1:HYMAP3_routing_struc(n)%ncurve_resop(iresop)),&
                   rivout_glb(icg),&
                   rivinf_glb(icg_down))
           endif
        enddo
     endif

     ! Network MPI phase 2: Original global broadcasts
     ! remain active only for option 0. Network mode returns sparse data
     ! once, after all optional operators have finished their updates.
     if(.not.use_network_mpi)then
     ! Distribute master-updated river/floodplain flows to every rank,
     ! including processors that own the reservoir or downstream cell.
#if (defined SPMD)
        call MPI_BCAST(rivout_glb, &
             LIS_rc%glbnroutinggrid(n), &
             MPI_REAL,0, &
             LIS_mpi_comm, status)
        call MPI_BCAST(fldout_glb, &
             LIS_rc%glbnroutinggrid(n), &
             MPI_REAL,0, &
             LIS_mpi_comm, status)
        call MPI_BCAST(rivinf_glb, &
             LIS_rc%glbnroutinggrid(n), &
             MPI_REAL,0, &
             LIS_mpi_comm, status)
        call MPI_BCAST(fldinf_glb, &
             LIS_rc%glbnroutinggrid(n), &
             MPI_REAL,0, &
             LIS_mpi_comm, status)
#endif
        call HYMAP3_map_g2l(n, rivout_glb,rivout)
        call HYMAP3_map_g2l(n, fldout_glb,fldout)
        call HYMAP3_map_g2l(n, rivinf_glb,rivinf)
        call HYMAP3_map_g2l(n, fldinf_glb,fldinf)
     endif ! Network MPI phase 2: legacy reservoir communication
  endif

  ! ================================================
  ! water management rules
  if(HYMAP3_routing_struc(n)%managflag==1)then
     if(LIS_masterproc) then
        do ic=1,HYMAP3_routing_struc(n)%nmanag
           icg=HYMAP3_routing_struc(n)%managloc(ic,1)
           icg_down1=HYMAP3_routing_struc(n)%managloc(ic,2)
           icg_down=HYMAP3_routing_struc(n)%next_glb(icg)
           rivout_glb(icg)=rivout_glb(icg)+fldout_glb(icg)
           rivinf_glb(icg_down1)=rivinf_glb(icg_down1)+ &
                fldinf_glb(icg_down1)
           rivinf_glb(icg_down)=rivinf_glb(icg_down)+fldinf_glb(icg_down)
           fldout_glb(icg)=0.
           fldinf_glb(icg_down1)=0.
           fldinf_glb(icg_down)=0.
           call HYMAP3_manag_rules(time, &
                HYMAP3_routing_struc(n)%managtype(ic),&
                HYMAP3_routing_struc(n)%nmanagcoef,&
                HYMAP3_routing_struc(n)%managqmax(ic),&
                HYMAP3_routing_struc(n)%managact(ic),&
                HYMAP3_routing_struc(n)%managcoef(ic,:),&
                rivout_glb(icg),rivinf_glb(icg_down), &
                rivinf_glb(icg_down1))
        enddo
     endif
     ! Network MPI phase 2: Defer updates to sparse scatter.
     if(.not.use_network_mpi)then
#if (defined SPMD)
        call MPI_BCAST(rivout_glb, &
             LIS_rc%glbnroutinggrid(n), &
             MPI_REAL,0, &
             LIS_mpi_comm, status)
        call MPI_BCAST(fldout_glb, &
             LIS_rc%glbnroutinggrid(n), &
             MPI_REAL,0, &
             LIS_mpi_comm, status)
        call MPI_BCAST(rivinf_glb, &
             LIS_rc%glbnroutinggrid(n), &
             MPI_REAL,0, &
             LIS_mpi_comm, status)
        call MPI_BCAST(fldinf_glb, &
             LIS_rc%glbnroutinggrid(n), &
             MPI_REAL,0, &
             LIS_mpi_comm, status)
#endif
        call HYMAP3_map_g2l(n, rivout_glb,rivout)
        call HYMAP3_map_g2l(n, fldout_glb,fldout)
        call HYMAP3_map_g2l(n, rivinf_glb,rivinf)
        call HYMAP3_map_g2l(n, fldinf_glb,fldinf)
     endif ! Network MPI phase 2: legacy management communication
  endif
  ! ================================================
  !fixes for global loop and rivout/fldout updates
  !direct streamflow insertion
  if(HYMAP3_routing_struc(n)%insertflag==1)then
     if(LIS_masterproc) then
        do icg=1,LIS_rc%glbnroutinggrid(n)
           if(minval(abs(HYMAP3_routing_struc(n)%insertloc-icg))==0)then
              iloc=minloc(abs(HYMAP3_routing_struc(n)%insertloc-icg))
              icg_down=HYMAP3_routing_struc(n)%next_glb(icg)
              rivout_glb(icg)=rivout_glb(icg)+fldout_glb(icg)
              rivinf_glb(icg_down)=rivinf_glb(icg_down)+ &
                   fldinf_glb(icg_down)
              fldout_glb(icg)=0.
              fldinf_glb(icg_down)=0.
              !get linearly intepolated observed streamflow
              call HYMAP3_resop_inter(time, &
                   HYMAP3_routing_struc(n)%ntinsert,&
                   HYMAP3_routing_struc(n)%tinsert(iloc(1),:),&
                   dble(HYMAP3_routing_struc(n)%insertdis(iloc(1),:)),&
                   mis,disobs)
              disdif=rivout_glb(icg)-real(disobs)
              rivout_glb(icg)=disobs
              rivinf_glb(icg_down)=rivinf_glb(icg_down)-disdif
           endif
        enddo
     endif
     ! Network MPI phase 2: Defer gauge changes to sparse scatter.
     if(.not.use_network_mpi)then
#if (defined SPMD)
        call MPI_BCAST(rivout_glb, &
             LIS_rc%glbnroutinggrid(n), &
             MPI_REAL,0, &
             LIS_mpi_comm, status)
        call MPI_BCAST(fldout_glb, &
             LIS_rc%glbnroutinggrid(n), &
             MPI_REAL,0, &
             LIS_mpi_comm, status)
        call MPI_BCAST(rivinf_glb, &
             LIS_rc%glbnroutinggrid(n), &
             MPI_REAL,0, &
             LIS_mpi_comm, status)
        call MPI_BCAST(fldinf_glb, &
             LIS_rc%glbnroutinggrid(n), &
             MPI_REAL,0, &
             LIS_mpi_comm, status)
#endif
        call HYMAP3_map_g2l(n, rivout_glb,rivout)
        call HYMAP3_map_g2l(n, fldout_glb,fldout)
        call HYMAP3_map_g2l(n, rivinf_glb,rivinf)
        call HYMAP3_map_g2l(n, fldinf_glb,fldinf)
     endif !Network MPI phase 2: legacy streamflow insertion communication
  endif

  ! Network MPI phase 2: All optional operators have now
  ! executed in their ORIGINAL order on master. Return only changed-cell
  ! flows to their owning ranks. One sparse gather/scatter per substep
  ! replaces multiple global gathers and broadcasts.
  if(sparse_operator_mpi)then
     call HYMAP3_network_operator_scatter(n, &
          rivout_glb,fldout_glb,rivinf_glb,fldinf_glb, &
          rivout,fldout,rivinf,fldinf)
     if(HYMAP3_routing_struc(n)%bifflag==1)then
        ! Keep bifurcation-state arrays consistent for restart/output,
        ! although only master uses them to compute the next substep.
#if (defined SPMD)
        call MPI_BCAST(HYMAP3_routing_struc(n)%bifout, &
             HYMAP3_routing_struc(n)%nbif,MPI_REAL,0,LIS_mpi_comm,status)
        call MPI_BCAST(HYMAP3_routing_struc(n)%bifout_pre, &
             HYMAP3_routing_struc(n)%nbif,MPI_REAL,0,LIS_mpi_comm,status)
#endif
     endif
     if(LIS_masterproc)then
        deallocate(rivelv_glb,rivdph_glb,rivdph_pre_glb)
        deallocate(rivsto_glb,fldsto_glb,rivout_glb,fldout_glb)
        deallocate(rivinf_glb,fldinf_glb)
     endif
  endif

  ! ================================================

  !ag Enforce DONOR-WIDE, rather than per-link, discharge availability.
  !ag Local-inertia already caps an individual reverse link to downstream
  !ag storage, but several negative-flow tributaries can collectively
  !ag withdraw more than their shared downstream donor has available.
  !ag Correct the signed link flux before computing BOTH downstream inflow
  !ag and hydraulic storage; no water is created by clipping storage to 0.
  !ag This pilot path is one process, with full catchment-network MPI mapping.
  if(HYMAP3_routing_struc(n)%modele_energy_option>=2)then !ag
     if(.not.use_network_mpi)then !ag
        write(LIS_logunit,*) '[ERR] ModelE donor limiter requires network MPI routing option 1' !ag
        call LIS_endrun() !ag
     endif !ag
     !ag ModelE shares the native reach-owner map with hydraulic network MPI.
     !ag The global donor limiter runs identically on all ranks after a
     !ag small ALLGATHERV, so cross-rank reverse flows are capped together.
     me_ng=LIS_rc%glbnroutinggrid(n) !ag
     allocate(me_down_local(nseqall),me_out_local(nseqall), & !ag
          me_global_to_local(me_ng)) !ag
     me_global_to_local=0 !ag
     do me_j=1,nseqall !ag
        call HYMAP3_map_l2g_index(n,me_j,me_gid) !ag
        if(me_gid<1.or.me_gid>me_ng)then !ag
           write(LIS_logunit,*) '[ERR] ModelE local reach map invalid' !ag
           call LIS_endrun() !ag
        endif !ag
        me_global_to_local(me_gid)=me_j !ag
     enddo !ag
     do me_j=1,nseqall !ag
        call HYMAP3_map_l2g_index(n,me_j,me_gid) !ag
        me_out_local(me_j)=HYMAP3_routing_struc(n)%outlet_glb(me_gid) !ag
        me_down_local(me_j)=0 !ag
        if(me_out_local(me_j)==0)then !ag
           me_dest_gid=HYMAP3_routing_struc(n)%next_glb(me_gid) !ag
           if(me_dest_gid<1.or.me_dest_gid>me_ng)then !ag
              write(LIS_logunit,*) '[ERR] ModelE graph destination invalid' !ag
              call LIS_endrun() !ag
           endif !ag
           if(HYMAP3_routing_struc(n)%network%owner(me_dest_gid)==LIS_localPet)then !ag
              me_down_local(me_j)=me_global_to_local(me_dest_gid) !ag
              if(me_down_local(me_j)==0)then !ag
                 write(LIS_logunit,*) '[ERR] ModelE graph owner mismatch' !ag
                 call LIS_endrun() !ag
              endif !ag
           else !ag
              me_out_local(me_j)=1 !ag Remote heat edge uses MPI packets.
           endif !ag
        endif !ag
     enddo !ag
     allocate(me_gqr(me_ng),me_gqf(me_ng),me_gsr(me_ng),me_gsf(me_ng), & !ag
          me_gstage(2,me_ng),me_gnext(me_ng),me_gout(me_ng)) !ag
     call HYMAP3_gather_tiles(n,rivout,me_gqr) !ag
     call HYMAP3_gather_tiles(n,fldout,me_gqf) !ag
     call HYMAP3_gather_tiles(n,real(me_staged(1,:)),me_gsr) !ag
     call HYMAP3_gather_tiles(n,real(me_staged(2,:)),me_gsf) !ag
     me_gstage(1,:)=real(me_gsr,dp);me_gstage(2,:)=real(me_gsf,dp) !ag
     me_gout=HYMAP3_routing_struc(n)%outlet_glb !ag
     me_gnext=HYMAP3_routing_struc(n)%next_glb !ag
     where(me_gout/=0)me_gnext=0 !ag
     call thermal_limit_donor_discharge(real(dt,dp),me_gstage, & !ag
          me_gnext,me_gout,me_gqr,me_gqf,me_limited_reaches, & !ag
          me_trimmed_m3,me_status,me_reason) !ag
     if(me_status/=0)then !ag
        write(LIS_logunit,*) '[ERR] ModelE MPI donor limiter: ',trim(me_reason) !ag
        call LIS_endrun() !ag
     endif !ag
     allocate(me_before_qr(nseqall),me_before_qf(nseqall)) !ag
     me_before_qr=rivout;me_before_qf=fldout !ag
     call HYMAP3_map_g2l(n,me_gqr,rivout) !ag
     call HYMAP3_map_g2l(n,me_gqf,fldout) !ag
     if(me_limited_reaches>0)then !ag
        do ic=1,nseqall !ag
           if(rivout(ic)/=me_before_qr(ic))then !ag
              if(me_before_qr(ic)/=0.)rivvel(ic)=rivvel(ic)* & !ag
                   (rivout(ic)/me_before_qr(ic)) !ag
              rivout_pre(ic)=rivout(ic) !ag
           endif !ag
           if(fldout(ic)/=me_before_qf(ic))then !ag
              if(me_before_qf(ic)/=0.)fldvel(ic)=fldvel(ic)* & !ag
                   (fldout(ic)/me_before_qf(ic)) !ag
              fldout_pre(ic)=fldout(ic) !ag
           endif !ag
        enddo !ag
        if(LIS_masterproc)write(LIS_logunit,*) & !ag
             '[INFO] ModelE donor-limited hydraulic fluxes: ', & !ag
             me_limited_reaches,' donor compartments, trimmed_m3=',me_trimmed_m3 !ag
     endif !ag
     call HYMAP3_network_accumulate_inflows(n,rivout,fldout,rivinf,fldinf) !ag
     if(LIS_npes>1)then !ag
        !ag Build exact cross-rank flux plan from the SAME limited q.
        me_mpi%comm=LIS_mpi_comm !ag
        me_mpi%out_count=HYMAP3_routing_struc(n)%network%out_count !ag
        me_mpi%out_off=HYMAP3_routing_struc(n)%network%out_off !ag
        me_mpi%in_count=HYMAP3_routing_struc(n)%network%in_count !ag
        me_mpi%in_off=HYMAP3_routing_struc(n)%network%in_off !ag
        me_mpi%out_src=HYMAP3_routing_struc(n)%network%out_src_local !ag
        me_mpi%in_dst=HYMAP3_routing_struc(n)%network%in_dst_local !ag
        allocate(me_mpi%out_qdt(2,size(me_mpi%out_src)), & !ag
             me_mpi%in_qdt(2,size(me_mpi%in_dst))) !ag
        do me_k=1,size(me_mpi%out_src) !ag
           me_j=me_mpi%out_src(me_k) !ag
           me_mpi%out_qdt(:,me_k)=real([rivout(me_j),fldout(me_j)],dp)*dt !ag
        enddo !ag
        me_mpi%in_qdt=real(HYMAP3_routing_struc(n)%network%flux_recvbuf,dp)*dt !ag
     endif !ag
  endif !ag

  !Update water storage in rivers and floodplains
  do ic=1,nseqall
     call HYMAP3_calc_stonxt(dt,rivout(ic),fldout(ic),rivinf(ic), &
          fldinf(ic),rivsto(ic),fldsto(ic))
  enddo

  if(HYMAP3_routing_struc(n)%modele_energy_option>=2)then !ag
     me_postflow(1,:)=real(rivsto,dp) !ag
     me_postflow(2,:)=real(fldsto,dp) !ag
  endif !ag
  ! ================================================
  !Calculate runoff in the river network for the current time step
  do ic=1,nseqall
     if(outlet(ic)==mis)cycle
     call HYMAP3_calc_runoff(dt,fldfrc(ic),runoff(ic),rivsto(ic),&
          fldsto(ic))
  enddo

  !ag Refresh water level, inundated fraction and total inundated area
  !ag AFTER hydraulic storage/runoff updates, rather than feeding ModelE
  !ag stale geometry computed before routing. The stage routine also
  !ag repartitions river/flood volume: pass SCRATCH storage copies so this
  !ag diagnostic refresh does not add a second untracked hydraulic transfer.
  !ag Do not affect legacy HyMAP with ModelE disabled.
  if(HYMAP3_routing_struc(n)%modele_energy_option>=2)then !ag
     do ic=1,nseqall !ag
        if(outlet(ic)==mis)cycle !ag
        me_geom_rivsto=rivsto(ic) !ag
        me_geom_fldsto=fldsto(ic) !ag
        call HYMAP3_calc_fldstg_lev(nz,grarea(ic),rivlen(ic),rivwth(ic), & !ag
             rivstomax(ic),fldstomax(ic,:),fldhgt(ic,:),rivare(ic), & !ag
             levhgt(ic),levstomax(ic),fldonlystomax(ic,:), & !ag
             fldstoatlev(ic),elevtn(ic),me_geom_rivsto, & !ag
             me_geom_fldsto,rivdph(ic),flddph(ic),flddph1(ic), & !ag
             fldelv1(ic),fldwth(ic),fldfrc(ic),fldare(ic)) !ag
     enddo !ag
  endif !ag

  !ag Single ModelE timestep call: one invocation per hydraulic substep.
  !ag All thermal physics are encapsulated inside this module.
  !ag Option 2: runnable warm-liquid one-way pilot, strict serial budget.
  !ag Option 1: disabled until Noah-MP internal two-way budgets are correct.
  if(HYMAP3_routing_struc(n)%modele_energy_option>=2)then !ag
     me_final(1,:)=real(rivsto,dp) !ag
     me_final(2,:)=real(fldsto,dp) !ag
     me_lateral=me_final-me_postflow !ag Record actual lateral changes
     !ag Partition the actual Qs/Qsb outgoing enthalpy by positive
     !ag hydraulic lateral increments, in the same two compartments.
     do ic=1,nseqall !ag
        me_total_h=sum(me_hrelease(:,ic)) !ag
        me_total_positive=sum(max(0._dp,me_lateral(:,ic))) !ag
        if(me_total_h==0._dp)cycle !ag
        if(me_total_positive<=0._dp)then !ag
           write(LIS_logunit,*) '[ERR] ModelE Q energy without wet lateral receiver',ic !ag
           call LIS_endrun() !ag
        endif !ag
        me_lheat(:,ic)=max(0._dp,me_lateral(:,ic))/me_total_positive*me_total_h !ag
     enddo !ag
     me_area_r=real(rivare,dp) !ag Keep area when ice covers a hydraulically dry reach.
     me_area_f=merge(max(0._dp,real(fldare-rivare,dp)),0._dp,fldsto>0.) !ag
     if(.not.allocated(HYMAP3_routing_struc(n)%modele_ctx))then !ag
        write(LIS_logunit,*) "[ERR] ModelE ensemble context is not allocated" !ag
        call LIS_endrun() !ag
     endif !ag
     if(LIS_npes>1)then !ag
        call HYMAP3_ModelE_step(HYMAP3_routing_struc(n)%modele_ctx(m), & !ag
          real(dt,dp),me_old,me_staged,me_final,me_lateral, & !ag
          me_area_r,me_area_f,real(rivdph,dp),real(flddph,dp), & !ag
          real(rivvel,dp),real(fldvel,dp),real(rivout,dp), & !ag
          real(fldout,dp),me_down_local,me_out_local, & !ag
          me_budget,me_status,me_reason,mpi_links=me_mpi,lateral_heat_j=me_lheat) !ag
     else !ag
     call HYMAP3_ModelE_step(HYMAP3_routing_struc(n)%modele_ctx(m), & !ag
          real(dt,dp),me_old,me_staged,me_final,me_lateral, & !ag
          me_area_r,me_area_f,real(rivdph,dp),real(flddph,dp), & !ag
          real(rivvel,dp),real(fldvel,dp),real(rivout,dp), & !ag
          real(fldout,dp),me_down_local,me_out_local, & !ag
          me_budget,me_status,me_reason,lateral_heat_j=me_lheat) !ag
     endif !ag
     if(me_status/=0)then !ag
        write(LIS_logunit,*) "[ERR] ModelE step failed: ",trim(me_reason) !ag
        call LIS_endrun() !ag
     endif !ag
     rivsto=real(me_final(1,:)) !ag Apply actual thermodynamic water loss
     fldsto=real(me_final(2,:)) !ag
     evpout=real(sum(me_postflow+me_lateral-me_final,dim=1)) !ag
  endif !ag
  ! ================================================
  ! Calculate surface water storage [mm]
  do ic=1,nseqall
     if(outlet(ic)==mis)cycle
     surfws(ic)=1e3*(rivsto(ic)+fldsto(ic))/grarea(ic)
  enddo

  ! Network MPI: Direct route holds only small halo.
  if(use_network_mpi)then
     ! MPI numerical parity: Free frozen local history
     ! buffers only after all hydraulic cells have completed this substep.
     ! Keep preallocated scratch arrays for next routing substep.
  else
     deallocate(rivelv_glb)
     deallocate(rivdph_glb)
     deallocate(rivdph_pre_glb)
     deallocate(fldelv1_glb)
     deallocate(flddph1_glb)
     deallocate(flddph_pre_glb)
     deallocate(rivout_glb)
     deallocate(rivsto_glb)
     deallocate(fldsto_glb)
     deallocate(fldout_glb)
  endif
  if(allocated(drinf_glb))deallocate(drinf_glb)
  if(allocated(runoff_glb))deallocate(runoff_glb)
  if(allocated(sfcelv_glb))deallocate(sfcelv_glb)

end subroutine HYMAP3_model_core
