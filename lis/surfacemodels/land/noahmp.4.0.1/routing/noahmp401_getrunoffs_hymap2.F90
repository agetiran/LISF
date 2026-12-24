!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.8
!
! Copyright (c) 2026 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
!BOP
! !ROUTINE: noahmp401_getrunoffs_hymap2
!  \label{noahmp401_getrunoffs_hymap2}
!
! !REVISION HISTORY:
!  6 May 2011: Sujay Kumar; Initial Specification
!
! !INTERFACE:
subroutine noahmp401_getrunoffs_hymap2(n)
! !USES:
  use ESMF
  use LIS_coreMod, only : LIS_rc, LIS_masterproc
  use LIS_routingMod, only : LIS_runoff_state
  use LIS_logMod
  use LIS_historyMod
  use noahmp401_lsmMod, only : noahmp401_struc

  implicit none
! !ARGUMENTS: 
  integer,  intent(in)   :: n 
!
! !DESCRIPTION:
!  
!
! 
!EOP
  type(ESMF_Field)       :: sfrunoff_field
  type(ESMF_Field)       :: baseflow_field
  real, pointer          :: sfrunoff(:)
  real, pointer          :: baseflow(:)
  type(ESMF_Field) :: qs_heat_field,qsb_heat_field !ag
  real,pointer :: qs_heat_out(:),qsb_heat_out(:) !ag
  real,allocatable :: qs_heat_patch(:),qsb_heat_patch(:), & !ag
       qs_heat_tile(:),qsb_heat_tile(:) !ag
  real :: qs_temp, qsb_temp !ag
  type(ESMF_Field) :: me_soilt_field,me_soilc_field,me_soilp_field !ag
  real,pointer :: me_soilt_out(:),me_soilc_out(:),me_soilp_out(:) !ag
  real,allocatable :: me_t_patch(:),me_c_patch(:),me_p_patch(:), & !ag
       me_t_tile(:),me_c_tile(:),me_p_tile(:) !ag
  real :: sm,sl,por,dz,csoil !ag
  integer :: modele_energy_flag,nt !ag
  integer                :: t
  integer                :: c,r
  integer                :: status
  real, allocatable          :: runoff1(:)
  real, allocatable          :: runoff2(:)
  real, allocatable          :: runoff1_t(:)
  real, allocatable          :: runoff2_t(:)
  
  !ag (25Apr2017)
  type(ESMF_Field)       :: evapotranspiration_Field
  real,pointer           :: evapotranspiration(:)
  real, allocatable      :: evapotranspiration1(:)
  real, allocatable      :: evapotranspiration1_t(:)
  integer                :: evapflag

  allocate(runoff1(LIS_rc%npatch(n,LIS_rc%lsm_index)))
  allocate(runoff2(LIS_rc%npatch(n,LIS_rc%lsm_index)))
  allocate(runoff1_t(LIS_rc%ntiles(n)))
  allocate(runoff2_t(LIS_rc%ntiles(n)))

  runoff1_t = -9999.0
  runoff2_t = -9999.0

  call ESMF_AttributeGet(LIS_runoff_state(n),"Routing model evaporation option",&
       evapflag, rc=status)
!if option is not defined, then assume that no evap calculations will be done
  if(status.ne.0)then 
     evapflag = 0
  endif
  
  call ESMF_StateGet(LIS_runoff_state(n),"Surface Runoff",&
       sfrunoff_field,rc=status)
  call LIS_verify(status,'ESMF_StateGet failed for Surface Runoff')
  
  call ESMF_StateGet(LIS_runoff_state(n),"Subsurface Runoff",&
       baseflow_field,rc=status)
  call LIS_verify(status,'ESMF_StateGet failed for Subsurface Runoff')
  
  call ESMF_FieldGet(sfrunoff_field,localDE=0,farrayPtr=sfrunoff,rc=status)
  call LIS_verify(status,'ESMF_FieldGet failed for Surface Runoff')
  
  call ESMF_FieldGet(baseflow_field,localDE=0,farrayPtr=baseflow,rc=status)
  call LIS_verify(status,'ESMF_FieldGet failed for Subsurface Runoff')

  do t=1, LIS_rc%npatch(n,LIS_rc%lsm_index)  !units?
     runoff1(t) = NOAHMP401_struc(n)%noahmp401(t)%runsf
     runoff2(t) = NOAHMP401_struc(n)%noahmp401(t)%runsb
  enddo

  runoff1_t = LIS_rc%udef
  runoff2_t = LIS_rc%udef

  call LIS_patch2tile(n,1,runoff1_t, runoff1)
  call LIS_patch2tile(n,1,runoff2_t, runoff2)

  sfrunoff = runoff1_t
  baseflow = runoff2_t

  deallocate(runoff1)
  deallocate(runoff2)
  deallocate(runoff1_t)
  deallocate(runoff2_t)

  !ag Export distinct Noah-MP sensible enthalpy fluxes with a 0 C liquid
  !ag reference. T_g approximates overland water temperature; the deepest
  !ag resolved soil temperature approximates groundwater discharge T.
  !ag These are explicit *thermal-source parameterizations*, not direct
  !ag Noah-MP groundwater temperature diagnostics. Never use prescribed 15 C.
  modele_energy_flag=0 !ag
  call ESMF_AttributeGet(LIS_runoff_state(n),'ModelE Q heat enabled', & !ag
       modele_energy_flag,rc=status) !ag
  if(status/=0)modele_energy_flag=0 !ag
  if(modele_energy_flag==1)then !ag
     call ESMF_StateGet(LIS_runoff_state(n),'Surface Runoff Enthalpy', & !ag
          qs_heat_field,rc=status) !ag
     call LIS_verify(status,'ModelE Qs enthalpy field missing') !ag
     call ESMF_StateGet(LIS_runoff_state(n),'Subsurface Runoff Enthalpy', & !ag
          qsb_heat_field,rc=status) !ag
     call LIS_verify(status,'ModelE Qsb enthalpy field missing') !ag
     call ESMF_FieldGet(qs_heat_field,localDE=0,farrayPtr=qs_heat_out,rc=status) !ag
     call LIS_verify(status,'ModelE Qs enthalpy output pointer') !ag
     call ESMF_FieldGet(qsb_heat_field,localDE=0,farrayPtr=qsb_heat_out,rc=status) !ag
     call LIS_verify(status,'ModelE Qsb enthalpy output pointer') !ag
     nt=LIS_rc%npatch(n,LIS_rc%lsm_index) !ag
     allocate(qs_heat_patch(nt),qsb_heat_patch(nt), & !ag
          qs_heat_tile(LIS_rc%ntiles(n)),qsb_heat_tile(LIS_rc%ntiles(n))) !ag
     do t=1,nt !ag
        qs_temp=NOAHMP401_struc(n)%noahmp401(t)%tg !ag
        if(.not.associated(NOAHMP401_struc(n)%noahmp401(t)%tslb))then !ag
           write(LIS_logunit,*) '[ERR] NoahMP Qsb source soil profile absent',n,t !ag
           call LIS_endrun() !ag
        endif !ag
        qsb_temp=NOAHMP401_struc(n)%noahmp401(t)%tslb( & !ag
             size(NOAHMP401_struc(n)%noahmp401(t)%tslb)) !ag
        if(.not.(qs_temp>170..and.qs_temp<370.).or. & !ag
             .not.(qsb_temp>170..and.qsb_temp<370.))then !ag
           write(LIS_logunit,*) '[ERR] Invalid Noah-MP Q source thermal states',n,t !ag
           call LIS_endrun() !ag
        endif !ag
        !ag Liquid discharge from a subfreezing substrate is at its 0 C
        !ag phase-change boundary; its latent heat remains in the land model.
        qs_heat_patch(t)=4185.*max(0.,NOAHMP401_struc(n)%noahmp401(t)%runsf)* & !ag
             max(0.,qs_temp-273.15) !ag
        qsb_heat_patch(t)=4185.*max(0.,NOAHMP401_struc(n)%noahmp401(t)%runsb)* & !ag
             max(0.,qsb_temp-273.15) !ag
     enddo !ag
     qs_heat_tile=LIS_rc%udef;qsb_heat_tile=LIS_rc%udef !ag
     call LIS_patch2tile(n,1,qs_heat_tile,qs_heat_patch) !ag
     call LIS_patch2tile(n,1,qsb_heat_tile,qsb_heat_patch) !ag
     qs_heat_out=qs_heat_tile;qsb_heat_out=qsb_heat_tile !ag
     deallocate(qs_heat_patch,qsb_heat_patch,qs_heat_tile,qsb_heat_tile) !ag
     call ESMF_AttributeGet(LIS_runoff_state(n), & !ag
          'ModelE conservative two-way',nt,rc=status) !ag
     if(status==0.and.nt==1)then !ag
        call ESMF_StateGet(LIS_runoff_state(n),'ModelE Soil Temperature', & !ag
             me_soilt_field,rc=status) !ag
        call LIS_verify(status,'ModelE soil temperature field absent') !ag
        call ESMF_StateGet(LIS_runoff_state(n),'ModelE Soil Heat Capacity', & !ag
             me_soilc_field,rc=status) !ag
        call LIS_verify(status,'ModelE soil capacity field absent') !ag
        call ESMF_StateGet(LIS_runoff_state(n),'ModelE Soil Available Pores', & !ag
             me_soilp_field,rc=status) !ag
        call LIS_verify(status,'ModelE soil pores field absent') !ag
        call ESMF_FieldGet(me_soilt_field,localDE=0, & !ag
             farrayPtr=me_soilt_out,rc=status) !ag
        call LIS_verify(status,'ModelE soil temperature pointer') !ag
        call ESMF_FieldGet(me_soilc_field,localDE=0, & !ag
             farrayPtr=me_soilc_out,rc=status) !ag
        call LIS_verify(status,'ModelE soil capacity pointer') !ag
        call ESMF_FieldGet(me_soilp_field,localDE=0, & !ag
             farrayPtr=me_soilp_out,rc=status) !ag
        call LIS_verify(status,'ModelE soil pores pointer') !ag
        nt=LIS_rc%npatch(n,LIS_rc%lsm_index) !ag
        allocate(me_t_patch(nt),me_c_patch(nt),me_p_patch(nt)) !ag
        allocate(me_t_tile(LIS_rc%ntiles(n)),me_c_tile(LIS_rc%ntiles(n)), & !ag
             me_p_tile(LIS_rc%ntiles(n))) !ag
        do t=1,nt !ag
           dz=NOAHMP401_struc(n)%sldpth(1) !ag
           sm=NOAHMP401_struc(n)%noahmp401(t)%smc(1) !ag
           sl=NOAHMP401_struc(n)%noahmp401(t)%sh2o(1) !ag
           por=NOAHMP401_struc(n)%noahmp401(t)%param%SMCMAX(1) !ag
           csoil=NOAHMP401_struc(n)%noahmp401(t)%param%CSOIL !ag
           me_t_patch(t)=NOAHMP401_struc(n)%noahmp401(t)%tslb(1) !ag
           me_c_patch(t)=dz*(sl*4.188e6+(1.-por)*csoil+ & !ag
                (por-sm)*1005.+(sm-sl)*1.942e6) !ag
           me_p_patch(t)=max(0.,(por-sm)*dz) !ag
           if(me_t_patch(t)<273.15)me_p_patch(t)=0. !ag
           if(me_c_patch(t)<=0..or.dz<=0..or.por<=0..or.por>=1.)then !ag
              write(LIS_logunit,*) '[ERR] Invalid Noah topsoil coupling capacity',n,t !ag
              call LIS_endrun() !ag
           endif !ag
        enddo !ag
        me_t_tile=LIS_rc%udef;me_c_tile=LIS_rc%udef;me_p_tile=LIS_rc%udef !ag
        call LIS_patch2tile(n,1,me_t_tile,me_t_patch) !ag
        call LIS_patch2tile(n,1,me_c_tile,me_c_patch) !ag
        call LIS_patch2tile(n,1,me_p_tile,me_p_patch) !ag
        me_soilt_out=me_t_tile;me_soilc_out=me_c_tile;me_soilp_out=me_p_tile !ag
        deallocate(me_t_patch,me_c_patch,me_p_patch, & !ag
             me_t_tile,me_c_tile,me_p_tile) !ag
     endif !ag
  endif !ag
 
  !ag (05Jun2017)
  !Including meteorological forcings + evapotranspiration for computing evaporation from open waters in HyMAP2)
  if(evapflag.ne.0)then
    allocate(evapotranspiration1(LIS_rc%npatch(n,LIS_rc%lsm_index)))
    allocate(evapotranspiration1_t(LIS_rc%ntiles(n)))
    
    call ESMF_StateGet(LIS_runoff_state(n),"Total Evapotranspiration",&
         evapotranspiration_Field, rc=status)
    call LIS_verify(status, "noahmp401_getrunoffs_hymap2: ESMF_StateGet failed for Total Evapotranspiration")
        
    call ESMF_FieldGet(evapotranspiration_Field,localDE=0,&
         farrayPtr=evapotranspiration,rc=status)
    call LIS_verify(status, "noahmp401_getrunoffs_hymap2: ESMF_FieldGet failed for Total Evapotranspiration")
    
    do t=1, LIS_rc%npatch(n,LIS_rc%lsm_index)  
       evapotranspiration1(t)  =  &
            NOAHMP401_struc(n)%noahmp401(t)%ecan + &
            NOAHMP401_struc(n)%noahmp401(t)%etran + &
            NOAHMP401_struc(n)%noahmp401(t)%edir 
    enddo

    call LIS_patch2tile(n,1,evapotranspiration1_t, evapotranspiration1)
  
    evapotranspiration = evapotranspiration1_t

    deallocate(evapotranspiration1)
    deallocate(evapotranspiration1_t)
  endif  

end subroutine noahmp401_getrunoffs_hymap2
