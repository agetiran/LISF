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
! !ROUTINE: noahmp401_getsws_hymap2
!  \label{noahmp401_getsws_hymap2}
!
! !REVISION HISTORY:
! 12 Sep 2019: Augusto Getirana; implementation of two-way coupling
!
! !INTERFACE:
subroutine noahmp401_getsws_hymap2(n)
! !USES:
  use ESMF
  use LIS_coreMod, only : LIS_rc, LIS_masterproc
  use LIS_routingMod, only : LIS_runoff_state
  use LIS_logMod
  use LIS_historyMod
  use noahmp401_lsmMod, only : noahmp401_struc
  use, intrinsic :: iso_fortran_env, only: real64 !ag
  use HYMAP3_ModelE_soilAssimilationMod, only: & !ag
       HYMAP3_ModelE_soil_accept !ag

  implicit none
! !ARGUMENTS: 
  integer,  intent(in)   :: n 
!
! !DESCRIPTION:
!   This routine defines the surface water storage variables in NoahMP
!   to be updated based on feedback from HYMAP2
!  
!EOP
  type(ESMF_Field)       :: rivsto_field
  type(ESMF_Field)       :: fldsto_field
  type(ESMF_Field)       :: fldfrc_field
  type(ESMF_Field) :: me_retdepth_field,me_retheat_field,me_bedsoil_field, & !ag
       me_pore_field !ag
  real,pointer :: me_retdepth_ptr(:),me_retheat_ptr(:),me_bedsoil_ptr(:), & !ag
       me_pore_ptr(:) !ag
  real(real64)::w,liq,tsoil,pores,denom,dz,por,csoil,heat_in,bed_in !ag
  integer :: modele_mode,me_status !ag
  character(256)::me_why !ag
  real, pointer          :: rivstotmp(:)
  real, pointer          :: fldstotmp(:)
  real, pointer          :: fldfrctmp(:)
  integer                :: t
  integer                :: c,r
  integer                :: status
  integer                :: enable2waycpl

  call ESMF_AttributeGet(LIS_runoff_state(n),"2 way coupling",&
       enable2waycpl, rc=status)
  call LIS_verify(status)

  modele_mode=0 !ag
  call ESMF_AttributeGet(LIS_runoff_state(n), & !ag
       'ModelE conservative two-way',modele_mode,rc=status) !ag
  if(status/=0)modele_mode=0 !ag
  if(enable2waycpl==1) then
     !ag(20Dec2026) Both sides must convert the same volume over the
     ! same exchange interval; otherwise the coupled water budget drifts.
     if(abs(NOAHMP401_struc(n)%ts-LIS_rc%ts)>1.e-4)then
        write(LIS_logunit,*) &
             '[ERR] HYMAP3/NoahMP401 2-way coupling requires matching timesteps', &
             ' NoahMP401=',NOAHMP401_struc(n)%ts,' LIS=',LIS_rc%ts
        call LIS_endrun()
     endif
     ! River Storage
     call ESMF_StateGet(LIS_runoff_state(n),"River Storage",rivsto_field,rc=status)
     call LIS_verify(status,'ESMF_StateGet failed for River Storage')
     
     call ESMF_FieldGet(rivsto_field,localDE=0,farrayPtr=rivstotmp,rc=status)
     call LIS_verify(status,'ESMF_FieldGet failed for River Storage')
     where(rivstotmp/=LIS_rc%udef) &
          NOAHMP401_struc(n)%noahmp401(:)%rivsto=rivstotmp/NOAHMP401_struc(n)%ts

     ! Flood Storage
     call ESMF_StateGet(LIS_runoff_state(n),"Flood Storage",fldsto_field,rc=status)
     call LIS_verify(status,'ESMF_StateGet failed for Flood Storage')
     
     call ESMF_FieldGet(fldsto_field,localDE=0,farrayPtr=fldstotmp,rc=status)
     call LIS_verify(status,'ESMF_FieldGet failed for Flood Storage')
     where(fldstotmp/=LIS_rc%udef)&
          NOAHMP401_struc(n)%noahmp401(:)%fldsto=fldstotmp/NOAHMP401_struc(n)%ts

     ! Flooded Fraction Flag
     call ESMF_StateGet(LIS_runoff_state(n),"Flooded Fraction",fldfrc_field,rc=status)
     call LIS_verify(status,'ESMF_StateGet failed for Flooded Fraction')
     
     call ESMF_FieldGet(fldfrc_field,localDE=0,farrayPtr=fldfrctmp,rc=status)
     call LIS_verify(status,'ESMF_FieldGet failed for Flooded Fraction')
     NOAHMP401_struc(n)%noahmp401(:)%fldfrc=fldfrctmp
     if(modele_mode==1)then !ag
        !ag No use of Noah's QINSUR for returned surface storage.
        !ag Water is injected directly in a bounded unsaturated pore space,
        !ag with exactly the liquid mass and sensible heat debited by HyMAP.
        if(LIS_rc%npatch(n,LIS_rc%lsm_index)/=LIS_rc%ntiles(n))then !ag
           write(LIS_logunit,*) & !ag
                '[ERR] Conservative ModelE exchange requires one Noah patch per tile' !ag
           call LIS_endrun() !ag
        endif !ag
        call ESMF_StateGet(LIS_runoff_state(n),'ModelE Return Depth', & !ag
             me_retdepth_field,rc=status) !ag
        call LIS_verify(status,'ModelE return-water depth field') !ag
        call ESMF_FieldGet(me_retdepth_field,localDE=0, & !ag
             farrayPtr=me_retdepth_ptr,rc=status) !ag
        call LIS_verify(status,'ModelE return-water depth pointer') !ag
        call ESMF_StateGet(LIS_runoff_state(n),'ModelE Return Heat', & !ag
             me_retheat_field,rc=status) !ag
        call LIS_verify(status,'ModelE return-water heat field') !ag
        call ESMF_FieldGet(me_retheat_field,localDE=0, & !ag
             farrayPtr=me_retheat_ptr,rc=status) !ag
        call LIS_verify(status,'ModelE return-water heat pointer') !ag
        call ESMF_StateGet(LIS_runoff_state(n),'ModelE Bed Soil Heat', & !ag
             me_bedsoil_field,rc=status) !ag
        call LIS_verify(status,'ModelE bed/soil heat field') !ag
        call ESMF_FieldGet(me_bedsoil_field,localDE=0, & !ag
             farrayPtr=me_bedsoil_ptr,rc=status) !ag
        call LIS_verify(status,'ModelE bed/soil heat pointer') !ag
        call ESMF_StateGet(LIS_runoff_state(n),'ModelE Soil Available Pores', & !ag
             me_pore_field,rc=status) !ag
        call LIS_verify(status,'ModelE pore-capacity field') !ag
        call ESMF_FieldGet(me_pore_field,localDE=0, & !ag
             farrayPtr=me_pore_ptr,rc=status) !ag
        call LIS_verify(status,'ModelE pore-capacity pointer') !ag
        !ag Strict one-to-one patch/tile mapping avoids inventing volume
        !ag redistribution factors for multiple Noah subgrid fractions.
        do t=1,LIS_rc%ntiles(n) !ag
           if(me_retdepth_ptr(t)==LIS_rc%udef)cycle !ag
           if(me_retdepth_ptr(t)<0..or.me_retheat_ptr(t)==LIS_rc%udef.or. & !ag
                me_bedsoil_ptr(t)==LIS_rc%udef)then !ag
              write(LIS_logunit,*) '[ERR] Invalid ModelE return exchange tile',t !ag
              call LIS_endrun() !ag
           endif !ag
           dz=real(NOAHMP401_struc(n)%sldpth(1),real64) !ag
           por=real(NOAHMP401_struc(n)%noahmp401(t)%param%SMCMAX(1),real64) !ag
           csoil=real(NOAHMP401_struc(n)%noahmp401(t)%param%CSOIL,real64) !ag
           w=real(NOAHMP401_struc(n)%noahmp401(t)%smc(1),real64) !ag
           liq=real(NOAHMP401_struc(n)%noahmp401(t)%sh2o(1),real64) !ag
           tsoil=real(NOAHMP401_struc(n)%noahmp401(t)%tslb(1),real64) !ag
           heat_in=real(me_retheat_ptr(t),real64) !ag
           bed_in=real(me_bedsoil_ptr(t),real64) !ag
           call HYMAP3_ModelE_soil_accept(dz,por,csoil, & !ag
                w,liq,tsoil,real(me_retdepth_ptr(t),real64), & !ag
                heat_in,bed_in,me_status,me_why) !ag
           if(me_status/=0)then !ag
              write(LIS_logunit,*) '[ERR] Noah ModelE conservative soil update:', & !ag
                   trim(me_why),' tile=',t !ag
              call LIS_endrun() !ag
           endif !ag
           NOAHMP401_struc(n)%noahmp401(t)%smc(1)=real(w) !ag
           NOAHMP401_struc(n)%noahmp401(t)%sh2o(1)=real(liq) !ag
           NOAHMP401_struc(n)%noahmp401(t)%tslb(1)=real(tsoil) !ag
        enddo !ag
        !ag Legacy storage-to-precipitation path must be completely off.
        NOAHMP401_struc(n)%noahmp401(:)%rivsto=0. !ag
        NOAHMP401_struc(n)%noahmp401(:)%fldsto=0. !ag
        NOAHMP401_struc(n)%noahmp401(:)%fldfrc=0. !ag
     endif !ag
  endif  
end subroutine noahmp401_getsws_hymap2
