!ag Native HyMAP NetCDF restart contract v2 for ModelE inland-water physics.
!ag 22 real64 fields per GLOBAL reach. No extra file; strict version gate.
module HYMAP3_ModelE_restartContractMod !ag
  use, intrinsic :: iso_fortran_env, only: real64,real32 !ag
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite !ag
  use HYMAP3_ModelE_substepMod, only: HYMAP3_ModelE_context !ag
  use HYMAP3_thermal_kernel, only: thermal_state,RHO,CP,MISSING,dp !ag
  implicit none !ag
  private !ag
  integer,parameter,public :: MODELE_RESTART_FIELDS=24,MODELE_RESTART_VERSION=3 !ag !ag
  real(real64),parameter :: LF=3.34e5_real64 !ag
  public :: HYMAP3_ModelE_pack_context,HYMAP3_ModelE_restore_context !ag
  public :: HYMAP3_ModelE_pack_local,HYMAP3_ModelE_assemble_global !ag
contains !ag
  !ag (1:4) liquid volumes, (5:8) liquid enthalpies, river/flood each 2 layers;
  !ag (9:10) ice V; (11:12) snow V; (13:14) ice enthalpy;
  !ag (15:16) snow enthalpy; (17:18) bed enthalpy;
  !ag (19:20) bed thermal capacity; (21:22) persistent ice/wet area.
  subroutine HYMAP3_ModelE_pack_local(ctx,values,status,why) !ag
    type(HYMAP3_ModelE_context),intent(in)::ctx !ag
    real(real64),intent(out)::values(:,:) !ag
    integer,intent(out)::status !ag
    character(*),intent(out)::why !ag
    integer::n !ag
    status=1;why='bad ModelE v2 local restart shape';values=0._real64 !ag
    n=size(values,2) !ag
    if(size(values,1)/=MODELE_RESTART_FIELDS)return !ag
    if(n==0)then !ag
       status=0;why='ok';return !ag
    endif !ag
    if(.not.allocated(ctx%water%volume).or..not.allocated(ctx%water%heat).or. & !ag
         .not.allocated(ctx%water%ice_volume).or. & !ag
         .not.allocated(ctx%water%snow_volume).or. & !ag
         .not.allocated(ctx%water%ice_heat).or. & !ag
         .not.allocated(ctx%water%snow_heat).or. & !ag
         .not.allocated(ctx%water%bed_heat).or. & !ag
         .not.allocated(ctx%water%bed_capacity).or. & !ag
         .not.allocated(ctx%water%last_wet_area))return !ag
    if(any(shape(ctx%water%volume)/=[2,2,n]).or. & !ag
         any(shape(ctx%water%heat)/=[2,2,n]))return !ag
    if(any(shape(ctx%water%ice_volume)/=[2,n]))return !ag
    if(any(shape(ctx%water%snow_volume)/=[2,n]))return !ag
    values(1:2,:)=ctx%water%volume(:,1,:) !ag
    values(3:4,:)=ctx%water%volume(:,2,:) !ag
    values(5:6,:)=ctx%water%heat(:,1,:) !ag
    values(7:8,:)=ctx%water%heat(:,2,:) !ag
    values(9:10,:)=ctx%water%ice_volume !ag
    values(11:12,:)=ctx%water%snow_volume !ag
    values(13:14,:)=ctx%water%ice_heat !ag
    values(15:16,:)=ctx%water%snow_heat !ag
    values(17:18,:)=ctx%water%bed_heat !ag
    values(19:20,:)=ctx%water%bed_capacity !ag
    values(21:22,:)=ctx%water%last_wet_area !ag
    values(23:24,:)=0._real64 !ag
    if(allocated(ctx%qheat_reservoir_j))then !ag
       if(any(shape(ctx%qheat_reservoir_j)/=[2,n]))return !ag
       values(23:24,:)=ctx%qheat_reservoir_j !ag
    endif !ag
    call valid_values(values,status,why) !ag
  end subroutine HYMAP3_ModelE_pack_local !ag

  subroutine valid_values(v,status,why) !ag
    real(real64),intent(in)::v(:,:) !ag
    integer,intent(out)::status !ag
    character(*),intent(out)::why !ag
    integer::i,k,n !ag
    status=1;why='invalid ModelE v2 restart volume/phase/enthalpy' !ag
    if(size(v,1)/=MODELE_RESTART_FIELDS)return !ag
    if(.not.all(ieee_is_finite(v)))return !ag
    if(any(v(1:4,:)<0._real64).or.any(v(5:8,:)<0._real64))return !ag
    if(any(v(9:12,:)<0._real64).or.any(v(19:22,:)<0._real64))return !ag
    if(any(v(23:24,:)<0._real64))return !ag
    do i=1,size(v,2) !ag
       do k=1,4 !ag
          if(v(k,i)==0._real64.and.v(k+4,i)/=0._real64)return !ag
       enddo !ag
       do k=1,2 !ag
          if(v(k+8,i)==0._real64.and.v(k+12,i)/=0._real64)return !ag
          if(v(k+10,i)==0._real64.and.v(k+14,i)/=0._real64)return !ag
          if(v(k+12,i)>-RHO*LF*v(k+8,i)+ & !ag
               1.e-7_real64*max(1._real64,RHO*LF*v(k+8,i)))return !ag
          if(v(k+14,i)>-RHO*LF*v(k+10,i)+ & !ag
               1.e-7_real64*max(1._real64,RHO*LF*v(k+10,i)))return !ag
          if(v(k+18,i)==0._real64.and.v(k+16,i)/=0._real64)return !ag
       enddo !ag
    enddo !ag
    status=0;why='ok' !ag
  end subroutine valid_values !ag

  subroutine HYMAP3_ModelE_assemble_global(gid,local,global,assigned,status,why) !ag
    integer,intent(in)::gid(:) !ag
    real(real64),intent(in)::local(:,:) !ag
    real(real64),intent(inout)::global(:,:) !ag
    logical,intent(inout)::assigned(:) !ag
    integer,intent(out)::status !ag
    character(*),intent(out)::why !ag
    real(real64),allocatable::tmp(:,:) !ag
    logical,allocatable::seen(:) !ag
    integer::n,ng,i,g !ag
    status=1;why='bad global ModelE restart dimensions or duplicated ID' !ag
    n=size(gid);ng=size(assigned) !ag
    if(any(shape(local)/=[MODELE_RESTART_FIELDS,n]).or. & !ag
         any(shape(global)/=[MODELE_RESTART_FIELDS,ng]))return !ag
    if(any(gid<1).or.any(gid>ng))return !ag
    if(any(assigned(gid)))return !ag
    call valid_values(local,status,why) !ag
    if(status/=0)return !ag
    allocate(seen(ng));seen=.false. !ag
    do i=1,n !ag
       if(seen(gid(i)))then !ag
          status=1;why='duplicate ModelE restart reach ID';return !ag
       endif !ag
       seen(gid(i))=.true. !ag
    enddo !ag
    allocate(tmp(MODELE_RESTART_FIELDS,ng));tmp=global !ag
    do i=1,n !ag
       tmp(:,gid(i))=local(:,i) !ag
    enddo !ag
    global=tmp;assigned(gid)=.true. !ag
    status=0;why='ok' !ag
  end subroutine HYMAP3_ModelE_assemble_global !ag

  subroutine HYMAP3_ModelE_pack_context(ctx,gid,global,assigned,status,why) !ag
    type(HYMAP3_ModelE_context),intent(in)::ctx !ag
    integer,intent(in)::gid(:) !ag
    real(real64),intent(inout)::global(:,:) !ag
    logical,intent(inout)::assigned(:) !ag
    integer,intent(out)::status !ag
    character(*),intent(out)::why !ag
    real(real64),allocatable::local(:,:) !ag
    allocate(local(MODELE_RESTART_FIELDS,size(gid))) !ag
    call HYMAP3_ModelE_pack_local(ctx,local,status,why) !ag
    if(status/=0)return !ag
    call HYMAP3_ModelE_assemble_global(gid,local,global,assigned,status,why) !ag
  end subroutine HYMAP3_ModelE_pack_context !ag

  subroutine HYMAP3_ModelE_restore_context(ctx,gid,global,expected_water, & !ag
       step_counter,status,why) !ag
    type(HYMAP3_ModelE_context),intent(inout)::ctx !ag
    integer,intent(in)::gid(:),step_counter !ag
    real(real64),intent(in)::global(:,:),expected_water(:,:) !ag
    integer,intent(out)::status !ag
    character(*),intent(out)::why !ag
    type(thermal_state)::st !ag
    integer::n,ng,i,g,c !ag
    real(real64)::diff,allow !ag
    status=1;why='invalid ModelE v2 restart restoration' !ag
    n=size(gid);ng=size(global,2) !ag
    if(size(global,1)/=MODELE_RESTART_FIELDS.or. & !ag
         any(shape(expected_water)/=[2,n]).or.step_counter<0)return !ag
    if(any(gid<1).or.any(gid>ng))return !ag
    if(.not.all(ieee_is_finite(expected_water)).or. & !ag
         any(expected_water<0._real64))return !ag
    call valid_values(global,status,why) !ag
    if(status/=0)return !ag
    allocate(st%volume(2,2,n),st%heat(2,2,n), & !ag
         st%ice_volume(2,n),st%snow_volume(2,n),st%ice_heat(2,n), & !ag
         st%snow_heat(2,n),st%bed_heat(2,n),st%bed_capacity(2,n), & !ag
         st%last_wet_area(2,n),st%evap_flux(2,n), & !ag
         st%latent_flux(2,n),st%mixed_depth(2,n)) !ag
    st%evap_flux=MISSING;st%latent_flux=MISSING;st%mixed_depth=MISSING !ag
    do i=1,n !ag
       g=gid(i) !ag
       st%volume(:,1,i)=global(1:2,g) !ag
       st%volume(:,2,i)=global(3:4,g) !ag
       st%heat(:,1,i)=global(5:6,g) !ag
       st%heat(:,2,i)=global(7:8,g) !ag
       st%ice_volume(:,i)=global(9:10,g) !ag
       st%snow_volume(:,i)=global(11:12,g) !ag
       st%ice_heat(:,i)=global(13:14,g) !ag
       st%snow_heat(:,i)=global(15:16,g) !ag
       st%bed_heat(:,i)=global(17:18,g) !ag
       st%bed_capacity(:,i)=global(19:20,g) !ag
       st%last_wet_area(:,i)=global(21:22,g) !ag
       do c=1,2 !ag
          diff=sum(st%volume(:,c,i))-expected_water(c,i) !ag
          allow=8._real64*real(epsilon(1.0_real32),real64)* & !ag
               max(1._real64,abs(expected_water(c,i))) !ag
          if(abs(diff)>allow)then !ag
             status=1;why='ModelE v2 restart disagrees with hydraulic water state';return !ag
          endif !ag
       enddo !ag
    enddo !ag
    ctx%water=st;ctx%steps=step_counter;ctx%restart_loaded=.true. !ag
    if(allocated(ctx%qheat_reservoir_j))deallocate(ctx%qheat_reservoir_j) !ag
    allocate(ctx%qheat_reservoir_j(2,n)) !ag
    do i=1,n !ag
       ctx%qheat_reservoir_j(:,i)=global(23:24,gid(i)) !ag
    enddo !ag
    status=0;why='ok' !ag
  end subroutine HYMAP3_ModelE_restore_context !ag
end module HYMAP3_ModelE_restartContractMod !ag
