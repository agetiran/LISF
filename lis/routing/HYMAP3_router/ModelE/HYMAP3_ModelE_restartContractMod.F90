!ag(22Dec2026) Thermal state restart contract for existing HyMAP NetCDF files.
!ag No I/O here: MPI gathering and nf90 reading/writing belong to LIS's
!ag native restart hooks. Indexed by permanent global reach ID, not rank.
!ag All eight volume/enthalpy fields remain double precision.
module HYMAP3_ModelE_restartContractMod !ag
  use, intrinsic :: iso_fortran_env, only: real64 !ag
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite !ag
  use HYMAP3_ModelE_substepMod, only: HYMAP3_ModelE_context !ag
  use HYMAP3_thermal_kernel, only: thermal_state, RHO, CP, MISSING !ag
  implicit none !ag
  private !ag
  integer, parameter, public :: MODELE_RESTART_FIELDS=8,MODELE_RESTART_VERSION=1 !ag
  public :: HYMAP3_ModelE_pack_context,HYMAP3_ModelE_restore_context !ag
  public :: HYMAP3_ModelE_pack_local,HYMAP3_ModelE_assemble_global !ag
contains !ag

  !ag Each rank packs its local two-layer thermal state in contiguous order.
  !ag MPI_GATHERV of this (8,nlocal) array can be performed by native LIS.
  !ag No rank-global allocation is needed until root assembles the result.
  subroutine HYMAP3_ModelE_pack_local(ctx,values,status,why) !ag
    type(HYMAP3_ModelE_context),intent(in) :: ctx !ag
    real(real64),intent(out) :: values(:,:) !ag
    integer,intent(out) :: status !ag
    character(*),intent(out) :: why !ag
    integer :: n,i,c !ag
    status=1;why='invalid local ModelE restart shape';values=0._real64 !ag
    n=size(values,2) !ag
    if(size(values,1)/=MODELE_RESTART_FIELDS)return !ag
    if(n==0)then !ag
       status=0;why='ok';return !ag
    endif !ag
    if(.not.allocated(ctx%water%volume).or..not.allocated(ctx%water%heat))return !ag
    if(any(shape(ctx%water%volume)/=[2,2,n]).or. & !ag
         any(shape(ctx%water%heat)/=[2,2,n]))return !ag
    if(.not.all(ieee_is_finite(ctx%water%volume)).or. & !ag
         .not.all(ieee_is_finite(ctx%water%heat)))return !ag
    if(any(ctx%water%volume<0._real64).or. & !ag
         any(ctx%water%heat<0._real64))return !ag
    why='invalid local ModelE temperature or dry-layer enthalpy' !ag
    do i=1,n !ag
       do c=1,2 !ag
          if(any(ctx%water%volume(:,c,i)==0._real64.and. & !ag
               ctx%water%heat(:,c,i)/=0._real64))return !ag
          if(any(ctx%water%heat(:,c,i)>45._real64*RHO*CP* & !ag
               ctx%water%volume(:,c,i)))return !ag
       enddo !ag
    enddo !ag
    values(1:2,:)=ctx%water%volume(:,1,:) !ag
    values(3:4,:)=ctx%water%volume(:,2,:) !ag
    values(5:6,:)=ctx%water%heat(:,1,:) !ag
    values(7:8,:)=ctx%water%heat(:,2,:) !ag
    status=0;why='ok' !ag
  end subroutine HYMAP3_ModelE_pack_local !ag

  !ag Root assembles the exact volume/enthalpy records collected via MPI,
  !ag rejecting duplicate global IDs, missing/invalid temperatures and
  !ag inconsistent shapes before committing a single field.
  subroutine HYMAP3_ModelE_assemble_global(gid,local,global,assigned,status,why) !ag
    integer,intent(in) :: gid(:) !ag
    real(real64),intent(in) :: local(:,:) !ag
    real(real64),intent(inout) :: global(:,:) !ag
    logical,intent(inout) :: assigned(:) !ag
    integer,intent(out) :: status !ag
    character(*),intent(out) :: why !ag
    real(real64),allocatable :: tmp(:,:) !ag
    logical,allocatable :: seen(:) !ag
    integer :: n,ng,i,g,c,k !ag
    status=1;why='invalid global ModelE restart packing dimensions' !ag
    n=size(gid);ng=size(assigned) !ag
    if(ng<1.or.any(shape(global)/=[MODELE_RESTART_FIELDS,ng]).or. & !ag
         any(shape(local)/=[MODELE_RESTART_FIELDS,n]))return !ag
    if(n==0)then !ag
       status=0;why='ok';return !ag
    endif !ag
    if(any(gid<1).or.any(gid>ng).or.any(assigned(gid)))return !ag
    if(.not.all(ieee_is_finite(local)).or.any(local<0._real64))return !ag
    allocate(seen(ng));seen=.false. !ag
    do i=1,n !ag
       g=gid(i) !ag
       if(seen(g))return !ag
       seen(g)=.true. !ag
       do c=1,2 !ag
          do k=1,2 !ag
             if(c==1)then !ag
                if(local(k,i)==0._real64.and.local(k+4,i)/=0._real64)return !ag
                if(local(k+4,i)>45._real64*RHO*CP*local(k,i))return !ag
             else !ag
                if(local(k+2,i)==0._real64.and.local(k+6,i)/=0._real64)return !ag
                if(local(k+6,i)>45._real64*RHO*CP*local(k+2,i))return !ag
             endif !ag
          enddo !ag
       enddo !ag
    enddo !ag
    allocate(tmp(MODELE_RESTART_FIELDS,ng));tmp=global !ag
    do i=1,n !ag
       tmp(:,gid(i))=local(:,i) !ag
    enddo !ag
    global=tmp;assigned(gid)=.true. !ag
    status=0;why='ok' !ag
  end subroutine HYMAP3_ModelE_assemble_global !ag

  !ag Root-side assembly after native MPI collection of each rank's local
  !ag state. No other rank must write the same global ID; fail on duplicates.
  !ag Called once per ensemble member. Transactional on input failure.
  subroutine HYMAP3_ModelE_pack_context(ctx,gid,global,assigned,status,why) !ag
    type(HYMAP3_ModelE_context),intent(in) :: ctx !ag
    integer,intent(in) :: gid(:) !ag
    real(real64),intent(inout) :: global(:,:) !ag
    logical,intent(inout) :: assigned(:) !ag
    integer,intent(out) :: status !ag
    character(*),intent(out) :: why !ag
    real(real64),allocatable :: tmp(:,:) !ag
    logical,allocatable :: used(:) !ag
    integer :: n,ng,i,g,j !ag
    status=1;why='invalid ModelE restart packing dimensions' !ag
    n=size(gid);ng=size(assigned) !ag
    if(ng<1.or.any(shape(global)/=[MODELE_RESTART_FIELDS,ng]))return !ag
    if(n==0)then !ag Empty-rank no-op for sparse catchment partitions.
       status=0;why='ok';return !ag
    endif !ag
    if(.not.allocated(ctx%water%volume).or..not.allocated(ctx%water%heat))return !ag
    if(any(shape(ctx%water%volume)/=[2,2,n]).or. & !ag
       any(shape(ctx%water%heat)/=[2,2,n]))return !ag
    why='invalid ModelE restart state or duplicated global reach ID' !ag
    if(.not.all(ieee_is_finite(ctx%water%volume)).or. & !ag
       .not.all(ieee_is_finite(ctx%water%heat)))return !ag
    if(any(ctx%water%volume<0._real64).or.any(ctx%water%heat<0._real64))return !ag
    if(any(gid<1).or.any(gid>ng))return !ag
    if(any(assigned(gid)))return !ag
    allocate(used(ng)); used=.false. !ag
    do i=1,n !ag
       g=gid(i) !ag
       if(used(g))return !ag
       used(g)=.true. !ag
       do j=1,2 !ag
          if(any(ctx%water%volume(:,j,i)==0._real64.and. & !ag
               ctx%water%heat(:,j,i)/=0._real64))return !ag
          if(any(ctx%water%heat(:,j,i)>45._real64*RHO*CP* & !ag
               ctx%water%volume(:,j,i)))return !ag
       enddo !ag
    enddo !ag
    !ag Commit after all cells and values pass; bitwise storage of real64.
    allocate(tmp(MODELE_RESTART_FIELDS,ng));tmp=global !ag
    do i=1,n !ag
       g=gid(i) !ag
       tmp(1:2,g)=ctx%water%volume(:,1,i) !ag
       tmp(3:4,g)=ctx%water%volume(:,2,i) !ag
       tmp(5:6,g)=ctx%water%heat(:,1,i) !ag
       tmp(7:8,g)=ctx%water%heat(:,2,i) !ag
    enddo !ag
    global=tmp !ag
    assigned(gid)=.true. !ag
    status=0;why='ok' !ag
  end subroutine HYMAP3_ModelE_pack_context !ag

  !ag Restore ANY local decomposition from global reach-indexed restart.
  !ag Read water/enthalpy, not temperature, to preserve thermal energy.
  !ag Expected hydraulic water volumes are required: no silent correction.
  !ag Do not alter an existing context unless all checks pass.
  subroutine HYMAP3_ModelE_restore_context(ctx,gid,global,expected_water, & !ag
       step_counter,status,why) !ag
    type(HYMAP3_ModelE_context),intent(inout) :: ctx !ag
    integer,intent(in) :: gid(:),step_counter !ag
    real(real64),intent(in) :: global(:,:),expected_water(:,:) !ag
    integer,intent(out) :: status !ag
    character(*),intent(out) :: why !ag
    type(thermal_state) :: candidate !ag
    integer :: n,ng,i,g,j !ag
    real(real64) :: w !ag
    status=1;why='invalid ModelE restart restoration dimensions' !ag
    n=size(gid);ng=size(global,2) !ag
    if(ng<1.or.size(global,1)/=MODELE_RESTART_FIELDS)return !ag
    if(any(shape(expected_water)/=[2,n]).or.step_counter<0)return !ag
    if(any(gid<1).or.any(gid>ng))return !ag
    if(n>0)then !ag Reject duplicate local global IDs.
       block !ag
          logical,allocatable :: seen(:) !ag
          integer :: k !ag
          allocate(seen(ng));seen=.false. !ag
          do k=1,n !ag
             if(seen(gid(k)))return !ag
             seen(gid(k))=.true. !ag
          enddo !ag
       end block !ag
    endif !ag
    if(n==0)then !ag Empty rank has no local thermal state.
       status=0;why='ok';return !ag
    endif !ag
    if(.not.all(ieee_is_finite(global)).or. & !ag
       .not.all(ieee_is_finite(expected_water)))return !ag
    if(any(expected_water<0._real64))return !ag
    allocate(candidate%volume(2,2,n),candidate%heat(2,2,n)) !ag
    allocate(candidate%evap_flux(2,n),candidate%latent_flux(2,n), & !ag
         candidate%mixed_depth(2,n)) !ag
    candidate%evap_flux=MISSING !ag
    candidate%latent_flux=MISSING !ag
    candidate%mixed_depth=MISSING !ag
    do i=1,n !ag
       g=gid(i) !ag
       candidate%volume(:,1,i)=global(1:2,g) !ag
       candidate%volume(:,2,i)=global(3:4,g) !ag
       candidate%heat(:,1,i)=global(5:6,g) !ag
       candidate%heat(:,2,i)=global(7:8,g) !ag
    enddo !ag
    why='invalid ModelE restart volume, temperature or water-state mismatch' !ag
    if(any(candidate%volume<0._real64).or.any(candidate%heat<0._real64))return !ag
    do i=1,n !ag
       do j=1,2 !ag
          w=sum(candidate%volume(:,j,i)) !ag
          if(abs(w-expected_water(j,i))> & !ag
               1.e-10_real64*max(1._real64,w,expected_water(j,i)))return !ag
          if(any(candidate%volume(:,j,i)==0._real64.and. & !ag
               candidate%heat(:,j,i)/=0._real64))return !ag
          if(any(candidate%heat(:,j,i)>45._real64*RHO*CP* & !ag
               candidate%volume(:,j,i)))return !ag
       enddo !ag
    enddo !ag
    ctx%water=candidate !ag
    ctx%steps=step_counter !ag
    ctx%restart_loaded=.true. !ag
    status=0;why='ok' !ag
  end subroutine HYMAP3_ModelE_restore_context !ag
end module HYMAP3_ModelE_restartContractMod !ag
