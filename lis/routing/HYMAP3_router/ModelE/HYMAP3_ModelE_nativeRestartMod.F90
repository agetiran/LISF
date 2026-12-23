!ag(22Dec2026) Existing HyMAP native NetCDF restart integration (pilot mode 2).
!ag This is the serial/one-ensemble implementation of the global-ID
!ag contract. Do not use for multi-rank repartition until MPI gather is added.
module HYMAP3_ModelE_nativeRestartMod !ag
  use, intrinsic :: iso_fortran_env, only: real64 !ag
  use HYMAP3_ModelE_restartContractMod, only: & !ag
       HYMAP3_ModelE_pack_context,HYMAP3_ModelE_restore_context, & !ag
       MODELE_RESTART_FIELDS,MODELE_RESTART_VERSION !ag
  use HYMAP3_routingMod, only: HYMAP3_routing_struc,HYMAP3_map_l2g_index !ag
  use LIS_coreMod, only: LIS_rc,LIS_npes,LIS_masterproc !ag
  use LIS_logMod, only: LIS_logunit,LIS_endrun !ag
#if (defined USE_NETCDF3 || defined USE_NETCDF4)
  use netcdf !ag
#endif
  implicit none !ag
  private !ag
  public :: HYMAP3_ModelE_write_native,HYMAP3_ModelE_read_native !ag
contains !ag
  subroutine require_valid(n,ng,gid) !ag
    integer,intent(in)::n !ag
    integer,intent(out)::ng !ag
    integer,allocatable,intent(out)::gid(:) !ag
    integer::i !ag
    if(LIS_npes/=1.or..not.LIS_masterproc.or. & !ag
         HYMAP3_routing_struc(n)%modele_energy_option/=2.or. & !ag
         LIS_rc%nensem(n)/=1.or.HYMAP3_routing_struc(n)%useens/=0)then !ag
       write(LIS_logunit,*) '[ERR] ModelE pilot restart requires one rank and one ensemble' !ag
       call LIS_endrun() !ag
    endif !ag
    ng=LIS_rc%glbnroutinggrid(n) !ag
    if(ng<1.or.HYMAP3_routing_struc(n)%nseqall/=ng)then !ag
       write(LIS_logunit,*) '[ERR] ModelE pilot restart: incomplete reach ownership' !ag
       call LIS_endrun() !ag
    endif !ag
    allocate(gid(ng)) !ag
    do i=1,ng !ag
       call HYMAP3_map_l2g_index(n,i,gid(i)) !ag
    enddo !ag
  end subroutine require_valid !ag

  subroutine HYMAP3_ModelE_write_native(n,ncid) !ag
    integer,intent(in)::n,ncid !ag
#if (defined USE_NETCDF3 || defined USE_NETCDF4)
    real(real64),allocatable::global(:,:) !ag
    logical,allocatable::assigned(:) !ag
    integer,allocatable::gid(:) !ag
    integer::ng,rc,dimid(2),nfields,ngdim,vid,gidvid,i !ag
    character(256)::why !ag
    call require_valid(n,ng,gid) !ag
    allocate(global(MODELE_RESTART_FIELDS,ng),assigned(ng)) !ag
    global=0._real64;assigned=.false. !ag
    if(.not.allocated(HYMAP3_routing_struc(n)%modele_ctx))then !ag
       write(LIS_logunit,*) '[ERR] ModelE cannot write restart: missing context' !ag
       call LIS_endrun() !ag
    endif !ag
    call HYMAP3_ModelE_pack_context( & !ag
         HYMAP3_routing_struc(n)%modele_ctx(1),gid,global,assigned,rc,why) !ag
    if(rc/=0.or..not.all(assigned))then !ag
       write(LIS_logunit,*) '[ERR] ModelE cannot pack restart: ',trim(why) !ag
       call LIS_endrun() !ag
    endif !ag
    rc=nf90_redef(ncid) !ag
    call verify_nc(rc,'ModelE restart redefine') !ag
    rc=nf90_def_dim(ncid,'MODELE_NFIELDS',MODELE_RESTART_FIELDS,nfields) !ag
    call verify_nc(rc,'ModelE restart field dimension') !ag
    rc=nf90_inq_dimid(ncid,'ntiles',ngdim) !ag
    call verify_nc(rc,'ModelE restart native ntiles dimension') !ag
    dimid=[nfields,ngdim] !ag
    rc=nf90_def_var(ncid,'MODELE_STATE',NF90_DOUBLE,dimid,vid) !ag
    call verify_nc(rc,'ModelE restart state variable') !ag
    rc=nf90_def_var(ncid,'MODELE_GID',NF90_INT,[ngdim],gidvid) !ag
    call verify_nc(rc,'ModelE restart global ID variable') !ag
    rc=nf90_put_att(ncid,NF90_GLOBAL,'MODELE_RESTART_VERSION', & !ag
         MODELE_RESTART_VERSION) !ag
    call verify_nc(rc,'ModelE restart version attribute') !ag
    rc=nf90_put_att(ncid,NF90_GLOBAL,'MODELE_STEPS', & !ag
         HYMAP3_routing_struc(n)%modele_ctx(1)%steps) !ag
    call verify_nc(rc,'ModelE restart step count') !ag
    rc=nf90_enddef(ncid) !ag
    call verify_nc(rc,'ModelE restart end define mode') !ag
    rc=nf90_put_var(ncid,vid,global) !ag
    call verify_nc(rc,'ModelE restart volume/enthalpy write') !ag
    rc=nf90_put_var(ncid,gidvid,[(i,i=1,ng)]) !ag
    call verify_nc(rc,'ModelE restart global ID write') !ag
#else
    write(LIS_logunit,*) '[ERR] ModelE restart requires LIS NetCDF support' !ag
    call LIS_endrun() !ag
#endif
  end subroutine HYMAP3_ModelE_write_native !ag

  subroutine HYMAP3_ModelE_read_native(n,ncid) !ag
    integer,intent(in)::n,ncid !ag
#if (defined USE_NETCDF3 || defined USE_NETCDF4)
    real(real64),allocatable::global(:,:),expected(:,:) !ag
    integer,allocatable::gid(:),file_gid(:) !ag
    integer::ng,rc,vid,gidvid,version,steps,nfields,ngdim,ndims,dimids(NF90_MAX_VAR_DIMS) !ag
    integer::i,c,dimlen !ag
    character(256)::why !ag
    call require_valid(n,ng,gid) !ag
    rc=nf90_get_att(ncid,NF90_GLOBAL,'MODELE_RESTART_VERSION',version) !ag
    call verify_nc(rc,'ModelE restart version missing') !ag
    if(version/=MODELE_RESTART_VERSION)then !ag
       write(LIS_logunit,*) '[ERR] Incompatible ModelE restart schema version',version !ag
       call LIS_endrun() !ag
    endif !ag
    rc=nf90_get_att(ncid,NF90_GLOBAL,'MODELE_STEPS',steps) !ag
    call verify_nc(rc,'ModelE restart step count') !ag
    rc=nf90_inq_varid(ncid,'MODELE_STATE',vid) !ag
    call verify_nc(rc,'ModelE restart state missing') !ag
    rc=nf90_inquire_variable(ncid,vid,ndims=ndims,dimids=dimids) !ag
    call verify_nc(rc,'ModelE restart dimensions') !ag
    if(ndims/=2)then !ag
       write(LIS_logunit,*) '[ERR] ModelE restart must have two dimensions' !ag
       call LIS_endrun() !ag
    endif !ag
    rc=nf90_inquire_dimension(ncid,dimids(1),len=dimlen) !ag
    call verify_nc(rc,'ModelE restart fields length') !ag
    if(dimlen/=MODELE_RESTART_FIELDS)then !ag
       write(LIS_logunit,*) '[ERR] ModelE restart field count differs from expected schema' !ag
       call LIS_endrun() !ag
    endif !ag
    rc=nf90_inquire_dimension(ncid,dimids(2),len=dimlen) !ag
    call verify_nc(rc,'ModelE restart reach count') !ag
    if(dimlen/=ng)then !ag
       write(LIS_logunit,*) '[ERR] ModelE restart reach count differs from grid' !ag
       call LIS_endrun() !ag
    endif !ag
    allocate(global(MODELE_RESTART_FIELDS,ng),expected(2,ng),file_gid(ng)) !ag
    rc=nf90_get_var(ncid,vid,global) !ag
    call verify_nc(rc,'ModelE restart state read') !ag
    rc=nf90_inq_varid(ncid,'MODELE_GID',gidvid) !ag
    call verify_nc(rc,'ModelE restart global ID missing') !ag
    rc=nf90_get_var(ncid,gidvid,file_gid) !ag
    call verify_nc(rc,'ModelE restart global ID read') !ag
    if(any(file_gid/=[(i,i=1,ng)]))then !ag
       write(LIS_logunit,*) '[ERR] ModelE restart global reach IDs mismatch' !ag
       call LIS_endrun() !ag
    endif !ag
    expected(1,:)=real(HYMAP3_routing_struc(n)%rivsto(:,1),real64) !ag
    expected(2,:)=real(HYMAP3_routing_struc(n)%fldsto(:,1),real64) !ag
    call HYMAP3_ModelE_restore_context( & !ag
         HYMAP3_routing_struc(n)%modele_ctx(1),gid,global,expected,steps,rc,why) !ag
    if(rc/=0)then !ag
       write(LIS_logunit,*) '[ERR] ModelE invalid thermal restart: ',trim(why) !ag
       call LIS_endrun() !ag
    endif !ag
#else
    write(LIS_logunit,*) '[ERR] ModelE restart requires LIS NetCDF support' !ag
    call LIS_endrun() !ag
#endif
  end subroutine HYMAP3_ModelE_read_native !ag

#if (defined USE_NETCDF3 || defined USE_NETCDF4)
  subroutine verify_nc(rc,context) !ag
    integer,intent(in)::rc !ag
    character(*),intent(in)::context !ag
    if(rc/=NF90_NOERR)then !ag
       write(LIS_logunit,*) '[ERR] ',trim(context),': ',trim(nf90_strerror(rc)) !ag
       call LIS_endrun() !ag
    endif !ag
  end subroutine verify_nc !ag
#endif
end module HYMAP3_ModelE_nativeRestartMod !ag
