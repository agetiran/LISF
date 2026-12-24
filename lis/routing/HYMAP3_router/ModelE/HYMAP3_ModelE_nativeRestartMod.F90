!ag(22Dec2026) Existing HyMAP native NetCDF restart integration (pilot mode 2).
!ag This is the serial/one-ensemble implementation of the global-ID
!ag contract. Do not use for multi-rank repartition until MPI gather is added.
module HYMAP3_ModelE_nativeRestartMod !ag
  use, intrinsic :: iso_fortran_env, only: real64 !ag
  use HYMAP3_ModelE_restartContractMod, only: & !ag
       HYMAP3_ModelE_pack_local,HYMAP3_ModelE_assemble_global, & !ag
       HYMAP3_ModelE_restore_context, & !ag
       MODELE_RESTART_FIELDS,MODELE_RESTART_VERSION !ag
  use HYMAP3_routingMod, only: HYMAP3_routing_struc,HYMAP3_map_l2g_index !ag
  use LIS_coreMod, only: LIS_rc,LIS_npes,LIS_masterproc !ag
  use LIS_mpiMod, only: LIS_mpi_comm !ag
  use LIS_logMod, only: LIS_logunit,LIS_endrun !ag
#if (defined USE_NETCDF3 || defined USE_NETCDF4)
  use netcdf !ag
#endif
  implicit none !ag
  private !ag
  public :: HYMAP3_ModelE_write_native,HYMAP3_ModelE_read_native !ag
contains !ag
  !ag Every rank validates local ownership; no replicated global thermal state.
  subroutine require_valid(n,ng,gid) !ag
    integer,intent(in)::n !ag
    integer,intent(out)::ng !ag
    integer,allocatable,intent(out)::gid(:) !ag
    integer::i,nloc !ag
    if(HYMAP3_routing_struc(n)%modele_energy_option/=2.or. & !ag
         LIS_rc%nensem(n)/=1.or.HYMAP3_routing_struc(n)%useens/=0)then !ag
       write(LIS_logunit,*) '[ERR] ModelE distributed restart requires option 2 and one ensemble' !ag
       call LIS_endrun() !ag
    endif !ag
    ng=LIS_rc%glbnroutinggrid(n);nloc=HYMAP3_routing_struc(n)%nseqall !ag
    if(ng<1.or.nloc<0.or.nloc>ng)then !ag
       write(LIS_logunit,*) '[ERR] Invalid ModelE reach ownership' !ag
       call LIS_endrun() !ag
    endif !ag
    allocate(gid(nloc)) !ag
    do i=1,nloc !ag
       call HYMAP3_map_l2g_index(n,i,gid(i)) !ag
    enddo !ag
    if(any(gid<1).or.any(gid>ng))then !ag
       write(LIS_logunit,*) '[ERR] Invalid ModelE global reach IDs' !ag
       call LIS_endrun() !ag
    endif !ag
  end subroutine require_valid !ag

  !ag Gather reach IDs and REAL64 thermal records to rank 0 in processor
  !ag order. The receiver reorders by immutable global reach ID.
  subroutine exchange_restart_records(nloc,gid,local,ng,collect,allgid,records,counts,offsets) !ag
    integer,intent(in)::nloc,gid(:),ng !ag
    real(real64),intent(inout)::local(:,:) !ag
    logical,intent(in)::collect !ag
    integer,allocatable,intent(out)::allgid(:),counts(:),offsets(:) !ag
    real(real64),allocatable,intent(out)::records(:,:) !ag
    integer,allocatable::field_counts(:),field_offsets(:) !ag
    integer::p,np,ierr !ag
#if defined(SPMD)
    include 'mpif.h' !ag
#endif
    np=LIS_npes;allocate(counts(0:np-1),offsets(0:np-1), & !ag
         field_counts(0:np-1),field_offsets(0:np-1)) !ag
    counts=0;offsets=0 !ag
#if defined(SPMD)
    call MPI_ALLGATHER(nloc,1,MPI_INTEGER,counts,1,MPI_INTEGER,LIS_mpi_comm,ierr) !ag
    if(ierr/=MPI_SUCCESS)call LIS_endrun() !ag
#else
    counts(0)=nloc !ag
#endif
    if(sum(counts)/=ng)then !ag
       write(LIS_logunit,*) '[ERR] ModelE restart global ownership incomplete' !ag
       call LIS_endrun() !ag
    endif !ag
    do p=1,np-1 !ag
       offsets(p)=offsets(p-1)+counts(p-1) !ag
    enddo !ag
    field_counts=counts*MODELE_RESTART_FIELDS !ag
    field_offsets=offsets*MODELE_RESTART_FIELDS !ag
    if(LIS_masterproc)then !ag
       allocate(allgid(ng),records(MODELE_RESTART_FIELDS,ng)) !ag
    else !ag
       allocate(allgid(1),records(MODELE_RESTART_FIELDS,1)) !ag
    endif !ag
#if defined(SPMD)
    call MPI_GATHERV(gid,nloc,MPI_INTEGER,allgid,counts,offsets, & !ag
         MPI_INTEGER,0,LIS_mpi_comm,ierr) !ag
    if(ierr/=MPI_SUCCESS)call LIS_endrun() !ag
    if(collect)then !ag
       call MPI_GATHERV(local,MODELE_RESTART_FIELDS*nloc, & !ag
            MPI_DOUBLE_PRECISION,records,field_counts,field_offsets, & !ag
            MPI_DOUBLE_PRECISION,0,LIS_mpi_comm,ierr) !ag
    endif !ag
    if(ierr/=MPI_SUCCESS)call LIS_endrun() !ag
#else
    allgid=gid !ag
    if(collect)records=local !ag
#endif
  end subroutine exchange_restart_records !ag

  subroutine HYMAP3_ModelE_write_native(n,ncid) !ag
    integer,intent(in)::n,ncid !ag
#if (defined USE_NETCDF3 || defined USE_NETCDF4)
    real(real64),allocatable::global(:,:),local(:,:),records(:,:) !ag
    logical,allocatable::assigned(:) !ag
    integer,allocatable::gid(:),allgid(:),counts(:),offsets(:) !ag
    integer::ng,nloc,rc,nfields,ngdim,vid,gidvid,i,steps,lo,hi,ierr !ag
    integer::dimid(2) !ag
    character(256)::why !ag
#if defined(SPMD)
    include 'mpif.h' !ag
#endif
    call require_valid(n,ng,gid);nloc=size(gid) !ag
    allocate(local(MODELE_RESTART_FIELDS,nloc)) !ag
    if(.not.allocated(HYMAP3_routing_struc(n)%modele_ctx))then !ag
       write(LIS_logunit,*) '[ERR] Missing ModelE restart context' !ag
       call LIS_endrun() !ag
    endif !ag
    call HYMAP3_ModelE_pack_local( & !ag
         HYMAP3_routing_struc(n)%modele_ctx(1),local,rc,why) !ag
#if defined(SPMD)
    call MPI_ALLREDUCE(rc,i,1,MPI_INTEGER,MPI_MAX,LIS_mpi_comm,ierr) !ag
    if(ierr/=MPI_SUCCESS.or.i/=0)then !ag
       write(LIS_logunit,*) '[ERR] ModelE local restart pack failed' !ag
       call LIS_endrun() !ag
    endif !ag
#else
    if(rc/=0)call LIS_endrun() !ag
#endif
    steps=HYMAP3_routing_struc(n)%modele_ctx(1)%steps !ag
    lo=steps;hi=steps !ag
#if defined(SPMD)
    call MPI_ALLREDUCE(steps,lo,1,MPI_INTEGER,MPI_MIN,LIS_mpi_comm,ierr) !ag
    call MPI_ALLREDUCE(steps,hi,1,MPI_INTEGER,MPI_MAX,LIS_mpi_comm,ierr) !ag
#endif
    if(lo/=hi)then !ag
       write(LIS_logunit,*) '[ERR] ModelE thermal ranks have unequal step counters' !ag
       call LIS_endrun() !ag
    endif !ag
    call exchange_restart_records(nloc,gid,local,ng,.true.,allgid, & !ag
         records,counts,offsets) !ag
    if(.not.LIS_masterproc)return !ag
    allocate(global(MODELE_RESTART_FIELDS,ng),assigned(ng)) !ag
    global=0._real64;assigned=.false. !ag
    call HYMAP3_ModelE_assemble_global(allgid,records,global,assigned,rc,why) !ag
    if(rc/=0.or..not.all(assigned))then !ag
       write(LIS_logunit,*) '[ERR] ModelE restart global IDs invalid: ',trim(why) !ag
       call LIS_endrun() !ag
    endif !ag
    rc=nf90_redef(ncid) !ag
    call verify_nc(rc,'ModelE restart redefine') !ag
    rc=nf90_def_dim(ncid,'MODELE_NFIELDS',MODELE_RESTART_FIELDS,nfields) !ag
    call verify_nc(rc,'ModelE field dimension') !ag
    rc=nf90_inq_dimid(ncid,'ntiles',ngdim) !ag
    call verify_nc(rc,'ModelE native tile dimension') !ag
    dimid=[nfields,ngdim] !ag
    rc=nf90_def_var(ncid,'MODELE_STATE',NF90_DOUBLE,dimid,vid) !ag
    call verify_nc(rc,'ModelE restart state var') !ag
    rc=nf90_def_var(ncid,'MODELE_GID',NF90_INT,[ngdim],gidvid) !ag
    call verify_nc(rc,'ModelE restart reach IDs var') !ag
    rc=nf90_put_att(ncid,NF90_GLOBAL,'MODELE_RESTART_VERSION', & !ag
         MODELE_RESTART_VERSION) !ag
    call verify_nc(rc,'ModelE restart schema') !ag
    rc=nf90_put_att(ncid,NF90_GLOBAL,'MODELE_STEPS',steps) !ag
    call verify_nc(rc,'ModelE restart time') !ag
    rc=nf90_enddef(ncid) !ag
    call verify_nc(rc,'ModelE restart end definition') !ag
    rc=nf90_put_var(ncid,vid,global) !ag
    call verify_nc(rc,'ModelE restart state write') !ag
    rc=nf90_put_var(ncid,gidvid,[(i,i=1,ng)]) !ag
    call verify_nc(rc,'ModelE restart IDs write') !ag
#else
    write(LIS_logunit,*) '[ERR] ModelE restart needs NetCDF' !ag
    call LIS_endrun() !ag
#endif
  end subroutine HYMAP3_ModelE_write_native !ag

  subroutine HYMAP3_ModelE_read_native(n,ncid) !ag
    integer,intent(in)::n,ncid !ag
#if (defined USE_NETCDF3 || defined USE_NETCDF4)
    real(real64),allocatable::global(:,:),records(:,:),local(:,:),expected(:,:) !ag
    integer,allocatable::gid(:),allgid(:),counts(:),offsets(:), & !ag
         field_counts(:),field_offsets(:) !ag
    integer::ng,nloc,rc,vid,gidvid,version,steps,nfields,ndims, & !ag
         dimids(NF90_MAX_VAR_DIMS),dimlen,i,j,ierr !ag
    character(256)::why !ag
#if defined(SPMD)
    include 'mpif.h' !ag
#endif
    call require_valid(n,ng,gid);nloc=size(gid) !ag
    allocate(local(MODELE_RESTART_FIELDS,nloc),expected(2,nloc)) !ag
    !ag Gather the present decomposition's global IDs, in rank order.
    call exchange_restart_records(nloc,gid,local,ng,.false.,allgid, & !ag
         records,counts,offsets) !ag
    allocate(field_counts(0:LIS_npes-1),field_offsets(0:LIS_npes-1)) !ag
    field_counts=counts*MODELE_RESTART_FIELDS !ag
    field_offsets=offsets*MODELE_RESTART_FIELDS !ag
    steps=0 !ag
    if(LIS_masterproc)then !ag
       rc=nf90_get_att(ncid,NF90_GLOBAL,'MODELE_RESTART_VERSION',version) !ag
       call verify_nc(rc,'ModelE missing restart version') !ag
       if(version/=MODELE_RESTART_VERSION)then !ag
          write(LIS_logunit,*) '[ERR] ModelE restart schema mismatch',version !ag
          call LIS_endrun() !ag
       endif !ag
       rc=nf90_get_att(ncid,NF90_GLOBAL,'MODELE_STEPS',steps) !ag
       call verify_nc(rc,'ModelE missing restart counter') !ag
       rc=nf90_inq_varid(ncid,'MODELE_STATE',vid) !ag
       call verify_nc(rc,'ModelE state var absent') !ag
       rc=nf90_inquire_variable(ncid,vid,ndims=ndims,dimids=dimids) !ag
       call verify_nc(rc,'ModelE restart state dimensions') !ag
       if(ndims/=2)call LIS_endrun() !ag
       rc=nf90_inquire_dimension(ncid,dimids(1),len=dimlen) !ag
       call verify_nc(rc,'ModelE restart field count') !ag
       if(dimlen/=MODELE_RESTART_FIELDS)call LIS_endrun() !ag
       rc=nf90_inquire_dimension(ncid,dimids(2),len=dimlen) !ag
       call verify_nc(rc,'ModelE restart reach count') !ag
       if(dimlen/=ng)call LIS_endrun() !ag
       allocate(global(MODELE_RESTART_FIELDS,ng)) !ag
       rc=nf90_get_var(ncid,vid,global) !ag
       call verify_nc(rc,'ModelE restart global state read') !ag
       rc=nf90_inq_varid(ncid,'MODELE_GID',gidvid) !ag
       call verify_nc(rc,'ModelE restart ID variable absent') !ag
       block !ag
         integer,allocatable::filegid(:) !ag
         allocate(filegid(ng)) !ag
         rc=nf90_get_var(ncid,gidvid,filegid) !ag
         call verify_nc(rc,'ModelE restart ID read') !ag
         if(any(filegid/=[(i,i=1,ng)]))call LIS_endrun() !ag
       end block !ag
       do i=1,ng !ag
          records(:,i)=global(:,allgid(i)) !ag
       enddo !ag
    endif !ag
#if defined(SPMD)
    call MPI_BCAST(steps,1,MPI_INTEGER,0,LIS_mpi_comm,ierr) !ag
    if(ierr/=MPI_SUCCESS)call LIS_endrun() !ag
    call MPI_SCATTERV(records,field_counts,field_offsets, & !ag
         MPI_DOUBLE_PRECISION,local,MODELE_RESTART_FIELDS*nloc, & !ag
         MPI_DOUBLE_PRECISION,0,LIS_mpi_comm,ierr) !ag
    if(ierr/=MPI_SUCCESS)call LIS_endrun() !ag
#else
    local=records !ag
#endif
    expected(1,:)=real(HYMAP3_routing_struc(n)%rivsto(:,1),real64) !ag
    expected(2,:)=real(HYMAP3_routing_struc(n)%fldsto(:,1),real64) !ag
    call HYMAP3_ModelE_restore_context( & !ag
         HYMAP3_routing_struc(n)%modele_ctx(1),[(i,i=1,nloc)], & !ag
         local,expected,steps,rc,why) !ag
#if defined(SPMD)
    call MPI_ALLREDUCE(rc,j,1,MPI_INTEGER,MPI_MAX,LIS_mpi_comm,ierr) !ag
    if(ierr/=MPI_SUCCESS.or.j/=0)then !ag
       write(LIS_logunit,*) '[ERR] ModelE distributed restart restore failure',trim(why) !ag
       call LIS_endrun() !ag
    endif !ag
#else
    if(rc/=0)then !ag
       write(LIS_logunit,*) '[ERR] ModelE restart restore: ',trim(why) !ag
       call LIS_endrun() !ag
    endif !ag
#endif
#else
    write(LIS_logunit,*) '[ERR] ModelE restart needs NetCDF' !ag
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
