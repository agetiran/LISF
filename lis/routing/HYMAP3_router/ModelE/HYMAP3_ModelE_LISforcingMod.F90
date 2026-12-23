!ag(22Dec2026) Actual LIS meteorology adapter for one ModelE thermal timestep.
!ag Called ONCE per routing alarm/ensemble before HyMAP's hydraulic substeps.
!ag It does not perform thermal physics; only HYMAP3_model_core does that.
module HYMAP3_ModelE_LISforcingMod
  use ESMF
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite !ag
  use HYMAP3_routingMod, only: HYMAP3_routing_struc
  use HYMAP3_catchmentMPIMod, only: HYMAP3_catchment_forward
  use HYMAP3_vectorAreaMapMod, only: HYMAP3_vector_weighted_local_rates
  use HYMAP3_thermal_kernel, only: dp,thermal_meteorology
  use HYMAP3_ModelE_metMapMod, only: HYMAP3_ModelE_met_from_fields
  use LIS_coreMod
  use LIS_historyMod, only: LIS_tile2grid !ag (22Dec2026) Import LIS generic mapping interface
  use LIS_FORC_AttributesMod
  use LIS_metforcingMod, only: LIS_FORC_State
  use LIS_logMod, only: LIS_logunit !ag
  use LIS_mpiMod
  implicit none
  private
  public :: HYMAP3_ModelE_map_LIS_forcing
contains
  subroutine HYMAP3_ModelE_map_LIS_forcing(n,m,met,status,message)
    integer,intent(in) :: n,m
    type(thermal_meteorology),intent(inout) :: met
    integer,intent(out) :: status
    character(*),intent(out) :: message
    type(ESMF_Field) :: field
    real,pointer :: tile(:)
    real,allocatable :: grid(:,:,:),vec(:,:),edge(:,:),mean(:,:),catchvec(:,:)
    real(kind=8),allocatable :: weighted_volume(:,:)
    real(dp),allocatable :: mapped(:,:)
    character(128) :: names(8) !ag
    character(32),parameter :: required_names(7)=[character(32):: & !ag
         'air temperature','specific humidity','surface pressure', & !ag
         'eastward wind','northward wind','shortwave radiation','longwave radiation'] !ag
    integer :: i,nreach,nx,ny,ierr,iconf !ag
    real(dp) :: optional_bed_threshold !ag
    logical,save :: snow_warned=.false. !ag
    logical,save :: bed_threshold_logged=.false. !ag
    external :: HYMAP3_grid2vector_dispatch
    status=1
    message='Invalid ModelE ensemble index or routing nest'
    if(n<1.or.n>LIS_rc%nnest)return
    if(m<1.or.m>LIS_rc%nensem(n))return
    !ag Optional, explicitly validated threshold; 0 disables equilibration.
    optional_bed_threshold=0.01_dp !ag 10 mm default.
    call ESMF_ConfigFindLabel(LIS_config, & !ag
         'HYMAP3 ModelE bed-equilibration depth (m):',rc=iconf) !ag
    if(iconf==0)then !ag
       call ESMF_ConfigGetAttribute(LIS_config,optional_bed_threshold,rc=iconf) !ag
       if(iconf/=0)then !ag
          message='Cannot read HYMAP3 ModelE bed-equilibration depth (m)' !ag
          return !ag
       endif !ag
       if(.not.ieee_is_finite(optional_bed_threshold).or. & !ag
            optional_bed_threshold<0._dp.or.optional_bed_threshold>1._dp)then !ag
          message='ModelE bed-equilibration depth must be 0-1 m' !ag
          return !ag
       endif !ag
       !ag Save optional threshold across the meteorological mapping below.
    endif !ag
    nx=LIS_rc%lnc(n);ny=LIS_rc%lnr(n)
    nreach=HYMAP3_routing_struc(n)%nseqall
    if(nx<1.or.ny<1.or.nreach<1)return
    allocate(grid(nx,ny,8),mapped(8,nreach)) !ag
    grid=0._dp !ag
    !ag (23Dec2026) LIS allocates varname only for configured forcing variables.
    !ag (23Dec2026) Every allocation and extent check is separate: Fortran
    !ag (23Dec2026) does not guarantee short-circuit evaluation of .and..
    names='' !ag
    if (allocated(LIS_FORC_Tair%varname)) then !ag
       if (size(LIS_FORC_Tair%varname)>0) names(1)=trim(LIS_FORC_Tair%varname(1)) !ag
    endif !ag
    if (allocated(LIS_FORC_Qair%varname)) then !ag
       if (size(LIS_FORC_Qair%varname)>0) names(2)=trim(LIS_FORC_Qair%varname(1)) !ag
    endif !ag
    if (allocated(LIS_FORC_Psurf%varname)) then !ag
       if (size(LIS_FORC_Psurf%varname)>0) names(3)=trim(LIS_FORC_Psurf%varname(1)) !ag
    endif !ag
    if (allocated(LIS_FORC_Wind_E%varname)) then !ag
       if (size(LIS_FORC_Wind_E%varname)>0) names(4)=trim(LIS_FORC_Wind_E%varname(1)) !ag
    endif !ag
    if (allocated(LIS_FORC_Wind_N%varname)) then !ag
       if (size(LIS_FORC_Wind_N%varname)>0) names(5)=trim(LIS_FORC_Wind_N%varname(1)) !ag
    endif !ag
    if (allocated(LIS_FORC_SWdown%varname)) then !ag
       if (size(LIS_FORC_SWdown%varname)>0) names(6)=trim(LIS_FORC_SWdown%varname(1)) !ag
    endif !ag
    if (allocated(LIS_FORC_LWdown%varname)) then !ag
       if (size(LIS_FORC_LWdown%varname)>0) names(7)=trim(LIS_FORC_LWdown%varname(1)) !ag
    endif !ag
    if (allocated(LIS_FORC_Snowf%varname)) then !ag
       if (size(LIS_FORC_Snowf%varname)>0) names(8)=trim(LIS_FORC_Snowf%varname(1)) !ag
    endif !ag
    !ag (23Dec2026) These seven fields are required for surface energy closure.
    do i=1,7 !ag
       if(len_trim(names(i))==0)then !ag
          message='Required LIS meteorological forcing not configured: '//trim(required_names(i)) !ag
          return !ag
       endif !ag
    enddo !ag
    do i=1,8 !ag
       message='Missing LIS forcing state: '//trim(names(i))
       if(i==8.and.len_trim(names(i))==0)then !ag
          ierr=1 !ag
       else !ag
          call ESMF_StateGet(LIS_FORC_State(n),trim(names(i)),field,rc=ierr)
       endif !ag
       if(ierr/=0)then !ag
          if(i/=8)return !ag
          if(.not.snow_warned)then !ag
             write(LIS_logunit,*) '[WARN] ModelE: LIS snowfall forcing unavailable; snow deposition disabled' !ag
             snow_warned=.true. !ag
          endif !ag
          cycle !ag Prescribed 0 snow, never synthesize precipitation.
       endif !ag
       nullify(tile)
       message='Cannot access LIS forcing: '//trim(names(i))
       call ESMF_FieldGet(field,localDE=0,farrayPtr=tile,rc=ierr)
       if(ierr/=0.or..not.associated(tile))return
       if(HYMAP3_routing_struc(n)%useens==1)then
          call LIS_tile2grid(n,m,grid(:,:,i),tile)
       else
          call LIS_tile2grid(n,grid(:,:,i),tile)
       endif
    enddo
    if(HYMAP3_routing_struc(n)%vecflag==1)then
       !ag Native vector: same CONSERVATIVE allocated local contributing
       !ag areas as runoff mapping; meteorology is an area-weighted MEAN.
       !ag Do not divide by cumulative HYMAP_drain_area or HYMAP_grid_area.
       allocate(edge(8,size(HYMAP3_routing_struc(n)%vector_area_transfer%recv_gid)), & !ag
            mean(8,nreach),weighted_volume(8,nreach)) !ag
       call HYMAP3_catchment_forward( &
            HYMAP3_routing_struc(n)%vector_area_transfer, &
            HYMAP3_routing_struc(n)%vector_lis_gx, &
            HYMAP3_routing_struc(n)%vector_lis_gy, &
            LIS_ews_halo_ind(n,LIS_localPet+1), &
            LIS_nss_halo_ind(n,LIS_localPet+1), &
            grid,edge,ierr)
       message='Vector LIS-to-HyMAP meteorology exchange failed'
       if(ierr/=0)return
       call HYMAP3_vector_weighted_local_rates( &
            HYMAP3_routing_struc(n)%vector_area_map, &
            HYMAP3_routing_struc(n)%catchment_owner,LIS_localPet, &
            edge,mean,weighted_volume,ierr,message)
       if(ierr/=0)return
       !ag No arbitrary forcing over active reaches with zero contributing area.
       if(any(HYMAP3_routing_struc(n)%vector_area_map%target_area_m2<=0.d0))then
          message='Vector reach lacks local contributing area for meteorology'
          return
       endif
       mapped=real(mean,dp) !ag (8,nreach)
    elseif(HYMAP3_routing_struc(n)%catchment_active)then
       !ag Batch all seven meteorological fields in one catchment MPI exchange.
       allocate(catchvec(8,nreach)) !ag
       call HYMAP3_catchment_forward( &
            HYMAP3_routing_struc(n)%catchment_transfer, &
            HYMAP3_routing_struc(n)%catchment_gx, &
            HYMAP3_routing_struc(n)%catchment_gy, &
            LIS_ews_halo_ind(n,LIS_localPet+1), &
            LIS_nss_halo_ind(n,LIS_localPet+1), &
            grid,catchvec,ierr)
       message='Catchment LIS-to-HyMAP meteorology exchange failed'
       if(ierr/=0)return
       mapped=real(catchvec,dp)
    else
       !ag Rectangular routing uses the identical existing grid-to-vector.
       allocate(vec(nreach,8)) !ag
       do i=1,8 !ag
          call HYMAP3_grid2vector_dispatch(n,nx,ny,1,nreach, &
               HYMAP3_routing_struc(n)%imis, &
               HYMAP3_routing_struc(n)%seqx, &
               HYMAP3_routing_struc(n)%seqy, &
               grid(:,:,i:i),vec(:,i:i))
       enddo
       mapped=real(transpose(vec),dp)
    endif
    call HYMAP3_ModelE_met_from_fields(mapped,met,status,message)
    if(status==0)then !ag
       met%bed_equil_depth_m=optional_bed_threshold !ag
       if(.not.bed_threshold_logged)then !ag
          write(LIS_logunit,*) '[INFO] ModelE bed-equilibration depth (m): ', & !ag
               met%bed_equil_depth_m !ag
          bed_threshold_logged=.true. !ag
       endif !ag
    endif !ag
  end subroutine HYMAP3_ModelE_map_LIS_forcing
end module HYMAP3_ModelE_LISforcingMod
