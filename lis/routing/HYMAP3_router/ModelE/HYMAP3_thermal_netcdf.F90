!ag(21Dec2026) Attach thermal states to EXISTING HyMAP NetCDF output/restart.
!ag No third output file. This helper must be called on the master rank
!ag while a HyMAP NetCDF file is OPEN. Full LIS integration pending.
module HYMAP3_thermal_netcdf
  use, intrinsic :: iso_fortran_env, only : real64
  use netcdf
  use HYMAP3_thermal_kernel, only: thermal_state,dp,RIVER,FLOOD,MISSING
  implicit none
  private
  public :: thermal_restart_write,thermal_restart_read,thermal_output_append
  character(len=16),parameter :: vname(8)=[character(len=16):: &
       'THERM_RIV_V1','THERM_RIV_V2','THERM_FLD_V1','THERM_FLD_V2', &
       'THERM_RIV_E1','THERM_RIV_E2','THERM_FLD_E1','THERM_FLD_E2']
  character(len=24),parameter :: dname(6)=[character(len=24):: &
       'RIV_EVAP_KG_M2_S','FLD_EVAP_KG_M2_S','RIV_LATENT_W_M2','FLD_LATENT_W_M2', &
       'RIV_MIXDEPTH_M','FLD_MIXDEPTH_M']
  character(len=24),parameter :: tname(6)=[character(len=24):: &
       'RIV_TEMP_UPPER_C','RIV_TEMP_DEEP_C','FLD_TEMP_UPPER_C','FLD_TEMP_DEEP_C', &
       'RIV_TEMP_BULK_C','FLD_TEMP_BULK_C']
contains
  subroutine thermal_restart_write(ncid,st,downstream_global,step_counter,ierr)
    integer,intent(in)::ncid,downstream_global(:),step_counter
    type(thermal_state),intent(in)::st
    integer,intent(out)::ierr
    integer::dimid,n,k,c,j,ids(8),g_id
    real(dp),allocatable::tmp(:)
    ierr=nf90_einval
    if(.not.allocated(st%volume).or..not.allocated(st%heat))return
    n=size(st%volume,3)
    if(n<1.or.size(downstream_global)/=n)return
    ierr=nf90_redef(ncid)
    if(ierr/=nf90_noerr)return
    ierr=nf90_inq_dimid(ncid,'ntiles',dimid)
    if(ierr/=nf90_noerr)return
    do j=1,8
       ierr=nf90_def_var(ncid,trim(vname(j)),NF90_DOUBLE,[dimid],ids(j))
       if(ierr/=nf90_noerr)return
       if(j<=4)then
          ierr=nf90_put_att(ncid,ids(j),'units','m3')
       else
          ierr=nf90_put_att(ncid,ids(j),'units','J')
       endif
       if(ierr/=nf90_noerr)return
    enddo
    ierr=nf90_def_var(ncid,'THERM_NEXT_GLOBAL',NF90_INT,[dimid],g_id)
    if(ierr/=nf90_noerr)return
    ierr=nf90_put_att(ncid,NF90_GLOBAL,'THERM_VERSION',3)
    if(ierr/=nf90_noerr)return
    ierr=nf90_put_att(ncid,NF90_GLOBAL,'THERM_STEP_COUNTER',step_counter)
    if(ierr/=nf90_noerr)return
    ierr=nf90_enddef(ncid)
    if(ierr/=nf90_noerr)return
    allocate(tmp(n))
    do j=1,8
       c=1+mod((j-1)/2,2)
       k=1+mod(j-1,2)
       if(j<=4)then
          tmp=st%volume(k,c,:)
       else
          tmp=st%heat(k,c,:)
       endif
       ierr=nf90_put_var(ncid,ids(j),tmp)
       if(ierr/=nf90_noerr)return
    enddo
    ierr=nf90_put_var(ncid,g_id,downstream_global)
  end subroutine

  subroutine thermal_restart_read(ncid,st,expected_downstream,step_counter,ierr,expected_water)
    integer,intent(in)::ncid,expected_downstream(:)
    real(dp),intent(in),optional :: expected_water(:,:)
    type(thermal_state),intent(inout)::st
    integer,intent(out)::step_counter,ierr
    integer::n,id,j,k,c,version
    integer,allocatable::down(:)
    real(dp),allocatable::tmp(:)
    step_counter=-1;n=size(expected_downstream)
    ierr=nf90_einval
    if(n<1)return
    ierr=nf90_get_att(ncid,NF90_GLOBAL,'THERM_VERSION',version)
    if(ierr/=nf90_noerr)return
    if(version/=3)then
       ierr=nf90_einval;return
    endif
    ierr=nf90_get_att(ncid,NF90_GLOBAL,'THERM_STEP_COUNTER',step_counter)
    if(ierr/=nf90_noerr)return
    ierr=nf90_inq_varid(ncid,'THERM_NEXT_GLOBAL',id)
    if(ierr/=nf90_noerr)return
    allocate(down(n),tmp(n))
    ierr=nf90_get_var(ncid,id,down)
    if(ierr/=nf90_noerr)return
    if(any(down/=expected_downstream))then
       ierr=nf90_einval;return
    endif
    if(allocated(st%volume))deallocate(st%volume)
    if(allocated(st%heat))deallocate(st%heat)
    if(allocated(st%evap_flux))deallocate(st%evap_flux,st%latent_flux,st%mixed_depth)
    allocate(st%volume(2,2,n),st%heat(2,2,n))
    allocate(st%evap_flux(2,n),st%latent_flux(2,n),st%mixed_depth(2,n))
    st%evap_flux=MISSING;st%latent_flux=MISSING;st%mixed_depth=MISSING
    do j=1,8
       ierr=nf90_inq_varid(ncid,trim(vname(j)),id)
       if(ierr/=nf90_noerr)return
       ierr=nf90_get_var(ncid,id,tmp)
       if(ierr/=nf90_noerr)return
       c=1+mod((j-1)/2,2);k=1+mod(j-1,2)
       if(j<=4)then
          st%volume(k,c,:)=tmp
       else
          st%heat(k,c,:)=tmp
       endif
    enddo
    if(present(expected_water))then
       if(any(shape(expected_water)/=[2,n]))then
          ierr=nf90_einval;return
       endif
       do c=1,2
          do k=1,n
             if(abs(sum(st%volume(:,c,k))-expected_water(c,k)) > &
                  1.e-8_dp*max(1._dp,expected_water(c,k)))then
                ierr=nf90_einval;return
             endif
          enddo
       enddo
    endif
  end subroutine

  !ag Call on an OPEN HyMAP periodic output file with 1D global ntiles.
  !ag For 2D gridded LIS output, first map to LIS's native record layout.
  subroutine thermal_output_append(ncid,st,ierr)
    integer,intent(in)::ncid
    type(thermal_state),intent(in)::st
    integer,intent(out)::ierr
    integer::dimid,ids(6),diagids(6),j,k,c,i,n
    real(dp),allocatable::val(:)
    real(dp)::v
    ierr=nf90_einval
    if(.not.allocated(st%volume).or..not.allocated(st%heat))return
    n=size(st%volume,3)
    ierr=nf90_redef(ncid)
    if(ierr/=nf90_noerr)return
    ierr=nf90_inq_dimid(ncid,'ntiles',dimid)
    if(ierr/=nf90_noerr)return
    do j=1,6
       ierr=nf90_def_var(ncid,trim(tname(j)),NF90_DOUBLE,[dimid],ids(j))
       if(ierr/=nf90_noerr)return
       ierr=nf90_put_att(ncid,ids(j),'units','degree_Celsius')
       if(ierr/=nf90_noerr)return
       ierr=nf90_put_att(ncid,ids(j),'_FillValue',MISSING)
       if(ierr/=nf90_noerr)return
    enddo
    do j=1,6
       ierr=nf90_def_var(ncid,trim(dname(j)),NF90_DOUBLE,[dimid],diagids(j))
       if(ierr/=nf90_noerr)return
       if(j<=2)then
          ierr=nf90_put_att(ncid,diagids(j),'units','kg m-2 s-1')
       else if(j<=4)then
          ierr=nf90_put_att(ncid,diagids(j),'units','W m-2')
       else
          ierr=nf90_put_att(ncid,diagids(j),'units','m')
       endif
       if(ierr/=nf90_noerr)return
       ierr=nf90_put_att(ncid,diagids(j),'_FillValue',MISSING)
       if(ierr/=nf90_noerr)return
    enddo
    ierr=nf90_enddef(ncid)
    if(ierr/=nf90_noerr)return
    allocate(val(n))
    do j=1,6
       c=RIVER
       if(j==3.or.j==4.or.j==6)c=FLOOD
       k=1
       if(j==2.or.j==4)k=2
       do i=1,n
          v=st%volume(k,c,i)
          if(j>=5)v=sum(st%volume(:,c,i))
          val(i)=MISSING
          if(v<=0._dp)cycle
          if(j>=5)then
             val(i)=sum(st%heat(:,c,i))/(1000._dp*4185._dp*v)
          else
             val(i)=st%heat(k,c,i)/(1000._dp*4185._dp*v)
          endif
       enddo
       ierr=nf90_put_var(ncid,ids(j),val)
       if(ierr/=nf90_noerr)return
    enddo
    if(.not.allocated(st%evap_flux).or..not.allocated(st%latent_flux).or. &
       .not.allocated(st%mixed_depth))then
       ierr=nf90_einval;return
    endif
    do j=1,6
       c=RIVER
       if(mod(j,2)==0)c=FLOOD
       if(j<=2)then
          val=st%evap_flux(c,:)
       else if(j<=4)then
          val=st%latent_flux(c,:)
       else
          val=st%mixed_depth(c,:)
       endif
       ierr=nf90_put_var(ncid,diagids(j),val)
       if(ierr/=nf90_noerr)return
    enddo
  end subroutine
end module
