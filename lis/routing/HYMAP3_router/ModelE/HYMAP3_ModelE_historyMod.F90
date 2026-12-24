!ag(23Dec2026) ModelE diagnostics through LIS's selected routing history fields.
!ag The standard 2D LIS NetCDF writer owns output shape, names, times and files.
!ag This module does not create or append NetCDF variables on its own.
module HYMAP3_ModelE_historyMod !ag
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite !ag
  use HYMAP3_thermal_kernel, only: dp,RHO,CP,thermal_state !ag
  use HYMAP3_routingMod, only: HYMAP3_routing_struc !ag
  use HYMAP3_vectorHistoryMod, only: HYMAP3_vector_diagnose, & !ag
       HYMAP3_vector_override_average !ag
  use LIS_coreMod, only: LIS_rc !ag
  use LIS_histDataMod, only: LIS_histData,LIS_MOC_MODELE, & !ag
       LIS_diagnoseRoutingOutputVar !ag
  use LIS_logMod, only: LIS_logunit,LIS_endrun !ag
  implicit none !ag
  private !ag
  public :: HYMAP3_ModelE_diagnose_history !ag
  character(len=20),parameter:: units(16)=[character(len=20):: & !ag
       'K','K','K','K','K','K','K','K', & !ag(23Dec2026) LIS-standard Kelvin output
       'm3','m3','m3','m3', & !ag
       'kg m-2 s-1','kg m-2 s-1','W m-2','W m-2'] !ag
  character(len=3),parameter:: directions(16)=[character(len=3):: & !ag
       '-','-','-','-','-','-','-','-', & !ag
       '-','-','-','-', 'UP','UP','UP','UP'] !ag
contains !ag
  subroutine HYMAP3_ModelE_diagnose_history(n) !ag
    integer,intent(in)::n !ag
    integer::i,j,k,c,kind,nreach,ntile,idx !ag
    real(dp)::v,avg !ag
    real,allocatable::vlocal(:),alocal(:),vtiles(:),atiles(:) !ag
    type(thermal_state)::st !ag
    external :: HYMAP3_grid2tile_dispatch !ag
    if(HYMAP3_routing_struc(n)%modele_energy_option/=2)return !ag
    if(.not.any(LIS_MOC_MODELE/=-9999))then !ag
       !ag Even if all fields are disabled, discard finished output-window sums.
       if(allocated(HYMAP3_routing_struc(n)%modele_ctx))then !ag
          if(allocated(HYMAP3_routing_struc(n)%modele_ctx(1)%history_sum))then !ag
             HYMAP3_routing_struc(n)%modele_ctx(1)%history_sum=0._dp !ag
             HYMAP3_routing_struc(n)%modele_ctx(1)%history_duration=0._dp !ag
          endif !ag
       endif !ag
       return !ag
    endif !ag
    if(LIS_rc%nensem(n)/=1.or.HYMAP3_routing_struc(n)%useens/=0)then !ag
       write(LIS_logunit,*) '[ERR] ModelE output requires one ensemble' !ag
       call LIS_endrun() !ag
    endif !ag
    if(.not.allocated(HYMAP3_routing_struc(n)%modele_ctx))then !ag
       write(LIS_logunit,*) '[ERR] ModelE output thermal context not allocated' !ag
       call LIS_endrun() !ag
    endif !ag
    st=HYMAP3_routing_struc(n)%modele_ctx(1)%water !ag
    if(.not.allocated(st%volume))then !ag
       write(LIS_logunit,*) '[ERR] ModelE output before thermal initialization' !ag
       call LIS_endrun() !ag
    endif !ag
    nreach=size(st%volume,3) !ag
    if(nreach/=HYMAP3_routing_struc(n)%nseqall)then !ag
       write(LIS_logunit,*) '[ERR] ModelE output reach dimensions inconsistent' !ag
       call LIS_endrun() !ag
    endif !ag
    ntile=LIS_rc%nroutinggrid(n)*LIS_rc%nensem(n) !ag
    allocate(vlocal(nreach),alocal(nreach),vtiles(ntile),atiles(ntile)) !ag
    do k=1,16 !ag
       idx=LIS_MOC_MODELE(k) !ag
       if(idx==-9999)cycle !ag Only user-selected variables are diagnosed.
       if(idx<1.or.idx>size(LIS_histData(n)%ptr_into_routing_list))then !ag
          write(LIS_logunit,*) '[ERR] ModelE output metadata index invalid',k,idx !ag
          call LIS_endrun() !ag
       endif !ag
       c=1+mod(k+1,2);kind=(k+1)/2 !ag
       do i=1,nreach !ag
          v=diagnostic(st,c,i,kind) !ag
          if(kind<=4.and.v/=real(LIS_rc%udef,dp))v=v+273.15_dp !ag(23Dec2026) Convert only valid temperature.
          vlocal(i)=to_lis_real(v) !ag
          avg=real(LIS_rc%udef,dp) !ag
          if(allocated(HYMAP3_routing_struc(n)%modele_ctx(1)%history_sum))then !ag
             if(HYMAP3_routing_struc(n)%modele_ctx(1)%history_duration(k,i)>0._dp) & !ag
                  avg=HYMAP3_routing_struc(n)%modele_ctx(1)%history_sum(k,i)/ & !ag
                       HYMAP3_routing_struc(n)%modele_ctx(1)%history_duration(k,i) !ag
          endif !ag
          if(kind<=4.and.avg/=real(LIS_rc%udef,dp))avg=avg+273.15_dp !ag(23Dec2026) Weighted mean in K.
          alocal(i)=to_lis_real(avg) !ag
       enddo !ag
       vtiles=LIS_rc%udef;atiles=LIS_rc%udef !ag Unmapped tiles are missing.
       call HYMAP3_grid2tile_dispatch(n,1,vlocal,vtiles) !ag
       call HYMAP3_grid2tile_dispatch(n,1,alocal,atiles) !ag
       do j=1,ntile !ag
          if(HYMAP3_routing_struc(n)%vecflag==1)then !ag
             call HYMAP3_vector_diagnose(n,j,idx,value=vtiles(j),vlevel=1, & !ag
                  unit=trim(units(k)),direction=trim(directions(k))) !ag
             call HYMAP3_vector_override_average(n,j,idx,atiles(j)) !ag
          else !ag
             call LIS_diagnoseRoutingOutputVar(n,j,idx,value=vtiles(j),vlevel=1, & !ag
                  unit=trim(units(k)),direction=trim(directions(k))) !ag
             block !ag
               !ag Override only the average slot. LIS's default diagnostic
               !ag counter averages one call per routing step, but ModelE has
               !ag a variable number of hydraulic substeps with unequal dt.
               integer::mode !ag
               mode=LIS_histData(n)%ptr_into_routing_list(idx)%dataEntryPtr%timeAvgOpt !ag
               if(mode==1.or.mode==2)then !ag
                  LIS_histData(n)%ptr_into_routing_list(idx)%dataEntryPtr% & !ag
                       modelOutput(1,j,1)=atiles(j) !ag
                  LIS_histData(n)%ptr_into_routing_list(idx)%dataEntryPtr% & !ag
                       count(j,1)=1 !ag
               endif !ag
             end block !ag
          endif !ag
       enddo !ag
    enddo !ag
    if(allocated(HYMAP3_routing_struc(n)%modele_ctx(1)%history_sum))then !ag
       HYMAP3_routing_struc(n)%modele_ctx(1)%history_sum=0._dp !ag
       HYMAP3_routing_struc(n)%modele_ctx(1)%history_duration=0._dp !ag
    endif !ag
  end subroutine HYMAP3_ModelE_diagnose_history !ag

  real(dp) function diagnostic(st,c,i,kind) result(v) !ag
    type(thermal_state),intent(in)::st !ag
    integer,intent(in)::c,i,kind !ag
    real(dp)::vol !ag
    v=real(LIS_rc%udef,dp) !ag
    select case(kind) !ag
    case(1) !ag
       vol=sum(st%volume(:,c,i)) !ag
       if(vol>0._dp)v=sum(st%heat(:,c,i))/(RHO*CP*vol) !ag
    case(2,3) !ag
       if(st%volume(kind-1,c,i)>0._dp) & !ag
            v=st%heat(kind-1,c,i)/(RHO*CP*st%volume(kind-1,c,i)) !ag
    case(4) !ag
       if(st%bed_capacity(c,i)>0._dp)v=st%bed_heat(c,i)/st%bed_capacity(c,i) !ag
    case(5);v=st%ice_volume(c,i) !ag
    case(6);v=st%snow_volume(c,i) !ag
    case(7);v=st%evap_flux(c,i) !ag
    case(8);v=st%latent_flux(c,i) !ag
    end select !ag
    if(.not.ieee_is_finite(v))v=real(LIS_rc%udef,dp) !ag
  end function diagnostic !ag

  real function to_lis_real(x) result(v) !ag
    real(dp),intent(in)::x !ag
    v=LIS_rc%udef !ag
    if(.not.ieee_is_finite(x))return !ag
    if(abs(x)>real(huge(1.),dp)*0.1_dp)return !ag
    v=real(x) !ag
  end function to_lis_real !ag
end module HYMAP3_ModelE_historyMod !ag
