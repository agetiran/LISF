!ag(21Dec2026) Noah-MP -> HyMAP energy-carrying runoff and shared atmosphere.
!ag Interface prototype: called after Noah-MP and LIS-to-HyMAP mapping.
!ag Actual LIS tile mapping, MPI exchange and feedback to Noah-MP are NOT wired.
module HYMAP3_noah_thermal_exchange
  use HYMAP3_thermal_kernel, only: dp,RHO,CP,thermal_meteorology, &
       thermal_noah_runoff_temperature
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  type,public :: noah_thermal_fields
     real(dp),allocatable :: qs_m3(:),qb_m3(:),es_j(:),eb_j(:),warea_m2(:)
     real(dp),allocatable :: tair(:),psurf(:),qair(:),wind(:),swdown(:),lwdown(:)
     logical,allocatable :: data_present(:)
  end type
  public :: noah_thermal_init,noah_thermal_accumulate,noah_thermal_finalize
contains
  subroutine noah_thermal_init(b,n)
    type(noah_thermal_fields),intent(inout)::b
    integer,intent(in)::n
    if(allocated(b%qs_m3))deallocate(b%qs_m3,b%qb_m3,b%es_j,b%eb_j,b%warea_m2, &
          b%tair,b%psurf,b%qair,b%wind,b%swdown,b%lwdown,b%data_present)
    allocate(b%qs_m3(n),b%qb_m3(n),b%es_j(n),b%eb_j(n),b%warea_m2(n), &
         b%tair(n),b%psurf(n),b%qair(n),b%wind(n),b%swdown(n),b%lwdown(n), &
         b%data_present(n))
    b%qs_m3=0._dp;b%qb_m3=0._dp;b%es_j=0._dp;b%eb_j=0._dp
    b%warea_m2=0._dp;b%tair=0._dp;b%psurf=0._dp;b%qair=0._dp
    b%wind=0._dp;b%swdown=0._dp;b%lwdown=0._dp
    b%data_present=.false.
  end subroutine

  !ag overlap_m2 must be derived from LIS-to-HyMAP LOCAL grid mapping,
  !ag NOT HYMAP_drain_area (cumulative upstream drainage area).
  !ag flux_s/flux_b [kg m-2 s-1], dt_s [s], temperatures [K].
  !ag Distinct forcing and enthalpy weighted by overlap area.
  subroutine noah_thermal_accumulate(b,i,overlap_m2,dt_s,flux_s,flux_b, &
       tsoil_top_k,tsoil_deep_k,snowmelt_frac,tair_k,psurf_pa,qair,wind_ms, &
       swdown,lwdown,status)
    type(noah_thermal_fields),intent(inout)::b
    integer,intent(in)::i
    real(dp),intent(in)::overlap_m2,dt_s,flux_s,flux_b,tsoil_top_k,tsoil_deep_k, &
         snowmelt_frac,tair_k,psurf_pa,qair,wind_ms,swdown,lwdown
    integer,intent(out)::status
    real(dp)::ts,tb,vs,vb
    status=1
    if(.not.allocated(b%qs_m3))return
    if(i<1.or.i>size(b%qs_m3))return
    if(.not.all(ieee_is_finite([overlap_m2,dt_s,flux_s,flux_b, &
         tsoil_top_k,tsoil_deep_k,snowmelt_frac,tair_k,psurf_pa,qair,wind_ms,swdown,lwdown])))return
    if(overlap_m2<=0._dp.or.dt_s<=0._dp.or.flux_s<0._dp.or.flux_b<0._dp)return
    call thermal_noah_runoff_temperature(tsoil_top_k,tsoil_deep_k,snowmelt_frac,ts,tb,status)
    if(status/=0)return
    status=1
    if(tair_k<180._dp.or.tair_k>340._dp.or.psurf_pa<30000._dp.or. &
       qair<0._dp.or.qair>0.1_dp.or.wind_ms<0._dp.or.swdown<0._dp.or.lwdown<0._dp)return
    vs=flux_s*overlap_m2*dt_s/RHO
    vb=flux_b*overlap_m2*dt_s/RHO
    b%qs_m3(i)=b%qs_m3(i)+vs;b%qb_m3(i)=b%qb_m3(i)+vb
    b%es_j(i)=b%es_j(i)+RHO*CP*vs*ts
    b%eb_j(i)=b%eb_j(i)+RHO*CP*vb*tb
    b%warea_m2(i)=b%warea_m2(i)+overlap_m2
    b%tair(i)=b%tair(i)+overlap_m2*tair_k
    b%psurf(i)=b%psurf(i)+overlap_m2*psurf_pa
    b%qair(i)=b%qair(i)+overlap_m2*qair
    b%wind(i)=b%wind(i)+overlap_m2*wind_ms
    b%swdown(i)=b%swdown(i)+overlap_m2*swdown
    b%lwdown(i)=b%lwdown(i)+overlap_m2*lwdown
    b%data_present(i)=.true.
    status=0
  end subroutine

  subroutine noah_thermal_finalize(b,meteor,qs_m3,qb_m3,ts_c,tb_c,status)
    type(noah_thermal_fields),intent(in)::b
    type(thermal_meteorology),intent(inout)::meteor
    real(dp),allocatable,intent(out)::qs_m3(:),qb_m3(:),ts_c(:),tb_c(:)
    integer,intent(out)::status
    integer::n,i
    status=1
    if(.not.allocated(b%qs_m3))return
    n=size(b%qs_m3)
    if(any(.not.b%data_present).or.any(b%warea_m2<=0._dp))return
    allocate(qs_m3(n),qb_m3(n),ts_c(n),tb_c(n))
    allocate(meteor%tair_k(n),meteor%psurf_pa(n),meteor%qair(n), &
         meteor%wind_ms(n),meteor%swdown(n),meteor%lwdown(n))
    qs_m3=b%qs_m3;qb_m3=b%qb_m3
    do i=1,n
       ts_c(i)=0._dp;tb_c(i)=0._dp
       if(qs_m3(i)>0._dp)ts_c(i)=b%es_j(i)/(RHO*CP*qs_m3(i))
       if(qb_m3(i)>0._dp)tb_c(i)=b%eb_j(i)/(RHO*CP*qb_m3(i))
       meteor%tair_k(i)=b%tair(i)/b%warea_m2(i)
       meteor%psurf_pa(i)=b%psurf(i)/b%warea_m2(i)
       meteor%qair(i)=b%qair(i)/b%warea_m2(i)
       meteor%wind_ms(i)=b%wind(i)/b%warea_m2(i)
       meteor%swdown(i)=b%swdown(i)/b%warea_m2(i)
       meteor%lwdown(i)=b%lwdown(i)/b%warea_m2(i)
    enddo
    status=0
  end subroutine
end module HYMAP3_noah_thermal_exchange
