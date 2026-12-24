!ag(23Dec2026) MPI cross-rank transport staging for liquid water and sensible
!ag enthalpy. This module must be called with EXACT hydraulic signed edge
!ag discharges from a completed donor limiter; no inferred water flux.
!ag Existing networkPacketMod performs cross-rank MPI communication and
!ag globally checks conservation. Ice/snow remain separate immobile states.
module HYMAP3_ModelE_crossRankLedgerMod !ag
  use, intrinsic :: iso_fortran_env, only: real64 !ag
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite !ag
  use HYMAP3_ModelE_networkPacketMod, only: & !ag
       HYMAP3_ModelE_pack_donor_edges, & !ag
       HYMAP3_ModelE_apply_boundary_packets !ag
  implicit none !ag
  private !ag
  public :: HYMAP3_ModelE_prepare_crossrank,HYMAP3_ModelE_commit_crossrank !ag
contains !ag
  !ag out_qdt(+): local upstream -> remote downstream (send forward).
  !ag out_qdt(-): remote downstream -> local upstream (receive reverse).
  !ag in_qdt(+): remote upstream -> local downstream (receive forward).
  !ag in_qdt(-): local downstream -> remote upstream (send reverse).
  !ag 1=river, 2=floodplain; hydrological edges may independently reverse.
  !ag The stage packs outgoing edges jointly, so several remote neighbors
  !ag withdrawing from a shared local donor cannot overdraw liquid volume.
  subroutine HYMAP3_ModelE_prepare_crossrank(vol,heat,out_src,in_dst, & !ag
       out_qdt,in_qdt,fwd_send,rev_send,status,why) !ag
    real(real64),intent(in)::vol(:,:,:),heat(:,:,:),out_qdt(:,:),in_qdt(:,:) !ag
    integer,intent(in)::out_src(:),in_dst(:) !ag
    real(real64),intent(out)::fwd_send(:,:,:),rev_send(:,:,:) !ag
    integer,intent(out)::status !ag
    character(*),intent(out)::why !ag
    real(real64),allocatable::edges(:),packed(:,:,:) !ag
    integer,allocatable::donors(:),comp(:),kind(:),ix(:) !ag
    integer::n,no,ni,k,c,j,ne,rc !ag
    status=1;why='bad ModelE MPI cross-rank edge dimensions' !ag
    fwd_send=0._real64;rev_send=0._real64 !ag
    n=size(vol,3);no=size(out_src);ni=size(in_dst) !ag
    if(n<1.or.any(shape(vol)/=[2,2,n]).or.any(shape(heat)/=[2,2,n]))return !ag
    if(any(shape(out_qdt)/=[2,no]).or.any(shape(in_qdt)/=[2,ni]))return !ag
    if(any(shape(fwd_send)/=[4,2,no]).or.any(shape(rev_send)/=[4,2,ni]))return !ag
    if(any(out_src<1).or.any(out_src>n).or.any(in_dst<1).or.any(in_dst>n))return !ag
    if(.not.all(ieee_is_finite(out_qdt)).or..not.all(ieee_is_finite(in_qdt)))return !ag
    ne=count(out_qdt>0._real64)+count(in_qdt<0._real64) !ag
    allocate(edges(ne),donors(ne),comp(ne),kind(ne),ix(ne)) !ag
    j=0 !ag
    do k=1,no !ag
       do c=1,2 !ag
          if(out_qdt(c,k)<=0._real64)cycle !ag
          j=j+1;edges(j)=out_qdt(c,k);donors(j)=out_src(k) !ag
          comp(j)=c;kind(j)=1;ix(j)=k !ag
       enddo !ag
    enddo !ag
    do k=1,ni !ag
       do c=1,2 !ag
          if(in_qdt(c,k)>=0._real64)cycle !ag
          j=j+1;edges(j)=-in_qdt(c,k);donors(j)=in_dst(k) !ag
          comp(j)=c;kind(j)=2;ix(j)=k !ag
       enddo !ag
    enddo !ag
    if(ne==0)then !ag
       status=0;why='ok';return !ag
    endif !ag
    allocate(packed(4,2,ne)) !ag
    call HYMAP3_ModelE_pack_donor_edges(vol,heat,donors,comp,edges,packed,rc,why) !ag
    if(rc/=0)return !ag
    do j=1,ne !ag
       c=comp(j) !ag
       if(kind(j)==1)then !ag
          fwd_send(:,c,ix(j))=packed(:,c,j) !ag
       else !ag
          rev_send(:,c,ix(j))=packed(:,c,j) !ag
       endif !ag
    enddo !ag
    status=0;why='ok' !ag
  end subroutine HYMAP3_ModelE_prepare_crossrank !ag

  !ag Apply exactly the four MPI packet buffers computed by
  !ag HYMAP3_ModelE_network_exchange_packets. Atomic on validation failure.
  subroutine HYMAP3_ModelE_commit_crossrank(vol,heat,out_src,in_dst, & !ag
       fwd_send,rev_send,fwd_recv,rev_recv,status,why) !ag
    real(real64),intent(inout)::vol(:,:,:),heat(:,:,:) !ag
    integer,intent(in)::out_src(:),in_dst(:) !ag
    real(real64),intent(in)::fwd_send(:,:,:),rev_send(:,:,:), & !ag
         fwd_recv(:,:,:),rev_recv(:,:,:) !ag
    integer,intent(out)::status !ag
    character(*),intent(out)::why !ag
    call HYMAP3_ModelE_apply_boundary_packets(vol,heat,out_src,in_dst, & !ag
         fwd_send,rev_send,fwd_recv,rev_recv,status,why) !ag
  end subroutine HYMAP3_ModelE_commit_crossrank !ag
end module HYMAP3_ModelE_crossRankLedgerMod !ag
