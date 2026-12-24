!ag(22Dec2026) MPI packet transport for HyMAP-3/ModelE, not a surface energy driver.
!ag The network planner supplies the same sorted cross-rank edge lists as
!ag HYMAP3_network_accumulate_inflows. A packet contains BOTH layer volumes
!ag (m3) and BOTH corresponding sensible heat contents (J), per compartment.
!ag The caller supplies post-lateral/post-hypsometric donor states; it must
!ag subtract those same packets from donors and add received packets to sinks.
!ag This helper does NOT update hydraulic or thermal state itself.
module HYMAP3_ModelE_networkPacketMod
  use, intrinsic :: iso_fortran_env, only: real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  integer,parameter,public :: modele_packet_dp=real64
  integer,parameter,public :: MODELE_PACKET_FIELDS=4,MODELE_PACKET_COMPARTMENTS=2
  real(real64),parameter :: RHOCP=4185000._real64
  public :: HYMAP3_ModelE_pack_donor_edges
  public :: HYMAP3_ModelE_network_exchange_packets
  public :: HYMAP3_ModelE_packet_totals
  public :: HYMAP3_ModelE_apply_boundary_packets
contains
  !ag Pack one local donor's outgoing transfers without changing the donor.
  !ag Multiple outgoing edges are withdrawn simultaneously, proportional
  !ag to each donor layer's pre-advection volume and enthalpy. Separate
  !ag component sums must be <= available donor storage. Each edge has
  !ag an explicit donor and compartment; reverse discharge swaps the donor.
  subroutine HYMAP3_ModelE_pack_donor_edges(volume,heat,donor,component, &
       edge_m3,packets,status,why)
    real(real64),intent(in)::volume(:,:,:),heat(:,:,:),edge_m3(:)
    integer,intent(in)::donor(:),component(:)
    real(real64),intent(out)::packets(:,:,:)
    integer,intent(out)::status
    character(*),intent(out)::why
    real(real64),allocatable::outgoing(:,:)
    real(real64)::available,frac
    integer::n,nedge,k,i,c,l
    status=1;why='invalid ModelE packet dimensions';packets=0._real64
    n=size(volume,3);nedge=size(edge_m3)
    if(n<1.or.any(shape(volume)/=[2,2,n]))return
    if(any(shape(heat)/=[2,2,n]))return
    if(any(shape(packets)/=[4,2,nedge]))return
    if(size(donor)/=nedge.or.size(component)/=nedge)return
    why='invalid ModelE packet values'
    !ag HYMAP3_PACKET_DIAG_V1: report first invalid state without changing rejection logic.
    do i=1,n !ag
       do c=1,2 !ag
          do l=1,2 !ag
             if(.not.ieee_is_finite(volume(l,c,i)).or. & !ag
                  .not.ieee_is_finite(heat(l,c,i)))then !ag
                call packet_diag('nonfinite state',i,c,l,volume(l,c,i),heat(l,c,i)) !ag
                return !ag
             endif !ag
             if(volume(l,c,i)<0._real64.or.heat(l,c,i)<0._real64)then !ag
                call packet_diag('negative volume/heat',i,c,l,volume(l,c,i),heat(l,c,i)) !ag
                return !ag
             endif !ag
             if(volume(l,c,i)==0._real64)then !ag
                if(heat(l,c,i)/=0._real64)then !ag
                   call packet_diag('heat with zero volume',i,c,l,volume(l,c,i),heat(l,c,i)) !ag
                   return !ag
                endif !ag
             else !ag
                if(heat(l,c,i)>45._real64*RHOCP*volume(l,c,i))then !ag
                   call packet_diag('temperature above 45C',i,c,l,volume(l,c,i),heat(l,c,i)) !ag
                   return !ag
                endif !ag
             endif !ag
          enddo !ag
       enddo !ag
    enddo !ag
    do k=1,nedge !ag
       if(.not.ieee_is_finite(edge_m3(k)))then !ag
          call edge_diag('nonfinite edge',k,donor(k),component(k),edge_m3(k)) !ag
          return !ag
       endif !ag
       if(edge_m3(k)<0._real64)then !ag
          call edge_diag('negative edge',k,donor(k),component(k),edge_m3(k)) !ag
          return !ag
       endif !ag
       if(donor(k)<1.or.donor(k)>n.or.component(k)<1.or.component(k)>2)then !ag
          call edge_diag('invalid donor/component',k,donor(k),component(k),edge_m3(k)) !ag
          return !ag
       endif !ag
    enddo !ag
    allocate(outgoing(2,n));outgoing=0._real64
    do k=1,nedge
       outgoing(component(k),donor(k))= &
            outgoing(component(k),donor(k))+edge_m3(k)
    enddo
    why='requested outgoing edge volume exceeds donor storage'
    do i=1,n
       do c=1,2
          available=sum(volume(:,c,i))
          if(outgoing(c,i)>available+1.e-11_real64*max(1._real64,available))return
       enddo
    enddo
    do k=1,nedge
       i=donor(k);c=component(k)
       available=sum(volume(:,c,i))
       if(edge_m3(k)==0._real64)cycle
       if(available<=0._real64)return
       frac=min(1._real64,edge_m3(k)/available)
       packets(1:2,c,k)=frac*volume(:,c,i)
       packets(3:4,c,k)=frac*heat(:,c,i)
    enddo
    status=0;why='ok'
  end subroutine HYMAP3_ModelE_pack_donor_edges

  !ag Diagnostic only: print first rejected donor state, without changing calculations.
  subroutine packet_diag(reason,i,c,l,v,h) !ag
    character(*),intent(in)::reason !ag
    integer,intent(in)::i,c,l !ag
    real(real64),intent(in)::v,h !ag
    real(real64)::tc !ag
    tc=0._real64 !ag
    if(ieee_is_finite(v).and.ieee_is_finite(h))then !ag
       if(v>0._real64)tc=h/(RHOCP*v) !ag
    endif !ag
    write(0,'(a,1x,a,3(a,i0),3(a,es24.15))') & !ag
         'MODELE_PACKET_DIAG',trim(reason),' cell=',i,' compartment=',c, & !ag
         ' layer=',l,' volume_m3=',v,' heat_j=',h,' implied_temp_C=',tc !ag
  end subroutine packet_diag !ag
  subroutine edge_diag(reason,k,d,c,v) !ag
    character(*),intent(in)::reason !ag
    integer,intent(in)::k,d,c !ag
    real(real64),intent(in)::v !ag
    write(0,'(a,1x,a,3(a,i0),a,es24.15)') & !ag
         'MODELE_PACKET_DIAG',trim(reason),' edge=',k,' donor=',d, & !ag
         ' compartment=',c,' edge_m3=',v !ag
  end subroutine edge_diag !ag

  !ag Totals are conserved independently for water (m3) and heat (J).
  pure subroutine HYMAP3_ModelE_packet_totals(packets,volume_m3,heat_j)
    real(real64),intent(in)::packets(:,:,:)
    real(real64),intent(out)::volume_m3,heat_j
    volume_m3=sum(packets(1:2,:,:))
    heat_j=sum(packets(3:4,:,:))
  end subroutine HYMAP3_ModelE_packet_totals

  !ag Transport exact two-layer packets along existing HyMAP peer plans.
  !ag fwd_send: one per local upstream -> remote downstream edge (nout).
  !ag rev_send: one per remote upstream -> local downstream edge (nin),
  !ag           but its DONOR is the local downstream cell (negative Q).
  !ag fwd_recv: packets from remote upstream into local downstream (nin).
  !ag rev_recv: packets from remote downstream into local upstream (nout).
  !ag The local hydraulic source and destination update belongs to the
  !ag owner of HYMAP3_ModelE_step; this procedure only exchanges parcels.
  !ag A separate MPI message tag is used for each flow direction.
  subroutine HYMAP3_ModelE_network_exchange_packets(comm, &
       out_count,out_off,in_count,in_off, &
       fwd_send,rev_send,fwd_recv,rev_recv,status,why)
    integer,intent(in)::comm
    integer,intent(in)::out_count(0:),out_off(0:),in_count(0:),in_off(0:)
    real(real64),intent(in)::fwd_send(:,:,:),rev_send(:,:,:)
    real(real64),intent(out)::fwd_recv(:,:,:),rev_recv(:,:,:)
    integer,intent(out)::status
    character(*),intent(out)::why
    real(real64)::local_send(2),local_recv(2),global_send(2),global_recv(2)
    integer::np,p,bad,global_bad,rc,reqn,ierr,rank
    integer,allocatable::reported_in(:)
#if defined(SPMD)
    include 'mpif.h' !ag Matches existing LIS mpiifort/mpif.h build practice.
    integer,allocatable::request(:),statuses(:,:)
#endif
    status=1;why='invalid ModelE network peer plan'
    fwd_recv=0._real64;rev_recv=0._real64
    np=size(out_count)
    bad=0
    if(np<1)then
       bad=1
    else
       if(size(in_count)/=np.or.size(out_off)/=np+1.or. &
            size(in_off)/=np+1)bad=1
    endif
    if(any(shape(fwd_send)/=[4,2,size(fwd_send,3)]))bad=1
    if(any(shape(rev_send)/=[4,2,size(rev_send,3)]))bad=1
    if(any(shape(fwd_recv)/=[4,2,size(fwd_recv,3)]))bad=1
    if(any(shape(rev_recv)/=[4,2,size(rev_recv,3)]))bad=1
    if(bad==0)then
       if(any(out_count<0).or.any(in_count<0).or. &
            out_off(0)/=0.or.in_off(0)/=0)bad=1
    endif
    if(bad==0)then
       do p=0,np-1
          if(out_off(p+1)-out_off(p)/=out_count(p).or. &
               in_off(p+1)-in_off(p)/=in_count(p))bad=1
       enddo
    endif
    if(bad==0)then
       if(out_off(np)/=size(fwd_send,3).or. &
            out_off(np)/=size(rev_recv,3))bad=1
       if(in_off(np)/=size(rev_send,3).or. &
            in_off(np)/=size(fwd_recv,3))bad=1
       if(maxval(out_count)>huge(1)/8.or. &
            maxval(in_count)>huge(1)/8)bad=1
    endif
    if(.not.packet_valid(fwd_send).or..not.packet_valid(rev_send))bad=1
#if defined(SPMD)
    call MPI_COMM_SIZE(comm,rc,ierr)
    if(ierr/=MPI_SUCCESS)then
       why='ModelE MPI_COMM_SIZE failed';return
    endif
    call MPI_COMM_RANK(comm,rank,ierr)
    if(ierr/=MPI_SUCCESS)then
       why='ModelE MPI_COMM_RANK failed';return
    endif
    if(rc/=np)bad=1
    if(bad==0)then
       if(out_count(rank)/=0.or.in_count(rank)/=0)bad=1
    endif
    !ag Collectively validate every rank before posting point-to-point
    !ag messages. This avoids hanging on a malformed local plan.
    call MPI_ALLREDUCE(bad,global_bad,1,MPI_INTEGER,MPI_MAX,comm,ierr)
    if(ierr/=MPI_SUCCESS.or.global_bad/=0)then
       why='invalid ModelE network plan or packet on at least one rank';return
    endif
    !ag Verify that every sender's outgoing edge count agrees with the
    !ag receiver's expected incoming count, before posting IRECV.
    allocate(reported_in(0:np-1))
    call MPI_ALLTOALL(out_count,1,MPI_INTEGER,reported_in,1, &
         MPI_INTEGER,comm,ierr)
    if(ierr/=MPI_SUCCESS)then
       why='ModelE MPI plan-count handshake failed';return
    endif
    bad=0
    if(any(reported_in/=in_count))bad=1
    call MPI_ALLREDUCE(bad,global_bad,1,MPI_INTEGER,MPI_MAX,comm,ierr)
    if(ierr/=MPI_SUCCESS.or.global_bad/=0)then
       why='ModelE cross-rank edge counts disagree';return
    endif
    allocate(request(4*np),statuses(MPI_STATUS_SIZE,4*np));reqn=0
    do p=0,np-1
       if(in_count(p)>0)then
          reqn=reqn+1
          call MPI_IRECV(fwd_recv(1,1,in_off(p)+1),8*in_count(p), &
               MPI_DOUBLE_PRECISION,p,22681,comm,request(reqn),ierr)
          if(ierr/=MPI_SUCCESS)then
             why='ModelE MPI forward IRECV failed';return
          endif
       endif
       if(out_count(p)>0)then
          reqn=reqn+1
          call MPI_IRECV(rev_recv(1,1,out_off(p)+1),8*out_count(p), &
               MPI_DOUBLE_PRECISION,p,22682,comm,request(reqn),ierr)
          if(ierr/=MPI_SUCCESS)then
             why='ModelE MPI reverse IRECV failed';return
          endif
       endif
    enddo
    do p=0,np-1
       if(out_count(p)>0)then
          reqn=reqn+1
          call MPI_ISEND(fwd_send(1,1,out_off(p)+1),8*out_count(p), &
               MPI_DOUBLE_PRECISION,p,22681,comm,request(reqn),ierr)
          if(ierr/=MPI_SUCCESS)then
             why='ModelE MPI forward ISEND failed';return
          endif
       endif
       if(in_count(p)>0)then
          reqn=reqn+1
          call MPI_ISEND(rev_send(1,1,in_off(p)+1),8*in_count(p), &
               MPI_DOUBLE_PRECISION,p,22682,comm,request(reqn),ierr)
          if(ierr/=MPI_SUCCESS)then
             why='ModelE MPI reverse ISEND failed';return
          endif
       endif
    enddo
    if(reqn>0)then
       call MPI_WAITALL(reqn,request,statuses,ierr)
       if(ierr/=MPI_SUCCESS)then
          why='ModelE MPI packet WAITALL failed';return
       endif
    endif
    bad=0
    if(.not.packet_valid(fwd_recv).or..not.packet_valid(rev_recv))bad=1
    call MPI_ALLREDUCE(bad,global_bad,1,MPI_INTEGER,MPI_MAX,comm,ierr)
    if(ierr/=MPI_SUCCESS.or.global_bad/=0)then
       why='ModelE MPI incoming packet failed physical checks';return
    endif
#else
    !ag One-process build has no cross-rank edges by definition.
    if(bad/=0.or.np/=1)then
       why='invalid ModelE serial network plan';return
    endif
    if(any(out_count/=0).or.any(in_count/=0))then
       why='serial ModelE cannot have cross-rank edges';return
    endif
#endif
    call HYMAP3_ModelE_packet_totals(fwd_send,local_send(1),local_send(2))
    call HYMAP3_ModelE_packet_totals(rev_send,local_recv(1),local_recv(2))
    local_send=local_send+local_recv
    call HYMAP3_ModelE_packet_totals(fwd_recv,local_recv(1),local_recv(2))
    call HYMAP3_ModelE_packet_totals(rev_recv,global_recv(1),global_recv(2))
    local_recv=local_recv+global_recv
#if defined(SPMD)
    call MPI_ALLREDUCE(local_send,global_send,2,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
    if(ierr/=MPI_SUCCESS)then
       why='ModelE MPI outgoing global budget reduction failed';return
    endif
    call MPI_ALLREDUCE(local_recv,global_recv,2,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
    if(ierr/=MPI_SUCCESS)then
       why='ModelE MPI incoming global budget reduction failed';return
    endif
#else
    global_send=local_send;global_recv=local_recv
#endif
    if(any(abs(global_send-global_recv)> &
         1.e-11_real64*max(1._real64,max(abs(global_send),abs(global_recv)))))then
       why='ModelE MPI packet exchange failed global water/heat conservation';return
    endif
    status=0;why='ok'
  end subroutine HYMAP3_ModelE_network_exchange_packets

  !ag Transactionally commit cross-rank layer packets into local thermal
  !ag states. Positive-direction transfers use out_src_local -> in_dst_local.
  !ag Reverse-direction transfers use in_dst_local -> out_src_local.
  !ag Each packet's two compartments carry separate layer-wise V/H.
  !ag This must operate on the SAME post-lateral/post-hypsometry donor
  !ag state used by pack_donor_edges; call once per routing substep.
  subroutine HYMAP3_ModelE_apply_boundary_packets(volumes,heats, &
       out_src_local,in_dst_local,fwd_send,rev_send,fwd_recv,rev_recv, &
       status,why)
    real(real64),intent(inout)::volumes(:,:,:),heats(:,:,:)
    integer,intent(in)::out_src_local(:),in_dst_local(:)
    real(real64),intent(in)::fwd_send(:,:,:),rev_send(:,:,:), &
         fwd_recv(:,:,:),rev_recv(:,:,:)
    integer,intent(out)::status
    character(*),intent(out)::why
    real(real64),allocatable::lost_v(:,:,:),added_v(:,:,:), &
         lost_h(:,:,:),added_h(:,:,:),v_new(:,:,:),h_new(:,:,:)
    integer::n,i,k,c,l
    status=1;why='invalid ModelE packet application interface'
    n=size(volumes,3)
    if(n<1.or.any(shape(volumes)/=[2,2,n]).or.any(shape(heats)/=[2,2,n]))return
    if(any(shape(fwd_send)/=[4,2,size(out_src_local)]).or. &
         any(shape(rev_recv)/=[4,2,size(out_src_local)]))return
    if(any(shape(rev_send)/=[4,2,size(in_dst_local)]).or. &
         any(shape(fwd_recv)/=[4,2,size(in_dst_local)]))return
    if(any(out_src_local<1).or.any(out_src_local>n).or. &
         any(in_dst_local<1).or.any(in_dst_local>n))return
    if(.not.all(ieee_is_finite(volumes)).or. &
         .not.all(ieee_is_finite(heats)))return
    if(any(volumes<0._real64).or.any(heats<0._real64))return
    if(.not.packet_valid(fwd_send).or..not.packet_valid(rev_send).or. &
         .not.packet_valid(fwd_recv).or..not.packet_valid(rev_recv))return
    allocate(lost_v(2,2,n),added_v(2,2,n),lost_h(2,2,n), &
         added_h(2,2,n),v_new(2,2,n),h_new(2,2,n))
    lost_v=0._real64;added_v=0._real64
    lost_h=0._real64;added_h=0._real64
    do k=1,size(out_src_local)
       i=out_src_local(k)
       do c=1,2
          do l=1,2
             lost_v(l,c,i)=lost_v(l,c,i)+fwd_send(l,c,k)
             lost_h(l,c,i)=lost_h(l,c,i)+fwd_send(l+2,c,k)
             added_v(l,c,i)=added_v(l,c,i)+rev_recv(l,c,k)
             added_h(l,c,i)=added_h(l,c,i)+rev_recv(l+2,c,k)
          enddo
       enddo
    enddo
    do k=1,size(in_dst_local)
       i=in_dst_local(k)
       do c=1,2
          do l=1,2
             lost_v(l,c,i)=lost_v(l,c,i)+rev_send(l,c,k)
             lost_h(l,c,i)=lost_h(l,c,i)+rev_send(l+2,c,k)
             added_v(l,c,i)=added_v(l,c,i)+fwd_recv(l,c,k)
             added_h(l,c,i)=added_h(l,c,i)+fwd_recv(l+2,c,k)
          enddo
       enddo
    enddo
    why='ModelE boundary abstraction exceeds donor layer volume or heat'
    if(any(lost_v>volumes+1.e-11_real64*max(1._real64,volumes)))return
    if(any(lost_h>heats+1.e-11_real64*max(1._real64,heats)))return
    v_new=volumes-lost_v+added_v
    h_new=heats-lost_h+added_h
    if(any(v_new<0._real64).or.any(h_new<0._real64))return
    !ag Check physical sensible heat temperature; do not hide energy defects.
    why='ModelE incoming packet produces invalid layer temperature'
    do i=1,n
       do c=1,2
          do l=1,2
             if(v_new(l,c,i)<=0._real64)then
                if(h_new(l,c,i)>0._real64)return
             else
                if(h_new(l,c,i)>45._real64*RHOCP*v_new(l,c,i))return
             endif
          enddo
       enddo
    enddo
    volumes=v_new;heats=h_new !ag Commit only after all checks pass.
    status=0;why='ok'
  end subroutine HYMAP3_ModelE_apply_boundary_packets

  pure logical function packet_valid(p)
    real(real64),intent(in)::p(:,:,:)
    integer::k,c,l
    real(real64)::v,h
    packet_valid=.false.
    if(size(p,1)/=4.or.size(p,2)/=2)return
    if(.not.all(ieee_is_finite(p)).or.any(p<0._real64))return
    do k=1,size(p,3)
       do c=1,2
          do l=1,2
             v=p(l,c,k);h=p(l+2,c,k)
             if(v==0._real64)then
                if(h/=0._real64)return
             else
                if(h>45._real64*RHOCP*v)return
             endif
          enddo
       enddo
    enddo
    packet_valid=.true.
  end function packet_valid
end module HYMAP3_ModelE_networkPacketMod
