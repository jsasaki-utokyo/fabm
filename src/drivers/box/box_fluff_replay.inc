   subroutine replay_fluff()
      use ieee_arithmetic, only: ieee_is_finite
      integer :: id,ver,first,seq,tagcode,pass,base,unit,ix,last,z,events,cursor,step_index
      integer(8) :: pos,bytes,start_events
      character(8) :: sig
      character(6) :: mark
      character(layout_size) :: layout,expected
      real(rk) :: rec_origin,opening_s,clock,ending,offset,target,at,tol,rr(11),initial(11)
      real(rk), allocatable :: credit(:),expected_credit(:),receipt(:),sums(:)
      logical :: identity
      identity=mode=='identity'
      call require_fl((identity.or.mode=='cycles').and.agg==1.and.fix_days==0.and.ncycle>=1, &
         'enabled replay requires identity or cycles, agg=1, fix_days=0')
      call preflight_inputs(host_config)
      if (continuing) then
         open(newunit=unit,file=trim(state_in)//'/host.bin',status='old',access='stream',form='unformatted')
         call restart_header(unit,.false.,state_in)
         close(unit)
      end if
      read(u,iostat=ios) sig,ver,id,first,rec_origin,opening_s,layout
      if (ios/=0) call stop_all('missing MUSEFL02 header')
      call require_fl(sig==magic.and.ver==version.and.first==sequence.and.opening_s==accepted_s.and. &
         id>=1.and.id<=size(box_identity).and.(box==0.or.box==id).and.ieee_is_finite(rec_origin),'replay identity')
      if (.not.continuing) origin=rec_origin
      tol=64*spacing(max(1._rk,maxval(abs(record_times))))
      call require_fl(origin==rec_origin.and.abs(origin+opening_s-window_start)<=tol,'changed clock origin')
      call make_layout(expected,id,box_identity(id),.false.)
      call require_fl(expected==layout,'recording does not match active descriptor')
      read(u,iostat=ios) h7
      if (ios/=0) call stop_all('truncated forcing header')
      call require_fl(all(h7==real([li,ls,nmap,ndep,id,merge(1,0,state_in/=''),0],rk)),'invalid forcing prefix')
      hdr=[id,nint(h7(6)),1]
      allocate(vinit(li),credit(npair+credit_extra),expected_credit(npair+credit_extra))
      allocate(msg(ls),r(len_reply()),receipt(len_reply()),sums(2*npair+17+ndep))
      read(u,iostat=ios) vinit,initial,expected_credit,mark
      if (ios/=0.or.mark/='COMMIT') call stop_all('incomplete opening transaction')
      call check_init(vinit)
      call require_fl(vinit(5)==window_dt,"changed biological timestep")
      call positions(ix,last,z)
      inquire(unit=u,pos=start_events,size=bytes)
      ! Pass zero checks the complete stream before the server owns a trial.
      sums=0
      do pass=0,merge(1,ncycle,identity)
         if (pass==1) then
            call handshake(1,id,expected)
            call MPI_Send(hdr,3,MPI_INTEGER,1,tag_init,MPI_COMM_WORLD,ierr)
            call MPI_Send(vinit,li,MPI_DOUBLE_PRECISION,1,tag_init,MPI_COMM_WORLD,ierr)
            call MPI_Recv(rr,11,MPI_DOUBLE_PRECISION,1,tag_reply,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
            call MPI_Recv(credit,size(credit),MPI_DOUBLE_PRECISION,1,tag_credit,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
            call decide(1,all(initial==rr).and.all(expected_credit==credit))
         end if
         offset=accepted_s-opening_s
         clock=opening_s
         pos=start_events
         base=first
         events=0
         cursor=1
         step_index=floor((opening_s+tol)/window_dt)+1
         do
            read(u,pos=pos,iostat=ios) tagcode,seq,ending,msg
            if (ios/=0) call stop_all('truncated recording or missing finish')
            if (tagcode==tag_step) then
               read(u,iostat=ios) receipt
               if (ios/=0) call stop_all('truncated receipt')
               events=events+1
               base=base+1
               at=origin+clock
               do while (cursor<size(record_times))
                  if (record_times(cursor+1)>at+tol) exit
                  cursor=cursor+1
               end do
               call require_fl(cursor<size(record_times),'event after end of operator')
               target=min(origin+step_index*window_dt,window_stop)
               call require_fl(msg(1)==clock.and.abs(origin+msg(ix)-record_times(cursor))<=tol.and. &
                  abs(at+msg(2)-min(target,record_times(cursor+1)))<=tol,'forcing gap or aggregated segment')
               if (at+msg(2)>=target-tol) step_index=step_index+1
               clock=msg(1)+msg(2)
               call require_fl(all(ieee_is_finite(receipt)).and.receipt(z+9)==seq.and.receipt(z-1)==0,'bad receipt')
            else
               call require_fl(any(tagcode==[tag_out,tag_save,tag_fin]).and.all(msg(2:)==0),'invalid control')
               if (tagcode==tag_out) call require_fl(msg(1)==clock,'output clock mismatch')
               if (tagcode==tag_fin) call require_fl(msg(1)==1,'invalid final save flag')
               if (tagcode==tag_save) call require_fl(msg(1)==seq,'save label mismatch')
            end if
            read(u,iostat=ios) mark
            if (ios/=0) call stop_all('missing commit')
            call require_fl(mark=='COMMIT'.and.seq==base.and.ending==clock,'event order or commit')
            inquire(unit=u,pos=pos)
            if (tagcode==tag_fin) then
               call require_fl(pos==bytes+1.and.events>0.and.abs(origin+clock-window_stop)<=tol,'bad final clock or length')
               exit
            end if
            if (tagcode==tag_step) then
               msg(1)=msg(1)+offset
               msg(ix)=msg(ix)+offset
               call check_request(msg,vinit(5))
               if (pass>0) then
                  sequence=sequence+1
                  call MPI_Send(sequence,1,MPI_INTEGER,1,tag_sequence,MPI_COMM_WORLD,ierr)
                  call MPI_Send(msg,ls,MPI_DOUBLE_PRECISION,1,tag_step,MPI_COMM_WORLD,ierr)
                  call recv_reply()
                  call decide(1,all(ieee_is_finite(r)).and.r(z+9)==sequence.and.r(z-1)==0.and. &
                     (pass>1.or.all(r==receipt)))
                  sums(:z-last)=sums(:z-last)+r(last+1:z)
                  if (msg(ix+3)>0) sums(z-last+1:)=sums(z-last+1:)+msg(7+nmap:6+nmap+ndep)
               end if
               accepted_s=msg(1)+msg(2)
            else if (pass>0) then
               if (tagcode==tag_out) msg(1)=accepted_s
               if (tagcode==tag_save) msg(1)=sequence
               call MPI_Send(msg,ls,MPI_DOUBLE_PRECISION,1,tagcode,MPI_COMM_WORLD,ierr)
               if (tagcode==tag_save) call control_ack()
            end if
         end do
         if (pass==0) accepted_s=opening_s
      end do
      close(u)
      call MPI_Send(msg,ls,MPI_DOUBLE_PRECISION,1,tag_fin,MPI_COMM_WORLD,ierr)
      call control_ack()
      write(*,'(a,*(es25.16e3,1x))') 'accepted harvest, return, dissolved and bypass amounts ',sums
   end subroutine

   subroutine control_ack()
      real(rk) :: ack
      call MPI_Recv(ack,1,MPI_DOUBLE_PRECISION,1,tag_reply,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
      call require_fl(ack==1,'control acknowledgement')
   end subroutine
