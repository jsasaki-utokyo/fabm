   ! A continuation reads the envelope before any IC field or water geometry.
   subroutine resume_geometry(t)
      use box_operator, only: record_of_time
      real(rk), intent(in) :: t
      integer :: dims(2),cursor
      open(newunit=checkpoint_unit,file=trim(state_in)//'/host.bin',status='old',access='stream',form='unformatted')
      call restart_header(checkpoint_unit,.false.,state_in)
      read(checkpoint_unit) dims,cursor
      call require_fl(all(dims==[nlayer,nbox]).and.abs(t-origin-accepted_s)<=time_tol.and. &
         cursor==record_of_time(t),'checkpoint geometry or start clock')
      allocate(vol(nlayer,nbox))
      read(checkpoint_unit) vol
      call require_fl(all(ieee_is_finite(vol)).and.all(vol>=0),'checkpoint volume')
   end subroutine

   subroutine water_checkpoint(writing)
      logical, intent(in) :: writing
      integer :: dims(4),u
      u=checkpoint_unit
      if (writing) then
         write(u) n_int,n_bt,n_sf,ncq,cc
      else
         read(u) dims
         call require_fl(all(dims==[n_int,n_bt,n_sf,ncq]),'host state layout')
         read(u) cc
         call require_fl(check_finite_used(cc)==0,'invalid host checkpoint')
      end if
   end subroutine

   subroutine ledger_checkpoint(writing)
      logical, intent(in) :: writing
      integer :: dims(4),u
      u=checkpoint_unit
      if (writing) then
         write(u) harv_n,led_n,led_hz_n,led_face_n
         write(u) harv_cum,led_cum,led_hz_cum,led_face_cum
         if (allocated(book_cum)) write(u) book_cum
         write(u) bed_inv0,bed_exp,bed_prev,wacc,feox,bud_bed,mass_bed,bnd_cum,bnd_last,so4_book_sum, &
            max_res_map,max_res_cq,n_bed_steps,nsplit_max
      else
         read(u) dims
         call require_fl(all(dims==[harv_n,led_n,led_hz_n,led_face_n]),'ledger width')
         read(u) harv_cum,led_cum,led_hz_cum,led_face_cum
         if (allocated(book_cum)) read(u) book_cum
         read(u) bed_inv0,bed_exp,bed_prev,wacc,feox,bud_bed,mass_bed,bnd_cum,bnd_last,so4_book_sum, &
            max_res_map,max_res_cq,n_bed_steps,nsplit_max
         call require_fl(n_bed_steps==sequence.and.all(ieee_is_finite(wacc)).and.all(ieee_is_finite(feox)).and. &
            all(ieee_is_finite(harv_cum)),'invalid ledger checkpoint')
      end if
   end subroutine

   subroutine save_columns(finish)
      use box_operator, only: record_of_time
      logical, intent(in) :: finish
      real(rk), allocatable :: request(:)
      real(rk) :: ack
      integer :: i,tag,ierr
      character(1100) :: directory
      allocate(request(len_step()),source=0._rk)
      directory=state_out
      tag=tag_fin
      request(1)=1
      if (.not.finish) then
         call require_fl(sequence<=999999.and.state_out/='','invalid save label or directory')
         tag=tag_save
         request(1)=sequence
         write(directory,'(a,"/save_",i6.6)') trim(state_out),sequence
      end if
      do i=1,nbox
         call MPI_Send(request,len_step(),MPI_DOUBLE_PRECISION,i,tag,comm,ierr)
      end do
      do i=1,nbox
         call MPI_Recv(ack,1,MPI_DOUBLE_PRECISION,i,tag_reply,comm,MPI_STATUS_IGNORE,ierr)
         call require_fl(ack==1,'column save failed')
      end do
      if (directory=='') return
      open(newunit=checkpoint_unit,file=trim(directory)//'/host.bin',status='new',form='unformatted',access='stream')
      call restart_header(checkpoint_unit,.true.,directory)
      write(checkpoint_unit) nlayer,nbox,record_of_time(t_last),vol
      call water_checkpoint(.true.)
      call ledger_checkpoint(.true.)
   end subroutine

   ! Write the completeness receipt only after the last budget record is closed.
   subroutine seal_checkpoint(unit)
      integer, intent(in) :: unit
      character(1200) :: path
      integer :: u
      inquire(unit=unit,name=path)
      close(unit)
      call require_fl(path(len_trim(path)-7:)=='host.bin','unexpected checkpoint name')
      open(newunit=u,file=trim(path)//'.sha256',status='new')
      write(u,'(a)') sha256(path)
      close(u)
   end subroutine

   subroutine abort_segment()
      call decide(nbox,.false.)
   end subroutine
