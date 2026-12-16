! Replay driver of the MUSE bed (TB-FVCOM box-ersem docs/bed_spinup.md section 5.2; jsasaki 2026-11-23, new file).
! Rank 0 replays a recording (muse_out/box_NNN/forcing.bin, written by the bed server with rec_forcing) to one bed
! column on rank 1, which runs the unchanged box_muse_server. Two modes:
!   identity : every recorded event (init, steps, outputs, final save flag) in its recorded order, once (gate G1);
!   cycles   : the recorded steps repeated ncycle times with the step and output clocks offset by the recorded span
!              per cycle, optional aggregation of agg consecutive steps (durations and deposition summed, the other
!              fields time-weighted), the first fix_days days of deposition replaced by the mean of the following
!              fix_ref days (the water-IC settling pulse; spin-up only), outputs every out_dt_d days, a save at every
!              cycle end (tag_save, label = cycle number) and at the listed days of the cycles (label 1000 n + k),
!              and a final save.
! Namelist &replay in the file given as the first argument. The bed configuration (state_in, state_out, out_dir,
! bed_box_dir) comes from the MUSE namelist file muse_cfg as for the coupled run.
program box_muse_replay
   use mpi
   use box_muse_cfg, only: mrk, read_muse_cfg, len_init, len_step, len_reply, nmap, ndep, tag_init, tag_step, &
                           tag_out, tag_fin, tag_reply, tag_save
#ifdef FABM_BOX_MUSE_FLUFF
   use box_fluff_protocol
   use box_muse_cfg, only: fluff_on,continuing,npair,state_in
#endif
   use box_muse_server, only: muse_server_run
   implicit none
   integer, parameter :: rk = mrk, maxsave = 64
   character(len=1024) :: muse_cfg = '', recording = '', mode = 'cycles', arg = ''
   integer :: box = 0, ncycle = 1, agg = 1, fix_days = 0, fix_ref = 11, nsave = 0
   real(rk) :: out_dt_d = 1._rk, save_days(maxsave) = -1._rk
   logical :: have_state = .true.
#ifdef FABM_BOX_MUSE_FLUFF
   character(1024) :: host_config='box.nml'
   namelist /replay/ host_config
#endif
   namelist /replay/ muse_cfg, recording, mode, box, ncycle, agg, fix_days, fix_ref, out_dt_d, save_days, have_state
   integer :: ierr, rank, nproc, u, ios, hdr(3), ls, li, n, i, j, k, nst, c, nev
   real(rk) :: h7(7), tag, t_first, span, t_off, t_end_step, next_out, dsum, w
   real(rk), allocatable :: vinit(:), ev(:, :), evtag(:), steps(:, :), msg(:), r(:), dep_mean(:)
   logical :: ok
   character(len=512) :: emsg

   call MPI_Init(ierr)
   call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
   call MPI_Comm_size(MPI_COMM_WORLD, nproc, ierr)
   if (nproc /= 2) call stop_all('box_muse_replay: run with exactly 2 ranks')
   call get_command_argument(1, arg)
   if (len_trim(arg) == 0) arg = 'replay.nml'
   open(newunit=u, file=trim(arg), status='old', action='read', iostat=ios)
   if (ios /= 0) call stop_all('box_muse_replay: cannot open '//trim(arg))
   read(u, nml=replay, iostat=ios); close(u)
   if (ios /= 0) call stop_all('box_muse_replay: namelist &replay in '//trim(arg))
   if (rank == 1) then
      call muse_server_run(MPI_COMM_WORLD, rank, trim(muse_cfg))
      call MPI_Finalize(ierr)
      stop
   end if

   ! rank 0: the recording
   ! jsasaki 2026-12-14: forcing.bin carries one amount per dep_pool, before splitting. Both replay
   ! modes use the server's dep_species and fractions, so the header is independent of the bed width.
   call read_muse_cfg(trim(muse_cfg), ok, emsg)
   if (.not. ok) call stop_all('box_muse_replay: '//trim(emsg))
   li = len_init(); ls = len_step()
   open(newunit=u, file=trim(recording), access='stream', form='unformatted', status='old', action='read', iostat=ios)
   if (ios /= 0) call stop_all('box_muse_replay: cannot open '//trim(recording))
#ifdef FABM_BOX_MUSE_FLUFF
   if (fluff_on) then
      call replay_fluff()
      write(*,'(a)') 'box_muse_replay: done'
      call MPI_Finalize(ierr)
      stop
   end if
#endif
   read(u, iostat=ios) h7
   if (ios /= 0 .or. nint(h7(1)) /= li .or. nint(h7(2)) /= ls .or. nint(h7(3)) /= nmap .or. nint(h7(4)) /= ndep) &
      call stop_all('box_muse_replay: the recording does not match the MUSE configuration (message lengths)')
   allocate(vinit(li)); read(u) vinit
   nev = 0
   allocate(ev(ls, 200000), evtag(200000))
   do
      read(u, iostat=ios) tag
      if (ios /= 0) exit
      nev = nev + 1
      if (nev > size(evtag)) call stop_all('box_muse_replay: too many recorded events')
      evtag(nev) = tag
      read(u, iostat=ios) ev(:, nev)
      if (ios /= 0) call stop_all('box_muse_replay: truncated recording')
   end do
   close(u)
   if (nev == 0 .or. nint(evtag(nev)) /= tag_fin) call stop_all('box_muse_replay: the recording has no final event')
   allocate(r(len_reply()))

   if (trim(mode) == 'identity') then
      hdr = [nint(h7(5)), nint(h7(6)), 1]
      if (box > 0) hdr(1) = box
      call send_init()
      do i = 1, nev
         select case (nint(evtag(i)))
         case (tag_step)
            call MPI_Send(ev(:, i), ls, MPI_DOUBLE_PRECISION, 1, tag_step, MPI_COMM_WORLD, ierr)
            call recv_reply()
         case (tag_out)
            call MPI_Send(ev(:, i), ls, MPI_DOUBLE_PRECISION, 1, tag_out, MPI_COMM_WORLD, ierr)
         case (tag_fin)
            call MPI_Send(ev(:, i), ls, MPI_DOUBLE_PRECISION, 1, tag_fin, MPI_COMM_WORLD, ierr)
            call MPI_Recv(r(1:1), 1, MPI_DOUBLE_PRECISION, 1, tag_reply, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
         end select
      end do
   else if (trim(mode) == 'cycles') then
      if (box <= 0 .or. ncycle < 1 .or. agg < 1) call stop_all('box_muse_replay: box, ncycle, agg must be >= 1')
      nsave = count(save_days >= 0._rk)
      ! the recorded steps, aggregated
      nst = count(nint(evtag(1:nev)) == tag_step)
      allocate(steps(ls, nst)); j = 0
      do i = 1, nev
         if (nint(evtag(i)) == tag_step) then
            j = j + 1; steps(:, j) = ev(:, i)
         end if
      end do
      t_first = steps(1, 1)
      span = steps(1, nst) + steps(2, nst) - t_first
      ! the settling correction: deposition of the steps starting within fix_days days replaced by the mean deposition
      ! per second of the steps within the following fix_ref days
      if (fix_days > 0) then
         allocate(dep_mean(ndep)); dep_mean = 0._rk; dsum = 0._rk
         do j = 1, nst
            w = (steps(1, j) - t_first) / 86400._rk
            if (w >= fix_days .and. w < fix_days + fix_ref) then
               dep_mean = dep_mean + steps(7 + nmap:6 + nmap + ndep, j); dsum = dsum + steps(2, j)
            end if
         end do
         if (dsum <= 0._rk) call stop_all('box_muse_replay: no steps in the settling reference window')
         dep_mean = dep_mean / dsum
         do j = 1, nst
            if ((steps(1, j) - t_first) / 86400._rk < fix_days) steps(7 + nmap:6 + nmap + ndep, j) = dep_mean * steps(2, j)
         end do
      end if
      hdr = [box, merge(1, 0, have_state), 1]
      call send_init()
      allocate(msg(ls))
      do c = 1, ncycle
         t_off = (c - 1) * span
         next_out = t_first + t_off + out_dt_d * 86400._rk
         k = 1
         j = 1
         do while (j <= nst)
            n = min(agg, nst - j + 1)
            call aggregate(j, n, msg)
            msg(1) = msg(1) + t_off
            msg(8 + nmap + ndep) = msg(8 + nmap + ndep) + t_off
            call MPI_Send(msg, ls, MPI_DOUBLE_PRECISION, 1, tag_step, MPI_COMM_WORLD, ierr)
            call recv_reply()
            t_end_step = msg(1) + msg(2)
            if (out_dt_d > 0._rk .and. t_end_step >= next_out - 1._rk) then
               call MPI_Send(msg, ls, MPI_DOUBLE_PRECISION, 1, tag_out, MPI_COMM_WORLD, ierr)
               next_out = next_out + out_dt_d * 86400._rk
            end if
            do i = 1, nsave
               if (abs(t_end_step - (t_first + t_off + save_days(i) * 86400._rk)) < 0.5_rk * msg(2)) then
                  msg(1) = real(1000 * c + i, rk)
                  call MPI_Send(msg, ls, MPI_DOUBLE_PRECISION, 1, tag_save, MPI_COMM_WORLD, ierr)
                  msg(1) = t_end_step - msg(2)
               end if
            end do
            j = j + n
         end do
         msg(1) = real(c, rk)
         call MPI_Send(msg, ls, MPI_DOUBLE_PRECISION, 1, tag_save, MPI_COMM_WORLD, ierr)
      end do
      msg(1) = 1._rk
      call MPI_Send(msg, ls, MPI_DOUBLE_PRECISION, 1, tag_fin, MPI_COMM_WORLD, ierr)
      call MPI_Recv(r(1:1), 1, MPI_DOUBLE_PRECISION, 1, tag_reply, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
   else
      call stop_all('box_muse_replay: mode must be identity or cycles')
   end if
   write(*, '(a)') 'box_muse_replay: done'
   call MPI_Finalize(ierr)

contains
#ifdef FABM_BOX_MUSE_FLUFF
#include "box_fluff_replay.inc"
#endif

   subroutine send_init()
      real(rk) :: rr(11)
      call MPI_Send(hdr, 3, MPI_INTEGER, 1, tag_init, MPI_COMM_WORLD, ierr)
      call MPI_Send(vinit, li, MPI_DOUBLE_PRECISION, 1, tag_init, MPI_COMM_WORLD, ierr)
      call MPI_Recv(rr, 11, MPI_DOUBLE_PRECISION, 1, tag_reply, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
   end subroutine

   subroutine recv_reply()
      call MPI_Recv(r, size(r), MPI_DOUBLE_PRECISION, 1, tag_reply, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
      if (r(2*nmap + 15) < 0.5_rk) call stop_all('box_muse_replay: the bed returned a non-finite state')
   end subroutine

   ! n consecutive recorded steps from j as one message: start and record time of the first, summed duration and
   ! deposition, time-weighted height, T, S, PAR, mapped water and erosion velocity (n = 1: the record itself)
   subroutine aggregate(j0, nn, m)
      integer,  intent(in)  :: j0, nn
      real(rk), intent(out) :: m(:)
      integer :: q
      real(rk) :: dt
      if (nn == 1) then
         m = steps(:, j0)
         return
      end if
      m = 0._rk
      dt = sum(steps(2, j0:j0 + nn - 1))
      m(1) = steps(1, j0); m(2) = dt
      do q = j0, j0 + nn - 1
         m(3:6 + nmap) = m(3:6 + nmap) + steps(3:6 + nmap, q) * steps(2, q) / dt
         m(7 + nmap:6 + nmap + ndep) = m(7 + nmap:6 + nmap + ndep) + steps(7 + nmap:6 + nmap + ndep, q)
         m(7 + nmap + ndep) = m(7 + nmap + ndep) + steps(7 + nmap + ndep, q) * steps(2, q) / dt
      end do
      m(8 + nmap + ndep) = steps(8 + nmap + ndep, j0)
   end subroutine

   subroutine stop_all(s)
      character(len=*), intent(in) :: s
      write(*, '(a)') trim(s)
      call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
   end subroutine
end program
