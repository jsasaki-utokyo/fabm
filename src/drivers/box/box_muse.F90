! Box driver for FABM: the MUSE bed on the benthic hook (muse-ersem-box; TB-FVCOM box-ersem/docs/muse_ersem_box.md).
! Rank 0 runs the box driver; rank b (1..nbox) holds the MUSE column under box b (box_muse_server). Per bed step rank 0
! sends each box's bottom-cell water (mapped species), temperature, salinity, bed PAR, the cell height and the
! deposition harvested from the receivers (which are emptied); it writes MUSE's water back and reconciles, per box and
! step, (1) the change of every mapped host variable against MUSE's exchange ledger and (2) every mapped conserved
! quantity: host total (water + receivers) + bed inventory (incl. the N2 removed) must not change.
module box_muse

   use mpi
   use netcdf
   use box_shared
   use box_fabm
   use box_muse_cfg
#ifdef FABM_BOX_MUSE_FLUFF
   use box_fluff_protocol
   use box_config, only: t_stop
   use ieee_arithmetic, only: ieee_is_finite
   use sed_fluff, only: fluff_validate_water
#endif
   use box_muse_server, only: muse_server_run
   use box_muse_recon, only: recon_scale, recon_terms   ! jsasaki 2026-11-22: near-anoxia: floored reconciliation scale
   use box_output, only: bud, it_bed, noclobber   ! jsasaki 2026-11-22: review r3 #3 (bed budget term), #1 (no-clobber)
   use box_config, only: ledger_harvest   ! jsasaki 2026-11-28: aggregation_sinking.md 5.2
   use box_operator, only: open_ero       ! jsasaki 2026-12-12: spring_t57.md 18.10

   implicit none

   private
   public muse_mpi_start, muse_init, muse_step, muse_output, muse_finish, muse_report, muse_extra_diagnostics, &
          muse_mpi_end, muse_clear_receivers, &   ! jsasaki 2026-11-22: review r1 #1
          muse_preflight, &                       ! jsasaki 2026-11-22: review r2 #2
          muse_mass_bed                           ! jsasaki 2026-11-22: review r4 #6

#ifdef FABM_BOX_MUSE_FLUFF
   public seal_checkpoint,select_fluff,initial_number,fluff_on,continuing,resume_geometry,water_checkpoint,save_columns, &
      checkpoint_unit,rejected,abort_segment,fluff_save_steps,sequence
   integer :: checkpoint_unit=0,omega_id=0,receipt_unit
   logical :: rejected=.false.
   real(rk), allocatable :: migration(:,:)
#endif
   integer :: comm = MPI_COMM_WORLD, myrank = 0, nproc = 1
   integer :: iwx(maxm) = 0, idx(maxm) = 0, idl(maxm) = 0, jdep(maxm) = 0, idpar = 0, iq(maxq) = 0, edep(maxm) = 0
   logical :: is_diag(maxm) = .false.
   real(rk) :: t_last = 0.0_rk, t0_run = 0.0_rk
   real(rk), allocatable :: bed_inv(:,:), bed_inv0(:,:), bed_exp(:,:), wacc(:,:), feox(:,:)   ! per box
   real(rk), allocatable :: bud_bed(:,:)        ! (nbox, ncq) change of the host totals in bed steps
   real(rk), allocatable :: bed_prev(:,:)       ! (7, nbox) bed totals after the previous bed step
   real(rk), allocatable :: mass_bed(:)         ! (numc) change of the host state masses in bed steps
   real(rk) :: max_res_map = 0.0_rk, max_res_cq = 0.0_rk
   integer(kind=8) :: n_bed_steps = 0
   integer :: nsplit_max = 0
   integer :: ires(maxm) = 0
   integer :: idkd = 0   ! jsasaki 2026-11-22: review r2 #6
   integer :: iqbook = 0   ! jsasaki 2026-11-22: review r3 #5: the conserved quantity of the booked diagnostic
   !---> jsasaki 2026-11-23: the reply's boundary block (sulfur_unification.md 4.3; bed_spinup.md 5.7)
   integer :: iso4b = 0                         ! host state receiving so4_book (book_so4)
   real(rk), allocatable :: bnd_cum(:,:)        ! (7, nbox) booked bed boundary ext_in - bur, cumulative (mmol m-2)
   real(rk), allocatable :: bnd_last(:,:)       ! (7, nbox) the same, of the current bed step
   real(rk) :: so4_book_sum = 0.0_rk            ! domain sulfate booked into the host (mmol S)
   !<--- jsasaki 2026-11-23
   real(rk) :: res_sum(maxm) = 0.0_rk           ! resuspended, domain (mmol)
   character(len=512) :: line
   ! Source-only fields reported by the legacy ledger and the opening receipt.
   character(len=16), parameter :: untransferred(14) = [character(len=16) :: 'H1_c', 'H2_c', 'Y3_c', 'Q17_c', 'Q17_n', &
      'Q17_p', 'G2_o', 'G3_c', 'K1_p', 'K3_n', 'K4_n', 'K_H2S_h', 'K_S0_e', 'ben_nit_G4n']

contains

#ifdef FABM_BOX_MUSE_FLUFF
#include "box_fluff_host.inc"
#include "box_fluff_checkpoint.inc"
#endif
   subroutine muse_mpi_start(cfg)
      ! MPI start; ranks >= 1 serve their bed column and stop here
      character(len=*), intent(in) :: cfg
      integer :: ierr
      character(len=pathlen) :: bcfg
      call MPI_Init(ierr)
      call MPI_Comm_rank(comm, myrank, ierr)
      call MPI_Comm_size(comm, nproc, ierr)
      if (myrank == 0) return
      call read_benthic_config(cfg, bcfg)
      call muse_server_run(comm, myrank, bcfg)
      call MPI_Finalize(ierr)
      stop
   end subroutine

   subroutine read_benthic_config(cfg, path)
      ! benthic_config of &box_run (the bed ranks need only this key)
      character(len=*), intent(in)  :: cfg
      character(len=*), intent(out) :: path
      character(len=2048) :: ln
      integer :: u, ios, i, j
      path = ''
      open (newunit=u, file=trim(cfg), status='old', action='read', iostat=ios)
      if (ios /= 0) call fatal('box_muse', 'cannot open '//trim(cfg))
      do
         read (u, '(a)', iostat=ios) ln
         if (ios /= 0) exit
         i = index(ln, 'benthic_config')
         if (i == 0) cycle
         if (index(adjustl(ln), '!') == 1) cycle
         j = index(ln(i:), '=')
         ln = adjustl(ln(i + j:))
         i = scan(ln, '''"')
         if (i == 0) cycle
         j = scan(ln(i + 1:), '''"')
         path = ln(i + 1:i + j - 1)
         exit
      end do
      close (u)
      if (len_trim(path) == 0) call fatal('box_muse', 'benthic_config not found in '//trim(cfg))
   end subroutine

   subroutine muse_extra_diagnostics(path, names)
      ! the host diagnostics the bed reads (bed PAR, diagnostic mapped water) must be computed: add them to the list
      character(len=*), intent(in)    :: path
      character(len=*), intent(inout) :: names(:)
      logical :: ok
      character(len=512) :: msg
      integer :: m
      call read_muse_cfg(path, ok, msg)
      if (.not. ok) call fatal('box_muse', trim(msg))
#ifdef FABM_BOX_MUSE_FLUFF
      if (fluff_on.and..not.any(names=='all')) call add('O3_Om_cal')
#endif
      if (any(names == 'all')) return
      if (len_trim(par_diag) > 0) call add(par_diag)
      if (len_trim(kd_diag) > 0) call add(kd_diag)   ! jsasaki 2026-11-22: review r2 #6
      if (len_trim(book_diag) > 0) call add(book_diag)   ! jsasaki 2026-11-22: review r3 #5
      do m = 1, nmap
         call add(map_water(m))     ! a state name is ignored by the diagnostic selection
      end do
   contains
      subroutine add(nm)
         character(len=*), intent(in) :: nm
         integer :: i
         if (any(names == nm)) return
         do i = 1, size(names)
            if (len_trim(names(i)) == 0) then
               names(i) = nm
               return
            end if
         end do
         call fatal('box_muse', 'output_diagnostics list full')
      end subroutine
   end subroutine

   ! jsasaki 2026-11-22: review r2 #2: new routine: before any output is opened, none of the run's output files exists
   ! (host NetCDF, every bed rank's flux.csv, the state and shadow files to be saved)
   subroutine muse_preflight(path, host_output)
      character(len=*), intent(in) :: path, host_output
      logical :: ok, ex
      character(len=512) :: msg
      character(len=1024) :: f
      integer :: b, k
      call read_muse_cfg(path, ok, msg)
      if (.not. ok) call fatal('box_muse', trim(msg))
      inquire (file=trim(host_output), exist=ex)
      if (ex) call fatal('box_muse', trim(host_output)//' exists: a muse-ersem-box run needs a new run directory')
      noclobber = .true.   ! jsasaki 2026-11-22: review r3 #1: the host NetCDF is created only if absent
      !---> jsasaki 2026-11-28: aggregation_sinking.md 5.2: the full receiver harvest per box (host bottom units, mg m-2),
      ! cumulative, as its own series for the reconciliation of the source ledger; defined before the output file is created
#ifdef FABM_BOX_MUSE_FLUFF
      if (fluff_on) then
         call bind_particles()
         harv_n=ndep+npair
         allocate(harv_name(harv_n),harv_units(harv_n),harv_cum(nbox,harv_n))
         harv_name(:ndep)=dep_pool(:ndep)
         do k=1,ndep
            harv_units(k)=trim(currency(index('cnp',dep_pool(k)(4:4))))//'/m^2'
         end do
         harv_name(ndep+1:)=pairs%collector
         harv_units(ndep+1:)=pairs%units
         harv_cum=0
         inquire(file=trim(out_dir)//'/ownership.txt',exist=ex)
         call require_fl(.not.ex,'ownership receipt already exists')
         if (state_out/='') then
            inquire(file=trim(state_out)//'/host.bin',exist=ex)
            call require_fl(.not.ex,'host checkpoint already exists')
            inquire(file=trim(state_out)//'/host.bin.sha256',exist=ex)
            call require_fl(.not.ex,'host checkpoint seal already exists')
         end if
      else
#endif
      if (ledger_harvest) then
         harv_n = ndep
         allocate(harv_name(harv_n), harv_units(harv_n), harv_cum(nbox, harv_n))
         harv_name = dep_pool(1:ndep)
         harv_units = 'n/a'
         do k = 1, harv_n
            do b = 1, n_bt
               if (model%bottom_state_variables(b)%name == dep_pool(k)) harv_units(k) = model%bottom_state_variables(b)%units
            end do
         end do
         harv_cum = 0.0_rk
      end if
      !<--- jsasaki 2026-11-28
#ifdef FABM_BOX_MUSE_FLUFF
      end if
#endif
      !---> jsasaki 2026-11-22: review r4 #2: a saved bed is loaded only after its manifest has been verified
      ! (muse/checkpoint_manifest.py verify writes STATEIN_VERIFIED, holding the verified directory, into the run dir)
      if (len_trim(state_in) > 0) then
         block
            integer :: u, ios
            character(len=1024) :: vdir
            open (newunit=u, file='STATEIN_VERIFIED', status='old', action='read', iostat=ios)
            if (ios /= 0) call fatal('box_muse', 'state_in '//trim(state_in)//' not verified: run '// &
               'muse/checkpoint_manifest.py verify in the run directory first (no STATEIN_VERIFIED)')
            read (u, '(a)', iostat=ios) vdir
            close (u)
            if (ios /= 0 .or. trim(vdir) /= trim(state_in)) &
               call fatal('box_muse', 'STATEIN_VERIFIED does not name state_in '//trim(state_in))
         end block
      end if
      !<--- jsasaki 2026-11-22
      do b = 1, nbox
         ! jsasaki 2026-11-22: review r3 #1: + run.log and coupling.csv of every bed rank
         do k = 1, 5
            select case (k)
            case (1); write (f, '(a,"/box_",i3.3,"/flux.csv")') trim(out_dir), b
            case (2); write (f, '(a,"/box_",i3.3,".state")') trim(state_out), b
            case (3); write (f, '(a,"/box_",i3.3,".shadow")') trim(state_out), b
            case (4); write (f, '(a,"/box_",i3.3,"/run.log")') trim(out_dir), b
            case (5); write (f, '(a,"/box_",i3.3,"/coupling.csv")') trim(out_dir), b
            end select
            if ((k == 2 .or. k == 3) .and. len_trim(state_out) == 0) cycle
            inquire (file=trim(f), exist=ex)
            if (ex) call fatal('box_muse', trim(f)//' exists: a muse-ersem-box run needs a new run directory')
         end do
      end do
   end subroutine

   ! jsasaki 2026-11-22: review r1 #1: new routine (the init file's bed stocks were harvested a second time)
   subroutine muse_clear_receivers(path)
      ! the deposition receivers hold no stock of their own with the MUSE bed: an init file's Q1/Q6/Q7/bL2 (ERSEM's bed
      ! stocks, which the bed ranks take over as MUSE's initial state) must not be harvested again as deposition
      ! (review r1 #1). Called right after the initial state is read, before any total or output is taken.
      character(len=*), intent(in) :: path
      logical :: ok
      character(len=512) :: msg
      integer :: m, j, b, jd
      real(rk) :: s
      call read_muse_cfg(path, ok, msg)
      if (.not. ok) call fatal('box_muse', trim(msg))
      do m = 1, ndep
         jd = 0
         do j = 1, n_bt
            if (model%bottom_state_variables(j)%name == dep_pool(m)) jd = j
         end do
         if (jd == 0) call fatal('box_muse', 'deposition pool '//trim(dep_pool(m))//' is not a host bottom state')
         s = 0.0_rk
         do b = 1, nbox
            s = s + cc(cell(kb(b), b), n_int + jd)*area(b)
            cc(cell(kb(b), b), n_int + jd) = 0.0_rk
         end do
         write (line, '(3a,es13.5,a)') 'MUSE bed: receiver ', trim(dep_pool(m)), ' emptied at the start (', s, &
            ' units*m2; the bed ranks hold the initial bed)'
         call logmsg(trim(line))
      end do
   end subroutine

   subroutine muse_init(path, t, dt_bed)
      character(len=*), intent(in) :: path
      real(rk),         intent(in) :: t, dt_bed
      logical :: ok
      character(len=512) :: msg
      integer :: m, j, b, q, ierr, st(MPI_STATUS_SIZE), hdr(3)   ! jsasaki 2026-11-23: bed_spinup.md 5.2: + replay flag (0 here)
      real(rk), allocatable :: v(:), oi(:,:)
      real(rk) :: inv(7)
#ifdef FABM_BOX_MUSE_FLUFF
      character(layout_size) :: layout
      real(rk), allocatable :: credits(:,:)
#endif
      real(rk) :: inv11(11), tr(4, nbox)   ! jsasaki 2026-11-22: review r2 #3
      character(len=64) :: suf

      call read_muse_cfg(path, ok, msg)
      if (.not. ok) call fatal('box_muse', trim(msg))
      if (len_trim(ero_file) > 0) call open_ero(trim(ero_file))   ! jsasaki 2026-12-12: spring_t57.md 18.10
      if (nproc /= nbox + 1) then
         write (msg, '(a,i0,a,i0)') 'benthic_model = muse needs nbox + 1 = ', nbox + 1, ' MPI ranks; running: ', nproc
         call fatal('box_muse', trim(msg))
      end if
      ! host variables of the mapped species: interior state, or interior diagnostic + the state receiving the change
      do m = 1, nmap
         iwx(m) = interior_index(map_water(m))
         is_diag(m) = iwx(m) == 0
         if (is_diag(m)) then
            idx(m) = diag_index(map_water(m))
            if (idx(m) == 0) call fatal('box_muse', 'no host state or diagnostic '//trim(map_water(m)))
            if (len_trim(map_delta(m)) == 0) call fatal('box_muse', trim(map_water(m))//' is a diagnostic: '// &
                                                         'map_delta must name the state that receives the change')
            idl(m) = interior_index(map_delta(m))
            if (idl(m) == 0) call fatal('box_muse', 'map_delta: no host state '//trim(map_delta(m)))
         else
            idl(m) = iwx(m)
            if (len_trim(map_delta(m)) > 0) call fatal('box_muse', 'map_delta is only for diagnostics: '// &
                                                       trim(map_water(m)))
         end if
      end do
      do m = 1, ndep
         jdep(m) = 0
         do j = 1, n_bt
            if (model%bottom_state_variables(j)%name == dep_pool(m)) jdep(m) = j
         end do
         if (jdep(m) == 0) call fatal('box_muse', 'deposition pool '//trim(dep_pool(m))//' is not a host bottom state')
         suf = dep_pool(m)(index(dep_pool(m), '_', back=.true.) + 1:)
         select case (trim(suf))
         case ('c'); edep(m) = 1
         case ('n'); edep(m) = 2
         case ('p'); edep(m) = 3
         case ('s'); edep(m) = 4
         case default; call fatal('box_muse', 'deposition pool '//trim(dep_pool(m))//' is not a c, n, p or s constituent')
         end select
      end do
      do m = 1, nres
         ires(m) = interior_index(res_water(m))
         if (ires(m) == 0) call fatal('box_muse', 'resuspension target '//trim(res_water(m))//' is not a host state')
      end do
      idpar = 0
      if (len_trim(par_diag) > 0) then
         idpar = diag_index(par_diag)
         if (idpar == 0) call fatal('box_muse', 'no host diagnostic '//trim(par_diag))
         ! jsasaki 2026-11-22: review r2 #6: the attenuation coefficient
         if (len_trim(kd_diag) > 0) then
            idkd = diag_index(kd_diag)
            if (idkd == 0) call fatal('box_muse', 'no host diagnostic '//trim(kd_diag))
         end if
      end if
      !---> jsasaki 2026-11-22: review r3 #5: the booked interior diagnostic and its conserved quantity
      if (len_trim(book_diag) > 0) then
         idiag_book = diag_index(book_diag)
         if (idiag_book == 0) call fatal('box_muse', 'no host diagnostic '//trim(book_diag))
         iqbook = 0
         do j = 1, ncq
            if (cq_names(j) == book_cq) iqbook = j
         end do
         if (iqbook == 0) call fatal('box_muse', 'book_cq: no conserved quantity '//trim(book_cq))
         book_rate_scale = book_scale
         allocate(book_acc(nbox), book_cum(nbox))
         book_acc = 0.0_rk; book_cum = 0.0_rk
         if (.not. record_fluxes) call fatal('box_muse', 'book_diag needs output_budgets = .true.')
      end if
      !<--- jsasaki 2026-11-22
      do q = 1, ncqm
         iq(q) = 0
         do j = 1, ncq
            if (cq_names(j) == cq_name(q)) iq(q) = j
         end do
         if (iq(q) == 0) call fatal('box_muse', 'no conserved quantity '//trim(cq_name(q)))
      end do

      !---> jsasaki 2026-11-23: sulfur_unification.md 4.3: the sulfate booking is all or nothing: book_so4 names a host
      ! interior state and total_reactive_sulfur is reconciled on element 5; a reactive-sulfur quantity without the
      ! booking (or the reverse) is a partial staging
      iso4b = 0
      if (len_trim(book_so4) > 0) then
         iso4b = interior_index(book_so4)
         if (iso4b == 0) call fatal('box_muse', 'book_so4: '//trim(book_so4)//' is not a host interior state')
         if (.not. any(cq_name(1:ncqm) == 'total_reactive_sulfur' .and. cq_element(1:ncqm) == 5)) &
            call fatal('box_muse', 'book_so4 needs cq_name total_reactive_sulfur with cq_element 5')
      else if (any(cq_names(1:ncq) == 'total_reactive_sulfur')) then
         call fatal('box_muse', 'the host has total_reactive_sulfur (isw_law = 1) but book_so4 is empty')
      end if
      !<--- jsasaki 2026-11-23

      ! per-box initial bed from ERSEM's benthic state (or the namelist values)
      allocate(oi(noi, nbox))
      oi = -1.0_rk
      if (len_trim(bed_init_file) > 0 .and. len_trim(state_in) == 0) call read_bed_init(bed_init_file, oi)

      allocate(bed_inv(7, nbox), bed_inv0(7, nbox), bed_exp(4, nbox), wacc(nmap, nbox), feox(2, nbox))
      allocate(bud_bed(nbox, ncq), mass_bed(numc))
      bed_exp = 0.0_rk; wacc = 0.0_rk; feox = 0.0_rk; bud_bed = 0.0_rk; mass_bed = 0.0_rk
      allocate(bnd_cum(7, nbox), bnd_last(7, nbox)); bnd_cum = 0.0_rk; bnd_last = 0.0_rk   ! jsasaki 2026-11-23
#ifdef FABM_BOX_MUSE_FLUFF
      if (fluff_on) then
         allocate(credits(npair+credit_extra,nbox),bed_prev(7,nbox))
         if (continuing) then
            call ledger_checkpoint(.false.)
         else
            origin=t
         end if
         call require_fl(abs(t-window_start)<=time_tol.and.dt_bed==window_dt.and. &
            abs(t_stop-window_stop)<=time_tol,'preflight clock')
         call stage_ownership(oi)
         do b=1,nbox
            call handshake(b,b,layout)
         end do
      end if
#endif
      allocate(v(len_init()))
      do b = 1, nbox
         hdr = [b, merge(1, 0, len_trim(state_in) > 0), 0]   ! jsasaki 2026-11-23: bed_spinup.md 5.2: not a replay
         v(1) = vol(kb(b), b)/area(b)
         v(2) = temp(kb(b), b)
         v(3) = salt(kb(b), b)
         v(4) = bed_par(b)
         v(5) = dt_bed
         do m = 1, nmap
            v(5 + m) = host_value(m, b)*map_scale(m)
         end do
         v(5 + nmap + 1:5 + nmap + noi) = oi(:, b)
#ifdef FABM_BOX_MUSE_FLUFF
         if (fluff_on) then
            v(6+nmap+noi:)=[migration(:,b),real(ownership,rk)]
            call check_init(v)
         end if
#endif
         call MPI_Send(hdr, 3, MPI_INTEGER, b, tag_init, comm, ierr)   ! jsasaki 2026-11-23: bed_spinup.md 5.2
         call MPI_Send(v, len_init(), MPI_DOUBLE_PRECISION, b, tag_init, comm, ierr)
      end do
      do b = 1, nbox
         ! jsasaki 2026-11-22: review r2 #3: + the C, N, P, Si transferred from ERSEM (the initialisation ledger)
         call MPI_Recv(inv11, 11, MPI_DOUBLE_PRECISION, b, tag_reply, comm, st, ierr)
#ifdef FABM_BOX_MUSE_FLUFF
         if (fluff_on) call MPI_Recv(credits(:,b),size(credits,1),MPI_DOUBLE_PRECISION,b,tag_credit,comm,st,ierr)
#endif
         bed_inv(:, b) = inv11(1:7)
         tr(:, b) = inv11(8:11)
      end do
      !---> jsasaki 2026-11-22: review r2 #3: the initialisation ledger, before the coupled budget's baseline
#ifdef FABM_BOX_MUSE_FLUFF
      if (fluff_on) then
         call accept_opening(credits,tr)
         call report_constructor(tr,credits(npair+5:,:))
      else
#endif
         call report_constructor(tr,bed_inv)
#ifdef FABM_BOX_MUSE_FLUFF
      end if
#endif
      !<--- jsasaki 2026-11-22
#ifdef FABM_BOX_MUSE_FLUFF
      if (fluff_on) then
         if (.not.continuing) then
            bed_inv0=bed_inv
            bed_prev=bed_cur_all()
         end if
         t_last=t
         t0_run=origin
      else
#endif
      bed_inv0 = bed_inv
      allocate(bed_prev(7, nbox))
      bed_prev = bed_cur_all()
      t_last = t
      t0_run = t
#ifdef FABM_BOX_MUSE_FLUFF
      end if
#endif
      call logmsg('MUSE bed: one column per box on MPI ranks 1..nbox; configuration '//trim(path))
      do m = 1, nmap
         if (is_diag(m)) then
            write (line, '(4a,es13.6,2a)') '  map ', trim(map_species(m)), ' <-> ', trim(map_water(m)), map_scale(m), &
               '  increment to ', trim(map_delta(m))
         else
            write (line, '(4a,es13.6)') '  map ', trim(map_species(m)), ' <-> ', trim(map_water(m)), map_scale(m)
         end if
         call logmsg(trim(line))
      end do
      do m = 1, ndep
#ifdef MUSE_GCLASS
         ! jsasaki 2026-12-14: keep all four targets on the same internal record.
         write (line, '(3a,es13.6,a,*(1x,a8,f6.3))') '  deposition ', trim(dep_pool(m)), ' x', dep_scale(m), ' ->', &
#else
         write (line, '(3a,es13.6,a,3(1x,a8,f6.3))') '  deposition ', trim(dep_pool(m)), ' x', dep_scale(m), ' ->', &
#endif
            (dep_species(j, m), dep_fraction(j, m), j = 1, maxt)
         call logmsg(trim(line))
      end do
      write (line, '(a,7es12.4)') '  bed inventories at the start, domain (mmol): C N P Si S Fe Ca', &
         (sum(bed_inv(j, :)*area), j = 1, 7)
      call logmsg(trim(line))
   end subroutine

   ! Use the same pre-migration inventory for domain, box and source ledgers.
   subroutine report_constructor(tr,opening)
      real(rk), intent(in) :: tr(4,nbox),opening(7,nbox)
      integer :: j,b
      if (all(tr >= 0.0_rk)) then
         call logmsg('MUSE bed: initialisation ledger, domain (mmol): C N P Si transferred from ERSEM; MUSE start; '// &
                     'difference (MUSE analytic pore water and minerals)')
         write (line, '(2x,a,4es13.5)') 'transferred ', (sum(tr(j, :)*area), j = 1, 4)
         call logmsg(trim(line))
         write (line, '(2x,a,4es13.5)') 'MUSE start  ', (sum(opening(j, :)*area), j = 1, 4)
         call logmsg(trim(line))
         write (line, '(2x,a,4es13.5)') 'difference  ', (sum((opening(j, :) - tr(j, :))*area), j = 1, 4)
         call logmsg(trim(line))
         do b = 1, nbox
            write (line, '(a,i3,a,4es13.5)') '  box ', b, ' difference (mmol m-2) C N P Si', opening(1:4, b) - tr(:, b)
            call logmsg(trim(line))
         end do
         if (len_trim(bed_init_file) > 0) call report_untransferred(bed_init_file)
         ! jsasaki 2026-11-22: review r3 #7: the net adjustment against the full ERSEM bed, per element
         if (len_trim(bed_init_file) > 0 .and. any(len_trim(src_name) > 0)) &
            call report_source_ledger(bed_init_file, tr, opening)
      end if
   end subroutine

   subroutine read_bed_init(path, oi)
      ! ERSEM benthic states (box) -> MUSE initial values: mg C -> mmol C; Q7 to MUSE's om_init route
      character(len=*), intent(in)    :: path
      real(rk),         intent(inout) :: oi(noi, nbox)
      integer :: ncid, i
      real(rk) :: a(nbox)
      real(rk), parameter :: cm = 1.0_rk/12.011_rk
      call nc(nf90_open(trim(path), nf90_nowrite, ncid), 'open '//trim(path))
#ifdef FABM_BOX_MUSE_FLUFF
      if (fluff_on) call require_unpacked(ncid)
#endif
      do i = 1, noi
         select case (trim(oi_name(i)))
         case ('q6_c');     if (get('Q6_c')) oi(i, :) = a*cm
         case ('q6_n');     if (get('Q6_n')) oi(i, :) = a
         case ('q6_p');     if (get('Q6_p')) oi(i, :) = a
         case ('q6_s');     if (get('Q6_s')) oi(i, :) = a
         case ('q6_pen');   if (get('Q6_pen_depth_c')) oi(i, :) = a
         case ('q6_n_pen'); if (get('Q6_pen_depth_n')) oi(i, :) = a
         case ('q6_p_pen'); if (get('Q6_pen_depth_p')) oi(i, :) = a
         case ('q6_s_pen'); if (get('Q6_pen_depth_s')) oi(i, :) = a
         case ('q7_c');     if (get('Q7_c')) oi(i, :) = a*cm
         case ('q7_n');     if (get('Q7_n')) oi(i, :) = a
         case ('q7_p');     if (get('Q7_p')) oi(i, :) = a
         case ('q7_pen');   if (get('Q7_pen_depth_c')) oi(i, :) = a
         case ('q7_n_pen'); if (get('Q7_pen_depth_n')) oi(i, :) = a
         case ('q7_p_pen'); if (get('Q7_pen_depth_p')) oi(i, :) = a
         case ('q1_c');     if (get('Q1_c')) oi(i, :) = a*cm
         case ('q1_n');     if (get('Q1_n')) oi(i, :) = a
         case ('q1_p');     if (get('Q1_p')) oi(i, :) = a
         case ('bl2_c');    if (get('bL2_c')) oi(i, :) = a*cm
         case ('si_inv');   if (get('K5_s')) oi(i, :) = a
         case ('y2_c');     if (get('Y2_c')) oi(i, :) = a*cm
         case ('y4_c');     if (get('Y4_c')) oi(i, :) = a*cm
         end select
      end do
      call nc(nf90_close(ncid), 'close '//trim(path))
      call logmsg('MUSE bed: initial organic matter, Si and fauna per box from ERSEM states in '//trim(path))
   contains
      logical function get(nm)
         character(len=*), intent(in) :: nm
         integer :: iv
         get = nf90_inq_varid(ncid, nm, iv) == nf90_noerr
         if (.not. get) then
            call logmsg('  (not in the file: '//nm//'; the MUSE namelist value is kept)')
            return
         end if
         call nc(nf90_get_var(ncid, iv, a), 'read '//nm)
      end function
   end subroutine

   ! jsasaki 2026-11-22: review r2 #3: new routine: ERSEM bed stocks of the init file that MUSE does not take over
   ! (their own units x m2, domain totals); they leave the system at the start by design (MUSE's analytic start)
   subroutine report_untransferred(path)
      character(len=*), intent(in) :: path
      character(len=16), parameter :: nm(*) = untransferred
      integer :: ncid, iv, i
      real(rk) :: a(nbox)
      call nc(nf90_open(trim(path), nf90_nowrite, ncid), 'open '//trim(path))
      call logmsg('MUSE bed: ERSEM bed stocks in the init file not taken over (units*m2; MUSE starts these from its '// &
                  'analytic profiles or without them):')
      do i = 1, size(nm)
         if (nf90_inq_varid(ncid, trim(nm(i)), iv) /= nf90_noerr) cycle
         call nc(nf90_get_var(ncid, iv, a), 'read '//trim(nm(i)))
         write (line, '(4x,a16,es13.5)') nm(i), sum(a*area)
         call logmsg(trim(line))
      end do
      call nc(nf90_close(ncid), 'close '//trim(path))
   end subroutine

   ! jsasaki 2026-11-22: review r4 #6: new function: the change of state variable j in the bed steps (domain)
   real(rk) function muse_mass_bed(j)
      integer, intent(in) :: j
      muse_mass_bed = 0.0_rk
      if (allocated(mass_bed)) muse_mass_bed = mass_bed(j)
   end function

   ! jsasaki 2026-11-22: review r3 #7: new routine: the initialisation ledger per element against the full ERSEM bed of
   ! the init file (src_name x src_weight -> mmol m-2 of element src_elem): source, transferred to MUSE, discarded
   ! (source - transferred), MUSE additions (MUSE start - transferred), net adjustment (MUSE start - source)
   subroutine report_source_ledger(path, tr, inv)
      character(len=*), intent(in) :: path
      real(rk),         intent(in) :: tr(4, nbox), inv(7, nbox)
      character(len=2), parameter :: el(4) = ['C ', 'N ', 'P ', 'Si']
      integer :: ncid, iv, i, e, b
      real(rk) :: a(nbox), src(4, nbox)
      src = 0.0_rk
      call nc(nf90_open(trim(path), nf90_nowrite, ncid), 'open '//trim(path))
      do i = 1, maxsrc
         if (len_trim(src_name(i)) == 0) cycle
         if (src_elem(i) < 1 .or. src_elem(i) > 4) &
            call fatal('box_muse', 'src_elem of '//trim(src_name(i))//' not in 1..4')
         if (nf90_inq_varid(ncid, trim(src_name(i)), iv) /= nf90_noerr) &
            call fatal('box_muse', 'src_name '//trim(src_name(i))//' not in '//trim(path))
         call nc(nf90_get_var(ncid, iv, a), 'read '//trim(src_name(i)))
         src(src_elem(i), :) = src(src_elem(i), :) + real(src_weight(i), rk)*a
      end do
      call nc(nf90_close(ncid), 'close '//trim(path))
      ! jsasaki 2026-11-22: review r4 #5: 'active' = the bed stocks; ERSEM's record of exported N2 is reported below
      call logmsg('MUSE bed: initialisation ledger against the active ERSEM bed stocks of the init file, per element: '// &
                  'source, transferred to MUSE, discarded (source - transferred), MUSE additions (start - '// &
                  'transferred), net adjustment (start - source)')
      do e = 1, 4
         write (line, '(a,a2,a,5es14.6)') 'init_ledger domain ', el(e), ' (mmol)', sum(src(e, :)*area), &
            sum(tr(e, :)*area), sum((src(e, :) - tr(e, :))*area), sum((inv(e, :) - tr(e, :))*area), &
            sum((inv(e, :) - src(e, :))*area)
         call logmsg(trim(line))
      end do
      do b = 1, nbox
         do e = 1, 4
            write (line, '(a,i3,1x,a2,a,5es14.6)') 'init_ledger box', b, el(e), ' (mmol m-2)', src(e, b), tr(e, b), &
               src(e, b) - tr(e, b), inv(e, b) - tr(e, b), inv(e, b) - src(e, b)
            call logmsg(trim(line))
         end do
      end do
      !---> jsasaki 2026-11-22: review r4 #5: ERSEM's total_nitrogen also counts its historical N2 record (ben_nit_G4n);
      ! it is not a bed stock (the MUSE bed starts without it), so it is reported with the net N adjustment against
      ! ERSEM's full total_nitrogen aggregate: start - (active source + historical N2)
      if (len_trim(src_n2_name) > 0) then
         call nc(nf90_open(trim(path), nf90_nowrite, ncid), 'open '//trim(path))
         if (nf90_inq_varid(ncid, trim(src_n2_name), iv) /= nf90_noerr) &
            call fatal('box_muse', 'src_n2_name '//trim(src_n2_name)//' not in '//trim(path))
         call nc(nf90_get_var(ncid, iv, a), 'read '//trim(src_n2_name))
         call nc(nf90_close(ncid), 'close '//trim(path))
         a = real(src_n2_weight, rk)*a
         call logmsg('MUSE bed: N against ERSEM''s full total_nitrogen: historical N2 record '//trim(src_n2_name)// &
                     ' (not taken over), full source (active + N2), net adjustment (start - full source)')
         write (line, '(a,3es14.6)') 'init_ledger_n2 domain (mmol)', sum(a*area), sum((src(2, :) + a)*area), &
            sum((inv(2, :) - src(2, :) - a)*area)
         call logmsg(trim(line))
         do b = 1, nbox
            write (line, '(a,i3,a,3es14.6)') 'init_ledger_n2 box', b, ' (mmol m-2)', a(b), src(2, b) + a(b), &
               inv(2, b) - src(2, b) - a(b)
            call logmsg(trim(line))
         end do
      end if
      !<--- jsasaki 2026-11-22
   end subroutine

   subroutine muse_step(t)
      ! one bed step from t_last to t (s, model time), for every box
      real(rk), intent(in) :: t
      integer :: b, m, q, e, ierr, st(MPI_STATUS_SIZE), req(nbox)
      real(rk), allocatable :: v(:,:), r(:,:)
      real(rk) :: tot0(nbox, ncq), tot1(nbox, ncq), m0(numc), m1(numc), w0(nmap, nbox), dt, amt, dw, de, sc
      real(rk) :: fo0(2), dbed
      real(rk) :: cum   ! jsasaki 2026-11-22: near-anoxia: cumulative ledger magnitude for the reconciliation floor
      integer :: jt; real(rk) :: c_old   ! jsasaki 2026-11-22: review r4 #7
#ifdef FABM_BOX_MUSE_FLUFF
      if (fluff_on) then
         call exchange_segment(t)
         return
      end if
#endif
      dt = t - t_last
      if (dt <= 0.0_rk) return
      ! diagnostics (TA, bed PAR) of the accepted state
      call refresh_outputs(t)
      call compute_totals(cc, tot0)
      call state_mass(cc, m0)
      allocate(v(len_step(), nbox), r(len_reply(), nbox))
      do b = 1, nbox
         v(1, b) = t_last - t0_run
         v(2, b) = dt
         v(3, b) = vol(kb(b), b)/area(b)
         v(4, b) = temp(kb(b), b)
         v(5, b) = salt(kb(b), b)
         v(6, b) = bed_par(b)
         do m = 1, nmap
            w0(m, b) = host_value(m, b)*map_scale(m)
            v(6 + m, b) = w0(m, b)
         end do
         do m = 1, ndep
            amt = cc(cell(kb(b), b), n_int + jdep(m))
            if (harv_n > 0) harv_cum(b, m) = harv_cum(b, m) + amt   ! jsasaki 2026-11-28: aggregation_sinking.md 5.2
            v(6 + nmap + m, b) = amt*dep_scale(m)
            cc(cell(kb(b), b), n_int + jdep(m)) = 0.0_rk
         end do
         v(7 + nmap + ndep, b) = erosion_rate(b)
         ! jsasaki 2026-11-22: review r2 #7: the forcing record of this bed step (T, S, PAR, stress)
         v(8 + nmap + ndep, b) = rec_time(current_rec) - t0_run
         call MPI_Isend(v(:, b), len_step(), MPI_DOUBLE_PRECISION, b, tag_step, comm, req(b), ierr)
      end do
      do b = 1, nbox
         call MPI_Recv(r(:, b), len_reply(), MPI_DOUBLE_PRECISION, b, tag_reply, comm, st, ierr)
      end do
      call MPI_Waitall(nbox, req, MPI_STATUSES_IGNORE, ierr)
      do b = 1, nbox
         if (r(2*nmap + 15, b) < 0.5_rk) then
            write (line, '(a,i0)') 'non-finite MUSE state in box ', b
            call fatal('box_muse', trim(line))
         end if
         nsplit_max = max(nsplit_max, nint(r(2*nmap + 14, b)))
         fo0 = feox(:, b)
         feox(:, b) = r(2*nmap + 12:2*nmap + 13, b)
         do m = 1, nmap
            ! the host water: a state takes MUSE's value; a diagnostic's change goes to its receiving state
            jt = merge(idl(m), iwx(m), is_diag(m))       ! jsasaki 2026-11-22: review r4 #7
            c_old = cc(cell(kb(b), b), jt)                ! jsasaki 2026-11-22: review r4 #7
            if (is_diag(m)) then
               cc(cell(kb(b), b), idl(m)) = cc(cell(kb(b), b), idl(m)) + (r(m, b) - w0(m, b))/map_scale(m)
            else
               cc(cell(kb(b), b), iwx(m)) = r(m, b)/map_scale(m)
            end if
            ! reconciliation 1: water change * height = MUSE's exchange (+ the Fe2 oxidation's O2 and TA in the water)
            ! jsasaki 2026-11-22: review r4 #7: the change actually applied to the host state (for TA: its receiver
            ! O3_bioalk), not the reply
            dw = (cc(cell(kb(b), b), jt) - c_old)*map_scale(m)*vol(kb(b), b)/area(b)
            !---> jsasaki 2026-11-22: near-anoxia (muse_ersem_box.md 9.3; review codex_recon r1): de and the magnitude of
            ! the ledger operands that form it (box_muse_recon%recon_terms, tested); the scale has a floor at the
            ! ledger's numerical resolution, so a tiny cell content no longer turns round-off of the cumulative ledger
            ! into a failure. The allowance is max(check_tol * max(|c| h, |de|), 64 eps cum): the relative test as
            ! before, never tighter than the ledger resolution
            if (trim(map_species(m)) == 'O2') then
               call recon_terms(r(nmap + m, b), wacc(m, b), feox(1, b), fo0(1), de, cum)
            else if (trim(map_species(m)) == 'TA') then
               call recon_terms(r(nmap + m, b), wacc(m, b), feox(2, b), fo0(2), de, cum)
            else
               call recon_terms(r(nmap + m, b), wacc(m, b), 0.0_rk, 0.0_rk, de, cum)
            end if
            sc = recon_scale(abs(r(m, b))*vol(kb(b), b)/area(b), de, cum, real(check_tol, rk))
            !<--- jsasaki 2026-11-22
            max_res_map = max(max_res_map, abs(dw - de)/sc)
            if (abs(dw - de)/sc > check_tol) then
               write (line, '(a,i0,2a,3es14.6)') 'box ', b, ': mapped water change differs from the MUSE exchange: ', &
                  trim(map_species(m)), dw, de, abs(dw - de)/sc
               call fatal('box_muse', trim(line))
            end if
            wacc(m, b) = r(nmap + m, b)
         end do
         bed_inv(:, b) = r(2*nmap + 1:2*nmap + 7, b)
         ! resuspended matter into the bottom cell (mmol m-2 -> host units per m3)
         do m = 1, nres
            cc(cell(kb(b), b), ires(m)) = cc(cell(kb(b), b), ires(m)) + &
               r(2*nmap + 15 + m, b)*res_scale(m)*area(b)/vol(kb(b), b)
            res_sum(m) = res_sum(m) + r(2*nmap + 15 + m, b)*area(b)
         end do
         bed_exp(:, b) = r(2*nmap + 8:2*nmap + 11, b)
         !---> jsasaki 2026-11-23: the boundary block (one booking routine; sulfur_unification.md 4.3, bed_spinup.md
         ! 5.7): so4_book into the receiving state of the bottom cell (mmol S m-2 / cell height), ext_in - bur into the
         ! bed boundary account (zero until the bed spin-up design fills them); before the reconciliation below
         call book_block(b, r(off_blk() + 1:off_blk() + nblk, b))
         !<--- jsasaki 2026-11-23
      end do
      call compute_totals(cc, tot1)
      call state_mass(cc, m1)
      bud_bed = bud_bed + (tot1 - tot0)
      if (allocated(bud)) bud(:, :, it_bed) = bud_bed   ! jsasaki 2026-11-22: review r3 #3
      mass_bed = mass_bed + (m1 - m0)
      ! reconciliation 2: host total + bed inventory (+ N2 removed) unchanged across the step, per box and quantity
      do q = 1, ncqm
         e = cq_element(q)
         do b = 1, nbox
            dbed = bed_total(e, b) - bed_prev(e, b)
            dbed = dbed - bnd_step(e, b)   ! jsasaki 2026-11-23: booked bed boundary (ext_in - bur), zero when off
            sc = max(abs(tot0(b, iq(q))), abs(bed_total(e, b)*area(b)), tiny(1.0_rk))
            max_res_cq = max(max_res_cq, abs(tot1(b, iq(q)) - tot0(b, iq(q)) + dbed*area(b))/sc)
            if (abs(tot1(b, iq(q)) - tot0(b, iq(q)) + dbed*area(b))/sc > check_tol) then
               write (line, '(a,i0,2a,3es14.6)') 'box ', b, ': bed step does not conserve ', trim(cq_name(q)), &
                  tot1(b, iq(q)) - tot0(b, iq(q)), dbed*area(b), abs(tot1(b, iq(q)) - tot0(b, iq(q)) + dbed*area(b))/sc
               call fatal('box_muse', trim(line))
            end if
         end do
      end do
      bed_prev = bed_cur_all()
      n_bed_steps = n_bed_steps + 1
      t_last = t
   end subroutine

   !---> jsasaki 2026-11-23: the reply's boundary block (sulfur_unification.md 4.3; bed_spinup.md 5.7)
   subroutine book_block(b, blk)
      integer, intent(in) :: b
      real(rk), intent(in) :: blk(nblk)
      if (iso4b > 0) then
         cc(cell(kb(b), b), iso4b) = cc(cell(kb(b), b), iso4b) + blk(1)*area(b)/vol(kb(b), b)
         so4_book_sum = so4_book_sum + blk(1)*area(b)
      end if
      bnd_last(:, b) = blk(2:8) - blk(9:15)
      bnd_cum(:, b) = bnd_cum(:, b) + bnd_last(:, b)
   end subroutine

   real(rk) function bnd_step(e, b)
      ! the booked bed boundary of the current step (ext_in - bur, mmol m-2)
      integer, intent(in) :: e, b
      bnd_step = bnd_last(e, b)
   end function
   !<--- jsasaki 2026-11-23

   real(rk) function bed_total(e, b)
      ! the bed's element inventory incl. what left through the shadow water (N2 removed; S, Ca supplied are external)
      integer, intent(in) :: e, b
      bed_total = bed_inv(e, b)
      if (e == 2) bed_total = bed_total + bed_exp(1, b)
   end function

   function bed_cur_all() result(a)
      real(rk) :: a(7, nbox)
      integer :: e, b
      do b = 1, nbox
         do e = 1, 7
            a(e, b) = bed_total(e, b)
         end do
      end do
   end function

   subroutine muse_output(t)
      real(rk), intent(in) :: t
      integer :: b, ierr
      real(rk), allocatable :: v(:)
      allocate(v(len_step()))
      v = 0.0_rk
      v(1) = t - t0_run
      do b = 1, nbox
#ifdef FABM_BOX_MUSE_FLUFF
         if (fluff_on) v(1)=accepted_s
#endif
         call MPI_Send(v, len_step(), MPI_DOUBLE_PRECISION, b, tag_out, comm, ierr)
      end do
   end subroutine

   subroutine muse_finish(save)
      logical, intent(in) :: save
      integer :: b, ierr
      real(rk), allocatable :: v(:)
      allocate(v(len_step()))
      v = 0.0_rk
      if (save) v(1) = 1.0_rk
      do b = 1, nbox
         call MPI_Send(v, len_step(), MPI_DOUBLE_PRECISION, b, tag_fin, comm, ierr)
      end do
      ! every bed rank confirms (state saved, files closed) before MPI ends
      do b = 1, nbox
         call MPI_Recv(v, 1, MPI_DOUBLE_PRECISION, b, tag_reply, comm, MPI_STATUS_IGNORE, ierr)
      end do
      call MPI_Finalize(ierr)
   end subroutine

   subroutine muse_mpi_end()
      ! the end of a run without the MUSE bed (one rank)
      integer :: ierr
      call MPI_Finalize(ierr)
   end subroutine

   subroutine muse_report(tot_start, tot_end, tr_all, sk_all, bio_all, bnd_all, sfc_all, rep_all)
      ! the domain budget with the bed: host totals + bed (incl. N2 removed) against the driver's terms
      ! jsasaki 2026-11-22: review r1 #5: also against the independently booked terms (boundary, surface, repair)
      real(rk), intent(in) :: tot_start(ncq), tot_end(ncq), tr_all(ncq), sk_all(ncq), bio_all(ncq)
      real(rk), intent(in) :: bnd_all(ncq), sfc_all(ncq), rep_all(ncq)
      integer :: q, e
      real(rk) :: b0, b1, start, res
      real(rk) :: bk   ! jsasaki 2026-11-22: review r3 #5
      write (line, '(a,i0,a,es10.3,a,es10.3,a,i0)') 'MUSE bed: ', n_bed_steps, ' bed steps; per-step reconciliation, '// &
         'largest relative mismatch: mapped water ', max_res_map, ', conserved quantities ', max_res_cq, &
         '; largest MUSE split count ', nsplit_max
      call logmsg(trim(line))
      call logmsg('MUSE bed: shadow water totals, domain (mmol): N2 removed (N), SO4 supplied (S), Ca supplied, '// &
                  'Fe2 returned as Fe(III)')
      write (line, '(2x,4es14.6)') (sum(bed_exp(e, :)*area), e = 1, 4)
      call logmsg(trim(line))
      !---> jsasaki 2026-11-23: the boundary block, reported only when used (the legacy log is unchanged)
      if (iso4b > 0) then
         write (line, '(a,es14.6)') 'MUSE bed: sulfate booked into '//trim(book_so4)//', domain (mmol S): ', so4_book_sum
         call logmsg(trim(line))
      end if
      if (any(bnd_cum /= 0.0_rk)) then
         write (line, '(a,7es14.6)') 'MUSE bed: booked bed boundary ext_in - bur by element, domain (mmol):', &
            (sum(bnd_cum(e, :)*area), e = 1, 7)
         call logmsg(trim(line))
      end if
      !<--- jsasaki 2026-11-23
      if (nres > 0) then
         write (line, '(a,*(1x,a,es14.6))') 'MUSE bed: resuspended to the water, domain (mmol):', &
            (trim(res_species(e))//'->'//trim(res_water(e)), res_sum(e), e = 1, nres)
         call logmsg(trim(line))
      end if
      call logmsg('conserved quantities with the MUSE bed (domain, units*m3): host start, host end, bed start, bed end '// &
                  '(incl. N2 removed), bed-step change of the host, closure residual (relative to the start total)')
      do q = 1, ncqm
         e = cq_element(q)
         b0 = sum(bed_inv0(e, :)*area)
         b1 = sum(bed_cur_all_e(e)*area)
         start = tot_start(iq(q))
         ! end - start = transport (incl. boundary) + sinking + bio + bed-step change; the bed's change cancels the last
         res = (tot_end(iq(q)) + b1) - (start + b0) - (tr_all(iq(q)) + sk_all(iq(q)) + bio_all(iq(q)))
         res = res - sum(bnd_cum(e, :)*area)   ! jsasaki 2026-11-23: booked bed boundary (zero when off)
         write (line, '(2x,a24,6es14.6)') cq_name(q), start, tot_end(iq(q)), b0, b1, sum(bud_bed(:, iq(q))), &
            res/max(abs(start + b0), tiny(1.0_rk))
         call logmsg(trim(line))
      end do
      !---> jsasaki 2026-11-22: review r1 #5: the independent closure. Booked terms: the transport boundary (river,
      ! OBC, P-E, volume corrections), the surface exchange (air-sea CO2), the repairs. The remainder is the net
      ! interior source of the pelagic processes, which is zero for P and Si and for C beside air-sea, and for N is
      ! the pelagic denitrification (not booked by ERSEM)
      call logmsg('MUSE bed: independent closure (domain, units*m3): host+bed change, boundary, surface, repair, '// &
                  'booked interior source, remainder, remainder relative to the start total')
      ! jsasaki 2026-11-22: review r3 #5: + the booked interior diagnostic (e.g. pelagic denitrification for N)
      do q = 1, ncqm
         e = cq_element(q)
         b0 = sum(bed_inv0(e, :)*area)
         b1 = sum(bed_cur_all_e(e)*area)
         start = tot_start(iq(q))
         bk = 0.0_rk
         if (iqbook > 0 .and. iqbook == iq(q)) bk = sum(book_cum)
         res = (tot_end(iq(q)) + b1) - (start + b0) - bnd_all(iq(q)) - sfc_all(iq(q)) - rep_all(iq(q)) - bk
         res = res - sum(bnd_cum(e, :)*area)   ! jsasaki 2026-11-23: booked bed boundary (zero when off)
         write (line, '(a,a24,7es14.6)') 'independent ', cq_name(q), (tot_end(iq(q)) + b1) - (start + b0), &
            bnd_all(iq(q)), sfc_all(iq(q)), rep_all(iq(q)), bk, res, res/max(abs(start + b0), tiny(1.0_rk))
         call logmsg(trim(line))
      end do
      !<--- jsasaki 2026-11-22
   contains
      function bed_cur_all_e(e) result(a)
         integer, intent(in) :: e
         real(rk) :: a(nbox)
         integer :: b
         do b = 1, nbox
            a(b) = bed_total(e, b)
         end do
      end function
   end subroutine

   ! --------------------------------------------------------------------------------------------------------------
   real(rk) function host_value(m, b)
      integer, intent(in) :: m, b
      real(rk), pointer :: p(:,:)
      if (is_diag(m)) then
         p => model%get_interior_diagnostic_data(idx(m))
         if (.not. associated(p)) call fatal('box_muse', 'diagnostic '//trim(map_water(m))//' is not computed')
         host_value = p(kb(b), b)
      else
         host_value = cc(cell(kb(b), b), iwx(m))
      end if
   end function

   real(rk) function erosion_rate(b)
      ! ERSEM benthic_erosion: v_er = M max(0, tau/rho - v_cr^2) / (1000 (1 - porosity) rho_grain) * 86400 (m d-1)
      integer, intent(in) :: b
      real(rk) :: r
      erosion_rate = 0.0_rk
      if (nres == 0) return
      r = rho(kb(b), b)
      if (r < 500.0_rk) r = 1000.0_rk + r     ! sigma-type density anomaly (as main.F90)
      if (ero_active) then
         ! jsasaki 2026-12-12: spring_t57.md 18.10: the node-averaged excess of the combined stress, threshold applied offline
         erosion_rate = er_m*tau_exc(b)/r/(1000.0_rk*(1.0_rk - er_porosity)*2650.0_rk)*86400.0_rk
      else
         erosion_rate = er_m*max(0.0_rk, taub(b)/r - er_vcr**2)/(1000.0_rk*(1.0_rk - er_porosity)*2650.0_rk)*86400.0_rk
      end if
   end function

   real(rk) function bed_par(b)
      integer, intent(in) :: b
      real(rk), pointer :: p(:,:)
      bed_par = 0.0_rk
      if (idpar == 0) return
      p => model%get_interior_diagnostic_data(idpar)
      if (.not. associated(p)) call fatal('box_muse', 'diagnostic '//trim(par_diag)//' is not computed')
      bed_par = max(p(kb(b), b), 0.0_rk)
      !---> jsasaki 2026-11-22: review r2 #6: ERSEM's parEIR is the layer mean (light_iop.F90:90); the bed sees the
      ! flux at the lower face, E_mean x / expm1(x) with x = Kd h
      if (idkd > 0) then
         block
            real(rk), pointer :: q(:,:)
            real(rk) :: x
            q => model%get_interior_diagnostic_data(idkd)
            if (.not. associated(q)) call fatal('box_muse', 'diagnostic '//trim(kd_diag)//' is not computed')
            x = max(q(kb(b), b), 0.0_rk)*vol(kb(b), b)/area(b)
            if (x > 1.0e-8_rk) bed_par = bed_par*x/expm1_(x)
         end block
      end if
      !<--- jsasaki 2026-11-22
   end function

   ! jsasaki 2026-11-22: review r2 #6: exp(x) - 1 without cancellation for small x
   real(rk) function expm1_(x)
      real(rk), intent(in) :: x
      if (abs(x) < 1.0e-5_rk) then
         expm1_ = x*(1.0_rk + 0.5_rk*x)
      else
         expm1_ = exp(x) - 1.0_rk
      end if
   end function

   integer function diag_index(name)
      character(len=*), intent(in) :: name
      integer :: j
      diag_index = 0
      do j = 1, size(model%interior_diagnostic_variables)
         if (model%interior_diagnostic_variables(j)%name == name) diag_index = j
      end do
   end function

   subroutine nc(status, where)
      integer,          intent(in) :: status
      character(len=*), intent(in) :: where
      if (status /= nf90_noerr) call fatal('box_muse', trim(where)//': '//trim(nf90_strerror(status)))
   end subroutine

end module box_muse
