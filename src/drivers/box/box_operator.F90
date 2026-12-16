! Box driver for FABM: reader of the box operator NetCDF (contract: box-ersem/docs/box_operator_format.md, v1).
! All flows in the file are time integrals over each record (m3); they are converted to rates (m3 s-1) here and
! stored in slot order (see box_shared). Records are read one at a time when the simulation enters them.
module box_operator

   use netcdf
   use box_shared

   implicit none

   private
   public open_operator, load_record, record_of_time, close_operator, max_volume_drift, nvol_checks, &
          read_initial_volume, check_volume_drift

   integer :: ncid = -1, ncid_x = -1
   !---> jsasaki 2026-11-28: aggregation_sinking.md 5.2: optional shear file (the boxtool shear sidecar)
   integer :: ncid_s = -1, id_ssq = -1, id_seps = -1
   public open_shear
   !<--- jsasaki 2026-11-28
   ! jsasaki 2026-12-12: TB-FVCOM box-ersem spring_t57.md 18.10: optional excess-stress file of the MUSE resuspension
   integer :: ncid_e = -1, id_exc = -1
   public open_ero
   ! jsasaki 2026-12-12: spring_t57.md 18.11: optional bed excess file of the settled phytoplankton (ERSEM phyto_bed)
   integer :: ncid_f = -1, id_fex = -1
#ifdef FABM_BOX_MUSE_FLUFF
   real(rk) :: excess_fill
#endif
   public open_bed_excess
   integer :: id_vol, id_qab, id_qba, id_wup, id_wdn, id_kc, id_qriv, id_qpe, id_temp, id_salt, id_rho
   integer :: id_swrad, id_wind, id_taub, id_tair, id_pair, id_hx = -1
   ! jsasaki 2026-11-22: review r1 #8: optional q_wctol, q_handover (boxtool 0.2); -1 when absent
   integer :: id_wctol = -1, id_hand = -1
   logical :: hx_per_record = .false.
   real(rk) :: max_volume_drift = 0.0_rk
   integer  :: nvol_checks = 0
   integer  :: last_checked = -1   ! jsasaki 2026-11-22: review r1 #1
   ! jsasaki 2026-11-22: box-ersem M5: HDF5 chunk cache per variable (bytes) for the operator and exchange files
   integer, parameter :: op_cache_bytes = 256*1024*1024

contains

   subroutine check(status, where)
      integer,          intent(in) :: status
      character(len=*), intent(in) :: where
      if (status /= nf90_noerr) call fatal('box_operator', trim(where)//': '//trim(nf90_strerror(status)))
   end subroutine

   integer function dimlen(id, name)
      integer,          intent(in) :: id
      character(len=*), intent(in) :: name
      integer :: dimid
      call check(nf90_inq_dimid(id, name, dimid), 'dimension '//name)
      call check(nf90_inquire_dimension(id, dimid, len=dimlen), 'dimension '//name)
   end function

   integer function varid(id, name)
      integer,          intent(in) :: id
      character(len=*), intent(in) :: name
      call check(nf90_inq_varid(id, name, varid), 'variable '//name)
   end function

   subroutine open_operator(path, exchange_path)
#ifdef FABM_BOX_MUSE_FLUFF
      use box_muse_cfg, only: fluff_on,particle_cfg
#endif
      character(len=*), intent(in) :: path, exchange_path
      integer :: l, b, i, ios, nd, dimids(2), ndummy
      integer, allocatable :: itmp(:), lsig(:,:,:)
      character(len=256) :: units
      character(len=64) :: datestr
      logical :: ok
      character(len=:), allocatable :: cnames(:)
      integer :: strdim, iv, xtype
      real(rk) :: dt

      ! jsasaki 2026-11-22: box-ersem M5 profile: boxtool writes deflated chunks of ~4400 records; with the default
      ! 1 MB chunk cache every record read decompressed whole chunks again (~0.3 s per record, 95 % of a year run)
      call check(nf90_open(path, nf90_nowrite, ncid, cache_size=op_cache_bytes, cache_nelems=1009, &
                 cache_preemption=0.75), 'open '//trim(path))
#ifdef FABM_BOX_MUSE_FLUFF
      if (fluff_on) then
         call require_unpacked(ncid,[character(8)::'time','box_name','kbot','area','volume','temp','salt','swrad'])
         if (particle_cfg%erosion=='stress') call require_unpacked(ncid,['taub'])
      end if
#endif
      nbox   = dimlen(ncid, 'box')
      nlayer = dimlen(ncid, 'layer')
      nlink  = dimlen(ncid, 'link')
      nriver = dimlen(ncid, 'river')
      nrec   = dimlen(ncid, 'rec')
      if (dimlen(ncid, 'time') /= nrec + 1) call fatal('open_operator', 'time must have rec+1 values')
      if (dimlen(ncid, 'iface') /= nlayer + 1) call fatal('open_operator', 'iface must have layer+1 values')
      ncell = nbox*nlayer

      allocate(kbot(nbox), kb(nbox), area(nbox), lon(nbox), lat(nbox), depth_mean(nbox))
      call check(nf90_get_var(ncid, varid(ncid, 'kbot'), kbot), 'kbot')
      call check(nf90_get_var(ncid, varid(ncid, 'area'), area), 'area')
      call check(nf90_get_var(ncid, varid(ncid, 'lon'), lon), 'lon')
      call check(nf90_get_var(ncid, varid(ncid, 'lat'), lat), 'lat')
      call check(nf90_get_var(ncid, varid(ncid, 'depth_mean'), depth_mean), 'depth_mean')
      do b = 1, nbox
         if (kbot(b) < 1 .or. kbot(b) > nlayer) call fatal('open_operator', 'kbot out of range')
         if (.not. area(b) > 0.0_rk) call fatal('open_operator', 'box area must be positive')
      end do
      kb = nlayer + 1 - kbot

      allocate(link_a(nlink), link_ka(nlink), link_b(nlink), link_kb(nlink), itmp(nlink))
      call check(nf90_get_var(ncid, varid(ncid, 'link_box_a'), link_a), 'link_box_a')
      call check(nf90_get_var(ncid, varid(ncid, 'link_layer_a'), itmp), 'link_layer_a')
      link_ka = nlayer + 1 - itmp
      call check(nf90_get_var(ncid, varid(ncid, 'link_box_b'), link_b), 'link_box_b')
      call check(nf90_get_var(ncid, varid(ncid, 'link_layer_b'), itmp), 'link_layer_b')
      link_kb = nlayer + 1 - itmp
      nobc = count(link_b == 0)
      allocate(obc_link(nobc))
      i = 0
      do l = 1, nlink
         if (link_a(l) < 1 .or. link_a(l) > nbox) call fatal('open_operator', 'link_box_a out of range')
         if (link_ka(l) < kb(link_a(l)) .or. link_ka(l) > nlayer) call fatal('open_operator', 'link_layer_a below the bed')
         if (link_b(l) /= 0) then
            if (link_b(l) < 1 .or. link_b(l) > nbox) call fatal('open_operator', 'link_box_b out of range')
            if (link_kb(l) < kb(link_b(l)) .or. link_kb(l) > nlayer) call fatal('open_operator', 'link_layer_b below the bed')
            if (link_b(l) == link_a(l) .and. link_kb(l) == link_ka(l)) call fatal('open_operator', 'self link')
         else
            i = i + 1
            obc_link(i) = l
            link_kb(l) = 0
         end if
      end do

      allocate(river_box(nriver), river_name(nriver))
      if (nriver > 0) then
         call check(nf90_get_var(ncid, varid(ncid, 'river_box'), river_box), 'river_box')
         if (any(river_box < 1 .or. river_box > nbox)) call fatal('open_operator', 'river_box out of range')
         do i = 1, nriver
            write (river_name(i), '(a,i0)') 'river_', i
         end do
         ios = nf90_inq_varid(ncid, 'river_name', iv)
         if (ios == nf90_noerr) then
            ios = nf90_inquire_variable(ncid, iv, xtype=xtype, ndims=nd, dimids=dimids)
            if (xtype == nf90_char .and. nd == 2) then
               call check(nf90_inquire_dimension(ncid, dimids(1), len=strdim), 'river_name')
               allocate(character(len=strdim) :: cnames(nriver))
               call check(nf90_get_var(ncid, iv, cnames), 'river_name')
               do i = 1, nriver
                  river_name(i) = ''
                  do l = 1, min(strdim, len(river_name(i)))
                     if (cnames(i)(l:l) == char(0)) exit
                     river_name(i)(l:l) = cnames(i)(l:l)
                  end do
               end do
            end if
         end if
      end if

      ! sigma ranges are informational only; read to validate the file
      allocate(lsig(2, nlayer, nbox))
      call check(nf90_get_var(ncid, varid(ncid, 'layer_sigma'), lsig), 'layer_sigma')

      allocate(rec_time(nrec + 1))
      call check(nf90_get_var(ncid, varid(ncid, 'time'), rec_time), 'time')
      do i = 1, nrec
         if (.not. rec_time(i+1) > rec_time(i)) call fatal('open_operator', 'time must increase strictly')
      end do
      units = ''
      call check(nf90_get_att(ncid, varid(ncid, 'time'), 'units', units), 'time:units')
      time_units = units
      i = index(units, 'since')
      if (index(units, 'seconds') /= 1 .or. i == 0) &
         call fatal('open_operator', 'time:units must be "seconds since YYYY-MM-DD hh:mm:ss", got "'//trim(units)//'"')
      datestr = adjustl(units(i+5:))
      call parse_datetime(datestr, ref_year, ref_month, ref_day, ref_seconds, ok)
      if (.not. ok) call fatal('open_operator', 'cannot parse reference date in time:units "'//trim(units)//'"')

      id_vol  = varid(ncid, 'volume')
      id_qab  = varid(ncid, 'q_ab')
      id_qba  = varid(ncid, 'q_ba')
      id_wup  = varid(ncid, 'w_up')
      id_wdn  = varid(ncid, 'w_down')
      id_kc   = varid(ncid, 'kcond')
      if (nriver > 0) id_qriv = varid(ncid, 'q_river')
      id_qpe  = varid(ncid, 'q_pe')
      id_temp = varid(ncid, 'temp')
      id_salt = varid(ncid, 'salt')
      id_rho  = varid(ncid, 'rho')
      id_swrad = varid(ncid, 'swrad')
      id_wind = varid(ncid, 'wind')
      id_taub = varid(ncid, 'taub')
      id_tair = varid(ncid, 'tair')
      id_pair = varid(ncid, 'pair')
      ! jsasaki 2026-11-22: review r1 #8: volume corrections q_wctol, q_handover are mandatory budget terms of the
      ! format (2026-11-22); an operator without them is refused (its volumes would not close)
      id_wctol = varid(ncid, 'q_wctol')
      id_hand = varid(ncid, 'q_handover')
      ! jsasaki 2026-11-22: review r1 #1: tolerance from the floating-point spacing of the operator times
      time_tol = 64.0_rk*spacing(max(abs(rec_time(1)), abs(rec_time(nrec+1)), 1.0_rk))

      allocate(rq_ab(nlink), rq_ba(nlink), rh_exch(nlink))
      allocate(rw_up(max(1,nlayer-1), nbox), rw_dn(max(1,nlayer-1), nbox), rkc(max(1,nlayer-1), nbox))
      allocate(rq_river(nlayer, max(1,nriver)), rq_pe(nbox))
      ! jsasaki 2026-11-22: review r1 #8: volume corrections, zero when the operator has none
      allocate(rq_wctol(nbox), rq_hand(nlayer, nbox))
      rq_wctol = 0.0_rk
      rq_hand = 0.0_rk
      allocate(temp(nlayer, nbox), salt(nlayer, nbox), rho(nlayer, nbox))
      allocate(swrad(nbox), wind(nbox), taub(nbox), tair(nbox), pair(nbox), sst(nbox))
      allocate(vol_file(nlayer, nbox))
      rh_exch = 0.0_rk
      rq_river = 0.0_rk

      ! optional paired exchange conductances
      if (len_trim(exchange_path) > 0) then
         ! jsasaki 2026-11-22: box-ersem M5: chunk cache as for the operator
         call check(nf90_open(exchange_path, nf90_nowrite, ncid_x, cache_size=op_cache_bytes, cache_nelems=1009, &
                    cache_preemption=0.75), 'open '//trim(exchange_path))
         if (dimlen(ncid_x, 'link') /= nlink) call fatal('open_operator', 'exchange file: link dimension differs')
         id_hx = varid(ncid_x, 'h_exch')
         call check(nf90_inquire_variable(ncid_x, id_hx, ndims=nd), 'h_exch')
         if (nd == 1) then
            ! constant conductance, m3 s-1
            hx_per_record = .false.
            call check(nf90_get_var(ncid_x, id_hx, rh_exch), 'h_exch')
         else if (nd == 2) then
            ! per record, time integral (m3), same records as the operator
            hx_per_record = .true.
            if (dimlen(ncid_x, 'rec') /= nrec) call fatal('open_operator', 'exchange file: rec dimension differs')
         else
            call fatal('open_operator', 'h_exch must have dims (link) [m3 s-1] or (rec, link) [m3]')
         end if
         if (.not. hx_per_record) then
            if (any(rh_exch < 0.0_rk)) call fatal('open_operator', 'h_exch must be >= 0')
         end if
      end if
      ndummy = 0
   end subroutine open_operator

   !---> jsasaki 2026-11-28: aggregation_sinking.md 5.2 and I-G5: the shear file must carry the operator's record clock
   ! (every boundary time bit equal, the same time units), box count and order (names, when both files have them) and
   ! layer count; the two moments are read per record in load_record (piecewise constant per record, no extrapolation)
   subroutine open_shear(path)
      character(len=*), intent(in) :: path
      real(rk), allocatable :: ts(:), to(:)
      character(len=256) :: us, uo
      character(len=:), allocatable :: nm_s(:), nm_o(:)
      integer :: strdim_s, strdim_o, iv_s, iv_o, ios_s, ios_o, dimids(2), b
      logical :: names_ok

      call check(nf90_open(path, nf90_nowrite, ncid_s, cache_size=op_cache_bytes, cache_nelems=1009, &
                 cache_preemption=0.75), 'open '//trim(path))
      if (dimlen(ncid_s, 'rec') /= nrec .or. dimlen(ncid_s, 'box') /= nbox .or. dimlen(ncid_s, 'layer') /= nlayer) &
         call fatal('open_shear', 'shear file: rec, box and layer must equal the operator''s')
      if (dimlen(ncid_s, 'time') /= nrec + 1) call fatal('open_shear', 'shear file: time must have rec+1 values')
      allocate(ts(nrec + 1), to(nrec + 1))
      call check(nf90_get_var(ncid_s, varid(ncid_s, 'time'), ts), 'shear time')
      call check(nf90_get_var(ncid, varid(ncid, 'time'), to), 'operator time')
      if (any(ts /= to)) call fatal('open_shear', 'shear file: the record boundaries differ from the operator''s clock')
      us = ''; uo = ''
      call check(nf90_get_att(ncid_s, varid(ncid_s, 'time'), 'units', us), 'shear time units')
      call check(nf90_get_att(ncid, varid(ncid, 'time'), 'units', uo), 'operator time units')
      if (trim(us) /= trim(uo)) call fatal('open_shear', 'shear file: time units differ from the operator''s')
      ! box order: names, when both files carry them (char (box, name_strlen))
      ios_s = nf90_inq_varid(ncid_s, 'box_name', iv_s)
      ios_o = nf90_inq_varid(ncid, 'box_name', iv_o)
      if (ios_s == nf90_noerr .and. ios_o == nf90_noerr) then
         call check(nf90_inquire_variable(ncid_s, iv_s, dimids=dimids), 'shear box_name')
         call check(nf90_inquire_dimension(ncid_s, dimids(1), len=strdim_s), 'shear box_name')
         call check(nf90_inquire_variable(ncid, iv_o, dimids=dimids), 'operator box_name')
         call check(nf90_inquire_dimension(ncid, dimids(1), len=strdim_o), 'operator box_name')
         allocate(character(len=strdim_s) :: nm_s(nbox))
         allocate(character(len=strdim_o) :: nm_o(nbox))
         call check(nf90_get_var(ncid_s, iv_s, nm_s), 'shear box_name')
         call check(nf90_get_var(ncid, iv_o, nm_o), 'operator box_name')
         names_ok = .true.
         do b = 1, nbox
            ! jsasaki 2026-11-28: the fixed-length NetCDF char arrays are padded with char(0): compare the names up to the first char(0)
            if (trim(adjustl(nm_s(b)(1:name_len(nm_s(b))))) /= trim(adjustl(nm_o(b)(1:name_len(nm_o(b)))))) names_ok = .false.
         end do
         if (.not. names_ok) call fatal('open_shear', 'shear file: box names or order differ from the operator''s')
      else
         call logmsg('shear file: box names not compared (one of the files has no box_name)')
      end if
      id_ssq = varid(ncid_s, 'sqrt_dissipation')
      id_seps = varid(ncid_s, 'dissipation')
      allocate(shear_sqrt(nlayer, nbox), shear_eps(nlayer, nbox))
      shear_sqrt = 0.0_rk
      shear_eps = 0.0_rk
      shear_active = .true.
      call logmsg('shear file: '//trim(path))
   end subroutine open_shear

   integer function name_len(s)   ! jsasaki 2026-11-28: length of s up to the first char(0) (NetCDF char arrays), at least 0
      character(len=*), intent(in) :: s
      integer :: i
      name_len = len(s)
      do i = 1, len(s)
         if (s(i:i) == char(0)) then
            name_len = i - 1
            return
         end if
      end do
   end function name_len

   subroutine load_shear(r)
      integer, intent(in) :: r
      real(rk) :: a2(nlayer, nbox)
      integer :: b, l
      call check(nf90_get_var(ncid_s, id_ssq, a2, start=(/1, 1, r/), count=(/nlayer, nbox, 1/)), 'sqrt_dissipation')
      do b = 1, nbox
         do l = 1, kbot(b)
            if (.not. (a2(l, b) >= 0.0_rk .and. a2(l, b) <= huge(1.0_rk))) &
               call fatal('load_shear', 'sqrt_dissipation must be finite and >= 0 in every wet layer')
         end do
      end do
      call layers_to_slots(a2, shear_sqrt)
      call check(nf90_get_var(ncid_s, id_seps, a2, start=(/1, 1, r/), count=(/nlayer, nbox, 1/)), 'dissipation')
      do b = 1, nbox
         do l = 1, kbot(b)
            if (.not. (a2(l, b) >= 0.0_rk .and. a2(l, b) <= huge(1.0_rk))) &
               call fatal('load_shear', 'dissipation must be finite and >= 0 in every wet layer')
         end do
      end do
      call layers_to_slots(a2, shear_eps)
   end subroutine load_shear
   !<--- jsasaki 2026-11-28

   !---> jsasaki 2026-12-12: TB-FVCOM box-ersem docs/spring_t57.md 18.10: the excess-stress file of the MUSE resuspension
   ! must carry the operator's record clock (every boundary time bit equal, the same time units) and box count and order
   ! (names compulsory); tau_exc (rec, box) in Pa is read per record in load_record (piecewise constant per record). The
   ! record already held (open_ero runs after the first load_record) is read at once.
   subroutine open_ero(path)
      character(len=*), intent(in) :: path
      call open_box_sidecar(path, 'excess-stress file', ncid_e)
      id_exc = varid(ncid_e, 'tau_exc')
      allocate(tau_exc(nbox))
      tau_exc = 0.0_rk
      ero_active = .true.
      if (current_rec > 0) call load_ero(current_rec)
      call logmsg('MUSE resuspension: excess bed stress from '//trim(path))
   end subroutine open_ero

   subroutine load_ero(r)
      integer, intent(in) :: r
      call check(nf90_get_var(ncid_e, id_exc, tau_exc, start=(/1, r/), count=(/nbox, 1/)), 'tau_exc')
      if (.not. all(tau_exc >= 0.0_rk .and. tau_exc <= huge(1.0_rk))) &
         call fatal('load_ero', 'tau_exc must be finite and >= 0')
   end subroutine load_ero

   ! jsasaki 2026-12-12: spring_t57.md 18.11: the per-box excess bed stress of the settled live phytoplankton (ERSEM
   ! phyto_bed, isw_res = 2), &box_run bed_excess_file: tau_exc_fluff (rec, box) in Pa, linked as the FABM horizontal
   ! standard variable box_bed_stress_excess; read per record in load_record, like the MUSE ero_file
   subroutine open_bed_excess(path)
      character(len=*), intent(in) :: path
      call open_box_sidecar(path, 'bed excess file', ncid_f)
      id_fex = varid(ncid_f, 'tau_exc_fluff')
#ifdef FABM_BOX_MUSE_FLUFF
      if (muse_uses_excess) call check_fluff_excess(path)
#endif
      allocate(tau_exc_fluff(nbox))
      tau_exc_fluff = 0.0_rk
      bed_excess_active = .true.
      if (current_rec > 0) call load_bed_excess(current_rec)
      call logmsg('bed excess stress of the settled phytoplankton from '//trim(path))
   end subroutine open_bed_excess

#ifdef FABM_BOX_MUSE_FLUFF
   subroutine check_fluff_excess(path)
      use box_muse_cfg, only: particle_cfg
      use box_fluff_protocol, only: excess_sha,sha256,startup_records
      character(*), intent(in) :: path
      character(32) :: units
      integer :: nd,ids(2),box,rec,status,n
      real(rk) :: threshold
      if (sha256(path)/=excess_sha) call fatal('open_bed_excess','file changed after preflight')
      call check(nf90_inq_dimid(ncid_f,'box',box),'stress box')
      call check(nf90_inq_dimid(ncid_f,'rec',rec),'stress rec')
      call check(nf90_inquire_variable(ncid_f,id_fex,ndims=nd),'stress rank')
      if (nd/=2) call fatal('open_bed_excess','stress must have two dimensions')
      call check(nf90_inquire_variable(ncid_f,id_fex,dimids=ids),'stress axes')
      if (any(ids/=[box,rec])) call fatal('open_bed_excess','expected tau_exc_fluff(rec,box)')
      call check(nf90_get_att(ncid_f,id_fex,'units',units),'stress units')
      call check(nf90_inquire_attribute(ncid_f,nf90_global,'tau_ce_fluff',len=n),'threshold length')
      if (n/=1) call fatal('open_bed_excess','expected scalar tau_ce_fluff')
      call check(nf90_get_att(ncid_f,nf90_global,'tau_ce_fluff',threshold),'threshold')
      if (units/='Pa'.or..not.(abs(threshold-particle_cfg%threshold)<=1.e-12_rk)) &
         call fatal('open_bed_excess','stress units or threshold')
      status=nf90_get_att(ncid_f,id_fex,'_FillValue',excess_fill)
      if (status==nf90_enotatt) then
         excess_fill=nf90_fill_double
      else
         call check(status,'stress fill')
      end if
      if (startup_records<0.or.startup_records>=nrec) call fatal('open_bed_excess','stress coverage')
   end subroutine
#endif

   subroutine load_bed_excess(r)
#ifdef FABM_BOX_MUSE_FLUFF
      use box_fluff_protocol, only: startup_records
#endif
      integer, intent(in) :: r
      call check(nf90_get_var(ncid_f, id_fex, tau_exc_fluff, start=(/1, r/), count=(/nbox, 1/)), 'tau_exc_fluff')
      if (.not. all(tau_exc_fluff >= 0.0_rk .and. tau_exc_fluff <= huge(1.0_rk))) &
         call fatal('load_bed_excess', 'tau_exc_fluff must be finite and >= 0')
#ifdef FABM_BOX_MUSE_FLUFF
      if (muse_uses_excess) then
         if (any(tau_exc_fluff==excess_fill.or.tau_exc_fluff>=1.e30_rk)) &
            call fatal('load_bed_excess','filled stress')
         if (r<=startup_records.and.any(tau_exc_fluff/=0)) call fatal('load_bed_excess','invalid startup stress')
      end if
#endif
   end subroutine load_bed_excess

   ! a per-box sidecar on the operator's record clock: rec and box as the operator, time with rec+1 boundaries bit equal
   ! to the operator's in the same units, box_name compulsory and equal in order
   subroutine open_box_sidecar(path, what, id)
      character(len=*), intent(in)  :: path, what
      integer,          intent(out) :: id
      real(rk), allocatable :: te(:), to(:)
      character(len=256) :: ue, uo
      character(len=:), allocatable :: nm_e(:), nm_o(:)
      integer :: strdim_e, strdim_o, iv_e, iv_o, dimids(2), b

      call check(nf90_open(path, nf90_nowrite, id), 'open '//trim(path))
#ifdef FABM_BOX_MUSE_FLUFF
      if (muse_uses_excess) call require_unpacked(id,[character(16)::'time','box_name','tau_exc_fluff','coverage'])
#endif
      if (dimlen(id, 'rec') /= nrec .or. dimlen(id, 'box') /= nbox) &
         call fatal('open_box_sidecar', what//': rec and box must equal the operator''s')
      if (dimlen(id, 'time') /= nrec + 1) call fatal('open_box_sidecar', what//': time must have rec+1 values')
      allocate(te(nrec + 1), to(nrec + 1))
      call check(nf90_get_var(id, varid(id, 'time'), te), what//' time')
      call check(nf90_get_var(ncid, varid(ncid, 'time'), to), 'operator time')
      if (any(te /= to)) call fatal('open_box_sidecar', what//': the record boundaries differ from the operator''s clock')
      ue = ''; uo = ''
      call check(nf90_get_att(id, varid(id, 'time'), 'units', ue), what//' time units')
      call check(nf90_get_att(ncid, varid(ncid, 'time'), 'units', uo), 'operator time units')
      if (trim(ue) /= trim(uo)) call fatal('open_box_sidecar', what//': time units differ from the operator''s')
      iv_e = varid(id, 'box_name')
      iv_o = varid(ncid, 'box_name')
      call check(nf90_inquire_variable(id, iv_e, dimids=dimids), what//' box_name')
      call check(nf90_inquire_dimension(id, dimids(1), len=strdim_e), what//' box_name')
      call check(nf90_inquire_variable(ncid, iv_o, dimids=dimids), 'operator box_name')
      call check(nf90_inquire_dimension(ncid, dimids(1), len=strdim_o), 'operator box_name')
      allocate(character(len=strdim_e) :: nm_e(nbox))
      allocate(character(len=strdim_o) :: nm_o(nbox))
      call check(nf90_get_var(id, iv_e, nm_e), what//' box_name')
      call check(nf90_get_var(ncid, iv_o, nm_o), 'operator box_name')
      do b = 1, nbox
         if (trim(adjustl(nm_e(b)(1:name_len(nm_e(b))))) /= trim(adjustl(nm_o(b)(1:name_len(nm_o(b)))))) &
            call fatal('open_box_sidecar', what//': box names or order differ from the operator''s')
      end do
   end subroutine open_box_sidecar
   !<--- jsasaki 2026-12-12

   subroutine read_initial_volume(t)
      ! driver volume at the start time: the file volume at the boundary at or before t, advanced is not needed
      ! because the start must be a record boundary (checked by the caller)
      real(rk), intent(in) :: t
      integer :: r
      real(rk) :: v(nlayer, nbox)
      r = record_of_time(t)
      ! jsasaki 2026-11-22: review r1 #1: tolerance from the spacing of the times
      if (abs(t - rec_time(r)) > time_tol) call fatal('read_initial_volume', 'start must be a record boundary')
      call check(nf90_get_var(ncid, id_vol, v, start=(/1, 1, r/), count=(/nlayer, nbox, 1/)), 'volume')
      allocate(vol(nlayer, nbox))
      call layers_to_slots(v, vol)
   end subroutine

   integer function record_of_time(t)
      ! record r with rec_time(r) <= t < rec_time(r+1); t equal to the last boundary belongs to the last record
      real(rk), intent(in) :: t
      integer :: lo, hi, mid
      ! jsasaki 2026-11-22: review r1 #1: tolerance from the spacing of the times
      if (t < rec_time(1) - time_tol .or. t > rec_time(nrec+1) + time_tol) &
         call fatal('record_of_time', 'time outside the operator period: '//model_time_string(t))
      lo = 1; hi = nrec
      do while (lo < hi)
         mid = (lo + hi + 1)/2
         if (rec_time(mid) <= t + time_tol) then   ! jsasaki 2026-11-22: review r1 #1
            lo = mid
         else
            hi = mid - 1
         end if
      end do
      record_of_time = lo
   end function

   subroutine layers_to_slots(a, s)
      real(rk), intent(in)  :: a(nlayer, nbox)
      real(rk), intent(out) :: s(nlayer, nbox)
      integer :: b, l
      s = 0.0_rk
      do b = 1, nbox
         do l = 1, kbot(b)
            s(nlayer + 1 - l, b) = a(l, b)
         end do
      end do
   end subroutine

   subroutine ifaces_to_slots(a, s)
      ! operator interface i (2..nlayer) -> slot interface k = nlayer+1-i; surface and bed interfaces dropped
      real(rk), intent(in)  :: a(nlayer + 1, nbox)
      real(rk), intent(out) :: s(:,:)
      integer :: b, i
      s = 0.0_rk
      do b = 1, nbox
         do i = 2, kbot(b)
            s(nlayer + 1 - i, b) = a(i, b)
         end do
      end do
   end subroutine

   subroutine load_record(r)
      integer, intent(in) :: r
      real(rk) :: dt, a2(nlayer, nbox), a3(nlayer + 1, nbox), lr(nlayer, max(1,nriver))
      integer :: b, k, i

      if (r == current_rec) return
      dt = rec_time(r+1) - rec_time(r)
      call check(nf90_get_var(ncid, id_qab, rq_ab, start=(/1, r/), count=(/nlink, 1/)), 'q_ab')
      call check(nf90_get_var(ncid, id_qba, rq_ba, start=(/1, r/), count=(/nlink, 1/)), 'q_ba')
      if (any(rq_ab < 0.0_rk) .or. any(rq_ba < 0.0_rk)) call fatal('load_record', 'q_ab and q_ba must be >= 0')
      rq_ab = rq_ab/dt
      rq_ba = rq_ba/dt
      call check(nf90_get_var(ncid, id_wup, a3, start=(/1, 1, r/), count=(/nlayer+1, nbox, 1/)), 'w_up')
      if (any(a3 < 0.0_rk)) call fatal('load_record', 'w_up must be >= 0')
      call ifaces_to_slots(a3/dt, rw_up)
      call check(nf90_get_var(ncid, id_wdn, a3, start=(/1, 1, r/), count=(/nlayer+1, nbox, 1/)), 'w_down')
      if (any(a3 < 0.0_rk)) call fatal('load_record', 'w_down must be >= 0')
      call ifaces_to_slots(a3/dt, rw_dn)
      call check(nf90_get_var(ncid, id_kc, a3, start=(/1, 1, r/), count=(/nlayer+1, nbox, 1/)), 'kcond')
      if (any(a3 < 0.0_rk)) call fatal('load_record', 'kcond must be >= 0')
      call ifaces_to_slots(a3/dt, rkc)
      rq_river = 0.0_rk
      if (nriver > 0) then
         call check(nf90_get_var(ncid, id_qriv, lr, start=(/1, 1, r/), count=(/nlayer, nriver, 1/)), 'q_river')
         do i = 1, nriver
            do k = 1, kbot(river_box(i))
               rq_river(nlayer + 1 - k, i) = lr(k, i)/dt
            end do
         end do
      end if
      call check(nf90_get_var(ncid, id_qpe, rq_pe, start=(/1, r/), count=(/nbox, 1/)), 'q_pe')
      rq_pe = rq_pe/dt
      !---> jsasaki 2026-11-22: review r1 #8: optional volume corrections (rates; bottom slot / slot order)
      if (id_wctol /= -1) then
         call check(nf90_get_var(ncid, id_wctol, rq_wctol, start=(/1, r/), count=(/nbox, 1/)), 'q_wctol')
         rq_wctol = rq_wctol/dt
      end if
      if (id_hand /= -1) then
         call check(nf90_get_var(ncid, id_hand, a2, start=(/1, 1, r/), count=(/nlayer, nbox, 1/)), 'q_handover')
         call layers_to_slots(a2/dt, rq_hand)
      end if
      !<--- jsasaki 2026-11-22
      call check(nf90_get_var(ncid, id_temp, a2, start=(/1, 1, r/), count=(/nlayer, nbox, 1/)), 'temp')
      call layers_to_slots(a2, temp)
      call check(nf90_get_var(ncid, id_salt, a2, start=(/1, 1, r/), count=(/nlayer, nbox, 1/)), 'salt')
      call layers_to_slots(a2, salt)
      call check(nf90_get_var(ncid, id_rho, a2, start=(/1, 1, r/), count=(/nlayer, nbox, 1/)), 'rho')
      call layers_to_slots(a2, rho)
      call check(nf90_get_var(ncid, id_swrad, swrad, start=(/1, r/), count=(/nbox, 1/)), 'swrad')
      call check(nf90_get_var(ncid, id_wind, wind, start=(/1, r/), count=(/nbox, 1/)), 'wind')
      call check(nf90_get_var(ncid, id_taub, taub, start=(/1, r/), count=(/nbox, 1/)), 'taub')
      call check(nf90_get_var(ncid, id_tair, tair, start=(/1, r/), count=(/nbox, 1/)), 'tair')
      call check(nf90_get_var(ncid, id_pair, pair, start=(/1, r/), count=(/nbox, 1/)), 'pair')
      do b = 1, nbox
         sst(b) = temp(nlayer, b)
      end do
      call check(nf90_get_var(ncid, id_vol, a2, start=(/1, 1, r/), count=(/nlayer, nbox, 1/)), 'volume')
      call layers_to_slots(a2, vol_file)
      if (id_hx /= -1 .and. hx_per_record) then
         call check(nf90_get_var(ncid_x, id_hx, rh_exch, start=(/1, r/), count=(/nlink, 1/)), 'h_exch')
         if (any(rh_exch < 0.0_rk)) call fatal('load_record', 'h_exch must be >= 0')
         rh_exch = rh_exch/dt
      end if
      if (shear_active) call load_shear(r)   ! jsasaki 2026-11-28: aggregation_sinking.md 5.2
      if (ero_active) call load_ero(r)       ! jsasaki 2026-12-12: spring_t57.md 18.10
      if (bed_excess_active) call load_bed_excess(r)   ! jsasaki 2026-12-12: spring_t57.md 18.11
      current_rec = r
   end subroutine load_record

   subroutine check_volume_drift(ib)
      ! drift of the integrated volume against the file volume at record boundary ib
      ! jsasaki 2026-11-22: review r1 #1: any boundary incl. the last one, each counted once
      integer, intent(in) :: ib
      real(rk) :: drift, a2(nlayer, nbox), vf(nlayer, nbox)
      integer :: b, k
      if (ib == last_checked) return
      last_checked = ib
      call check(nf90_get_var(ncid, id_vol, a2, start=(/1, 1, ib/), count=(/nlayer, nbox, 1/)), 'volume')
      call layers_to_slots(a2, vf)
      drift = 0.0_rk
      do b = 1, nbox
         do k = kb(b), nlayer
            drift = max(drift, abs(vol(k, b) - vf(k, b))/vf(k, b))
         end do
      end do
      max_volume_drift = max(max_volume_drift, drift)
      nvol_checks = nvol_checks + 1
   end subroutine check_volume_drift

   subroutine close_operator()
      if (ncid /= -1) call check(nf90_close(ncid), 'close operator')
      if (ncid_x /= -1) call check(nf90_close(ncid_x), 'close exchange file')
      if (ncid_s /= -1) call check(nf90_close(ncid_s), 'close shear file')   ! jsasaki 2026-11-28: aggregation_sinking.md 5.2
      ncid = -1; ncid_x = -1; ncid_s = -1
   end subroutine

end module box_operator
