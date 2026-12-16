! Box driver for FABM: shared kinds, dimensions, grid, current forcing and utilities.
!
! Index conventions (see fabm_driver.h):
!   slot k = 1..nlayer counts from the BOTTOM of the slot range (k = nlayer is the surface of every box);
!   operator file layer l (1 = surface) maps to slot k = nlayer + 1 - l;
!   the bottom slot of box b is kb(b) = nlayer + 1 - kbot(b); slots k < kb(b) are unused.
!   interface k (k = 1..nlayer-1) lies between slot k (below) and slot k+1 (above); operator interface i
!   (1 = surface, between file layers i-1 and i) maps to interface k = nlayer + 1 - i.
!   cell index c = (b-1)*nlayer + k - 1 (0-based, as used by the GOTM ODE template).
module box_shared

   use fabm_parameters, only: rk => rke
   use fabm_driver, only: type_base_driver, driver

   implicit none

   public

   integer, parameter :: stdout = 6, stderr = 0
   integer, parameter :: pathlen = 1024

   ! --- dimensions -------------------------------------------------------------------------------------------------
   integer :: nbox = 0, nlayer = 0, nlink = 0, nriver = 0, nrec = 0, ncell = 0

   ! --- static grid ------------------------------------------------------------------------------------------------
   integer,  allocatable :: kbot(:)         ! bottom layer counted from the surface (operator convention)
   integer,  allocatable, target :: kb(:)   ! FABM bottom slot index = nlayer + 1 - kbot (passed to set_bottom_index)
   real(rk), allocatable :: area(:)         ! m2
   real(rk), allocatable, target :: lon(:), lat(:)
   real(rk), allocatable :: depth_mean(:)
   integer,  allocatable :: link_a(:), link_ka(:), link_b(:), link_kb(:)   ! box and SLOT of both ends; link_b = 0: OBC
   integer,  allocatable :: river_box(:)
   character(len=64), allocatable :: river_name(:)
   integer :: nobc = 0                          ! number of OBC links
   integer,  allocatable :: obc_link(:)         ! link index of each OBC link

   ! --- time -------------------------------------------------------------------------------------------------------
   real(rk), allocatable :: rec_time(:)     ! record boundaries (nrec+1), seconds since the reference date
   character(len=256) :: time_units = ''
   integer :: ref_year = 1970, ref_month = 1, ref_day = 1
   real(rk) :: ref_seconds = 0.0_rk         ! seconds of day of the reference date
   integer :: current_rec = 0               ! record held in the rate arrays below
   ! jsasaki 2026-11-22: review r1 #1: time tolerance from the spacing of the operator times (epoch 1858: 5e9 s)
   real(rk) :: time_tol = 1.0e-6_rk

   ! --- forcing of the current record, as RATES (m3 s-1) in slot order --------------------------------------------
   real(rk), allocatable :: rq_ab(:), rq_ba(:)            ! (nlink)
   real(rk), allocatable :: rw_up(:,:), rw_dn(:,:)        ! (nlayer-1 interfaces, nbox): up = slot k -> k+1
   real(rk), allocatable :: rkc(:,:)                      ! (nlayer-1, nbox) conductance m3 s-1
   real(rk), allocatable :: rq_river(:,:)                 ! (nlayer, nriver)
   real(rk), allocatable :: rq_pe(:)                      ! (nbox)
   ! jsasaki 2026-11-22: review r1 #8: optional volume corrections of boxtool 0.2 (zero when absent)
   real(rk), allocatable :: rq_wctol(:)                   ! (nbox) into the bottom slot
   real(rk), allocatable :: rq_hand(:,:)                  ! (nlayer, nbox)
   real(rk), allocatable :: rh_exch(:)                    ! (nlink) optional exchange conductance m3 s-1
   ! environment of the current record
   real(rk), allocatable, target :: temp(:,:), salt(:,:), rho(:,:)       ! (nlayer, nbox)
   real(rk), allocatable, target :: swrad(:), wind(:), taub(:), tair(:), pair(:), sst(:)
   real(rk), allocatable :: vol_file(:,:)                 ! file volume at the start of the current record
   !---> jsasaki 2026-11-28: aggregation_sinking.md 5.2: optional shear moments of the current record (slot order; zero below the
   ! bed); allocated only when a shear_file is given
   logical :: shear_active = .false.
   real(rk), allocatable, target :: shear_sqrt(:,:), shear_eps(:,:)   ! (nlayer, nbox): <sqrt(eps)> m s-3/2, <eps> m2 s-3
   ! jsasaki 2026-12-12: TB-FVCOM box-ersem spring_t57.md 18.10: optional per-box excess bed stress of the current record
   ! (Pa); allocated only when the MUSE ero_file is given
   logical :: ero_active = .false.
   real(rk), allocatable :: tau_exc(:)   ! (nbox)
   ! jsasaki 2026-12-12: spring_t57.md 18.11: optional per-box excess bed stress of the settled phytoplankton (Pa), the FABM
   ! horizontal standard variable box_bed_stress_excess; allocated only when &box_run bed_excess_file is given
#ifdef FABM_BOX_MUSE_FLUFF
   logical :: muse_uses_excess=.false.
   integer :: aggregate_count_id=0,count_bottom_id=0
#endif
   logical :: bed_excess_active = .false.
   real(rk), allocatable, target :: tau_exc_fluff(:)   ! (nbox)
   !<--- jsasaki 2026-11-28

   ! --- driver volume and derived geometry (slot order) ------------------------------------------------------------
   real(rk), allocatable, target :: vol(:,:)              ! m3, integrated from the flows
   real(rk), allocatable, target :: thick(:,:)            ! m, vol / area
   real(rk), allocatable, target :: zdepth(:,:)           ! m, depth of the cell centre below the surface
   real(rk), allocatable, target :: pres(:,:)             ! dbar
   real(rk), allocatable, target :: hcol(:)               ! m, total water depth of each box

   ! --- placeholder for unused state entries (slots below the bed; benthic/surface columns off their cell) --------
   real(rk), parameter :: unused_value = 1.0_rk

   type, extends(type_base_driver) :: type_box_driver
   contains
      procedure :: fatal_error => box_driver_fatal_error
      procedure :: log_message => box_driver_log_message
   end type

   logical :: mute_log = .false.
   character(len=512) :: first_muted_message = ''

contains

#ifdef FABM_BOX_MUSE_FLUFF
   ! nf90_get_var returns stored values. Check the whole opening file or
   ! just the fields used from a forcing file before the first raw read.
   subroutine require_unpacked(ncid,fields)
      use netcdf
      integer, intent(in) :: ncid
      character(*), optional, intent(in) :: fields(:)
      character(nf90_max_name) :: name
      integer :: id,nvars
      if (nf90_inquire(ncid,nvariables=nvars)/=nf90_noerr) call fatal('require_unpacked','cannot list variables')
      do id=1,nvars
         if (nf90_inquire_variable(ncid,id,name=name)/=nf90_noerr) call fatal('require_unpacked','unknown field')
         if (present(fields)) then
            if (.not.any(fields==name)) cycle
         end if
         if (nf90_inquire_attribute(ncid,id,'scale_factor')/=nf90_enotatt) &
            call fatal('require_unpacked',trim(name)//' must have no scale_factor')
         if (nf90_inquire_attribute(ncid,id,'add_offset')/=nf90_enotatt) &
            call fatal('require_unpacked',trim(name)//' must have no add_offset')
      end do
   end subroutine
#endif

   subroutine box_driver_fatal_error(self, location, message)
      class (type_box_driver), intent(inout) :: self
      character(len=*),        intent(in)    :: location, message
      write (stderr,'(a)') ''
      write (stderr,'(a)') 'FATAL ERROR: '//trim(location)
      write (stderr,'(a)') trim(message)
      flush(stderr)
      error stop 1
   end subroutine

   subroutine box_driver_log_message(self, message)
      class (type_box_driver), intent(inout) :: self
      character(len=*),        intent(in)    :: message
      if (mute_log) then
         if (len_trim(first_muted_message) == 0) first_muted_message = message
         return
      end if
      write (stdout,'(a)') trim(message)
   end subroutine

   subroutine fatal(location, message)
      character(len=*), intent(in) :: location, message
      call driver%fatal_error(location, message)
   end subroutine

   subroutine logmsg(message)
      character(len=*), intent(in) :: message
      write (stdout,'(a)') trim(message)
      flush(stdout)
   end subroutine

   pure integer function cell(k, b)
      integer, intent(in) :: k, b
      cell = (b - 1)*nlayer + k - 1
   end function

   pure integer function slot_of_layer(l)
      integer, intent(in) :: l
      slot_of_layer = nlayer + 1 - l
   end function

   ! ----- calendar (proleptic Gregorian) -------------------------------------------------------------------------
   pure integer function days_from_civil(y, m, d)
      ! days since 1970-01-01 (H. Hinnant's algorithm)
      integer, intent(in) :: y, m, d
      integer :: yy, era, yoe, doy, doe, mp
      yy = y
      if (m <= 2) yy = yy - 1
      if (yy >= 0) then
         era = yy/400
      else
         era = (yy - 399)/400
      end if
      yoe = yy - era*400
      mp = mod(m + 9, 12)
      doy = (153*mp + 2)/5 + d - 1
      doe = yoe*365 + yoe/4 - yoe/100 + doy
      days_from_civil = era*146097 + doe - 719468
   end function

   pure subroutine civil_from_days(z0, y, m, d)
      integer, intent(in)  :: z0
      integer, intent(out) :: y, m, d
      integer :: z, era, doe, yoe, doy, mp
      z = z0 + 719468
      if (z >= 0) then
         era = z/146097
      else
         era = (z - 146096)/146097
      end if
      doe = z - era*146097
      yoe = (doe - doe/1460 + doe/36524 - doe/146096)/365
      y = yoe + era*400
      doy = doe - (365*yoe + yoe/4 - yoe/100)
      mp = (5*doy + 2)/153
      d = doy - (153*mp + 2)/5 + 1
      if (mp < 10) then
         m = mp + 3
      else
         m = mp - 9
      end if
      if (m <= 2) y = y + 1
   end subroutine

   subroutine parse_datetime(str, y, m, d, secs, ok)
      ! 'YYYY-MM-DD', 'YYYY-MM-DD hh:mm:ss' or 'YYYY-MM-DDThh:mm:ss'
      character(len=*), intent(in)  :: str
      integer,          intent(out) :: y, m, d
      real(rk),         intent(out) :: secs
      logical,          intent(out) :: ok
      integer :: hh, mi, ios
      real(rk) :: ss
      character(len=64) :: s
      s = adjustl(str)
      ok = .false.
      y = 0; m = 0; d = 0; secs = 0.0_rk
      read (s(1:4), *, iostat=ios) y;  if (ios /= 0) return
      read (s(6:7), *, iostat=ios) m;  if (ios /= 0) return
      read (s(9:10), *, iostat=ios) d; if (ios /= 0) return
      hh = 0; mi = 0; ss = 0.0_rk
      if (len_trim(s) >= 16) then
         read (s(12:13), *, iostat=ios) hh; if (ios /= 0) return
         read (s(15:16), *, iostat=ios) mi; if (ios /= 0) return
         if (len_trim(s) >= 19) then
            read (s(18:len_trim(s)), *, iostat=ios) ss; if (ios /= 0) return
         end if
      end if
      secs = hh*3600.0_rk + mi*60.0_rk + ss
      ok = (m >= 1 .and. m <= 12 .and. d >= 1 .and. d <= 31)
   end subroutine

   real(rk) function datetime_to_model_time(str)
      ! model time = seconds since the operator's reference date
      character(len=*), intent(in) :: str
      integer :: y, m, d
      real(rk) :: secs
      logical :: ok
      call parse_datetime(str, y, m, d, secs, ok)
      if (.not. ok) call fatal('datetime_to_model_time', 'cannot parse date "'//trim(str)//'"')
      datetime_to_model_time = (days_from_civil(y, m, d) - days_from_civil(ref_year, ref_month, ref_day))*86400.0_rk &
                               + secs - ref_seconds
   end function

   subroutine model_time_to_calendar(t, y, m, d, secs, yearday, days_in_year)
      real(rk), intent(in)  :: t
      integer,  intent(out) :: y, m, d
      real(rk), intent(out) :: secs, yearday, days_in_year
      real(rk) :: tabs
      integer :: iday
      tabs = days_from_civil(ref_year, ref_month, ref_day)*86400.0_rk + ref_seconds + t
      iday = floor(tabs/86400.0_rk)
      secs = tabs - iday*86400.0_rk
      call civil_from_days(iday, y, m, d)
      yearday = (iday - days_from_civil(y, 1, 1)) + secs/86400.0_rk
      days_in_year = days_from_civil(y + 1, 1, 1) - days_from_civil(y, 1, 1)
   end subroutine

   character(len=19) function model_time_string(t)
      real(rk), intent(in) :: t
      integer :: y, m, d, s
      real(rk) :: secs, yd, ndy
      call model_time_to_calendar(t, y, m, d, secs, yd, ndy)
      s = nint(secs)
      write (model_time_string, '(i4.4,"-",i2.2,"-",i2.2," ",i2.2,":",i2.2,":",i2.2)') y, m, d, s/3600, mod(s, 3600)/60, mod(s, 60)
   end function

end module box_shared
