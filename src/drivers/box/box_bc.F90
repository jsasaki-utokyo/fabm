! Box driver for FABM: concentrations of interior state variables in river water and in water entering through the
! open boundary.
!
! Sources, in order of precedence, per state variable:
!   1. bc_file (NetCDF): <name>_obc with dims () | (bc_time) | (bc_time, link) and <name>_river with dims
!      () | (bc_time) | (bc_time, river); bc_time in "seconds since <date>"; linear interpolation, clamped at the ends.
!   2. namelist constants (&box_bc obc_names/obc_values, river_names/river_values).
!   3. defaults: obc_default / river_default = zero | zero_gradient | fail.  zero_gradient takes the concentration of
!      the receiving box-layer (inflow carries the box's own concentration). A variable flagged by FABM as
!      no_river_dilution always uses zero_gradient for rivers unless it is given explicitly.
module box_bc

   use netcdf
   use box_shared

   implicit none

   private
   ! jsasaki 2026-11-22: review r1 #7: update_bc_avg (time average over a transport sub-step)
   public init_bc, update_bc, update_bc_avg, c_obc, c_riv, obc_zero_gradient, riv_zero_gradient

   real(rk), allocatable :: c_obc(:,:)   ! (nlink, n_int); only OBC links are used
   real(rk), allocatable :: c_riv(:,:)   ! (nriver, n_int)
   logical,  allocatable :: obc_zero_gradient(:), riv_zero_gradient(:)

   type type_series
      integer :: ivar = 0              ! interior state variable index
      integer :: nt = 0
      real(rk), allocatable :: t(:)    ! model time
      real(rk), allocatable :: v(:,:)  ! (nrow, nt)
      logical :: is_obc = .true.
   end type
   type (type_series), allocatable :: series(:)
   integer :: nseries = 0

contains

   subroutine check(status, where)
      integer,          intent(in) :: status
      character(len=*), intent(in) :: where
      if (status /= nf90_noerr) call fatal('box_bc', trim(where)//': '//trim(nf90_strerror(status)))
   end subroutine

   subroutine init_bc(names, no_river_dilution, bc_path, obc_default, river_default, obc_names, obc_values, &
                      river_names, river_values)
      character(len=*), intent(in) :: names(:)
      logical,          intent(in) :: no_river_dilution(:)
      character(len=*), intent(in) :: bc_path, obc_default, river_default
      character(len=*), intent(in) :: obc_names(:), river_names(:)
      real(rk),         intent(in) :: obc_values(:), river_values(:)
      integer :: n, j, i, ncid, iv, ios
      logical, allocatable :: obc_set(:), riv_set(:)
      character(len=16) :: how

      n = size(names)
      allocate(c_obc(max(1,nlink), n), c_riv(max(1,nriver), n), obc_zero_gradient(n), riv_zero_gradient(n))
      allocate(obc_set(n), riv_set(n), series(2*n))
      c_obc = 0.0_rk
      c_riv = 0.0_rk
      obc_zero_gradient = .false.
      riv_zero_gradient = .false.
      obc_set = .false.
      riv_set = .false.

      if (len_trim(bc_path) > 0) then
         call check(nf90_open(bc_path, nf90_nowrite, ncid), 'open '//trim(bc_path))
         do j = 1, n
            ios = nf90_inq_varid(ncid, trim(names(j))//'_obc', iv)
            if (ios == nf90_noerr) then
               call read_series(ncid, iv, j, .true., nlink)
               obc_set(j) = .true.
            end if
            ios = nf90_inq_varid(ncid, trim(names(j))//'_river', iv)
            if (ios == nf90_noerr) then
               call read_series(ncid, iv, j, .false., nriver)
               riv_set(j) = .true.
            end if
         end do
         call check(nf90_close(ncid), 'close '//trim(bc_path))
      end if

      do i = 1, size(obc_names)
         if (len_trim(obc_names(i)) == 0) cycle
         j = find(names, obc_names(i))
         if (j == 0) call fatal('init_bc', 'obc_names: no interior state variable named '//trim(obc_names(i)))
         if (obc_set(j)) cycle
         c_obc(:, j) = obc_values(i)
         obc_set(j) = .true.
      end do
      do i = 1, size(river_names)
         if (len_trim(river_names(i)) == 0) cycle
         j = find(names, river_names(i))
         if (j == 0) call fatal('init_bc', 'river_names: no interior state variable named '//trim(river_names(i)))
         if (riv_set(j)) cycle
         c_riv(:, j) = river_values(i)
         riv_set(j) = .true.
      end do

      do j = 1, n
         if (.not. obc_set(j) .and. nobc > 0) then
            select case (obc_default)
            case ('zero_gradient'); obc_zero_gradient(j) = .true.
            case ('zero');          c_obc(:, j) = 0.0_rk
            case default
               call fatal('init_bc', 'no open-boundary concentration for '//trim(names(j))//' and obc_default = fail')
            end select
         end if
         if (.not. riv_set(j) .and. nriver > 0) then
            how = river_default
            if (no_river_dilution(j)) how = 'zero_gradient'
            select case (how)
            case ('zero_gradient'); riv_zero_gradient(j) = .true.
            case ('zero');          c_riv(:, j) = 0.0_rk
            case default
               call fatal('init_bc', 'no river concentration for '//trim(names(j))//' and river_default = fail')
            end select
         end if
      end do

      call logmsg('Boundary concentrations (interior state variables):')
      do j = 1, n
         call logmsg('  '//trim(names(j))//': OBC '//trim(describe(obc_set(j), obc_zero_gradient(j), nobc > 0)) &
                     //', rivers '//trim(describe(riv_set(j), riv_zero_gradient(j), nriver > 0)))
      end do
   end subroutine init_bc

   character(len=32) function describe(given, zg, needed)
      logical, intent(in) :: given, zg, needed
      if (.not. needed) then
         describe = 'not used'
      else if (given) then
         describe = 'prescribed'
      else if (zg) then
         describe = 'zero gradient (default)'
      else
         describe = 'zero (default)'
      end if
   end function

   integer function find(names, name)
      character(len=*), intent(in) :: names(:), name
      integer :: j
      find = 0
      do j = 1, size(names)
         if (trim(names(j)) == trim(name)) then
            find = j
            return
         end if
      end do
   end function

   subroutine read_series(ncid, iv, j, is_obc, nrow)
      integer, intent(in) :: ncid, iv, j, nrow
      logical, intent(in) :: is_obc
      integer :: nd, dimids(2), nt, it, tid, i
      real(rk), allocatable :: tmp(:,:), tt(:)
      real(rk) :: scalar, offset, rs
      character(len=256) :: units
      character(len=64) :: rowdim
      integer :: y, m, d
      logical :: ok

      call check(nf90_inquire_variable(ncid, iv, ndims=nd, dimids=dimids), 'bc variable')
      nseries = nseries + 1
      series(nseries)%ivar = j
      series(nseries)%is_obc = is_obc
      if (nd == 0) then
         call check(nf90_get_var(ncid, iv, scalar), 'bc scalar')
         series(nseries)%nt = 1
         allocate(series(nseries)%t(1), series(nseries)%v(max(1,nrow), 1))
         series(nseries)%t = 0.0_rk
         series(nseries)%v = scalar
         return
      end if
      ! the last dimension (slowest, CDL first) is bc_time
      call check(nf90_inquire_dimension(ncid, dimids(nd), len=nt), 'bc_time')
      call check(nf90_inq_varid(ncid, 'bc_time', tid), 'variable bc_time')
      allocate(tt(nt))
      call check(nf90_get_var(ncid, tid, tt), 'bc_time')
      call check(nf90_get_att(ncid, tid, 'units', units), 'bc_time:units')
      i = index(units, 'since')
      if (index(units, 'seconds') /= 1 .or. i == 0) call fatal('box_bc', 'bc_time:units must be seconds since <date>')
      call parse_datetime(adjustl(units(i+5:)), y, m, d, rs, ok)
      if (.not. ok) call fatal('box_bc', 'cannot parse bc_time:units')
      offset = (days_from_civil(y, m, d) - days_from_civil(ref_year, ref_month, ref_day))*86400.0_rk + rs - ref_seconds
      series(nseries)%nt = nt
      allocate(series(nseries)%t(nt), series(nseries)%v(max(1,nrow), nt))
      series(nseries)%t = tt + offset
      if (nd == 1) then
         allocate(tmp(1, nt))
         call check(nf90_get_var(ncid, iv, tmp(1, :)), 'bc series')
         do it = 1, nt
            series(nseries)%v(:, it) = tmp(1, it)
         end do
      else
         call check(nf90_inquire_dimension(ncid, dimids(1), name=rowdim, len=i), 'bc row dimension')
         if (i /= nrow) call fatal('box_bc', 'bc variable: first dimension must be link (OBC) or river')
         allocate(tmp(nrow, nt))
         call check(nf90_get_var(ncid, iv, tmp), 'bc field')
         series(nseries)%v = tmp
      end if
   end subroutine read_series

   subroutine update_bc(t)
      real(rk), intent(in) :: t
      integer :: s, it, j
      real(rk) :: w
      do s = 1, nseries
         associate (ser => series(s))
            j = ser%ivar
            if (ser%nt == 1 .or. t <= ser%t(1)) then
               it = 1; w = 0.0_rk
            else if (t >= ser%t(ser%nt)) then
               it = ser%nt - 1; w = 1.0_rk
            else
               it = 1
               do while (ser%t(it+1) < t)
                  it = it + 1
               end do
               w = (t - ser%t(it))/(ser%t(it+1) - ser%t(it))
            end if
            if (ser%is_obc) then
               if (ser%nt == 1) then
                  c_obc(:, j) = ser%v(:, 1)
               else
                  c_obc(:, j) = (1.0_rk - w)*ser%v(:, it) + w*ser%v(:, it+1)
               end if
            else
               if (ser%nt == 1) then
                  c_riv(:, j) = ser%v(:, 1)
               else
                  c_riv(:, j) = (1.0_rk - w)*ser%v(:, it) + w*ser%v(:, it+1)
               end if
            end if
         end associate
      end do
   end subroutine update_bc

   !---> jsasaki 2026-11-22: review r2 #5: integrate only the knot segments that intersect [ta, tb], starting from
   ! the bracketing knot found by bisection (no integral from the first knot: linear cost per sub-step, no
   ! cancellation of two large integrals)
   subroutine update_bc_avg(ta, tb)
      ! time average of every prescribed series over [ta, tb] (piecewise linear between knots, constant beyond
      ! the ends), so that a sub-step injects the mass of the prescribed history, not of its start value
      real(rk), intent(in) :: ta, tb
      integer :: s
      if (.not. tb > ta) then
         call update_bc(ta)
         return
      end if
      do s = 1, nseries
         associate (ser => series(s))
            if (ser%is_obc) then
               c_obc(:, ser%ivar) = segment_average(ser, ta, tb)
            else
               c_riv(:, ser%ivar) = segment_average(ser, ta, tb)
            end if
         end associate
      end do
   end subroutine update_bc_avg

   function value_at(ser, i, x) result(v)
      ! value of the series at x inside segment i (t(i) <= x <= t(i+1))
      type (type_series), intent(in) :: ser
      integer,            intent(in) :: i
      real(rk),           intent(in) :: x
      real(rk) :: v(size(ser%v, 1)), w
      w = (x - ser%t(i))/(ser%t(i+1) - ser%t(i))
      v = (1.0_rk - w)*ser%v(:, i) + w*ser%v(:, i+1)
   end function

   function segment_average(ser, ta, tb) result(avg)
      type (type_series), intent(in) :: ser
      real(rk),           intent(in) :: ta, tb
      real(rk) :: avg(size(ser%v, 1)), x0, x1
      integer :: i, lo, hi, mid, n
      n = ser%nt
      avg = 0.0_rk
      if (n == 1) then
         avg = ser%v(:, 1)
         return
      end if
      ! constant before the first knot
      if (ta < ser%t(1)) avg = avg + ser%v(:, 1)*(min(tb, ser%t(1)) - ta)
      ! constant after the last knot
      if (tb > ser%t(n)) avg = avg + ser%v(:, n)*(tb - max(ta, ser%t(n)))
      if (tb > ser%t(1) .and. ta < ser%t(n)) then
         ! first segment: largest i with t(i) <= max(ta, t(1))
         lo = 1; hi = n - 1
         x0 = max(ta, ser%t(1))
         do while (lo < hi)
            mid = (lo + hi + 1)/2
            if (ser%t(mid) <= x0) then
               lo = mid
            else
               hi = mid - 1
            end if
         end do
         do i = lo, n - 1
            x0 = max(ta, ser%t(i))
            x1 = min(tb, ser%t(i+1))
            if (x1 > x0) avg = avg + 0.5_rk*(value_at(ser, i, x0) + value_at(ser, i, x1))*(x1 - x0)
            if (ser%t(i+1) >= tb) exit
         end do
      end if
      avg = avg/(tb - ta)
   end function segment_average
   !<--- jsasaki 2026-11-22

end module box_bc
