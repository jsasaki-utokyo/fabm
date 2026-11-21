! Box driver for FABM: NetCDF output (box-layer states and diagnostics in operator layer order, 1 = surface) and
! conserved-quantity budgets per box and for the domain.
module box_output

   use netcdf
   use box_shared
   use box_fabm, only: model, n_int, n_bt, n_sf, numc, ncq, cc, cq_names, cq_units

   implicit none

   private
   public init_output, write_output, close_output
   public bud_total0, bud_river, bud_obc_in, bud_obc_out, bud_transport, bud_sinking, bud_bio, bud_surface, &
          bud_bottom, bud_repair, bud_pe

   real(rk), parameter :: fill = -1.0e30_rk
   integer :: ncid = -1, irec = 0
   integer :: d_time, d_box, d_layer
   integer :: v_time, v_vol, v_temp, v_salt, v_thick
   integer, allocatable :: v_state(:), v_diag_int(:), v_diag_hz(:)
   integer, allocatable :: v_cq_box(:), v_cq_tot(:), v_cq_river(:), v_cq_obc_in(:), v_cq_obc_out(:), &
                           v_cq_tr(:), v_cq_sink(:), v_cq_bio(:), v_cq_sf(:), v_cq_bf(:), v_cq_rep(:), v_cq_pe(:)
   logical :: budgets = .true.

   ! cumulative domain budget terms per conserved quantity (units of the quantity * m3)
   real(rk), allocatable :: bud_total0(:), bud_river(:), bud_obc_in(:), bud_obc_out(:), bud_pe(:), bud_transport(:), &
                            bud_sinking(:), bud_bio(:), bud_surface(:), bud_bottom(:), bud_repair(:)

contains

   subroutine check(status, where)
      integer,          intent(in) :: status
      character(len=*), intent(in) :: where
      if (status /= nf90_noerr) call fatal('box_output', trim(where)//': '//trim(nf90_strerror(status)))
   end subroutine

   subroutine def_var(name, dims, units, long_name, id)
      character(len=*), intent(in) :: name, units, long_name
      integer,          intent(in) :: dims(:)
      integer,          intent(out) :: id
      call check(nf90_def_var(ncid, trim(name), nf90_double, dims, id), 'define '//trim(name))
      call check(nf90_put_att(ncid, id, 'units', trim(units)), 'units '//trim(name))
      call check(nf90_put_att(ncid, id, 'long_name', trim(long_name)), 'long_name '//trim(name))
      if (size(dims) > 1) call check(nf90_put_att(ncid, id, '_FillValue', fill), 'fill '//trim(name))
   end subroutine

   subroutine init_output(path, with_budgets, title)
      character(len=*), intent(in) :: path, title
      logical,          intent(in) :: with_budgets
      integer :: j, q, d3(3), d2(2)
      integer :: v_area, v_kbot

      budgets = with_budgets
      call check(nf90_create(path, ior(nf90_clobber, nf90_netcdf4), ncid), 'create '//trim(path))
      call check(nf90_def_dim(ncid, 'layer', nlayer, d_layer), 'dim layer')
      call check(nf90_def_dim(ncid, 'box', nbox, d_box), 'dim box')
      call check(nf90_def_dim(ncid, 'time', nf90_unlimited, d_time), 'dim time')
      d3 = (/d_layer, d_box, d_time/)
      d2 = (/d_box, d_time/)
      call check(nf90_put_att(ncid, nf90_global, 'title', trim(title)), 'title')
      call check(nf90_put_att(ncid, nf90_global, 'source', 'FABM box driver (fabm/src/drivers/box)'), 'source')
      call check(nf90_put_att(ncid, nf90_global, 'layer_order', '1 = surface (operator convention)'), 'order')
      call check(nf90_def_var(ncid, 'time', nf90_double, (/d_time/), v_time), 'time')
      call check(nf90_put_att(ncid, v_time, 'units', trim(time_units)), 'time units')
      call def_var('area', (/d_box/), 'm2', 'box area', v_area)
      call check(nf90_def_var(ncid, 'kbot', nf90_int, (/d_box/), v_kbot), 'kbot')
      call def_var('volume', d3, 'm3', 'box-layer volume integrated by the driver', v_vol)
      call def_var('thickness', d3, 'm', 'layer thickness', v_thick)
      call def_var('temp', d3, 'degC', 'temperature (operator)', v_temp)
      call def_var('salt', d3, 'PSU', 'salinity (operator)', v_salt)

      allocate(v_state(numc))
      do j = 1, n_int
         associate (v => model%interior_state_variables(j))
            call def_var(v%name, d3, v%units, v%long_name, v_state(j))
         end associate
      end do
      do j = 1, n_bt
         associate (v => model%bottom_state_variables(j))
            call def_var(v%name, d2, v%units, v%long_name, v_state(n_int + j))
         end associate
      end do
      do j = 1, n_sf
         associate (v => model%surface_state_variables(j))
            call def_var(v%name, d2, v%units, v%long_name, v_state(n_int + n_bt + j))
         end associate
      end do
      allocate(v_diag_int(size(model%interior_diagnostic_variables)))
      v_diag_int = -1
      do j = 1, size(model%interior_diagnostic_variables)
         associate (v => model%interior_diagnostic_variables(j))
            if (v%save) call def_var(v%name, d3, v%units, v%long_name, v_diag_int(j))
         end associate
      end do
      allocate(v_diag_hz(size(model%horizontal_diagnostic_variables)))
      v_diag_hz = -1
      do j = 1, size(model%horizontal_diagnostic_variables)
         associate (v => model%horizontal_diagnostic_variables(j))
            if (v%save) call def_var(v%name, d2, v%units, v%long_name, v_diag_hz(j))
         end associate
      end do

      allocate(bud_total0(ncq), bud_river(ncq), bud_obc_in(ncq), bud_obc_out(ncq), bud_pe(ncq), bud_transport(ncq), &
               bud_sinking(ncq), bud_bio(ncq), bud_surface(ncq), bud_bottom(ncq), bud_repair(ncq))
      bud_total0 = 0.0_rk; bud_river = 0.0_rk; bud_obc_in = 0.0_rk; bud_obc_out = 0.0_rk; bud_pe = 0.0_rk
      bud_transport = 0.0_rk; bud_sinking = 0.0_rk; bud_bio = 0.0_rk; bud_surface = 0.0_rk; bud_bottom = 0.0_rk
      bud_repair = 0.0_rk
      if (budgets) then
         allocate(v_cq_box(ncq), v_cq_tot(ncq), v_cq_river(ncq), v_cq_obc_in(ncq), v_cq_obc_out(ncq), v_cq_tr(ncq), &
                  v_cq_sink(ncq), v_cq_bio(ncq), v_cq_sf(ncq), v_cq_bf(ncq), v_cq_rep(ncq), v_cq_pe(ncq))
         do q = 1, ncq
            associate (n => cq_names(q), u => trim(cq_units(q))//' m3')
               call def_var(trim(n)//'_box_total', d2, u, trim(n)//' per box incl. interfaces (bed, surface)', v_cq_box(q))
               call def_var(trim(n)//'_total', (/d_time/), u, trim(n)//' domain total', v_cq_tot(q))
               call def_var(trim(n)//'_river', (/d_time/), u, 'cumulative river input', v_cq_river(q))
               call def_var(trim(n)//'_obc_in', (/d_time/), u, 'cumulative open-boundary inflow', v_cq_obc_in(q))
               call def_var(trim(n)//'_obc_out', (/d_time/), u, 'cumulative open-boundary outflow', v_cq_obc_out(q))
               call def_var(trim(n)//'_pe', (/d_time/), u, 'cumulative P-E input (no_precipitation_dilution)', v_cq_pe(q))
               call def_var(trim(n)//'_transport_change', (/d_time/), u, &
                            'cumulative change of the total during transport (= boundary terms up to round-off)', v_cq_tr(q))
               call def_var(trim(n)//'_sinking_change', (/d_time/), u, 'cumulative change during sinking (0)', v_cq_sink(q))
               call def_var(trim(n)//'_bio_change', (/d_time/), u, 'cumulative change during the FABM step', v_cq_bio(q))
               call def_var(trim(n)//'_surface_flux', (/d_time/), u, &
                            'cumulative surface flux (first-stage rates; exact for Euler)', v_cq_sf(q))
               call def_var(trim(n)//'_bottom_flux', (/d_time/), u, &
                            'cumulative pelagic-bed exchange incl. bottom sources (first-stage rates)', v_cq_bf(q))
               call def_var(trim(n)//'_repair', (/d_time/), u, 'cumulative signed amount created by repairs', v_cq_rep(q))
            end associate
         end do
      end if
      call check(nf90_enddef(ncid), 'enddef')
      call check(nf90_put_var(ncid, v_area, area), 'area')
      call check(nf90_put_var(ncid, v_kbot, kbot), 'kbot')
   end subroutine init_output

   subroutine to_layers(s, a)
      ! slot order -> operator layer order, fill below the bed
      real(rk), intent(in)  :: s(nlayer, nbox)
      real(rk), intent(out) :: a(nlayer, nbox)
      integer :: b, l
      a = fill
      do b = 1, nbox
         do l = 1, kbot(b)
            a(l, b) = s(nlayer + 1 - l, b)
         end do
      end do
   end subroutine

   subroutine put3(id, s)
      integer,  intent(in) :: id
      real(rk), intent(in) :: s(nlayer, nbox)
      real(rk) :: a(nlayer, nbox)
      call to_layers(s, a)
      call check(nf90_put_var(ncid, id, a, start=(/1, 1, irec/), count=(/nlayer, nbox, 1/)), 'put 3d')
   end subroutine

   subroutine put2(id, s)
      integer,  intent(in) :: id
      real(rk), intent(in) :: s(nbox)
      call check(nf90_put_var(ncid, id, s, start=(/1, irec/), count=(/nbox, 1/)), 'put 2d')
   end subroutine

   subroutine put1(id, s)
      integer,  intent(in) :: id
      real(rk), intent(in) :: s
      call check(nf90_put_var(ncid, id, (/s/), start=(/irec/), count=(/1/)), 'put 1d')
   end subroutine

   subroutine write_output(t, totals)
      real(rk), intent(in) :: t
      real(rk), intent(in) :: totals(nbox, ncq)
      real(rk) :: c3(nlayer, nbox, numc), h(nbox)
      real(rk), pointer :: p2(:,:), p1(:)
      integer :: j, b, q

      irec = irec + 1
      call check(nf90_put_var(ncid, v_time, (/t/), start=(/irec/), count=(/1/)), 'time')
      call put3(v_vol, vol)
      call put3(v_thick, thick)
      call put3(v_temp, temp)
      call put3(v_salt, salt)
      c3 = reshape(cc, (/nlayer, nbox, numc/))
      do j = 1, n_int
         call put3(v_state(j), c3(:, :, j))
      end do
      do j = n_int + 1, n_int + n_bt
         do b = 1, nbox
            h(b) = c3(kb(b), b, j)
         end do
         call put2(v_state(j), h)
      end do
      do j = n_int + n_bt + 1, numc
         call put2(v_state(j), c3(nlayer, :, j))
      end do
      do j = 1, size(v_diag_int)
         if (v_diag_int(j) == -1) cycle
         p2 => model%get_interior_diagnostic_data(j)
         if (associated(p2)) call put3(v_diag_int(j), p2)
      end do
      do j = 1, size(v_diag_hz)
         if (v_diag_hz(j) == -1) cycle
         p1 => model%get_horizontal_diagnostic_data(j)
         if (associated(p1)) call put2(v_diag_hz(j), p1)
      end do
      if (budgets) then
         do q = 1, ncq
            call put2(v_cq_box(q), totals(:, q))
            call put1(v_cq_tot(q), sum(totals(:, q)))
            call put1(v_cq_river(q), bud_river(q))
            call put1(v_cq_obc_in(q), bud_obc_in(q))
            call put1(v_cq_obc_out(q), bud_obc_out(q))
            call put1(v_cq_pe(q), bud_pe(q))
            call put1(v_cq_tr(q), bud_transport(q))
            call put1(v_cq_sink(q), bud_sinking(q))
            call put1(v_cq_bio(q), bud_bio(q))
            call put1(v_cq_sf(q), bud_surface(q))
            call put1(v_cq_bf(q), bud_bottom(q))
            call put1(v_cq_rep(q), bud_repair(q))
         end do
      end if
      call check(nf90_sync(ncid), 'sync')
   end subroutine write_output

   subroutine close_output()
      if (ncid /= -1) call check(nf90_close(ncid), 'close output')
      ncid = -1
   end subroutine

end module box_output
