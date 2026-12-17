   subroutine save_segment()
      saved%stage=stage
      saved%stage_bad=stage_bad
      saved%in_step=in_step
      saved%t_step=t_step
      saved%stage_t0=stage_t0
      saved%stage_h=stage_h
      saved%sflux_acc=sflux_acc
      saved%bflux_acc=bflux_acc
      saved%led_acc=led_acc
      saved%led_hz_acc=led_hz_acc
      saved%led_face_before=led_face_before
      if (allocated(book_acc)) saved%book_acc=book_acc
      saved%rep_mass=rep_mass
      saved%tr_change=tr_change
      saved%sk_change=sk_change
      saved%bio_change=bio_change
      if (allocated(book_cum)) saved%book_cum=book_cum
      if (allocated(vdt)) saved%vdt=vdt
      saved%cc=cc
      saved%vol=vol
      saved%tbud_river=tbud_river
      saved%tbud_obc_in=tbud_obc_in
      saved%tbud_obc_out=tbud_obc_out
      saved%tbud_pe=tbud_pe
      saved%tbud_vc=tbud_vc
      saved%tbud_ex=tbud_ex
      saved%rep_box_mass=rep_box_mass
      saved%rep_cq=rep_cq
      saved%sflux_cq=sflux_cq
      saved%bflux_cq=bflux_cq
      saved%led_cum=led_cum
      saved%led_hz_cum=led_hz_cum
      saved%led_face_cum=led_face_cum
      saved%bud=bud
      if (allocated(bacc)) saved%bacc=bacc
      saved%rep_box_count=rep_box_count
      saved%current_rec=current_rec
      saved%max_depth=max_depth
      saved%max_substeps_used=max_substeps_used
      saved%n_rhs_evals=n_rhs_evals
      saved%n_euler_fallback=n_euler_fallback
      saved%n_substep_events=n_substep_events
      saved%n_clip_events=n_clip_events
      saved%n_invalid=n_invalid
      saved%n_nonfinite=n_nonfinite
      saved%n_substeps_total=n_substeps_total
      saved%n_pieces_total=n_pieces_total
      saved%n_retries_total=n_retries_total
      saved%nvol_checks=nvol_checks
      saved%t_model=t_model
      saved%smallest_dt=smallest_dt
      saved%max_volume_drift=max_volume_drift
   end subroutine

   subroutine restore_segment()
      stage=saved%stage
      stage_bad=saved%stage_bad
      in_step=saved%in_step
      t_step=saved%t_step
      stage_t0=saved%stage_t0
      stage_h=saved%stage_h
      sflux_acc=saved%sflux_acc
      bflux_acc=saved%bflux_acc
      led_acc=saved%led_acc
      led_hz_acc=saved%led_hz_acc
      led_face_before=saved%led_face_before
      if (allocated(book_acc)) book_acc=saved%book_acc
      rep_mass=saved%rep_mass
      tr_change=saved%tr_change
      sk_change=saved%sk_change
      bio_change=saved%bio_change
      if (allocated(book_cum)) book_cum=saved%book_cum
      if (allocated(vdt)) vdt=saved%vdt
      cc=saved%cc
      vol=saved%vol
      tbud_river=saved%tbud_river
      tbud_obc_in=saved%tbud_obc_in
      tbud_obc_out=saved%tbud_obc_out
      tbud_pe=saved%tbud_pe
      tbud_vc=saved%tbud_vc
      tbud_ex=saved%tbud_ex
      rep_box_mass=saved%rep_box_mass
      rep_cq=saved%rep_cq
      sflux_cq=saved%sflux_cq
      bflux_cq=saved%bflux_cq
      led_cum=saved%led_cum
      led_hz_cum=saved%led_hz_cum
      led_face_cum=saved%led_face_cum
      bud=saved%bud
      if (allocated(bacc)) bacc=saved%bacc
      rep_box_count=saved%rep_box_count
      max_depth=saved%max_depth
      max_substeps_used=saved%max_substeps_used
      n_rhs_evals=saved%n_rhs_evals
      n_euler_fallback=saved%n_euler_fallback
      n_substep_events=saved%n_substep_events
      n_clip_events=saved%n_clip_events
      n_invalid=saved%n_invalid
      n_nonfinite=saved%n_nonfinite
      n_substeps_total=saved%n_substeps_total
      n_pieces_total=saved%n_pieces_total
      n_retries_total=saved%n_retries_total
      nvol_checks=saved%nvol_checks
      t_model=saved%t_model
      smallest_dt=saved%smallest_dt
      max_volume_drift=saved%max_volume_drift
      current_rec=0
      call load_record(saved%current_rec)
      call update_geometry()
      call link_state_global()
      call prepare()
   end subroutine

   subroutine budget_checkpoint(writing)
      use ieee_arithmetic, only: ieee_is_finite
      logical, intent(in) :: writing
      character(6) :: mark
      character(8) :: format_id
      integer :: u,width,ios
      u=checkpoint_unit
      if (writing) then
         write(u) mass_start,bud_total0,bud,tr_change,sk_change,bio_change
         write(u) rep_mass,rep_box_mass,rep_box_count,rep_cq,sflux_cq,bflux_cq
         write(u) tbud_river,tbud_obc_in,tbud_obc_out,tbud_pe,tbud_vc,tbud_ex
         write(u) n_substeps_total,n_pieces_total,n_retries_total,max_substeps_used,max_volume_drift,nvol_checks
         write(u) n_rhs_evals,n_euler_fallback,n_substep_events,n_clip_events,n_invalid,n_nonfinite,max_depth,smallest_dt
         write(u) 'BUDGET04',nbs,output_phase
         if (nbs>0) write(u) interval_start,interval_mass,bacc,vdt
         ! Finite differences in compute_weights round differently at each restart.
         ! Keep the original coefficients for budgets and the bed acceptance test.
         write(u) w_int,w_bt,w_sf
         write(u) 'COMMIT'
      else
         read(u) mass_start,bud_total0,bud,tr_change,sk_change,bio_change
         read(u) rep_mass,rep_box_mass,rep_box_count,rep_cq,sflux_cq,bflux_cq
         read(u) tbud_river,tbud_obc_in,tbud_obc_out,tbud_pe,tbud_vc,tbud_ex
         read(u) n_substeps_total,n_pieces_total,n_retries_total,max_substeps_used,max_volume_drift,nvol_checks
         read(u) n_rhs_evals,n_euler_fallback,n_substep_events,n_clip_events,n_invalid,n_nonfinite,max_depth,smallest_dt
         read(u,iostat=ios) format_id,width,output_phase
         if (ios/=0) call fatal('checkpoint','missing interval budget')
         if (format_id/='BUDGET04'.or.width/=nbs.or.output_phase/=mod(steps_before,nout)) &
            call fatal('checkpoint','incompatible interval budget')
         if (nbs>0) then
            read(u) interval_start,interval_mass
            if (.not.all(ieee_is_finite(interval_mass)).or. &
               .not.(abs(interval_start-(origin+(steps_before-output_phase)*dt_bio))<=time_tol)) &
               call fatal('checkpoint','invalid interval baseline')
            ! Retain the previous inventory across repeated cuts without
            ! duplicating its row or flushing the partial hook and volume.
            read(u) bacc,vdt
            if (.not.all(ieee_is_finite(bacc)).or..not.all(ieee_is_finite(vdt)).or.any(vdt<0)) &
               call fatal('checkpoint','invalid interval accumulators')
         end if
         read(u,iostat=ios) w_int,w_bt,w_sf
         if (ios/=0) call fatal('checkpoint','missing conserved quantity weights')
         if (.not.all(ieee_is_finite(w_int)).or..not.all(ieee_is_finite(w_bt)).or..not.all(ieee_is_finite(w_sf))) &
            call fatal('checkpoint','invalid conserved quantity weights')
         read(u) mark
         if (mark/='COMMIT') call fatal('checkpoint','incomplete host checkpoint')
      end if
      if (writing) then
         call seal_checkpoint(u)
      else
         close(u)
      end if
      checkpoint_unit=0
   end subroutine
