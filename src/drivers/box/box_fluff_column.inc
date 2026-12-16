   subroutine verify_particles()
      call require_fl(layer%cfg%law%fe_fate=='none'.and.all(layer%stock(5,:)==0).and. &
         all(layer%start(5,:)==0).and.layer%total%water(16)==0.and.all(layer%total%graze==0).and. &
         layer%total%number_graze==0.and.all(layer%stock>=0).and.all(ieee_is_finite(layer%stock)), &
         'invalid particle stock, grazing or Fe')
      associate(f=>layer%total)
         call require_fl(all([f%harvest(5,:),f%entry(5,:),f%erosion(5,:),f%aut(5,:),f%ox(5,:),f%death(5,:), &
            f%mix(5,:),f%lysis(5,:),f%mpb(5,:),f%bed(5,:),layer%input(5,:)]==0),'particle Fe transfer')
      end associate
      call require_fl(ieee_is_finite(layer%number).and.layer%number>=0,'invalid aggregate number')
      if (allocated(layer%tag)) call require_fl(all(layer%tag(:,5,:)==0),'particle Fe label')
      associate(j=>layer%cfg%law%number_slot)
         if (j>0) call require_fl((layer%stock(1,j)>0).eqv.(layer%number>0),'aggregate number')
      end associate
   end subroutine

   ! Check before the Q7 move, while Q6 and Q7 still have distinct donors.
   ! start_fluff may already have moved part of each donor into F.
   subroutine verify_constructor(oi)
      real(rk), intent(in) :: oi(noi)
      integer, parameter :: pore(3)=[iDOC,iDON,iDOP]
      real(rk) :: actual,expected,fresh(3)
      integer :: j,e
      fresh=om_fresh_c*[1._rk,pp%n_f,pp%p_f]
      do j=1,noi
         expected=oi(j)
         if (expected<0) cycle  ! namelist default
         e=index('cnp',oi_name(j)(4:4))
         select case(oi_name(j))
         case('q1_c','q1_n','q1_p')
            actual=sediment_inventory([pore(e)])
         case('q6_c','q6_n','q6_p','q7_c','q7_n','q7_p')
            if (om_init=='toc') then
               call require_fl(expected==0,'TOC replaces constructor credit '//oi_name(j))
               cycle
            end if
            if (oi_name(j)(:2)=='q6') then
               expected=expected+fresh(e)
               actual=sediment_inventory(fl_bed_ids(e,[1,3]))+sum(layer%stock(e,1:6))
            else
               actual=sediment_inventory([fl_bed_ids(e,4)])+layer%stock(e,7)
            end if
         case('q6_s')
            actual=sediment_inventory([iBSi])
         case('bl2_c')
            actual=sediment_inventory([iCaCO3])
         case('si_inv')
            actual=sediment_inventory([iSi])
         case('y2_c')
            actual=yf(1,1)
         case('y4_c')
            actual=yf(1,2)
         case default
            cycle  ! penetration depth
         end select
         call require_fl(abs(actual-expected)<=1.e-9_rk*expected,'unmatched constructor credit '//oi_name(j))
      end do
   end subroutine

   subroutine migrate(v,credits)
      real(rk), intent(in) :: v(:)
      real(rk), intent(out) :: credits(:)
      real(rk) :: opening(7),x
      integer :: i,j,e
      call require_fl(all(ieee_is_finite(w)).and.all(w([iFe2,iCa,iSO4])>=0),'opening shadows')
      opening=inventory_with_fluff()
      credits=0
      do i=1,npair
         x=v(5+nmap+noi+i)
         if (x==0) cycle
         j=pairs(i)%slot
         e=pairs(i)%element
         if (e==0) then
            layer%number=x
            layer%number_start=x
            credits(i)=layer%number
         else
            layer%stock(e,j)=x
            layer%start(e,j)=x
            credits(i)=layer%stock(e,j)
         end if
      end do
      call verify_particles()
      credits(npair+1:)=[real(ownership,rk),hw*w([iFe2,iSO4,iCa]),opening]
   end subroutine

   ! Keep the native counters in their original arithmetic order. FLUFF2
   ! already owns the particle totals and the running recruitment O2 mean.
   subroutine shadow_file(path,id,writing,next_snap)
      character(*), intent(in) :: path
      integer, intent(in) :: id
      logical, intent(in) :: writing
      real(rk), intent(inout) :: next_snap
      character(8) :: sig,block_id
      character(6) :: mark
      character(64) :: key
      integer :: u,seq,boxid,widths(2),stat
      real(rk) :: sec,amount(3),height
      if (writing) then
         open(newunit=u,file=path,status='new',access='stream',form='unformatted')
         write(u) magic,shadow_id,context_key,id,sequence,accepted_s,nspec,nreac
         write(u) hw,hw*w([iFe2,iSO4,iCa]),w,ext_temp,ext_par,salinity,surf_cs,fac_tur,fac_irr,adv_factor
         write(u) n2_out,so4_in,ca_in,fe_back,feox_o2,feox_ta,so4_acc_prev,rec_d,istep_now,nsplit_used
         write(u) t_d,t_out_last,next_snap,acc,acc_last,acc_plant,acc_plant_last,bur_acc,bur_acc_last
         write(u) surf_o2_acc,surf_o2_last,bdg_pacc,bdg_pacc_last,mpb_acc_last,rxn_acc
         write(u) sg_acc,osup_acc,osup_dev,osup_rdev,rec_acc,rec_req,rec_t,rec_smin,rec_nstep
         write(u) chem47,transport47,time47,mass_rxn47,fe3c_acc,feslag_acc
         write(u) surface_acc49,mechanism_acc49,photons_acc49
         ! budget_report must difference against the same run origin as the CSVs.
         write(u) inv0x,inv0_o2ta,inv0_dic,inv0_mpb,inv0_lab,inv0_fe3c,inv0_feslag,inv0_s43,fl_mpb_base
         write(u) dep_acc,age_acc,pel_total,irr_ox_acc,air44,flush44,photons44,dry_duration42,dry_dep42
         write(u) crop_acc,feed40_acc,dark_acc,dlim_acc,sto_acc,mpb_abs_acc,y_hold,engine_hold_acc,hold_low
         write(u) e_mpb,e_mpb_lit,e_sg,e_sg_lit,gross_o2,e_mpb_tol,e_sg_tol,n_mar_excess,n_carb_redo
         write(u) diagnostic_headers,'COMMIT'
      else
         open(newunit=u,file=path,status='old',action='read',access='stream',form='unformatted')
         read(u,iostat=stat) sig,block_id,key,boxid,seq,sec,widths
         call require_fl(stat==0,'missing shadow header')
         call require_fl(sig==magic.and.block_id==shadow_id.and.key==context_key.and.id==boxid.and. &
            seq==sequence.and.sec==accepted_s.and.all(widths==[nspec,nreac]),'incompatible shadow continuation')
         read(u) height,amount,w,ext_temp,ext_par,salinity,surf_cs,fac_tur,fac_irr,adv_factor
         read(u) n2_out,so4_in,ca_in,fe_back,feox_o2,feox_ta,so4_acc_prev,rec_d,istep_now,nsplit_used
         read(u) t_d,t_out_last,next_snap,acc,acc_last,acc_plant,acc_plant_last,bur_acc,bur_acc_last
         read(u) surf_o2_acc,surf_o2_last,bdg_pacc,bdg_pacc_last,mpb_acc_last,rxn_acc
         read(u) sg_acc,osup_acc,osup_dev,osup_rdev,rec_acc,rec_req,rec_t,rec_smin,rec_nstep
         read(u) chem47,transport47,time47,mass_rxn47,fe3c_acc,feslag_acc
         read(u) surface_acc49,mechanism_acc49,photons_acc49
         read(u) inv0x,inv0_o2ta,inv0_dic,inv0_mpb,inv0_lab,inv0_fe3c,inv0_feslag,inv0_s43,fl_mpb_base
         read(u) dep_acc,age_acc,pel_total,irr_ox_acc,air44,flush44,photons44,dry_duration42,dry_dep42
         read(u) crop_acc,feed40_acc,dark_acc,dlim_acc,sto_acc,mpb_abs_acc,y_hold,engine_hold_acc,hold_low
         read(u) e_mpb,e_mpb_lit,e_sg,e_sg_lit,gross_o2,e_mpb_tol,e_sg_tol,n_mar_excess,n_carb_redo
         read(u,iostat=stat) diagnostic_headers,mark
         call require_fl(stat==0,'incomplete shadow continuation')
         call require_fl(mark=='COMMIT'.and.height>0.and.all(amount>=0).and.all(amount==height*w([iFe2,iSO4,iCa])).and. &
            all(ieee_is_finite([height,amount,w,ext_temp,ext_par,salinity,n2_out,so4_in,ca_in,fe_back,feox_o2, &
            feox_ta,so4_acc_prev,rec_d,t_d,t_out_last,next_snap,acc,acc_last,acc_plant,acc_plant_last,bur_acc, &
            bur_acc_last,surf_o2_acc,surf_o2_last,bdg_pacc,bdg_pacc_last,mpb_acc_last,rxn_acc])), &
            'invalid shadow continuation')
         call require_fl(abs(t_d*86400._rk-sec)<=8*spacing(max(1._rk,sec)).and.t_out_last>=0.and.t_out_last<=t_d.and. &
            (bed_snap_days<=0.or.next_snap>t_d),'invalid shadow clocks')
         ! Retain exact concentrations, including the last wet water for a hold.
         call set_water_height(height)
         cpar%salinity=salinity
      end if
      close(u)
   end subroutine

   ! The native first-row call creates these files and selects a build- and
   ! configuration-dependent reaction width. Save its headers once so later
   ! legs can open just the headers without advancing any native baseline.
   subroutine native_headers()
      call diagnostic_header('fluff.csv',diagnostic_headers(1))
      call diagnostic_header('fluff_exchange.csv',diagnostic_headers(2))
      if (.not.rxn_csv) return
      call diagnostic_header('rxn_acc.csv',diagnostic_headers(3),urxn)
      call diagnostic_header('sg_acc.csv',diagnostic_headers(4),usga)
      if (bp%f_osupply) call diagnostic_header('osup_acc.csv',diagnostic_headers(5),uosup)
      if (any(bp%f_rec_rate>0)) call diagnostic_header('rec_acc.csv',diagnostic_headers(6),urcrt)
   end subroutine

   subroutine diagnostic_header(name,header,unit)
      character(*), intent(in) :: name
      character(*), intent(inout) :: header
      integer, optional, intent(inout) :: unit
      character(:), allocatable :: path
      integer :: file_unit
      path=trim(out_dir)//'/'//name
      if (continuing) then
         call require_fl(header/='','missing native header '//name)
         open(newunit=file_unit,file=path,status='new',action='write')
         write(file_unit,'(a)') trim(header)
      else
         if (present(unit)) close(unit)
         open(newunit=file_unit,file=path,status='old',action='read')
         read(file_unit,'(a)') header
         call require_fl(len_trim(header)<len(header),'native header too long '//name)
      end if
      close(file_unit)
      if (present(unit)) open(newunit=unit,file=path,status='old',action='write',position='append')
   end subroutine

   function accepted_exchange() result(x)
      real(rk) :: x(nspec)
      x=acc+acc_plant+fluff_water(layer%total)
#ifdef MUSE_DOM_CNP
      if (carbon_only) then
         x(iDON)=x(iDON)+x(iDONSL)+x(iDONR)
         x(iDOP)=x(iDOP)+x(iDOPSL)+x(iDOPR)
      end if
#endif
   end function

   subroutine stage_offers(v)
      real(rk), intent(in) :: v(:)
      type(fluff_segment) :: segment
      integer :: i,k,j,e
      k=8+nmap+ndep
      segment=fluff_segment()
      segment%start_s=v(1)
      segment%seconds=v(2)
      segment%height=v(3)
      segment%temp=v(4)
      segment%o2=w(iO2)
      segment%si=w(iSi)
      segment%stress=v(k+1)
      segment%omega=v(k+2)
      do i=1,npair
         j=pairs(i)%slot
         e=pairs(i)%element
         if (e==0) then
            segment%number=v(k+3+i)
         else
            segment%offer(e,j)=v(k+3+i)
         end if
      end do
      call require_fl(all(ieee_is_finite([w,dep,hw,ext_temp,ext_par])).and.hw>0.and. &
         all(w(ksp(:nmap))>=0),'invalid native water input')
      call verify_particles()
      call fluff_stage(layer,segment,accepted_s)
      fl_omega=segment%omega
   end subroutine

   subroutine make_receipt(v,r,before,stock0,wet0)
      real(rk), intent(in) :: v(:),stock0(5,nfl),wet0
      type(fluff_flux), intent(in) :: before
      real(rk), intent(inout) :: r(:)
      type(fluff_state) :: start_layer
      type(fluff_step) :: trial
      real(rk) :: exchange(nspec),wet,eroded(5,nsource)
      integer :: i,j,e,k,last,z
      call positions(k,last,z)
      layer%input=0
      layer%number_input=0
      call verify_particles()
      start_layer%cfg=layer%cfg
      start_layer%stock=stock0
      trial%stock=layer%stock
      ! Only the operands of the native electron equation are needed.
      associate(f=>trial%flux,a=>layer%total)
         f%harvest=a%harvest-before%harvest
         f%erosion=a%erosion-before%erosion
         f%water=a%water-before%water
         f%ox=a%ox-before%ox
         f%bed=a%bed-before%bed
         f%pore=a%pore-before%pore
         f%mpb=a%mpb-before%mpb
         call require_fl(fluff_electron_ok(start_layer,trial),'accepted fluff electron balance')
         eroded=0
         do j=1,nfl
            eroded(:,carrier(j))=eroded(:,carrier(j))+f%erosion(:,j)
         end do
         do i=1,npair
            j=pairs(i)%slot
            e=pairs(i)%element
            if (e==0) then
               r(last+i)=a%number_in-before%number_in
               r(last+npair+i)=a%number_out-before%number_out
            else
               r(last+i)=f%harvest(e,j)
               r(last+npair+i)=eroded(e,j)
               eroded(e,j)=0
            end if
         end do
         call require_fl(all(eroded==0).and.f%water(16)==0,'unregistered particle return')
         r(z-16:z)=f%water
      end associate
      wet=layer%wet-wet0
      r(z+1:z+9)=[fluff_inventory(layer),wet,real(sequence,rk)]
      r(2*nmap+1:2*nmap+7)=inventory_with_fluff()
      exchange=accepted_exchange()
      r(nmap+1:2*nmap)=exchange(ksp(:nmap))
      if (v(k+3)==0) then
         r(:nmap)=v(7:6+nmap)
         r(off_blk()+1:off_blk()+nblk)=0
      end if
      call require_fl(all(ieee_is_finite(r)),'invalid provisional reply')
   end subroutine
