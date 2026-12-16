   subroutine select_fluff(path,host_file,yaml)
      use box_config, only: benthic_interval,gate_trace
      character(*), intent(in) :: path,host_file,yaml
      character(512) :: reason
      logical :: ok
      call read_muse_cfg(path,ok,reason)
      call require_fl(ok,reason)
      if (.not.fluff_on) return
      call require_fl(benthic_interval==1.and.gate_trace=='','requires one exchange per segment and no trial trace')
      muse_uses_excess=particle_cfg%erosion=='excess'
      call preflight_inputs(host_file)
      call require_fl(water_yaml==yaml,'active FABM file mismatch')
   end subroutine

   subroutine initial_number()
      integer :: j
      if (particle_cfg%law%number_slot==0) return
      j=interior_index('P1A_N')
      call require_fl(j>0,'missing P1A number')
      cc(:,j)=particle_cfg%law%water_number
   end subroutine

   subroutine bind_particles()
      integer :: i,j,k,m,b,carbon_id,nitrogen_id
      character(64) :: name
      call require_fl(size(box_identity)==nbox,'operator order')
      call fluff_validate_water(particle_cfg%law,water_yaml)
      omega_id=diagnostic('O3_Om_cal','-')
      j=diagnostic(par_diag,'W/m^2')
      j=diagnostic(kd_diag,'1/m')
      do m=1,nmap
         i=findloc(solute,map_species(m),dim=1)
         if (map_delta(m)/='') then
            j=diagnostic(map_water(m),sol_units(i))
            j=mobile(map_delta(m),sol_units(i))
         else
            j=mobile(map_water(m),sol_units(i))
         end if
      end do
      do i=1,9
         if (dom_only(i)/=0) dom_only(i)=mobile(host_sol(i+8),sol_units(i+8))
      end do
      do j=1,n_int
         name=model%interior_state_variables(j)%name
         k=len_trim(name)
         call require_fl(index(model%interior_state_variables(j)%units,' Fe')==0,'Fe water state')
         if (k>2) call require_fl(name(k-1:k)/='_f','Fe mobile')
      end do
      do m=1,ndep
         i=index('cnp',dep_pool(m)(4:4))
         j=bottom(dep_pool(m),trim(currency(i))//'/m^2')
      end do
      do i=1,npair
         associate(a=>pairs(i))
            if (a%element==1) then
               do k=1,5
                  j=interior_index(trim(a%source)//'_'//fl_elements(k:k))
                  call require_fl((j>0).eqv.any(pairs%slot==a%slot.and.pairs%element==k),'unmatched mobile currency')
               end do
            end if
            a%bottom=bottom(a%collector,a%units)
            a%mobile_id=mobile(a%mobile,a%mobile_units)
            call require_fl(.not.any(pairs(:i-1)%bottom==a%bottom).and. &
               .not.any(pairs(:i-1)%mobile_id==a%mobile_id),'duplicate receiver or return')
            if (a%slot>=9.and.a%element==1) a%pigment=mobile(trim(a%source)//'_Chl','mg/m^3')
            if (a%element==0) then
               aggregate_count_id=a%mobile_id
               count_bottom_id=a%bottom
               nitrogen_id=mobile('P1A_n','mmol N/m^3')
               carbon_id=mobile('P1A_c','mg C/m^3')
               call require_fl(aggregate_count_id/=nitrogen_id,'aliased P1A currencies')
               do b=1,nbox
                  do k=kb(b),nlayer
                     j=cell(k,b)
                     call require_fl((cc(j,carbon_id)>0).eqv.(cc(j,aggregate_count_id)>0),'unmatched P1A IC')
                  end do
               end do
            end if
         end associate
      end do
      do j=1,n_bt
         name=model%bottom_state_variables(j)%name
         call require_fl(name=='SPM_bed'.or.any(pairs%bottom==j).or.any(dep_pool==name),'unowned bottom '//name)
      end do
   contains
      integer function mobile(nm,units)
         character(*), intent(in) :: nm,units
         mobile=interior_index(nm)
         call require_fl(mobile>0,'missing mobile '//nm)
         call require_fl(model%interior_state_variables(mobile)%units==units,'mobile units '//nm)
      end function
      integer function bottom(nm,units)
         character(*), intent(in) :: nm,units
         integer :: l
         bottom=0
         do l=1,n_bt
            if (model%bottom_state_variables(l)%name/=nm) cycle
            call require_fl(bottom==0.and.model%bottom_state_variables(l)%units==units,'collector units '//nm)
            bottom=l
         end do
         call require_fl(bottom>0,'missing collector '//nm)
      end function
      integer function diagnostic(nm,units)
         character(*), intent(in) :: nm,units
         diagnostic=diag_index(nm)
         call require_fl(diagnostic>0,'missing diagnostic '//nm)
         call require_fl(model%interior_diagnostic_variables(diagnostic)%units==units,'diagnostic units '//nm)
      end function
   end subroutine

   ! Inventory the original IC by name, even when the converted YAML no
   ! longer registers the historical Q states. No host balance is cleared here.
   subroutine stage_ownership(oi)
      use box_config, only: init_file
      real(rk), intent(in) :: oi(noi,nbox)
      ! Aligned with oi_name. Penetration depths are not inventory.
      character(5), parameter :: stock(noi)=[character(5)::'Q6_c','Q6_n','Q6_p','Q6_s','','','','', &
         'Q7_c','Q7_n','Q7_p','','','','Q1_c','Q1_n','Q1_p','bL2_c','K5_s','Y2_c','Y4_c']
      character(8), parameter :: target(noi)=[character(8)::'OMf+OMs','ONf+ONs','OPf+OPs','bSi','','','','', &
         'OMs','ONs','OPs','','','','DOC','DON','DOP','CaCO3','Si','Y2','Y4']
      integer :: ncid,i,j,b,k,id,nvars,ndims,dimids(nf90_max_var_dims),width
      logical :: observed(maxm),historical,areal
      real(rk) :: a(nbox),factor
      character(nf90_max_name) :: name
      character(128) :: units
      character(64) :: donor
      logical :: known
      observed=.false.
      allocate(migration(npair,nbox),source=0._rk)
      open(newunit=receipt_unit,status='scratch',form='formatted')
      write(receipt_unit,'(a)') 'box variable units amount disposition debit destination credit adjustment'
      if (aggregate_count_id>0) then
         call require_fl(all(w_bt(:,count_bottom_id)==0).and.all(w_int(:,aggregate_count_id)==0),'count has elemental weight')
      end if
      if (continuing) then
         write(receipt_unit,'(a)') 'paired host '//host_key
         do b=1,nbox
            j=cell(kb(b),b)
            do i=1,npair
               call require_fl(cc(j,n_int+pairs(i)%bottom)>=0,'negative pending collector')
               write(receipt_unit,*) b,pairs(i)%collector,pairs(i)%units,cc(j,n_int+pairs(i)%bottom),' pending 0 host 0 0'
            end do
            do i=1,ndep
               call require_fl(cc(j,n_int+jdep(i))>=0,'negative pending bypass')
               write(receipt_unit,*) b,dep_pool(i),harv_units(i),cc(j,n_int+jdep(i)),' pending 0 host 0 0'
            end do
         end do
         return
      end if
      do b=1,nbox
         call require_fl(all(cc(cell(kb(b),b),n_int+pairs%bottom)==0),'unexplained pending collector')
      end do
      if (init_file=='') then
         do b=1,nbox
            call require_fl(all(cc(cell(kb(b),b),n_int+jdep(:ndep))==0),'unexplained opening bypass')
         end do
         return
      end if
      write(receipt_unit,'(a)') trim(init_file)//' '//ic_key
      call nc(nf90_open(init_file,nf90_nowrite,ncid),'ownership IC')
      call require_unpacked(ncid)
      call nc(nf90_inquire(ncid,nvariables=nvars),'IC inventory')
      do id=1,nvars
         call nc(nf90_inquire_variable(ncid,id,name=name,ndims=ndims,dimids=dimids),'IC field')
         j=findloc(stock,name,dim=1)
         historical=j>0.or.any(route_pool==name).or.index(name,'Q_G')==1
         areal=historical.or.any(untransferred==name).or.any(src_name==name).or. &
            index(name,'_bed_')>0.or.index(name,'Fluff')==1
         if (areal) call require_fl(ndims==1,'invalid opening rank '//name)
         if (index(name,'Fluff')==1) call require_fl(any(pairs%collector==name),'unmapped pending '//name)
         if (len_trim(name)>2) call require_fl(name(len_trim(name)-1:len_trim(name))/='_f','Fe IC')
         if (ndims/=1) cycle
         call nc(nf90_inquire_dimension(ncid,dimids(1),len=width),'IC width')
         if (areal) call require_fl(width==nbox,'invalid opening width '//name)
         if (width/=nbox) cycle
         call nc(nf90_get_var(ncid,id,a),'IC '//name)
         call require_fl(all(ieee_is_finite(a)).and.all(abs(a)<1.e30_rk),'invalid IC '//name)
         if (index(name,'Fluff')==1) call require_fl(all(a==0),'unexplained pending '//name)
         units='host'
         if (nf90_get_att(ncid,id,'units',units)/=nf90_noerr) units='host'
         do i=1,ndep
            if (dep_pool(i)/=name) cycle
            observed(i)=.true.
            do b=1,nbox
               call require_fl(a(b)==cc(cell(kb(b),b),n_int+jdep(i)),'ambiguous bypass opening')
            end do
         end do
         if (historical.or.name=='SPM_bed') then
            call require_fl(all(a>=0),'negative historical inventory')
            if (name=='SPM_bed') then
               units='g/m^2'
            else
               k=index(fl_elements,name(len_trim(name):len_trim(name)))
               call require_fl(k>0,'unknown historical currency '//name)
               call require_fl(units=='host'.or.units==trim(currency(k))//'/m^2','invalid opening units '//name)
               units=trim(currency(k))//'/m^2'
            end if
         end if
         ! A dropped route without an oi slot (e.g. G) needs a verified seed.
         if (historical.and.state_in==''.and.any(a/=0)) then
            call require_fl(j>0,'no constructor credit for '//name)
            factor=1._rk/fl_units(k)
            call require_fl(all(oi(j,:)==a*factor),'unmatched constructor credit '//name)
            do b=1,nbox
               write(receipt_unit,*) b,trim(name),' ',trim(units),a(b),' transfer ',a(b),' ',trim(target(j)),oi(j,b),0
            end do
            cycle
         end if
         known=.false.
         do i=1,npair
            if (pairs(i)%slot<9) cycle
            donor=trim(pairs(i)%source)//'_bed_'//pairs(i)%mobile(len_trim(pairs(i)%mobile):len_trim(pairs(i)%mobile))
            if (donor/=name) cycle
            call require_fl(all(a>=0).and.units==pairs(i)%units,'incompatible legacy live amount '//name)
            factor=pairs(i)%scale
            migration(i,:)=a*factor
            do b=1,nbox
               write(receipt_unit,*) b,trim(name),' ',trim(units),a(b),' migrate ',a(b),pairs(i)%collector, &
                  migration(i,b),0
            end do
            known=.true.
         end do
         if (known) cycle
         call require_fl(index(name,'_bed_')==0.and.index(name,'Q6_live')==0.and.index(name,'Q6_pending')==0, &
            'unidentified live or pending IC '//name)
         do b=1,nbox
            if (name=='SPM_bed') then
               write(receipt_unit,*) b,trim(name),' ',trim(units),a(b),' retained 0 host 0 0'
            else if (name==src_n2_name.or.name=='ben_nit_G4n') then
               write(receipt_unit,*) b,trim(name),' ',trim(units),a(b),' historical_export 0 excluded 0 0'
            else if (state_in/='') then
               write(receipt_unit,*) b,trim(name),' ',trim(units),a(b),' superseded 0 seed 0 0'
            else if (any(untransferred==name).or.any(src_name==name)) then
               write(receipt_unit,*) b,trim(name),' ',trim(units),a(b),' superseded 0 constructor 0 ',-a(b)
            else
               write(receipt_unit,*) b,trim(name),' ',trim(units),a(b),' historical 0 constructor_ledger 0 0'
            end if
         end do
      end do
      call nc(nf90_close(ncid),'ownership IC')
      do i=1,ndep
         if (observed(i)) cycle
         do b=1,nbox
            call require_fl(cc(cell(kb(b),b),n_int+jdep(i))==0,'undocumented bypass opening')
         end do
      end do
      if (aggregate_count_id>0) then
         i=findloc(pairs%mobile,'P1A_c',dim=1)
         call require_fl(all((migration(i,:)>0).eqv.(migration(npair,:)>0)),'legacy P1A requires measured count')
      end if
   end subroutine

   subroutine accept_opening(credits,tr)
      real(rk), intent(in) :: credits(:,:),tr(:,:)
      integer :: b,i,e,u,ios
      real(rk) :: unique(7)
      character(2048) :: row
      logical :: valid
      valid=all(ieee_is_finite(credits)).and.all(ieee_is_finite(bed_inv)).and.all(ieee_is_finite(tr))
      do b=1,nbox
         valid=valid.and.all(credits(:npair,b)==migration(:,b)).and.credits(npair+1,b)==ownership.and. &
            all(credits(npair+2:npair+4,b)>=0)
         unique=credits(npair+5:,b)
         do i=1,npair
            e=pairs(i)%element
            if (e>0) unique(e)=unique(e)+migration(i,b)
         end do
         valid=valid.and.all(abs(unique-bed_inv(:,b))<=1.e-12_rk*max(1._rk,abs(unique)))
         if (continuing) valid=valid.and.all(abs(bed_prev(:,b)-bed_cur_column(b))<= &
            1.e-12_rk*max(1._rk,abs(bed_prev(:,b))))
         write(receipt_unit,*) b,trim(box_identity(b)),' opening bed including F ',bed_inv(:,b), &
            ' Fe2 SO4 Ca ',credits(npair+2:npair+4,b)
         if (state_in/='') then
            write(receipt_unit,*) b,trim(state_in),' ',sha256(box_path(state_in,b,'state'))
         else
            write(receipt_unit,*) b,' constructor adjustment ',credits(npair+5:npair+8,b)-tr(:,b)
         end if
      end do
      call decide(nbox,valid)
      if (.not.continuing) then
         do i=1,ndep
            do b=1,nbox
               cc(cell(kb(b),b),n_int+jdep(i))=0
            end do
         end do
      end if
      rewind(receipt_unit)
      open(newunit=u,file=trim(out_dir)//'/ownership.txt',status='new')
      do
         read(receipt_unit,'(a)',iostat=ios) row
         if (ios<0) exit
         write(u,'(a)') trim(row)
      end do
      close(u)
      close(receipt_unit)
      call link_state_global()
   end subroutine

   function bed_cur_column(b) result(stock)
      integer, intent(in) :: b
      real(rk) :: stock(7)
      stock=bed_inv(:,b)
      stock(2)=stock(2)+bed_exp(1,b)
   end function

   ! Provisional water, particles and bypasses live in trial. No cumulative
   ! operand or host state changes until all columns have reconciled.
   subroutine exchange_segment(t)
      use box_config, only: dt_bio
      use sed_fluff, only: fluff_pigment
      real(rk), intent(in) :: t
      real(rk), pointer :: omega(:,:)
      real(rk), allocatable, target :: trial(:,:)
      real(rk), allocatable :: v(:,:),r(:,:)
      real(rk) :: tot0(nbox,ncq),tot1(nbox,ncq),m0(numc),m1(numc),dw,de,cum,sc,dbed
      real(rk) :: h,actual,want,old,delta,amount,prev,new,wet,sulfur,err_map,err_cq,available
      real(rk) :: harvest(nbox,ndep+npair),boundary(7,nbox)
      integer :: b,m,j,k,i,q,e,jt,ix,last,z,wi,fi,ierr,req(nbox),status(MPI_STATUS_SIZE)
      logical :: valid
      call positions(ix,last,z)
      wi=last+2*npair
      allocate(v(len_step(),nbox),r(len_reply(),nbox),trial(0:ncell-1,numc))
      call require_fl(t>t_last.and.check_finite_used(cc)==0,'invalid accepted host')
      call refresh_outputs(t)
      omega=>model%get_interior_diagnostic_data(omega_id)
      call require_fl(associated(omega),'missing O3_Om_cal')
      trial=cc
      call compute_totals(cc,tot0)
      call state_mass(cc,m0)
      v=0
      do b=1,nbox
         k=kb(b)
         j=cell(k,b)
         call require_fl(ieee_is_finite(area(b)).and.area(b)>0,'invalid box area')
         h=vol(k,b)/area(b)
         v(:6,b)=[accepted_s,t-t_last,h,temp(k,b),salt(k,b),bed_par(b)]
         do m=1,nmap
            v(6+m,b)=host_value(m,b)*map_scale(m)
         end do
         do m=1,ndep
            v(6+nmap+m,b)=cc(j,n_int+jdep(m))*dep_scale(m)
         end do
         v(ix,b)=rec_time(current_rec)-origin
         select case(particle_cfg%erosion)
         case('excess')
            v(ix+1,b)=tau_exc_fluff(b)
         case('stress')
            v(ix+1,b)=taub(b)
         end select
         v(ix+2,b)=omega(k,b)
         v(ix+3,b)=merge(1._rk,0._rk,h>0)
         v(ix+4:,b)=cc(j,n_int+pairs%bottom)*pairs%scale
         call check_request(v(:,b),dt_bio)
      end do
      sequence=sequence+1
      do b=1,nbox
         call MPI_Send(sequence,1,MPI_INTEGER,b,tag_sequence,comm,ierr)
         call MPI_Isend(v(:,b),len_step(),MPI_DOUBLE_PRECISION,b,tag_step,comm,req(b),ierr)
      end do
      do b=1,nbox
         call MPI_Recv(r(:,b),len_reply(),MPI_DOUBLE_PRECISION,b,tag_reply,comm,status,ierr)
         call MPI_Get_count(status,MPI_DOUBLE_PRECISION,i,ierr)
         if (i/=len_reply()) r(2*nmap+15,b)=0
      end do
      call MPI_Waitall(nbox,req,MPI_STATUSES_IGNORE,ierr)
      valid=all(ieee_is_finite(r))
      harvest=0
      sulfur=0
      err_map=0
      err_cq=0
      do b=1,nbox
         if (.not.valid) exit
         j=cell(kb(b),b)
         h=v(3,b)
         wet=v(2,b)*v(ix+3,b)/86400
         valid=r(z+9,b)==sequence.and.r(2*nmap+15,b)==1.and.r(wi+16,b)==0.and. &
            abs(r(z+8,b)-wet)<=max(1.e-12_rk,check_tol*wet).and.all(r(last+1:wi,b)>=0).and. &
            all(r(z+1:z+7,b)>=0).and.all(r(:nmap,b)>=0)
         if (.not.valid) exit
         boundary(:,b)=r(off_blk()+2:off_blk()+8,b)-r(off_blk()+9:off_blk()+15,b)
         if (h==0) then
            valid=all(r(last+1:z,b)==0).and.all(r(off_blk()+1:last,b)==0).and. &
               all(r(nmap+1:2*nmap,b)==wacc(:,b)).and.all(r(2*nmap+1:2*nmap+7,b)==bed_inv(:,b))
            cycle
         end if
         do m=1,ndep
            jt=n_int+jdep(m)
            harvest(b,m)=trial(j,jt)
            trial(j,jt)=0
         end do
         do m=1,nmap
            jt=idl(m)
            old=cc(j,jt)
            if (is_diag(m)) then
               trial(j,jt)=old+(r(m,b)-v(6+m,b))/map_scale(m)
            else
               trial(j,jt)=r(m,b)/map_scale(m)
            end if
            dw=(trial(j,jt)-old)*map_scale(m)*h
            fi=0
            if (map_species(m)=='O2') fi=1
            if (map_species(m)=='TA') fi=2
            prev=0
            new=0
            if (fi>0) then
               prev=feox(fi,b)
               new=r(2*nmap+11+fi,b)
            end if
            call recon_terms(r(nmap+m,b),wacc(m,b),new,prev,de,cum)
            sc=recon_scale(abs(r(m,b))*h,de,cum,check_tol)
            err_map=max(err_map,abs(dw-de)/sc)
         end do
         do i=1,9
            if (dom_only(i)>0) call increment(dom_only(i),r(wi+i,b)*fl_units(mod(i-1,3)+1))
         end do
         do i=1,npair
            associate(a=>pairs(i))
               jt=n_int+a%bottom
               available=cc(j,jt)
               actual=r(last+i,b)*a%inverse
               ! Wet offers are fully consumed. Account for subtraction of
               ! large running native totals before snapping roundoff to zero.
               sc=max(check_tol*available,64*epsilon(1._rk)*harv_cum(b,ndep+i))
               if (abs(actual-available)>sc) valid=.false.
               trial(j,jt)=0
               harvest(b,ndep+i)=available-trial(j,jt)
               if (abs(harvest(b,ndep+i)-actual)>sc) valid=.false.
               amount=r(last+npair+i,b)*a%inverse
               if (a%pigment>0) then
                  want=fluff_pigment(amount,cc(j,a%mobile_id),cc(j,a%pigment),particle_cfg%law%chl(a%slot-8))
                  call increment(a%pigment,want)
               end if
               call increment(a%mobile_id,amount)
            end associate
         end do
         if (iso4b>0) then
            call increment(iso4b,r(off_blk()+1,b))
            sulfur=sulfur+r(off_blk()+1,b)*area(b)
         end if
      end do
      valid=valid.and.err_map<=check_tol.and.check_finite_used(trial)==0
      if (valid) then
         call link_state(trial)
         valid=linked_state_valid(trial)
         call link_state_global()
      end if
      if (valid) then
         call compute_totals(trial,tot1)
         call state_mass(trial,m1)
         do q=1,ncqm
            e=cq_element(q)
            do b=1,nbox
               new=r(2*nmap+e,b)
               if (e==2) new=new+r(2*nmap+8,b)
               dbed=new-bed_prev(e,b)-boundary(e,b)
               sc=max(abs(tot0(b,iq(q))),abs(new*area(b)),tiny(1._rk))
               err_cq=max(err_cq,abs(tot1(b,iq(q))-tot0(b,iq(q))+dbed*area(b))/sc)
            end do
         end do
         valid=err_cq<=check_tol.and.all(ieee_is_finite(tot1))
      end if
      if (.not.valid) then
         write(*,*) 'MUSEFL02 rejected sequence, box, map and inventory errors ',sequence,b,err_map,err_cq
         rejected=.true.
         return
      end if
      call decide(nbox,.true.)
      cc=trial
      call link_state_global()
      wacc=r(nmap+1:2*nmap,:)
      bed_inv=r(2*nmap+1:2*nmap+7,:)
      bed_exp=r(2*nmap+8:2*nmap+11,:)
      feox=r(2*nmap+12:2*nmap+13,:)
      nsplit_max=max(nsplit_max,nint(maxval(r(2*nmap+14,:))))
      bnd_last=boundary
      bnd_cum=bnd_cum+boundary
      so4_book_sum=so4_book_sum+sulfur
      harv_cum=harv_cum+harvest
      max_res_map=max(max_res_map,err_map)
      max_res_cq=max(max_res_cq,err_cq)
      bud_bed=bud_bed+(tot1-tot0)
      bud(:,:,it_bed)=bud_bed
      mass_bed=mass_bed+(m1-m0)
      bed_prev=bed_cur_all()
      n_bed_steps=n_bed_steps+1
      t_last=t
      accepted_s=v(1,1)+v(2,1)
   contains
      subroutine increment(destination,x)
         integer, intent(in) :: destination
         real(rk), intent(in) :: x
         real(rk) :: baseline,change
         baseline=trial(j,destination)
         trial(j,destination)=baseline+x/h
         change=(trial(j,destination)-baseline)*h
         if (abs(change-x)>max(check_tol*abs(x),64*epsilon(1._rk)*abs(baseline*h))) valid=.false.
      end subroutine
   end subroutine
