   ! Resolve once, before either client or the server asks for a packet length.
   logical function build_tables(msg) result(ok)
      use ieee_arithmetic, only: ieee_is_finite
#ifdef MUSE_GCLASS
      use sed_network_c, only: gclass_deposition
#endif
      character(*), intent(out) :: msg
      integer :: j,e,i,k,m,g
      character(64) :: pool
      character(5) :: els
      character(3), parameter :: org(3)=['OM ','ON ','OP '], doc(3)=['DOC','DON','DOP']
      character(4), parameter :: classes='fmsr'
      character(2), parameter :: legacy(3)=['R4','R6','R8']
      logical :: needed(9),mapped(17),used(maxm)
      real(mrk) :: factor
      ok=.false.
      associate(p=>particle_cfg,a=>particle_cfg%law)
         msg='fluff requires explicit Fe fate none, zero particle Fe and both water keys'
         if (a%fe_fate/='none'.or.any(index(a%elements,'f')>0).or.a%yaml_hash==0.or.a%record_hash==0) return
         msg='fluff requires one erosion owner, seawater reset, N2 removal and a free bed'
         if (nres/=0.or.any(res_water/='').or.any(res_scale/=1).or.ero_file/=''.or.bed_hold_dir/=''.or. &
             .not.reset_so4.or..not.remove_n2.or.p%return_fast) return
         msg='invalid fluff start or tolerance'
         continuing=p%initial=='restart'
         if (continuing.and.state_in=='') return
         if (fluff_save_steps<0.or.(fluff_save_steps>0.and.state_out=='')) return
         if (.not.continuing.and.p%initial/='zero'.and.p%initial/='redistribute') return
         if (.not.ieee_is_finite(check_tol).or.check_tol<=0) return
         msg='fluff law disagrees with compiled G layout'
#ifdef MUSE_GCLASS
         if (.not.p%gclass) return
#else
         if (p%gclass) return
#endif
         msg='invalid or incomplete dissolved map'
         mapped=.false.
         if (any(map_delta(nmap+1:)/='')) return
         do m=1,nmap
            j=findloc(solute,map_species(m),dim=1)
            if (j==0) return
            if (mapped(j).or.map_water(m)/=host_sol(j)) return
            if (j==8) then
               if (map_delta(m)/='O3_bioalk') return
            else if (map_delta(m)/='') then
               return
            end if
            factor=merge(1._mrk/fl_units(1),1._mrk,any(j==[9,12,15]))
            if (.not.ieee_is_finite(map_scale(m)).or.abs(map_scale(m)-factor)>1.e-14_mrk) return
            mapped(j)=.true.
         end do
         if (.not.all(mapped(:11))) return
         needed=fluff_dom_required(a)
#ifdef MUSE_DOM_CNP
         if (any(p%water_only/='').or.any(needed.and..not.mapped(9:))) return
#else
         if (nmap/=11.or.a%b>0) return
         if (any(p%water_only(:count(p%water_only/=''))=='')) return
         do k=1,count(p%water_only/='')
            j=findloc(host_sol(9:),p%water_only(k),dim=1)
            if (j<4) return
            if (dom_only(j)/=0.or..not.needed(j)) return
            dom_only(j)=-1
         end do
         if (any(needed.and..not.mapped(9:).and.dom_only==0)) return
#endif
         msg='invalid particle source, currency, order or product'
         if (a%mobile(8)/='L2'.or.a%kdiss/=.03_mrk.or.a%ndiss/=2.22_mrk) return
         if (p%gclass) then
            do j=4,7
               write(pool,'("POM_G",i0)') j-3
               if (a%mobile(j)/=pool.or.a%elements(j)/='cnps') return
            end do
         else
            if (any(a%mobile(:3)/=legacy).or.a%elements(2)/='cnps') return
         end if
         npair=sum(len_trim(a%elements))+merge(1,0,a%number_slot>0)
         if (npair>81) return
         allocate(pairs(npair))
         i=0
         do j=1,16
            if (a%mobile(j)=='') cycle
            if (j>9) then
               if (a%mobile(j-1)=='') return
            end if
            if (any(a%mobile(:j-1)==a%mobile(j))) return
            if (j/=8.and.a%elements(j)/='cnp'.and.a%elements(j)/='cnps') return
            if ((a%mobile(j)=='P1A').neqv.(a%number_slot==j)) return
            els=a%elements(j)
            do e=1,len_trim(els)
               i=i+1
               associate(row=>pairs(i))
                  row%slot=j
                  row%element=e
                  row%source=a%mobile(j)
                  write(row%collector,'("Fluff",i0,"_",a)') j,els(e:e)
                  row%mobile=trim(row%source)//'_'//els(e:e)
                  row%inverse=fl_units(e)
                  row%scale=1/row%inverse
                  row%units=trim(currency(e))//'/m^2'
                  row%mobile_units=trim(currency(e))//'/m^3'
               end associate
            end do
         end do
         if (a%number_slot>0) then
            associate(row=>pairs(npair))
               row%slot=a%number_slot
               row%element=0
               row%source='P1A'
               row%collector='FluffCount_number'
               row%mobile='P1A_N'
               row%scale=1
               row%inverse=1
               row%units='mg C/m^2'
               row%mobile_units='mg C/m^3'
            end associate
         end if

         ! Keep the complete old Q map for the descriptor and the ownership pass.
         nroutes=ndep
         route_pool=dep_pool
         route_scale=dep_scale
         route_target=dep_species
         route_fraction=dep_fraction
         used=.false.
         msg='unsupported deposition route, target, fraction or scale'
         if (any(route_target(:,nroutes+1:)/='').or.any(route_fraction(:,nroutes+1:)/=0)) return
         do m=1,nroutes
            if (any(route_pool(:m-1)==route_pool(m))) return
            if (.not.all(ieee_is_finite(route_fraction(:,m))).or.any(route_fraction(:,m)<0)) return
            if (any(route_target(:,m)==''.and.route_fraction(:,m)/=0)) return
            if (.not.ieee_is_finite(route_scale(m))) return
#ifdef MUSE_GCLASS
            call gclass_deposition(route_pool(m),route_target(:,m),route_fraction(:,m))
#endif
         end do
         if (.not.route('bL2_c','CaCO3',1)) return
         do e=1,3
            pool='Q1_'//fl_elements(e:e)
            if (.not.p%gclass.or.any(a%q1(e,:)>0).or.any(route_pool==pool)) then
               if (.not.route(pool,doc(e),e)) return
            end if
            if (p%gclass) cycle
            if (.not.route('Q7_'//fl_elements(e:e),trim(org(e))//'s',e)) return
            if (.not.route('Q6_'//fl_elements(e:e),trim(org(e))//'f',e,trim(org(e))//'r')) return
         end do
         if (p%gclass) then
            do g=1,4
               do e=1,4
                  write(pool,'("Q_G",i0,"_",a)') g,fl_elements(e:e)
                  if (e==4) then
                     if (.not.route(pool,'bSi',e)) return
                  else
                     if (.not.route(pool,trim(org(e))//classes(g:g),e)) return
                  end if
               end do
            end do
         else
            if (.not.route('Q6_s','bSi',4)) return
         end if
         if (.not.all(used(:nroutes))) return
         call fluff_check(p)
      end associate

      msg='only explicit direct Q1 bypasses are allowed'
      ndep=count(bypass_pool/='')
      dep_pool=''
      dep_species=''
      dep_fraction=0
      dep_scale=1
      do m=1,ndep
         i=findloc(route_pool,bypass_pool(m),dim=1)
         if (i==0.or.index(bypass_pool(m),'Q1_')/=1.or.any(bypass_pool(:m-1)==bypass_pool(m))) return
         dep_pool(m)=route_pool(i)
         dep_species(:,m)=route_target(:,i)
         dep_fraction(:,m)=route_fraction(:,i)
         dep_scale(m)=route_scale(i)
      end do
      ok=.true.
   contains
      logical function route(name,first,element,second)
         character(*), intent(in) :: name,first
         character(*), optional, intent(in) :: second
         integer, intent(in) :: element
         integer :: pos
         route=.false.
         pos=findloc(route_pool,name,dim=1)
         if (pos==0) return
         if (abs(route_scale(pos)-1/fl_units(element))>1.e-14_mrk) return
         if (route_target(1,pos)/=first) return
         if (present(second)) then
            if (route_target(2,pos)/=second.or.any(route_target(3:,pos)/='')) return
            particle_cfg%fast(element)=route_fraction(1,pos)
         else
            if (any(route_target(2:,pos)/='').or.route_fraction(1,pos)/=1) return
         end if
         used(pos)=.true.
         route=.true.
      end function
   end function
