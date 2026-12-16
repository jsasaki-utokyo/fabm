! Same-build MUSEFL02 protocol shared by the live driver and identity replay.
module box_fluff_protocol
   use mpi
   use ieee_arithmetic, only: ieee_is_finite
   use box_muse_cfg
   use sed_fluff, only: fluff_header, fluff_maps, fluff_validate_water
   use sed_network_x, only: name_x
   implicit none
   private
#include "fluff_paths.inc"
   character(8), parameter, public :: magic='MUSEFL02'
   integer, parameter, public :: version=2, tag_layout=7, tag_sequence=8, tag_decide=9, tag_credit=10
   integer, parameter, public :: layout_size=131072, credit_extra=11
   integer, public :: sequence=0, ownership=0
   real(mrk), public :: origin=0, accepted_s=0
   character(64), public :: context_key, ic_key, host_key
   character(64), public :: excess_sha
   integer, public :: startup_records=0
   character(128), allocatable, public :: box_identity(:)
   real(mrk), public :: window_start,window_stop,window_dt,window_end
   real(mrk), allocatable, public :: record_times(:)
   character(1024), public :: water_yaml
   public :: preflight_inputs, make_layout, handshake, server_hello, decide, await_commit, sha256, box_path
   public :: require_fl, check_request, check_init, event, positions, restart_header, init_header
contains
   subroutine require_fl(ok,why)
      logical, intent(in) :: ok
      character(*), intent(in) :: why
      integer :: ierr
      if (ok) return
      write(*,'(a)') 'MUSEFL02: '//trim(why)
      call MPI_Abort(MPI_COMM_WORLD,2,ierr)
      error stop
   end subroutine

   function quoted(path) result(s)
      character(*), intent(in) :: path
      character(:), allocatable :: s
      call require_fl(index(path,"'")==0.and.index(path,achar(10))==0,'invalid path')
      s="'"//trim(path)//"'"
   end function

   function temporary() result(path)
      character(96) :: path
      integer :: rank,ierr
      integer(8) :: ticks
      call system_clock(ticks)
      call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
      write(path,'(".fluff.",i0,".",i0)') rank,ticks
   end function

   function sha256(path) result(key)
      character(*), intent(in) :: path
      character(64) :: key
      integer :: u,ios
      character(96) :: tmp
      tmp=temporary()
      call execute_command_line('set -C; sha256sum < '//quoted(path)//' > '//trim(tmp),exitstat=ios)
      call require_fl(ios==0,'hashing '//trim(path))
      open(newunit=u,file=tmp,status='old',action='read')
      read(u,'(a64)') key
      close(u,status='delete')
   end function

   function box_path(directory,id,ext) result(path)
      character(*), intent(in) :: directory,ext
      integer, intent(in) :: id
      character(1100) :: path
      call require_fl(id>=1.and.id<=999,'box id outside 001..999')
      write(path,'(a,"/box_",i3.3,".",a)') trim(directory),id,ext
   end function

   subroutine preflight_inputs(box_file)
      character(*), intent(in) :: box_file
      character(96) :: tmp
      integer :: u,j,ios,n,nt
      tmp=temporary()
      open(newunit=u,file=tmp,status='new')
      write(u,'(es26.17e3,2(1x,i0))') particle_cfg%threshold,merge(1,0,particle_cfg%erosion=='excess'),size(name_x)
      associate(a=>particle_cfg%law)
         do j=1,size(a%mobile)
            if (a%mobile(j)/='') write(u,'(i0,1x,a,1x,a)') j,trim(a%mobile(j)),trim(a%elements(j))
         end do
      end associate
      do j=1,ndep
         write(u,'(a)') '0 '//trim(dep_pool(j))//' bypass'
      end do
      close(u)
      call execute_command_line('env -u LD_LIBRARY_PATH '//quoted(fl_python)//' -B '//quoted(fl_driver)//' '// &
         trim(tmp)//' '//quoted(fl_muse)//' '//quoted(fl_ersem)//' '//quoted(box_file)//' '//quoted(selected_cfg),exitstat=ios)
      call require_fl(ios==0,'water, law or input preflight')
      open(newunit=u,file=tmp,status='old',action='read')
      read(u,*) context_key,ic_key,host_key,n,window_start,window_stop,window_dt,nt,window_end
      allocate(box_identity(n))
      read(u,'(a)') water_yaml
      do j=1,n
         read(u,'(a)') box_identity(j)
      end do
      allocate(record_times(nt))
      read(u,*) record_times
      if (particle_cfg%erosion=='excess') read(u,*) excess_sha,startup_records
      close(u,status='delete')
      call fluff_validate_water(particle_cfg%law,water_yaml)
      ownership=merge(2,merge(1,0,state_in/=''),continuing)
      if (continuing) host_key=sha256(trim(state_in)//'/host.bin')
   end subroutine

   ! Emit a fixed-width envelope. Same formatted lines on disk and MPI. The
   ! checkpoint variant omits launch-only fields so zero can resume as restart.
   subroutine make_layout(buf,id,name,checkpoint,config)
      character(layout_size), intent(out) :: buf
      integer, intent(in) :: id
      character(*), intent(in) :: name
      logical, intent(in) :: checkpoint
      type(fluff_config), optional, intent(in) :: config
      type(fluff_config) :: active
      type(fluff_maps) :: maps
      integer :: i,j,u,ios,n,m
      logical :: ok
      character(8192) :: line
      character(64) :: seed,shadow,bed
      active=particle_cfg
      if (present(config)) active=config
      if (checkpoint) then
         active%initial='restart'
         active%target=0
         active%depth=0
      end if
      maps=fluff_maps()
      maps%layout=size(name_x)
      maps%water(:nmap)=map_water(:nmap)
      maps%species(:nmap)=map_species(:nmap)
      maps%scale(:nmap)=map_scale(:nmap)
      do m=1,ndep
         maps%bypass(m)=dep_pool(m)
         maps%bypass_scale(m)=dep_scale(m)
         maps%fraction(:maxt,m)=dep_fraction(:,m)
         do j=1,maxt
            maps%destination(j,m)=findloc(name_x,dep_species(j,m),dim=1)
         end do
      end do
      open(newunit=u,status='scratch',form='formatted')
      call fluff_header(u,active,maps,.false.,ok)
      write(u,'(a,8(1x,i0))') magic,version,len_init(),len_step(),len_reply(),npair,ndep,nmap,maxt
      write(u,'(*(a,1x))') name_x
      write(u,'(i0,1x,a,1x,a)') id,trim(name),context_key
      bed='-'
      if (bed_box_dir/='') bed=sha256(box_path(bed_box_dir,id,'cfg'))
      write(u,'(a)') bed
      if (.not.checkpoint) then
         seed='-'
         shadow='-'
         if (state_in/='') then
            seed=sha256(box_path(state_in,id,'state'))
            shadow=sha256(box_path(state_in,id,'shadow'))
         else if (bed_init_file/='') then
            seed=sha256(bed_init_file)
         end if
         write(u,'(3a65,2i12,2es26.17e3)') seed,shadow,host_key,ownership,sequence,origin,accepted_s
      end if
      write(u,'(a)') 'Fe none 16=0; aggregate mg reference C; stress Pa; clock seconds; agg=1'
      do i=1,npair
         associate(a=>pairs(i))
            write(u,'(2i4,5(1x,a),2es26.17e3)') a%slot,a%element,trim(a%source),trim(a%collector), &
               trim(a%mobile),trim(a%units),trim(a%mobile_units),a%scale,a%inverse
         end associate
      end do
      do i=1,nmap
         j=findloc(solute,map_species(i),dim=1)
         write(u,'(3a64,es26.17e3)') map_water(i),map_delta(i),sol_units(j),1/map_scale(i)
      end do
      do i=1,nroutes
         write(u,'(a64,es26.17e3,*(a8,es26.17e3))') route_pool(i),route_scale(i), &
            (route_target(j,i),route_fraction(j,i),j=1,maxt)
      end do
      rewind(u)
      buf=''
      n=0
      do
         read(u,'(a)',iostat=ios) line
         if (ios<0) exit
         m=len_trim(line)
         call require_fl(ios==0.and.m<len(line).and.n+m+1<=len(buf),'descriptor overflow')
         buf(n+1:n+m+1)=line(:m)//achar(10)
         n=n+m+1
      end do
      close(u)
   end subroutine

   subroutine handshake(peer,id,layout)
      integer, intent(in) :: peer,id
      character(layout_size), intent(out) :: layout
      integer :: ierr,ack
      character(64) :: raw
      raw=sha256(selected_cfg)
      call make_layout(layout,id,box_identity(id),.false.)
      call MPI_Send([version,id,ownership,sequence],4,MPI_INTEGER,peer,tag_layout,MPI_COMM_WORLD,ierr)
      call MPI_Send([origin,accepted_s],2,MPI_DOUBLE_PRECISION,peer,tag_layout,MPI_COMM_WORLD,ierr)
      call MPI_Send(raw//context_key//host_key//box_identity(id),320,MPI_CHARACTER,peer,tag_layout,MPI_COMM_WORLD,ierr)
      call MPI_Send(layout,layout_size,MPI_CHARACTER,peer,tag_layout,MPI_COMM_WORLD,ierr)
      call MPI_Recv(ack,1,MPI_INTEGER,peer,tag_layout,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
      call require_fl(ack==version,'descriptor rejected')
   end subroutine

   subroutine server_hello(config,id,layout)
      type(fluff_config), intent(in) :: config
      integer, intent(out) :: id
      character(layout_size), intent(out) :: layout
      character(layout_size) :: local
      character(320) :: info
      integer :: h(4),ierr
      real(mrk) :: clock(2)
      call MPI_Recv(h,4,MPI_INTEGER,0,tag_layout,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
      call MPI_Recv(clock,2,MPI_DOUBLE_PRECISION,0,tag_layout,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
      call MPI_Recv(info,320,MPI_CHARACTER,0,tag_layout,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
      call MPI_Recv(layout,layout_size,MPI_CHARACTER,0,tag_layout,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
      id=h(2)
      ownership=merge(2,merge(1,0,state_in/=''),continuing)
      sequence=h(4)
      origin=clock(1)
      accepted_s=clock(2)
      call require_fl(info(:64)==sha256(selected_cfg).and.h(1)==version.and.h(3)==ownership.and. &
         all(ieee_is_finite(clock)).and.accepted_s>=0.and.sequence>=0,'rank configuration or clock mismatch')
      context_key=info(65:128)
      host_key=info(129:192)
      allocate(box_identity(id))
      box_identity(id)=info(193:)
      if (continuing) call require_fl(host_key==sha256(trim(state_in)//'/host.bin'),'different host generation')
      call make_layout(local,id,box_identity(id),.false.,config)
      call require_fl(local==layout,'inconsistent MPI descriptor')
      call MPI_Send(version,1,MPI_INTEGER,0,tag_layout,MPI_COMM_WORLD,ierr)
   end subroutine

   subroutine decide(peers,commit)
      integer, intent(in) :: peers
      logical, intent(in) :: commit
      integer :: b,ierr
      do b=1,peers
         call MPI_Send([sequence,merge(1,0,commit)],2,MPI_INTEGER,b,tag_decide,MPI_COMM_WORLD,ierr)
      end do
      call require_fl(commit,'transaction rejected')
   end subroutine

   subroutine await_commit()
      integer :: response(2),ierr
      call MPI_Recv(response,2,MPI_INTEGER,0,tag_decide,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
      call require_fl(all(response==[sequence,1]),'abort or wrong sequence')
   end subroutine

   ! Last prefix indices. Suffix fields start at index + 1.
   subroutine positions(step_end,reply_end,water_end)
      integer, intent(out) :: step_end,reply_end,water_end
      step_end=8+nmap+ndep
      reply_end=off_blk()+nblk
      water_end=reply_end+2*npair+17
   end subroutine

   subroutine check_init(v)
      real(mrk), intent(in) :: v(:)
      integer :: i
      call require_fl(all(ieee_is_finite(v)).and.v(1)>0.and.v(5)>0.and.minval(v(3:4))>=0.and. &
         all(v(6:5+nmap)>=0).and.v(size(v))==ownership,'invalid opening water or ownership')
      do i=1,npair
         call require_fl(v(5+nmap+noi+i)>=0.and.(v(5+nmap+noi+i)==0.or. &
            (pairs(i)%slot>=9.and..not.continuing)),'invalid migration')
      end do
   end subroutine

   subroutine check_request(v,dtmax)
      real(mrk), intent(in) :: v(:),dtmax
      integer :: k,j,i
      call positions(k,j,i)
      call require_fl(all(ieee_is_finite(v)),'nonfinite segment')
      call require_fl(v(1)==accepted_s.and.v(2)>0.and.v(2)<=dtmax+1.e-7_mrk.and.v(k)<=v(1)+1.e-7_mrk.and. &
         v(k-1)==0.and.v(3)>=0.and.all(v(5:k-2)>=0).and.all(v(k+1:)>=0).and. &
         v(k+3)==merge(1._mrk,0._mrk,v(3)>0),'invalid segment clock, wet flag, forcing or offer')
      if (particle_cfg%law%number_slot>0) then
         i=findloc(pairs%mobile,'P1A_c',dim=1)
         call require_fl((v(k+3+i)>0).eqv.(v(size(v))>0),'incomplete aggregate offer')
      end if
   end subroutine

   subroutine event(unit,tag,v,r)
      integer, intent(in) :: unit,tag
      real(mrk), intent(in) :: v(:)
      real(mrk), optional, intent(in) :: r(:)
      write(unit) tag,sequence,accepted_s,v
      if (present(r)) write(unit) r
      write(unit) 'COMMIT'
   end subroutine

   subroutine init_header(unit,layout,hdr,v,inv,credits)
      integer, intent(in) :: unit,hdr(3)
      character(layout_size), intent(in) :: layout
      real(mrk), intent(in) :: v(:),inv(11),credits(:)
      write(unit) magic,version,hdr(1),sequence,origin,accepted_s,layout
      write(unit) real([len_init(),len_step(),nmap,ndep,hdr],mrk),v,inv,credits,'COMMIT'
   end subroutine

   ! The host envelope is published last. Each column is bound by both hashes.
   subroutine restart_header(unit,writing,dir)
      integer, intent(in) :: unit
      logical, intent(in) :: writing
      character(*), intent(in) :: dir
      character(8) :: sig
      character(layout_size) :: expected,actual
      integer :: i,n,v
      character(64) :: native,shadow
      if (writing) then
         write(unit) magic,version,size(box_identity),sequence,origin,accepted_s
      else
         read(unit) sig,v,n,sequence,origin,accepted_s
         call require_fl(sig==magic.and.v==version.and.n==size(box_identity).and.sequence>=0.and. &
            all(ieee_is_finite([origin,accepted_s])).and.accepted_s>=0,'host header')
      end if
      do i=1,size(box_identity)
         call make_layout(expected,i,box_identity(i),.true.)
         if (writing) then
            write(unit) expected,sha256(box_path(dir,i,'state')),sha256(box_path(dir,i,'shadow'))
         else
            read(unit) actual,native,shadow
            call require_fl(expected==actual.and.native==sha256(box_path(dir,i,'state')).and. &
               shadow==sha256(box_path(dir,i,'shadow')),'changed column layout or mixed generation')
         end if
      end do
   end subroutine
end module
