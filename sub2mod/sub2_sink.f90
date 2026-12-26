!################################################################
!! SUB2: RAMSES side of the coupling of the sink grids (compiled with RAMSES; uses the RAMSES modules).
!! Kept apart from sink_particle.f90, which only calls in at a few points:
!!   sub2_has_grid(isink)  : the sink accretes and feeds back inside a grid
!!                           (grow_bondi, accrete_bondi, AGN_feedback skip it)
!!   sub2_grid_mdot(isink) : its accretion rate of the last fine step (sub2_grow)
!!   sub2_spin_mass(dm)    : adds the black-hole mass it gained through SUB2 since the
!!                           last call to the mass growspin uses (dMsmbh_all; sub2_grow)
!!   sub2_grow(ilevel)     : amr_step, before grow_bondi / grow_jeans, which skip the SMBH
!!                           sinks of SUB2: their rates, Eddington rate and spin
!!   sub2_merge_root(isink): merge_sink with SUB2 mergers: the sink that absorbed it
!!   sub2_is_sat(isink)    : nbody satellite (SUB2 moves it; no grid, no accretion yet)
!!   sub2_nbody_fixsink    : create_sink, after update_sink_position_velocity: the
!!                           satellites back on their SUB2 orbit before their cloud is
!!                           re-created
!! and amr_step calls, at nlevelmax:
!!   sub2_sync_flag    before godunov_fine (cells of the exchange get a slot)
!!   sub2_sync_cells   after set_uold (transport exchange, sub2_active)
!!   sub2_sink_update  after it: accretion taken from the cells (accrete_sub2), the
!!                     sinks updated, the AGN feedback added to the cells (feedback_sub2)
!################################################################
!################################################################
!################################################################
!################################################################
!! Entry of RAMSES sink isink in the hand-over list (by id, the index first); 0: none
integer function sub2_acc_entry(isink)
  use pm_commons, only: idsink
  use sub2_commons, only: sub2_accn, sub2_accid
  implicit none
  integer,intent(in)::isink
  integer,external::sub2_find_id
  sub2_acc_entry=sub2_find_id(idsink(isink),sub2_accid,sub2_accn,isink)
end function sub2_acc_entry
!################################################################
!################################################################
!################################################################
!################################################################
!! The sink isink accretes (and feeds back) inside a SUB2 grid: sub2_accretion /=
!! 'none' and the sink had a grid at the last hand-over, or it was absorbed by another
!! sink in this coarse step (sub2_merge_check: its grid is gone, it neither accretes nor
!! feeds back until merge_sink merges it; its rate sub2_grid_mdot is 0)
logical function sub2_has_grid(isink)
  use sub2_commons, only: sub2_on, sub2_acc_mode, sub2_acc_none, sub2_acchas
  implicit none
  integer,intent(in)::isink
  integer::k
  integer,external::sub2_acc_entry
  logical,external::sub2_absorbed, sub2_is_sat
  sub2_has_grid=.false.
  if(.not.sub2_on .or. sub2_acc_mode==sub2_acc_none)return
  if(sub2_absorbed(isink) .or. sub2_is_sat(isink))then
     sub2_has_grid=.true.
     return
  end if
  k=sub2_acc_entry(isink)
  if(k>0)sub2_has_grid=sub2_acchas(k)
end function sub2_has_grid
!################################################################
!################################################################
!################################################################
!################################################################
!! Sink isink was absorbed by another sink in this coarse step (sub2_merge_check)
logical function sub2_absorbed(isink)
  use pm_commons, only: idsink
  use sub2_commons, only: sub2_on, sub2_nmrg, sub2_mrgid
  implicit none
  integer,intent(in)::isink
  sub2_absorbed=.false.
  if(.not.sub2_on .or. sub2_nmrg==0)return
  sub2_absorbed=any(sub2_mrgid(1:sub2_nmrg)==idsink(isink))
end function sub2_absorbed
!################################################################
!################################################################
!################################################################
!################################################################
!! merge_sink with SUB2 mergers (sub2_merge /= 'ramses'): the id of the sink that absorbed
!! sink isink in this coarse step (sub2_merge_check), else its own id. Two sinks merge
!! when their roots are the same; the root keeps its id, position and age.
integer function sub2_merge_root(isink)
  use pm_commons, only: idsink
  use sub2_commons, only: sub2_nmrg, sub2_mrgid, sub2_mrgroot
  implicit none
  integer,intent(in)::isink
  integer::k
  integer,external::sub2_find_id
  sub2_merge_root=idsink(isink)
  k=sub2_find_id(idsink(isink),sub2_mrgid,sub2_nmrg,1)
  if(k>0)sub2_merge_root=sub2_mrgroot(k)
end function sub2_merge_root
!################################################################
!################################################################
!################################################################
!################################################################
!! Sink isink is an nbody satellite (sub2_merge = 'nbody', sub2_merge.f90)
logical function sub2_is_sat(isink)
  use pm_commons, only: idsink
  use sub2_commons, only: sub2_on, sub2_nsat, sub2_satid
  implicit none
  integer,intent(in)::isink
  sub2_is_sat=.false.
  if(.not.sub2_on .or. sub2_nsat==0)return
  sub2_is_sat=any(sub2_satid(1:sub2_nsat)==idsink(isink))
end function sub2_is_sat
!################################################################
!################################################################
!################################################################
!################################################################
!! create_sink, after update_sink_position_velocity (which takes the RAMSES cloud mean):
!! the nbody satellites back on their SUB2 orbit, drifted to the end of the fine step
!! (x + v dt, dt = sub2_dtlast), before create_cloud_from_sink re-creates their cloud
!! there with velocity v
subroutine sub2_nbody_fixsink
  use amr_commons, only: ndim
  use pm_commons, only: nsink, idsink, xsink, vsink
  use sub2_commons, only: sub2_on, sub2_nsat, sub2_satid, sub2_satx, sub2_satv, sub2_dtlast, sub2_ramparam
  implicit none
  integer::s, i
  integer,external::sub2_find_id
  real(kind=8),dimension(1:3)::x
  if(.not.sub2_on .or. sub2_nsat==0)return
  do s=1,sub2_nsat
     i=sub2_find_id(sub2_satid(s),idsink,nsink,1)
     if(i==0)cycle
     x = modulo(sub2_satx(:,s) + sub2_satv(:,s)*sub2_dtlast, sub2_ramparam%boxlen)
     xsink(i,1:ndim) = x(1:ndim)
     vsink(i,1:ndim) = sub2_satv(1:ndim,s)
  end do
end subroutine sub2_nbody_fixsink
!################################################################
!################################################################
!################################################################
!################################################################
!! Accretion rate of the grid of sink isink (mean of its last fine step)
real(kind=8) function sub2_grid_mdot(isink)
  use sub2_commons, only: sub2_accmdot
  implicit none
  integer,intent(in)::isink
  integer,external::sub2_acc_entry
  integer::k
  sub2_grid_mdot=0d0
  k=sub2_acc_entry(isink)
  if(k>0)sub2_grid_mdot=sub2_accmdot(k)
end function sub2_grid_mdot
!################################################################
!################################################################
!################################################################
!################################################################
!! jsink of the SMBH sinks of SUB2 (sub2_sink_role = 1): the angular momentum of the gas
!! they accreted since the start of the coarse step (sub2_accjg of the last hand-over),
!! as RAMSES jsink is that of the gas of their accretion cloud (bondi_hoyle, jet_AGN):
!! jet axis, spin alignment in growspin, outputs. Called after create_sink (the window
!! of the last coarse step) and bondi_hoyle (overwrites what they left) and by sub2_grow
!! before growspin. A sink that accreted nothing in the window keeps its jsink; an nbody
!! satellite without accretion of its own takes that of its host; if still 0, the
!! direction of its spin (growspin normalises jsink).
!! The same on every rank (sub2_accjg and the satellite list are replicated).
subroutine sub2_set_jsink
  use pm_commons, only: nsink, idsink, jsink, bhspin
  use sub2_commons, only: sub2_on, sub2_smbh, sub2_accjg, sub2_nsat, sub2_satid, sub2_sathost
  implicit none
  integer::isink,k,s,ih
  integer,external::sub2_sink_role,sub2_acc_entry,sub2_find_id
  if(.not.sub2_on .or. .not.sub2_smbh)return
  !! sinks that accreted in the window (with a grid or nbody satellites)
  do isink=1,nsink
     if(sub2_sink_role(isink)/=1)cycle
     k=sub2_acc_entry(isink)
     if(k>0)then
        if(sum(sub2_accjg(1:3,k)**2)>0d0)jsink(isink,1:3)=sub2_accjg(1:3,k)
     end if
  end do
  !! nbody satellites without accretion of their own in the window: the jsink of their host
  do s=1,sub2_nsat
     isink=sub2_find_id(sub2_satid(s),idsink,nsink,1)
     ih=sub2_find_id(sub2_sathost(s),idsink,nsink,1)
     if(isink==0 .or. ih==0)cycle
     k=sub2_acc_entry(isink)
     if(k>0)then
        if(sum(sub2_accjg(1:3,k)**2)>0d0)cycle
     end if
     jsink(isink,1:3)=jsink(ih,1:3)
  end do
  !! still none: the spin direction
  do isink=1,nsink
     if(sub2_sink_role(isink)/=1)cycle
     if(sum(jsink(isink,1:3)**2)==0d0)jsink(isink,1:3)=bhspin(isink,1:3)
  end do
end subroutine sub2_set_jsink
!################################################################
!################################################################
!################################################################
!################################################################
!! sub2_grow, before growspin: the black-hole mass the sinks with a grid gained since
!! the last call (sub2_sink_update, sub2_spindm by sink id) is added to dmbh
!! (dMsmbh_all, the mass growspin spins up with).
!! The same on every rank.
subroutine sub2_spin_mass(dmbh)
  use pm_commons, only: nsink, nsinkmax, idsink
  use sub2_commons, only: sub2_on, sub2_nspin, sub2_spinid, sub2_spindm
  implicit none
  real(kind=8),dimension(1:nsinkmax),intent(inout)::dmbh
  integer::i,isink
  integer,external::sub2_find_id
  if(.not.sub2_on)return
  do i=1,sub2_nspin
     isink=sub2_find_id(sub2_spinid(i),idsink,nsink,i)
     if(isink>0)dmbh(isink)=dmbh(isink)+sub2_spindm(i)
  end do
  sub2_nspin=0
end subroutine sub2_spin_mass
!################################################################
!################################################################
!################################################################
!################################################################
!! amr_step, before grow_bondi / grow_jeans (whatever bondi is): the RAMSES sink
!! quantities of the SMBH sinks of SUB2 (sub2_sink_role), which the RAMSES accretion
!! routines skip. Once per fine step, at nlevelmax (where SUB2 hands its accretion over):
!!   dMBHoverdt : SUB2 rate of the last fine step (sub2_grid_mdot; 0 without accretion)
!!   dMEdoverdt : Eddington rate, with the efficiency of the spin (or 0.1) as grow_bondi
!!   dMEd_coarse: + dMEdoverdt dt (as accrete_bondi; outputs)
!!   jsink      : the angular momentum of their grid gas (sub2_set_jsink)
!!   spin       : growspin with the mass SUB2 gave them since the last call (sub2_spin_mass);
!!                the other sinks get dm = 0 there (their eps_sink is only recomputed)
!! The same on every rank (replicated sink arrays).
subroutine sub2_grow(ilevel)
  use amr_commons, only: dp, nlevelmax, spin_bh, dtnew
  use pm_commons, only: nsink, nsinkmax, msink, spinmag, dMEdoverdt, dMBHoverdt, dMEd_coarse, dMsmbh_all
  use sub2_commons, only: sub2_on, sub2_smbh, sub2_ramparam, sub2_hlev
  implicit none
  integer,intent(in)::ilevel
  integer::isink
  logical::any_sub2
  real(dp)::epsilon_r
  integer,external::sub2_sink_role
  real(dp),external::sub2_grid_mdot,sub2_eps_spin

  if(.not.sub2_on .or. .not.sub2_smbh)return
  if(ilevel/=sub2_hlev .or. nsink==0)return

  any_sub2=.false.
  do isink=1,nsink
     if(sub2_sink_role(isink)/=1)cycle
     any_sub2=.true.
     ! radiative efficiency as grow_bondi (thin disc of spin a), Eddington rate
     epsilon_r=0.1d0
     if(spin_bh)epsilon_r=sub2_eps_spin(spinmag(isink))
     dMEdoverdt(isink)=sub2_ramparam%eddpref*msink(isink)/epsilon_r
     dMBHoverdt(isink)=sub2_grid_mdot(isink)
     dMEd_coarse(isink)=dMEd_coarse(isink)+dMEdoverdt(isink)*dtnew(ilevel)
  end do
  if(.not.any_sub2)return

  !! Spin: only the mass of the SUB2 sinks (grow_bondi fills dMsmbh_all again for its own);
  !! jsink (alignment) from their grid gas
  call sub2_set_jsink
  dMsmbh_all(1:nsinkmax)=0d0
  call sub2_spin_mass(dMsmbh_all)
  if(spin_bh)call growspin
end subroutine sub2_grow
!################################################################
!################################################################
!################################################################
!################################################################
subroutine sub2_sync_flag
  use amr_commons, only: dp, nvector, nlevelmax, boxlen, cpu_map, myid, ncoarse, ngridmax
  use hydro_commons, only: nvar
  use sub2_commons, only: sub2_on, sub2_active, sub2_syna, sub2_syno, sub2_npair, sub2_synn, sub2_synhas, &
       & sub2_nrslot, sub2_nrgrid, sub2_rcell, sub2_rgrid, sub2_rflux, sub2_info, sub2_lev
  implicit none
  !------------------------------------------------------------------------
  ! SUB2, active mode, before godunov_fine (amr_step, nlevelmax): the cells
  ! of the pairs of the transport exchange (both sides of every RAMSES face crossed by
  ! SUB2 faces) that this rank owns get a slot; godfine1 stores their face fluxes in
  ! sub2_rflux. sub2_rgrid lists their grids, sorted, for the look-up in godfine1.
  !------------------------------------------------------------------------
  integer::k,p,d,side,ind,igrid,s,nmax,i,j,tmp
  integer,dimension(1:3)::rl,rr
  integer,dimension(:),allocatable::cells
  integer,dimension(1:nvector)::ci,cl
  real(dp),dimension(1:nvector,1:3)::xpos
  real(dp)::dxm

  sub2_nrslot=0
  sub2_nrgrid=0
  if(.not.sub2_on .or. .not.sub2_active)return
  if(sub2_synn==0)return
  dxm=sub2_info%lcell                     ! RAMSES cell at the SUB2 level (sub2_lev)
  nmax=2*sub2_npair*sub2_synn
  allocate(cells(1:nmax))
  do k=1,sub2_synn
     if(.not.sub2_synhas(k))cycle
     do p=1,sub2_npair
        if(sub2_syna(p,k)<=0d0)cycle
        call pair_cells(p,rl,rr,d)
        do side=1,2
           if(side==1)then
              xpos(1,1:3)=(dble(sub2_syno(1:3,k)+rl)+0.5d0)*dxm
           else
              xpos(1,1:3)=(dble(sub2_syno(1:3,k)+rr)+0.5d0)*dxm
           end if
           xpos(1,1:3)=modulo(xpos(1,1:3),boxlen)
           call get_cell_index(ci,cl,xpos,sub2_lev,1)
           if(cpu_map(ci(1))/=myid .or. cl(1)/=sub2_lev)cycle
           if(any(cells(1:sub2_nrslot)==ci(1)))cycle
           sub2_nrslot=sub2_nrslot+1
           cells(sub2_nrslot)=ci(1)
        end do
     end do
  end do
  if(allocated(sub2_rcell))deallocate(sub2_rcell,sub2_rgrid,sub2_rflux)
  allocate(sub2_rcell(1:max(sub2_nrslot,1)),sub2_rgrid(1:max(sub2_nrslot,1)))
  allocate(sub2_rflux(1:nvar,1:6,1:max(sub2_nrslot,1)))
  sub2_rflux=0d0
  do s=1,sub2_nrslot
     sub2_rcell(s)=cells(s)
     ind=(cells(s)-ncoarse-1)/ngridmax+1
     igrid=cells(s)-ncoarse-(ind-1)*ngridmax
     if(.not.any(sub2_rgrid(1:sub2_nrgrid)==igrid))then
        sub2_nrgrid=sub2_nrgrid+1
        sub2_rgrid(sub2_nrgrid)=igrid
     end if
  end do
  ! sort the grids (few)
  do i=2,sub2_nrgrid
     tmp=sub2_rgrid(i)
     j=i-1
     do while(j>=1)
        if(sub2_rgrid(j)<=tmp)exit
        sub2_rgrid(j+1)=sub2_rgrid(j)
        j=j-1
     end do
     sub2_rgrid(j+1)=tmp
  end do
  deallocate(cells)
end subroutine sub2_sync_flag
!################################################################
!################################################################
!################################################################
!################################################################
subroutine pair_cells(p,rl,rr,d)
  ! SUB2: pair p of the transport exchange -> lower cell rl, upper cell rr
  ! (lattice relative to sub2_syno), direction d;
  ! p = sub2_slot(rl) + sub2_nslot (d-1), r = -1..sub2_nl (box and its ring)
  use sub2_commons, only: sub2_nlr, sub2_nslot
  implicit none
  integer,intent(in)::p
  integer,dimension(1:3),intent(out)::rl,rr
  integer,intent(out)::d
  integer::q
  d=(p-1)/sub2_nslot+1
  q=mod(p-1,sub2_nslot)
  rl(1)=mod(q,sub2_nlr)-1
  rl(2)=mod(q/sub2_nlr,sub2_nlr)-1
  rl(3)=q/(sub2_nlr*sub2_nlr)-1
  rr=rl
  rr(d)=rr(d)+1
end subroutine pair_cells
!################################################################
!################################################################
!################################################################
!################################################################
integer function sub2_sync_entry(isink)
  use pm_commons, only: idsink
  use sub2_commons, only: sub2_synn, sub2_synid, sub2_synhas
  implicit none
  integer,intent(in)::isink
  integer,external::sub2_find_id
  ! SUB2: entry of RAMSES sink isink in the transport exchange list (0: none or no grid)
  sub2_sync_entry=sub2_find_id(idsink(isink),sub2_synid,sub2_synn,isink)
  if(sub2_sync_entry>0)then
     if(.not.sub2_synhas(sub2_sync_entry))sub2_sync_entry=0
  end if
end function sub2_sync_entry
!################################################################
!################################################################
!################################################################
!################################################################
subroutine sub2_sync_cells
  use amr_commons, only: dp, nvector, ndim, nlevelmax, boxlen, cpu_map, myid, nstep, t
  use hydro_commons, only: nvar, uold, smallr
  use mpi_mod
  use sub2_commons, only: sub2_on, sub2_active, sub2_synfs, sub2_syna, sub2_syno, sub2_npair, &
       & sub2_synn, sub2_synid, sub2_synhas, sub2_info, sub2_ramparam, &
       & sub2_nrslot, sub2_rcell, sub2_rflux, sub2_npend, sub2_pendi, sub2_pendu, &
       & sub2_restrict_on=>sub2_restrict, sub2_synst, sub2_lev, sub2_nbin, sub2_binr, &
       & sub2_restrict_wt
  implicit none
  !------------------------------------------------------------------------
  ! SUB2, active mode: transport exchange (amr_step, nlevelmax, after
  ! set_uold, before the second half kick). For every RAMSES face p crossed by SUB2
  ! faces (cells l | u along d), the transport of RAMSES through that part of the face,
  ! a_p F_R (F_R: flux of the whole face in godunov_fine, from the slot of l, or of u),
  ! is replaced by that of SUB2, F_S (sub2_synfs, lab frame, fixed face):
  !   D = F_S - a_p F_R ;  l loses D, u gains D   (conservative, the AMR refluxing on
  !   the part of the face the grid covers; faces whose two sides lie in one RAMSES
  !   cell move gas inside it and do not appear).
  ! Passive scalars: D_rho times the concentration of the upwind cell of F_S, minus
  ! a_p times the RAMSES flux. The owner of l computes D; one MPI_ALLREDUCE; the
  ! owners of l and u apply it, with the transfers held back before (sub2_pendi,
  ! sub2_pendu). Mass limit: a donor cell gives at most half of its mass in a fine
  ! step; every transfer from it is scaled by one factor g on both sides (so mass,
  ! momentum and energy stay conserved) and (1 - g) D stays pending for the next fine
  ! step, so that the RAMSES cells catch up with SUB2 (a blow-out empties the grid in
  ! one fine step).
  ! Donor outside the grid (sub2_restrict: a cell no grid covers, the inflow side):
  ! the transfer g D keeps its mass, but carries the momentum, energy and scalars of
  ! the donor per mass (u_donor/rho_donor), on both sides: the donor keeps its specific
  ! state (upwind; the extra mass of SUB2 cannot drain its internal energy), the
  ! receiving covered cell takes the grid state at the restriction anyway. A donor that
  ! a box covers in part f_d (B > L, or a sink off the cell centre: a sliver across the
  ! face) blends both: (1 - f_d) of the transfer at the donor state, f_d as g D, so the
  ! transfer does not jump when f_d goes from 0 to a sliver. The donor
  ! values come from its owner (in the same MPI_ALLREDUCE as g).
  ! Internal energy floor (add_cell): kinetic energy is turned into internal energy
  ! (E kept); energy is created only if E itself is below the floor (message with it).
  ! Diagnostic (only in a fine step where the mass limit is hit, g < 1 for some
  ! transfer; one more MPI_ALLREDUCE then): for every limited transfer one line
  !   SUBSUB sync_diag nstep t  i j k d  g  F_S  a F_R  pend_in  M_don  give_tot
  !                    e_l  e_u  a
  ! (mass part, code units: F_S, a F_R this fine step, 0 if the pair is only pending;
  ! pend_in the pending mass carried in; M_don the donor mass; give_tot all it gives;
  ! e_l, e_u the internal energy per mass of the lower and upper cell).
  ! Hydro solver only (no NENER).
  !------------------------------------------------------------------------
  integer::k,p,d,s,sl,su,side,ivar,n,nsyn
  real(dp),dimension(:,:,:),allocatable::dgp
  integer,dimension(:,:),allocatable::qsrc
  real(dp),dimension(:,:),allocatable::dgq
  real(dp)::ek
  integer::nlat,nt,ntmax,q,q2,m,ic,npn,nfl
  integer,dimension(1:3)::r3
  integer,dimension(:,:),allocatable::ti
  integer,dimension(:),allocatable::dci
  real(dp),dimension(:,:),allocatable::tu
  real(dp),dimension(:),allocatable::g
  real(dp),dimension(:,:),allocatable::spc
  real(dp),dimension(1:nvar)::tq
  real(dp)::rem,mpend,ecre
  logical::own
  integer,dimension(1:3)::rl,rr
  integer,dimension(1:nvector)::ci,cl
  integer::cil,ciu,clu
  real(dp),dimension(1:nvector,1:3)::xpos
  real(dp)::dxm,vol,a
  real(dp),dimension(1:nvar)::fr,dd
  real(dp),dimension(:,:,:),allocatable::buf
  logical::lown,uown
#ifndef WITHOUTMPI
  integer::info
  real(dp),dimension(:,:,:),allocatable::buf_all
#endif

  if(.not.sub2_on .or. .not.sub2_active)return
  nsyn=sub2_synn
  if(nsyn==0)return
  dxm=sub2_info%lcell                     ! RAMSES cell at the SUB2 level (sub2_lev)
  vol=dxm**ndim

  ! 1. corrections on the owner of the lower cell (or of the upper one)
  allocate(buf(1:nvar,1:sub2_npair,1:nsyn),dgp(1:2,1:sub2_npair,1:nsyn))
  buf=0d0
  dgp=0d0
  do k=1,nsyn
     if(.not.sub2_synhas(k))cycle
     do p=1,sub2_npair
        a=sub2_syna(p,k)
        if(a<=0d0)cycle
        call pair_cells(p,rl,rr,d)
        call find_cell(rl,cil,lown)
        call find_cell(rr,ciu,uown)
        sl=slot(cil);  su=slot(ciu)
        ! computed on the owner of l only; both cells must be at nlevelmax (u may be a
        ! virtual cell here): otherwise the pair is skipped (with sink_refine it is not)
        if(.not.(lown .and. sl>0))cycle
        if(clu/=sub2_lev)then
           write(*,'(a,i8,a,i4)')' SUBSUB sub2_sync_cells: sink',sub2_synid(k), &
                & ' pair skipped, upper cell at level',clu
           cycle
        end if
        fr=sub2_rflux(1:nvar,2*d,sl)             ! upper face of l, in +d
        dd=0d0
        dd(1:ndim+2)=sub2_synfs(1:ndim+2,p,k)-a*fr(1:ndim+2)
        if(nvar>ndim+2)then
           ! passive scalars: SUB2 mass flux at the upwind concentration
           if(sub2_synfs(1,p,k)>=0d0)then
              n=cil
           else
              n=ciu
           end if
           do ivar=ndim+3,nvar
              dd(ivar)=sub2_synfs(1,p,k)*uold(n,ivar)/max(uold(n,1),smallr)-a*fr(ivar)
           end do
        end if
        buf(1:nvar,p,k)=dd
        dgp(1,p,k)=sub2_synfs(1,p,k)
        dgp(2,p,k)=a*fr(1)
     end do
  end do
#ifndef WITHOUTMPI
  allocate(buf_all(1:nvar,1:sub2_npair,1:nsyn))
  call MPI_ALLREDUCE(buf,buf_all,nvar*sub2_npair*nsyn,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
  buf=buf_all
  deallocate(buf_all)
#endif

  ! 2. transfers (l, d, D), the same list on every rank: the pairs of this fine step
  !    (l by its finest lattice index) and the pending ones (merged with a pair of
  !    the same cells)
  nlat=nint(boxlen/dxm)
  if(sub2_npend>0)then
     if(size(sub2_pendu,1)/=nvar)then
        write(*,'(a)')' SUBSUB sub2_sync_cells: pending transfers with another nvar dropped'
        sub2_npend=0
     end if
  end if
  ntmax=nsyn*sub2_npair+sub2_npend
  allocate(ti(1:4,1:max(ntmax,1)),tu(1:nvar,1:max(ntmax,1)))
  allocate(qsrc(1:2,1:max(ntmax,1)),dgq(1:8,1:max(ntmax,1)))
  qsrc=0
  dgq=0d0
  nt=0
  do k=1,nsyn
     if(.not.sub2_synhas(k))cycle
     do p=1,sub2_npair
        if(sub2_syna(p,k)<=0d0)cycle
        if(all(buf(1:nvar,p,k)==0d0))cycle
        call pair_cells(p,rl,rr,d)
        nt=nt+1
        ti(1:3,nt)=modulo(sub2_syno(1:3,k)+rl,nlat)
        ti(4,nt)=d
        tu(1:nvar,nt)=buf(1:nvar,p,k)
        qsrc(1,nt)=p
        qsrc(2,nt)=k
        dgq(8,nt)=sub2_syna(p,k)
     end do
  end do
  deallocate(buf)
  do n=1,sub2_npend
     m=0
     do q=1,nt
        if(all(ti(1:4,q)==sub2_pendi(1:4,n)))then
           m=q
           exit
        end if
     end do
     if(m==0)then
        nt=nt+1
        m=nt
        ti(1:4,m)=sub2_pendi(1:4,n)
        tu(1:nvar,m)=0d0
     end if
     tu(1:nvar,m)=tu(1:nvar,m)+sub2_pendu(1:nvar,n)
     dgq(3,m)=sub2_pendu(1,n)
  end do

  ! 3. mass limit: the owner of the donor (l if D_rho > 0, else l + e_d) sums what
  !    its cell gives over all transfers and sets g = min(1, m/2 / sum); a cell of
  !    the transfer below nlevelmax gives g = 0 (it stays pending); MIN over ranks.
  !    (O(n^2) in the transfers with a donor on this rank: few grids per rank)
  !    The owner of a donor outside the grid also sets its values per mass (spc(1:,q),
  !    spc(0,q) = 1: transfer at the donor's specific state; summed over ranks below)
  allocate(g(1:max(nt,1)),dci(1:max(nt,1)),spc(0:nvar,1:max(nt,1)))
  g=1d0
  dci=0
  spc=0d0
  do q=1,nt
     do side=0,1
        r3=ti(1:3,q)
        if(side==1)r3(ti(4,q))=modulo(r3(ti(4,q))+1,nlat)
        call abs_cell(r3,ic,own)
        if(cpu_map(ic)==myid .and. clu/=sub2_lev)g(q)=0d0
        if(own .and. uold(ic,1)>0d0)then
           ek=0.5d0*sum(uold(ic,2:ndim+1)**2)/uold(ic,1)
           dgq(6+side,q)=(uold(ic,ndim+2)-ek)/uold(ic,1)
        end if
        if(own .and. ((side==0 .and. tu(1,q)>0d0) .or. (side==1 .and. tu(1,q)<0d0)))then
           dci(q)=ic
           if(sub2_restrict_on .and. uold(ic,1)>0d0)then
              ! part of the donor that is not grid gas (1 - w_d, the weight of the
              ! restriction): a sliver (a box just across a face) must not switch the
              ! whole transfer to the SUB2 state
              rem=1d0-min(covfrac(r3,uold(ic,1)*vol),1d0)
              if(rem>0d0)then
                 spc(0,q)=rem
                 spc(1:nvar,q)=uold(ic,1:nvar)/uold(ic,1)
              end if
           end if
        end if
     end do
  end do
  do q=1,nt
     if(dci(q)==0)cycle
     rem=0d0
     do q2=1,nt
        if(dci(q2)==dci(q))rem=rem+abs(tu(1,q2))
     end do
     if(rem>0.5d0*uold(dci(q),1)*vol)g(q)=min(g(q),0.5d0*uold(dci(q),1)*vol/rem)
     dgq(4,q)=uold(dci(q),1)*vol
     dgq(5,q)=rem
  end do
#ifndef WITHOUTMPI
  if(nt>0)then
     allocate(buf_all(1:nt,1,1))
     call MPI_ALLREDUCE(g,buf_all(:,1,1),nt,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,info)
     g(1:nt)=buf_all(1:nt,1,1)
     deallocate(buf_all)
     if(sub2_restrict_on)then
        allocate(buf_all(0:nvar,1:nt,1))
        call MPI_ALLREDUCE(spc(:,1:nt),buf_all(:,:,1),(nvar+1)*nt,MPI_DOUBLE_PRECISION,MPI_SUM, &
             & MPI_COMM_WORLD,info)
        spc(:,1:nt)=buf_all(:,1:nt,1)
        deallocate(buf_all)
     end if
  end if
#endif
  ! diagnostic of the limited transfers (g is the same on every rank here)
  if(nt>0)then
     if(any(g(1:nt)<1d0))then
#ifndef WITHOUTMPI
        allocate(buf_all(1:2,1:sub2_npair,1:nsyn))
        call MPI_ALLREDUCE(dgp,buf_all,2*sub2_npair*nsyn,MPI_DOUBLE_PRECISION,MPI_SUM, &
             & MPI_COMM_WORLD,info)
        dgp=buf_all
        deallocate(buf_all)
        allocate(buf_all(4:7,1:nt,1))
        call MPI_ALLREDUCE(dgq(4:7,1:nt),buf_all(:,:,1),4*nt,MPI_DOUBLE_PRECISION,MPI_SUM, &
             & MPI_COMM_WORLD,info)
        dgq(4:7,1:nt)=buf_all(:,1:nt,1)
        deallocate(buf_all)
#endif
        if(myid==1)then
           do q=1,nt
              if(g(q)>=1d0)cycle
              if(qsrc(1,q)>0)dgq(1:2,q)=dgp(1:2,qsrc(1,q),qsrc(2,q))
              write(*,'(a,i8,es14.6,4i7,f8.4,8es12.4)')' SUBSUB sync_diag',nstep,t,ti(1:4,q),g(q), &
                   & dgq(1:8,q)
           end do
        end if
     end if
  end if

  ! 4. the owners apply g D: lower cell -g D, upper cell +g D; (1 - g) D stays pending.
  !    Donor outside the grid: g D_rho at the donor's values per mass.
  npn=0
  mpend=0d0
  ecre=0d0
  nfl=0
  do q=1,nt
     if(g(q)>0d0)then
        tq=g(q)*tu(1:nvar,q)
        if(spc(0,q)>0d0)tq(2:nvar)=spc(0,q)*tq(1)*spc(2:nvar,q)+(1d0-spc(0,q))*tq(2:nvar)
        call abs_cell(ti(1:3,q),ic,own)
        if(own)call add_cell(ic,-tq)
        r3=ti(1:3,q)
        r3(ti(4,q))=modulo(r3(ti(4,q))+1,nlat)
        call abs_cell(r3,ic,own)
        if(own)call add_cell(ic,tq)
     end if
     if(g(q)<1d0)then
        npn=npn+1
        ti(1:4,npn)=ti(1:4,q)
        tu(1:nvar,npn)=(1d0-g(q))*tu(1:nvar,q)
        mpend=mpend+abs(tu(1,npn))
     end if
  end do
  if(allocated(sub2_pendi))deallocate(sub2_pendi,sub2_pendu)
  allocate(sub2_pendi(1:4,1:max(npn,1)),sub2_pendu(1:nvar,1:max(npn,1)))
  sub2_npend=npn
  if(npn>0)then
     sub2_pendi(1:4,1:npn)=ti(1:4,1:npn)
     sub2_pendu(1:nvar,1:npn)=tu(1:nvar,1:npn)
     if(myid==1)write(*,'(a,i6,a,es12.4)')' SUBSUB sub2_sync_cells: mass limit, pending transfers',npn, &
          & '   pending |mass|',mpend
  end if
  deallocate(ti,tu,g,dci,spc,dgp,qsrc,dgq)
  if(nfl>0)write(*,'(a,i6,a,i6,a,es12.4)')' SUBSUB sub2_sync_cells: internal energy floor, myid',myid, &
       & '   cells',nfl,'   energy created',ecre

contains
  !! part of the cell of lattice r (absolute) that is grid gas, summed over the grids,
  !! with the weight of the restriction (sub2_restrict_wt): 'mass' sum_k M_S,b / md
  !! (md: mass of the cell), 'volume' sum_k f_b (the covered volume)
  real(dp) function covfrac(r,md)
    integer,dimension(1:3),intent(in)::r
    real(dp),intent(in)::md
    integer::kk,bb,dd
    integer,dimension(1:3)::rb
    logical::wm
    wm=(trim(sub2_restrict_wt)=='mass')
    covfrac=0d0
    do kk=1,nsyn
       if(.not.sub2_synhas(kk))cycle
       do bb=1,sub2_nbin
          if(sub2_synst(6,bb,kk)<=0d0)cycle
          do dd=1,3
             rb(dd)=modulo(sub2_syno(dd,kk)+sub2_binr(bb,dd),nlat)
          end do
          if(all(rb==r))then
             if(wm)then
                covfrac=covfrac+sub2_synst(1,bb,kk)/md
             else
                covfrac=covfrac+sub2_synst(6,bb,kk)
             end if
          end if
       end do
    end do
  end function covfrac

  !! cell of lattice r (relative to sub2_syno(:,k)), owned here and at nlevelmax?
  !! (clu: its level)
  subroutine find_cell(r,ic,own)
    integer,dimension(1:3),intent(in)::r
    integer,intent(out)::ic
    logical,intent(out)::own
    xpos(1,1:3)=(dble(sub2_syno(1:3,k)+r)+0.5d0)*dxm
    xpos(1,1:3)=modulo(xpos(1,1:3),boxlen)
    call get_cell_index(ci,cl,xpos,sub2_lev,1)
    ic=ci(1)
    clu=cl(1)
    own=(cpu_map(ic)==myid .and. cl(1)==sub2_lev)
  end subroutine find_cell

  !! cell of the finest lattice index r (absolute), owned here and at nlevelmax?
  !! (clu: its level)
  subroutine abs_cell(r,ic,own)
    integer,dimension(1:3),intent(in)::r
    integer,intent(out)::ic
    logical,intent(out)::own
    xpos(1,1:3)=(dble(r)+0.5d0)*dxm
    call get_cell_index(ci,cl,xpos,sub2_lev,1)
    ic=ci(1)
    clu=cl(1)
    own=(cpu_map(ic)==myid .and. cl(1)==sub2_lev)
  end subroutine abs_cell

  !! slot of cell ic (0: none)
  integer function slot(ic)
    integer,intent(in)::ic
    integer::q
    slot=0
    do q=1,sub2_nrslot
       if(sub2_rcell(q)==ic)then
          slot=q
          return
       end if
    end do
  end function slot

  !! add du (extensive) to cell ic (the mass limit is applied by the caller);
  !! internal energy kept above the floor emin: first from the kinetic energy (the
  !! velocity is scaled down, E kept), energy is created (ecre, nfl) only when E < emin
  subroutine add_cell(ic,du)
    integer,intent(in)::ic
    real(dp),dimension(1:nvar),intent(in)::du
    real(dp)::dens,ekin,eint,emin,etot
    uold(ic,1:nvar)=uold(ic,1:nvar)+du/vol
    dens=uold(ic,1)
    ekin=0.5d0*sum(uold(ic,2:ndim+1)**2)/dens
    etot=uold(ic,ndim+2)
    eint=etot-ekin
    emin=dens*sub2_ramparam%efloor
    if(eint<emin)then
       nfl=nfl+1
       if(etot>emin)then
          uold(ic,2:ndim+1)=uold(ic,2:ndim+1)*sqrt((etot-emin)/ekin)
       else
          ecre=ecre+(emin-etot)*vol
          uold(ic,2:ndim+1)=0d0
          uold(ic,ndim+2)=emin
       end if
    end if
  end subroutine add_cell
end subroutine sub2_sync_cells
!################################################################
!################################################################
!################################################################
!################################################################
subroutine sub2_sink_update
  use amr_commons, only: dp, ndim, levelmin, nlevelmax, ncpu, myid, active, reception, numbl, &
       & simple_boundary, fix_smbh_position
  use pm_commons, only: nsink, idsink, msink, vsink, dMBH_coarse, dMsmbh, ncloud_sink, &
       & headp, nextp, numbp, typep, idp, vp, mp, is_cloud
  use hydro_commons, only: nvar, uold
  use mpi_mod
  use sub2_commons, only: sub2_on, sub2_acc_mode, sub2_acc_none, sub2_accn, sub2_acchas, sub2_nspin, &
       & sub2_spinid, sub2_spindm, sub2_df_mode, sub2_dfdv, sub2_lev
  implicit none
  !------------------------------------------------------------------------
  ! SUB2: accretion of the sinks with a SUB2 grid (sub2_accretion).
  ! Called by amr_step at nlevelmax after set_uold and sub2_sync_cells (every rank,
  ! collective): the cells then hold what flowed into the grids in this step (the
  ! transport exchange), so they can give what the grids accreted from it; the
  ! cells and the sinks change in the same fine step as the grids:
  !   accrete_sub2  : the mass the grids removed is taken from the RAMSES cells it
  !                   was in; per sink (1-epsilon_r) dM, its momentum and dM
  !   reduce over the ranks, update msink, vsink, dMBH_coarse, dMsmbh, and the
  !   cloud particles (velocity change of the sink, mass shared over the cloud)
  !   sub2_acc_take : clear the pending mass
  ! grow_bondi does not accrete for these sinks (it sets their rate from SUB2).
  ! Also the dynamical friction of SUB2 (sub2_df_hosts, sub2_dfdv) on the hosts: vsink
  ! and the cloud (RAMSES drag_part is not used with SUB2).
  !------------------------------------------------------------------------
  integer::isink,k,nv,nb,ilevel,icpu,igrid,jgrid,npart1,ipart,jpart,next_part,ivar
  integer,external::sub2_acc_entry,sub2_find_id
  logical::changed,fbon,lacc
#ifndef WITHOUTMPI
  integer::info
  real(dp),dimension(:),allocatable::buf_all
#endif
  real(dp),dimension(:),allocatable::buf
  real(dp),dimension(:,:),allocatable::dv
  real(dp),dimension(:),allocatable::dmc
  real(dp),dimension(1:ndim)::vold

  if(.not.sub2_on)return
  if(nsink==0)return
  lacc=sub2_acc_mode/=sub2_acc_none
  if(.not.lacc .and. sub2_df_mode==0)return

  ! buf: per entry k of the hand-over list (sub2_accn, the RAMSES sinks of this coarse
  ! step: k = isink unless the list is older, sub2_acc_entry)
  nv=2+ndim
  nb=nv*max(sub2_accn,1)
  allocate(buf(1:nb))
  buf=0d0
  fbon=.false.
  if(lacc)then
  call accrete_sub2(buf,nv)
  call feedback_sub2(fbon)            ! AGN feedback of the grids added to their cells
#ifndef WITHOUTMPI
  allocate(buf_all(1:nb))
  call MPI_ALLREDUCE(buf,buf_all,nb,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
  buf=buf_all
  deallocate(buf_all)
#endif

  ! The cells changed on their owners: update the virtual cells (as after grow_bondi
  ! in amr_step). buf is the same on every rank.
  changed=fbon
  do k=1,sub2_accn
     if(buf(nv*(k-1)+2)>0d0)changed=.true.
  end do
  if(changed .and. ncpu>1)then
     do ivar=1,nvar
        call make_virtual_fine_dp(uold(1,ivar),sub2_lev)
     end do
  end if
  if(changed .and. simple_boundary)call make_boundary_hydro(sub2_lev)
  end if

  ! Sink update (as the end of grow_bondi)
  allocate(dv(1:nsink,1:ndim),dmc(1:nsink))
  dv=0d0; dmc=0d0
  do isink=1,nsink
     if(.not.lacc)exit
     k=sub2_acc_entry(isink)
     if(k<=0)cycle
     if(.not.sub2_acchas(k))cycle
     call sub2_acc_take(k)
     if(buf(nv*(k-1)+2)<=0d0)cycle
     ! black-hole mass gained, for the spin in the next grow_bondi (sub2_spin_mass)
     call spin_add(idsink(isink),buf(nv*(k-1)+1))
     vold(1:ndim)=vsink(isink,1:ndim)
     if(.not.fix_smbh_position)then
        vsink(isink,1:ndim)=(vsink(isink,1:ndim)*msink(isink)+buf(nv*(k-1)+3:nv*k)) &
             & /(msink(isink)+buf(nv*(k-1)+1))
     endif
     msink(isink)=msink(isink)+buf(nv*(k-1)+1)
     dMBH_coarse(isink)=dMBH_coarse(isink)+buf(nv*(k-1)+2)
     dMsmbh(isink)=dMsmbh(isink)+buf(nv*(k-1)+1)
     dv(isink,1:ndim)=vsink(isink,1:ndim)-vold(1:ndim)
     call sub2_sat_dv(isink,dv(isink,1:ndim))    ! nbody satellite: its SUB2 orbit too
     dmc(isink)=buf(nv*(k-1)+1)/dble(ncloud_sink)
  end do
  ! dynamical friction (SUB2) of the last fine step
  if(sub2_df_mode/=0)then
     do isink=1,nsink
        if(all(sub2_dfdv(1:ndim,isink)==0d0))cycle
        if(.not.fix_smbh_position)then
           vsink(isink,1:ndim)=vsink(isink,1:ndim)+sub2_dfdv(1:ndim,isink)
           dv(isink,1:ndim)=dv(isink,1:ndim)+sub2_dfdv(1:ndim,isink)
        end if
        sub2_dfdv(1:ndim,isink)=0d0
     end do
  end if

  ! Cloud particles: velocity change of the sink, accreted mass shared over the cloud
  do ilevel=levelmin,nlevelmax
     do icpu=1,ncpu
        do jgrid=1,numbl(icpu,ilevel)
           if(icpu==myid)then
              igrid=active(ilevel)%igrid(jgrid)
           else
              igrid=reception(icpu,ilevel)%igrid(jgrid)
           end if
           npart1=numbp(igrid)
           if(npart1>0)then
              ipart=headp(igrid)
              do jpart=1,npart1
                 next_part=nextp(ipart)
                 if(is_cloud(typep(ipart)))then
                    isink=-idp(ipart)
                    if(dmc(isink)>0d0 .or. any(dv(isink,1:ndim)/=0d0))then
                       vp(ipart,1:ndim)=vp(ipart,1:ndim)+dv(isink,1:ndim)
                       mp(ipart)=mp(ipart)+dmc(isink)
                    end if
                 end if
                 ipart=next_part
              end do
           end if
        end do
     end do
  end do
  deallocate(buf,dv,dmc)

contains
  !! add the black-hole mass dm of sink id to the list for the spin (sub2_spin_mass)
  subroutine spin_add(id,dm)
    integer,intent(in)::id
    real(dp),intent(in)::dm
    integer::i
    i=sub2_find_id(id,sub2_spinid,sub2_nspin,1)
    if(i>0)then
       sub2_spindm(i)=sub2_spindm(i)+dm
       return
    end if
    if(sub2_nspin>=size(sub2_spinid))return
    sub2_nspin=sub2_nspin+1
    sub2_spinid(sub2_nspin)=id
    sub2_spindm(sub2_nspin)=dm
  end subroutine spin_add
end subroutine sub2_sink_update
!################################################################
!################################################################
!################################################################
!################################################################
subroutine accrete_sub2(buf,nv)
  use amr_commons, only: dp, nvector, ndim, nlevelmax, cpu_map, myid
  use hydro_commons, only: nvar, uold, unew
  use sub2_commons, only: sub2_accn, sub2_accid, sub2_acchas, sub2_accdmb, sub2_accxb, sub2_accdpb, &
       & sub2_agn, sub2_ramparam, sub2_sinkarray, sub2_nbin
  implicit none
  integer::nv
  real(dp),dimension(1:nv*sub2_accn)::buf
  !------------------------------------------------------------------------
  ! SUB2, called by sub2_sink_update: the grid of a sink has removed gas
  ! from its cells; sub2_acc_handover split that mass dM_b and its momentum p_b (the
  ! momentum the gas had in the grid, lab frame) by the RAMSES finest cell b it lay
  ! in (at most sub2_nbin = 27 cells overlap the grid box). Each rank takes them from the cells it
  ! owns: mass dM_b and momentum p_b, the specific total energy and the passive
  ! concentrations kept (the energy the accreted gas has in the grid includes what it
  ! gained in the sink potential, which the RAMSES cell holds as potential energy;
  ! internal energy floor), at most half of a cell's mass (message otherwise; p_b
  ! scaled alike), and adds per entry k of the hand-over list to buf: (1-epsilon_r) dM,
  ! dM, (1-epsilon_r) p_b. epsilon_r and the Eddington rate from sub2_sinkarray(k)
  ! (sub2_updatesink: the rule of accrete_bondi, sub2_agn_eps), the MAD floor with the
  ! rate of the last sub2_grow (mdot_bh).
  ! The cell and the grid lose the same momentum, so the restriction finds them in
  ! agreement. Hydro solver only.
  !------------------------------------------------------------------------
  integer::k,b,i0
  integer,dimension(1:nvector)::ci,cl
  real(dp),dimension(1:nvector,1:3)::xpos
  real(dp)::vol,d,dm,fac,epsilon_r,dmsink,ekin,dmed
  real(dp),dimension(1:3)::dp_b

  do k=1,sub2_accn
     if(.not.sub2_acchas(k))cycle
     if(sum(sub2_accdmb(:,k))<=0d0)cycle
     ! radiative efficiency as in accrete_bondi
     epsilon_r=sub2_sinkarray(k)%eps_r
     dmed=sub2_sinkarray(k)%mdot_edd
     if(sub2_agn%mad_jet)then
        if(sub2_sinkarray(k)%mdot_bh/dmed.lt.sub2_agn%x_floor)then
           epsilon_r=epsilon_r*(sub2_sinkarray(k)%mdot_bh/(sub2_agn%x_floor*dmed))
        endif
     endif
     if(.not.sub2_ramparam%sink_agn)epsilon_r=0d0
     i0=nv*(k-1)
     do b=1,sub2_nbin
        dm=sub2_accdmb(b,k)
        if(dm<=0d0)cycle
        xpos(1,1:3)=sub2_accxb(1:3,b,k)
        call get_cell_index(ci,cl,xpos,nlevelmax,1)
        if(cpu_map(ci(1))/=myid)cycle
        vol=(sub2_ramparam%scale*0.5d0**cl(1))**ndim
        d=uold(ci(1),1)
        dp_b(1:3)=sub2_accdpb(1:3,b,k)
        if(dm>0.5d0*d*vol)then
           write(*,'(a,i8,a,es12.4,a,es12.4)')' SUBSUB accrete_sub2: sink',sub2_accid(k), &
                & ' takes',dm,' from a cell of mass',d*vol
           dp_b=dp_b*0.5d0*d*vol/dm
           dm=0.5d0*d*vol
        end if
        fac=dm/(d*vol)
        dmsink=dm*(1d0-epsilon_r)
        buf(i0+1)=buf(i0+1)+dmsink
        buf(i0+2)=buf(i0+2)+dm
        buf(i0+3:i0+2+ndim)=buf(i0+3:i0+2+ndim)+(1d0-epsilon_r)*dp_b(1:ndim)
        uold(ci(1),1:nvar)=(1d0-fac)*uold(ci(1),1:nvar)
        ! momentum: the cell gives p_b, not fac times its own (velocity kept above)
        uold(ci(1),2:ndim+1)=uold(ci(1),2:ndim+1)+fac*uold(ci(1),2:ndim+1)/(1d0-fac)-dp_b(1:ndim)/vol
        d=uold(ci(1),1)
        ekin=0.5d0*sum(uold(ci(1),2:ndim+1)**2)/d
        if(uold(ci(1),ndim+2)-ekin<d*sub2_ramparam%efloor)uold(ci(1),ndim+2)=ekin+d*sub2_ramparam%efloor
        ! called after set_uold (amr_step): unew is copied from uold at the next
        ! set_unew; kept equal
        unew(ci(1),1:nvar)=uold(ci(1),1:nvar)
     end do
  end do

end subroutine accrete_sub2
!################################################################
!################################################################
!################################################################
!################################################################
subroutine feedback_sub2(fbon)
  use amr_commons, only: dp, nvector, ndim, nlevelmax, cpu_map, myid
  use hydro_commons, only: nvar, uold, unew
  use sub2_commons, only: sub2_fb_on, sub2_accn, sub2_accid, sub2_acchas, sub2_accfb, sub2_accxb, sub2_ramparam, &
       & sub2_nbin
  implicit none
  logical,intent(out)::fbon
  !------------------------------------------------------------------------
  ! SUB2, called by sub2_sink_update after accrete_sub2: the AGN feedback
  ! that the grid of a sink put into its cells in this fine step (sub2_feedback),
  ! summed per RAMSES finest cell b (sub2_accfb: mass, momentum, energy, lab frame),
  ! is added to that cell by its owner, so that RAMSES gets the same source as the
  ! grid. Passive scalars keep their concentration. A cell keeps at least half of
  ! its mass and its internal energy stays above the floor (messages otherwise).
  ! fbon: some feedback was added (the same on every rank).
  !------------------------------------------------------------------------
  integer::k,b,ivar
  integer,dimension(1:nvector)::ci,cl
  real(dp),dimension(1:nvector,1:3)::xpos
  real(dp)::vol,d,fac,ekin,eint
  real(dp),dimension(1:5)::du

  fbon=.false.
  if(.not.sub2_fb_on)return
  do k=1,sub2_accn
     if(.not.sub2_acchas(k))cycle
     if(all(sub2_accfb(:,:,k)==0d0))cycle
     fbon=.true.
     do b=1,sub2_nbin
        du=sub2_accfb(1:5,b,k)
        if(all(du==0d0))cycle
        xpos(1,1:3)=sub2_accxb(1:3,b,k)
        call get_cell_index(ci,cl,xpos,nlevelmax,1)
        if(cpu_map(ci(1))/=myid)cycle
        vol=(sub2_ramparam%scale*0.5d0**cl(1))**ndim
        d=uold(ci(1),1)
        fac=1d0
        if(d*vol+du(1)<0.5d0*d*vol)then
           write(*,'(a,i8,a,es12.4,a,es12.4)')' SUBSUB feedback_sub2: sink',sub2_accid(k), &
                & ' cell gives',-du(1),' of',d*vol
           fac=0.5d0*d*vol/max(-du(1),tiny(1d0))
        end if
        du=fac*du
        do ivar=ndim+3,nvar
           uold(ci(1),ivar)=uold(ci(1),ivar)*(1d0+du(1)/(d*vol))
        end do
        uold(ci(1),1:5)=uold(ci(1),1:5)+du/vol
        unew(ci(1),1:nvar)=uold(ci(1),1:nvar)
        d=uold(ci(1),1)
        ekin=0.5d0*sum(uold(ci(1),2:ndim+1)**2)/d
        eint=uold(ci(1),ndim+2)-ekin
        if(eint<d*sub2_ramparam%efloor)then
           write(*,'(a,i8)')' SUBSUB feedback_sub2: internal energy floor, sink',sub2_accid(k)
           uold(ci(1),ndim+2)=ekin+d*sub2_ramparam%efloor
           unew(ci(1),ndim+2)=uold(ci(1),ndim+2)
        end if
     end do
  end do

end subroutine feedback_sub2
!################################################################
!################################################################
!################################################################
!################################################################
subroutine sub2_restrict
  use amr_commons, only: dp, nvector, ndim, nlevelmax, boxlen, cpu_map, myid
  use hydro_commons, only: uold
  use sub2_commons, only: sub2_on, sub2_active, sub2_restrict_on=>sub2_restrict, sub2_syno, &
       & sub2_synst, sub2_rsdu, sub2_synn, sub2_synid, sub2_synhas, sub2_info, sub2_ramparam, &
       & sub2_lev, sub2_nbin, sub2_binr, sub2_restrict_wt
  implicit none
  !------------------------------------------------------------------------
  ! SUB2, active mode: restriction (amr_step, nlevelmax, after the second
  ! gravity half kick, so that RAMSES and the grids are at the same time). The covered
  ! part omega_b of every RAMSES cell b takes the mean velocity and specific total energy
  ! of the grid gas in it (sub2_synst, lab frame), its mass is kept:
  !   (rho v)_b <- (1 - omega_b) (rho v)_b + omega_b rho_b  P_S/M_S
  !   E_b       <- (1 - omega_b) E_b       + omega_b rho_b  E_S/M_S
  ! The weight (sub2_restrict_wt):
  !   'volume': omega_b = f_b, the covered volume fraction (the cell taken as uniform)
  !   'mass'  : omega_b = phi_b = min(M_S,b, M_b)/M_b, the share of the cell mass that is
  !             grid gas; the covered part then holds exactly P_S and E_S of the grid,
  !             the rest of the cell keeps its own specific values
  ! (a centred grid, f = 1: both give the grid mean, as upload_fine does for a
  ! refined cell). The change replaces what RAMSES computes there with its own gravity
  ! (no deep sink potential) by SUB2; summed in sub2_rsdu. The owners apply it; the
  ! virtual cells are updated later in amr_step.
  ! A cell that two grids cover in parts (boxes of two sinks within 2 L, sub2_merge)
  ! takes the changes of both from the same state: (1 - om1 - om2) u + om1 g1 + om2 g2
  ! (all changes are computed first, then added). With 'mass' the weights of a shared
  ! cell are scaled down when they sum above 1 (the volumes never do).
  !------------------------------------------------------------------------
  integer::n,k,b,d,c,j,b2,nl
  integer,dimension(:,:),allocatable::cia
  real(dp),dimension(:,:,:),allocatable::dua
  real(dp),dimension(:,:),allocatable::wb,wsum
  logical::wmass,near
  integer,dimension(1:nvector)::ci,cl
  real(dp),dimension(1:nvector,1:3)::xpos
  real(dp)::dxm,vol,f,dens,ekin,eint,emin

  if(.not.sub2_on .or. .not.sub2_active .or. .not.sub2_restrict_on)return
  n=sub2_synn
  if(n==0)return
  dxm=sub2_info%lcell                     ! RAMSES cell at the SUB2 level (sub2_lev)
  vol=dxm**ndim
  wmass=(trim(sub2_restrict_wt)=='mass')
  allocate(cia(1:sub2_nbin,1:n),dua(1:ndim+1,1:sub2_nbin,1:n))
  cia=0
  dua=0d0
  if(wmass)then
     allocate(wb(1:sub2_nbin,1:n))
     wb=0d0
  end if
  ! 1. changes, from the state before the restriction
  do k=1,n
     if(.not.sub2_synhas(k))cycle
     do b=1,sub2_nbin
        f=sub2_synst(6,b,k)
        if(f<=0d0 .or. sub2_synst(1,b,k)<=0d0)cycle
        do d=1,3
           xpos(1,d)=(dble(sub2_syno(d,k)+sub2_binr(b,d))+0.5d0)*dxm
        end do
        xpos(1,1:3)=modulo(xpos(1,1:3),boxlen)
        call get_cell_index(ci,cl,xpos,sub2_lev,1)
        if(cpu_map(ci(1))/=myid .or. cl(1)/=sub2_lev)cycle
        cia(b,k)=ci(1)
        dens=uold(ci(1),1)
        if(wmass)then
           f=min(sub2_synst(1,b,k),dens*vol)/(dens*vol)
           wb(b,k)=f
        end if
        dua(1:ndim,b,k)=f*(dens*sub2_synst(2:ndim+1,b,k)/sub2_synst(1,b,k)-uold(ci(1),2:ndim+1))
        dua(ndim+1,b,k)=f*(dens*sub2_synst(5,b,k)/sub2_synst(1,b,k)-uold(ci(1),ndim+2))
     end do
  end do
  ! 1b. 'mass': a cell shared by grids whose weights sum above 1. Two boxes share a
  ! cell only if their corners are within 2 lattice cells in every dimension (periodic).
  if(wmass .and. n>1)then
     allocate(wsum(1:sub2_nbin,1:n))
     wsum=wb
     nl=nint(boxlen/dxm)
     do k=1,n-1
        if(.not.any(cia(:,k)>0))cycle
        do j=k+1,n
           if(.not.any(cia(:,j)>0))cycle
           near=.true.
           do d=1,ndim
              c=modulo(sub2_syno(d,k)-sub2_syno(d,j)+nl/2,nl)-nl/2
              if(abs(c)>2)near=.false.
           end do
           if(.not.near)cycle
           do b=1,sub2_nbin
              if(cia(b,k)==0)cycle
              do b2=1,sub2_nbin
                 if(cia(b2,j)/=cia(b,k))cycle
                 wsum(b,k)=wsum(b,k)+wb(b2,j)
                 wsum(b2,j)=wsum(b2,j)+wb(b,k)
              end do
           end do
        end do
     end do
     do k=1,n
        do b=1,sub2_nbin
           if(cia(b,k)>0 .and. wsum(b,k)>1d0)dua(:,b,k)=dua(:,b,k)/wsum(b,k)
        end do
     end do
     deallocate(wsum)
  end if
  ! 2. add them
  do k=1,n
     do b=1,sub2_nbin
        c=cia(b,k)
        if(c==0)cycle
        uold(c,2:ndim+2)=uold(c,2:ndim+2)+dua(:,b,k)
        sub2_rsdu(1:ndim)=sub2_rsdu(1:ndim)+dua(1:ndim,b,k)*vol
        sub2_rsdu(4)=sub2_rsdu(4)+dua(ndim+1,b,k)*vol
     end do
  end do
  ! 3. internal energy floor
  do k=1,n
     do b=1,sub2_nbin
        c=cia(b,k)
        if(c==0)cycle
        dens=uold(c,1)
        ekin=0.5d0*sum(uold(c,2:ndim+1)**2)/dens
        eint=uold(c,ndim+2)-ekin
        emin=dens*sub2_ramparam%efloor
        if(eint<emin)then
           write(*,'(a,i8)')' SUBSUB sub2_restrict: internal energy floor, sink',sub2_synid(k)
           sub2_rsdu(4)=sub2_rsdu(4)+(ekin+emin-uold(c,ndim+2))*vol
           uold(c,ndim+2)=ekin+emin
        end if
     end do
  end do
  deallocate(cia,dua)
  if(wmass)deallocate(wb)
end subroutine sub2_restrict
!################################################################
!################################################################
!################################################################
!################################################################
subroutine sub2_src(imark)
  use amr_commons, only: dp, nvector, ndim, nlevelmax, boxlen, cpu_map, myid
  use hydro_commons, only: uold, unew
  use mpi_mod
  use sub2_commons, only: sub2_on, sub2_active, sub2_restrict_on=>sub2_restrict, sub2_synn, &
       & sub2_synhas, sub2_syno, sub2_synst, sub2_srcmk, sub2_srcdu, sub2_srcon, sub2_info, &
       & sub2_lev, sub2_nbin, sub2_binr
  implicit none
  integer,intent(in)::imark
  !------------------------------------------------------------------------
  ! SUB2, active mode with restriction: sources of RAMSES in the covered
  ! cells (cells b of sub2_synst with f_b > 0). sub2_restrict makes the covered part of
  ! a cell the grid gas; what other modules add to the cell (stars, winds, supernovae,
  ! other sinks) is handed to the grid instead of being lost (energy) or making the
  ! cell and the grid differ (mass). amr_step (nlevelmax) brackets these modules
  ! between the restriction and the next sub2_fine, leaving out the gravity kicks
  ! (synchro_hydro_fine; the grid has its own gravity):
  !   imark = 1 : add the change since the mark (owner of the cell), set a new mark
  !   imark = 2 : the same; the marks summed over the ranks (load balance until the
  !               next call: the next owner of the cell has the mark)
  !   imark = 0 : add the change since the mark, no mark
  !   imark = 3 : the same from unew (after set_unew: what godunov_fine starts from;
  !               stellar_winds_fine adds to unew, a change of uold is lost there),
  !               then sub2_srcdu summed over the ranks (before sub2_fine, which gives
  !               it to the grids: sub2_src_apply), with the cell mass after the
  !               changes in sub2_srcdu(6,:,:) (the mass share of sub2_src_apply)
  ! A cell not at sub2_lev is skipped. Hydro variables 1..ndim+2 only.
  !------------------------------------------------------------------------
  integer::k,b,d,n
  integer,dimension(1:nvector)::ci,cl
  real(dp),dimension(1:nvector,1:3)::xpos
  real(dp)::dxm,vol
  real(dp),dimension(1:5)::u
#ifndef WITHOUTMPI
  integer::info
  real(dp),dimension(:,:,:),allocatable::buf
#endif

  if(.not.sub2_on .or. .not.sub2_active .or. .not.sub2_restrict_on)return
  n=sub2_synn
  if(n==0)then
     sub2_srcon=.false.
     return
  end if
  dxm=sub2_info%lcell                     ! RAMSES cell at the SUB2 level (sub2_lev)
  vol=dxm**ndim
  do k=1,n
     if(.not.sub2_synhas(k))cycle
     do b=1,sub2_nbin
        if(sub2_synst(6,b,k)<=0d0)cycle
        do d=1,3
           xpos(1,d)=(dble(sub2_syno(d,k)+sub2_binr(b,d))+0.5d0)*dxm
        end do
        xpos(1,1:3)=modulo(xpos(1,1:3),boxlen)
        call get_cell_index(ci,cl,xpos,sub2_lev,1)
        if(cpu_map(ci(1))/=myid .or. cl(1)/=sub2_lev)then
           sub2_srcmk(:,b,k)=0d0
           cycle
        end if
        if(imark==3)then
           ! before godunov_fine: unew (set_unew copied uold; stellar_winds_fine adds to unew)
           u(1:5)=unew(ci(1),1:5)
        else
           u(1:5)=uold(ci(1),1:5)
        end if
        if(sub2_srcon .and. sub2_srcmk(1,b,k)>0d0) &
             & sub2_srcdu(1:5,b,k)=sub2_srcdu(1:5,b,k)+(u(1:5)-sub2_srcmk(:,b,k))*vol
        if(imark==3)sub2_srcdu(6,b,k)=u(1)*vol
        sub2_srcmk(:,b,k)=u(1:5)
     end do
  end do
  sub2_srcon=imark==1 .or. imark==2
#ifndef WITHOUTMPI
  if(imark==2 .or. imark==3)then
     if(imark==2)then
        allocate(buf(1:5,1:sub2_nbin,1:n))
        call MPI_ALLREDUCE(sub2_srcmk(:,:,1:n),buf,5*sub2_nbin*n,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
        sub2_srcmk(:,:,1:n)=buf
     else
        allocate(buf(1:6,1:sub2_nbin,1:n))
        call MPI_ALLREDUCE(sub2_srcdu(:,:,1:n),buf,6*sub2_nbin*n,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
        sub2_srcdu(:,:,1:n)=buf
     end if
     deallocate(buf)
  end if
#endif
end subroutine sub2_src
!################################################################
!################################################################
!################################################################
!################################################################
logical function sub2_covered(x,dxc)
  use amr_commons, only: dp, boxlen
  use sub2_commons, only: sub2_on, sub2_active, sub2_synn, sub2_synhas, sub2_sinkarray, sub2_info
  implicit none
  real(dp),dimension(1:3),intent(in)::x
  real(dp),intent(in)::dxc
  !------------------------------------------------------------------------
  ! SUB2: the cell of centre x and size dxc overlaps the box of a grid
  ! (active mode; box centre: the sink position of the last fine step). No star
  ! formation (starform2) and no new sink (make_sink) there: the grid holds that gas.
  !------------------------------------------------------------------------
  integer::k
  real(dp)::h
  real(dp),dimension(1:3)::r
  sub2_covered=.false.
  if(.not.sub2_on .or. .not.sub2_active)return
  h=0.5d0*(dxc+sub2_info%boxlen)*(1d0-1d-10)
  do k=1,sub2_synn
     if(.not.sub2_synhas(k))cycle
     r=x-sub2_sinkarray(k)%sink_pos
     r=r-boxlen*nint(r/boxlen)
     if(all(abs(r)<h))then
        sub2_covered=.true.
        return
     end if
  end do
end function sub2_covered
