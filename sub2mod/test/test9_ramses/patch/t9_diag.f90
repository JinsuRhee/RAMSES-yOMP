!!-----
!! TEST ONLY (test9_ramses): diagnostics of RAMSES + SUB2 (called from the patched
!! amr_step of this folder; reads both codes, so it is test code, not core).
!!
!!   t9_diag  (finest level, before sub2_fine: RAMSES uold and the SUB2 grids are
!!            both at the start of the step, t - dtnew):
!!     t9_diag_<myid>.txt, one line per SUB2 grid and fine step:
!!       t, sink id, M, px, py, pz, E of the RAMSES host cell (u dx^3) and of the
!!       SUB2 interior (sum u dV), and the mass that left the SUB2 grid through
!!       its boundary in the previous fine step (sum of bflux)
!!     t9_fb_<myid>.txt (sub2_fb_on): t, sink id, X, jet axis, energy released, kept
!!       energies and jet mass, deferred mass, assumed rate (per grid and fine step)
!!     t9_src_<myid>.txt (sub2_active, sub2_restrict): t, sources of RAMSES in the covered
!!       cells the grids of this rank took (sub2_srcsum, cumulative), every fine step
!!     T9_SRCTEST = a (env): test of sub2_src, the host cell of every grid gets (in unew) mass,
!!       momentum, energy times (1 + a) and heat a times its internal energy, every step
!!     T9_SRCKICK = dv (env): test of sub2_src with momentum, the host cell of every grid gets
!!       rho dv along x and the kinetic energy that adds (internal energy kept), every step;
!!       t9_kick_<myid>.txt: t, sink id, internal and kinetic (frame) energy of the SUB2
!!       interior, sub2_srcsum(5)
!!     t9_acc.txt (sub2_accretion; sums over the ranks, written by rank 1): t, gas mass of the leaf cells of
!!       all levels, total sink mass, sum acc_m, sum acc_dmstep of the grids
!!   t9_dump  (levelmin, every T9_DTDUMP in code time, env variable, default 0.25):
!!     t9_ramses_<NNN>_<myid>.bin : leaf cells of nlevelmax (i, j, k as int32;
!!                                  rho, vx, vy, vz, P as real32)
!!     t9_sub2_<NNN>_<myid>.bin   : every SUB2 grid (sink id, x_sink, N; interior
!!                                  rho, vx, vy, vz, P as real32, x fastest)
!!-----
subroutine t9_diag(ilevel)
  use amr_commons
  use hydro_commons
  use pm_commons, only: msink, nsink, vsink, vp, mp, npartmax
#ifndef WITHOUTMPI
  use mpi_mod
#endif
  use sub2_commons
  implicit none
  integer, intent(in) :: ilevel
  integer :: i, j, k, key, ig, ilun, n, ind, iskip
  real(dp) :: mgas, macc, mpend, mcov
  real(dp), dimension(1:3) :: red, red_all
  integer :: info
  real(dp), dimension(1:3,1:sub2_nbin) :: pts
  real(dp), dimension(1:sub2_nbin) :: fb, mb
  real(dp) :: mrf, msf, mrp, msp, dv3, dmis
  real(dp) :: mrb, wv, wm, es, evol, emas, devol, demas, psa, dpvol, dpmas
  real(dp), dimension(1:3) :: psb
  real(dp), dimension(1:5,1:sub2_nbin) :: sb
  integer :: ilw
  integer :: nfull, ilb
  integer :: ib
  logical, save :: ex2 = .false.
  integer, dimension(1:nvector) :: ci, cl
  real(dp), dimension(1:nvector,1:3) :: xp
  real(dp) :: dxc, vol, dv
  real(dp), dimension(1:5) :: uc, us
  real(dp) :: bout
  character(len=8) :: cid
  real(dp), save :: srct = -1.0d0, srck = 0.0d0
  real(dp) :: eint, ekin, rr
  logical :: ex

  if(.not. sub2_on) return
  dxc = boxlen*0.5d0**nlevelmax
  vol = dxc**3
  write(cid, '(i5.5)') myid
  inquire(file='t9_diag_'//trim(cid)//'.txt', exist=ex)
  if(ex) then
     open(newunit=ilun, file='t9_diag_'//trim(cid)//'.txt', status='old', position='append', action='write')
  else
     open(newunit=ilun, file='t9_diag_'//trim(cid)//'.txt', status='new', action='write')
     write(ilun,'(a)') '# t sink_id  M_cell px_cell py_cell pz_cell E_cell  M_sub2 px_sub2 py_sub2 pz_sub2 E_sub2  dM_out_sub2(last step)'
  end if
  dv = sub2_info%dx**3
  do ig=1, sub2_info%indend
     j = sub2_array(ig)%sink_ind
     xp = 0.0d0
     xp(1,1:3) = sub2_sinkarray(j)%sink_pos
     call get_cell_index(ci, cl, xp, nlevelmax, 1)
     uc = uold(ci(1),1:5)*vol
     us = 0.0d0
     do k=1, sub2_nn
        do n=1, sub2_nn
           do i=1, sub2_nn
              key = sub2_keynto1(i, n, k)
              us = us + sub2_array(ig)%hydro(key,1:5)*dv
           end do
        end do
     end do
     bout = 0.0d0
     if(allocated(sub2_array(ig)%bflux)) bout = sum(sub2_array(ig)%bflux(:,1))
     write(ilun,'(es22.14,i6,11es22.14)') t - dtnew(ilevel), sub2_array(ig)%sink_id, uc, us, bout
  end do
  close(ilun)

  !! Test of sub2_src (env T9_SRCTEST = a): after the line above, the host cell of every
  !! grid gets a source as from another module, every fine step: mass, momentum and
  !! energy times (1 + a) and heat a times its internal energy (between the gravity kick
  !! and sub2_fine, to unew as stellar_winds_fine, so sub2_src hands it to the grid)
  if(srct < 0.0d0) then
     call get_environment_variable('T9_SRCTEST', cid, status=info)
     srct = 0.0d0
     if(info == 0) read(cid,*) srct
     call get_environment_variable('T9_SRCKICK', cid, status=info)
     srck = 0.0d0
     if(info == 0) read(cid,*) srck
     write(cid, '(i5.5)') myid
  end if
  if(srct > 0.0d0) then
     do ig=1, sub2_info%indend
        j = sub2_array(ig)%sink_ind
        xp = 0.0d0
        xp(1,1:3) = sub2_sinkarray(j)%sink_pos
        call get_cell_index(ci, cl, xp, nlevelmax, 1)
        if(cpu_map(ci(1)) /= myid) cycle
        uc = unew(ci(1),1:5)
        dxc = uc(5) - 0.5d0*sum(uc(2:4)**2)/uc(1)
        unew(ci(1),1:5) = uc*(1.0d0 + srct)
        unew(ci(1),5) = unew(ci(1),5) + srct*dxc
     end do
  end if
  if(srck /= 0.0d0) then
     do ig=1, sub2_info%indend
        j = sub2_array(ig)%sink_ind
        xp = 0.0d0
        xp(1,1:3) = sub2_sinkarray(j)%sink_pos
        call get_cell_index(ci, cl, xp, nlevelmax, 1)
        if(cpu_map(ci(1)) /= myid) cycle
        uc = unew(ci(1),1:5)
        unew(ci(1),2) = uc(2) + uc(1)*srck
        unew(ci(1),5) = uc(5) + (unew(ci(1),2)**2 - uc(2)**2)/(2.0d0*uc(1))
     end do
     inquire(file='t9_kick_'//trim(cid)//'.txt', exist=ex)
     if(ex) then
        open(newunit=ilun, file='t9_kick_'//trim(cid)//'.txt', status='old', position='append', action='write')
     else
        open(newunit=ilun, file='t9_kick_'//trim(cid)//'.txt', status='new', action='write')
        write(ilun,'(a)') '# t sink_id  E_int_sub2 E_kin_sub2(frame)  srcsum_E'
     end if
     do ig=1, sub2_info%indend
        eint = 0.0d0;  ekin = 0.0d0
        do k=1, sub2_nn
           do n=1, sub2_nn
              do i=1, sub2_nn
                 key = sub2_keynto1(i, n, k)
                 rr = 0.5d0*sum(sub2_array(ig)%hydro(key,2:4)**2)/sub2_array(ig)%hydro(key,1)
                 ekin = ekin + rr*dv
                 eint = eint + (sub2_array(ig)%hydro(key,5) - rr)*dv
              end do
           end do
        end do
        write(ilun,'(es22.14,i6,3es22.14)') t - dtnew(ilevel), sub2_array(ig)%sink_id, eint, ekin, sub2_srcsum(5)
     end do
     close(ilun)
  end if

  !! AGN feedback (sub2_fb_on): per grid t, sink id, Eddington ratio of the last fine
  !! step (mode), jet axis (unit vector), energy released (cumulative since the start
  !! or restart), kept energies and jet mass, deferred accreted mass and the rate the
  !! time step limit assumed
  if(sub2_fb_on) then
     inquire(file='t9_fb_'//trim(cid)//'.txt', exist=ex)
     if(ex) then
        open(newunit=ilun, file='t9_fb_'//trim(cid)//'.txt', status='old', position='append', action='write')
     else
        open(newunit=ilun, file='t9_fb_'//trim(cid)//'.txt', status='new', action='write')
        write(ilun,'(a)') '# t sink_id  X  jx jy jz  E_fb(cum)  fb_ewait fb_esave fb_ejet fb_mjet  fb_mdef  fb_mdp'
     end if
     do ig=1, sub2_info%indend
        j = sub2_array(ig)%sink_ind
        red = sub2_sinkarray(j)%jaxis
        if(sum(red**2) > 0.0d0) red = red/sqrt(sum(red**2))
        write(ilun,'(es22.14,i6,11es14.6)') t - dtnew(ilevel), sub2_array(ig)%sink_id, &
             & min(sub2_array(ig)%fb_x, 1.0d30), red, sub2_array(ig)%fb_e, sub2_array(ig)%fb_ewait, &
             & sub2_array(ig)%fb_esave, sub2_array(ig)%fb_ejet, sub2_array(ig)%fb_mjet, sub2_array(ig)%fb_mdef, &
             & sub2_array(ig)%fb_mdp
     end do
     close(ilun)
  end if

  !! Sources of RAMSES in the covered cells (sub2_active, sub2_restrict; sub2_src): t and
  !! what the grids of this rank took up to the last fine step (sub2_srcsum: mass, momentum,
  !! energy in the grid frames, cumulative), when it changed
  if(sub2_active .and. sub2_restrict .and. sub2_info%indend > 0) then
     inquire(file='t9_src_'//trim(cid)//'.txt', exist=ex)
     if(ex) then
        open(newunit=ilun, file='t9_src_'//trim(cid)//'.txt', status='old', position='append', action='write')
     else
        open(newunit=ilun, file='t9_src_'//trim(cid)//'.txt', status='new', action='write')
        write(ilun,'(a)') '# t  dM dPx dPy dPz dE (cumulative, taken by the grids of this rank)'
     end if
     write(ilun,'(es22.14,5es14.6)') t - dtnew(ilevel), sub2_srcsum
     close(ilun)
  end if

  !! Accretion (sub2_accretion /= 'none', one rank): t, gas mass of the leaf cells of all levels,
  !! total sink mass, mass removed by the SUB2 grids
  !! (sum acc_m) and its part not yet taken by RAMSES (sum acc_dmstep)
  if(sub2_acc_mode /= sub2_acc_none) then
     call t9_mgas(mgas)
     macc = 0.0d0;  mpend = 0.0d0
     do ig=1, sub2_info%indend
        macc  = macc  + sub2_array(ig)%acc_m
        mpend = mpend + sub2_array(ig)%acc_dmstep
     end do
#ifndef WITHOUTMPI
     red(1) = mgas;  red(2) = macc;  red(3) = mpend
     call MPI_ALLREDUCE(red, red_all, 3, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
     mgas = red_all(1);  macc = red_all(2);  mpend = red_all(3)
#endif
     if(myid /= 1) goto 100
     inquire(file='t9_acc.txt', exist=ex)
     if(ex) then
        open(newunit=ilun, file='t9_acc.txt', status='old', position='append', action='write')
     else
        open(newunit=ilun, file='t9_acc.txt', status='new', action='write')
        write(ilun,'(a)') '# t  M_gas  M_sink  sum_acc_m  sum_acc_dmstep(pending)  |v_sink 1|  max|vp|'
     end if
     write(ilun,'(7es24.16)') t - dtnew(ilevel), mgas, sum(msink(1:nsink)), macc, mpend, &
          & sqrt(sum(vsink(1,:)**2)), maxval(abs(vp))
     close(ilun)
  end if
100 continue

  !! Covered mass (one rank, live modes): per grid t, sink id, RAMSES mass of the
  !! covered parts sum_b f_b rho_b V_b (f_b: grid interior cells binned by RAMSES cell,
  !! as the restriction, sub2_acc_points), SUB2 grid mass, total gas mass of nlevelmax
  if(sub2_bc_islive .and. ncpu == 1 .and. sub2_ndim == 3) then
     if(.not. ex2) then
        inquire(file='t9_sync.txt', exist=ex2)
        if(.not. ex2) then
           open(newunit=ilun, file='t9_sync.txt', status='new', action='write')
           write(ilun,'(a)') '# t  sink_id  M_RAMSES(covered)  M_SUB2  M_gas(all)  sub2_rsdu(px py pz E, cumulative restriction)'
           close(ilun)
        end if
        ex2 = .true.
     end if
     call t9_mgas(mgas)
     open(newunit=ilun, file='t9_sync.txt', status='old', position='append', action='write')
     do ig=1, sub2_info%indend
        j = sub2_array(ig)%sink_ind
        call sub2_acc_points(sub2_sinkarray(j)%sink_pos, pts)
        !! covered fraction and grid mass per RAMSES cell as the restriction has them
        !! (sub2_sync_collect, split by overlap)
        fb = 0.0d0
        mb = 0.0d0
        do k=1, sub2_synn
           if(sub2_synhas(k) .and. sub2_synid(k) == sub2_array(ig)%sink_id) exit
        end do
        sb = 0.0d0
        if(k <= sub2_synn .and. sub2_restrict) then
           fb = sub2_synst(6,:,k)
           mb = sub2_synst(1,:,k)
           sb = sub2_synst(1:5,:,k)
        end if
        if(all(fb <= 0.0d0)) cycle                             !! before the first sync
        vol = sub2_info%lcell**3                               !! RAMSES cell of the SUB2 level
        mcov = 0.0d0
        mrf = 0.0d0; msf = 0.0d0; mrp = 0.0d0; msp = 0.0d0; nfull = 0; dmis = 0.0d0
        es = 0.0d0; evol = 0.0d0; emas = 0.0d0; devol = 0.0d0; demas = 0.0d0
        psa = 0.0d0; dpvol = 0.0d0; dpmas = 0.0d0
        do ib=1, sub2_nbin
           if(fb(ib) <= 0.0d0) cycle
           xp(1,1:3) = pts(1:3,ib)
           call get_cell_index(ci, cl, xp, nlevelmax, 1)
           mcov = mcov + fb(ib)*uold(ci(1),1)*vol
           dmis = dmis + abs(fb(ib)*uold(ci(1),1)*vol - mb(ib))
           !! what the restriction puts in the covered part, per weight, against the grid
           if(sb(1,ib) > 0.0d0) then
              mrb = uold(ci(1),1)*vol
              wv = fb(ib)*mrb                                  !! 'volume': f_b M_b
              wm = min(sb(1,ib), mrb)                          !! 'mass'  : min(M_S, M_b)
              es = es + sb(5,ib)
              evol = evol + wv*sb(5,ib)/sb(1,ib)
              emas = emas + wm*sb(5,ib)/sb(1,ib)
              devol = devol + abs((wv/sb(1,ib) - 1.0d0)*sb(5,ib))
              demas = demas + abs((wm/sb(1,ib) - 1.0d0)*sb(5,ib))
              psb = sb(2:4,ib)
              psa = psa + sqrt(sum(psb**2))
              dpvol = dpvol + abs(wv/sb(1,ib) - 1.0d0)*sqrt(sum(psb**2))
              dpmas = dpmas + abs(wm/sb(1,ib) - 1.0d0)*sqrt(sum(psb**2))
           end if
           if(fb(ib) >= 1.0d0 - 1.0d-9) then
              nfull = nfull + 1
              mrf = mrf + uold(ci(1),1)*vol
              msf = msf + mb(ib)
           else
              mrp = mrp + fb(ib)*uold(ci(1),1)*vol
              msp = msp + mb(ib)
           end if
        end do
        write(ilun,'(es22.14,i6,7es24.16)') t - dtnew(ilevel), sub2_array(ig)%sink_id, mcov, &
             & sub2_array(ig)%mass_tot, mgas, sub2_rsdu
        !! per kind of bin: cells the box covers whole (all faces SUB2: must agree) and in part:
        !! t id nfull M_RAMSES(whole) M_SUB2(whole) f_b M_RAMSES(part) M_SUB2(part) sum_b |f_b M_b - M_S,b|
        open(newunit=ilb, file='t9_bins.txt', status='unknown', position='append', action='write')
        write(ilb,'(es22.14,i6,i4,5es24.16)') t - dtnew(ilevel), sub2_array(ig)%sink_id, nfull, mrf, msf, mrp, msp, dmis
        close(ilb)
        !! restriction weight: t id  sum E_S  sum w E_S/M_S ('volume', 'mass')
        !!   sum |w/M_S - 1| E_S ('volume', 'mass')  sum |P_S|  sum |w/M_S - 1| |P_S| ('volume', 'mass')
        open(newunit=ilw, file='t9_rwt.txt', status='unknown', position='append', action='write')
        write(ilw,'(es22.14,i6,9es24.16)') t - dtnew(ilevel), sub2_array(ig)%sink_id, es, evol, emas, &
             & devol, demas, psa, dpvol, dpmas
        close(ilw)
     end do
     close(ilun)
  end if
end subroutine t9_diag

!! Gas mass of the leaf cells of all levels on this rank (AMR runs)
subroutine t9_mgas(mgas)
  use amr_commons
  use hydro_commons
  implicit none
  real(dp), intent(out) :: mgas
  integer :: il, ind, iskip, i
  real(dp) :: vl
  mgas = 0.0d0
  do il=levelmin, nlevelmax
     vl = (boxlen*0.5d0**il)**3
     do ind=1, twotondim
        iskip = ncoarse + (ind-1)*ngridmax
        do i=1, active(il)%ngrid
           if(son(active(il)%igrid(i)+iskip) == 0) mgas = mgas + uold(active(il)%igrid(i)+iskip,1)*vl
        end do
     end do
  end do
end subroutine t9_mgas

!! Sink growth (every fine step of nlevelmax, before sub2_fine, with or without SUB2;
!! rank 1 writes t9_sink.txt): t, gas mass of all leaf cells, then per sink
!! M, dM/dt of the last grow_bondi (dMBHoverdt), |v|, x, y, z.
subroutine t9_sink(ilevel)
  use amr_commons
  use hydro_commons
  use pm_commons, only: msink, nsink, vsink, xsink, dMBHoverdt
#ifndef WITHOUTMPI
  use mpi_mod
#endif
  implicit none
  integer, intent(in) :: ilevel
  integer :: ilun, i, info
  real(dp) :: mgas, mall
  logical :: ex
  call t9_mgas(mgas)
  mall = mgas
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(mgas, mall, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
#endif
  if(myid /= 1) return
  inquire(file='t9_sink.txt', exist=ex)
  if(ex) then
     open(newunit=ilun, file='t9_sink.txt', status='old', position='append', action='write')
  else
     open(newunit=ilun, file='t9_sink.txt', status='new', action='write')
     write(ilun,'(a)') '# t  M_gas  [per sink: M  dMBHoverdt  |v|  x  y  z]'
  end if
  write(ilun,'(2es24.16)', advance='no') t - dtnew(ilevel), mall
  do i=1, nsink
     write(ilun,'(6es24.16)', advance='no') msink(i), dMBHoverdt(i), sqrt(sum(vsink(i,:)**2)), xsink(i,1:3)
  end do
  write(ilun,*)
  close(ilun)
end subroutine t9_sink

!! t9_spin0: TEST ONLY. env T9_SPIN0 = a (> 0): at the first call (start, before any feedback)
!! every sink with spinmag = 0 gets spinmag = a and bhspin = z. ic_sink always starts with
!! spinmag = 0, so the jet axis would follow the angular momentum of the first accreted gas
!! (noise in gas at rest); a spinning 1e7 M_sun BH keeps its axis for small accreted mass.
subroutine t9_spin0()
  use amr_commons
  use pm_commons, only: nsink, spinmag, bhspin
  implicit none
  logical, save :: done = .false.
  character(len=64) :: cenv
  integer :: ln, st, i
  real(dp) :: a
  if(done) return
  done = .true.
  call get_environment_variable('T9_SPIN0', cenv, ln, st)
  if(st /= 0 .or. ln == 0) return
  read(cenv,*,iostat=st) a
  if(st /= 0 .or. a <= 0.0d0) return
  do i=1, nsink
     if(spinmag(i) /= 0.0d0) cycle
     spinmag(i) = a
     bhspin(i,1:3) = (/0.0d0, 0.0d0, 1.0d0/)
  end do
  if(myid == 1) write(*,'(a,es10.3,a)') ' t9_spin0: spinmag = ', a, ', bhspin = z'
end subroutine t9_spin0

subroutine t9_dump()
  use amr_commons
  use hydro_commons
  use sub2_commons
  implicit none
  real(dp), save :: tnext = 0.0d0, dtd = -1.0d0
  integer, save :: idump = 0
  integer :: igrid, jgrid, ind, ix, iy, iz, ic, ilun, ig, i, j, k, key, n, ncell
  real(dp) :: dxl, rho
  real(dp), dimension(1:3) :: xc, v
  integer, dimension(:,:), allocatable :: ijk
  real(4), dimension(:,:), allocatable :: val
  real(4), dimension(:,:,:,:), allocatable :: sv
  character(len=16) :: cenv
  character(len=8) :: cid, cn
  integer :: ln, st

  if(dtd < 0.0d0) then
     call get_environment_variable('T9_DTDUMP', cenv, ln, st)
     dtd = 0.25d0
     if(st == 0 .and. ln > 0) read(cenv,*) dtd
     !! restart: continue the numbering (dump n at t = n dtd), do not overwrite
     idump = nint(t/dtd)
     tnext = dble(idump)*dtd
  end if
  if(t < tnext*(1.0d0 - 1.0d-12)) return
  tnext = tnext + dtd
  write(cid, '(i5.5)') myid
  write(cn, '(i3.3)') idump
  idump = idump + 1

  !! RAMSES leaf cells of the finest level (uniform grid in this test)
  dxl = boxlen*0.5d0**nlevelmax
  ncell = 8*numbl(myid,nlevelmax)
  allocate(ijk(1:3,1:ncell), val(1:5,1:ncell))
  n = 0
  igrid = headl(myid,nlevelmax)
  do jgrid=1, numbl(myid,nlevelmax)
     do ind=1, 8
        iz = (ind-1)/4; iy = (ind-1-4*iz)/2; ix = ind-1-2*iy-4*iz
        ic = ncoarse + (ind-1)*ngridmax + igrid
        xc = (xg(igrid,1:3) + (dble((/ix,iy,iz/)) - 0.5d0)*0.5d0**nlevelmax)*boxlen   ! nx = 1
        n = n + 1
        ijk(:,n) = int(xc/dxl) + 1
        rho = uold(ic,1)
        v = uold(ic,2:4)/rho
        val(1,n) = real(rho, 4)
        val(2:4,n) = real(v, 4)
        val(5,n) = real((gamma - 1.0d0)*(uold(ic,5) - 0.5d0*rho*sum(v**2)), 4)
     end do
     igrid = next(igrid)
  end do
  open(newunit=ilun, file='t9_ramses_'//trim(cn)//'_'//trim(cid)//'.bin', access='stream', status='replace', action='write')
  write(ilun) int(n,4), int(nlevelmax,4), t, boxlen, gamma
  write(ilun) ijk(:,1:n), val(:,1:n)
  close(ilun)
  deallocate(ijk, val)

  !! SUB2 grids
  if(sub2_on) then
     open(newunit=ilun, file='t9_sub2_'//trim(cn)//'_'//trim(cid)//'.bin', access='stream', status='replace', action='write')
     write(ilun) int(sub2_info%indend,4), int(sub2_nn,4), t, sub2_info%boxlen
     allocate(sv(1:sub2_nn,1:sub2_nn,1:sub2_nn,1:5))
     do ig=1, sub2_info%indend
        do k=1, sub2_nn
           do j=1, sub2_nn
              do i=1, sub2_nn
                 key = sub2_keynto1(i, j, k)
                 rho = sub2_array(ig)%hydro(key,1)
                 v = sub2_array(ig)%hydro(key,2:4)/rho
                 sv(i,j,k,1) = real(rho,4)
                 sv(i,j,k,2:4) = real(v,4)
                 sv(i,j,k,5) = real((gamma - 1.0d0)*(sub2_array(ig)%hydro(key,5) - 0.5d0*rho*sum(v**2)), 4)
              end do
           end do
        end do
        write(ilun) int(sub2_array(ig)%sink_id,4), sub2_sinkarray(sub2_array(ig)%sink_ind)%sink_pos, sv
     end do
     deallocate(sv)
     close(ilun)
  end if
end subroutine t9_dump
!!-----
!! TEST ONLY (test9_ramses): diagnostics of the self-regulation runs (any AMR layout)
!!   t9_cool_pre / t9_cool_post (amr_step, around cooling_fine of every level): the
!!     energy each cell lost in the cooling of its last step, per volume and time
!!     (t9_crate; negative where the polytropic floor heats).
!!   t9_reg (levelmin, every T9_DTREG in code time, env, default every coarse step),
!!     rank 1 writes t9_reg.txt: t, and for every radius r_k of t9_rreg (&T9_PARAMS,
!!     code units; &T9_REG_PARAMS t9_rreg(1:10), t9_tcold), from the first sink, else the box centre:
!!       M_gas(<r_k), M_cold(<r_k) (T/mu < t9_tcold K), L_cool(<r_k) (RAMSES leaf cells
!!       outside the grid boxes + cooling of the SUB2 grids in this interval), and the
!!       mass inflow rate through r_k, -sum rho v_r dV/(2 dr) over r_k +- dr, dr = r_k/10
!!     (code units; header with the unit scales).
!!   t9_leaf (with t9_reg, every T9_DTLEAF in code time, env, default 0 = off): every
!!     leaf cell of every level, t9_leaf_<NNN>_<myid>.bin: int32 n, float64 t, boxlen,
!!     gamma, scale_l, scale_d, scale_t; then per cell float32 x, y, z, dx, rho, vx, vy,
!!     vz, P, cooling rate (t9_crate), covered by a SUB2 box (0/1).
!!-----
module t9_regmod
  use amr_parameters, only: dp
  implicit none
  real(dp), dimension(:), allocatable :: t9_crate, t9_epre
  real(dp) :: t9_coolsub = 0.0d0                    !! SUB2 cool_e of this rank at the last t9_reg
end module t9_regmod

subroutine t9_cool_pre(ilevel)
  use amr_commons
  use hydro_commons
  use t9_regmod
  implicit none
  integer, intent(in) :: ilevel
  integer :: jgrid, igrid, ind, ic
  if(.not. allocated(t9_crate)) then
     allocate(t9_crate(1:ncoarse+twotondim*ngridmax), t9_epre(1:ncoarse+twotondim*ngridmax))
     t9_crate = 0.0d0
  end if
  igrid = headl(myid,ilevel)
  do jgrid=1, numbl(myid,ilevel)
     do ind=1, twotondim
        ic = ncoarse + (ind-1)*ngridmax + igrid
        t9_epre(ic) = uold(ic,ndim+2)
     end do
     igrid = next(igrid)
  end do
end subroutine t9_cool_pre

subroutine t9_cool_post(ilevel)
  use amr_commons
  use hydro_commons
  use t9_regmod
  implicit none
  integer, intent(in) :: ilevel
  integer :: jgrid, igrid, ind, ic
  if(dtnew(ilevel) <= 0.0d0) return
  igrid = headl(myid,ilevel)
  do jgrid=1, numbl(myid,ilevel)
     do ind=1, twotondim
        ic = ncoarse + (ind-1)*ngridmax + igrid
        t9_crate(ic) = (t9_epre(ic) - uold(ic,ndim+2))/dtnew(ilevel)
     end do
     igrid = next(igrid)
  end do
end subroutine t9_cool_post

subroutine t9_reg()
  use amr_commons
  use hydro_commons
  use pm_commons, only: nsink, xsink
  use sub2_commons, only: sub2_on, sub2_array, sub2_info
  use t9_regmod
#ifndef WITHOUTMPI
  use mpi_mod
#endif
  implicit none
  integer, parameter :: nrmax = 10
  real(dp), save :: tnext = 0.0d0, dtr = -1.0d0, tnextl = 0.0d0, dtl = -1.0d0, tlast = -1.0d0
  real(dp), save :: t9_tcold = 5.0d4
  real(dp), dimension(1:nrmax), save :: t9_rreg = -1.0d0
  integer, save :: nr = 0, ileaf = 0
  logical, save :: first = .true.
  namelist/t9_reg_params/t9_rreg, t9_tcold
  integer :: ilevel, jgrid, igrid, ind, ic, ix, iy, iz, k, ilun, ierr, n, ncell, ig, ln, st
  real(dp) :: scale_l, scale_t, scale_d, scale_v, scale_nH, scale_T2
  real(dp) :: dxl, vol, rho, r, vr, t2, dt, csub, drk
  real(dp), dimension(1:3) :: xc, xcen, v, dr
  real(dp), dimension(1:4*nrmax) :: buf, bufa
  real(4), dimension(:,:), allocatable :: val
  logical :: lleaf, cov
  logical, external :: sub2_covered
  character(len=16) :: cenv
  character(len=8) :: cid, cn
#ifndef WITHOUTMPI
  integer :: info
#endif

  if(first) then
     first = .false.
     open(newunit=ilun, file=trim(namelist_file), status='old', action='read', iostat=ierr)
     if(ierr == 0) then
        read(ilun, nml=t9_reg_params, iostat=ierr)
        close(ilun)
     end if
     nr = count(t9_rreg > 0.0d0)
     call get_environment_variable('T9_DTREG', cenv, ln, st)
     dtr = 0.0d0
     if(st == 0 .and. ln > 0) read(cenv,*) dtr
     call get_environment_variable('T9_DTLEAF', cenv, ln, st)
     dtl = 0.0d0
     if(st == 0 .and. ln > 0) read(cenv,*) dtl
     !! restart: continue the numbering of the leaf dumps (n at t = n dtl)
     if(dtl > 0.0d0) then
        ileaf = nint(t/dtl)
        tnextl = dble(ileaf)*dtl
     end if
  end if
  if(.not. allocated(t9_crate)) then
     allocate(t9_crate(1:ncoarse+twotondim*ngridmax), t9_epre(1:ncoarse+twotondim*ngridmax))
     t9_crate = 0.0d0
  end if
  lleaf = dtl > 0.0d0 .and. t >= tnextl*(1.0d0 - 1.0d-12)
  if(t < tnext*(1.0d0 - 1.0d-12) .and. .not. lleaf) return
  if(t >= tnext*(1.0d0 - 1.0d-12)) tnext = t + dtr
  call units(scale_l, scale_t, scale_d, scale_v, scale_nH, scale_T2)

  xcen = 0.5d0*boxlen
  if(nsink > 0) xcen = xsink(1,1:3)

  !! SUB2 grids: energy removed by their cooling since the last call
  csub = 0.0d0
  if(sub2_on) then
     do ig=1, sub2_info%indend
        csub = csub + sub2_array(ig)%cool_e
     end do
  end if
  dt = t - tlast
  buf = 0.0d0
  if(tlast >= 0.0d0 .and. dt > 0.0d0) buf(2*nrmax+1:2*nrmax+nr) = (csub - t9_coolsub)/dt
  t9_coolsub = csub
  tlast = t

  ncell = 0
  if(lleaf) then
     do ilevel=levelmin, nlevelmax
        ncell = ncell + twotondim*numbl(myid,ilevel)
     end do
     allocate(val(1:11,1:max(ncell,1)))
  end if
  n = 0
  do ilevel=levelmin, nlevelmax
     dxl = boxlen*0.5d0**ilevel
     vol = dxl**3
     igrid = headl(myid,ilevel)
     do jgrid=1, numbl(myid,ilevel)
        do ind=1, twotondim
           ic = ncoarse + (ind-1)*ngridmax + igrid
           if(son(ic) /= 0) cycle
           iz = (ind-1)/4; iy = (ind-1-4*iz)/2; ix = ind-1-2*iy-4*iz
           xc = (xg(igrid,1:3) + (dble((/ix,iy,iz/)) - 0.5d0)*0.5d0**ilevel)*boxlen   ! nx = 1
           rho = uold(ic,1)
           v = uold(ic,2:4)/rho
           t2 = (gamma - 1.0d0)*(uold(ic,5) - 0.5d0*rho*sum(v**2))/rho*scale_T2
           dr = xc - xcen
           dr = dr - boxlen*anint(dr/boxlen)
           r = sqrt(sum(dr**2))
           vr = 0.0d0
           if(r > 0.0d0) vr = sum(v*dr)/r
           cov = .false.
           if(sub2_on) cov = sub2_covered(xc, dxl)
           do k=1, nr
              if(r < t9_rreg(k)) then
                 buf(k) = buf(k) + rho*vol
                 if(t2 < t9_tcold) buf(nrmax+k) = buf(nrmax+k) + rho*vol
                 if(.not. cov) buf(2*nrmax+k) = buf(2*nrmax+k) + t9_crate(ic)*vol
              end if
              drk = 0.1d0*t9_rreg(k)
              if(abs(r - t9_rreg(k)) < drk) buf(3*nrmax+k) = buf(3*nrmax+k) - rho*vr*vol/(2.0d0*drk)
           end do
           if(lleaf) then
              n = n + 1
              val(1:3,n) = real(xc, 4)
              val(4,n) = real(dxl, 4)
              val(5,n) = real(rho, 4)
              val(6:8,n) = real(v, 4)
              val(9,n) = real(t2*rho/scale_T2, 4)
              val(10,n) = real(t9_crate(ic), 4)
              val(11,n) = merge(1.0, 0.0, cov)
           end if
        end do
        igrid = next(igrid)
     end do
  end do
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(buf, bufa, 4*nrmax, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
  buf = bufa
#endif
  if(myid == 1 .and. nr > 0) then
     open(newunit=ilun, file='t9_reg.txt', status='unknown', position='append', action='write')
     if(t9_regmod_new()) then
        write(ilun,'(a,3es14.6,a,es12.4)') '# scale_l scale_d scale_t [cgs] =', scale_l, scale_d, scale_t, &
             & '   T/mu cold <', t9_tcold
        write(ilun,'(a,10es12.4)') '# r_k (code) =', t9_rreg(1:nr)
        write(ilun,'(a)') '# t  M_gas(<r_k) x nr  M_cold(<r_k) x nr  L_cool(<r_k) x nr  Mdot_in(r_k) x nr  (code units)'
     end if
     write(ilun,'(es20.12,40es14.6)') t, buf(1:nr), buf(nrmax+1:nrmax+nr), buf(2*nrmax+1:2*nrmax+nr), &
          & buf(3*nrmax+1:3*nrmax+nr)
     close(ilun)
  end if

  if(lleaf) then
     tnextl = t + dtl
     write(cid, '(i5.5)') myid
     write(cn, '(i3.3)') ileaf
     ileaf = ileaf + 1
     open(newunit=ilun, file='t9_leaf_'//trim(cn)//'_'//trim(cid)//'.bin', access='stream', status='replace', &
          & action='write')
     write(ilun) int(n,4), t, boxlen, gamma, scale_l, scale_d, scale_t
     write(ilun) val(:,1:n)
     close(ilun)
     deallocate(val)
  end if

contains
  logical function t9_regmod_new()
    logical, save :: done = .false.
    t9_regmod_new = .not. done
    done = .true.
  end function t9_regmod_new
end subroutine t9_reg
!!-----
!! TEST ONLY (test9_ramses): mass other than the gas in the grid boxes (sub2_get_pdens)
!!   t9_pdentest (amr_step, after rho_fine at nlevelmax): env T9_PDENTEST = rho_p adds
!!     rho_p to the RAMSES Poisson source of the host cell of every sink (as a uniform
!!     particle mass there; RAMSES and SUB2 both see it)
!!   t9_pden (t9_diag): t9_pden_<myid>.txt per grid and fine step: t, sink id, particle
!!     mass in the 8 cells the box overlaps (sum sub2_pden V), cloud mass removed (sum
!!     sub2_pcld V), the same in the host cell (b = 1), grid phi at the centre key and
!!     the mean over the ghost keys of the six faces
!!-----
subroutine t9_pdentest()
  use amr_commons
  use pm_commons, only: nsink, xsink
  use poisson_commons, only: rho
  implicit none
  real(dp), save :: rp = -1.0d0
  integer :: k, ln, st
  integer, dimension(1:nvector) :: ci, cl
  real(dp), dimension(1:nvector,1:3) :: xp
  character(len=32) :: cenv
  if(rp < 0.0d0) then
     rp = 0.0d0
     call get_environment_variable('T9_PDENTEST', cenv, ln, st)
     if(st == 0 .and. ln > 0) read(cenv,*) rp
  end if
  if(rp <= 0.0d0 .or. .not. allocated(rho)) return
  do k=1, nsink
     xp = 0.0d0
     xp(1,1:3) = xsink(k,1:3)
     call get_cell_index(ci, cl, xp, nlevelmax, 1)
     if(cpu_map(ci(1)) == myid .and. cl(1) == nlevelmax) rho(ci(1)) = rho(ci(1)) + rp
  end do
end subroutine t9_pdentest

subroutine t9_pden(ilevel)
  use amr_commons
  use sub2_commons
  implicit none
  integer, intent(in) :: ilevel
  integer :: ig, j, ilun, key, n, nf
  real(dp) :: v, pc, pf
  character(len=8) :: cid
  logical :: ex
  if(.not. allocated(sub2_pden)) return
  write(cid, '(i5.5)') myid
  inquire(file='t9_pden_'//trim(cid)//'.txt', exist=ex)
  if(ex) then
     open(newunit=ilun, file='t9_pden_'//trim(cid)//'.txt', status='old', position='append', action='write')
  else
     open(newunit=ilun, file='t9_pden_'//trim(cid)//'.txt', status='new', action='write')
     write(ilun,'(a)') '# t sink_id  M_part(8 cells) M_cloud(8 cells)  M_part(host) M_cloud(host)  phi(centre) phi(ghost faces)'
  end if
  v = sub2_info%boxlen**3
  do ig=1, sub2_info%indend
     j = sub2_array(ig)%sink_ind
     key = sub2_keynto1(sub2_nn/2, sub2_nn/2, sub2_nn/2)
     pc = sub2_array(ig)%phi(key)
     pf = 0.0d0; nf = 0
     do n=1, sub2_nghost
        key = sub2_ghostkey(n)
        if(count((/sub2_key1tox(key) < 1 .or. sub2_key1tox(key) > sub2_nn, &
             &     sub2_key1toy(key) < 1 .or. sub2_key1toy(key) > sub2_nn, &
             &     sub2_key1toz(key) < 1 .or. sub2_key1toz(key) > sub2_nn/)) /= 1) cycle
        pf = pf + sub2_array(ig)%phi(key); nf = nf + 1
     end do
     if(nf > 0) pf = pf/dble(nf)
     write(ilun,'(es22.14,i6,6es16.8)') t - dtnew(ilevel), sub2_array(ig)%sink_id, sum(sub2_pden(:,j))*v, &
          & sum(sub2_pcld(:,j))*v, sub2_pden(1,j)*v, sub2_pcld(1,j)*v, pc, pf
  end do
  close(ilun)
  call t9_rhocheck()
end subroutine t9_pden
!! TEST ONLY: RAMSES Poisson source minus gas on the finest level (rank 1 writes
!! t9_rhochk.txt): t, sum (rho - rho_gas) V over all cells, over r > 200 pc from the
!! first sink, max |rho - rho_gas|/rho_gas for r > 200 pc, sink mass
subroutine t9_rhocheck()
  use amr_commons
  use hydro_commons
  use pm_commons, only: nsink, xsink, msink
  use poisson_commons, only: rho
#ifndef WITHOUTMPI
  use mpi_mod
#endif
  implicit none
  integer :: jgrid, igrid, ind, ic, ix, iy, iz, ilun, info
  real(dp) :: vol, d, r, s1, s2, mx, dxl
  real(dp), dimension(1:3) :: xc
  real(dp), dimension(1:3) :: b, ba
  if(.not. allocated(rho) .or. nsink == 0) return
  dxl = boxlen*0.5d0**nlevelmax; vol = dxl**3
  s1 = 0; s2 = 0; mx = 0
  igrid = headl(myid,nlevelmax)
  do jgrid=1, numbl(myid,nlevelmax)
     do ind=1, twotondim
        ic = ncoarse + (ind-1)*ngridmax + igrid
        iz = (ind-1)/4; iy = (ind-1-4*iz)/2; ix = ind-1-2*iy-4*iz
        xc = (xg(igrid,1:3) + (dble((/ix,iy,iz/)) - 0.5d0)*0.5d0**nlevelmax)*boxlen
        r = sqrt(sum((xc - xsink(1,1:3))**2))
        d = rho(ic) - uold(ic,1)
        s1 = s1 + d*vol
        if(r > 200.0d0/16000.0d0*boxlen) then
           s2 = s2 + d*vol
           mx = max(mx, abs(d)/uold(ic,1))
        end if
     end do
     igrid = next(igrid)
  end do
  b = (/s1, s2, 0.0d0/)
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(b, ba, 3, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
  b = ba
  call MPI_ALLREDUCE(mx, d, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, info)
  mx = d
#endif
  if(myid == 1) then
     open(newunit=ilun, file='t9_rhochk.txt', status='unknown', position='append', action='write')
     write(ilun,'(5es16.8)') t, b(1), b(2), mx, msink(1)
     close(ilun)
  end if
end subroutine t9_rhocheck
!!-----
!! TEST ONLY (test9_ramses): inflow boundary of the SUB2 grid (Galilean test), after sub2_fine,
!!   every rank writes t9_bnd_<rank>.txt, one line per grid and fine step, over the ghosts of
!!   the x-min face (the upstream face of the Galilean test):
!!   t, dt, sink id, <rho> of the undepleted ghosts (ghyd0), <gscl> (depletion factor of the last
!!   sub-step), inflow mass in the sink frame (-sum bflux), inflow mass in the lab frame
!!   (-sum (bflux + gvn bstate), what the depletion counts), and the same for the x-max face.
!!-----
subroutine t9_bnd(dtf)
  use amr_parameters, only: dp
  use amr_commons, only: t, myid
  use sub2_commons
  implicit none
  real(dp), intent(in) :: dtf
  integer :: ig, n, key, ix, iy, iz, ilun, s
  real(dp), dimension(1:2) :: nr, rho0, scl, msf, mlab
  character(len=8) :: cid
  logical :: ex, dep
  if(.not. sub2_on) return
  write(cid, '(i5.5)') myid
  inquire(file='t9_bnd_'//trim(cid)//'.txt', exist=ex)
  if(ex) then
     open(newunit=ilun, file='t9_bnd_'//trim(cid)//'.txt', status='old', position='append', action='write')
  else
     open(newunit=ilun, file='t9_bnd_'//trim(cid)//'.txt', status='new', action='write')
     write(ilun,'(a)') '# t dt sink_id  [x-min: <rho_ghost0> <gscl> m_in(sink frame) m_in(lab)]  [x-max: same]'
  end if
  do ig=1, sub2_info%indend
     associate(g => sub2_array(ig))
     dep = allocated(g%gdon)
     nr = 0; rho0 = 0; scl = 0; msf = 0; mlab = 0
     do n=1, sub2_nghost
        key = sub2_ghostkey(n)
        ix = sub2_key1tox(key); iy = sub2_key1toy(key); iz = sub2_key1toz(key)
        if(iy < 1 .or. iy > sub2_nn .or. iz < 1 .or. iz > sub2_nn) cycle
        if(ix == 0) then
           s = 1
        else if(ix == sub2_nn + 1) then
           s = 2
        else
           cycle
        end if
        nr(s) = nr(s) + 1
        rho0(s) = rho0(s) + g%hydro(key,1)
        if(dep) then
           rho0(s) = rho0(s) - g%hydro(key,1) + g%ghyd0(n,1)
           scl(s) = scl(s) + g%gscl(n)
           mlab(s) = mlab(s) - (g%bflux(n,1) + g%gvn(n)*g%bstate(n,1))
        else
           scl(s) = scl(s) + 1.0d0
        end if
        msf(s) = msf(s) - g%bflux(n,1)
     end do
     write(ilun,'(2es14.6,i6,8es14.6)') t, dtf, g%sink_id, &
          (rho0(s)/max(nr(s),1.0d0), scl(s)/max(nr(s),1.0d0), msf(s), mlab(s), s=1,2)
     end associate
  end do
  close(ilun)
end subroutine t9_bnd
