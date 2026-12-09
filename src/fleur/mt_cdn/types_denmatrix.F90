!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------

module m_types_denmatrix
   use m_judft
   use m_types_mpi
   use m_types_radfun
   use m_constants
   use m_types_atoms
   use m_intgr, only: intgr3
   use m_types_sphhar
   use m_types_sym
   use m_types_abc
   use m_gaunt
   use m_matmul_dgemm, only: blas_matmul
#ifdef CPP_MPI
   use mpi
#endif
   use m_types_input
   use m_types_cdnval
   use m_types_noco
   use m_gradYlm, only: Derivative
   use m_ylm, only: ylm4
   implicit none
   private
   public :: mpi_collect, init, l_like_charge, hff_contact, hff_dipolar, rhonmt, to_full_density, t_denmatrix

   ! Valence s contact hyperfine field: Breit integral over large and small component (.true.)
   ! or Bluegel's Thomson-sphere average of the large component (.false.).
   logical, parameter :: l_hffContactBreit = .true.
   type:: t_denmatrix
      integer, private:: itype = 0
      logical         :: l_triang = .false.
      complex, allocatable  :: mat(:, :, :, :, :) !!radial function (index1,index2,l1,l2,lh)
   contains
      procedure, pass :: init
      procedure, pass :: rhonmt
      procedure, pass :: l_like_charge
      procedure, pass :: hff_contact
      procedure, pass :: hff_dipolar
      procedure, pass :: to_full_density
      procedure, pass :: to_kinetic_energy_density
      procedure, pass  :: mpi_collect
   end type

contains

   subroutine mpi_collect(this,fmpi)
      implicit none
      class(t_denmatrix), intent(inout):: this
      type(t_mpi), intent(in):: fmpi
#ifdef CPP_MPI
      integer:: ierr
      CALL MPI_ALLREDUCE(MPI_IN_PLACE, this%mat, size(this%mat), MPI_DOUBLE_COMPLEX, MPI_SUM, fmpi%mpi_comm, ierr)
      if (ierr /= MPI_SUCCESS) call judft_error("MPI_ALLREDUCE in mpi_collect failed", calledby="mpi_collect")
#endif
   end subroutine
   subroutine init(this, itype, atoms, input, sphhar)
      implicit none
      class(t_denmatrix), intent(inout):: this
      integer, intent(in):: itype
      type(t_atoms), intent(in):: atoms
      type(t_input), intent(in):: input
      type(t_sphhar), intent(in):: sphhar

      type(t_radfun):: radfun
      integer:: max_rad_funct

      this%itype = itype

      call radfun%init(atoms, input, itype)
      max_rad_funct = maxval(radfun%n_r)
      if (allocated(this%mat)) deallocate (this%mat)
      Allocate (this%mat(max_rad_funct, max_rad_funct, 0:atoms%lmaxd, 0:atoms%lmaxd, 0:sphhar%nlhd))
      this%mat = 0.0
   end subroutine

   function l_like_charge(this, radfun, ispin, lmax) result(qmtl)
      implicit none
      class(t_denmatrix), intent(in)   :: this
      type(t_radfun), intent(in)       :: radfun
      integer, intent(in)              :: ispin, lmax
      real :: qmtl(0:lmax)

      integer:: l, i, j
      qmtl = 0.0
      !l-decomposed density
      do l = 0, lmax
         DO i = 1, radfun%n_r(l)
            DO j = 1, radfun%n_r(l)
               qmtl(l) = qmtl(l) + real(this%mat(i, j, l, l, 0))*radfun%integral(i, j, l, ispin, ispin)*sfp_const
            end do
         END DO
      END DO
   end function

   function hff_contact(this, radfun, atoms, itype, ispin) result(contribs)
      implicit none
      class(t_denmatrix), intent(in)  :: this
      type(t_radfun),     intent(in)  :: radfun
      type(t_atoms),      intent(in)  :: atoms
      integer,            intent(in)  :: itype, ispin
      real                            :: contribs(-1:3)

      integer :: l, i, j, lmax
      real    :: radThomson, contactInt
      real    :: integrand(atoms%jmtd)

      contribs = 0.0
      lmax = min(3, atoms%lmax(itype))
      radThomson = atoms%zatom(itype) / c_light(1.0)**2

      do l = 0, lmax
         do i = 1, radfun%n_r(l)
            do j = 1, radfun%n_r(l)
               if (l == 0 .and. l_hffContactBreit) then
                  ! Breit integral: for l=0 the scalar-relativistic equation is the Dirac equation with
                  ! kappa=-1. Same scale as the Thomson form, since int g f dr = -1/(4c) int g^2 d(1/M)/dr dr.
                  integrand(1:atoms%jri(itype)) = -c_light(1.0) / pi_const * 0.5 &
                                                * (radfun%R(1:atoms%jri(itype), 1, i, l, ispin) &
                                                   * radfun%R(1:atoms%jri(itype), 2, j, l, ispin) &
                                                   + radfun%R(1:atoms%jri(itype), 2, i, l, ispin) &
                                                   * radfun%R(1:atoms%jri(itype), 1, j, l, ispin)) &
                                                / atoms%rmsh(1:atoms%jri(itype), itype)**2
               else
                  ! Thomson-smeared integrand: large component only, per-atom
                  integrand(1:atoms%jri(itype)) = radfun%R(1:atoms%jri(itype), 1, i, l, ispin) &
                                                * radfun%R(1:atoms%jri(itype), 1, j, l, ispin) &
                                                * 0.5 * radThomson &
                                                / (4.0 * pi_const * atoms%rmsh(1:atoms%jri(itype), itype)**2 &
                                                   * (atoms%rmsh(1:atoms%jri(itype), itype) + 0.5*radThomson)**2)
               end if
               call intgr3(integrand(1:atoms%jri(itype)), atoms%rmsh(1:atoms%jri(itype), itype), &
                           atoms%dx(itype), atoms%jri(itype), contactInt)
               contactInt = real(this%mat(i, j, l, l, 0)) * contactInt / atoms%neq(itype)
               contribs(l) = contribs(l) + contactInt
               contribs(-1) = contribs(-1) + contactInt
            end do
         end do
      end do
   end function hff_contact

   function hff_dipolar(this, radfun, atoms, sphhar, sym, itype, ispin, spinAxis) result(contribs)
      !! Compute the spin-dipolar hyperfine field contribution for atom type itype
      !! and spin channel ispin from the density matrix.
      !! Returns contribs(-1:3) where -1 = total (all l), 0..3 = s,p,d,f channel.
      !! The stored quantity is <(3(r^.n^)^2-1)/r^3>_ispin, n^ = spinAxis (global
      !! Cartesian frame).  With 3(r^.n^)^2-1 = (8pi/5) sum_m Y_2m(r^) Y_2m^*(n^),
      !! each l=2 lattice harmonic K_lh contributes with weight (8pi/5) K_lh(n^).
      !! Returns zero if no l=2 lattice harmonic exists (e.g. cubic symmetry).
      !! Both large and small radial components enter the 1/r^3 matrix element.
      implicit none
      class(t_denmatrix), intent(in)  :: this
      type(t_radfun),     intent(in)  :: radfun
      type(t_atoms),      intent(in)  :: atoms
      type(t_sphhar),     intent(in)  :: sphhar
      type(t_sym),        intent(in)  :: sym
      integer,            intent(in)  :: itype, ispin
      real,               intent(in)  :: spinAxis(3)
      real                            :: contribs(-1:3)

      integer :: l, lp, i, j, lh, jmem, lmax, ns, jri
      real    :: wlh(0:sphhar%nlhd), invR3Int, contrib_ij
      real    :: integrand(atoms%jmtd)
      complex :: ylm(9), klh

      contribs = 0.0
      ns = sym%ntypsy(atoms%firstAtom(itype))
      jri = atoms%jri(itype)
      lmax = min(3, atoms%lmax(itype))

      ! Weight of each l=2 lattice harmonic: (8pi/5) K_lh(n^)
      call ylm4(2, spinAxis, ylm)
      wlh = 0.0
      do lh = 0, sphhar%nlh(ns)
         if (sphhar%llh(lh, ns) /= 2) cycle
         klh = 0.0
         do jmem = 1, sphhar%nmem(lh, ns)
            klh = klh + sphhar%clnu(jmem, lh, ns) * ylm(7 + sphhar%mlh(jmem, lh, ns))
         end do
         wlh(lh) = 8.0 * pi_const / 5.0 * real(klh)
      end do
      if (all(abs(wlh) < 1.0e-14)) return   ! no l=2 lattice harmonic (e.g. cubic)

      do lh = 0, sphhar%nlh(ns)
         if (abs(wlh(lh)) < 1.0e-14) cycle
         do l = 0, lmax
            do lp = 0, l   ! lower triangular; off-diagonal mat entries doubled by rhonmt
               do i = 1, radfun%n_r(l)
                  do j = 1, radfun%n_r(lp)
                     integrand(1:jri) = &
                        (radfun%R(1:jri, 1, i, l, ispin) * radfun%R(1:jri, 1, j, lp, ispin) &
                       + radfun%R(1:jri, 2, i, l, ispin) * radfun%R(1:jri, 2, j, lp, ispin)) &
                       / atoms%rmsh(1:jri, itype)**3
                     call intgr3(integrand(1:jri), atoms%rmsh(1:jri, itype), &
                                 atoms%dx(itype), jri, invR3Int)
                     contrib_ij = wlh(lh) * real(this%mat(i, j, l, lp, lh)) &
                                * invR3Int / atoms%neq(itype)
                     contribs(-1) = contribs(-1) + contrib_ij
                     if (l == lp) contribs(l) = contribs(l) + contrib_ij
                  end do
               end do
            end do
         end do
      end do
   end function hff_dipolar

   subroutine rhonmt(this, atoms, sphhar, we, ne, itype, sym, l_less_effort,abc, abcpr, abc1, we1, bqpt, abc1m)
    !! Subroutine to construct all non-spherical MT density coefficients (for a
    !! density perturbation) without LOs in one routine. The spin input dictates,
    !! which element is gonna be built.
    !! The coefficients are of the form:
    !! $$\begin{aligned}
    !! d_{l',l,L,\lambda',\lambda}^{\sigma_{\alpha}',\sigma_{\alpha},\alpha} &= \sum_{\nu\boldsymbol{k}}\sum_{m\mu(L)}\\
    !! &*  c_{L,\mu}^{*}G_{l,l''(L),l'}^{m,m''(\mu),m-m''(\mu)}A_{l',m-m''(\mu),\lambda'}^{\sigma_{\alpha}',\nu\boldsymbol{k}*}\\
    !! &* (2\tilde{f}_{\nu\boldsymbol{k}}A_{l,m,\lambda}^{\sigma_{\alpha},\nu\boldsymbol{k}\boldsymbol{q},j,\beta~(1)}+\tilde{f}_{\nu\boldsymbol{k}\boldsymbol{q}}^{j,\beta~(1)}A_{l,m,\lambda}^{\sigma_{\alpha},\nu\boldsymbol{k}})
    !! \end{aligned}$$
    !! The k-point loop is performed outside this routine. In contrast to older
    !! routines, the arrays uunmt etc. and uunmt21 etc. are merged into one
    !! spin and u-order dependent array.
    !!
    !! \(G_{l,l'',l'}^{m,m'',m'}\): Gaunt coefficient
    !!
    !! \(\sigma_{\alpha}(')\): local spin indices \(\rightarrow\) ilSpinPr, ilSpin
    !!
    !! \(\lambda(')\): order of the radial basis function (0: u, 1: d)
    !!
    !! \(L\): Lattice harmonic index
    !!
    !! \(\mu(L)\): Lattice harmonic member index
    !!
    !! \(c_{L,\mu}\): Lattice harmonic coefficients
    !!
    !! \(\nu\boldsymbol{k}\): State index (k-point and number of state)
    !!
    !! \(\boldsymbol{q},j,\beta\): Perturbation index; q-point, direction and atom
    !!
    !! \(\tilde{f}_{\nu\boldsymbol{k}}\): (Smeared) occupation number [perturbed for \(\tilde{f}^{(1)}\)]
    !!
    !! \(A\): Summed matching coefficients and eigenvectors [perturbed for \(A^{(1)}\)]
      implicit none
      class(t_denmatrix)         :: this
      type(t_sym), intent(IN)    :: sym
      type(t_sphhar), intent(IN)    :: sphhar
      type(t_atoms), intent(IN)    :: atoms

      integer, intent(IN)    :: ne, itype
      logical, intent(IN)    :: l_less_effort
      real, intent(IN)    :: we(ne)    !! \(\tilde{f}_{\nu\boldsymbol{k}}\)
      !real, intent(IN)    :: we1(ne)   !! \(\tilde{f}_{\nu\boldsymbol{k}\boldsymbol{q}}^{j,\beta~(1)}\)
      !logical, intent(IN)    :: l_dfpt

      type(t_abc), intent(IN)    :: abc  !! \(A_{l,m,\lambda}^{\sigma_{\alpha},\nu\boldsymbol{k}}\)
      type(t_abc), intent(IN)    :: abcpr !! \(A_{l,m,\lambda}^{\sigma_{\alpha}',\nu\boldsymbol{k}}\)
      type(t_abc), optional, intent(IN) :: abc1 !! \(A_{l,m,\lambda}^{\sigma_{\alpha}',\nu\boldsymbol{k}\boldsymbol{q},j,\beta~(1)}\)

      type(t_abc), optional, intent(IN) :: abc1m !! \(A_{l,m,\lambda}^{\sigma_{\alpha},\nu\boldsymbol{k}\boldsymbol{-q},j,\beta~(1)}\)
      real, optional , intent(in)   :: bqpt(3)
      real, optional, intent(in)    :: we1(ne)   !! \(\tilde{f}_{\nu\boldsymbol{k}\boldsymbol{q}}^{j,\beta~(1)}\)

      complex :: coef, cil, cmv, beta
      integer :: jmem, l, lh, lm, lmp, lp, lv, m, mp, mv, ns, nt, lphi, lplow, icoef, jcoef, i, nlm, ncf, nd, irow, icol
      logical :: l_minusq, l_gamma, l_dfpt
      complex, allocatable :: dm(:, :), dmm(:, :), wa(:, :), ca(:, :)

      call timestart("rhonmt")
      l_gamma = .false.
      l_dfpt = present(bqpt)
      l_minusq = present(abc1m)
      if (l_dfpt) l_gamma = (norm2(bqpt)<=1e-8)
      this%l_triang = l_less_effort
      ns = sym%ntypsy(atoms%firstAtom(itype))

      ! Band sums for all pairs (lm',j),(lm,i), summed over the equivalent atoms:
      ! dm = ca^H * wa, with ca(nu,(lm',j)) the bra and wa(nu,(lm,i)) the weighted ket
      ! coefficients. In GPU builds the ZGEMMs run on the device.
      nlm = size(abc%cof, 2)
      ncf = size(abc%cof, 3)
      nd = nlm*ncf
      allocate (dm(nd, nd), wa(ne, nd), ca(ne, nd))
      if (l_minusq) allocate (dmm(nd, nd))
      !$acc data create(ca, wa) copyout(dm, dmm)
      do nt = 1, atoms%neq(itype)
         beta = merge(cmplx(0.0, 0.0), cmplx(1.0, 0.0), nt == 1)
         !$OMP PARALLEL DO DEFAULT(shared) PRIVATE(i, lm, icoef)
         do i = 1, nd
            lm = mod(i - 1, nlm)
            icoef = (i - 1)/nlm + 1
            ca(:, i) = abc%cof(:ne, lm, icoef, nt)
            if (l_dfpt) then
               wa(:, i) = merge(1.0, 2.0, l_minusq)*we(:)*abc1%cof(:ne, lm, icoef, nt)
               if (l_gamma) wa(:, i) = wa(:, i) + we1(:)*abcpr%cof(:ne, lm, icoef, nt)
            else
               wa(:, i) = we(:)*abcpr%cof(:ne, lm, icoef, nt)
            end if
         end do
         !$OMP END PARALLEL DO
         !$acc update device(ca, wa)
         call blas_matmul(nd, nd, ne, ca, wa, dm, beta=beta, op_a="C")
         if (l_minusq) then
            !$OMP PARALLEL DO DEFAULT(shared) PRIVATE(i, lm, icoef)
            do i = 1, nd
               lm = mod(i - 1, nlm)
               icoef = (i - 1)/nlm + 1
               ca(:, i) = abc1m%cof(:ne, lm, icoef, nt)
               wa(:, i) = we(:)*abcpr%cof(:ne, lm, icoef, nt)
            end do
            !$OMP END PARALLEL DO
            !$acc update device(ca, wa)
            call blas_matmul(nd, nd, ne, ca, wa, dmm, beta=beta, op_a="C")
         end if
      end do
      !$acc end data
      deallocate (wa, ca)

      ! gaunt1 sets up its tables on the first call, which must not happen inside the threads
      call gaunt_init(atoms%lmaxd)
      !$OMP PARALLEL DO DEFAULT(shared) SCHEDULE(dynamic) &
      !$OMP PRIVATE(lh, jmem, lv, mv, cmv, l, m, lm, mp, lphi, lplow, lp, cil, lmp, coef, icoef, jcoef, irow, icol)
      do lh = 0, sphhar%nlh(ns)
         do jmem = 1, sphhar%nmem(lh, ns)
            lv = sphhar%llh(lh, ns)
            mv = sphhar%mlh(jmem, lh, ns)
            cmv = conjg(sphhar%clnu(jmem, lh, ns))
            do l = 0, atoms%lmax(itype)
               m_loop: do m = -l, l
                  lm = l*(l + 1) + m
                  mp = m - mv
                  !maximum value of lp
                  lphi = l + lv
                  !---> check that lphi is smaller than the max l of the
                  !---> wavefunction expansion
                  lphi = min(lphi, atoms%lmax(itype))
                  !--->  make sure that l + l'' + lphi is even
                  lphi = lphi - mod(l + lv + lphi, 2)
                  if (this%l_triang) lphi = l - mod(lv, 2)
                  lplow = abs(l - lv)
                  lplow = max(lplow, abs(mp))
                  !---> make sure that l + l'' + lplow is even
                  lplow = lplow + mod(abs(lphi - lplow), 2)
                  if (lplow .gt. lphi) cycle m_loop
                  do lp = lplow, lphi, 2
                     cil = ImagUnit**(l - lp)
                     lmp = lp*(lp + 1) + mp
                     if (lmp > lm .and. this%l_triang) cycle m_loop
                     coef = cmv*cil*gaunt1(l, lv, lp, m, mv, mp, atoms%lmaxd)
                     if (.not. l_dfpt .and. lmp /= lm .and. this%l_triang) coef = 2.0*coef
                     do icoef = 1, ncf !radial functions/cofs (1=u, 2=\dot u, then LOs)
                        icol = lm + 1 + (icoef - 1)*nlm
                        do jcoef = 1, ncf
                           irow = lmp + 1 + (jcoef - 1)*nlm
                           this%mat(jcoef, icoef, l, lp, lh) = this%mat(jcoef, icoef, l, lp, lh) + coef*dm(irow, icol)
                           if (l_minusq) this%mat(jcoef, icoef, l, lp, lh) = this%mat(jcoef, icoef, l, lp, lh) &
                                                                           + coef*dmm(irow, icol)
                        end do
                     end do
                  end do!lp
               end do m_loop ! m
            end do ! jmem
         end do ! l
      end do ! lh
      !$OMP END PARALLEL DO
      call timestop("rhonmt")
   end subroutine rhonmt

   subroutine to_full_density(denmat, ispin, ispinpr, itype, input, sphhar, atoms, noco, sym, radfun, rho, rhoIm, moments, l_minusq)
      !! Current situation:
      !!
      !! This routine calculates density contributions
      !! $$\rho_{L}^{\sigma_{\alpha}',\sigma_{\alpha},\alpha}(r)=
      !! \sum_{l',l,\lambda',\lambda,s}d_{l',l,L,\lambda',\lambda}^{\sigma_{\alpha}',\sigma_{\alpha},\alpha}
      !! u_{l',\lambda',s}^{\sigma_{\alpha}',\alpha}(r)u_{l,\lambda,s}^{\sigma_{\alpha},\alpha}(r)$$
      !! \(s\) is the index for the big/small components yielded by the
      !! scalar-relativistic Schrödinger equation.


      implicit none
      CLASS(t_denmatrix), intent(IN)  :: denmat
      integer, intent(in)             :: itype, ispin, ispinpr
      type(t_input), intent(IN)      :: input
      type(t_sphhar), intent(IN)     :: sphhar
      type(t_atoms), intent(IN)      :: atoms
      type(t_sym), intent(IN)        :: sym
      type(t_noco), intent(IN)       :: noco
      type(t_radfun), intent(in)      :: radfun
      real, intent(inout)             :: rho(:, 0:, :, :)

      real, intent(inout), optional    :: rhoIm(:, 0:,:,:)
      type(t_moments), optional, intent(INOUT) :: moments
      logical, optional, intent(in)   :: l_minusq

      integer :: lh, l, lp, llp, j, i, ii, spin, isp
      complex :: cs
      integer, parameter:: lcf = 3
      logical :: l_dfpt, l_mq

      l_dfpt = present(rhoIm)
      l_mq = .false.
      if (present(l_minusq)) l_mq = l_minusq
      spin = merge(ispin, 3, ispin == ispinpr)
      ! explicit -q: block (2,1) is rho_12 (comp 3), block (1,2) is rho_21 (comp 4)
      isp = merge(3, 4, ispin == 2)
      if (spin == 3 .and. .not. noco%l_mperp) return !no local off-diagonal pert
      do lh = 0, sphhar%nlh(sym%ntypsy(atoms%firstAtom(itype)))
         do l = 0, atoms%lmax(itype)
            do lp = 0, merge(l, atoms%lmax(itype), denmat%l_triang)
               llp = (l*(l + 1))/2 + lp

               !if (lh > 0 .and. atoms%l_outputCFpot(itype) .and. atoms%l_outputCFremove4f(itype) &
               !    .and. (l == lcf .and. lp == lcf)) cycle !Exclude non-spherical contributions for CF
               !$OMP SIMD PRIVATE(j,cs,i, ii)
               do j = 1, atoms%jri(itype)
                  cs = 0.0
                  do i = 1, radfun%n_r(l) !Loop over radial functions
                     do ii = 1, radfun%n_r(lp)
                        cs = cs + denmat%mat(ii, i, l, lp, lh) &   !density matrix
                             *(radfun%R( j, 1,i, l, ispinpr)*radfun%R( j, 1, ii,lp, ispin) &  !large components
                               + radfun%R(j, 2,i, l, ispinpr)*radfun%R( j, 2,ii, lp, ispin))    !small components
                     end do
                  end do
                  
                  if (l_dfpt) then
                     if (spin == 3 .and. l_mq) then
                        rho(j, lh, itype, isp) = rho(j, lh, itype, isp) + real(cs)/atoms%neq(itype) ! no factor 2 from rhomat
                        rhoIm(j, lh, itype, isp) = rhoIm(j, lh, itype, isp) + aimag(cs)/atoms%neq(itype)
                     else if (spin == 3) then !noco case
                        rho(j, lh, itype, 3:4) = rho(j, lh, itype, 3:4) + 0.5*real(cs)/atoms%neq(itype) !removes factor 2 from rhomt
                        rhoIm(j, lh, itype, 3:4) = rhoIm(j, lh, itype, 3:4) + 0.5*aimag(cs)/atoms%neq(itype)
                     else
                        rho(j, lh, itype, spin) = rho(j, lh, itype, spin) + real(cs)/atoms%neq(itype)
                        rhoIm(j, lh, itype, spin) = rhoIm(j, lh, itype, spin) + aimag(cs)/atoms%neq(itype)
                     end if
                  else
                     rho(j, lh, itype, spin) = rho(j, lh, itype, spin) + real(cs)/atoms%neq(itype)
                     if (spin == 3) rho(j, lh, itype, 4) = rho(j, lh, itype, 4) + aimag(cs)/atoms%neq(itype) !Store imaginary part as 4th spin
                  end if
                  if ((l <= input%lResMax) .and. (lp <= input%lResMax) .and. ispin == ispinpr .and. present(moments)) &
                   moments%rhoLRes(j, lh, llp, itype, ispin) = moments%rhoLRes(j, lh, llp, itype, ispin) + real(cs)/atoms%neq(itype)
               end do
               !$OMP END SIMD
            end do
         end do

      END DO
     
   end subroutine to_full_density

   subroutine to_kinetic_energy_density(denmat, ispin, ispinpr, itype, input, sphhar, atoms, noco, sym, radfun, tau)
      !! Compute the kinetic energy density in the muffin-tin sphere from the
      !! density matrix and radial functions.
      !!
      !! The kinetic energy density is:
      !!   τ(r) = (1/2) Σ_ν f_ν |∇ψ_ν(r)|²
      !!
      !! Using the LAPW expansion ψ = Σ_{lm,α} c_α^{lm} u_α^l(r) Y_{lm}(r̂),
      !! and the stored radial functions R_α^l(r) = r·u_α^l(r), the KED
      !! in the muffin-tin lattice-harmonic representation becomes:
      !!
      !!   r²·τ_L(r) = (1/2) Σ_{l,l',α,β} d_{αβ,l,l',L} ×
      !!     [ D_α^l·D_β^l'  +  angfac/r² · R_α^l·R_β^l' ]
      !!
      !! where:
      !!   D_α^l(r) = dR_α^l/dr - R_α^l/r   (radial derivative term)
      !!   angfac = (1/2)[l(l+1) + l'(l'+1) - l_v(l_v+1)]
      !!   l_v = angular momentum of the lattice harmonic L
      !!
      !! Both large (1) and small (2) components of the scalar-relativistic
      !! radial functions contribute, analogous to the charge density.
      !!
      !! The angular factor follows from the identity:
      !!   (∇_Ω Y_{lm})* · (∇_Ω Y_{l'm'}) =
      !!     (1/2)[l(l+1)+l'(l'+1)-L(L+1)] × Gaunt(l,l',L;m,m',M) Y_{LM}


      implicit none
      CLASS(t_denmatrix), intent(IN)  :: denmat
      integer, intent(in)             :: itype, ispin, ispinpr
      type(t_input), intent(IN)       :: input
      type(t_sphhar), intent(IN)      :: sphhar
      type(t_atoms), intent(IN)       :: atoms
      type(t_sym), intent(IN)         :: sym
      type(t_noco), intent(IN)        :: noco
      type(t_radfun), intent(in)      :: radfun
      real, intent(inout)             :: tau(:, 0:, :, :)  ! (jmtd, 0:nlhd, ntype, jspins)

      ! Local variables
      integer :: lh, l, lp, j, i, ii, spin, ns, lv, jri
      complex :: cs
      real    :: angfac, r_inv

      ! Arrays for radial derivatives D_α^l = dR/dr - R/r
      ! Precomputed for all radial functions, l-channels, spins, components
      real, allocatable :: D(:, :, :, :, :)  ! (jmtd, 1:2, max_n_r, 0:lmaxd, jspins)
      real, allocatable :: dR_dr(:)           ! temporary for derivative computation

      integer :: max_n_r, n_comp

      spin = merge(ispin, 3, ispin == ispinpr)
      if (spin == 3 .and. .not. noco%l_mperp) return

      jri = atoms%jri(itype)
      max_n_r = maxval(radfun%n_r)

      ! ----------------------------------------------------------------
      ! Step 1: Precompute D_α^l(r) = dR_α^l/dr - R_α^l(r)/r
      !         for both large (1) and small (2) components
      ! ----------------------------------------------------------------
      allocate(D(jri, 2, max_n_r, 0:atoms%lmaxd, input%jspins), source=0.0)
      allocate(dR_dr(jri))

      do n_comp = 1, 2  ! large and small components
         do l = 0, atoms%lmax(itype)
            do i = 1, radfun%n_r(l)
               ! Compute dR/dr on the logarithmic mesh using the Derivative routine
               call Derivative(radfun%R(1:jri, n_comp, i, l, ispin), itype, atoms, dR_dr(1:jri))
               ! D(r) = dR/dr - R/r
               do j = 1, jri
                  D(j, n_comp, i, l, ispin) = dR_dr(j) - radfun%R(j, n_comp, i, l, ispin) / atoms%rmsh(j, itype)
               end do
               ! For the second spin if off-diagonal
               if (ispin /= ispinpr) then
                  call Derivative(radfun%R(1:jri, n_comp, i, l, ispinpr), itype, atoms, dR_dr(1:jri))
                  do j = 1, jri
                     D(j, n_comp, i, l, ispinpr) = dR_dr(j) - radfun%R(j, n_comp, i, l, ispinpr) / atoms%rmsh(j, itype)
                  end do
               end if
            end do
         end do
      end do
      deallocate(dR_dr)

      ! ----------------------------------------------------------------
      ! Step 2: Accumulate kinetic energy density contributions
      ! ----------------------------------------------------------------
      ns = sym%ntypsy(atoms%firstAtom(itype))

      do lh = 0, sphhar%nlh(ns)
         lv = sphhar%llh(lh, ns)  ! angular momentum of this lattice harmonic

         do l = 0, atoms%lmax(itype)
            do lp = 0, merge(l, atoms%lmax(itype), denmat%l_triang)

               ! Angular factor: (1/2)[l(l+1) + l'(l'+1) - l_v(l_v+1)]
               angfac = 0.5 * real(l*(l + 1) + lp*(lp + 1) - lv*(lv + 1))

               !$OMP SIMD PRIVATE(j, cs, i, ii, r_inv)
               do j = 1, jri
                  r_inv = 1.0 / atoms%rmsh(j, itype)
                  cs = 0.0
                  do i = 1, radfun%n_r(l)
                     do ii = 1, radfun%n_r(lp)
                        cs = cs + denmat%mat(ii, i, l, lp, lh) * ( &
                             ! Radial derivative contribution: D_i * D_ii (large + small)
                             (D(j, 1, i, l, ispinpr) * D(j, 1, ii, lp, ispin) &
                            + D(j, 2, i, l, ispinpr) * D(j, 2, ii, lp, ispin)) &
                             ! Angular gradient contribution: angfac/r² * R_i * R_ii (large + small)
                            + angfac * r_inv * r_inv * &
                             (radfun%R(j, 1, i, l, ispinpr) * radfun%R(j, 1, ii, lp, ispin) &
                            + radfun%R(j, 2, i, l, ispinpr) * radfun%R(j, 2, ii, lp, ispin)) &
                                                                  )
                     end do
                  end do
                  ! Factor 1/2 from τ = (1/2)|∇ψ|², divided by neq
                  tau(j, lh, itype, spin) = tau(j, lh, itype, spin) &
                                          + 0.5 * real(cs) / atoms%neq(itype)
               end do
               !$OMP END SIMD
            end do
         end do
      end do

      deallocate(D)

   end subroutine to_kinetic_energy_density

end module m_types_denmatrix
