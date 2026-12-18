!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------

!> Accumulates the window-weighted density matrix of a fixed channel set,
!>
!>    rho(mu,nu) = sum_k w_k sum_n f(e_nk) C(n,mu) conjg(C(n,nu)),
!>
!> where f is one inside the frozen window and zero outside it. The band index is
!> contracted away, so rho is channel by channel: its eigenvectors are the hybrids
!> the channels can form and the matching eigenvalue is the weight that hybrid
!> carries inside the window. Channels whose eigenvalue comes out near zero are
!> the ones the window does not need, so the count of eigenvalues above a
!> threshold is a measurement of how many Wannier functions the window supports.
!>
!> The channel set is NOT the run's projections. It is s, p, d and f on every
!> atom, always, so that the diagonalisation is what discards a channel rather
!> than the user having had to leave it out. That is why C is built here from
!> t_abc rather than read from the amn: the amn carries only the channels
!> <wannierproj> asked for, and a run without an f projection has no f column at
!> all.
!>
!> The radial shape of a channel is the LAPW partial wave itself,
!> |g(a,l,m)> = u_l(r) Y_lm, because a default channel set has no trial function
!> to borrow one from. The overlap <u_l^(j)|u_l^(1)> is then one for j = 1 and
!> zero for j = 2 by construction, so only local orbitals contribute to the sum
!> over radial channels; the sum is kept because of them.
MODULE m_wannierlib_proj_select
   USE m_juDFT
   USE m_constants, ONLY: hartree_to_ev_const, ImagUnit, oUnit
   USE m_intgr,     ONLY: intgr3
   USE m_wannierlib_rho_hdf, ONLY: wl_rho_hdf_write
   USE m_types_atoms
   USE m_types_sym
   USE m_types_nococonv
   USE m_types_abc
   USE m_types_radfun
#ifdef CPP_MPI
   USE mpi
#endif

   IMPLICIT NONE
   PRIVATE

   !> s, p, d and f: lm = l(l+1)+m runs 0..15, the same 0-based index t_abc uses.
   !> It is also where wannierlib_amn already caps l, MIN(atoms%lmax, 3).
   INTEGER, PARAMETER, PUBLIC :: N_LM_SPDF = 16
   INTEGER, PARAMETER         :: L_MAX_SEL = 3

   !> Un peldano de la escalera de capas, en el orden en que la escalera los recorre.
   !> Existe para que la DECISION pueda devolverse como datos y el informe se escriba
   !> aparte: antes la funcion que decidia tambien imprimia doce lineas, asi que no se
   !> podia preguntar el numero sin producir salida, ni probar la regla sin leer el `out`.
   TYPE, PUBLIC :: t_shell_rung
      INTEGER :: orbit  = 0     !! orbit of the space group the shell sits on
      INTEGER :: l      = 0     !! its angular momentum
      INTEGER :: n_eq   = 0     !! equivalent atoms carrying it
      INTEGER :: n_chan = 0     !! live channels it brings in
      REAL    :: weight = 0.0   !! its weight in the trace of rho
      INTEGER :: cum    = 0     !! running total once it is in; the total before it if dropped
      INTEGER :: mark   = 0     !! see RUNG_* below
   END TYPE t_shell_rung

   !> what happened to a rung, which is what the report turns into a sentence
   INTEGER, PARAMETER, PUBLIC :: RUNG_PLAIN   = 0   !! in, nothing to say
   INTEGER, PARAMETER, PUBLIC :: RUNG_CLEARS  = 1   !! the first that clears the floor
   INTEGER, PARAMETER, PUBLIC :: RUNG_FULLER  = 2   !! fuller channels than that one, so in
   INTEGER, PARAMETER, PUBLIC :: RUNG_DROPPED = 3   !! does not fit the band window
   INTEGER, PARAMETER, PUBLIC :: RUNG_NOROOM  = 4   !! fuller than the cut, but no room left

   TYPE, PUBLIC :: t_proj_select
      INTEGER :: n_atom = 0      !! atoms, all of them
      INTEGER :: n_chan = 0      !! N_LM_SPDF * n_atom * n_sp, the rank of rho
      !> How many spin components the CHANNEL index carries. 1 collinearly, where each
      !> spin is its own selector and rho is spinless. 2 on a spinor run, where the two
      !> components of one state would otherwise be summed into the same rho -- that sum
      !> is the partial trace over spin, and it throws away both the off-diagonal blocks
      !> and the difference of the diagonal ones, which is where the spin texture lives.
      !> On an antiferromagnet it makes two atoms with opposite moments look identical.
      INTEGER :: n_sp = 1
      !> The spin frame of each atom, (2,2,n_atom). abcof hands cof back in the LOCAL
      !> frame of the atom's type -- it applies conjg(nococonv%umat(itype)) on the way --
      !> so two atoms with different alpha, beta carry spin indices that point different
      !> ways. Summed into one rho that leaves the cross-atom blocks speaking two frames
      !> at once, and a hybrid read off an eigenvector of such a matrix would ask for
      !> "up" on one atom and mean something else on the next. chi undoes it: C is
      !> rotated into the global frame before it reaches rho, so the whole matrix speaks
      !> one frame. The identity collinearly and on an atom already aligned.
      COMPLEX, ALLOCATABLE :: chi(:, :, :)
      INTEGER :: n_band = 0      !! bands in the manifold, the first index of cof
      !> The most functions there is room for. Defaults to n_band, which is the band
      !> window, and the caller narrows it to what the outer disentanglement window holds
      !> at its thinnest k -- Wannier90 will not take more than that. The ladder reads
      !> this and not n_band, which stays what it says: the first index of cof.
      INTEGER :: n_room = 0
      INTEGER :: n_kpt  = 0      !! k points this rank has summed

      REAL :: e_min = 0.0        !! lower window edge, absolute Hartree
      REAL :: e_max = 0.0        !! upper window edge, absolute Hartree
      REAL :: sigma = 0.0        !! soft edge width in Hartree; 0 gives a sharp box
      REAL :: ef    = 0.0        !! Fermi energy, for the report only
      REAL :: w_sum = 0.0        !! sum_k w_k sum_n f: states per cell in the window

      !> This is a diagnostic layer, so it never takes down a run that worked without it:
      !> a window it cannot use, or a channel set that cannot span one, leaves it
      !> inactive and says why. Only a wrong shape or a missing prerequisite -- a
      !> programming error on the caller's side -- still aborts.
      !> Which spin channel this rho belongs to. On a collinear run with jspins=2 the
      !> channels are independent problems and the caller builds one selector per spin,
      !> so two reports reach the out file and nothing but this says which is which.
      !> A spinor run has one, and carries 0 to mean "both components, one state".
      INTEGER :: jspin = 0
      LOGICAL :: active  = .FALSE.   !! did init find a window it can work with
      LOGICAL :: l_allband = .FALSE.  !! no frozen window: every band of the manifold weighs 1
      !> Per band, over the whole minBand..maxBand range and NOT weighted by f: the
      !> muffin-tin weight and the band's span over the mesh. Diagnostic only.
      REAL, ALLOCATABLE :: mt_band(:)   !! sum_mu |C(n,mu)|^2, k summed
      REAL, ALLOCATABLE :: e_lo(:)      !! min over k of the eigenvalue
      REAL, ALLOCATABLE :: e_hi(:)      !! max over k
      LOGICAL :: reduced = .FALSE.   !! has rho been summed across the ranks yet

      !> The largest number of states the frozen window holds at any one k. A Wannier
      !> count below this makes the frozen constraint unsatisfiable, and Wannier90 does
      !> not say so: it hangs. N_froz(k) varies with k and num_wann cannot, which is why
      !> the count comes from the spectrum of rho and this is only its lower bound.
      INTEGER :: n_froz_max = 0
      REAL,    ALLOCATABLE :: ev(:)     !! eigenvalues, heaviest first
      COMPLEX, ALLOCATABLE :: vec(:, :) !! their eigenvectors, same order

      !> <u_l^(j)|u_l^(1)> per radial channel, l and type. Independent of k, so it
      !> is built once before the k loop rather than per k point.
      REAL, ALLOCATABLE :: ovl(:, :, :)
      !> .FALSE. for a channel its atom cannot carry, lmax < l. Such a channel is
      !> identically zero, and the report says so rather than letting a zero be
      !> read as a measurement.
      LOGICAL, ALLOCATABLE :: live(:)
      !> the type each atom belongs to, so the shells can be grouped by orbit:
      !> atoms of one type are equivalent and their shells go in together
      INTEGER, ALLOCATABLE :: typ(:)
      !> which ORBIT of the space group each atom belongs to. Not the type: a
      !> crystal can write equivalent atoms as separate atomGroups, and silicon does.
      INTEGER, ALLOCATABLE :: orb(:)

      COMPLEX, ALLOCATABLE :: rho(:, :)
   CONTAINS
      PROCEDURE :: init       => proj_select_init
      PROCEDURE :: radial     => proj_select_radial
      PROCEDURE :: build_c    => proj_select_build_c
      PROCEDURE :: to_global  => proj_select_to_global
      PROCEDURE :: weights    => proj_select_weights
      PROCEDURE :: add_kpoint => proj_select_add_kpoint
      PROCEDURE :: reduce     => proj_select_reduce
      PROCEDURE :: diagonalise => proj_select_diagonalise
      PROCEDURE :: report     => proj_select_report
      PROCEDURE :: trial      => proj_select_trial
      PROCEDURE :: atom_share => proj_select_atom_share
      PROCEDURE :: bcast_vec  => proj_select_bcast_vec
      PROCEDURE :: count_shells => proj_select_count_shells
   END TYPE t_proj_select

CONTAINS

   !> THE ONE PLACE THE CHANNEL ORDERING LIVES. Spin MINOR: mu runs ... lm,up lm,down ...
   !> so a whole (atom, l) shell is 2(2l+1) CONSECUTIVE channels and the shell ladder can
   !> still take one in one piece. Spin major would split a shell into two runs n_chan/2
   !> apart. With n_sp = 1 every expression below is the old one, term for term, which is
   !> what keeps the collinear path untouched.
   PURE INTEGER FUNCTION chan_mu(iatom, lm, isp, n_sp)
      INTEGER, INTENT(IN) :: iatom, lm, isp, n_sp
      chan_mu = ((iatom - 1) * N_LM_SPDF + lm) * n_sp + isp
   END FUNCTION chan_mu

   PURE INTEGER FUNCTION chan_atom(mu, n_sp)
      INTEGER, INTENT(IN) :: mu, n_sp
      chan_atom = (mu - 1) / (N_LM_SPDF * n_sp) + 1
   END FUNCTION chan_atom

   PURE INTEGER FUNCTION chan_lm(mu, n_sp)
      INTEGER, INTENT(IN) :: mu, n_sp
      chan_lm = MOD((mu - 1) / n_sp, N_LM_SPDF)
   END FUNCTION chan_lm

   PURE INTEGER FUNCTION chan_isp(mu, n_sp)
      INTEGER, INTENT(IN) :: mu, n_sp
      chan_isp = MOD(mu - 1, n_sp) + 1
   END FUNCTION chan_isp

   !> Sets the window from the frozen window, which is the region the run has
   !> already committed to reproducing exactly, so that the selector and the gauge
   !> agree on what "inside" means. Both edges arrive in absolute Hartree, the
   !> unit they are stored in; only the report converts to eV.
   SUBROUTINE proj_select_init(this, atoms, sym, n_band, froz_min, froz_max, ef, jspin, &
                               l_allband, sigma, l_spinor, nococonv)
      CLASS(t_proj_select), INTENT(INOUT) :: this
      TYPE(t_atoms),        INTENT(IN)    :: atoms
      TYPE(t_sym),          INTENT(IN)    :: sym
      INTEGER,              INTENT(IN)    :: n_band
      REAL,                 INTENT(IN)    :: froz_min, froz_max, ef
      INTEGER,              INTENT(IN)    :: jspin   !! 0 for a spinor: one state, two components
      LOGICAL,              INTENT(IN)    :: l_allband  !! no disentanglement: weigh every band
      REAL, OPTIONAL,       INTENT(IN)    :: sigma
      !> Whether the CHANNEL index carries spin. Asked for separately and not read off
      !> jspin, because jspin == 0 does not mean what it looks like: num_wann_rho passes
      !> 0 on a COLLINEAR jspins=2 run too, where it means "this rho is not one channel's"
      !> -- the two channels are summed into it on purpose, because num_wann is one number
      !> for the whole run. Deriving n_sp from jspin would double the channels there.
      LOGICAL, OPTIONAL,    INTENT(IN)    :: l_spinor
      !> Where each atom's spin points. Required once the channels carry spin.
      TYPE(t_nococonv), OPTIONAL, INTENT(IN) :: nococonv

      INTEGER :: ntyp, na, iatom, l, m, mu, iop, isp
      REAL    :: tr(3), d(3)

      IF (n_band < 1) CALL juDFT_error("wannierlib: the selector was given no bands", &
                                       calledby="proj_select_init")
      IF (atoms%nat < 1) CALL juDFT_error("wannierlib: the selector was given no atoms", &
                                          calledby="proj_select_init")
      this%active   = .FALSE.
      this%l_allband = l_allband
      IF (froz_max <= froz_min .AND. .NOT. l_allband) THEN
         WRITE (oUnit, '(/,a,i0,a,2f14.6)') '  projection selector off (spin ', jspin, &
            '): frozen window empty or inverted,', froz_min, froz_max
         RETURN
      END IF
      !> An exact 0.0 is this code's own sentinel for "not given": it is what
      !> wannierlib_default_windows tests before filling a bound in. Reaching here it
      !> means the caller passed the copy whose windows were never filled, and the
      !> selector would be summing over a window that starts below every band.
      IF (froz_min == 0.0 .AND. .NOT. l_allband) THEN
         WRITE (oUnit, '(/,a)') '  projection selector off: the frozen window was never filled in'
         WRITE (oUnit, '(a)')   '    (the caller passed the INTENT(IN) copy, not the one default_windows wrote)'
         RETURN
      END IF

      this%n_sp    = 1
      IF (PRESENT(l_spinor)) THEN
         IF (l_spinor) this%n_sp = 2
      END IF
      this%n_atom  = atoms%nat
      this%n_chan  = N_LM_SPDF * atoms%nat * this%n_sp
      this%n_band  = n_band
      this%n_room  = n_band
      this%n_kpt   = 0
      this%e_min   = froz_min
      this%e_max   = froz_max
      this%ef      = ef
      this%w_sum   = 0.0
      this%reduced = .FALSE.
      this%n_froz_max = 0
      this%jspin      = jspin
      this%sigma   = 0.0
      IF (PRESENT(sigma)) this%sigma = MAX(sigma, 0.0)

      IF (ALLOCATED(this%rho))  DEALLOCATE (this%rho)
      IF (ALLOCATED(this%live)) DEALLOCATE (this%live)
      ALLOCATE (this%rho(this%n_chan, this%n_chan), source=CMPLX(0.0, 0.0))
      ALLOCATE (this%live(this%n_chan), source=.FALSE.)
      ALLOCATE (this%typ(atoms%nat), source=0)
      IF (ALLOCATED(this%ev))  DEALLOCATE (this%ev)
      IF (ALLOCATED(this%vec)) DEALLOCATE (this%vec)
      IF (ALLOCATED(this%mt_band)) DEALLOCATE (this%mt_band, this%e_lo, this%e_hi)
      ALLOCATE (this%mt_band(this%n_band), source=0.0)
      ALLOCATE (this%e_lo(this%n_band), source=HUGE(1.0))
      ALLOCATE (this%e_hi(this%n_band), source=-HUGE(1.0))
      this%active = .TRUE.

      !> Atom-major, so that the on-site block of an atom is contiguous.
      iatom = 0
      DO ntyp = 1, atoms%ntype
         DO na = 1, atoms%neq(ntyp)
            iatom = iatom + 1
            this%typ(iatom) = ntyp
            DO l = 0, MIN(atoms%lmax(ntyp), L_MAX_SEL)
               DO m = -l, l
                  DO isp = 1, this%n_sp
                     mu = chan_mu(iatom, l * (l + 1) + m, isp, this%n_sp)
                     this%live(mu) = .TRUE.
                  END DO
               END DO
            END DO
         END DO
      END DO

      !> The spin frame of every atom, taken from the same umat abcof used on the way in.
      IF (ALLOCATED(this%chi)) DEALLOCATE (this%chi)
      ALLOCATE (this%chi(2, 2, atoms%nat), source=CMPLX(0.0, 0.0))
      this%chi(1, 1, :) = CMPLX(1.0, 0.0)
      this%chi(2, 2, :) = CMPLX(1.0, 0.0)
      IF (this%n_sp == 2) THEN
         IF (.NOT. PRESENT(nococonv)) &
            CALL juDFT_error("wannierlib: a selector whose channels carry spin needs to be "// &
                             "told where each atom's spin points", &
                             hint='pass nococonv to the selector', calledby='proj_select_init')
         DO iatom = 1, atoms%nat
            this%chi(:, :, iatom) = nococonv%umat(this%typ(iatom))
         END DO
      END IF

      !> The orbits of the space group over the atoms: atom a and atom b are in one orbit
      !> when some {R|t} sends a to b, modulo a lattice vector. Each atom gets the lowest
      !> index of its orbit, so two equivalent atoms come out with the same label whatever
      !> the input called them.
      ALLOCATE (this%orb(atoms%nat), source=0)
      DO iatom = 1, atoms%nat
         IF (this%orb(iatom) /= 0) CYCLE
         this%orb(iatom) = iatom
         DO iop = 1, sym%nop
            tr = MATMUL(REAL(sym%mrot(:, :, iop)), atoms%taual(:, iatom)) + sym%tau(:, iop)
            DO na = 1, atoms%nat
               IF (this%orb(na) /= 0) CYCLE
               d = tr - atoms%taual(:, na)
               d = d - ANINT(d)
               IF (MAXVAL(ABS(d)) < 1.0e-6) this%orb(na) = iatom
            END DO
         END DO
      END DO
      !> relabel 1..n so the report counts from one
      na = 0
      DO iatom = 1, atoms%nat
         IF (this%orb(iatom) /= iatom) CYCLE
         na = na + 1
         WHERE (this%orb == iatom) this%orb = -na
      END DO
      this%orb = -this%orb

   END SUBROUTINE proj_select_init

   !> The radial overlaps <u_l^(j)|u_l^(1)>, the same integral wannierlib_amn
   !> performs with the user's trial radial function, here with the LAPW partial
   !> wave in its place. Built once: it does not depend on k or on the band.
   SUBROUTINE proj_select_radial(this, atoms, radfun, jspin_rad)
      CLASS(t_proj_select), INTENT(INOUT) :: this
      TYPE(t_atoms),        INTENT(IN)    :: atoms
      TYPE(t_radfun),       INTENT(IN)    :: radfun(atoms%ntype)
      INTEGER,              INTENT(IN)    :: jspin_rad

      REAL, ALLOCATABLE :: vlpr(:)
      INTEGER :: ntyp, l, j, ir, nr_max, n_r

      IF (.NOT. this%active) RETURN
      nr_max = 2 + atoms%nlod
      IF (ALLOCATED(this%ovl)) DEALLOCATE (this%ovl)
      ALLOCATE (this%ovl(nr_max, 0:L_MAX_SEL, atoms%ntype), source=0.0)
      ALLOCATE (vlpr(atoms%jmtd), source=0.0)

      DO ntyp = 1, atoms%ntype
         DO l = 0, MIN(atoms%lmax(ntyp), L_MAX_SEL)
            !> radfun carries the same count t_abc copies into its own n_r, so the
            !> overlaps can be built from what this routine already receives.
            n_r = radfun(ntyp)%n_r(l)
            IF (n_r > nr_max) &
               CALL juDFT_error("wannierlib: more radial functions than the selector sized for", &
                                calledby="proj_select_radial")
            DO j = 1, n_r
               DO ir = 1, atoms%jri(ntyp)
                  vlpr(ir) = radfun(ntyp)%r(ir, 1, j, l, jspin_rad) &
                             * radfun(ntyp)%r(ir, 1, 1, l, jspin_rad) &
                             + radfun(ntyp)%r(ir, 2, j, l, jspin_rad) &
                             * radfun(ntyp)%r(ir, 2, 1, l, jspin_rad)
               END DO
               CALL intgr3(vlpr, atoms%rmsh(1, ntyp), atoms%dx(ntyp), atoms%jri(ntyp), &
                           this%ovl(j, l, ntyp))
            END DO
         END DO
      END DO
      DEALLOCATE (vlpr)
   END SUBROUTINE proj_select_radial

   !> C at one k point: C(n, mu) = conjg( sum_j cof(n, lm, j, atom) ovl(j,l) i^l ).
   !> The i^l and the conjugation are carried so that this agrees channel by
   !> channel with what wannierlib_amn builds; both amount to a phase per l, which
   !> leaves the eigenvalues alone.
   SUBROUTINE proj_select_build_c(this, atoms, abc, c_mat, isp)
      CLASS(t_proj_select), INTENT(IN)    :: this
      TYPE(t_atoms),        INTENT(IN)    :: atoms
      TYPE(t_abc),          INTENT(IN)    :: abc(atoms%ntype)
      !> INOUT, not OUT: on a spinor run this is called once per component and each call
      !> fills only its own columns, so the other component's half has to survive.
      COMPLEX,              INTENT(INOUT) :: c_mat(:, :)   !! (n_band, n_chan)
      INTEGER,              INTENT(IN)    :: isp  !! which component abc carries; 1 collinearly

      INTEGER :: ntyp, na, iatom, l, m, lm, mu, j, ne
      COMPLEX :: csum

      IF (.NOT. ALLOCATED(this%ovl)) &
         CALL juDFT_error("wannierlib: the selector needs its radial overlaps before C", &
                          hint="call proj_select_radial once before the k loop", &
                          calledby="proj_select_build_c")
      IF (SIZE(c_mat, 1) < this%n_band .OR. SIZE(c_mat, 2) /= this%n_chan) &
         CALL juDFT_error("wannierlib: the selector was handed a C of the wrong shape", &
                          calledby="proj_select_build_c")

      IF (isp < 1 .OR. isp > this%n_sp) &
         CALL juDFT_error("wannierlib: the selector was handed a spin component it does "// &
                          "not carry", calledby="proj_select_build_c")

      !> Only this component's columns. With n_sp = 1 the stride is 1 and this is the
      !> whole array, exactly as before.
      c_mat(:, isp::this%n_sp) = CMPLX(0.0, 0.0)
      iatom = 0
      DO ntyp = 1, atoms%ntype
         DO na = 1, atoms%neq(ntyp)
            iatom = iatom + 1
            IF (SIZE(abc(ntyp)%cof, 1) < this%n_band) &
               CALL juDFT_error("wannierlib: cof carries fewer bands than the selector expects", &
                                calledby="proj_select_build_c")
            DO l = 0, MIN(atoms%lmax(ntyp), L_MAX_SEL)
               DO m = -l, l
                  lm = l * (l + 1) + m
                  mu = chan_mu(iatom, lm, isp, this%n_sp)
                  DO ne = 1, this%n_band
                     csum = CMPLX(0.0, 0.0)
                     DO j = 1, abc(ntyp)%n_r(l)
                        csum = csum + abc(ntyp)%cof(ne, lm, j, na) * this%ovl(j, l, ntyp)
                     END DO
                     c_mat(ne, mu) = CONJG(csum * ImagUnit**l)
                  END DO
               END DO
            END DO
         END DO
      END DO
   END SUBROUTINE proj_select_build_c

   !> The weight of each band at one k. With sigma = 0 this is the sharp window,
   !> which is what the frozen window means literally. A positive sigma rounds
   !> both edges with complementary error functions, so that a band crossing an
   !> edge enters gradually instead of switching; the product of the two erfc is
   !> normalised to one deep inside the window.
   !> Rotates the channel coefficients of every atom out of its own local spin frame and
   !> into the global one. abcof built them as cof = chi^dagger z, so z = chi cof, and
   !> that is what this applies: one 2x2 per (atom, lm), with the band index along for
   !> the ride. Must run after BOTH components of a k are in C and before it reaches rho.
   !> A no-op collinearly.
   SUBROUTINE proj_select_to_global(this, c_mat)
      CLASS(t_proj_select), INTENT(IN)    :: this
      COMPLEX,              INTENT(INOUT) :: c_mat(:, :)   !! (n_band, n_chan)

      INTEGER :: iatom, lm, mu1, mu2
      COMPLEX, ALLOCATABLE :: c1(:), c2(:)

      IF (this%n_sp /= 2) RETURN
      IF (.NOT. ALLOCATED(this%chi)) &
         CALL juDFT_error('wannierlib: the selector has no spin frames to rotate with', &
                          calledby='proj_select_to_global')
      ALLOCATE (c1(SIZE(c_mat, 1)), c2(SIZE(c_mat, 1)))
      DO iatom = 1, this%n_atom
         DO lm = 0, N_LM_SPDF - 1
            mu1 = chan_mu(iatom, lm, 1, 2)
            mu2 = chan_mu(iatom, lm, 2, 2)
            c1 = c_mat(:, mu1)
            c2 = c_mat(:, mu2)
            c_mat(:, mu1) = this%chi(1, 1, iatom) * c1 + this%chi(1, 2, iatom) * c2
            c_mat(:, mu2) = this%chi(2, 1, iatom) * c1 + this%chi(2, 2, iatom) * c2
         END DO
      END DO
   END SUBROUTINE proj_select_to_global

   !> One spin block of rho, brought back into the LOCAL frames of the two atoms it
   !> joins. rho is stored globally, which is what a hybrid needs, but the report reads
   !> better locally: there "up" is the atom's own majority and the moment is a
   !> magnitude, not its projection on an axis the atom may not point along. Since
   !> C_global = chi C_local, a block goes out as B_global = chi B_local chi^dagger and
   !> comes back as B_local = chi^dagger B_global chi -- the textbook similarity, which
   !> is what writing rho the way FLEUR writes one buys.
   PURE FUNCTION spin_block_local(this, ia1, lm1, ia2, lm2) RESULT(bl)
      TYPE(t_proj_select), INTENT(IN) :: this
      INTEGER,             INTENT(IN) :: ia1, lm1, ia2, lm2

      COMPLEX :: bl(2, 2), bg(2, 2)
      INTEGER :: s1, s2

      DO s1 = 1, 2
         DO s2 = 1, 2
            bg(s1, s2) = this%rho(chan_mu(ia1, lm1, s1, 2), chan_mu(ia2, lm2, s2, 2))
         END DO
      END DO
      bl = MATMUL(MATMUL(CONJG(TRANSPOSE(this%chi(:, :, ia1))), bg), this%chi(:, :, ia2))
   END FUNCTION spin_block_local

   SUBROUTINE proj_select_weights(this, eig_k, f)
      CLASS(t_proj_select), INTENT(IN)  :: this
      REAL,                 INTENT(IN)  :: eig_k(:)   !! (n_band), absolute Hartree
      REAL,                 INTENT(OUT) :: f(:)       !! (n_band)

      INTEGER :: ib

      IF (SIZE(eig_k) < this%n_band .OR. SIZE(f) < this%n_band) &
         CALL juDFT_error("wannierlib: the selector was handed too few eigenvalues", &
                          calledby="proj_select_weights")

      IF (this%l_allband) THEN
         !> No frozen window to select with: rho is the density matrix of the whole
         !> manifold minBand..maxBand, which is the right object when the bands are
         !> isolated and there is nothing to disentangle.
         f(1:this%n_band) = 1.0
      ELSE IF (this%sigma <= 0.0) THEN
         DO ib = 1, this%n_band
            f(ib) = MERGE(1.0, 0.0, eig_k(ib) >= this%e_min .AND. eig_k(ib) <= this%e_max)
         END DO
      ELSE
         DO ib = 1, this%n_band
            f(ib) = 0.25 * ERFC((this%e_min - eig_k(ib)) / this%sigma) &
                         * ERFC((eig_k(ib) - this%e_max) / this%sigma)
         END DO
      END IF
   END SUBROUTINE proj_select_weights

   !> Adds one k point. c_mat carries the bands down its first index, so the
   !> product below needs no transpose of the stored array.
   !> l_count says whether this call is also the one that counts the states at this k.
   !> On a spinor run the caller visits the same k once per component, and the two
   !> contributions to rho are the two halves of one spinor and both belong in it -- but
   !> the STATES are the same states, and adding them twice halves the muffin-tin
   !> fraction and doubles the point count. Measured on the noco Fe of the testset:
   !> 16 points summed for a mesh of 8, and a fraction of 0.443 where 0.887 was right.
   SUBROUTINE proj_select_add_kpoint(this, c_mat, eig_k, w_k, l_count)
      CLASS(t_proj_select), INTENT(INOUT) :: this
      COMPLEX,              INTENT(IN)    :: c_mat(:, :)  !! (n_band, n_chan)
      REAL,                 INTENT(IN)    :: eig_k(:)     !! (n_band), absolute Hartree
      REAL,                 INTENT(IN)    :: w_k          !! weight of this k point
      LOGICAL,              INTENT(IN)    :: l_count      !! count the states of this k too

      REAL, ALLOCATABLE    :: f(:)
      COMPLEX, ALLOCATABLE :: cf(:, :)
      INTEGER :: ib

      IF (SIZE(c_mat, 1) < this%n_band .OR. SIZE(c_mat, 2) /= this%n_chan) &
         CALL juDFT_error("wannierlib: the selector was handed a C of the wrong shape", &
                          calledby="proj_select_add_kpoint")

      IF (.NOT. this%active) RETURN
      ALLOCATE (f(this%n_band), cf(this%n_band, this%n_chan))
      CALL this%weights(eig_k, f)

      !> sqrt(f) on the band index, so that the product below carries f once.
      DO ib = 1, this%n_band
         cf(ib, :) = c_mat(ib, 1:this%n_chan) * SQRT(MAX(f(ib), 0.0))
      END DO

      !> On a spinor run both halves of this k are already in c_mat, in interleaved
      !> columns, so this product crosses them and the blocks joining one spin to the
      !> other are computed here rather than traced away. Called once per k, not once
      !> per component.
      !>
      !> C conjg(C), not conjg(C) C: that is the order FLEUR writes a density matrix in,
      !> n(s,s') = sum psi_s conjg(psi_s'), and it is what nococonv's helpers -- umat,
      !> rotdenmat, denmat_to_mag -- assume of anything handed to them. The other order
      !> is the transpose, which on a Hermitian matrix is the complex conjugate, so the
      !> diagonal and every absolute value are the same and only the sign of an imaginary
      !> part moves. That sign is the one that says which way a moment points in the
      !> plane, so it is not a detail: on Mn3Sn it turns the 120 degree structure into
      !> its mirror image.
      this%rho = this%rho + w_k * MATMUL(TRANSPOSE(cf), CONJG(cf))
      !> The profile ignores f on purpose: the question it answers is which bands are
      !> worth letting into the outer window, and those are outside the frozen one.
      DO ib = 1, this%n_band
         this%mt_band(ib) = this%mt_band(ib) &
                          + w_k * SUM(ABS(c_mat(ib, 1:this%n_chan))**2)
      END DO
      IF (l_count) THEN
         DO ib = 1, this%n_band
            this%e_lo(ib) = MIN(this%e_lo(ib), eig_k(ib))
            this%e_hi(ib) = MAX(this%e_hi(ib), eig_k(ib))
         END DO
         this%w_sum = this%w_sum + w_k * SUM(f(1:this%n_band))
         this%n_kpt = this%n_kpt + 1
         !> Counted at f > 1/2 so that a soft edge gives the same answer as a sharp one
         !> deep inside, instead of a fraction nobody can compare against num_wann.
         this%n_froz_max = MAX(this%n_froz_max, COUNT(f(1:this%n_band) > 0.5))
      END IF

      DEALLOCATE (f, cf)
   END SUBROUTINE proj_select_add_kpoint

   !> Each rank walked only its own slice of the k mesh, so rho and the window
   !> weight are partial sums until this runs. One reduction of a square matrix of
   !> 16 times the atom count, nothing per k.
   SUBROUTINE proj_select_reduce(this, mpi_comm, isize)
      CLASS(t_proj_select), INTENT(INOUT) :: this
      INTEGER,              INTENT(IN)    :: mpi_comm, isize

      INTEGER :: ierr

      ierr = 0
#ifdef CPP_MPI
      IF (isize > 1) THEN
         CALL MPI_ALLREDUCE(MPI_IN_PLACE, this%rho, SIZE(this%rho), MPI_DOUBLE_COMPLEX, &
                            MPI_SUM, mpi_comm, ierr)
         CALL MPI_ALLREDUCE(MPI_IN_PLACE, this%w_sum, 1, MPI_DOUBLE_PRECISION, &
                            MPI_SUM, mpi_comm, ierr)
         CALL MPI_ALLREDUCE(MPI_IN_PLACE, this%n_kpt, 1, MPI_INTEGER, &
                            MPI_SUM, mpi_comm, ierr)
         CALL MPI_ALLREDUCE(MPI_IN_PLACE, this%n_froz_max, 1, MPI_INTEGER, &
                            MPI_MAX, mpi_comm, ierr)
         CALL MPI_ALLREDUCE(MPI_IN_PLACE, this%mt_band, SIZE(this%mt_band), &
                            MPI_DOUBLE_PRECISION, MPI_SUM, mpi_comm, ierr)
         CALL MPI_ALLREDUCE(MPI_IN_PLACE, this%e_lo, SIZE(this%e_lo), &
                            MPI_DOUBLE_PRECISION, MPI_MIN, mpi_comm, ierr)
         CALL MPI_ALLREDUCE(MPI_IN_PLACE, this%e_hi, SIZE(this%e_hi), &
                            MPI_DOUBLE_PRECISION, MPI_MAX, mpi_comm, ierr)
      END IF
#endif
      this%reduced = .TRUE.
   END SUBROUTINE proj_select_reduce

   !> Prints what was accumulated. Two things to read before any eigenvalue: the
   !> muffin-tin fraction, trace(rho) over the window weight, because the channels
   !> live inside the spheres and whatever the interstitial carries is invisible
   !> to every candidate; and whether the sum was reduced, because on more than
   !> one rank an unreduced rho is a partial sum that looks like a result.
   SUBROUTINE proj_select_report(this, unit, matrix)
      CLASS(t_proj_select), INTENT(INOUT) :: this
      INTEGER, OPTIONAL,    INTENT(IN) :: unit
      LOGICAL, OPTIONAL,    INTENT(IN) :: matrix

      CHARACTER(LEN=1), PARAMETER :: L_NAME(0:L_MAX_SEL) = ['s', 'p', 'd', 'f']
      INTEGER :: u, mu, iatom, lm, l, m, n_dead, n_live_l, ib, isp, mu2, m2, lm2
      INTEGER, ALLOCATABLE :: c_atom(:), c_l(:), c_m(:), c_sp(:)
      LOGICAL :: l_matrix
      REAL    :: tr, shell, sh_sp(2), sh_od, sh_gz
      COMPLEX :: bl(2, 2)

      IF (.NOT. this%active) RETURN
      !> oUnit, so that the report lands in the out file next to everything else the run
      !> says, instead of on stdout where only a redirect would catch it.
      u = oUnit
      IF (PRESENT(unit)) u = unit
      l_matrix = .FALSE.
      IF (PRESENT(matrix)) l_matrix = matrix
      IF (.NOT. ALLOCATED(this%rho)) RETURN

      tr = 0.0
      DO mu = 1, this%n_chan
         tr = tr + REAL(this%rho(mu, mu))
      END DO
      n_dead = COUNT(.NOT. this%live)

      !> Three cases, because jspin alone cannot tell them apart. jspin is a LABEL --
      !> read here and nowhere else -- and 0 on it says only "not one channel's". Two
      !> different runs arrive with 0: a spinor, and the collinear jspins=2 pass that
      !> sums both channels into one rho because num_wann is a single number for the
      !> whole run. The second used to be announced as a spinor, which it is not. What
      !> tells them apart is whether the CHANNELS carry spin, which is n_sp.
      IF (this%n_sp > 1) THEN
         WRITE (u, '(/,a)') '  projection selector: the channel density matrix, spinor'
      ELSE IF (this%jspin == 0) THEN
         WRITE (u, '(/,a)') '  projection selector: the channel density matrix, '// &
                            'both spin channels summed into one'
      ELSE
         WRITE (u, '(/,a,i0)') '  projection selector: the channel density matrix, spin channel ', &
            this%jspin
      END IF
      WRITE (u, '(a,i0,a,i0,a,i0,a,i0)') '    atoms ', this%n_atom, '   channels ', this%n_chan, &
         '   bands ', this%n_band, '   k points summed ', this%n_kpt
      IF (.NOT. this%reduced) &
         WRITE (u, '(a)') '    NOT REDUCED: this is one rank''s partial sum, not the mesh'
      IF (n_dead > 0) &
         WRITE (u, '(a,i0,a)') '    ', n_dead, ' channels are identically zero: lmax below 3 on their atom'
      IF (this%l_allband) THEN
         WRITE (u, '(a,i0,a)') '    weight: every one of the ', this%n_band, &
            ' bands of the manifold (no frozen window)'
      ELSE
         WRITE (u, '(a,f12.6,a,f9.4,a)') '    window lower  ', this%e_min, ' Htr  = ', &
            (this%e_min - this%ef) * hartree_to_ev_const, ' eV from E_F'
         WRITE (u, '(a,f12.6,a,f9.4,a)') '    window upper  ', this%e_max, ' Htr  = ', &
            (this%e_max - this%ef) * hartree_to_ev_const, ' eV from E_F'
      END IF
      IF (this%sigma > 0.0) &
         WRITE (u, '(a,f12.6,a)') '    soft edge     ', this%sigma * hartree_to_ev_const, ' eV'
      WRITE (u, '(a,f12.6)') '    trace of rho        ', tr
      WRITE (u, '(a,f12.6)') '    window weight       ', this%w_sum
      IF (this%w_sum > 0.0) &
         WRITE (u, '(a,f12.6,a)') '    muffin-tin fraction ', tr / this%w_sum, &
         '   <- what no channel can see is the rest'

      WRITE (u, '(a)') '    atom  l  m    rho(mu,mu)     fraction'
      DO mu = 1, this%n_chan
         IF (.NOT. this%live(mu)) CYCLE
         iatom = chan_atom(mu, this%n_sp)
         lm = chan_lm(mu, this%n_sp)
         l = INT(SQRT(REAL(lm)))
         m = lm - l * (l + 1)
         WRITE (u, '(a,i5,2x,a1,i3,f15.6,f13.4)') '    ', iatom, L_NAME(l), m, &
            REAL(this%rho(mu, mu)), MERGE(REAL(this%rho(mu, mu)) / tr, 0.0, tr > 0.0)
      END DO

      !> rho itself, its spectrum and its eigenvectors, asked for by
      !> <projections printMatrix="T"/>. The diagonal above says how much weight each
      !> channel carries; only the off-diagonal says which channels the window mixes, and
      !> the eigenvectors are built from exactly that -- so the three go out together, and
      !> the file is enough to reproduce the selection without running anything again.
      !>
      !> It goes to densityMatrix.<spin>.hdf and NOT to the out.xml. The XML writer builds
      !> each row in a CHARACTER(LEN=400) and spends 19 characters on every complex
      !> element, which caps a row near 21 channels: one atom with lmax=3 fits, two atoms
      !> overflow it, and the run then dies with SIGKILL and no message of its own.
      IF (l_matrix) THEN
         IF (.NOT. (ALLOCATED(this%ev) .AND. ALLOCATED(this%vec))) THEN
            WRITE (u, '(/,a)') '    printMatrix: rho has not been diagonalised, nothing written'
         ELSE
            ALLOCATE (c_atom(this%n_chan), c_l(this%n_chan), c_m(this%n_chan), c_sp(this%n_chan))
            DO mu = 1, this%n_chan
               c_atom(mu) = chan_atom(mu, this%n_sp)
               lm = chan_lm(mu, this%n_sp)
               c_l(mu) = INT(SQRT(REAL(lm)))
               c_m(mu) = lm - c_l(mu) * (c_l(mu) + 1)
               !> 0 where the channels carry no spin, so a reader can tell that case from
               !> a spinor's first component instead of guessing from n_sp.
               c_sp(mu) = MERGE(chan_isp(mu, this%n_sp), 0, this%n_sp > 1)
            END DO
            CALL wl_rho_hdf_write(this%jspin, this%n_atom, this%n_chan, this%n_kpt, &
                                  this%rho(1:this%n_chan, 1:this%n_chan), &
                                  this%ev(1:this%n_chan), &
                                  this%vec(1:this%n_chan, 1:this%n_chan), &
                                  c_atom, c_l, c_m, c_sp, tr, this%w_sum, &
                                  this%e_min, this%e_max, this%ef, this%l_allband)
            DEALLOCATE (c_atom, c_l, c_m, c_sp)
            WRITE (u, '(/,a,i0,a)') '    rho, its spectrum and its eigenvectors are in '// &
               'densityMatrix.', MAX(this%jspin, 1), '.hdf'
            WRITE (u, '(a)') '    rows and columns run in the order of the table above'
         END IF
      END IF

      !> The weight of a whole (atom, l) shell. This is the quantity one reads off an
      !> l-resolved DOS when picking orbitals: a shell goes in whole or not at all, so
      !> its total decides, never the individual m. The eigenvalues cannot be used for
      !> this because they hybridise across shells.
      WRITE (u, '(/,a)') '    the weight of each shell: a shell enters whole or not at all'
      WRITE (u, '(a)')   '    atom  l   sum_m rho(mu,mu)   of the trace'
      DO iatom = 1, this%n_atom
         DO l = 0, L_MAX_SEL
            shell = 0.0
            n_live_l = 0
            sh_sp = 0.0
            sh_gz = 0.0
            DO m = -l, l
               lm = l * (l + 1) + m
               DO isp = 1, this%n_sp
                  mu = chan_mu(iatom, lm, isp, this%n_sp)
                  IF (.NOT. this%live(mu)) CYCLE
                  shell = shell + REAL(this%rho(mu, mu))
                  n_live_l = n_live_l + 1
               END DO
               IF (this%n_sp /= 2) CYCLE
               IF (.NOT. this%live(chan_mu(iatom, lm, 1, 2))) CYCLE
               !> up and down in the atom's OWN frame, which is where they read as
               !> majority and minority whatever direction the atom points. m_z is the
               !> same difference left in the global frame, so an antiferromagnet comes
               !> out with opposite signs on its two atoms, and a non-collinear magnet
               !> shows how little of its moment points along z.
               bl = spin_block_local(this, iatom, lm, iatom, lm)
               sh_sp(1) = sh_sp(1) + REAL(bl(1, 1))
               sh_sp(2) = sh_sp(2) + REAL(bl(2, 2))
               sh_gz = sh_gz + REAL(this%rho(chan_mu(iatom, lm, 1, 2), chan_mu(iatom, lm, 1, 2))) &
                             - REAL(this%rho(chan_mu(iatom, lm, 2, 2), chan_mu(iatom, lm, 2, 2)))
            END DO
            IF (n_live_l == 0) CYCLE
            IF (this%n_sp == 2) THEN
               !> The columns a rho traced over spin cannot have: up, down, their
               !> difference, and the off-diagonal spin block of the shell. That block is
               !> summed over m /= m2, which is the part spin-orbit coupling fills. The
               !> same-m element is left out on purpose: it is the coherence between the
               !> two halves of one orbital, and it vanishes whenever the local spin
               !> density lies along the atom's own axis -- which abcof's rotation into
               !> the local frame makes true of every converged case, so printing it
               !> would print a zero that says nothing. Both this and up/down are read
               !> in the atom's own frame; rho itself is stored globally.
               !> would print a zero that says nothing. For scale, on iron: without SOC
               !> the whole block is exactly zero, with SOC the d shell carries 6.5E-03
               !> against a diagonal of 4.6.
               sh_od = 0.0
               DO m = -l, l
                  lm = l * (l + 1) + m
                  mu = chan_mu(iatom, lm, 1, this%n_sp)
                  IF (.NOT. this%live(mu)) CYCLE
                  DO m2 = -l, l
                     IF (m2 == m) CYCLE
                     lm2 = l * (l + 1) + m2
                     mu2 = chan_mu(iatom, lm2, 2, this%n_sp)
                     IF (.NOT. this%live(mu2)) CYCLE
                     bl = spin_block_local(this, iatom, lm, iatom, lm2)
                     sh_od = sh_od + ABS(bl(1, 2))
                  END DO
               END DO
               WRITE (u, '(a,i5,2x,a1,f16.6,f14.4,5(a,f11.6))') '    ', &
                  iatom, L_NAME(l), shell, MERGE(shell / tr, 0.0, tr > 0.0), &
                  '   up ', sh_sp(1), '  down ', sh_sp(2), '  moment ', sh_sp(1) - sh_sp(2), &
                  '  m_z ', sh_gz, '  spin mix ', sh_od
            ELSE
               WRITE (u, '(a,i5,2x,a1,f16.6,f14.4)') '    ', iatom, L_NAME(l), shell, &
                  MERGE(shell / tr, 0.0, tr > 0.0)
            END IF
         END DO
      END DO


      !> Where to cut the outer window, both criteria at once. A band with no weight
      !> inside the spheres cannot be represented by any channel, so letting it in buys
      !> a smooth subspace with states the trial functions cannot pin: Omega_I falls
      !> while the gauge wanders. And a gap to the next band is where the manifold ends.
      IF (ALLOCATED(this%mt_band) .AND. this%n_kpt > 0) THEN
         WRITE (u, '(/,a)') '    per band, to decide where the outer window should stop'
         WRITE (u, '(a)')   '    band   MT weight    eV from E_F: lowest   highest     gap to next'
         DO ib = 1, this%n_band
            IF (ib < this%n_band) THEN
               WRITE (u, '(a,i5,f13.6,f18.4,f10.4,f16.4)') '    ', ib, &
                  this%mt_band(ib) / REAL(this%n_kpt), &
                  (this%e_lo(ib) - this%ef) * hartree_to_ev_const, &
                  (this%e_hi(ib) - this%ef) * hartree_to_ev_const, &
                  (this%e_lo(ib + 1) - this%e_hi(ib)) * hartree_to_ev_const
            ELSE
               WRITE (u, '(a,i5,f13.6,f18.4,f10.4)') '    ', ib, &
                  this%mt_band(ib) / REAL(this%n_kpt), &
                  (this%e_lo(ib) - this%ef) * hartree_to_ev_const, &
                  (this%e_hi(ib) - this%ef) * hartree_to_ev_const
            END IF
         END DO
      END IF

      CALL proj_select_spectrum(this, tr, u)
   END SUBROUTINE proj_select_report

   !> Diagonalises rho and counts how many hybrids the window actually needs.
   !>
   !> An absolute threshold on the eigenvalue does not do it: on fcc Pt the five d
   !> channels sit at 0.89, s at 0.42 and the three p at 0.12, so any cut above
   !> 0.5 keeps only the d, and a cut low enough to keep the nine that Pt needs
   !> discards nothing at all. The p eigenvalue is small because the p character
   !> of Pt lies mostly above the frozen window, not because p is dispensable.
   !>
   !> Two counts were read off this spectrum and both are dead, by measurement: the
   !> largest ratio between consecutive eigenvalues, and the fewest eigenvalues whose
   !> sum reaches 1 - tol of trace(rho). On Si they say 15 and 14 where the answer is
   !> 8, and the spectrum there has no clean multiplets to say it with (s 0.813,
   !> s 0.958, p 0.810). On Pt both say 9 and look like a criterion, but that is the
   !> high symmetry making every criterion agree. Neither is reported: a number that
   !> is wrong where it matters costs more than no number.
   !>
   !> What sets the count is the floor of the frozen window, raised past any multiplet
   !> of rho it falls inside. The spectrum is still printed -- it is the evidence for
   !> that raise, and it carries the l character of each hybrid.
   !> The trial functions the amn is built from: the n_want heaviest hybrids, as columns
   !> over the channel set. |g_v> = sum_mu V(mu,v) |g_mu>, so A_mn = <psi_m|g_v> is the
   !> matrix C of this module contracted with these -- the window having already decided
   !> how many of them there are.
   !>
   !> V comes from rank 0 and is sent to the rest (see bcast_vec) rather than each rank
   !> diagonalising its own copy. rho is allreduced, so identical input would be expected to
   !> give an identical answer -- but within a DEGENERATE subspace the eigenvectors are only
   !> determined up to a rotation, and two ranks disagreeing there would hand Wannier90 a
   !> different gauge per k slice. Sending one answer costs n_chan^2 complex numbers once.
   !> How many of the first n_want trial functions sit on each atom, and how firmly.
   !>
   !> A column of vec is a combination over the channels of the whole cell, and the
   !> channel index carries the atom: N_LM_SPDF of them per atom, in the order FLEUR
   !> counts atoms. So the weight a function puts on an atom is the sum of |vec|^2 over
   !> that atom's block, and the function is counted on the atom holding the most.
   !>
   !> worst is the smallest of those winning shares, and it is what to look at before
   !> believing the rest: a function spread evenly over two atoms belongs to neither and
   !> a per-atom decomposition of it means nothing. A <wannierproj> list cannot report
   !> this, because there the atom is stated rather than measured.
   SUBROUTINE proj_select_atom_share(this, n_want, nw_atom, worst, wf_atom)
      CLASS(t_proj_select),  INTENT(IN)  :: this
      INTEGER,               INTENT(IN)  :: n_want
      INTEGER, ALLOCATABLE,  INTENT(OUT) :: nw_atom(:)   !! (n_atom) functions per atom
      REAL,                  INTENT(OUT) :: worst        !! smallest winning share, 0..1
      !> (n_want) which atom carries each function, in the order of the columns. The
      !> routine picks it anyway to do the counting; asking for it here keeps the one
      !> measurement instead of repeating it where the guiding centres are built.
      !> Sized by the caller: an allocatable optional argument gives ifx 2026.1.0 an
      !> internal compiler error here (Ref module: ffe_axpnd.c).
      INTEGER,               INTENT(OUT) :: wf_atom(:)

      REAL, ALLOCATABLE :: wat(:)
      INTEGER :: n_at, iw, iatom, mu, ia_best
      REAL    :: tot

      IF (.NOT. ALLOCATED(this%vec)) &
         CALL juDFT_error("wannierlib: the selector has no eigenvectors to share out", &
                          hint="call diagonalise first: that is what produces them", &
                          calledby="proj_select_atom_share")
      IF (n_want < 1 .OR. n_want > SIZE(this%vec, 2)) &
         CALL juDFT_error("wannierlib: asked which atoms carry more functions than the "// &
                          "selector has", calledby="proj_select_atom_share")

      IF (SIZE(wf_atom) < n_want) &
         CALL juDFT_error("wannierlib: the atom-share output is too small for the "// &
                          "functions asked for", calledby="proj_select_atom_share")

      n_at = this%n_atom
      ALLOCATE (nw_atom(n_at), source=0)
      ALLOCATE (wat(n_at))
      worst = 1.0

      DO iw = 1, n_want
         wat = 0.0
         DO mu = 1, this%n_chan
            iatom = chan_atom(mu, this%n_sp)
            wat(iatom) = wat(iatom) + ABS(this%vec(mu, iw))**2
         END DO
         tot = SUM(wat)
         !> A column of a unitary matrix has unit norm, so tot is 1 up to rounding. It is
         !> divided out rather than assumed, so that the share is a share whatever the
         !> diagonaliser handed back.
         IF (tot <= 0.0) &
            CALL juDFT_error("wannierlib: a trial function has no weight anywhere", &
                             calledby="proj_select_atom_share")
         ia_best = MAXLOC(wat, DIM=1)
         wf_atom(iw) = ia_best
         nw_atom(ia_best) = nw_atom(ia_best) + 1
         worst = MIN(worst, wat(ia_best) / tot)
      END DO

      DEALLOCATE (wat)
   END SUBROUTINE proj_select_atom_share

   FUNCTION proj_select_trial(this, n_want) RESULT(v)
      CLASS(t_proj_select), INTENT(IN) :: this
      INTEGER,              INTENT(IN) :: n_want
      COMPLEX, ALLOCATABLE :: v(:, :)

      IF (.NOT. ALLOCATED(this%vec)) &
         CALL juDFT_error('wannierlib: the selector has no eigenvectors to hand out', &
                          hint='call diagonalise first: that is what produces them', &
                          calledby='proj_select_trial')
      IF (n_want < 1 .OR. n_want > SIZE(this%vec, 2)) &
         CALL juDFT_error('wannierlib: more trial functions wanted than there are channels', &
                          hint='num_wann came out above s,p,d,f on every atom: narrow the '// &
                               'frozen window, or add atoms to the channel set', &
                          calledby='proj_select_trial')
      ALLOCATE (v(SIZE(this%vec, 1), n_want))
      v = this%vec(:, 1:n_want)
   END FUNCTION proj_select_trial

   !> Hand the eigen-decomposition from rank 0 to the rest. Only rank 0 diagonalises --
   !> it is the one that reports -- so this is what lets every rank build the same amn.
   SUBROUTINE proj_select_bcast_vec(this, mpi_comm, isize, irank)
      CLASS(t_proj_select), INTENT(INOUT) :: this
      INTEGER,              INTENT(IN)    :: mpi_comm, isize, irank
#ifdef CPP_MPI
      INTEGER :: n, ierr

      IF (isize <= 1) RETURN
      n = this%n_chan
      IF (irank /= 0) THEN
         IF (ALLOCATED(this%ev))  DEALLOCATE (this%ev)
         IF (ALLOCATED(this%vec)) DEALLOCATE (this%vec)
         ALLOCATE (this%ev(n), source=0.0)
         ALLOCATE (this%vec(n, n), source=CMPLX(0.0, 0.0))
      END IF
      CALL MPI_BCAST(this%ev, n, MPI_DOUBLE_PRECISION, 0, mpi_comm, ierr)
      CALL MPI_BCAST(this%vec, n * n, MPI_DOUBLE_COMPLEX, 0, mpi_comm, ierr)
#endif
   END SUBROUTINE proj_select_bcast_vec

   !> Diagonalise rho and keep its spectrum. The producer, and nothing else: it writes
   !> nothing and decides nothing, so trial() and atom_share() can depend on it by name
   !> instead of depending on the report having run.
   !>
   !> It keeps the spectrum whenever there is a rho to diagonalise. The count used to
   !> gate that -- on the path where the frozen window reached the whole channel set the
   !> eigenvectors were dropped on the floor -- but the count now comes from the shells,
   !> not from this spectrum, so whether the floor comparison means anything has no
   !> bearing on whether these eigenvectors are worth keeping. They are eigenvectors of
   !> rho either way.
   SUBROUTINE proj_select_diagonalise(this)
      CLASS(t_proj_select), INTENT(INOUT) :: this

      COMPLEX, ALLOCATABLE :: a(:, :), work(:)
      REAL,    ALLOCATABLE :: ev(:), rwork(:), lw(:)
      INTEGER :: n, i, lwork, info
      COMPLEX :: wq(1)

      IF (ALLOCATED(this%ev))  DEALLOCATE (this%ev)
      IF (ALLOCATED(this%vec)) DEALLOCATE (this%vec)
      n = this%n_chan
      IF (n < 2 .OR. .NOT. ALLOCATED(this%rho)) RETURN

      ALLOCATE (a(n, n), ev(n), rwork(MAX(1, 3 * n - 2)))
      !> Conjugated, which in this convention is the transpose: the hybrid wanted here is
      !> the one whose coefficients multiply C directly, amn = C v, and that is the
      !> eigenvector of the other order. Same eigenvalues either way, since rho is
      !> Hermitian; this is which of the two conjugate eigenvectors comes back.
      a = CONJG(this%rho)

      !> Workspace by query, the way the rest of the tree sizes zheev.
      CALL zheev('V', 'U', n, a, n, ev, wq, -1, rwork, info)
      IF (info /= 0) CALL juDFT_error("wannierlib: the selector's zheev query failed", &
                                      calledby="proj_select_diagonalise")
      lwork = MAX(2 * n - 1, NINT(REAL(wq(1))))
      ALLOCATE (work(lwork))
      CALL zheev('V', 'U', n, a, n, ev, work, lwork, rwork, info)
      IF (info /= 0) CALL juDFT_error("wannierlib: the selector could not diagonalise rho", &
                                      calledby="proj_select_diagonalise")

      !> zheev returns them ascending; reverse so that index 1 is the heaviest
      !> hybrid, which is the order both criteria are stated in.
      ALLOCATE (lw(n))
      lw = ev
      DO i = 1, n
         ev(i) = lw(n - i + 1)
      END DO
      DEALLOCATE (lw)

      ALLOCATE (this%ev(n), this%vec(n, n))
      this%ev = ev
      DO i = 1, n
         this%vec(:, i) = a(:, n - i + 1)   ! zheev left them ascending
      END DO
      DEALLOCATE (a, ev, rwork, work)
   END SUBROUTINE proj_select_diagonalise

   SUBROUTINE proj_select_spectrum(this, tr, unit)
      TYPE(t_proj_select), INTENT(INOUT) :: this
      REAL,                INTENT(IN) :: tr
      INTEGER,             INTENT(IN) :: unit

      REAL, PARAMETER :: TOL_DEG   = 1.0e-4 !! relative: two eigenvalues closer are one level
      !> Below this fraction of the largest eigenvalue a channel carries no weight the
      !> window can see, and it is no scale to compare a difference against.
      REAL, PARAMETER :: EPS_EV    = 1.0e-6
      !> A component below this carries nothing worth reading, and listing it would bury
      !> the ones that matter. The cap is on vectors, not components: the channel set is
      !> 16 per atom per spin, so a large cell would otherwise flood the output.
      REAL, PARAMETER :: EPS_VEC   = 0.01
      INTEGER, PARAMETER :: N_VEC_MAX = 32
      CHARACTER(LEN=1), PARAMETER :: L_NAME(0:L_MAX_SEL) = ['s', 'p', 'd', 'f']

      REAL    :: wl(0:L_MAX_SEL), cum, tiny_ev
      INTEGER :: n, i, mu, lm, l, l_dom, n_floor, n_wann
      INTEGER :: m, n_comp
      REAL    :: w
      CHARACTER(LEN=3) :: sp_lab

      n = this%n_chan
      IF (n < 2 .OR. tr <= 0.0) RETURN
      !> The eigenvectors are the report's input now, not its side effect.
      IF (.NOT. ALLOCATED(this%ev) .OR. .NOT. ALLOCATED(this%vec)) &
         CALL juDFT_error('wannierlib: the spectrum of rho has not been computed', &
                          hint='call diagonalise before reporting the spectrum', &
                          calledby='proj_select_spectrum')

      !> A scale for the multiplet test below. rho is positive semi-definite, so when
      !> the window reaches nothing at all every eigenvalue comes back at the roundoff
      !> level and ev(1) is no scale: this keeps the comparison against a positive
      !> number. Relative to ev(1), because an absolute floor would depend on how much
      !> weight the window holds.
      tiny_ev = EPS_EV * MAX(this%ev(1), 1.0e-30)

      WRITE (unit, '(/,a)') '    the spectrum of rho, heaviest first'
      WRITE (unit, '(a)')   '      i   eigenvalue    cumulative/trace   character'
      cum = 0.0
      DO i = 1, n
         cum = cum + this%ev(i)
         !> Which l the hybrid is made of. this%vec already holds the columns in the
         !> heaviest-first order, so column i is this eigenvalue's eigenvector.
         wl = 0.0
         DO mu = 1, n
            lm = chan_lm(mu, this%n_sp)
            l = INT(SQRT(REAL(lm)))
            wl(l) = wl(l) + REAL(this%vec(mu, i))**2 + AIMAG(this%vec(mu, i))**2
         END DO
         l_dom = MAXLOC(wl, DIM=1) - 1
         WRITE (unit, '(a,i5,f14.6,f17.6,a,a1,f7.3,a)') '    ', i, this%ev(i), cum / tr, &
            '        ', L_NAME(l_dom), wl(l_dom), ' of it'
      END DO

      !> The eigenvectors themselves. The character letter above is a projection onto l and
      !> says nothing about WHICH atom carries the weight, which is the whole question when
      !> more than one atom offers the same shell: on Si the valence hybrids come out spread
      !> half and half over the two atoms, where a hand-written one-atom s+p projection puts
      !> all of it on one. Reading the basis off the output is not possible without this.
      WRITE (unit, '(/,a)') '    the eigenvectors of rho, on the channel basis'
      IF (this%n_sp > 1) THEN
         WRITE (unit, '(a)') '      a channel is (atom, l, m, spin): these channels carry spin'
      ELSE
         WRITE (unit, '(a)') '      a channel is (atom, l, m): these channels do not carry spin'
      END IF
      WRITE (unit, '(a,f5.2,a,i0,a)') '      components under ', EPS_VEC, &
         ' are left out; at most ', N_VEC_MAX, ' eigenvectors are listed'
      WRITE (unit, '(a)')   '       i   eigenvalue   atom  l   m   sp       |c|^2'
      DO i = 1, MIN(n, N_VEC_MAX)
         n_comp = 0
         DO mu = 1, n
            w = REAL(this%vec(mu, i))**2 + AIMAG(this%vec(mu, i))**2
            IF (w < EPS_VEC) CYCLE
            lm = chan_lm(mu, this%n_sp)
            l = INT(SQRT(REAL(lm)))
            m = lm - l * (l + 1)
            IF (this%n_sp > 1) THEN
               WRITE (sp_lab, '(i3)') chan_isp(mu, this%n_sp)
            ELSE
               sp_lab = '  -'
            END IF
            IF (n_comp == 0) THEN
               WRITE (unit, '(a,i5,f13.6,i7,2x,a1,i4,2x,a3,f12.4)') '    ', i, this%ev(i), &
                  chan_atom(mu, this%n_sp), L_NAME(l), m, sp_lab, w
            ELSE
               WRITE (unit, '(a,18x,i7,2x,a1,i4,2x,a3,f12.4)') '    ', &
                  chan_atom(mu, this%n_sp), L_NAME(l), m, sp_lab, w
            END IF
            n_comp = n_comp + 1
         END DO
         IF (n_comp == 0) WRITE (unit, '(a,i5,f13.6,a)') '    ', i, this%ev(i), &
            '        (no component reaches the cut)'
      END DO

      !> THE COUNT. It is the frozen window that decides it: num_wann is the most bands
      !> the window catches at any one k, and whatever passes above the window is left
      !> to Wannier90's disentanglement. N_froz(k) itself varies over the mesh and
      !> num_wann cannot, so the maximum is the figure, not the mean.
      !>
      !> With one correction that is not optional. The floor can fall inside a
      !> degenerate multiplet of rho -- on fcc Pt it lands at 7, in the middle of the
      !> three p eigenvalues -- and keeping one of three degenerate hybrids breaks the
      !> point group, with which one kept decided by whatever zheev happened to return.
      !> So the count is raised to the end of the multiplet it falls in. On Pt that
      !> turns 7 into 9, which is the count the written Pt:spd recipe uses.
      n_floor = MAX(this%n_froz_max, 1)
      n_wann = MIN(n_floor, n)
      DO WHILE (n_wann < n)
         IF (ABS(this%ev(n_wann) - this%ev(n_wann + 1)) > TOL_DEG * MAX(this%ev(1), tiny_ev)) EXIT
         n_wann = n_wann + 1
      END DO

      WRITE (unit, '(/,a,i0)') '    frozen states, most at any one k : ', this%n_froz_max
      IF (n_wann /= n_floor) THEN
         WRITE (unit, '(a,i0,a,i0,a)') '    raised ', n_floor, ' -> ', n_wann, &
            ': the floor fell inside a degenerate multiplet'
      ELSE
         WRITE (unit, '(a)') '    the floor does not split a multiplet, so it stands'
      END IF
      WRITE (unit, '(a,i0)') '    the floor, raised past the multiplet : ', n_wann
      IF (n_wann >= n) THEN
         !> The s,p,d,f set has 16 SPATIAL channels per atom. On a collinear or spinor
         !> run N_froz counts spin-orbitals, two per spatial channel, so the floor and
         !> the channel count are not the same kind of number and the comparison above
         !> is not meaningful yet. Reported rather than acted on: adding the spin factor
         !> is the next piece of work, and until it is there this says so instead of
         !> picking a count it cannot justify.
         WRITE (unit, '(a)') '    NO COUNT: the floor reaches the whole channel set'
         WRITE (unit, '(a,i0,a,i0,a)') '      floor ', n_floor, ' vs ', n, &
            ' channels -- on a spin-polarised run the floor counts spin-orbitals'
         WRITE (unit, '(a)') '      and these channels do not carry spin, so the two do not compare'
      END IF
   END SUBROUTINE proj_select_spectrum


   !> How many Wannier functions the shells of rho ask for, given a floor.
   !>
   !> The criterion, and the reason it needs no threshold: group the diagonal of rho by
   !> (atom, l) shell, order the shells by descending weight, and the cumulative sizes are
   !> a set of NESTED candidates -- d, then d+s, then d+s+p, and so on. The floor, which is
   !> max_k of the states inside the frozen window, says which is the first admissible one.
   !> No tolerance is chosen anywhere.
   !>
   !> A shell enters whole or not at all, AND SO DOES AN ORBIT OF SHELLS: atoms the space
   !> group maps onto each other carry the same shell, and taking one without the others
   !> breaks the very symmetry the criterion is for. The orbit is asked of sym, not of the
   !> type table, because the type table answers a different question.
   !>
   !> A shell that does not fit in what is left of the BAND WINDOW is DISCARDED, and the
   !> ladder carries on below it. Accumulating alone cannot reach the answer whenever a
   !> heavier shell does not fit: bcc iron in six bands asks for d + s = 6, and its ladder
   !> runs d(5), p(3), s(1), f(7), so the prefixes it can stop on are 5, 8, 9 and 16. Six
   !> is not among them, because the p outweighs the s. Discarding the p reaches it.
   !>
   !> Measured over the fourteen cases that carry a typed count to compare against, this
   !> takes the ladder from four right to fourteen, and it changes nothing where a frozen
   !> window leaves room: Pt 9, MnTe 16, CrSb 18 and 16, GaAs 4 and MgB2 6 all stand.
   !>
   !> It also closes a shell between two equivalent atoms by construction. Both halves of
   !> a degenerate pair fit or neither does, so keeping them together needs no tolerance on
   !> equal weight, no species test and no symmetry operation -- three criteria that were
   !> each measured and each failed.
   !>
   !> Where the band window is wide enough that everything fits, the cut can still land
   !> INSIDE a tie, and then it is carried to the end of the tie. Two shells of exactly
   !> equal weight are the same shell on two atoms that rho cannot tell apart; which of
   !> them is kept would be decided by the sort, not by the physics. This is the move
   !> proj_select_spectrum already makes on the SPECTRUM -- the floor raised past the
   !> multiplet it falls in, 7 to 9 on fcc Pt -- with the same tolerance, for the same
   !> reason.
   !>
   !> Mn3Sn is the case that needs it. Its 120-degree order with spin-orbit leaves ONE
   !> symmetry operation, so the orbit grouping above relates nothing, yet rho gives the
   !> paired atoms identical weights to every figure: the manganese d in three pairs at
   !> 8.2379, 8.1303 and 8.1302, the tin p at 1.5618, the tin s at 1.1699. The floor of
   !> 74 falls between the two tin s shells. Taking only the first of them leaves Omega_I
   !> at 111.82; carrying both brings it to 101.12. Same input, same run, the rule the
   !> only difference: 10.6 per cent, and all of it those two functions.
   !>
   !> A shell enters whole or not at all, which is the part the SPECTRUM of rho cannot do:
   !> eigenvalues hybridise across shells (in silicon the character of the leading ones is
   !> s 0.813 and p 0.810), so any spectral prefix cuts through a shell. Three spectral
   !> criteria were measured on that silicon and gave 15, 14 and 7 against an 8.
   !>
   !> Measured on four materials with an empty <wannierproj> list, so the rule is running
   !> on its own, against the strings a human writes, with no free parameter:
   !>
   !>    Pt   d(5), +s(6), +p(9), +f(16)           floor 7  ->   9   = -wann Pt:spd
   !>    Al   p(3), +s(4), +d(9), +f(16)           floor 5  ->   9
   !>    Si   p(6), +s(8), +d(18), +f(32)          floor 7  ->   8   = -wann Si:sp
   !>    GaAs p(3), +s(4), +s(5), +p(8), ...       floor 4  ->   4   = -wann As:sp3
   !>
   !> Both of the two that first came out wrong were defects of the INPUT, not of the rule,
   !> and saying so is the point of this note:
   !>
   !> Silicon first gave 7. Its two atoms had been written 14.1 and 14.2, which is how one
   !> tells FLEUR that two atoms of an element are DIFFERENT KINDS of atom. That halves the
   !> group -- 24 operations instead of 48, and not one of them carries atom 1 onto atom 2
   !> -- so the orbits stayed apart and the ladder read p(3), p(6), s(7), cutting at 7 with
   !> one atom's s and not the other's. The same structure written 14 and 14 has 48
   !> operations, one orbit, and reads p(6), s(8). The rule did not fail: it refused, and
   !> rightly, to merge two atoms the input declared distinct.
   !>
   !> GaAs first gave 2. Its block carried no <disentanglement> at all, so the frozen
   !> window was the filled-in default and held 2 of the 4 valence bands; rho is weighted
   !> by that window, so it saw two s-like bands and the ladder said so. A window spanning
   !> all four puts the p weight back on top (0.3945 against 0.1276) and gives 4.
   !>
   !> Which is the standing limitation: this is only as good as the window rho is weighted
   !> with. The count follows the manifold; choosing the manifold is still the user's.
   !>
   !> Returns the floor unchanged when no shell closure reaches it, which keeps this a
   !> refinement of the existing bound and never a weaker answer than it.
   FUNCTION proj_select_count_shells(this, n_floor, u) RESULT(n_wann)
      CLASS(t_proj_select), INTENT(IN) :: this
      !> the count the ladder must reach: max_k N_froz when the <wannierproj> list is
      !> empty and num_wann was derived, the typed count otherwise -- the caller passes
      !> this%num_wann and the two coincide only on the derived path
      INTEGER,              INTENT(IN) :: n_floor
      INTEGER, OPTIONAL,    INTENT(IN) :: u      !! report here; oUnit when not given
      INTEGER :: n_wann

      TYPE(t_shell_rung), ALLOCATABLE :: lad(:)
      INTEGER :: n_sh, uu
      REAL    :: tr

      uu = oUnit
      IF (PRESENT(u)) uu = u
      CALL proj_select_shell_ladder(this, n_floor, n_wann, lad, n_sh, tr)
      CALL proj_select_say_ladder(lad, n_sh, n_floor, n_wann, tr, this%n_band, uu)
   END FUNCTION proj_select_count_shells

   !> The decision, and nothing else: walks the shells and hands back the ladder as data.
   !> Writes nothing, so the number can be asked for without producing output -- which is
   !> what the cross-check in build_amn_mmn wants, and what lets the rule be exercised
   !> without reading the `out`.
   !>
   !> n_sh comes back 0 when there is no rho to walk, and then n_wann is the floor.
   SUBROUTINE proj_select_shell_ladder(this, n_floor, n_wann, lad, n_sh, tr)
      CLASS(t_proj_select), INTENT(IN)  :: this
      INTEGER,              INTENT(IN)  :: n_floor
      INTEGER,              INTENT(OUT) :: n_wann
      TYPE(t_shell_rung), ALLOCATABLE, INTENT(OUT) :: lad(:)
      INTEGER,              INTENT(OUT) :: n_sh
      REAL,                 INTENT(OUT) :: tr     !! the trace the weights are shares of

      INTEGER :: n_at, iatom, l, m, mu, i, j, k, n_live, ntyp, n_ty, n_eq, isp
      INTEGER :: i_cut, n_grp
      INTEGER, ALLOCATABLE :: sz(:), ord(:), at_of(:), l_of(:), eq_of(:)
      REAL,    ALLOCATABLE :: w(:)
      REAL    :: cum
      INTEGER :: cum_n
      REAL    :: occ_cut, occ
      !> Relative slack on the occupancy comparison, so shells that are equally full down
      !> to roundoff -- the eight silicons of a cell with its symmetry switched off, the
      !> six manganese of Mn3Sn -- are one group and not eight. The same number
      !> proj_select_spectrum uses on the eigenvalues of the same rho -- see TOL_DEG there.
      REAL, PARAMETER :: TOL_SHELL_OCC = 1.0e-4

      n_wann = n_floor
      n_sh   = 0
      tr     = 0.0
      ALLOCATE (lad(0))
      IF (.NOT. ALLOCATED(this%rho) .OR. this%n_chan < 1) RETURN
      n_at = this%n_atom
      IF (n_at < 1) RETURN

      !> One shell per (orbit, l), and there is at most one orbit per atom, so this is
      !> the largest the ladder can get. It used to be four orbits, which held for every
      !> case the selector had seen -- iron has two, silicon one, platinum one -- and cut
      !> the ladder off without a word on anything bigger. Mn3Sn has eight, one per atom
      !> because the six manganese carry different spin angles, so half its shells never
      !> reached the ladder: two of the four heaviest among them.
      ALLOCATE (sz(n_at * (L_MAX_SEL + 1)), ord(n_at * (L_MAX_SEL + 1)), &
                at_of(n_at * (L_MAX_SEL + 1)), l_of(n_at * (L_MAX_SEL + 1)), &
                eq_of(n_at * (L_MAX_SEL + 1)), w(n_at * (L_MAX_SEL + 1)))

      !> The weight of every live shell, summed over the atoms of one ORBIT of the space
      !> group. Those atoms are equivalent, so their shells go in together or not at all.
      n_ty = 0
      IF (ALLOCATED(this%orb)) n_ty = MAXVAL(this%orb(1:n_at))
      IF (n_ty < 1) RETURN
      DO ntyp = 1, n_ty
         DO l = 0, L_MAX_SEL
            cum = 0.0; n_live = 0; n_eq = 0
            DO iatom = 1, n_at
               IF (this%orb(iatom) /= ntyp) CYCLE
               n_eq = n_eq + 1
               DO m = -l, l
                  DO isp = 1, this%n_sp
                     mu = chan_mu(iatom, l * (l + 1) + m, isp, this%n_sp)
                     IF (.NOT. this%live(mu)) CYCLE
                     cum = cum + REAL(this%rho(mu, mu)); n_live = n_live + 1
                  END DO
               END DO
            END DO
            IF (n_live == 0) CYCLE
            !> Cannot happen now that the arrays are sized by the atoms: if it does, the
            !> sizing above is wrong and the ladder would be ranking an incomplete census.
            IF (n_sh >= SIZE(w)) &
               CALL juDFT_error("wannierlib: more shells than the ladder was sized for", &
                                calledby="proj_select_shell_ladder")
            n_sh = n_sh + 1
            w(n_sh) = cum; sz(n_sh) = n_live
            at_of(n_sh) = ntyp; l_of(n_sh) = l; eq_of(n_sh) = n_eq
         END DO
      END DO
      IF (n_sh < 1) RETURN

      !> heaviest first; a selection sort, because n_sh is at most a few dozen
      ord(1:n_sh) = [(i, i = 1, n_sh)]
      DO i = 1, n_sh - 1
         k = i
         DO j = i + 1, n_sh
            IF (w(ord(j)) > w(ord(k))) k = j
         END DO
         IF (k /= i) THEN
            m = ord(i); ord(i) = ord(k); ord(k) = m
         END IF
      END DO

      tr = SUM(w(1:n_sh))
      DEALLOCATE (lad); ALLOCATE (lad(n_sh))
      cum_n   = 0
      n_wann  = -1
      i_cut   = 0
      occ_cut = -1.0
      DO i = 1, n_sh
         j = ord(i)
         lad(i)%orbit  = at_of(j)
         lad(i)%l      = l_of(j)
         lad(i)%n_eq   = eq_of(j)
         lad(i)%n_chan = sz(j)
         lad(i)%weight = w(j)
         lad(i)%mark   = RUNG_PLAIN
         !> Too big for the room left: discard it and carry on down the ladder. Only
         !> before the cut -- past it the running total is a report, not a candidate,
         !> and it reads as it always did.
         IF (n_wann < 0 .AND. this%n_room > 0 .AND. cum_n + sz(j) > this%n_room) THEN
            lad(i)%mark = RUNG_DROPPED
            lad(i)%cum  = cum_n
            CYCLE
         END IF
         cum_n = cum_n + sz(j)
         lad(i)%cum = cum_n
         IF (cum_n >= n_floor .AND. n_wann < 0) THEN
            lad(i)%mark = RUNG_CLEARS
            n_wann  = cum_n
            i_cut   = i
            occ_cut = w(j) / REAL(sz(j))
         END IF
      END DO

      !> no closure reached the floor: keep the bound rather than return something smaller,
      !> which Wannier90 would reject anyway
      IF (n_wann < 0) THEN
         n_wann = n_floor
         RETURN
      END IF

      !> Past the cut the count is not closed yet. A shell's weight is the sum over its
      !> channels, so the ladder ranks a p above an s of the same atom whenever three
      !> thinner channels outweigh one fuller one -- and that is how the cut dropped the s
      !> of carbon, 27.7 % of the trace, and the s of tellurium, 39.6 %, each of them
      !> FULLER per channel than the p that closed the count. Occupancy per channel is the
      !> intensive quantity, so the cut may not leave out a shell whose channels are at
      !> least as full as those of the shell it landed on.
      !>
      !> It takes them in GROUPS of equal occupancy, whole or not at all. Silicon declared
      !> as eight separate orbits carries eight s shells tied to the last digit, and a room
      !> for only some of them makes the choice of which ones the sort order's -- which is
      !> the same split shell the ladder exists to avoid, arriving through the back door.
      !> So a group that does not fit entirely is refused entirely, and said so.
      !>
      !> Walking forward from the cut is what keeps this contiguous: nothing past the cut
      !> is ever discarded, so the rungs after it are a run, and a fuller shell further
      !> down cannot reopen a count that has already stopped.
      i = i_cut + 1
      DO WHILE (i <= n_sh)
         occ = lad(i)%weight / REAL(MAX(lad(i)%n_chan, 1))
         IF (occ < occ_cut * (1.0 - TOL_SHELL_OCC)) EXIT
         n_grp = 0
         k = i
         DO WHILE (k <= n_sh)
            IF (ABS(lad(k)%weight / REAL(MAX(lad(k)%n_chan, 1)) - occ) > &
                TOL_SHELL_OCC * MAX(occ, 1.0e-30)) EXIT
            n_grp = n_grp + lad(k)%n_chan
            k = k + 1
         END DO
         IF (this%n_room > 0 .AND. n_wann + n_grp > this%n_room) THEN
            lad(i:k - 1)%mark = RUNG_NOROOM
            EXIT
         END IF
         lad(i:k - 1)%mark = RUNG_FULLER
         n_wann = n_wann + n_grp
         i = k
      END DO
   END SUBROUTINE proj_select_shell_ladder

   !> The ladder in words. Takes what the decision produced and writes it; decides nothing.
   !>
   !> What these lines must NOT say is num_wann. count_shells has two callers and only one
   !> of them sets the count: wannierlib_num_wann_from_rho, which reports the decision
   !> itself right after the call. The other is the cross-check in build_amn_mmn against
   !> the full rho, where the count is already fixed and a line naming num_wann announces
   !> a number nobody used -- 13 on a run that wannierised 4. So these say what the shells
   !> ask for, and the caller says what was done with it.
   SUBROUTINE proj_select_say_ladder(lad, n_sh, n_floor, n_wann, tr, n_band, u)
      TYPE(t_shell_rung), INTENT(IN) :: lad(:)
      INTEGER,            INTENT(IN) :: n_sh, n_floor, n_wann, n_band, u
      REAL,               INTENT(IN) :: tr

      INTEGER :: i, n_drop, n_full, n_noroom
      LOGICAL :: l_reached
      CHARACTER(LEN=1), PARAMETER :: L_NAME(0:L_MAX_SEL) = ['s', 'p', 'd', 'f']
      CHARACTER(LEN=*), PARAMETER :: FMT_RUNG = '(a,i5,2x,a1,i6,i6,f10.4,f11.4,f12.4,i13,a)'

      IF (n_sh < 1) RETURN
      WRITE (u, '(/,a)') '    how many Wannier functions the shells ask for'
      WRITE (u, '(a,i0)') '      the count to clear is ', n_floor
      WRITE (u, '(a)')   '      heaviest first; a shell, and every equivalent atom carrying it, go in together'
      WRITE (u, '(a)')   '     orbit l  atoms  size   weight   of trace per channel running total'

      n_drop = 0; n_full = 0; n_noroom = 0; l_reached = .FALSE.
      DO i = 1, n_sh
         SELECT CASE (lad(i)%mark)
         CASE (RUNG_DROPPED)
            n_drop = n_drop + 1
            WRITE (u, FMT_RUNG) '      ', lad(i)%orbit, L_NAME(lad(i)%l), lad(i)%n_eq, &
               lad(i)%n_chan, lad(i)%weight, frac(lad(i)%weight, tr), &
               frac(lad(i)%weight, REAL(lad(i)%n_chan)), lad(i)%cum, &
               '   <- discarded: it does not fit'
         CASE (RUNG_CLEARS)
            l_reached = .TRUE.
            WRITE (u, FMT_RUNG) '      ', lad(i)%orbit, L_NAME(lad(i)%l), lad(i)%n_eq, &
               lad(i)%n_chan, lad(i)%weight, frac(lad(i)%weight, tr), &
               frac(lad(i)%weight, REAL(lad(i)%n_chan)), lad(i)%cum, &
               '   <- the first that clears it'
         CASE (RUNG_FULLER)
            n_full = n_full + 1
            WRITE (u, FMT_RUNG) '      ', lad(i)%orbit, L_NAME(lad(i)%l), lad(i)%n_eq, &
               lad(i)%n_chan, lad(i)%weight, frac(lad(i)%weight, tr), &
               frac(lad(i)%weight, REAL(lad(i)%n_chan)), lad(i)%cum, &
               '   <- its channels are fuller, so it goes in too'
         CASE (RUNG_NOROOM)
            n_noroom = n_noroom + 1
            WRITE (u, FMT_RUNG) '      ', lad(i)%orbit, L_NAME(lad(i)%l), lad(i)%n_eq, &
               lad(i)%n_chan, lad(i)%weight, frac(lad(i)%weight, tr), &
               frac(lad(i)%weight, REAL(lad(i)%n_chan)), lad(i)%cum, &
               '   <- fuller, but its group has no room'
         CASE DEFAULT
            WRITE (u, '(a,i5,2x,a1,i6,i6,f10.4,f11.4,f12.4,i13)') '      ', lad(i)%orbit, &
               L_NAME(lad(i)%l), lad(i)%n_eq, lad(i)%n_chan, lad(i)%weight, &
               frac(lad(i)%weight, tr), frac(lad(i)%weight, REAL(lad(i)%n_chan)), &
               lad(i)%cum
         END SELECT
      END DO

      IF (.NOT. l_reached .AND. n_full == 0) THEN
         WRITE (u, '(a,i0)') &
            '      no shell closure reaches it, so they ask for no more than the floor: ', n_wann
      ELSE
         WRITE (u, '(a,i0)') '      the shells ask for: ', n_wann
      END IF
      IF (n_drop > 0) WRITE (u, '(a,i0,a,i0,a)') '      ', n_drop, &
         ' shell(s) were discarded for not fitting the ', n_band, ' bands of the window'
      IF (n_full > 0) WRITE (u, '(a,i0,a)') '      ', n_full, &
         ' shell(s) past the cut have fuller channels, so they were carried in with it'
      IF (n_noroom > 0) WRITE (u, '(a,i0,a)') '      ', n_noroom, &
         ' shell(s) past the cut are fuller than it and stayed out for want of room'
   END SUBROUTINE proj_select_say_ladder

   !> A share of the trace, and zero rather than a division when there is no trace.
   PURE FUNCTION frac(x, tr) RESULT(f)
      REAL, INTENT(IN) :: x, tr
      REAL :: f

      f = 0.0
      IF (tr > 0.0) f = x / tr
   END FUNCTION frac

END MODULE m_wannierlib_proj_select
