!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------

!> Do the Wannier centres sit on an orbit of the space group?
!>
!> A localised basis that respects the crystal has centres that map onto each other under
!> the group: for every centre x_i and every operation {R|t} there is a centre x_j with
!>
!>    x_j  ==  R x_i + t   (mod a lattice vector)        and   spread_j == spread_i
!>
!> Centres that fail this are the one signal we have for an outer window that reached too
!> far. Measured on fcc Pt, num_wann 9, frozen window fixed: at 18 and 28 bands the centres
!> sit on their orbit, at 38 they do not, while Omega_I keeps falling the whole way. So the
!> functional does not see it, and nothing cheaper does either -- four local criteria for
!> numBands were tried and measured dead: the band gap between spans, the decay of
!> muffin-tin weight per band, the symmetry of the disentangled subspace, and the same-k
!> band gap in two versions. Hence a detector rather than a derivation.
!>
!> WHY THIS CANNOT QUIETLY MEASURE NOTHING. Two contractions are needed and neither is
!> settled by the type: which index of amat carries a lattice vector, and which side bmat
!> has to be applied on to undo it. Both are DETERMINED here from the data rather than
!> assumed, because in a cubic cell amat is symmetric, both contractions agree, and a wrong
!> choice is invisible. How {R|t} acts on a position is NOT in doubt and is not measured:
!> the tree applies it as MATMUL(mrot, taual) + tau, in mapatom, types_hybinp, cdnovlp and
!> rotate_forces alike. The whole test is then run first on the ATOM POSITIONS, which are an
!> orbit of the space group by construction. If the atoms fail, the conventions are wrong and this reports that and
!> gives no verdict on the centres. A previous diagnostic in this directory printed
!> "symmetric, 0.0000E+00" for every case including a known broken one, because it compared
!> each k point only with itself; the atom control is here so that cannot happen again.
!>
!> Diagnostic only: it reports and returns, and never stops a run that worked.
MODULE m_wannierlib_centre_orbit
   USE m_juDFT
   USE m_constants
   USE m_types_sym
   USE m_types_cell
   USE m_types_atoms
   USE m_types_wannierlib
   USE m_wannierlib_w90_adapter, ONLY: gauge_centres

   IMPLICIT NONE
   PRIVATE

   !> Two points are the same site below this, in internal coordinates. Set from the
   !> measurement rather than guessed: on fcc Pt with 9 Wannier functions the centres that
   !> sit on their orbit leave 2.7e-4, which is the convergence noise of the centres
   !> themselves (two partners come out as 0.687382 and 0.687418 Angstrom), while the
   !> broken case leaves 2.3e-1. Three orders of magnitude apart, so anything in between
   !> separates them; this sits 40x above the noise and 20x below the break.
   REAL, PARAMETER :: TOL_SITE = 1.0e-2

   !> Two spreads are the same below this, in Angstrom^2. Symmetry-related functions come
   !> out equal to many digits; a real difference in our cases is tenths.
   REAL, PARAMETER :: TOL_SPREAD = 1.0e-3

   PUBLIC :: wannierlib_centre_orbit

CONTAINS

   SUBROUTINE wannierlib_centre_orbit(this, sym, cell, atoms, irank)
      TYPE(t_wannierlib_wannierize), INTENT(IN) :: this
      TYPE(t_sym),                   INTENT(IN) :: sym
      TYPE(t_cell),                  INTENT(IN) :: cell
      TYPE(t_atoms),                 INTENT(IN) :: atoms
      INTEGER,                       INTENT(IN) :: irank

      INTEGER :: nw, iw, iconv, ibmat, n_bad, n_pair, iw_worst, op_worst
      REAL    :: worst, d_at, d_scale, e(3), a_iw(3)
      REAL,    ALLOCATABLE :: cen(:, :), spr(:), xint(:, :), xat(:, :)

      IF (irank /= 0) RETURN

      !> EVERY WAY OUT OF HERE SAYS SO, so the header goes first. A silent return reads in
      !> the log exactly like a test that was never reached, and that is how this went
      !> unnoticed on Mn3Sn: non-collinear order with SOC leaves the identity alone in the
      !> group, the test became vacuous, and not a line was written.
      WRITE (oUnit, '(/,a)') '  do the Wannier centres sit on an orbit of the space group?'

      nw = this%num_wann
      IF (nw < 2) THEN
         WRITE (oUnit, '(a,i0,a)') '    not run: ', nw, ' Wannier function here, so there is '// &
            'nothing for an operation to map it onto.'
         RETURN
      END IF
      IF (.NOT. ALLOCATED(sym%mrot) .OR. .NOT. ALLOCATED(sym%tau) .OR. &
          .NOT. ALLOCATED(atoms%pos) .OR. .NOT. ALLOCATED(atoms%taual) .OR. atoms%nat < 1) THEN
         WRITE (oUnit, '(a)') '    not run: the symmetry or the atom positions are not available here.'
         RETURN
      END IF
      IF (sym%nop < 2) THEN
         WRITE (oUnit, '(a)') '    not run: the group kept here is the identity alone, so every centre'
         WRITE (oUnit, '(a)') '    is its own image and the test cannot fail. Non-collinear order with'
         WRITE (oUnit, '(a)') '    SOC does this -- the spins lower what FLEUR keeps -- and it is the'
         WRITE (oUnit, '(a)') '    case where a verdict would be worth most. There is none to give.'
         WRITE (oUnit, '(a)') '    Nothing is wrong with the run.'
         RETURN
      END IF

      !> THE CONTROL, FIRST. Which way amat contracts is decided by reproducing taual from
      !> pos, and then the atoms are put through the very test the centres will face.
      !> A scale control first, because the atom control below cannot see one: with a
      !> single atom at the origin it compares 0 with 0 and passes whatever the units are.
      !> A lattice vector must come back as a unit vector in internal coordinates, and that
      !> fails the moment the scale is wrong.
      ALLOCATE (xat(3, atoms%nat))
      iconv = amat_convention(cell, atoms, d_at)
      ibmat = 0
      d_scale = -1.0
      IF (iconv /= 0) THEN
         ibmat = bmat_convention(cell, iconv, d_scale)
         WRITE (oUnit, '(a,i0,a,i0)') '    contractions measured: amat ', iconv, ', bmat ', ibmat
         WRITE (oUnit, '(a,es11.3)') '    control on the scale : a lattice vector comes back '// &
            'off a unit vector by ', d_scale
      END IF
      IF (iconv == 0 .OR. ibmat == 0) THEN
         !> Both residuals, because each control rejects on its own and naming only one
         !> of them points at the wrong cause: a scale that is off prints a taual residual
         !> of zero, which reads as though the contraction were what failed.
         WRITE (oUnit, '(a)') '    not run: the coordinate conventions here do not check out.'
         WRITE (oUnit, '(a,es11.3)') '      taual from pos, best of the two contractions : ', d_at
         IF (d_scale >= 0.0) &
            WRITE (oUnit, '(a,es11.3)') '      a lattice vector off a unit vector           : ', d_scale
         WRITE (oUnit, '(a)') '    so the coordinates here cannot be trusted and no verdict is given.'
         WRITE (oUnit, '(a)') '    Nothing is wrong with the run.'
         DEALLOCATE (xat)
         RETURN
      END IF
      DO iw = 1, atoms%nat
         xat(:, iw) = to_internal(atoms%pos(:, iw), cell, ibmat)
      END DO
      CALL orbit_test(xat, sym, n_bad, n_pair, worst, iw_worst, op_worst)
      WRITE (oUnit, '(a,i0,a,i0,a,es11.3)') '    control on the atoms : ', n_bad, ' of ', &
         n_pair, ' pairs off their orbit, worst distance ', worst
      IF (n_bad > 0) THEN
         WRITE (oUnit, '(a)') '    THE CONTROL FAILED. The atoms ARE an orbit of the group by'
         WRITE (oUnit, '(a)') '    construction, so this means the conventions used here are wrong,'
         WRITE (oUnit, '(a)') '    not that the crystal is. No verdict on the centres. Nothing is'
         WRITE (oUnit, '(a)') '    wrong with the run.'
         DEALLOCATE (xat)
         RETURN
      END IF
      WRITE (oUnit, '(a)') '    the control passes, so the test below measures what it claims'
      DEALLOCATE (xat)

      !> Now the centres. They come back in Bohr, cartesian.
      ALLOCATE (cen(3, nw), spr(nw), xint(3, nw))
      cen = 0.0; spr = 0.0
      CALL gauge_centres(cen, spr)
      !> Whether Wannier90 answered at all is read off the SPREADS, not the centres.
      !> Centres that are all zero are also the right answer for a crystal whose Wannier
      !> functions all sit on an atom at the origin, and keying on them would decline to
      !> measure the most symmetric case there is. A spread cannot be zero -- it is
      !> <r^2> - <r>^2 of a normalised function -- so zero there can only be the value
      !> set on the line above, which is what an absent call leaves behind.
      IF (ALL(spr <= 0.0)) THEN
         WRITE (oUnit, '(a)') '    not run: Wannier90 returned no spreads (called too early?)'
         DEALLOCATE (cen, spr, xint)
         RETURN
      END IF
      !> Wannier90 is given the lattice in Angstrom -- wannierlib_w90_adapter line 114,
      !> w90_set_option('unit_cell_cart', bohr_to_angstrom_const*cell%amat) -- and hands the
      !> centres back in the same unit, with no conversion on the way out. amat here is in
      !> Bohr, so the centres have to come back to Bohr before they are resolved against it.
      DO iw = 1, nw
         xint(:, iw) = to_internal(cen(:, iw) / bohr_to_angstrom_const, cell, ibmat)
      END DO

      CALL orbit_test(xint, sym, n_bad, n_pair, worst, iw_worst, op_worst, spr)

      WRITE (oUnit, '(a,i0,a,i0,a)') '    pairs checked        : ', n_pair, '  (', nw, &
         ' centres by the operations of the group)'
      WRITE (oUnit, '(a,es11.3)')    '    worst distance to an orbit partner : ', worst
      WRITE (oUnit, '(a,es11.3)')    '    counted as off orbit above         : ', TOL_SITE
      WRITE (oUnit, '(a,i0)')        '    pairs off their orbit              : ', n_bad
      IF (n_bad > 0) THEN
         WRITE (oUnit, '(a,i0,a,i0)') '      worst at Wannier function ', iw_worst, &
            ', operation ', op_worst
         WRITE (oUnit, '(a)') '    THE CENTRES ARE OFF THEIR ORBIT. The outer window is reaching'
         WRITE (oUnit, '(a)') '    past what the trial functions can pin: lower numBands, or narrow'
         WRITE (oUnit, '(a)') '    disWinMax. Omega may well keep improving while this is true, so'
         WRITE (oUnit, '(a)') '    the functional will not tell you.'
      ELSE
         WRITE (oUnit, '(a)') '    the centres sit on an orbit of the group'
      END IF

      DEALLOCATE (cen, spr, xint)
   END SUBROUTINE wannierlib_centre_orbit

   !> For every point and every operation, is there a partner the operation sends it to?
   !> When spreads are given they must match too, which is what separates a genuine orbit
   !> from a set of points that merely happens to be closed.
   SUBROUTINE orbit_test(x, sym, n_bad, n_pair, worst, i_worst, op_worst, spread)
      REAL,        INTENT(IN)  :: x(:, :)
      TYPE(t_sym), INTENT(IN)  :: sym
      INTEGER,     INTENT(OUT) :: n_bad, n_pair, i_worst, op_worst
      REAL,        INTENT(OUT) :: worst
      REAL, OPTIONAL, INTENT(IN) :: spread(:)

      INTEGER :: n, i, j, iop
      REAL    :: xr(3), d(3), dist, best

      n = SIZE(x, 2)
      n_bad = 0; n_pair = 0; worst = 0.0; i_worst = 0; op_worst = 0
      DO i = 1, n
         DO iop = 1, sym%nop
            xr = MATMUL(REAL(sym%mrot(:, :, iop)), x(:, i)) + sym%tau(:, iop)
            best = HUGE(1.0)
            DO j = 1, n
               d = xr - x(:, j)
               d = d - ANINT(d)                  ! same site up to a lattice vector
               dist = SQRT(SUM(d**2))
               IF (PRESENT(spread)) THEN
                  IF (ABS(spread(j) - spread(i)) > TOL_SPREAD) CYCLE
               END IF
               best = MIN(best, dist)
            END DO
            n_pair = n_pair + 1
            IF (best > worst) THEN
               worst = best; i_worst = i; op_worst = iop
            END IF
            IF (best > TOL_SITE) n_bad = n_bad + 1
         END DO
      END DO
   END SUBROUTINE orbit_test

   !> Which way amat contracts, decided by reproducing taual from pos. Returns 1 for
   !> MATMUL(amat, x), 2 for MATMUL(x, amat), 0 when neither works.
   FUNCTION amat_convention(cell, atoms, worst) RESULT(iconv)
      TYPE(t_cell),  INTENT(IN)  :: cell
      TYPE(t_atoms), INTENT(IN)  :: atoms
      REAL,          INTENT(OUT) :: worst
      INTEGER :: iconv, n, ic
      REAL    :: w(2), r(3)

      w = 0.0
      DO ic = 1, 2
         DO n = 1, atoms%nat
            IF (ic == 1) THEN
               r = MATMUL(cell%amat, atoms%taual(:, n))
            ELSE
               r = MATMUL(atoms%taual(:, n), cell%amat)
            END IF
            w(ic) = MAX(w(ic), MAXVAL(ABS(r - atoms%pos(:, n))))
         END DO
      END DO
      worst = MINVAL(w)
      iconv = 0
      IF (worst < 1.0e-6) iconv = MINLOC(w, DIM=1)
   END FUNCTION amat_convention

   !> Which side bmat has to be applied on to undo the amat contraction, decided by sending
   !> each lattice vector back to its own unit vector. Returns 1 for MATMUL(r, bmat), 2 for
   !> MATMUL(bmat, r), 0 when neither does it.
   !>
   !> Measured rather than read off, because the two agree whenever amat is symmetric, which
   !> every cubic cell here is: fcc, bcc and diamond all pass on either side. In a hexagonal
   !> cell they do not agree, and the wrong side leaves a lattice vector 1.366 away from its
   !> unit vector -- which is what MnTe and graphene printed, where this module then gave no
   !> verdict at all.
   FUNCTION bmat_convention(cell, iconv, worst) RESULT(ibm)
      TYPE(t_cell), INTENT(IN)  :: cell
      INTEGER,      INTENT(IN)  :: iconv
      REAL,         INTENT(OUT) :: worst
      INTEGER :: ibm, ic, iw
      REAL    :: w(2), e(3), a_iw(3)

      w = 0.0
      DO ic = 1, 2
         DO iw = 1, 3
            e = 0.0; e(iw) = 1.0
            !> The lattice vector itself: amat carries them in its columns for iconv 1 and
            !> in its rows for iconv 2.
            a_iw = MERGE(cell%amat(:, iw), cell%amat(iw, :), iconv == 1)
            w(ic) = MAX(w(ic), MAXVAL(ABS(to_internal(a_iw, cell, ic) - e)))
         END DO
      END DO
      worst = MINVAL(w)
      ibm = 0
      IF (worst < 1.0e-6) ibm = MINLOC(w, DIM=1)
   END FUNCTION bmat_convention

   !> A cartesian position in internal coordinates, by the bmat contraction measured above.
   PURE FUNCTION to_internal(r, cell, ibm) RESULT(x)
      REAL,         INTENT(IN) :: r(3)
      TYPE(t_cell), INTENT(IN) :: cell
      INTEGER,      INTENT(IN) :: ibm
      REAL :: x(3)

      !> bmat is inv3(amat) times 2*pi, which is an inverse of amat up to a transpose that
      !> this does not assume: bmat_convention picks the side from the lattice vectors.
      IF (ibm == 1) THEN
         x = MATMUL(r, cell%bmat) / tpi_const
      ELSE
         x = MATMUL(cell%bmat, r) / tpi_const
      END IF
   END FUNCTION to_internal

END MODULE m_wannierlib_centre_orbit
