!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
!>  Band velocity v_alpha = dE_n/dk_alpha (framework Class C: no new Bloch matrix
!>  element -- built entirely from the interpolated Wannier-gauge Hamiltonian).
!>
!>  Pipeline:
!>    H_W(k)      : same Wannier-gauge Hamiltonian as the band/operator drivers
!>    v_W,alpha(k') = FT[ i R_cart(alpha) H_W ]     (m_wgauge_ft: velocity variant)
!>    H(k')       = FT[ H_W ] -> diag -> E_n(k'), C(k')
!>    <v_alpha>_n = [ C^dagger v_W,alpha(k') C ]_nn   (diagonal band velocity, exact)
!>
!>  The diagonal <n|v|n> = dE_n/dk needs no gauge (Berry-connection) correction, so
!>  it is exact here. Output: the domain's 'velocity' dataset, (3, num_wann, npoints),
!>  in eV*Ang -- dE/dk comes out in eV*bohr and is converted.
!>
!>  Every rank interpolates the stretch of the domain it was given and hands its rows to
!>  the shared writer, which puts them in the file through rank 0. The R-space objects it
!>  reads are small and replicated; the k-space ones are built a block at a time and never
!>  for the whole domain, which is what keeps the cost off the number of k-points.
MODULE m_wgauge_interpolate_velocity
  USE m_juDFT
  USE m_wgauge_bands_io, ONLY: WL_BANDS_HID, t_wgauge_bands_ds, wgauge_bands_open, &
                              wgauge_bands_close
  USE m_constants, ONLY : oUnit, hartree_to_ev_const, bohr_to_angstrom_const
  USE m_types_cell
  USE m_wgauge_hamk, ONLY : t_wgauge_hgauge
  USE m_wgauge_ft, ONLY : wgauge_ft_rtok_velocity, wgauge_ft_rtok
  USE m_wgauge_interp_util, ONLY : wgauge_interp_kbatch, wgauge_rows_write
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: wgauge_interpolate_velocity
CONTAINS

  SUBROUTINE wgauge_interpolate_velocity(cell, ham_r, h_irvec, h_ndegen, h_nrpts, &
                                        aw_r, irvec, ndegen, nrpts, kfrac, hg, dgid, num_wann, &
                                        p0, np_tot, irank, isize, nper, mpicm)
    TYPE(t_cell), INTENT(IN) :: cell
    !> H(R) and its Wigner-Seitz mesh, transformed once by the caller: the derivative is
    !> taken off the same real-space Hamiltonian the bands were interpolated from, so the
    !> velocity and the energies it is written next to cannot drift apart.
    !>
    !> ON RANK 0 ONLY, because the transform that builds it is serial. It is read only
    !> where there is a stretch to interpolate, which today is rank 0 -- and that is why
    !> num_wann comes in as an argument instead of being taken from SIZE(ham_r, 1).
    COMPLEX, ALLOCATABLE, INTENT(IN) :: ham_r(:, :, :)     ! (num_wann,num_wann,h_nrpts)
    INTEGER, ALLOCATABLE, INTENT(IN) :: h_irvec(:, :), h_ndegen(:)
    INTEGER, INTENT(IN) :: h_nrpts
    COMPLEX, INTENT(IN) :: aw_r(:, :, :, :)       ! (num_wann,num_wann,nrpts,3) Berry connection A^(W)_a(R), reduced
    INTEGER, INTENT(IN) :: irvec(:, :), ndegen(:), nrpts   ! Wigner-Seitz R-mesh from the reduce
    !> THIS RANK'S stretch of the domain, and the gauge over that same stretch. Assumed
    !> shape and not allocatable, so the caller can hand over an array section: a rank
    !> with nothing to do passes an empty one and every loop below reads it as empty.
    REAL, INTENT(IN) :: kfrac(:, :)           !> (3, nloc) fractional mesh, this rank's part
    TYPE(t_wgauge_hgauge), INTENT(IN) :: hg   !> the same stretch, already diagonalized
    !> The group of the output domain, which already holds the abscissa and the band
    !> energies. This writes only its own two quantities into it. Open on rank 0 only.
    INTEGER(WL_BANDS_HID), INTENT(IN) :: dgid
    !> From the manifold, which every rank holds. Deducing it from ham_r would read an
    !> unallocated array on every rank but 0: no error, a nonsense size, and a run that
    !> stops dead in the collective write below.
    INTEGER, INTENT(IN) :: num_wann
    !> Where this rank's stretch starts in the domain, and how long the domain is. The
    !> first places the rows in the file, the second sizes the dataset: neither can be
    !> recovered from kfrac once it is only a slice.
    INTEGER, INTENT(IN) :: p0, np_tot
    INTEGER, INTENT(IN) :: irank, isize, nper, mpicm

    INTEGER :: m, n, ip, nloc, a
    INTEGER :: nkb, ib, ie, nc, jp
    TYPE(t_wgauge_bands_ds) :: dsv, dsc
    INTEGER :: ax(3), ay(3)
    LOGICAL :: l_berry
    REAL    :: de
    REAL,    ALLOCATABLE :: vrow(:, :), omega(:, :), vrows(:, :, :), orows(:, :, :)
    COMPLEX, ALLOCATABLE :: v_interp(:, :, :, :), A_interp(:, :, :, :)
    COMPLEX, ALLOCATABLE :: cvec(:, :), vc(:, :, :), Hbar(:, :, :), Abar(:, :, :), vfull(:, :, :)
    COMPLEX :: acc

    CALL timestart('wgauge_interpolate_velocity')

    nloc    = SIZE(kfrac, 2)   ! zero is legitimate: fewer points than ranks
    l_berry = (nrpts > 0 .AND. SIZE(aw_r, 1) == num_wann .AND. SIZE(aw_r, 4) == 3)

    !> The interpolated matrices are built a block of k-points at a time and read back one
    !> point at a time, so what is resident is set by the block and not by the size of the
    !> domain. The block carries v in three components, and A^(W) in three more whenever
    !> the curvature is asked for.
    nkb = MIN(MAX(1, nloc), wgauge_interp_kbatch(num_wann, MERGE(6, 3, l_berry), nper))
    ib = 1; ie = 0; nc = 0

    ! ---- project the diagonal band velocity on the bands of this stretch ----
    ALLOCATE(cvec(num_wann, num_wann), vc(num_wann, num_wann, 3), vrow(3, num_wann))
    ALLOCATE(vrows(3, num_wann, nloc))
    IF (l_berry) ALLOCATE(Hbar(num_wann, num_wann, 3), Abar(num_wann, num_wann, 3), &
                          vfull(num_wann, num_wann, 3), omega(3, num_wann), &
                          orows(3, num_wann, nloc), &
                          A_interp(num_wann, num_wann, 3, nkb))
    ax = (/ 2, 3, 1 /)   ! Omega_gamma = eps_{gamma,alpha,beta}: (Ox<-yz, Oy<-zx, Oz<-xy)
    ay = (/ 3, 1, 2 /)
    IF (irank == 0) THEN
      CALL wgauge_bands_open(dgid, 'velocity', 3, num_wann, np_tot, 'eV*Ang', dsv)
      IF (l_berry) CALL wgauge_bands_open(dgid, 'berryCurvature', 3, num_wann, np_tot, 'Ang^2', dsc)
    END IF
    DO ip = 1, nloc
      !> Refill the block when this point opens one. v = dH/dk comes off the same H(R) the
      !> caller transformed, and A^(W)_a(k') off the reduced Berry connection, both for the
      !> block only: the Fourier transform of a point does not depend on its neighbours, so
      !> blocking changes what is allocated and nothing that is computed.
      IF (MOD(ip - 1, nkb) == 0) THEN
        ib = ip; ie = MIN(ib + nkb - 1, nloc); nc = ie - ib + 1
        CALL wgauge_ft_rtok_velocity(cell, ham_r, h_irvec, h_ndegen, h_nrpts, kfrac(:, ib:ie), v_interp)
        IF (l_berry) THEN
          BLOCK
            COMPLEX, ALLOCATABLE :: a_one(:, :, :)
            DO a = 1, 3
              CALL wgauge_ft_rtok(aw_r(:, :, :, a), irvec, ndegen, nrpts, kfrac(:, ib:ie), a_one)
              A_interp(:, :, a, 1:nc) = a_one
            END DO
          END BLOCK
        END IF
      END IF
      jp = ip - ib + 1
      cvec = hg%cvec(:, :, ip)
      DO a = 1, 3
        vc(:, :, a) = MATMUL(v_interp(:, :, a, jp), cvec)         ! v_interp_a . C
      END DO
      ! ---- diagonal band velocity <n|v|n> = dE_n/dk ----
      DO m = 1, num_wann
        DO a = 1, 3
          vrow(a, m) = hartree_to_ev_const * REAL(DOT_PRODUCT(cvec(:, m), vc(:, m, a)))
        END DO
      END DO
      !> dE/dk comes out in eV*bohr and the curvature in bohr^2. Both carry a length, and
      !> this file is in angstroem, so the conversion happens where the numbers are handed
      !> over rather than being left to whoever reads them.
      vrows(:, :, ip) = bohr_to_angstrom_const*vrow

      ! ---- interband velocity matrix + Berry curvature (a.u.: v in Ha*bohr, Omega in bohr^2) ----
      IF (l_berry) THEN
        DO a = 1, 3
          Hbar(:, :, a) = MATMUL(CONJG(TRANSPOSE(cvec)), vc(:, :, a))                       ! C^dag dH/dk_a C
          Abar(:, :, a) = MATMUL(CONJG(TRANSPOSE(cvec)), MATMUL(A_interp(:, :, a, jp), cvec)) ! C^dag A^(W)_a C
        END DO
        DO a = 1, 3
          DO n = 1, num_wann
            DO m = 1, num_wann
              IF (n == m) THEN
                vfull(n, m, a) = Hbar(n, m, a)
              ELSE
                vfull(n, m, a) = Hbar(n, m, a) + CMPLX(0.0, hg%evals(n, ip) - hg%evals(m, ip)) * Abar(n, m, a)
              END IF
            END DO
          END DO
        END DO
        DO n = 1, num_wann
          DO a = 1, 3               ! a = gamma (x,y,z); curvature from the (ax,ay) plane
            acc = CMPLX(0.0, 0.0)
            DO m = 1, num_wann
              IF (m == n) CYCLE
              de = hg%evals(n, ip) - hg%evals(m, ip)
              IF (ABS(de) < 1.0e-8) CYCLE
              acc = acc + vfull(n, m, ax(a)) * vfull(m, n, ay(a)) / CMPLX(de*de, 0.0)
            END DO
            omega(a, n) = -2.0 * AIMAG(acc)
          END DO
        END DO
        orows(:, :, ip) = (bohr_to_angstrom_const**2)*omega
      END IF
    END DO
    !> COLLECTIVE, and in this order on every rank. The two datasets are written one after
    !> the other because the writer pairs a send with a receive per quantity: swapping them
    !> on one rank would not give wrong numbers, it would hang.
    CALL wgauge_rows_write(dsv, p0, vrows, irank, isize, mpicm)
    IF (l_berry) CALL wgauge_rows_write(dsc, p0, orows, irank, isize, mpicm)
    IF (irank == 0) THEN
      CALL wgauge_bands_close(dsv)
      IF (l_berry) CALL wgauge_bands_close(dsc)
      WRITE(oUnit,'(a,i0,a)') 'wannierlib velocity interpolation: '// &
        'velocity and berryCurvature written (', np_tot, ' k-points)'
    END IF
    DEALLOCATE(cvec, vc, vrow, vrows)
    IF (l_berry) DEALLOCATE(Hbar, Abar, vfull, omega, orows, A_interp)
    CALL timestop('wgauge_interpolate_velocity')
  END SUBROUTINE wgauge_interpolate_velocity

END MODULE m_wgauge_interpolate_velocity
