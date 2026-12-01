!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
!>  Operator-agnostic Wannier-gauge interpolation driver (framework Class A/B/C).
!>
!>  Given the Bloch-basis operator matrices O0_alpha(k) (nb x nb, alpha=1..ncomp),
!>  it does the shared pipeline for ANY operator:
!>    O_W,alpha(k) = V^dagger O0_alpha(k) V ,   V = U_dis U
!>    O_alpha(k')  = FT[ O_W,alpha ]            (shared core m_wgauge_ft)
!>    <O_alpha>_n(k') = [ C^dagger O_alpha(k') C ]_nn
!>
!>  E_n(k') and C(k') arrive already built, shared with every other driver of the same
!>  domain: the expectation values written here are projected on the same eigenvectors the
!>  band file carries, and cannot disagree with it.
!>  and writes <outfile>.dat: kdist, [ E_n(eV), <O_1>_n, ..., <O_ncomp>_n ] per band.
!>
!>  A new operator only supplies its O0(k) (a provider) and calls this with the
!>  right ncomp/outfile -- steps above are never rewritten.
!>
!>  Both halves run on every rank: the Bloch -> real-space reduce as it always did, and
!>  now the R -> k' interpolation too, each rank over the stretch of the domain it was
!>  given. The rows go into the file through the shared writer.
MODULE m_wgauge_interpolate_op
  USE m_juDFT
  USE m_wgauge_bands_io, ONLY: WL_BANDS_HID, t_wgauge_bands_ds, wgauge_bands_open, &
                              wgauge_bands_close
  USE m_constants, ONLY : oUnit
  USE m_types_cell
  USE m_types_kpts
  USE m_types_wgauge_manifold, ONLY: t_wgauge_manifold
  USE m_wgauge_hamk, ONLY : t_wgauge_hgauge
  USE m_wgauge_ft, ONLY : wgauge_ft_to_real_reduce, wgauge_ft_rtok
  USE m_wgauge_interp_util, ONLY : wgauge_interp_kbatch, wgauge_rows_write
#ifdef CPP_MPI
  USE mpi
#endif
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: wgauge_interpolate_operator
CONTAINS

  SUBROUTINE wgauge_interpolate_operator(this, cell, kpts, u_matrix, u_opt, o0_loc, gk_loc, &
                                        ncomp, kfrac, hg, dgid, dsname, units, p0, np_tot, &
                                        irank, isize, nper, mpicm, bound, &
                                        scale)
    TYPE(t_wgauge_manifold), INTENT(IN) :: this
    TYPE(t_cell), INTENT(IN) :: cell
    TYPE(t_kpts), INTENT(IN) :: kpts
    COMPLEX, INTENT(IN) :: u_matrix(:, :, :)      ! (num_wann, num_wann, nk)  MLWF gauge (full mesh)
    COMPLEX, INTENT(IN) :: u_opt(:, :, :)         ! (num_bands, num_wann, nk) disentangled (full mesh)
    COMPLEX, INTENT(IN) :: o0_loc(:, :, :, :)     ! (num_bands, num_bands, ncomp, nk_loc) this rank's Bloch slice
    INTEGER, INTENT(IN) :: gk_loc(:)              ! (nk_loc) global k index of each slice entry
    INTEGER, INTENT(IN) :: ncomp
    TYPE(t_wgauge_hgauge), INTENT(IN) :: hg   !> the domain's bands, already diagonalized
    !> The group of the output domain, the name this quantity takes as a dataset inside
    !> it, and what its numbers are in. The name and the unit come from the caller for the
    !> same reason ncomp does: this driver serves every operator and knows none of them.
    INTEGER(WL_BANDS_HID), INTENT(IN) :: dgid
    CHARACTER(LEN=*), INTENT(IN) :: dsname, units
    !> THIS RANK'S stretch of the domain's k-set, decided by the caller. Assumed shape
    !> and not allocatable, so an array section can be handed over; a rank with nothing
    !> to do passes an empty one and the loop below reads it as empty.
    REAL, INTENT(IN) :: kfrac(:, :)                       !> (3, nloc) fractional mesh
    !> Where this rank's stretch starts in the domain, and how long the domain is: the
    !> first places the rows in the file, the second sizes the dataset. Neither survives
    !> in kfrac once that is only a slice.
    INTEGER, INTENT(IN) :: p0, np_tot
    INTEGER, INTENT(IN) :: irank, isize, nper, mpicm
    !> The physical bound on <O>, for the operators that have one: |<sigma>| <= 1. Checked
    !> and warned about, not enforced. Without this line an overshoot passes unnoticed: the
    !> file is written, the bands are good, and only the operator lies.
    !>
    !> Wannier interpolation is exact ON the coarse mesh whatever O(R) looks like, and
    !> between its points only as good as the decay of O(R). The gauge is chosen to make
    !> H(R) short-ranged; nothing asks the same of any other operator. Measured on bcc Fe
    !> relative to R=0 and out to 14 Ang: |H(R)| falls to 1.1e-4 while |S(R)| flattens at
    !> 5e-2, ~450x larger. Refining the coarse mesh does not converge it -- max |<sigma>|
    !> reads 1.62, 1.55, 1.42, 1.66, 1.65 for 8^3..16^3, no trend -- and MDRS cannot help,
    !> since it reselects replicas rather than making the coefficients decay.
    !>
    !> Without SOC the same run is exact: spin commutes with H, every Wannier function is a
    !> pure spinor, S_z(R) is a single delta at R=0 and |<sigma>| comes out 1.000000. The
    !> non-decaying weight is there too, but it sits in the transverse spin-flip block that
    !> no band expectation value sees. SOC mixes the sectors and lets it through, so it
    !> unmasks the tail rather than creating it.
    !>
    !> So the useful question before trusting an interpolated operator is not the mesh but:
    !> does its O(R) decay? Integrated quantities survive anyway (the spin moment comes out
    !> at 2.252 against 2.254 on the converged coarse mesh); pointwise values do not.
    REAL, INTENT(IN), OPTIONAL :: bound
    !> What the raw expectation value has to be multiplied by to be in `units`. The
    !> operators reach here in whatever the matrix elements were built in, so the
    !> caller that names the unit is the one that has to supply the factor -- an
    !> energy is written in eV like the bands, while <sigma> and <L> are already in
    !> their own natural units and take the default.
    REAL, INTENT(IN), OPTIONAL :: scale

    INTEGER :: num_wann, num_bands, m, ip, nloc, a
    INTEGER :: nkb, ib, ie, nc, jp, ierr
    TYPE(t_wgauge_bands_ds) :: ds
    INTEGER :: nkl, kl, nrpts
    REAL    :: omax
    REAL,    ALLOCATABLE :: oexp(:), orow(:, :), orows(:, :, :)
    REAL :: sc
    COMPLEX, ALLOCATABLE :: o_interp(:, :, :, :)
    COMPLEX, ALLOCATABLE :: vloc(:, :, :), tmp(:, :), oc(:, :, :)
    COMPLEX, ALLOCATABLE :: ow_loc(:, :, :, :), o_r(:, :, :, :), o1(:, :, :)
    INTEGER, ALLOCATABLE :: irvec(:, :), ndegen(:)

    num_wann  = this%num_wann
    num_bands = this%num_bands
    CALL timestart('wgauge_interpolate_operator')

    ! ---- PHASE A (ALL ranks): O_W,alpha(k) = V(gk)^dagger O0_alpha V(gk) on this rank's k-slice,
    !      then coarse -> real space O_alpha(R) via the distributed FT-reduce (collective). ----
    nkl = SIZE(gk_loc)
    ALLOCATE(vloc(num_bands, num_wann, MAX(1, nkl)), source=CMPLX(0.0, 0.0))
    DO kl = 1, nkl
      vloc(:, :, kl) = MATMUL(u_opt(:, :, gk_loc(kl)), u_matrix(:, :, gk_loc(kl)))
    END DO
    ALLOCATE(ow_loc(num_wann, num_wann, ncomp, MAX(1, nkl)), source=CMPLX(0.0, 0.0))
    ALLOCATE(tmp(num_bands, num_wann))
    DO kl = 1, nkl
      DO a = 1, ncomp
        tmp = MATMUL(o0_loc(:, :, a, kl), vloc(:, :, kl))
        ow_loc(:, :, a, kl) = MATMUL(CONJG(TRANSPOSE(vloc(:, :, kl))), tmp)
      END DO
    END DO
    DEALLOCATE(tmp, vloc)
    DO a = 1, ncomp
      CALL wgauge_ft_to_real_reduce(cell, kpts, ow_loc(:, :, a, :), gk_loc, mpicm, o1, irvec, ndegen, nrpts)
      IF (a == 1) ALLOCATE(o_r(num_wann, num_wann, nrpts, ncomp))
      o_r(:, :, :, a) = o1; DEALLOCATE(o1)
    END DO
    DEALLOCATE(ow_loc)

    ! ---- PHASE B (ALL ranks): R -> this rank's stretch of the fine mesh, projected ----
    nloc = SIZE(kfrac, 2)   ! zero is legitimate: fewer points than ranks

    !> The operator is taken R -> k' a block of k-points at a time and read back one point
    !> at a time, so what is resident is set by the block and not by the size of the domain.
    nkb = MIN(MAX(1, nloc), wgauge_interp_kbatch(num_wann, ncomp, nper))
    ib = 1; ie = 0; nc = 0
    ALLOCATE(o_interp(num_wann, num_wann, ncomp, nkb))

    ! ---- project the operator on the bands of this stretch ----
    ALLOCATE(oc(num_wann, num_wann, ncomp), oexp(ncomp), orow(ncomp, num_wann))
    ALLOCATE(orows(ncomp, num_wann, nloc))

    omax = 0.0
    sc = 1.0
    IF (PRESENT(scale)) sc = scale
    IF (irank == 0) CALL wgauge_bands_open(dgid, TRIM(dsname), ncomp, num_wann, np_tot, TRIM(units), ds)
    DO ip = 1, nloc
      !> Refill the block when this point opens one. O_alpha(R) is already assembled by the
      !> distributed reduce above, and the transform of a point does not depend on its
      !> neighbours, so blocking changes what is allocated and nothing that is computed.
      IF (MOD(ip - 1, nkb) == 0) THEN
        ib = ip; ie = MIN(ib + nkb - 1, nloc); nc = ie - ib + 1
        BLOCK
          COMPLEX, ALLOCATABLE :: o_one(:, :, :)
          DO a = 1, ncomp
            CALL wgauge_ft_rtok(o_r(:, :, :, a), irvec, ndegen, nrpts, kfrac(:, ib:ie), o_one)
            o_interp(:, :, a, 1:nc) = o_one
          END DO
        END BLOCK
      END IF
      jp = ip - ib + 1
      DO a = 1, ncomp
        oc(:, :, a) = MATMUL(o_interp(:, :, a, jp), hg%cvec(:, :, ip))
      END DO
      DO m = 1, num_wann
        DO a = 1, ncomp
          oexp(a) = REAL(DOT_PRODUCT(hg%cvec(:, m, ip), oc(:, m, a)))
        END DO
        !> Scaled before omax, so that the maximum reported in the log and the numbers
        !> written to the file are in the same unit; the bound on <sigma> still holds
        !> because its scale is one.
        oexp(:) = sc*oexp(:)
        omax = MAX(omax, SQRT(SUM(oexp(:)**2)))
        orow(:, m) = oexp(:)
      END DO
      orows(:, :, ip) = orow
    END DO
    !> COLLECTIVE.
    CALL wgauge_rows_write(ds, p0, orows, irank, isize, mpicm)
    IF (irank == 0) CALL wgauge_bands_close(ds)
    IF (ALLOCATED(o_r)) DEALLOCATE(o_r)
    IF (ALLOCATED(irvec)) DEALLOCATE(irvec, ndegen)
    DEALLOCATE(o_interp, oc, oexp, orow, orows)
#ifdef CPP_MPI
    !> The maximum has to be taken over the WHOLE domain and each rank only saw its own
    !> stretch, so without this the bound below would be checked against a fraction of the
    !> points and an overshoot somewhere else would go unreported.
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, omax, 1, MPI_DOUBLE_PRECISION, MPI_MAX, mpicm, ierr)
#endif
    IF (irank /= 0) THEN
      CALL timestop('wgauge_interpolate_operator'); RETURN
    END IF
    WRITE(oUnit,'(a,es12.5)') 'wannierlib operator interpolation: max |<O>| over the domain = ', omax
    IF (PRESENT(bound)) THEN
      IF (omax > bound*(1.0 + 1.0e-6)) THEN
        WRITE(oUnit,'(a,es12.5,a,es12.5,a)') &
          'wannierlib operator interpolation: WARNING max |<O>| = ', omax, &
          ' exceeds the physical bound ', bound, &
          ' -- the interpolation overshoots where the operator is not smooth in k;'
        WRITE(oUnit,'(a)') &
          '   the values ON the coarse mesh do respect it. Do not trust pointwise values.'
      END IF
    END IF
    WRITE(oUnit,'(a,i0,a)') 'wannierlib operator interpolation: wrote '// &
      TRIM(dsname)//' (', np_tot, ' k-points)'
    CALL timestop('wgauge_interpolate_operator')
  END SUBROUTINE wgauge_interpolate_operator

END MODULE m_wgauge_interpolate_op
