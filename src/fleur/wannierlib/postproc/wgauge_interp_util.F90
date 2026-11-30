!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
!>  Scaffolding shared by the Wannier-gauge interpolation drivers
!>  (m_wgauge_interpolate_ham / _op / _velocity).
!>
!>  Nothing here is operator-specific: it is the bookkeeping every driver repeats
!>  around its own loop over the interpolation mesh. The Fourier transforms
!>  themselves live in m_wgauge_ft; the k-set arrives as an argument from m_wgauge_run.
MODULE m_wgauge_interp_util
  USE m_juDFT
  USE m_types_cell
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: wgauge_kpath, wgauge_zheev_workspace, wgauge_interp_kbatch
CONTAINS

  !>  Cumulative distance along the interpolation mesh: the abscissa written as
  !>  the kdist dataset of each domain group, in the units of cell%bmat -- the
  !>  writer converts it to Angstrom^-1 on the way out.
  !>
  !>  Only a path gives this a physical meaning. On a domain that is not one -- a
  !>  plane, a grid -- the number still grows monotonically but is not a coordinate,
  !>  and no driver writes kx,ky,kz beside it, so such an output is matched to its
  !>  input kPointList by row order and by nothing else.
  SUBROUTINE wgauge_kpath(cell, kfrac, kdist)
    TYPE(t_cell), INTENT(IN) :: cell
    REAL, INTENT(IN) :: kfrac(:, :)                 ! (3, np) fractional mesh, in path order
    REAL, ALLOCATABLE, INTENT(OUT) :: kdist(:)      ! (np)

    INTEGER :: ip, np
    REAL    :: dkc(3)

    np = SIZE(kfrac, 2)
    ALLOCATE(kdist(MAX(1, np)))
    kdist = 0.0
    DO ip = 2, np
      !> (dk, bmat) and not (bmat, dk): bmat holds the reciprocal vectors as ROWS, which
      !> is the order the rest of FLEUR contracts them in. The two agree whenever amat is
      !> symmetric, which every cubic cell is -- so a film is the first case that can tell.
      dkc = MATMUL(kfrac(:, ip) - kfrac(:, ip-1), cell%bmat)
      kdist(ip) = kdist(ip-1) + SQRT(DOT_PRODUCT(dkc, dkc))
    END DO
  END SUBROUTINE wgauge_kpath

  !>  How many k-points of an output domain to interpolate at a time.
  !>
  !>  The drivers build (nw, nw, ncomp) interpolated matrices and then consume them one
  !>  k-point at a time, so the whole domain never needs to be resident. Sizing the block
  !>  by a byte budget makes the peak a property of this routine instead of a property of
  !>  the domain: a 60x60x60 grid costs the same as a band path. The cost per point grows
  !>  as the square of the number of Wannier functions, which is why the budget is spent
  !>  in points rather than fixed in them.
  INTEGER FUNCTION wgauge_interp_kbatch(nw, ncomp) RESULT(nk)
    INTEGER, INTENT(IN) :: nw, ncomp

    !> One GiB of interpolated matrices per block: long enough that a Fourier transform
    !> call still runs over many k-points, small enough to leave the node to the ranks.
    INTEGER(8), PARAMETER :: budget_bytes = 1073741824_8
    INTEGER(8), PARAMETER :: bytes_per_element = 16_8      !> default COMPLEX under -r8
    INTEGER(8) :: per_point

    per_point = INT(nw, 8)*INT(nw, 8)*INT(MAX(1, ncomp), 8)*bytes_per_element
    nk = INT(MAX(1_8, budget_bytes/MAX(1_8, per_point)))
  END FUNCTION wgauge_interp_kbatch

  !>  Allocate the zheev workspace for an n x n Hermitian problem, sized by
  !>  LAPACK own query instead of by a hardcoded rule.
  !>
  !>  jobz has to match the jobz of the solve that follows: the optimal lwork is
  !>  not the same for eigenvalues only and for eigenvectors. Meant to be called
  !>  once outside the k loop, since the size depends on n alone.
  SUBROUTINE wgauge_zheev_workspace(jobz, n, work, rwork, lwork)
    CHARACTER(LEN=1), INTENT(IN) :: jobz
    INTEGER, INTENT(IN) :: n
    COMPLEX, ALLOCATABLE, INTENT(OUT) :: work(:)
    REAL,    ALLOCATABLE, INTENT(OUT) :: rwork(:)
    INTEGER, INTENT(OUT) :: lwork

    INTEGER :: info
    COMPLEX :: wq(1)
    REAL,    ALLOCATABLE :: evals(:)
    COMPLEX, ALLOCATABLE :: a(:, :)

    !> The query does not read a or evals, but LAPACK still expects arrays of the
    !> declared shape, so they are allocated here rather than faked.
    ALLOCATE(rwork(MAX(1, 3*n - 2)), evals(MAX(1, n)), a(MAX(1, n), MAX(1, n)))
    CALL zheev(jobz, "U", n, a, MAX(1, n), evals, wq, -1, rwork, info)
    IF (info /= 0) CALL juDFT_error("zheev workspace query failed", calledby="wgauge_zheev_workspace")
    lwork = MAX(1, NINT(REAL(wq(1))))
    ALLOCATE(work(lwork))
  END SUBROUTINE wgauge_zheev_workspace

END MODULE m_wgauge_interp_util
