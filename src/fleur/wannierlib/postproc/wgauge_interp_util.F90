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
  USE m_wgauge_bands_io, ONLY : t_wgauge_bands_ds, wgauge_bands_comp
#ifdef CPP_MPI
  USE mpi
#endif
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: wgauge_kpath, wgauge_zheev_workspace, wgauge_interp_kbatch, wgauge_interp_krange
  PUBLIC :: wgauge_rows_write, wgauge_evals_gather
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

  !>  The stretch of an output domain this rank owns.
  !>
  !>  The domain is cut into isize contiguous pieces, the first MOD(np, isize) of them one
  !>  point longer. Contiguous and not round-robin because every consumer walks its points
  !>  in order and hands the Fourier transform an array section of them: a stride would
  !>  turn that section into a copy.
  !>
  !>  A rank with nothing to do gets p1 < p0, which every loop reads as an empty range.
  !>  That is not an edge case to be avoided: a domain with fewer points than there are
  !>  ranks is the ordinary situation in the test cases, where a mesh has eight points.
  SUBROUTINE wgauge_interp_krange(np, isize, irank, p0, p1)
    INTEGER, INTENT(IN)  :: np, isize, irank
    INTEGER, INTENT(OUT) :: p0, p1

    INTEGER :: base, rest, ns

    ns   = MAX(1, isize)
    base = np/ns
    rest = MOD(np, ns)
    p0 = irank*base + MIN(irank, rest) + 1
    p1 = p0 + base - 1
    IF (irank < rest) p1 = p1 + 1
  END SUBROUTINE wgauge_interp_krange

  !>  How many k-points of an output domain to interpolate at a time.
  !>
  !>  The drivers build (nw, nw, ncomp) interpolated matrices and then consume them one
  !>  k-point at a time, so the whole domain never needs to be resident. Sizing the block
  !>  by a byte budget makes the peak a property of this routine instead of a property of
  !>  the domain: a 60x60x60 grid costs the same as a band path. The cost per point grows
  !>  as the square of the number of Wannier functions, which is why the budget is spent
  !>  in points rather than fixed in them.
  !>  The budget is per NODE and not per rank. Once every rank interpolates its own
  !>  stretch they all want a block at the same time, so a fixed per-rank budget would
  !>  multiply the node's bill by the number of ranks on it -- the opposite of the point.
  !>  Dividing costs nothing: the Fourier work is the same whatever the block size, only
  !>  the outer loop goes round more often.
  INTEGER FUNCTION wgauge_interp_kbatch(nw, ncomp, nper) RESULT(nk)
    INTEGER, INTENT(IN) :: nw, ncomp
    INTEGER, INTENT(IN) :: nper            !> ranks sharing this node (1 without MPI)

    !> One GiB of interpolated matrices per NODE per block: long enough that a Fourier
    !> transform call still runs over many k-points, small enough to leave the node room.
    INTEGER(8), PARAMETER :: node_budget_bytes = 1073741824_8
    INTEGER(8), PARAMETER :: bytes_per_element = 16_8      !> default COMPLEX under -r8
    INTEGER(8) :: per_point, share

    per_point = INT(nw, 8)*INT(nw, 8)*INT(MAX(1, ncomp), 8)*bytes_per_element
    share     = node_budget_bytes/INT(MAX(1, nper), 8)
    !> At least one point: a block has to hold the point being computed, whatever the
    !> budget says. With 76 Wannier functions and six components that floor is 554 kB.
    nk = INT(MAX(1_8, share/MAX(1_8, per_point)))
  END FUNCTION wgauge_interp_kbatch

  !>  The band energies, held in per-rank stretches, gathered whole onto rank 0.
  !>
  !>  Only the energies come through here and never the eigenvectors: evals is nw numbers
  !>  per k-point and cvec is nw*nw, so this costs 1/nw of what distributing the gauge
  !>  saves. The domain's own group wants the energies of the whole domain in one write,
  !>  and that is the one place a whole-domain array is still worth paying for.
  !>
  !>  The abscissa does NOT come through here. wgauge_kpath accumulates arc length from
  !>  its first point, so a stretch starts its own abscissa at zero and gathering the
  !>  stretches would give a sawtooth. Rank 0 computes that one from the whole mesh.
  SUBROUTINE wgauge_evals_gather(nw, np, loc, full, irank, isize, mpicm)
    INTEGER, INTENT(IN) :: nw, np
    REAL,    INTENT(IN) :: loc(:, :)                 !> (nw, nloc) this rank's stretch
    REAL, ALLOCATABLE, INTENT(OUT) :: full(:, :)     !> (nw, np) on rank 0, (nw, 0) elsewhere
    INTEGER, INTENT(IN) :: irank, isize, mpicm

    INTEGER :: r, ierr
    INTEGER, ALLOCATABLE :: cnt(:), dsp(:)

    IF (irank == 0) THEN
      ALLOCATE(full(nw, np))
    ELSE
      ALLOCATE(full(nw, 0))     !> never read; allocated because it is a receive buffer
    END IF
#ifdef CPP_MPI
    !> Each rank STATES how long its stretch is, and the displacements are the running sum
    !> of what came back. Recomputing the split here instead would work only as long as two
    !> places agreed about it, and that disagreement is silent: the energies land under the
    !> wrong k-points with no error anywhere. This is how orbitrans builds the same thing
    !> (MPI_divider cuts the mesh, then an MPI_GATHER of each rank's length fills
    !> SENDCOUNTS), and it cannot drift because nothing is computed twice.
    !>
    !> The one assumption left is that the stretches are contiguous and in rank order,
    !> which is what wgauge_interp_krange gives.
    ALLOCATE(cnt(MAX(1, isize)), dsp(MAX(1, isize)))
    CALL MPI_ALLGATHER(nw*SIZE(loc, 2), 1, MPI_INTEGER, cnt, 1, MPI_INTEGER, mpicm, ierr)
    dsp(1) = 0
    DO r = 2, isize
      dsp(r) = dsp(r - 1) + cnt(r - 1)
    END DO
    CALL MPI_GATHERV(loc, nw*SIZE(loc, 2), MPI_DOUBLE_PRECISION, &
                     full, cnt, dsp, MPI_DOUBLE_PRECISION, 0, mpicm, ierr)
    DEALLOCATE(cnt, dsp)
#else
    full = loc
#endif
  END SUBROUTINE wgauge_evals_gather

  !>  One quantity's rows for a stretch of an output domain, written through the domain's
  !>  dataset.
  !>
  !>  Every rank fills the stretch it owns and hands it over here; rank 0 writes its own
  !>  and then takes the others' in turn, so what the writer holds at any moment is one
  !>  rank's share and never the whole domain. The dataset handle means something only on
  !>  rank 0, which is the only rank that opened it.
  !>
  !>  COLLECTIVE: every rank of the communicator calls this, for the same quantities in
  !>  the same order. A rank that skips one leaves a send with no receive, and the run
  !>  does not fail -- it stops dead, which is the hardest kind of bug to find here.
  SUBROUTINE wgauge_rows_write(ds, p0, rows, irank, isize, mpicm)
    TYPE(t_wgauge_bands_ds), INTENT(IN) :: ds
    INTEGER, INTENT(IN) :: p0              !> global index of the first row held here
    REAL,    INTENT(IN) :: rows(:, :, :)   !> (ncomp, nw, nloc) this rank's stretch
    INTEGER, INTENT(IN) :: irank, isize, mpicm

    INTEGER :: nloc, jp, src, ierr, hdr(4)
    REAL, ALLOCATABLE :: buf(:, :, :)
#ifdef CPP_MPI
    INTEGER :: stat(MPI_STATUS_SIZE)
#endif

    nloc = SIZE(rows, 3)
    IF (irank == 0) THEN
      DO jp = 1, nloc
        CALL wgauge_bands_comp(ds, p0 + jp - 1, rows(:, :, jp))
      END DO
#ifdef CPP_MPI
      !> Taken one rank at a time and on purpose: a single gather would put the whole
      !> domain on rank 0, which is the array this whole arrangement exists to avoid.
      DO src = 1, isize - 1
        CALL MPI_RECV(hdr, 4, MPI_INTEGER, src, 7001, mpicm, stat, ierr)
        !> The sender states the shape it is sending and this refuses a mismatch instead
        !> of reading the block into the wrong rows. Rows this far apart mean the ranks
        !> disagree about the manifold, which is a bug and not a configuration.
        IF (hdr(3) /= ds%ncomp .OR. hdr(4) /= ds%nw) CALL juDFT_error( &
          'wannierlib: a rank offered rows of the wrong shape', &
          hint='the ranks disagree on the number of components or Wannier functions', &
          calledby='wgauge_rows_write')
        IF (hdr(2) <= 0) CYCLE
        ALLOCATE(buf(ds%ncomp, ds%nw, hdr(2)))
        CALL MPI_RECV(buf, SIZE(buf), MPI_DOUBLE_PRECISION, src, 7002, mpicm, stat, ierr)
        DO jp = 1, hdr(2)
          CALL wgauge_bands_comp(ds, hdr(1) + jp - 1, buf(:, :, jp))
        END DO
        DEALLOCATE(buf)
      END DO
#endif
    ELSE
#ifdef CPP_MPI
      !> The header goes even when there is nothing to send: rank 0 counts one message
      !> per rank, so a silent rank would leave it waiting on a receive for ever.
      hdr = (/ p0, nloc, SIZE(rows, 1), SIZE(rows, 2) /)
      CALL MPI_SEND(hdr, 4, MPI_INTEGER, 0, 7001, mpicm, ierr)
      IF (nloc > 0) CALL MPI_SEND(rows, SIZE(rows), MPI_DOUBLE_PRECISION, 0, 7002, mpicm, ierr)
#endif
    END IF
  END SUBROUTINE wgauge_rows_write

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
