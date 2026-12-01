!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
!>  B(R) = <0n|H (r-R)|Rm>, Eq. (83) of Lopez, Vanderbilt, Thonhauser and Souza,
!>  PRB 85, 014435 (2012).
!>
!>  The Hamiltonian enters only through the ab-initio eigenvalues, so B comes out of the
!>  same neighbour overlaps the wannierisation was given and needs no uHu.
MODULE m_wgauge_coeff_b
  USE m_juDFT
  USE m_constants, ONLY : oUnit, tpi_const
  USE m_types_kpts
  USE m_types_wgauge_manifold, ONLY : t_wgauge_manifold
  USE m_types_wgauge_bmesh
  USE m_wgauge_io, ONLY : wgauge_write_realspace
  USE m_wannierlib_export_paths, ONLY: wannierlib_export_file
#ifdef CPP_MPI
  USE mpi
#endif
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: wgauge_write_bmn, wgauge_build_bk
CONTAINS

  ! ---------------------------------------------------------------------------
  ! B(R) = <0n| H (r - R) |Rm>, Eq. (83) of Lopez, Vanderbilt, Thonhauser and Souza,
  ! PRB 85, 014435 (2012), in its plain form: no centring phase, no Wannier centres.
  !
  ! It needs NO uHu. The Hamiltonian enters only through the ab-initio eigenvalues:
  !
  !     M^H(k,b) = V(k)^dagger diag(eig(k)) M^(0,b)(k) V(k+b)
  !
  ! which is the same neighbour overlap the wannierization was given, weighted by the
  ! eigenvalues before the gauge is applied on the left.
  !
  ! The (r - R) of the definition is already carried by the k derivative of the periodic
  ! part, so the sum takes no centring term and needs no Wannier centres.
  !
  ! Checked on the fly against B^W = H^W A^W, which is exact where V is square.
  SUBROUTINE wgauge_write_bmn(this, kpts, eig, u_matrix, u_opt, mmn_loc, gk_loc, &
                             bmesh, irvec, nrpts, mpicm, irank, wfpref)
    TYPE(t_wgauge_manifold), INTENT(IN) :: this
    TYPE(t_kpts), INTENT(IN) :: kpts
    REAL,    INTENT(IN) :: eig(:, :)                 ! (nb,nk) ab-initio, Hartree
    COMPLEX, INTENT(IN) :: u_matrix(:, :, :)         ! (nw,nw,nk)
    COMPLEX, INTENT(IN) :: u_opt(:, :, :)            ! (nb,nw,nk)
    COMPLEX, INTENT(IN) :: mmn_loc(:, :, :, :)       ! (nb,nb,nntot,nk_loc) this rank's slice
    INTEGER, INTENT(IN) :: gk_loc(:)                 ! (nk_loc) global k of each slice entry
    TYPE(t_wgauge_bmesh), INTENT(IN) :: bmesh
    INTEGER, INTENT(IN) :: irvec(:, :), nrpts, mpicm, irank
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: wfpref

    INTEGER :: nw, nk, nkl, kl, k, a, i, irpt, ierr
    REAL    :: rdotk0
    COMPLEX :: fac
    COMPLEX, ALLOCATABLE :: br(:, :, :, :), bk_loc(:, :, :, :)
    CHARACTER(LEN=64) :: fn

    nw = this%num_wann; nk = kpts%nkptf; nkl = SIZE(gk_loc)
    !> The same builder the k-space export calls, so the file and that export cannot
    !> drift apart: there is one B(k) and both read it.
    CALL wgauge_build_bk(this, kpts, eig, u_matrix, u_opt, mmn_loc, gk_loc, bmesh, &
                        bk_loc, irank)
    IF (.NOT. ALLOCATED(bk_loc)) THEN
      IF (irank == 0) WRITE(oUnit,'(a)') &
        'wannierlib: B(R) with rs="T" needs the b-shell weights -> skipped'
      RETURN
    END IF
    !> bk_loc arrives in Hartree*Angstrom, and the eV*Angstrom of the file is put on by
    !> the 'bmn' layout on its way to disk: a layout's unit contract belongs to whoever
    !> writes it, and the k-space export does its own for the same reason.

    ! ---- the R sum ----
    ALLOCATE(br(3, nw, nw, nrpts), source=CMPLX(0.0, 0.0))
    DO irpt = 1, nrpts
      DO kl = 1, nkl
        k = gk_loc(kl)
        rdotk0 = tpi_const * DOT_PRODUCT(kpts%bkf(:, k), REAL(irvec(:, irpt)))
        fac = EXP(CMPLX(0.0, -rdotk0)) / REAL(nk)
        DO a = 1, 3
          br(a, :, :, irpt) = br(a, :, :, irpt) + bk_loc(:, :, a, kl) * fac
        END DO
      END DO
    END DO
    DEALLOCATE(bk_loc)
#ifdef CPP_MPI
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, br, SIZE(br), MPI_DOUBLE_COMPLEX, MPI_SUM, mpicm, ierr)
#endif

    IF (irank == 0) THEN
      fn = 'WF1_bmn'
      IF (PRESENT(wfpref)) fn = TRIM(wfpref)//'_bmn'
      BLOCK
        COMPLEX, ALLOCATABLE :: b4(:, :, :, :)
        ALLOCATE(b4(nw, nw, nrpts, 3))
        DO a = 1, 3
          DO irpt = 1, nrpts
            b4(:, :, irpt, a) = br(a, :, :, irpt)
          END DO
        END DO
        CALL wgauge_write_realspace(b4, irvec, [(0, i = 1, nrpts)], nrpts, nw, 3, 'bmn', &
                                   wannierlib_export_file(TRIM(fn)//'.dat'), 0)
        DEALLOCATE(b4)
      END BLOCK
      WRITE(oUnit,'(a)') 'wannierlib: wrote '//TRIM(fn)//'.dat (B(R)=<0n|H (r-R)|Rm>, eV*Ang)'
    END IF
    DEALLOCATE(br)
  END SUBROUTINE wgauge_write_bmn

  !> B(k)_a = i sum_b w_b b_a M^H(k,b), with M^H(k,b) = V(k)^dag diag(eig) M^(0,b) V(k+b).
  !>
  !> Split out because two separate requests want it and neither implies the other:
  !> <bmn rs="T"/> sums it over R and writes WF<n>_bmn.dat, and
  !> <bmn ks="T"/> hands it over as it stands. One builder, so the two cannot
  !> disagree, and the b-sum sits here rather than inside the R loop, where it did not
  !> depend on the loop variable and was rebuilt nrpts times.
  !>
  !> Comes back in Hartree*Angstrom, the unit eig and the b-shells make it; converting is
  !> the business of whoever writes a layout. bk_loc comes back UNALLOCATED when the run
  !> has no b-shell weights, which is the one way this quantity can be asked for and not
  !> exist; the caller decides what to say about that.
  SUBROUTINE wgauge_build_bk(this, kpts, eig, u_matrix, u_opt, mmn_loc, gk_loc, bmesh, &
                            bk_loc, irank)
    TYPE(t_wgauge_manifold), INTENT(IN) :: this
    TYPE(t_kpts), INTENT(IN) :: kpts
    REAL,    INTENT(IN) :: eig(:, :)                 ! (nb,nk) ab-initio, Hartree
    COMPLEX, INTENT(IN) :: u_matrix(:, :, :)         ! (nw,nw,nk)
    COMPLEX, INTENT(IN) :: u_opt(:, :, :)            ! (nb,nw,nk)
    COMPLEX, INTENT(IN) :: mmn_loc(:, :, :, :)       ! (nb,nb,nntot,nk_loc) this rank's slice
    INTEGER, INTENT(IN) :: gk_loc(:)                 ! (nk_loc) global k of each slice entry
    TYPE(t_wgauge_bmesh), INTENT(IN) :: bmesh
    COMPLEX, ALLOCATABLE, INTENT(OUT) :: bk_loc(:, :, :, :)   ! (nw,nw,3,nk_loc)
    INTEGER, INTENT(IN) :: irank

    INTEGER :: nb, nw, nnt, nkl, kl, k, kb, nn, a, i
    COMPLEX, ALLOCATABLE :: Vk(:, :), Vkb(:, :), tmp(:, :), mh(:, :, :, :)

    nb = this%num_bands; nw = this%num_wann
    nnt = bmesh%nntot; nkl = SIZE(gk_loc)
    IF (nnt < 1 .OR. .NOT. ALLOCATED(bmesh%wb)) RETURN

    ! ---- M^H(k,b) = V(k)^dag diag(eig) M V(k+b) on this rank's k-slice ----
    ALLOCATE(mh(nw, nw, nnt, MAX(1, nkl)), source=CMPLX(0.0, 0.0))
    ALLOCATE(Vk(nb, nw), Vkb(nb, nw), tmp(nb, nw))
    DO kl = 1, nkl
      k = gk_loc(kl)
      Vk = MATMUL(u_opt(:, :, k), u_matrix(:, :, k))
      DO i = 1, nb                      ! the eigenvalue weighting acts on the k side
        Vk(i, :) = eig(i, k) * Vk(i, :)
      END DO
      DO nn = 1, nnt
        kb = bmesh%nnlist(k, nn)
        Vkb = MATMUL(u_opt(:, :, kb), u_matrix(:, :, kb))
        tmp = MATMUL(mmn_loc(:, :, nn, kl), Vkb)
        mh(:, :, nn, kl) = MATMUL(CONJG(TRANSPOSE(Vk)), tmp)
      END DO
    END DO
    DEALLOCATE(Vk, Vkb, tmp)
    IF (irank == 0 .AND. nkl > 0) &
      CALL wgauge_check_bmn_identity(nb, nw, nnt, gk_loc(1), eig, u_matrix, u_opt, &
                                    mmn_loc(:, :, :, 1), bmesh)

    ! ---- the b-sum, which does not depend on R ----
    ALLOCATE(bk_loc(nw, nw, 3, MAX(1, nkl)), source=CMPLX(0.0, 0.0))
    DO kl = 1, nkl
      k = gk_loc(kl)
      DO nn = 1, nnt
        DO a = 1, 3
          bk_loc(:, :, a, kl) = bk_loc(:, :, a, kl) + &
            CMPLX(0.0, bmesh%wb(nn) * bmesh%bk(a, nn, k)) * mh(:, :, nn, kl)
        END DO
      END DO
    END DO
    DEALLOCATE(mh)
  END SUBROUTINE wgauge_build_bk

  ! B^W_alpha(k) = H^W(k) . A^W_alpha(k), with H^W = V^dag diag(eig) V.
  !
  ! Exact where V is square: there V V^dag is the identity, so the eigenvalue weighting
  ! splits off the left of the neighbour overlap. Under an outer window V V^dag is a
  ! projector instead and the identity no longer closes -- what it misses is the part of
  ! the k derivative that leaves the Wannier subspace, which is the reason B is computed
  ! at all. The residual is therefore reported there and judged only where it must vanish.
  !
  ! One k-point carries the whole statement, since the identity holds per k. Warns and
  ! never aborts: a broken identity is a reason to look, not a reason to stop a run that
  ! may still be wanted for something else.
  !
  ! THE SAME IDENTITY IN REAL SPACE IS USELESS, measured rather than assumed. Transforming
  ! the product gives B(R) = sum_R' H(R') A(R-R'), but the product of two functions
  ! band-limited to the Wigner-Seitz cell has twice its support, so most of the R-R' it
  ! asks for are not on the mesh. On a 15-vector mesh 110 of the 225 pairs fall outside
  ! and the residual comes out at 1.01 of B's own scale: all truncation, no physics.
  ! Whoever wants to check B against H and A does it here, in k.
  SUBROUTINE wgauge_check_bmn_identity(nb, nw, nnt, k, eig, u_matrix, u_opt, mmn_k, bmesh)
    INTEGER, INTENT(IN) :: nb, nw, nnt, k
    REAL,    INTENT(IN) :: eig(:, :)
    COMPLEX, INTENT(IN) :: u_matrix(:, :, :), u_opt(:, :, :)
    COMPLEX, INTENT(IN) :: mmn_k(:, :, :)          ! (nb,nb,nntot) at this k
    TYPE(t_wgauge_bmesh), INTENT(IN) :: bmesh

    REAL, PARAMETER :: tol = 1.0e-8                ! measured residual is ~3e-13 relative
    COMPLEX, ALLOCATABLE :: Vp(:, :), Ve(:, :), Vb(:, :), hw(:, :), tw(:, :)
    COMPLEX, ALLOCATABLE :: aw(:, :, :), bw(:, :, :)
    REAL    :: dmax, bscale, rel
    INTEGER :: i, nn, kb, a

    IF (nnt < 1 .OR. .NOT. ALLOCATED(bmesh%wb)) RETURN

    ALLOCATE(Vp(nb, nw), Ve(nb, nw), Vb(nb, nw), hw(nw, nw), tw(nb, nw))
    ALLOCATE(aw(nw, nw, 3), bw(nw, nw, 3), source=CMPLX(0.0, 0.0))
    Vp = MATMUL(u_opt(:, :, k), u_matrix(:, :, k))
    DO i = 1, nb
      Ve(i, :) = eig(i, k) * Vp(i, :)
    END DO
    hw = MATMUL(CONJG(TRANSPOSE(Ve)), Vp)
    DO nn = 1, nnt
      kb = bmesh%nnlist(k, nn)
      Vb = MATMUL(u_opt(:, :, kb), u_matrix(:, :, kb))
      tw = MATMUL(mmn_k(:, :, nn), Vb)
      DO a = 1, 3
        aw(:, :, a) = aw(:, :, a) + CMPLX(0.0, bmesh%wb(nn) * bmesh%bk(a, nn, k)) &
                                    * MATMUL(CONJG(TRANSPOSE(Vp)), tw)
        bw(:, :, a) = bw(:, :, a) + CMPLX(0.0, bmesh%wb(nn) * bmesh%bk(a, nn, k)) &
                                    * MATMUL(CONJG(TRANSPOSE(Ve)), tw)
      END DO
    END DO

    dmax = 0.0; bscale = 0.0
    DO a = 1, 3
      dmax   = MAX(dmax,   MAXVAL(ABS(bw(:, :, a) - MATMUL(hw, aw(:, :, a)))))
      bscale = MAX(bscale, MAXVAL(ABS(bw(:, :, a))))
    END DO
    rel = MERGE(dmax / bscale, 0.0, bscale > 0.0)

    IF (nb == nw) THEN
      IF (rel > tol) THEN
        WRITE(oUnit, '(a,es11.3,a,es11.3,a)') &
          'wannierlib WARNING: B(R) fails B^W = H^W A^W by ', rel, &
          ' of its own scale (tolerance ', tol, '), where no window makes it exact'
      ELSE
        WRITE(oUnit, '(a,es11.3)') &
          'wannierlib: B(R) satisfies B^W = H^W A^W, relative residual ', rel
      END IF
    ELSE
      WRITE(oUnit, '(a,es11.3,a)') &
        'wannierlib: B(R) departs from H^W A^W by ', rel, &
        ' of its own scale -- the weight the outer window leaves outside the subspace'
    END IF

    DEALLOCATE(Vp, Ve, Vb, hw, tw, aw, bw)
  END SUBROUTINE wgauge_check_bmn_identity

END MODULE m_wgauge_coeff_b
