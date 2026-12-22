!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
!>  Real-space export of the Wannier matrix elements O(R) -- "Fourier step 3".
!>
!>  Given a Bloch-basis coarse operator slice O^0(k) on this rank's k-points and the
!>  Wannier gauge V(k) = u_opt(k).u_matrix(k), each operator is rotated into the Wannier
!>  gauge and Fourier transformed to real space with the distributed reduce in m_wgauge_ft;
!>  rank 0 writes the plain-text file. No band interpolation happens here.
!>
!>  Files written (legacy formats, consumed by external transport post-processing):
!>    WF<n>_hr.dat   H(R) in eV, Wannier90 hr format
!>    WF<n>_r.dat    A(R) = <0n|r|Rm> in Angstrom, Wannier90 r format
!>    WF<n>_rpw.dat  the same A(R) in the postw90 convention
!>    WF<n>_bmn.dat  B(R) = <0n|H (r-R)|Rm>
!>    WF<n>_fmn.dat  F(R) = <0n|r_a r_b|Rm>, and _cmn.dat with H in the middle
!>    rspauli.1      spin (3 components)
!>    anglmomrs.<n>  orbital moment (3 components)
!>    rssocmat.1     spin-orbit (2x2 spinor blocks)
!>    wig_vectors    the Wigner-Seitz R-mesh
!>
!>  The b-shell weights and the reference Wannier centres arrive as a plain t_wgauge_bmesh,
!>  so this module is free of the Wannier90 library.
MODULE m_wgauge_operators_r
  USE m_juDFT
  USE m_constants, ONLY : oUnit, hartree_to_ev_const, tpi_const, bohr_to_angstrom_const
  USE m_types_cell
  USE m_types_kpts
  USE m_wgauge_mesh, ONLY: wgauge_mp_grid
  USE m_types_wgauge_manifold, ONLY : t_wgauge_manifold
  USE m_types_melem_request, ONLY : t_melem_request
  USE m_types_wgauge_bmesh
  USE m_wgauge_ft, ONLY : wgauge_ft_to_real, wgauge_ws_vectors, wgauge_ft_to_real_reduce
  USE m_wgauge_io, ONLY : wgauge_write_realspace
  USE m_wannierlib_export_paths, ONLY: wannierlib_export_file
  USE m_wgauge_hamk, ONLY : wgauge_build_hamk
  USE m_wgauge_coeff_a, ONLY : wgauge_build_berry_aw_r, wgauge_check_berry_centres, wgauge_write_ar
  USE m_wgauge_coeff_b, ONLY : wgauge_write_bmn
  USE m_wgauge_coeff_tensor, ONLY : wgauge_write_fmn, wgauge_write_cmn
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: wgauge_write_operators_r
CONTAINS

  ! Write H(R) in Wannier90 seedname_hr.dat format (energies in eV). Rank-0 only.
  SUBROUTINE wgauge_write_hr(this, cell, kpts, hr, irvec, ndegen, nrpts, wfpref)
    TYPE(t_wgauge_manifold), INTENT(IN) :: this
    TYPE(t_cell), INTENT(IN) :: cell
    TYPE(t_kpts), INTENT(IN) :: kpts
    COMPLEX, INTENT(IN) :: hr(:, :, :)                 ! H(R), already transformed
    INTEGER, INTENT(IN) :: irvec(:, :), ndegen(:), nrpts
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: wfpref   ! seedname prefix 'WF1'/'WF2' (collinear jspins=2 channel); default 'WF1'
    COMPLEX, ALLOCATABLE :: hr4(:, :, :, :)   ! one-component view for the shared writer
    INTEGER :: nw
    CHARACTER(LEN=64) :: fn
    nw = this%num_wann
    fn = 'WF1_hr'
    IF (PRESENT(wfpref)) fn = TRIM(wfpref)//'_hr'
    ALLOCATE(hr4(nw, nw, nrpts, 1)); hr4(:, :, :, 1) = hr(1:nw, 1:nw, 1:nrpts)
    CALL wgauge_write_realspace(hr4, irvec, ndegen, nrpts, nw, 1, 'hr', wannierlib_export_file(TRIM(fn)//'.dat'), 0)
    DEALLOCATE(hr4)
    WRITE(oUnit,'(a)') 'wannierlib: wrote '//TRIM(fn)//'.dat (H(R), eV)'
  END SUBROUTINE wgauge_write_hr

  ! ---------------------------------------------------------------------------
  ! rs="T": real-space Wannier operator matrices O(R) (Fourier step 3),
  ! in Wannier90/FLEUR standalone format for external transport post-processing.
  ! No band interpolation. Rank 0 writes; spin/orbital/spinOrbit use a distributed FT-reduce
  ! over MPI ranks. Files: WF1_hr.dat (H, eV), WF1_r.dat (position, Ang), rspauli.1 (spin),
  ! anglmomrs.1 (orbital), rssocmat.1 (SOC), wig_vectors.
  ! ---------------------------------------------------------------------------
  SUBROUTINE wgauge_write_operators_r(this, request, cell, kpts, eig, u_matrix, u_opt, &
                                          s0_loc, l0_loc, soc4_loc, t0_loc, hxc0_loc, f0_loc, c0_loc, bmesh, distk, mpi_comm, mmn_loc, irank, wf_channel, l_collinear, l_tb)
    TYPE(t_wgauge_manifold), INTENT(IN) :: this
    TYPE(t_melem_request), INTENT(IN) :: request
    !> <export writeTb="T"/>: H(R) and A(R) also go out together, in Wannier90's
    !> tight-binding layout. Here and not next to the other exports because this is
    !> the only place the two coexist.
    LOGICAL, INTENT(IN) :: l_tb
    TYPE(t_cell), INTENT(IN) :: cell
    TYPE(t_kpts), INTENT(IN) :: kpts
    REAL,    INTENT(IN) :: eig(:, :)
    COMPLEX, INTENT(IN) :: u_matrix(:, :, :)         ! (nw,nw,nk) MLWF gauge
    COMPLEX, INTENT(IN) :: u_opt(:, :, :)            ! (nb,nw,nk) disentangled (amn_local)
    !> Per-rank coarse slices. ALLOCATABLE because a slice nobody asked for is not
    !> built at all: every use below sits behind the request that would have built it.
    COMPLEX, ALLOCATABLE, INTENT(IN) :: s0_loc(:, :, :, :), l0_loc(:, :, :, :, :, :), soc4_loc(:, :, :, :)
    !> The exchange torque, three Cartesian components like the spin it is built from.
    COMPLEX, ALLOCATABLE, INTENT(IN) :: t0_loc(:, :, :, :)
    !> (nb,nb,1,nk_loc) the same exchange field projected ON the moment instead of across
    !> it: one component, which is why it goes out in the hoppings layout and not the
    !> Cartesian one.
    COMPLEX, ALLOCATABLE, INTENT(IN) :: hxc0_loc(:, :, :, :)
    !> (nw,nw,3,3,nk_loc) the geometric tensor, already contracted over the pairs of
    !> neighbours and already gauged, because that has to happen where the wavefunctions are.
    COMPLEX, ALLOCATABLE, INTENT(IN) :: f0_loc(:, :, :, :, :)
    !> (nw,nw,3,3,nk_loc) the same tensor with the Hamiltonian inside. Unallocated
    !> unless it was asked for, for the same reason as f0_loc.
    COMPLEX, ALLOCATABLE, INTENT(IN) :: c0_loc(:, :, :, :, :)
    TYPE(t_wgauge_bmesh), INTENT(IN) :: bmesh         ! b-shell weights (position/Berry operator)
    COMPLEX, INTENT(IN) :: mmn_loc(:, :, :, :)       ! (nb,nb,nntot,nk_loc) this rank's overlap slice (position/Berry)
    INTEGER, INTENT(IN) :: distk(:), mpi_comm, irank
    INTEGER, INTENT(IN) :: wf_channel               ! collinear jspins=2 spin channel (1/2); 1 in the spinor case
    LOGICAL, INTENT(IN) :: l_collinear              ! collinear jspins=2 (spin channels separable, per-channel WFn files)
    INTEGER :: iop, nb, ik, j, nkl, aw_nrpts
    LOGICAL :: l_wig_done
    CHARACTER(LEN=8) :: wfpref                       ! 'WF1'/'WF2' seedname prefix for H(R)/position
    INTEGER, ALLOCATABLE :: gk_loc(:), aw_irvec(:, :), aw_ndegen(:)
    INTEGER, ALLOCATABLE :: hr_irvec(:, :), hr_ndegen(:)
    COMPLEX, ALLOCATABLE :: ham_r(:, :, :)
    INTEGER :: hr_nrpts
    LOGICAL :: l_need_hr
    COMPLEX, ALLOCATABLE :: ham_k(:, :, :), aw_r(:, :, :, :), o0l(:, :, :, :), vloc(:, :, :)
    IF (.NOT. request%l_operators_r .OR. request%n_op_r < 1) RETURN   ! all ranks (reduce is collective)
    CALL timestart('wgauge_write_operators_r')
    nb = this%num_bands
    nkl = COUNT(distk == irank); ALLOCATE(gk_loc(nkl)); j = 0
    DO ik = 1, SIZE(distk)
      IF (distk(ik) == irank) THEN; j = j + 1; gk_loc(j) = ik; END IF
    END DO
    ! precompute the gauge V(gk)=u_opt.u_matrix for this rank's k-slice ONCE (reused by spin/orbital/soc)
    ALLOCATE(vloc(this%num_bands, this%num_wann, MAX(1, nkl)), source=CMPLX(0.0,0.0))
    DO j = 1, nkl
      vloc(:, :, j) = MATMUL(u_opt(:, :, gk_loc(j)), u_matrix(:, :, gk_loc(j)))
    END DO
    ! collinear jspins=2: per-channel seedname WF1/WF2 for H(R)/position; spinor case keeps WF1.
    WRITE(wfpref, '(a,i0)') 'WF', wf_channel
    IF (irank == 0) THEN; l_wig_done = .FALSE.; CALL wgauge_write_wig_once(cell, kpts, l_wig_done); END IF
    !> H(R) is wanted by the Hamiltonian export, and its transform is what gives B(R) the
    !> Wigner-Seitz R set it sums over. Built once, and on EVERY rank
    !> rather than only where it is written: wgauge_write_bmn is collective, so all of them
    !> reach it, and handing an unallocated actual to a non-allocatable dummy is undefined
    !> behaviour that a serial run can never show. It needs only eig, u_matrix and u_opt,
    !> which every rank already holds, so the duplicated work is the cheap way out.
    l_need_hr = request%has_op_r('hamiltonian') .OR. request%has_op_r('bmn') &
                .OR. request%has_op_r('fmn') .OR. request%has_op_r('cmn')
    IF (l_need_hr) THEN
      CALL wgauge_build_hamk(this, eig, u_matrix, u_opt, ham_k)
      CALL wgauge_ft_to_real(cell, ham_k, kpts, ham_r, hr_irvec, hr_ndegen, hr_nrpts)
      DEALLOCATE(ham_k)
    END IF
    DO iop = 1, request%n_op_r
      SELECT CASE (TRIM(request%op_r_name(iop)))
      CASE ('hamiltonian')   ! H(R) already built above
        IF (irank == 0) CALL wgauge_write_hr(this, cell, kpts, ham_r, hr_irvec, hr_ndegen, &
                                            hr_nrpts, TRIM(wfpref))
      CASE ('bmn')           ! collective: the k-sum is distributed like the others
        CALL wgauge_write_bmn(this, kpts, eig, u_matrix, u_opt, mmn_loc, gk_loc, &
                             bmesh, hr_irvec, hr_nrpts, mpi_comm, irank, TRIM(wfpref))
      CASE ('fmn')           ! collective: only the sum over R is left, the gauge is already in
        CALL wgauge_write_fmn(this, kpts, f0_loc, gk_loc, hr_irvec, hr_nrpts, mpi_comm, &
                             irank, TRIM(wfpref))
      CASE ('cmn')           ! collective: like fmn, the gauge is already applied
        CALL wgauge_write_cmn(this, kpts, c0_loc, gk_loc, hr_irvec, hr_nrpts, mpi_comm, &
                             irank, TRIM(wfpref))
      CASE ('position')      ! Berry connection A^(W)(R)=A(R): distributed reduce over the local overlaps
        CALL wgauge_build_berry_aw_r(this, cell, kpts, mmn_loc, gk_loc, u_opt, u_matrix, bmesh, mpi_comm, &
                                         aw_r, aw_irvec, aw_ndegen, aw_nrpts)
        !> The R=0 diagonal is the Wannier centre, so it can be checked against the
        !> centres the b-mesh carries whenever A is built -- not only when a band
        !> interpolation happens to be asked for as well.
        IF (irank == 0) CALL wgauge_check_berry_centres(this, aw_r, aw_irvec, aw_nrpts, bmesh)
        IF (irank == 0) CALL wgauge_write_ar(this, aw_r, aw_irvec, aw_nrpts, TRIM(wfpref))
        !> The one point in the run where H(R) and A(R) are both in memory: ham_r was built
        !> before the loop and aw_r is freed on the next line.
        IF (l_tb .AND. irank == 0) THEN
          IF (.NOT. ALLOCATED(ham_r)) CALL juDFT_error( &
            'wannierlib: <export writeTb="T"/> needs H(R) and it was not built', &
            hint='ask for <hamiltonian rs="T"/> as well as <position rs="T"/>', &
            calledby='wgauge_write_operators_r')
          CALL wgauge_write_tb(cell, ham_r, hr_irvec, hr_ndegen, hr_nrpts, &
                               aw_r, aw_irvec, aw_nrpts, TRIM(wfpref))
        END IF
        IF (ALLOCATED(aw_r)) DEALLOCATE(aw_r, aw_irvec, aw_ndegen)
      CASE ('positionPw90') ! A(R) in the postw90 convention: Eq. (44) on the diagonal too,
                             ! plus A <- (A + A^dagger)/2 at each k. `position` is NOT touched:
                             ! orbitrans and the Wannier-centre check need the _r.dat form, and
                             ! berry.F90 refuses that form for the orbital magnetisation
                             ! ("transl_inv=T disabled for morb"). Written as WF*_rpw.dat.
        CALL wgauge_build_berry_aw_r(this, cell, kpts, mmn_loc, gk_loc, u_opt, u_matrix, bmesh, mpi_comm, &
                                         aw_r, aw_irvec, aw_ndegen, aw_nrpts, l_pw90=.TRUE.)
        !> No centre check here: the R=0 diagonal of this variant is not the Wannier centre.
        IF (irank == 0) CALL wgauge_write_ar(this, aw_r, aw_irvec, aw_nrpts, TRIM(wfpref), '_rpw')
        IF (ALLOCATED(aw_r)) DEALLOCATE(aw_r, aw_irvec, aw_ndegen)
      CASE ('spin')          ! distributed reduce over the coarse spin slice
        ! collinear: the spin operator is combined (2N) across both channels, so it is written once
        ! after both wannierisations by wgauge_rspauli_collinear (main), not per channel here.
        IF (l_collinear) THEN
          CONTINUE
        ELSE
          CALL wgauge_op_rs_distributed(this, cell, kpts, vloc, s0_loc, gk_loc, 3, mpi_comm, irank, .FALSE., wannierlib_export_file('rspauli.1'))
        END IF
      !> Written in the 'hr' layout, which is the one the transport code reads for the
      !> Hamiltonian: five integer columns and the complex entry, no Cartesian index --
      !> there is only one component -- and in eV, because the consumer keeps it
      !> alongside the hoppings and the two have to be in one unit.
      CASE ('exchangeField')
        CALL wgauge_op_rs_distributed(this, cell, kpts, vloc, hxc0_loc, gk_loc, 1, mpi_comm, irank, .FALSE., &
                                          wannierlib_export_file('rshxc.1'), fmt='hr')
      CASE ('exchangeTorque')
        !> T = -m_hat x <sigma B_xc>, the same three components the spin has and the same
        !> reduce, since the local blocks were already assembled on the coarse mesh.
        ! collinear: the cross-spin block is what the classic route calls updown.perpmag,
        ! and it is a Bloch-basis quantity. It is written whole by wgauge_perpmag_collinear
        ! (main) rather than transformed to R per channel here.
        IF (l_collinear) CYCLE
        CALL wgauge_op_rs_distributed(this, cell, kpts, vloc, t0_loc, gk_loc, 3, mpi_comm, irank, .FALSE., &
                                          wannierlib_export_file('rstorque.1'))
      CASE ('orbital')
        ! collinear: like the spin, L is written once as one 2N block-diagonal matrix after
        ! both wannierisations by wgauge_anglmom_collinear (main), not per channel here.
        IF (l_collinear) CYCLE
        ! Site-summed L of this channel -> reduce -> anglmomrs.<channel>. The spinor case is
        ! the same thing with one channel, so there is nothing to tell apart here.
        ALLOCATE(o0l(nb, nb, 3, SIZE(l0_loc, 6)))
        o0l = SUM(l0_loc(:, :, :, :, wf_channel, :), DIM=4)
        CALL wgauge_op_rs_distributed(this, cell, kpts, vloc, o0l, gk_loc, 3, mpi_comm, irank, .FALSE., &
                                          wannierlib_export_file('anglmomrs.'//ACHAR(48+wf_channel)))
        DEALLOCATE(o0l)
      CASE ('spinOrbit')
        ! collinear: like spin and orbital, written once as one 2N matrix after both
        ! wannierisations by wgauge_soc_collinear (main), not per channel here.
        IF (l_collinear) THEN
          CONTINUE
        ELSE
          CALL wgauge_op_rs_distributed(this, cell, kpts, vloc, soc4_loc, gk_loc, 4, mpi_comm, irank, .TRUE., wannierlib_export_file('rssocmat.1'))
        END IF
      CASE DEFAULT
        !> Accepted by the request, so the gap is this dispatch and not the input.
        CALL judft_bug('wgauge_operators_r: "'//TRIM(request%op_r_name(iop))// &
                       '" is an accepted operator with no branch in this pass')
      END SELECT
    END DO
    IF (ALLOCATED(ham_r)) DEALLOCATE(ham_r, hr_irvec, hr_ndegen)
    DEALLOCATE(gk_loc, vloc)
    CALL timestop('wgauge_write_operators_r')
  END SUBROUTINE wgauge_write_operators_r

  ! Distributed real-space export of a coarse operator (spin/orbital/soc): each rank builds
  ! ow_loc = V(gk)^dagger o0_loc V(gk) for its k-slice, FT-reduces to O(R), rank 0 writes.
  ! is_soc=.TRUE. -> rssocmat.1 format (R i j jj ii); else rspauli/anglmomrs (R i j comp).
  SUBROUTINE wgauge_op_rs_distributed(this, cell, kpts, vloc, o0_loc, gk_loc, ncomp, mpi_comm, irank, is_soc, fname, fmt)
    TYPE(t_wgauge_manifold), INTENT(IN) :: this
    TYPE(t_cell), INTENT(IN) :: cell
    TYPE(t_kpts), INTENT(IN) :: kpts
    COMPLEX, INTENT(IN) :: vloc(:, :, :)                      ! (nb,nw,>=nk_loc) precomputed gauge V(gk)
    COMPLEX, INTENT(IN) :: o0_loc(:, :, :, :)                 ! (nb,nb,ncomp,>=nk_loc) local Bloch op
    INTEGER, INTENT(IN) :: gk_loc(:), ncomp, mpi_comm, irank
    LOGICAL, INTENT(IN) :: is_soc
    CHARACTER(LEN=*), INTENT(IN) :: fname
    !> The layout, for an operator whose shape is not the Cartesian one. Absent means
    !> what every caller before this one got: 'generic', or 'spinor2x2' for the SOC.
    CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: fmt
    CHARACTER(LEN=9) :: layout
    COMPLEX, ALLOCATABLE :: ow_loc(:, :, :, :), or_(:, :, :, :), o1(:, :, :), tmp(:, :)
    INTEGER, ALLOCATABLE :: irvec(:, :), ndegen(:)
    INTEGER :: nb, nw, nkl, kl, a, nrpts
    nb = SIZE(o0_loc, 1); nw = this%num_wann; nkl = SIZE(gk_loc)
    ALLOCATE(ow_loc(nw, nw, ncomp, MAX(1, nkl)), source=CMPLX(0.0, 0.0))
    ALLOCATE(tmp(nb, nw))
    DO kl = 1, nkl
      DO a = 1, ncomp
        tmp = MATMUL(o0_loc(:, :, a, kl), vloc(:, :, kl))
        ow_loc(:, :, a, kl) = MATMUL(CONJG(TRANSPOSE(vloc(:, :, kl))), tmp)
      END DO
    END DO
    DEALLOCATE(tmp)
    DO a = 1, ncomp
      CALL wgauge_ft_to_real_reduce(cell, kpts, ow_loc(:, :, a, :), gk_loc, mpi_comm, o1, irvec, ndegen, nrpts)
      IF (a == 1) ALLOCATE(or_(nw, nw, nrpts, ncomp))
      or_(:, :, :, a) = o1; DEALLOCATE(o1)
    END DO
    DEALLOCATE(ow_loc)
    IF (irank == 0) THEN
      layout = MERGE('spinor2x2', 'generic  ', is_soc)
      IF (PRESENT(fmt)) layout = fmt
      CALL wgauge_write_realspace(or_, irvec, ndegen, nrpts, nw, ncomp, &
                                 TRIM(layout), TRIM(fname), irank)
      WRITE(oUnit, '(a,i0,a)') 'wannierlib: wrote '//TRIM(fname)//' (', nrpts, ' R-vectors, distributed FT)'
    END IF
    IF (ALLOCATED(or_)) DEALLOCATE(or_)
    IF (ALLOCATED(irvec)) DEALLOCATE(irvec, ndegen)
  END SUBROUTINE wgauge_op_rs_distributed

  ! wig_vectors (once): idx R1 R2 R3 ndegen (list-directed; = orbitrans rpts).
  SUBROUTINE wgauge_write_wig_once(cell, kpts, done)
    TYPE(t_cell), INTENT(IN) :: cell
    TYPE(t_kpts), INTENT(IN) :: kpts
    LOGICAL, INTENT(INOUT) :: done
    INTEGER, ALLOCATABLE :: irvec(:, :), ndegen(:)
    INTEGER :: nrpts, ii, iu
    IF (done) RETURN
    CALL wgauge_ws_vectors(cell, wgauge_mp_grid(kpts), irvec, ndegen, nrpts)
    OPEN(newunit=iu, file=wannierlib_export_file('wig_vectors'), status='replace')
    DO ii = 1, nrpts
      WRITE(iu, *) ii, irvec(1, ii), irvec(2, ii), irvec(3, ii), ndegen(ii)
    END DO
    CLOSE(iu)
    WRITE(oUnit, '(a,i0,a)') 'wannierlib: wrote wig_vectors (', nrpts, ' R-vectors)'
    DEALLOCATE(irvec, ndegen)
    done = .TRUE.
  END SUBROUTINE wgauge_write_wig_once

  !> The Wannier90 tight-binding model: the cell, the R set with its degeneracies, H(R)
  !> and A(R), in one file that needs nothing else beside it to rebuild the bands.
  !>
  !> The layout is copied from a file wannier90.x actually wrote, not read off its source.
  !> That matters in one place the source does not settle: the blank line before every R
  !> block is real, and it comes from the '/' in the '(/,3I5)' descriptor.
  !>
  !> Neither this file nor the _hr.dat divides by ndegen -- the degeneracies travel beside
  !> the data and the consumer applies them -- so the entries here are the same numbers
  !> _hr.dat carries, at the wider precision this format uses.
  !>
  !> UNITS, and they are NOT uniform. ham_r is in Hartree; aw_r is ALREADY in Angstrom;
  !> cell%amat is in Bohr. wgauge_write_realspace multiplies by hartree_to_ev_const in its
  !> 'hr' branch and by nothing in its 'r' branch, and that asymmetry is written down
  !> nowhere else -- wgauge_write_ar even declares a bohr2ang it never uses. Hence exactly
  !> two factors below: one on the energies, one on the cell, none on A(R).
  !>
  !> Getting this wrong costs a file that is wrong by 27.2 or by 0.53 and is otherwise
  !> perfectly well formed: it parses, the R set is right, the degeneracies are right, and
  !> nothing downstream complains. The only thing that finds it is comparing the numbers
  !> against the _hr.dat and the _r.dat of the same run.
  !>
  !> The lattice vectors go out as ROWS, in Angstrom. cell%amat holds them as COLUMNS, so
  !> amat(:,i) is the i-th vector and becomes the i-th row. A cubic cell cannot tell the
  !> two apart, which is how exactly this mistake survived for months in the k-path code.
  SUBROUTINE wgauge_write_tb(cell, hr, hr_irvec, hr_ndegen, hr_nrpts, &
                             ar, ar_irvec, ar_nrpts, wfpref)
    TYPE(t_cell), INTENT(IN) :: cell
    COMPLEX, INTENT(IN) :: hr(:, :, :)        !< (nw,nw,nrpts)
    COMPLEX, INTENT(IN) :: ar(:, :, :, :)     !< (nw,nw,nrpts,3)
    INTEGER, INTENT(IN) :: hr_irvec(:, :), hr_ndegen(:), hr_nrpts
    INTEGER, INTENT(IN) :: ar_irvec(:, :), ar_nrpts
    CHARACTER(LEN=*), INTENT(IN) :: wfpref
    INTEGER :: iu, i, j, irpt, nw

    nw = SIZE(hr, 1)

    !> One file, two operators, one R index. If the two meshes were not the same set the
    !> blocks below would be labelled by one and filled from the other, and the file would
    !> be wrong without being malformed -- nothing downstream could tell.
    IF (ar_nrpts /= hr_nrpts) CALL juDFT_error( &
      'wannierlib: <export writeTb="T"/> got H(R) and A(R) on R sets of different size', &
      calledby='wgauge_write_tb')
    IF (ANY(ar_irvec(:, 1:hr_nrpts) /= hr_irvec(:, 1:hr_nrpts))) CALL juDFT_error( &
      'wannierlib: <export writeTb="T"/> got H(R) and A(R) on different R vectors', &
      calledby='wgauge_write_tb')

    OPEN (newunit=iu, file=wannierlib_export_file(TRIM(wfpref)//'_tb.dat'), status='replace')
    WRITE (iu, *) 'written by FLEUR'
    DO i = 1, 3
      WRITE (iu, *) cell%amat(:, i)*bohr_to_angstrom_const
    END DO
    WRITE (iu, *) nw
    WRITE (iu, *) hr_nrpts
    WRITE (iu, '(15I5)') (hr_ndegen(i), i=1, hr_nrpts)
    DO irpt = 1, hr_nrpts
      WRITE (iu, '(/,3I5)') hr_irvec(:, irpt)
      DO i = 1, nw
        DO j = 1, nw
          WRITE (iu, '(2I5,3x,2(E15.8,1x))') j, i, hr(j, i, irpt)*hartree_to_ev_const
        END DO
      END DO
    END DO
    DO irpt = 1, hr_nrpts
      WRITE (iu, '(/,3I5)') hr_irvec(:, irpt)
      DO i = 1, nw
        DO j = 1, nw
          WRITE (iu, '(2I5,3x,6(E15.8,1x))') j, i, ar(j, i, irpt, :)
        END DO
      END DO
    END DO
    CLOSE (iu)
  END SUBROUTINE wgauge_write_tb

END MODULE m_wgauge_operators_r
