!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
!>  The two Bloch-basis inputs Wannier90 needs from one spin channel: the projections
!>  A_mn(k) and the neighbour overlaps M_mn(k,b).
!>
!>  This is where the matrix-element layer is consumed to wannierise, and the reason it is
!>  its own module: the pass reads states and their augmentation coefficients for every k
!>  this rank owns, and none of that belongs in the routine that orchestrates the run.
!>
!>  The anchor is taken per k here and released by the CALLER, once, after every channel is
!>  done -- see matrix_element_release_anchor in m_wannierlib_main. It is a single module
!>  slot that each call re-points, so the release is not per k; keeping it with the caller
!>  also keeps it valid across the pair-overlap passes that run later.
MODULE m_wannierlib_build_amn_mmn
   USE m_juDFT
   USE m_constants, ONLY: oUnit
   USE m_types_atoms
   USE m_types_cell
   USE m_types_vacuum
   USE m_types_input
   USE m_types_kpts
   USE m_types_lapw
   USE m_types_noco
   USE m_types_nococonv
   USE m_types_sym
   USE m_types_enpara
   USE m_types_mpi
   USE m_types_potden
   USE m_types_mat
   USE m_types_radfun
   USE m_types_abc
   USE m_types_melem_vacabc, ONLY: t_melem_vacabc
   USE m_melem_overlap, ONLY: melem_overlap_identity_add, melem_overlap_identity_report
   USE m_types_wannierlib
   USE m_types_wgauge_manifold, ONLY: t_wgauge_manifold
   USE m_types_wgauge_bmesh, ONLY: t_wgauge_bmesh
   USE m_types_spinor_layout, ONLY: radial_slot, t_spinor_layout
   USE m_matrix_element_factory, ONLY: matrix_element_states
   USE m_melem_ujugaunt
   USE m_wannierlib_amn
   USE m_wannierlib_mmnkb
   USE m_wannierlib_proj_select, ONLY: t_proj_select
   USE m_eig66_io, ONLY: read_eig
#ifdef CPP_MPI
   USE mpi
#endif
   USE m_types_stars
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: wannierlib_build_amn_mmn, &
             wannierlib_reduce_amn, wannierlib_gather_mmn
CONTAINS

   SUBROUTINE wannierlib_build_amn_mmn(this, manifold, bmesh, atoms, cell, input, kpts, sym, &
                                       noco, nococonv, stars, enpara, fmpi, vtot, eig_id, &
                                       radfun, distk, kdiff, nntot_w90, jspin, &
                                       l_wannierlib_spinors, amn, mmn, vacuum, ef, nw_atom, guide_frac)
      TYPE(t_wannierlib_wannierize), INTENT(IN) :: this
      TYPE(t_wgauge_manifold), INTENT(IN) :: manifold
      TYPE(t_wgauge_bmesh),    INTENT(IN) :: bmesh
      TYPE(t_atoms),    INTENT(IN) :: atoms
      TYPE(t_cell),     INTENT(IN) :: cell
      TYPE(t_vacuum),   INTENT(IN) :: vacuum
      TYPE(t_input),    INTENT(IN) :: input
      TYPE(t_kpts),     INTENT(IN) :: kpts
      TYPE(t_sym),      INTENT(IN) :: sym
      TYPE(t_noco),     INTENT(IN) :: noco
      TYPE(t_nococonv), INTENT(IN) :: nococonv
      TYPE(t_stars),    INTENT(IN) :: stars
      TYPE(t_enpara),   INTENT(IN) :: enpara
      TYPE(t_mpi),      INTENT(IN) :: fmpi
      TYPE(t_potden),   INTENT(IN) :: vtot
      INTEGER,          INTENT(IN) :: eig_id
      REAL,             INTENT(IN) :: ef   !> only so the selector can report in eV from E_F
      !> (n_atom) how many Wannier functions rho puts on each atom. Left unallocated
      !> unless the projections came from rho: then nobody measured it.
      INTEGER, ALLOCATABLE, INTENT(OUT) :: nw_atom(:)
      !> (3, num_wann) where each function sits, FRACTIONAL, for Wannier90's guiding
      !> centres. Left unallocated on the typed-list route, which knows its centres from
      !> the sites in <wannierproj> and fills them in init_wannierlib instead.
      REAL,    ALLOCATABLE, INTENT(OUT) :: guide_frac(:, :)
      TYPE(t_radfun),   INTENT(IN) :: radfun(:)
      INTEGER, INTENT(IN) :: distk(:)          !> (nkptf) owning rank of each k
      REAL,    INTENT(IN) :: kdiff(:, :)
      INTEGER, INTENT(IN) :: nntot_w90
      INTEGER, INTENT(IN) :: jspin             !> the channel being wannierised
      LOGICAL, INTENT(IN) :: l_wannierlib_spinors
      COMPLEX, ALLOCATABLE, INTENT(OUT) :: amn(:, :, :)     !> (num_bands, num_wann, nkptf)
      COMPLEX, ALLOCATABLE, INTENT(OUT) :: mmn(:, :, :, :)  !> (nb, nb, nntot, nk_loc)

      INTEGER :: ikpt, ib, ierr, irec, ik_local, nk_local
      INTEGER :: jspin_comp, jspin_rad, jspin_rad_done, isp_c
      INTEGER, ALLOCATABLE :: ev_list(:)
      COMPLEX, ALLOCATABLE :: ujug(:, :, :, :, :, :)
      TYPE(t_lapw) :: lapw
      TYPE(t_mat),    POINTER :: zmat_p(:)    !> into the factory cache
      TYPE(t_abc),    POINTER :: abc_p(:, :)  !> likewise
      COMPLEX, ALLOCATABLE :: ovl_chk(:, :), ovl_novac(:, :)
      TYPE(t_melem_vacabc) :: vac_chk
      TYPE(t_spinor_layout) :: layout_chk
      LOGICAL :: l_chk
      TYPE(t_proj_select)  :: sel
      INTEGER, ALLOCATABLE :: wf_atom_gc(:)
      INTEGER :: iwf_gc
      COMPLEX, ALLOCATABLE :: c_sel(:, :)
      REAL,    ALLOCATABLE :: eig_sel(:)
      LOGICAL :: l_sel, l_derive
      COMPLEX, ALLOCATABLE :: c_all(:, :, :), v_sel(:, :)
      INTEGER :: n_pass_sel, n_shells
      REAL :: share_worst

      ! calculate the  matrices for all k-points
      ALLOCATE (amn(this%num_bands, this%num_wann, kpts%nkptf), stat=ierr, source=cmplx(0.0, 0.0))
      IF (ierr /= 0) CALL juDFT_error('wannierlib failed allocating amn buffer', calledby='wannierlib_build_amn_mmn')

      nk_local = COUNT(distk == fmpi%irank)
      ALLOCATE(mmn(this%num_bands, this%num_bands, nntot_w90, nk_local), stat=ierr, source=cmplx(0.0, 0.0))
      IF (ierr /= 0) CALL juDFT_error('wannierlib failed allocating local mmn buffer', calledby='wannierlib_build_amn_mmn')

      !> M(k,k) = 1 is a property of the WHOLE state, and a spinor arrives one component
      !> at a time -- the component loop below is the outer one, so the two halves of a
      !> given k are visited passes apart. The accumulator therefore lives out here, is
      !> added to once per component, and is judged when they are all in. Taking the
      !> verdict inside the loop measured half a wavefunction and reported a deviation of
      !> 1 for every spin-orbit run we have.
      !>
      !> Two of them on a film: the same sum without the vacuum expansion says how much of
      !> the identity the two inner regions already carry, so the gap between the lines is
      !> the vacuum contribution, which is what tells a wrong vacuum term from a small one.
      l_chk = (distk(1) == fmpi%irank)
      IF (l_chk) THEN
         ALLOCATE (ovl_chk(manifold%num_bands, manifold%num_bands), source=CMPLX(0.0, 0.0))
         IF (input%film) ALLOCATE (ovl_novac(manifold%num_bands, manifold%num_bands), &
                                   source=CMPLX(0.0, 0.0))
      END IF

      !> The channel density matrix of the fixed s,p,d,f set: the columns of A_mn are
      !> its heaviest eigenvectors. Its accumulator lives out here for the same reason
      !> ovl_chk's does: on a spinor run the two halves of one k arrive passes apart
      !> and belong in the same sum.
      !> <projections from="rho"/>: the amn columns are the heaviest hybrids of the channel
      !> density matrix. How MANY there are was already settled -- by the <wannierproj>
      !> list if one was written, otherwise by the frozen window and the shells -- and what
      !> is left is WHICH channel combinations they are. The two sources do not contradict
      !> each other, so giving both is allowed and useful: it is how the count can be held
      !> fixed while the trial functions change, which is the only way to measure what they
      !> are worth.
      l_derive = this%l_proj_from_rho

      !> A spinor run derives too. Its channels carry spin -- 32 per atom against the 16
      !> of a collinear run -- so the hybrids and the frozen states are the same kind of
      !> number, and C is rotated into one global spin frame before it reaches rho, so a
      !> hybrid asking for up on two atoms asks for the same thing on both. The trial
      !> functions then come out spin-mixed, which is what spin-orbit coupling needs.

      !> l_derive forces the selector on even when there is nothing to disentangle: with
      !> num_bands == num_wann there is no subspace to choose, but rho is still what says
      !> which channels the functions are made of.
      l_sel = (this%num_bands > this%num_wann) .OR. l_derive
      n_pass_sel = 0
      IF (l_sel) THEN
         !> 0 on a spinor run: there is one rho and it belongs to both components. On a
         !> collinear one the caller is inside a loop over jspin and each pass is its own
         !> independent problem, so the report has to say which.
         CALL sel%init(atoms, sym, this%num_bands, this%dis_froz_min, this%dis_froz_max, ef, &
                       MERGE(0, jspin, l_wannierlib_spinors), &
                       this%num_bands == this%num_wann, l_spinor=l_wannierlib_spinors, &
                       nococonv=nococonv)
         !> init can switch the selector off by itself -- an empty frozen window, or one
         !> that was never filled in -- and it prints why when it does. Everything below
         !> is gated on l_sel, which was decided from the counts alone, so without this
         !> the run walks on into build_c holding a selector with nothing built and dies
         !> on an internal message naming no cause anyone can act on. Reached from a
         !> <wannierproj> list with numBands above num_wann and no <disentanglement>.
         IF (.NOT. sel%active) THEN
            IF (l_derive) CALL juDFT_error( &
               'wannierlib: <projections from="rho"/> has no frozen window to work from', &
               hint='state disFrozMin and disFrozMax in <disentanglement>, or leave '// &
                    '<disentanglement> out so that every band of the window counts', &
               calledby='wannierlib_build_amn_mmn')
            l_sel = .FALSE.
         END IF
      END IF
      IF (l_sel) THEN
         ALLOCATE (c_sel(this%num_bands, sel%n_chan), source=CMPLX(0.0, 0.0))
         ALLOCATE (eig_sel(this%max_band), source=0.0)
         !> C of every k this rank owns, kept so the contraction after the loop costs no
         !> second pass over the eigenvectors. One k slice wide, not the whole mesh: the
         !> amn can afford the full mesh because it is num_wann columns, this is n_chan.
         IF (l_derive) ALLOCATE (c_all(this%num_bands, sel%n_chan, MAX(nk_local, 1)), &
                                 source=CMPLX(0.0, 0.0))
      END IF

      jspin_rad_done = -1
      DO jspin_comp = MERGE(1, jspin, l_wannierlib_spinors), MERGE(2, jspin, l_wannierlib_spinors)
         ! jspin_comp = the eig record (spinor up/down); jspin_rad = the radial index.
         jspin_rad = radial_slot(radfun, jspin_comp)
         n_pass_sel = n_pass_sel + 1
         IF (l_sel) CALL sel%radial(atoms, radfun, jspin_rad)
         !> These depend on the radial set and on nothing else in this loop. With a single
         !> potential both spinor components read the same set, so the second pass would
         !> rebuild an identical array -- and it is the largest thing built here, lm by lm
         !> by radial pair by type by neighbour.
         IF (jspin_rad /= jspin_rad_done) THEN
            CALL melem_ujugaunt(atoms, cell, nntot_w90, kdiff, radfun, radfun, jspin_rad, jspin_rad, .FALSE., 1, ujug)
            jspin_rad_done = jspin_rad
         END IF

         !> What the outer window can carry, which is less than the band window whenever the
         !> window cuts into the manifold. Measured in wannierlib_num_wann_from_window.
         IF (this%num_wann_roof > 0) sel%n_room = MIN(sel%n_band, this%num_wann_roof)
         ev_list = [(ib, ib = this%min_band, this%max_band)]
         ik_local = 0
         DO ikpt = 1, kpts%nkptf
            IF (distk(ikpt) /= fmpi%irank) CYCLE   ! each rank computes only its k-slice -> parallel eigenvector I/O
            !> This k stays put while its neighbours come and go: mmnkb asks the factory
            !> for one per b, and without the anchor this one would be the oldest by the
            !> third of them and be overwritten under the pointers held here.
            CALL lapw%init(input, noco, nococonv, kpts, atoms, sym, ikpt, cell)
            CALL matrix_element_states(eig_id, ikpt, input, atoms, sym, cell, noco, &
                                       nococonv, enpara, lapw, vtot, fmpi, zmat_p, abc_p, &
                                       ev_list=ev_list, &
                                       l_both_spinors=(noco%l_soc .AND. .NOT. noco%l_noco), &
                                       kpts=kpts, l_anchor=.TRUE.)
            !> Non-collinearly the whole spinor is one record; otherwise each channel is
            !> its own and the spin block is reached by row offset further down.
            irec = MERGE(1, jspin_comp, noco%l_noco)

            IF (.NOT. l_derive) &
            CALL wannierlib_amn(this, atoms, kpts, ikpt, radfun, abc_p(jspin_comp, :), l_wannierlib_spinors, jspin_comp, jspin_rad, amn(:, :, ikpt))

            !> The selector builds its own C from abc_p rather than reading the amn: the
            !> amn carries only the channels <wannierproj> asked for, and the channel set
            !> here is s,p,d,f whatever the run selected. The eigenvalues come from the
            !> eigenvector file at the parent point, the way wannierlib_cf reads them.
            IF (l_sel .AND. n_pass_sel == 1) THEN
               eig_sel = 0.0
               CALL read_eig(eig_id, kpts%bkp(ikpt), jspin_comp, eig=eig_sel)
               !> On a spinor run BOTH components of this k are already in abc_p -- the
               !> factory filled them in one call -- so C is built in two halves here and
               !> rho CARRIES the spin index instead of tracing over it. Collinearly the
               !> loop has one pass, n_sp is 1, and this is the single call it always was.
               DO isp_c = 1, sel%n_sp
                  CALL sel%build_c(atoms, &
                     abc_p(MERGE(isp_c, jspin_comp, l_wannierlib_spinors), :), c_sel, isp_c)
               END DO
               !> Out of each atom's own spin frame and into the global one, now that
               !> both components are in. A no-op collinearly.
               CALL sel%to_global(c_sel)
               !> The states of this k are counted here and only here.
               CALL sel%add_kpoint(c_sel, eig_sel(this%min_band:this%max_band), &
                                   1.0 / REAL(kpts%nkptf), .TRUE.)
               !> ik_local has not been advanced for this k yet -- it is bumped further down,
               !> where the mmn needs it -- so this is the slot this k is about to take.
               IF (l_derive) c_all(:, :, ik_local + 1) = c_sel
            END IF

            !> One k is enough for an invariant: it tests the regions, not the mesh.
            IF (ikpt == 1 .AND. l_chk) THEN
               CALL layout_chk%init(input, noco, lapw, atoms)
               IF (input%film) THEN
                  CALL vac_chk%calc(vacuum, cell, enpara, vtot, lapw, jspin_rad, &
                                    zmat_p(irec), manifold%num_bands, &
                                    ioff=layout_chk%row_offset(jspin_comp))
                  CALL melem_overlap_identity_add(stars, atoms, cell, lapw, zmat_p(irec), &
                                                  abc_p(jspin_comp, :), radfun, jspin_rad, &
                                                  layout_chk%row_offset(jspin_comp), ovl_novac)
                  CALL melem_overlap_identity_add(stars, atoms, cell, lapw, zmat_p(irec), &
                                                  abc_p(jspin_comp, :), radfun, jspin_rad, &
                                                  layout_chk%row_offset(jspin_comp), ovl_chk, &
                                                  vac=vac_chk)
               ELSE
                  CALL melem_overlap_identity_add(stars, atoms, cell, lapw, zmat_p(irec), &
                                                  abc_p(jspin_comp, :), radfun, jspin_rad, &
                                                  layout_chk%row_offset(jspin_comp), ovl_chk)
               END IF
            END IF

            ik_local = ik_local + 1
            CALL wannierlib_mmnkb(manifold, bmesh, ikpt, kpts, &
                                  ujug, atoms, cell, input, sym, noco, nococonv, &
                                  abc_p(jspin_comp, :), jspin_comp, jspin_rad, eig_id, stars, lapw, &
                                  zmat_p(irec), mmn, ik_local, enpara, vtot, fmpi, vacuum, radfun)
         END DO

      END DO

      IF (l_sel) THEN
         CALL sel%reduce(fmpi%mpi_comm, fmpi%isize)
         !> On rank 0 alone: diagonalising everywhere would be isize copies of the same
         !> zheev with all but one thrown away -- and the concurrent MKL calls change the
         !> thread split, which moves rank 0's own eigenvectors by roundoff.
         IF (fmpi%irank == 0) THEN
            CALL sel%diagonalise()
            CALL sel%report(matrix=this%l_proj_print_matrix)
         END IF
         !> The same question, now of the FULL rho. num_wann was set before the run began,
         !> from a coarse sum over a stride of the mesh, and this is the first point at
         !> which the whole of rho exists. It cannot change the count here -- init_w90 has
         !> closed Wannier90's options and a second w90_input_setopt fails -- so when the
         !> two answers differ it says so, which is the only check the coarse sum has.
         IF (fmpi%irank == 0) THEN
            n_shells = sel%count_shells(MERGE(this%num_wann_floor, this%num_wann, &
                                              this%l_num_wann_from_window))
            !> On BOTH paths. It used to speak only when num_wann had come from the
            !> frozen window, so on a run with no disentanglement the ladder could print a
            !> number the run never used and nothing said so -- it read 8 on WannFeBcc,
            !> which wannierised 6, in silence.
            IF (n_shells /= this%num_wann) THEN
               WRITE (oUnit, '(/,a,i0,a,i0)') '  wannierlib: WARNING the full rho asks for ', &
                  n_shells, ' functions and the run is using ', this%num_wann
               IF (this%l_num_wann_from_window) THEN
                  WRITE (oUnit, '(a)') '    the coarse sum that set num_wann does not agree '// &
                                       'with the whole mesh'
               ELSE
                  WRITE (oUnit, '(a)') '    num_wann is the band window''s own count here, so '// &
                                       'the shells disagreeing with it is worth a look'
               END IF
            END IF
         END IF

         !> A_mn = <psi_m|g_v> with |g_v> = sum_mu V(mu,v)|g_mu>: C contracted with the
         !> num_wann heaviest hybrids of rho. Only rank 0 diagonalised -- reporting is what
         !> does it -- so V is sent to the others first.
         IF (l_derive) THEN
            CALL sel%bcast_vec(fmpi%mpi_comm, fmpi%isize, fmpi%irank)
            v_sel = sel%trial(this%num_wann)
            !> Which atom each of those functions sits on, for the consumers that ask
            !> per atom. Measured here rather than stated, so it also says how firmly.
            ALLOCATE (wf_atom_gc(this%num_wann), source=0)
            CALL sel%atom_share(this%num_wann, nw_atom, share_worst, wf_atom=wf_atom_gc)
            !> The same assignment, kept per function instead of counted per atom: the
            !> guiding centre of a function derived from rho is the site of the atom
            !> carrying most of its weight. taual is already fractional.
            ALLOCATE (guide_frac(3, this%num_wann))
            DO iwf_gc = 1, this%num_wann
               guide_frac(:, iwf_gc) = atoms%taual(:, wf_atom_gc(iwf_gc))
            END DO
            IF (fmpi%irank == 0) THEN
               WRITE (oUnit, '(/,a)') '  wannierlib: Wannier functions per atom, from rho'
               WRITE (oUnit, '(a,24i4)') '    per atom                 : ', nw_atom
               WRITE (oUnit, '(a,f8.3)') '    weakest atom assignment  :', share_worst
               IF (share_worst < 0.5) &
                  WRITE (oUnit, '(a)') '    WARNING one function puts less than half its '// &
                     'weight on the atom it is counted on, so a per-atom split of it '// &
                     'means little'
            END IF
            ik_local = 0
            DO ikpt = 1, kpts%nkptf
               IF (distk(ikpt) /= fmpi%irank) CYCLE
               ik_local = ik_local + 1
               amn(:, :, ikpt) = MATMUL(c_all(:, :, ik_local), v_sel)
            END DO
            DEALLOCATE (c_all, v_sel)
         END IF
         DEALLOCATE (c_sel, eig_sel)
      END IF

      IF (l_chk) THEN
         IF (input%film) CALL melem_overlap_identity_report(ovl_novac, 1, l_vac=.FALSE.)
         CALL melem_overlap_identity_report(ovl_chk, 1, l_vac=input%film)
         DEALLOCATE (ovl_chk)
         IF (ALLOCATED(ovl_novac)) DEALLOCATE (ovl_novac)
      END IF
      IF (ALLOCATED(ujug)) DEALLOCATE (ujug)
   END SUBROUTINE wannierlib_build_amn_mmn


   ! Complete the distributed amn: each rank filled only its distk k-slice (zeros elsewhere),
   ! so an MPI_ALLREDUCE(SUM) reassembles the full amn on every rank (needed by w90_set_u_opt).
   SUBROUTINE wannierlib_reduce_amn(fmpi, amn)
      TYPE(t_mpi), INTENT(IN) :: fmpi
      COMPLEX, INTENT(INOUT) :: amn(:, :, :)
#ifdef CPP_MPI
      INTEGER :: ierr
      IF (fmpi%isize > 1) &
         CALL MPI_ALLREDUCE(MPI_IN_PLACE, amn, SIZE(amn), MPI_DOUBLE_COMPLEX, MPI_SUM, fmpi%mpi_comm, ierr)
#endif
   END SUBROUTINE wannierlib_reduce_amn

   ! Reassemble the full-mesh mmn so it can be written as one file. amn is allocated over
   ! every k and left at zero outside each rank's slice, so summing completes it; mmn is
   ! stored compactly as (nb, nb, nntot, nk_local) indexed by POSITION within the slice, so
   ! the slices have to be placed at their global k before being summed. The local order is
   ! ascending global k (wannierlib_build_amn_mmn fills it in that order), and every k is
   ! owned by exactly one rank, so the sum is a copy. This is the one full-mesh buffer the
   ! distributed post-processing otherwise avoids, so it is allocated only when asked for.
   SUBROUTINE wannierlib_gather_mmn(fmpi, distk, nkptf, mmn_loc, mmn_full)
      TYPE(t_mpi), INTENT(IN) :: fmpi
      INTEGER, INTENT(IN) :: distk(:)             ! (nkptf) owning rank of each k
      INTEGER, INTENT(IN) :: nkptf
      COMPLEX, INTENT(IN) :: mmn_loc(:, :, :, :)  ! (nb, nb, nntot, nk_local)
      COMPLEX, ALLOCATABLE, INTENT(OUT) :: mmn_full(:, :, :, :)
      INTEGER :: ikpt, ik_local, ierr
#ifdef CPP_MPI
      INTEGER :: mpi_err
#endif
      ALLOCATE (mmn_full(SIZE(mmn_loc, 1), SIZE(mmn_loc, 2), SIZE(mmn_loc, 3), nkptf), &
                stat=ierr, source=CMPLX(0.0, 0.0))
      IF (ierr /= 0) CALL juDFT_error('wannierlib failed allocating the full mmn buffer', &
                                      calledby='wannierlib_gather_mmn')
      ik_local = 0
      DO ikpt = 1, nkptf
         IF (distk(ikpt) /= fmpi%irank) CYCLE
         ik_local = ik_local + 1
         mmn_full(:, :, :, ikpt) = mmn_loc(:, :, :, ik_local)
      END DO
#ifdef CPP_MPI
      IF (fmpi%isize > 1) &
         CALL MPI_ALLREDUCE(MPI_IN_PLACE, mmn_full, SIZE(mmn_full), MPI_DOUBLE_COMPLEX, &
                            MPI_SUM, fmpi%mpi_comm, mpi_err)
#endif
   END SUBROUTINE wannierlib_gather_mmn
END MODULE m_wannierlib_build_amn_mmn
