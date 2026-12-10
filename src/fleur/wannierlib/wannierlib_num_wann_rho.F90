!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------

!> Takes num_wann from the shells of the channel density matrix, before anything in the
!> run has consumed the count.
!>
!> The floor of the frozen window -- the most states it holds at any one k -- cuts
!> wherever the window happens to fall, so it splits shells. Over eight cases it is
!> right three times and always too low, while the shells of rho are right seven; more
!> functions giving a LOWER spread is what a split shell looks like (Si 7 -> 8 takes
!> Omega from 23.923 to 15.733, MnTe 15 -> 16 from 46.631 to 32.520).
!>
!> The shells can only be asked once rho exists, and rho is a sum over k. Waiting for
!> the k loop in build_amn_mmn is too late: by then the manifold, the matrix elements
!> and Wannier90 itself hold the count, and Wannier90 refuses a second
!> w90_input_setopt -- measured, it stops with 'w90_input_setopt failed'. So this runs
!> a short k loop of its own, here, where num_wann is still free.
!>
!> That loop is coarse on purpose: it strides through the mesh. Only the shell WEIGHTS
!> come from the coarse rho -- the floor the ladder has to clear is handed in from
!> wannierlib_num_wann_from_window, which scans every k -- and build_amn_mmn asks the
!> same question of the full rho later and reports if the two disagree.
MODULE m_wannierlib_num_wann_rho
   USE m_juDFT
   USE m_constants, ONLY: oUnit
   USE m_types_atoms
   USE m_types_cell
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
   USE m_types_wannierlib
   USE m_types_spinor_layout, ONLY: radial_slot
   USE m_matrix_element_factory, ONLY: matrix_element_states
   USE m_wannierlib_proj_select, ONLY: t_proj_select
   USE m_eig66_io, ONLY: read_eig
#ifdef CPP_MPI
   USE mpi
#endif
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: wannierlib_num_wann_from_rho

   !> k points summed for the coarse rho. Each one costs an eigenvector read and one
   !> abcof; what they buy is the ordering of the shells, which is a trace decomposition
   !> and settles long before the mesh does.
   INTEGER, PARAMETER :: N_COARSE_K = 8

CONTAINS

   !> Sums rho over a stride of the mesh, walks the shells, and writes num_wann. Does
   !> nothing unless the projections come from rho AND the count came from the window:
   !> a written <wannierproj> list is the count the user asked for and stands.
   SUBROUTINE wannierlib_num_wann_from_rho(this, atoms, cell, input, kpts, sym, noco, &
                                           nococonv, enpara, fmpi, vtot, eig_id, radfun, &
                                           distk, spinors, ef)
      TYPE(t_wannierlib_wannierize), INTENT(INOUT) :: this
      TYPE(t_atoms),    INTENT(IN) :: atoms
      TYPE(t_cell),     INTENT(IN) :: cell
      TYPE(t_input),    INTENT(IN) :: input
      TYPE(t_kpts),     INTENT(IN) :: kpts
      TYPE(t_sym),      INTENT(IN) :: sym
      TYPE(t_noco),     INTENT(IN) :: noco
      TYPE(t_nococonv), INTENT(IN) :: nococonv
      TYPE(t_enpara),   INTENT(IN) :: enpara
      TYPE(t_mpi),      INTENT(IN) :: fmpi
      TYPE(t_potden),   INTENT(IN) :: vtot
      INTEGER,          INTENT(IN) :: eig_id
      TYPE(t_radfun),   INTENT(IN) :: radfun(:)
      INTEGER,          INTENT(IN) :: distk(:)      !> (nkptf) owning rank of each k
      LOGICAL,          INTENT(IN) :: spinors
      REAL,             INTENT(IN) :: ef            !> so the selector can report from E_F

      TYPE(t_proj_select)  :: sel
      TYPE(t_lapw)         :: lapw
      TYPE(t_mat), POINTER :: zmat_p(:)      !> into the factory cache
      TYPE(t_abc), POINTER :: abc_p(:, :)    !> likewise
      INTEGER, ALLOCATABLE :: ev_list(:)
      COMPLEX, ALLOCATABLE :: c_sel(:, :)
      REAL,    ALLOCATABLE :: eig_sel(:)
      INTEGER :: ikpt, ib, jspin_comp, jspin_rad, n_pass, isp_c
      INTEGER :: n_stride, n_used, n_shells, n_floor, ierr

      IF (.NOT. this%l_proj_from_rho) RETURN
      IF (.NOT. this%l_num_wann_from_window) RETURN

      CALL timestart('num_wann from rho')
      n_floor  = this%num_wann
      n_stride = MAX(1, kpts%nkptf / N_COARSE_K)
      n_used   = (kpts%nkptf + n_stride - 1) / n_stride

      CALL sel%init(atoms, sym, this%num_bands, this%dis_froz_min, this%dis_froz_max, ef, &
                    0, this%num_bands == this%num_wann, l_spinor=spinors, &   ! 0: not one channel
                    nococonv=nococonv)
      ALLOCATE (c_sel(this%num_bands, sel%n_chan), source=CMPLX(0.0, 0.0))
      ALLOCATE (eig_sel(this%max_band), source=0.0)
      !> What the outer window can carry, which is less than the band window whenever the
      !> window cuts into the manifold. Measured in wannierlib_num_wann_from_window.
      IF (this%num_wann_roof > 0) sel%n_room = MIN(sel%n_band, this%num_wann_roof)
      ev_list = [(ib, ib=this%min_band, this%max_band)]

      !> One pass per spinor component, as build_amn_mmn does: both halves of a k land in
      !> the same rho, which is the spinor's density matrix. Only the first pass counts
      !> states, so a k is not counted twice.
      !> Every spin channel, not one: num_wann is a single number for the whole run, so
      !> the rho it comes out of has to span the run. On a spinor the two components of a
      !> state land in the same rho; on a collinear jspins=2 run the two channels do, and
      !> main then wannierises each of them against this one count.
      n_pass = 0
      DO jspin_comp = 1, MERGE(2, input%jspins, spinors)
         jspin_rad = radial_slot(radfun, jspin_comp)
         n_pass = n_pass + 1
         CALL sel%radial(atoms, radfun, jspin_rad)
         DO ikpt = 1, kpts%nkptf, n_stride
            IF (distk(ikpt) /= fmpi%irank) CYCLE   ! each rank keeps to its own k slice
            CALL lapw%init(input, noco, nococonv, kpts, atoms, sym, ikpt, cell)
            CALL matrix_element_states(eig_id, ikpt, input, atoms, sym, cell, noco, &
                                       nococonv, enpara, lapw, vtot, fmpi, zmat_p, abc_p, &
                                       ev_list=ev_list, &
                                       l_both_spinors=(noco%l_soc .AND. .NOT. noco%l_noco), &
                                       kpts=kpts, l_anchor=.TRUE.)
            eig_sel = 0.0
            CALL read_eig(eig_id, kpts%bkp(ikpt), jspin_comp, eig=eig_sel)
            !> On a spinor run both components of this k are in abc_p at once, so C is
            !> built in two halves and rho carries the spin index. The pass loop then has
            !> nothing left to do on its second turn. Collinearly n_sp is 1, each pass
            !> builds the whole C from its own channel, and both land in this one rho as
            !> they always did.
            IF (spinors) THEN
               IF (n_pass > 1) CYCLE
               DO isp_c = 1, sel%n_sp
                  CALL sel%build_c(atoms, abc_p(isp_c, :), c_sel, isp_c)
               END DO
               CALL sel%to_global(c_sel)
               CALL sel%add_kpoint(c_sel, eig_sel(this%min_band:this%max_band), &
                                   1.0 / REAL(n_used), .TRUE.)
            ELSE
               CALL sel%build_c(atoms, abc_p(jspin_comp, :), c_sel, 1)
               CALL sel%add_kpoint(c_sel, eig_sel(this%min_band:this%max_band), &
                                   1.0 / REAL(n_used), n_pass == 1)
            END IF
         END DO
      END DO
      CALL sel%reduce(fmpi%mpi_comm, fmpi%isize)

      !> The floor passed here is the one measured over EVERY k, not the one this short
      !> loop saw: the ladder has to clear the real floor.
      n_shells = n_floor
      IF (fmpi%irank == 0) n_shells = sel%count_shells(n_floor)
#ifdef CPP_MPI
      IF (fmpi%isize > 1) CALL MPI_BCAST(n_shells, 1, MPI_INTEGER, 0, fmpi%mpi_comm, ierr)
#endif

      IF (n_shells > this%num_bands) &
         CALL juDFT_error('wannierlib: the shells of rho ask for more functions than there are bands', &
                          hint='raise numBands: the recipe is twice num_wann', &
                          calledby='wannierlib_num_wann_from_rho')

      IF (fmpi%irank == 0) THEN
         WRITE (oUnit, '(/,a)') '  wannierlib: num_wann from the shells of rho'
         WRITE (oUnit, '(a,i0,a,i0,a)') '    rho summed over ', n_used, ' of ', kpts%nkptf, ' k points'
         WRITE (oUnit, '(a,i0)') '    floor of the frozen window, over every k : ', n_floor
         IF (n_shells > n_floor) THEN
            WRITE (oUnit, '(a,i0,a,i0)') '    the shells raise it                      : ', &
               n_floor, ' -> ', n_shells
         ELSE
            WRITE (oUnit, '(a)') '    the shells ask for no more than the floor'
         END IF
         WRITE (oUnit, '(a,i0)') '    num_wann                                 : ', MAX(n_shells, n_floor)
      END IF

      this%num_wann = MAX(n_shells, n_floor)
      CALL timestop('num_wann from rho')
   END SUBROUTINE wannierlib_num_wann_from_rho

END MODULE m_wannierlib_num_wann_rho
