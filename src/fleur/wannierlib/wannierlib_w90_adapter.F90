!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions 
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_wannierlib_w90_adapter
  USE m_constants, ONLY : oUnit, namat_const, hartree_to_ev_const, bohr_to_angstrom_const, fpi_const
  USE m_juDFT
  USE m_judft_string, ONLY : int2str
  USE m_xmlOutput
  USE m_types_atoms
  USE m_types_cell
  USE m_types_kpts
  USE m_wgauge_mesh, ONLY: wgauge_mp_grid
  USE m_types_mpi
  USE m_types_wannierlib
  USE m_types_wgauge_bmesh
#ifdef CPP_WANNLIB_API
  USE w90_library, ONLY : lib_common_type, w90_set_comm, w90_set_option, w90_input_setopt, &
                          w90_get_nn, w90_get_nnkp, w90_get_gkpb, w90_set_eigval, &
                          w90_set_u_opt, w90_set_m_local, w90_set_u_matrix, &
                          w90_disentangle, w90_project_overlap, w90_wannierise, w90_create_kmesh, &
                          w90_get_centres, w90_get_spreads, w90_transport, &
                          w90_print_info
  USE w90_library_extra, ONLY : write_chkpt
#endif
  IMPLICIT NONE

  !> The ceiling on the shell search, and the end of it that costs: Wannier90 sets no upper
  !> bound of its own and dimensions one nnshell(num_kpts, search_shells) table from whatever
  !> it is handed -- 16 MB at 4096 k-points with this value, which is nothing next to what a
  !> run of that size already holds. 1000 reaches the out-of-plane shell of every film mesh
  !> this is used with, through 64x64x1. init_w90 derives the number it actually passes, and
  !> says there why a film is what makes this a parameter at all; only a dense film comes near
  !> this bound.
  INTEGER, PARAMETER :: WANNIERLIB_SEARCH_SHELLS = 1000

  !> The floor. Wannier90's own default, and the value its shell search is tuned for: a
  !> bulk mesh never needs more, and asking for fewer saves nothing measurable.
  INTEGER, PARAMETER :: WANNIERLIB_MIN_SEARCH_SHELLS = 36

  !> What the shell search was actually run with, for whoever has to declare it downstream:
  !> the .win an export writes has to name the value the overlaps were built with, and since
  !> that value is derived per mesh it cannot be read off a constant. -1 until init_w90 sets it.
  INTEGER :: wl_search_shells = -1

  PRIVATE
  PUBLIC :: init_w90, run_w90, wannierlib_get_bmesh, report_w90, wl_search_shells
  PUBLIC :: wl_w90_seedname
  !> for the centre-orbit diagnostic, which needs the centres the gauge produced
  PUBLIC :: gauge_centres
#ifdef CPP_WANNLIB_API
  TYPE(lib_common_type), SAVE, PUBLIC :: wannierlib_w90main
#endif
CONTAINS

  SUBROUTINE init_w90(this, atoms, cell, kpts, fmpi, spinors, nntot_w90, nnkp, gkpb, distk)
    TYPE(t_wannierlib_wannierize), INTENT(IN) :: this
    TYPE(t_atoms), INTENT(IN) :: atoms
    TYPE(t_cell), INTENT(IN) :: cell
    TYPE(t_kpts), INTENT(IN) :: kpts
    TYPE(t_mpi), INTENT(IN) :: fmpi
    LOGICAL, INTENT(IN) :: spinors
    INTEGER, INTENT(OUT) :: nntot_w90
    INTEGER, ALLOCATABLE, INTENT(OUT) :: nnkp(:, :)
    INTEGER, ALLOCATABLE, INTENT(OUT) :: gkpb(:, :, :)
    INTEGER, INTENT(IN) :: distk(:)

    IF (.NOT.this%l_wannierize) RETURN

#ifndef CPP_WANNLIB_API
    CALL juDFT_error('wannierlib requires Wannier90 module API (w90_library). Rebuild with CPP_WANNLIB_API and matching w90_library.mod.', &
                     calledby='init_w90')
#else
    
    call timestart('init_w90')
    CALL set_w90_options(this, atoms, cell, kpts, fmpi, spinors, distk)
    CALL get_w90_topology(kpts, nntot_w90, nnkp, gkpb)
    call timestop('init_w90')
#endif
  END SUBROUTINE init_w90


#ifdef CPP_WANNLIB_API
  !> Hand Wannier90 everything the input states, and commit it. Nothing is decided here:
  !> what is set is what <wannierlib> carries, converted where the two differ on units --
  !> Hartree here and electronvolt there, Bohr here and Angstrom there.
  SUBROUTINE set_w90_options(this, atoms, cell, kpts, fmpi, spinors, distk)
    TYPE(t_wannierlib_wannierize), INTENT(IN) :: this
    TYPE(t_atoms), INTENT(IN) :: atoms
    TYPE(t_cell), INTENT(IN) :: cell
    TYPE(t_kpts), INTENT(IN) :: kpts
    TYPE(t_mpi), INTENT(IN) :: fmpi
    LOGICAL, INTENT(IN) :: spinors
    INTEGER, INTENT(IN) :: distk(:)

    INTEGER :: na, itype, ierr, i, n_shells
    INTEGER :: mp_grid(3)
    REAL :: mesh_step(3), det_b, v_mesh
    LOGICAL :: gamma_only
    CHARACTER(LEN=2) :: atom_symbol
    CHARACTER(LEN=32) :: seedname
    CHARACTER(LEN=128), ALLOCATABLE :: atoms_frac(:)

    CALL w90_set_comm(wannierlib_w90main, fmpi%mpi_comm)

    mp_grid = wgauge_mp_grid(kpts)
    gamma_only = .FALSE.  !TODO: determine from kpts if this is a gamma-only calculation
 

    CALL w90_set_option(wannierlib_w90main, 'num_bands', this%num_bands)
    CALL w90_set_option(wannierlib_w90main, 'num_kpts', kpts%nkptf)
    CALL w90_set_option(wannierlib_w90main, 'num_wann', this%num_wann)
    CALL w90_set_option(wannierlib_w90main, 'num_atoms', atoms%nat)
    CALL w90_set_option(wannierlib_w90main, 'mp_grid', mp_grid)
    CALL w90_set_option(wannierlib_w90main, 'kpoints', kpts%bkf)
    CALL w90_set_option(wannierlib_w90main, 'unit_cell_cart', bohr_to_angstrom_const*cell%amat)
    CALL w90_set_option(wannierlib_w90main, 'distk', distk)

    ALLOCATE(atoms_frac(atoms%nat), stat=ierr)
    IF (ierr /= 0) CALL juDFT_error('wannierlib failed allocating atoms_frac buffer', calledby='set_w90_options')
    DO na = 1, atoms%nat
      itype = atoms%itype(na)
      atom_symbol = ADJUSTL(namat_const(atoms%nz(itype)))
      WRITE(atoms_frac(na), '(a,1x,3(f24.16,1x))') TRIM(atom_symbol), atoms%taual(1, na), atoms%taual(2, na), atoms%taual(3, na)
    END DO
    !CALL w90_set_option(wannierlib_w90main, 'atoms_frac', atoms_frac)

    CALL w90_set_option(wannierlib_w90main, 'gamma_only', gamma_only)
    CALL w90_set_option(wannierlib_w90main, 'spinors', spinors)
    CALL w90_set_option(wannierlib_w90main, 'dump_inputs', .FALSE.)
    !> >= 0 and not > 0: num_iter = 0 is a value the schema documents -- no minimisation,
    !> the projection gauge kept -- and the sentinel for silence is -1. Guarding on > 0 let
    !> a requested 0 fall through to Wannier90's own default of 100 iterations, so an input
    !> asking for no minimisation quietly got a hundred steps of it.
    IF (this%dis_num_iter >= 0) CALL w90_set_option(wannierlib_w90main, 'dis_num_iter', this%dis_num_iter)  ! disentanglement (XML numIter)
    IF (this%num_iter >= 0)     CALL w90_set_option(wannierlib_w90main, 'num_iter', this%num_iter)          ! MLWF/wannierise (XML wannIter)
    !> How many neighbour shells w90 may try before it gives up on the B1 condition. It is
    !> read off the mesh rather than fixed, because the b-vectors have to span every
    !> direction: the search has to reach the longest mesh step, max_i |b_i|/n_i. The number
    !> of mesh vectors shorter than that radius is (4pi/3)R^3 over the volume one of them
    !> occupies, and a shell groups vectors of equal length, so that count bounds the shells
    !> needed from above.
    !>
    !> A FILM is what makes this a real parameter. The out-of-plane reciprocal vector keeps
    !> the fixed length 2pi/dtilda while the in-plane ones shrink as the mesh is refined, so
    !> the one shell that carries any z information sinks further down a list ordered by
    !> length with every refinement. Run out of list before reaching it and Wannier90 rejects
    !> shell after shell by SVD and stops. Its own default of 36 runs out at 14x14x1, where
    !> this asks for 258; the classic path writes 200 into the .win (wann_wan90prep.F:387).
    !>
    !> The bounds keep this no worse than the flat ceiling it replaces. An 8x8x8 bulk mesh
    !> asks for 6 and takes the floor, which cuts the search from 18.4 s to 0.7 s with Omega
    !> unchanged to nine decimals; a 48x48x1 film asks for 3030 and takes the ceiling.
    DO i = 1, 3
       mesh_step(i) = NORM2(cell%bmat(i, :)) / REAL(mp_grid(i))
    END DO
    det_b = cell%bmat(1,1)*(cell%bmat(2,2)*cell%bmat(3,3) - cell%bmat(2,3)*cell%bmat(3,2)) &
          - cell%bmat(1,2)*(cell%bmat(2,1)*cell%bmat(3,3) - cell%bmat(2,3)*cell%bmat(3,1)) &
          + cell%bmat(1,3)*(cell%bmat(2,1)*cell%bmat(3,2) - cell%bmat(2,2)*cell%bmat(3,1))
    v_mesh = ABS(det_b) / REAL(PRODUCT(mp_grid))
    IF (this%search_shells > 0) THEN
       n_shells = this%search_shells
       WRITE (oUnit, '(a,i6,a)') 'wannierlib: searching ', n_shells, &
          ' neighbour shells, as the input asks'
    ELSE
       IF (v_mesh > 0.0) THEN
          n_shells = CEILING(fpi_const / 3.0 * MAXVAL(mesh_step)**3 / v_mesh)
          n_shells = MIN(WANNIERLIB_SEARCH_SHELLS, MAX(WANNIERLIB_MIN_SEARCH_SHELLS, n_shells))
       ELSE
          n_shells = WANNIERLIB_SEARCH_SHELLS
       END IF
       WRITE (oUnit, '(a,i6,a,f10.5,a)') 'wannierlib: searching ', n_shells, &
          ' neighbour shells, to reach the longest mesh step ', MAXVAL(mesh_step), ' bohr-1'
    END IF
    wl_search_shells = n_shells
    CALL w90_set_option(wannierlib_w90main, 'search_shells', n_shells)
    !> How close two |b| have to be to count as one shell, and how exactly the completeness
    !> relation has to hold. Silence leaves Wannier90 on its own 1e-6.
    IF (this%kmesh_tol >= 0.0) CALL w90_set_option(wannierlib_w90main, 'kmesh_tol', this%kmesh_tol)
    !> Only when there is a subspace to choose. With as many bands as Wannier functions
    !> Wannier90 runs no disentanglement, and bounds handed to it for a step it does not
    !> take make it refuse the run with "check disentanglement frozen windows".
    !>
    !> wannierlib_default_windows carries the same guard, but it runs before the count is
    !> settled, so on a run that derives num_wann from rho it is evaluated against 0 and
    !> cannot fire -- it then fills the outer window and sets dis_froz_min from it while
    !> dis_froz_max stays 0.0, which is the inconsistent pair Wannier90 rejects. Here the
    !> count is known, so here the guard works.
    IF (this%num_bands > this%num_wann) THEN
       CALL w90_set_option(wannierlib_w90main, 'dis_win_min', hartree_to_ev_const*this%dis_win_min)
       CALL w90_set_option(wannierlib_w90main, 'dis_win_max', hartree_to_ev_const*this%dis_win_max)
       CALL w90_set_option(wannierlib_w90main, 'dis_froz_min', hartree_to_ev_const*this%dis_froz_min)
       CALL w90_set_option(wannierlib_w90main, 'dis_froz_max', hartree_to_ev_const*this%dis_froz_max)
    END IF
    IF (this%dis_mix_ratio > 0.0) CALL w90_set_option(wannierlib_w90main, 'dis_mix_ratio', this%dis_mix_ratio)
    IF (this%dis_conv_tol > 0.0) CALL w90_set_option(wannierlib_w90main, 'dis_conv_tol', this%dis_conv_tol)  ! disentanglement (XML disConvTol)
    IF (this%conv_tol > 0.0)     CALL w90_set_option(wannierlib_w90main, 'conv_tol', this%conv_tol)          ! MLWF/wannierise (XML wannConvTol)
    !> Without a window the MLWF iteration never tests the tolerance it was just given: the
    !> Wannier90 reader forces conv_window to -1 and the check in wannierise.F90 asks for
    !> above one, so conv_tol alone buys nothing there and the run costs its whole num_iter.
    !> The disentanglement is not in that position -- its window defaults to 3 and a negative
    !> one is an input error. Both are said only when asked, so silence keeps the behaviour
    !> every stored reference was made with.
    IF (this%dis_conv_window > 0) CALL w90_set_option(wannierlib_w90main, 'dis_conv_window', this%dis_conv_window)
    IF (this%conv_window > 0)     CALL w90_set_option(wannierlib_w90main, 'conv_window', this%conv_window)
    !> Projectability disentanglement: set only when asked, so silence leaves Wannier90 on
    !> its own energy-window default. Either the thresholds or the automatic search goes
    !> over, never both: W90 validates the thresholds to [0,1] and aborts outright when an
    !> explicit dis_proj_auto arrives beside them. Handing over neither is not an option
    !> here, because W90 defaults dis_proj_auto to true and would then choose for us.
    IF (this%dis_froz_proj) THEN
       CALL w90_set_option(wannierlib_w90main, 'dis_froz_proj', .TRUE.)
       IF (this%dis_proj_auto) THEN
          CALL w90_set_option(wannierlib_w90main, 'dis_proj_auto', .TRUE.)
          CALL w90_set_option(wannierlib_w90main, 'dis_proj_auto_num_classes', &
                              this%dis_proj_auto_num_classes)
       ELSE
          CALL w90_set_option(wannierlib_w90main, 'dis_proj_min', this%dis_proj_min)
          CALL w90_set_option(wannierlib_w90main, 'dis_proj_max', this%dis_proj_max)
       END IF
    END IF
    IF (this%precond) CALL w90_set_option(wannierlib_w90main, 'precond', .TRUE.)                            ! MLWF/wannierise (XML precond)
    !> The order of the finite-difference stencil Wannier90 builds its b-shells with.
    !> Its default is 1, the single-shell formula of Marzari and Vanderbilt, whose error
    !> in the k derivative is O(b^2). What feels it are the quantities DEFINED as a
    !> derivative -- A, and above all C and F, which are second derivatives and so carry
    !> that error squared. Behind the sentinel, like everything optional: silence tells
    !> Wannier90 nothing and leaves it on its own default.
    IF (this%higher_order_n > 0) CALL w90_set_option(wannierlib_w90main, 'higher_order_n', this%higher_order_n)

    !> The keywords are Wannier90's own, spelled as its .win reader spells them:
    !> w90_set_option only appends the pair to a settings store, and what interprets it
    !> later is the very parser that reads a .win. A name it does not know is an error
    !> there, not a silent no-op, so a typo stops the run.
    IF (this%num_cg_steps >= 0)    CALL w90_set_option(wannierlib_w90main, 'num_cg_steps', this%num_cg_steps)
    IF (this%trial_step > 0.0)     CALL w90_set_option(wannierlib_w90main, 'trial_step', this%trial_step)
    IF (this%fixed_step > 0.0)     CALL w90_set_option(wannierlib_w90main, 'fixed_step', this%fixed_step)
    IF (this%guiding_centres)      CALL w90_set_option(wannierlib_w90main, 'guiding_centres', .TRUE.)
    IF (this%num_guide_cycles >= 0) CALL w90_set_option(wannierlib_w90main, 'num_guide_cycles', this%num_guide_cycles)
    IF (this%num_no_guide_iter >= 0) CALL w90_set_option(wannierlib_w90main, 'num_no_guide_iter', this%num_no_guide_iter)
    IF (this%conv_noise_amp > 0.0) CALL w90_set_option(wannierlib_w90main, 'conv_noise_amp', this%conv_noise_amp)
    IF (this%conv_noise_num >= 0)  CALL w90_set_option(wannierlib_w90main, 'conv_noise_num', this%conv_noise_num)

    !> <transport>: Wannier90's ballistic conductance. one_dim_axis is NOT optional once the
    !> stage is on -- w90_input_setopt below refuses the input without it -- so it is set from
    !> the same block that switches the stage on and cannot be left behind. Only the bulk mode
    !> is offered: it asks for a periodic direction and nothing else, while lcr wants a
    !> lead-conductor-lead cell that no case here has, and an option that cannot be exercised
    !> is a promise the schema cannot keep.
    IF (this%l_transport) THEN
       CALL w90_set_option(wannierlib_w90main, 'transport', .TRUE.)
       CALL w90_set_option(wannierlib_w90main, 'transport_mode', 'bulk')
       SELECT CASE (this%tran_axis)
       CASE (1)
          CALL w90_set_option(wannierlib_w90main, 'one_dim_axis', 'x')
       CASE (2)
          CALL w90_set_option(wannierlib_w90main, 'one_dim_axis', 'y')
       CASE (3)
          CALL w90_set_option(wannierlib_w90main, 'one_dim_axis', 'z')
       CASE DEFAULT
          CALL juDFT_error('wannierlib: <transport> needs axis="x", "y" or "z"', &
                           calledby='set_w90_options')
       END SELECT
       !> The transport stage translates the Wannier centres into one cell before it cuts
       !> the principal layers, and by default it takes the centre of that cell from the
       !> ATOMIC POSITIONS. Wannier90 never gets them from us and cannot: atoms_frac is a
       !> .win BLOCK, and w90_set_option has no overload for an array of strings -- only a
       !> scalar one -- so there is no call that would deliver them. Its own interface
       !> carries a commented-out w90_set_option_b1d, so the gap is known upstream.
       !>
       !> With no atoms the average is a sum of nothing over a count of nothing, and
       !> hamiltonian.F90 divides by atom_data%num_atoms to get NaN centres and a
       !> transmission that is identically zero -- a curve that looks computed and is not.
       !> Naming the centre explicitly is Wannier90's own way out: its reader sets
       !> automatic_translation = .FALSE. as soon as the keyword appears, and the atomic
       !> average is never reached. Half a cell puts the centres in [0,1), the home cell.
       CALL w90_set_option(wannierlib_w90main, 'translation_centre_frac', [0.5, 0.5, 0.5])
       !> Hartree here and eV there, like every other energy that crosses this boundary.
       IF (this%tran_win_min /= this%tran_win_max) THEN
          CALL w90_set_option(wannierlib_w90main, 'tran_win_min', hartree_to_ev_const*this%tran_win_min)
          CALL w90_set_option(wannierlib_w90main, 'tran_win_max', hartree_to_ev_const*this%tran_win_max)
       END IF
       IF (this%tran_energy_step > 0.0) &
          CALL w90_set_option(wannierlib_w90main, 'tran_energy_step', hartree_to_ev_const*this%tran_energy_step)
       !> Hartree and Bohr on this side, electron volts and Angstrom on the other, as for
       !> the windows above and for the cell itself.
       IF (this%tran_hr_cutoff >= 0.0) &
          CALL w90_set_option(wannierlib_w90main, 'hr_cutoff', hartree_to_ev_const*this%tran_hr_cutoff)
       IF (this%tran_dist_cutoff >= 0.0) &
          CALL w90_set_option(wannierlib_w90main, 'dist_cutoff', bohr_to_angstrom_const*this%tran_dist_cutoff)
    END IF

    !> The stem the checkpoint is named after. It is the same stem the .amn, .mmn, .eig
    !> and .win carry, so that the five files a standalone wannier90.x reads sit side by
    !> side under one name and none of them has to be renamed first. The default; the
    !> per-channel rule is wl_w90_seedname, which run_w90 applies once it knows the spin.
    seedname = 'WF1'
    CALL w90_input_setopt(wannierlib_w90main, seedname, oUnit, oUnit, ierr)
    IF (ierr /= 0) CALL juDFT_error('w90_input_setopt failed in wannierlib adapter', calledby='set_w90_options')

    !> Wannier90's own setup header: lattice and reciprocal vectors, cell volume, the sites,
    !> the k-point grid, and the MAIN and WANNIERISE parameter blocks. A standalone
    !> wannier90.x puts all of it at the top of its .wout and a reader looks for it there,
    !> but in library mode none of it is written unless asked, which left the record of a run
    !> split between this file and the structure in out.xml, in different units. Only the
    !> reciprocal vectors were nowhere at all.
    !>
    !> Rank 0 alone: the routine guards its banner that way but not the body, so every rank
    !> would repeat the header. Neither of the two routines it calls takes a communicator,
    !> so there is nothing collective here to deadlock on.
    IF (fmpi%irank == 0) THEN
       CALL w90_print_info(wannierlib_w90main, oUnit, oUnit, ierr)
       IF (ierr /= 0) CALL juDFT_error('w90_print_info failed in wannierlib adapter', &
                                       calledby='set_w90_options')
    END IF
  END SUBROUTINE set_w90_options

  !> The neighbour topology Wannier90 chose, read back out. It is available only once the
  !> options are committed, because that is when the k-mesh exists.
  SUBROUTINE get_w90_topology(kpts, nntot_w90, nnkp, gkpb)
    TYPE(t_kpts), INTENT(IN) :: kpts
    INTEGER, INTENT(OUT) :: nntot_w90
    INTEGER, ALLOCATABLE, INTENT(OUT) :: nnkp(:, :)
    INTEGER, ALLOCATABLE, INTENT(OUT) :: gkpb(:, :, :)

    INTEGER :: nn, ierr

    CALL w90_get_nn(wannierlib_w90main, nn, oUnit, oUnit, ierr)
    IF (ierr /= 0) CALL juDFT_error('w90_get_nn failed in wannierlib adapter', calledby='get_w90_topology')
    nntot_w90 = nn
    IF (nntot_w90 <= 0) CALL juDFT_error('wannierlib invalid nntot from w90_get_nn', calledby='get_w90_topology')

    ALLOCATE(nnkp(kpts%nkptf, nntot_w90), stat=ierr)
    IF (ierr /= 0) CALL juDFT_error('wannierlib failed allocating nnkp', calledby='get_w90_topology')
    CALL w90_get_nnkp(wannierlib_w90main, nnkp, oUnit, oUnit, ierr)
    IF (ierr /= 0) CALL juDFT_error('w90_get_nnkp failed in wannierlib adapter', calledby='get_w90_topology')

    ALLOCATE(gkpb(3, kpts%nkptf, nntot_w90), stat=ierr)
    IF (ierr /= 0) CALL juDFT_error('wannierlib failed allocating gkpb', calledby='get_w90_topology')
    CALL w90_get_gkpb(wannierlib_w90main, gkpb, oUnit, oUnit, ierr)
    IF (ierr /= 0) CALL juDFT_error('w90_get_gkpb failed in wannierlib adapter', calledby='get_w90_topology')
  END SUBROUTINE get_w90_topology
#endif

  !> The stem this adapter hands Wannier90, and therefore the name of the checkpoint it
  !> writes: <stem>.chk. A single channel is WF1; two channels are WF1 and WF2, one per
  !> spin. Asked rather than rebuilt by whoever needs to name that file, so the rule stays
  !> here -- naming what Wannier90 gets is this module's job, and reading the stem back out
  !> of Wannier90's own state from outside would make that state everybody's business.
  !> Outside the Wannier90 guard on purpose: it builds a name out of two integers and
  !> touches nothing of the library, and wannierlib_main asks for it to name the
  !> checkpoint whether or not w90_library is linked in.
  FUNCTION wl_w90_seedname(jspin, n_channels) RESULT(seed)
    INTEGER, INTENT(IN) :: jspin, n_channels
    CHARACTER(LEN=32)   :: seed
    IF (n_channels > 1) THEN
      WRITE (seed, '(a,i0)') 'WF', jspin
    ELSE
      seed = 'WF1'
    END IF
  END FUNCTION wl_w90_seedname

  !> Run the Wannier90 library: hand over the eigenvalues, the overlaps M and the projections A,
  !> then disentangle -> project -> wannierise. Returns the resulting gauge factors, which is all
  !> any downstream consumer needs:
  !>    u_matrix  the MLWF gauge U(k)
  !>    u_opt     the disentanglement matrix (the projections after w90 has processed them)
  !> The full Wannier gauge is V(k) = u_opt(k) . u_matrix(k). Evaluating operators in that gauge
  !> is NOT this module's job: the adapter only translates to and from the library.
  SUBROUTINE run_w90(this, cell, kpts, mmn, amn, eig, jspin, n_channels, &
                     u_matrix, u_opt, mw_chk, lwindow)
    TYPE(t_wannierlib_wannierize), INTENT(IN) :: this
    TYPE(t_cell), INTENT(IN) :: cell
    TYPE(t_kpts), INTENT(IN) :: kpts
    COMPLEX, TARGET, INTENT(IN) :: mmn(:, :, :, :)
    COMPLEX, TARGET, INTENT(IN) :: amn(:, :, :)
    REAL, TARGET, INTENT(IN) :: eig(:, :)
    !> Which channel this call is wannierising, and how many there are. Only the checkpoint
    !> name depends on them, and only when there are two.
    INTEGER, INTENT(IN) :: jspin, n_channels
    COMPLEX, ALLOCATABLE, INTENT(OUT) :: u_matrix(:, :, :)   ! (nw,nw,nk) MLWF gauge
    COMPLEX, ALLOCATABLE, INTENT(OUT) :: u_opt(:, :, :)      ! (nb,nw,nk) disentangled projections
    !> The overlaps as Wannier90 leaves them: the num_wann corner of the buffer it was
    !> given, which by then holds V^dagger(k) M V(k_b) in the final gauge and not the
    !> Bloch overlaps that went in. It is the same block the checkpoint carries, so the
    !> two can be compared against each other while both exist.
    COMPLEX, ALLOCATABLE, INTENT(OUT) :: mw_chk(:, :, :, :)  ! (nw,nw,nntot,nk_loc)
    !> Which bands Wannier90 kept at each k, as it recorded them while disentangling. The
    !> gauge above is packed over exactly those states, so it cannot be put back on the
    !> band index without this. It is (num_bands, num_kpts) and the same on every rank:
    !> the library fills it over all k with no rank guard, on both of its routes
    !> (disentangle.F90:211 for the energy window, :1449 inside dis_windows_proj).
    !> Zero-sized when there was no disentanglement and so nothing to record.
    LOGICAL, ALLOCATABLE, INTENT(OUT) :: lwindow(:, :)

    INTEGER :: ierr, num_kpts
    CHARACTER(LEN=32) :: seedname
    COMPLEX, ALLOCATABLE :: mmn_local(:, :, :, :)
    REAL, ALLOCATABLE, TARGET :: eig_ev(:, :)         ! eigenvalues in eV for the w90 library (banner honesty)

    ! allocate the INTENT(OUT) results before any early return, so a caller can never pass
    ! unallocated arrays on to the matrix-element layer
    ALLOCATE(u_matrix(0, 0, 0), u_opt(0, 0, 0), mw_chk(0, 0, 0, 0), lwindow(0, 0))
    IF (.NOT.this%l_wannierize) RETURN
    DEALLOCATE(u_matrix, u_opt, mw_chk)
    num_kpts = SIZE(amn, 3)

#ifndef CPP_WANNLIB_API
    CALL juDFT_error('wannierlib requires Wannier90 module API (w90_library). Rebuild with CPP_WANNLIB_API and matching w90_library.mod.', &
                     calledby='run_w90')
#else
    !> One checkpoint per spin channel. Collinearly the two channels are two separate
    !> wannierisations with two gauges, and both used to write the one name the seedname
    !> carries, so the second silently overwrote the first and only one channel was ever
    !> handed out. The name is set here, before any checkpoint is written, because
    !> set_w90_options runs once for the whole calculation.
    !>
    !> A single channel is WF1, the same stem the one set of Bloch files carries; two
    !> channels are WF1 and WF2, one per spin, as those files already are.
    IF (n_channels > 1) THEN
      seedname = wl_w90_seedname(jspin, n_channels)
      !> Assigned, not set through w90_input_setopt: that call PROCESSES the option store
      !> and empties it on the way out ("must be empty here; emptied by w90_input_setopt
      !> call", library_interface.F90:458), so a second call fails. The field is the one
      !> write_chkpt takes to build the file name -- it passes common_data%seedname at
      !> library_extra.F90:393 -- so this is the whole of what has to change, and it
      !> changes nothing else about w90's state.
      wannierlib_w90main%seedname = seedname
    END IF

    call timestart('run_w90')

    ALLOCATE(u_matrix(this%num_wann, this%num_wann, num_kpts), stat=ierr)
    IF (ierr /= 0) CALL juDFT_error('wannierlib failed allocating U matrix', calledby='run_w90')
    u_matrix = CMPLX(0.0, 0.0)
    ALLOCATE(mmn_local(SIZE(mmn,1), SIZE(mmn,2), SIZE(mmn,3), SIZE(mmn,4)), stat=ierr)
    IF (ierr /= 0) CALL juDFT_error('wannierlib failed allocating mmn buffer', calledby='run_w90')
    ALLOCATE(u_opt(SIZE(amn,1), SIZE(amn,2), SIZE(amn,3)), stat=ierr)
    IF (ierr /= 0) CALL juDFT_error('wannierlib failed allocating amn buffer', calledby='run_w90')
    mmn_local = mmn
    u_opt = amn
    !TODO u_matrix should be stored (in results)
    ALLOCATE(eig_ev(SIZE(eig,1), SIZE(eig,2)), stat=ierr)
    IF (ierr /= 0) CALL juDFT_error('wannierlib failed allocating eig_ev buffer', calledby='run_w90')
    eig_ev = hartree_to_ev_const * eig   ! w90 library expects eV; FLEUR eig are Hartree
    CALL w90_set_eigval(wannierlib_w90main, eig_ev)
    CALL w90_set_m_local(wannierlib_w90main, mmn_local)
    CALL w90_set_u_opt(wannierlib_w90main, u_opt)
    CALL w90_set_u_matrix(wannierlib_w90main, u_matrix)

    IF (this%num_bands > this%num_wann) THEN
      !> Optional, and tried first rather than instead: it fills u_opt with a subspace that
      !> holds the same number of states from each spin channel at every k. Wannier90 keeps
      !> the num_wann largest eigenvalues globally, which at an occasional k takes one state
      !> too many from one channel -- and because the Wannier index is shared by every k, a
      !> single such point makes the spin label inconsistent everywhere and forces the gauge
      !> to mix. Whenever the premise does not hold the routine writes why and returns
      !> .FALSE., and the ordinary disentanglement runs as before.
      CALL w90_disentangle(wannierlib_w90main, oUnit, oUnit, ierr)
      IF (ierr /= 0) CALL juDFT_error('w90_disentangle failed in wannierlib adapter', calledby='run_w90')

      !> Taken here, while it is still the record of the disentanglement that produced the
      !> gauge in hand. Read from the library and never written back: it is Wannier90's own
      !> bookkeeping, and the caller needs it to put the gauge back on the band index. The
      !> component is read directly because the library offers no getter for it.
      IF (.NOT. ALLOCATED(wannierlib_w90main%dis_manifold%lwindow)) &
        CALL juDFT_error('wannierlib: Wannier90 disentangled without recording which bands '// &
                         'it kept', calledby='run_w90')
      DEALLOCATE(lwindow)
      ALLOCATE(lwindow(SIZE(wannierlib_w90main%dis_manifold%lwindow, 1), &
                       SIZE(wannierlib_w90main%dis_manifold%lwindow, 2)), stat=ierr)
      IF (ierr /= 0) CALL juDFT_error('wannierlib failed allocating the window record', &
                                      calledby='run_w90')
      lwindow = wannierlib_w90main%dis_manifold%lwindow
    END IF

    CALL w90_project_overlap(wannierlib_w90main, oUnit, oUnit, ierr)
    IF (ierr /= 0) CALL juDFT_error('w90_project_overlap failed in wannierlib adapter', calledby='run_w90')

    !> The point a reader resumes the minimisation from, so it is written here rather than
    !> straight after the disentanglement: this is the state w90_wannierise is about to be
    !> handed. Every rank calls it -- the writer gathers the distributed matrices itself.
    IF (this%export%w90) CALL wannierlib_write_chkpt('postdis')

    !> The guiding centres, handed over by assignment for the same reason the seedname
    !> above is: w90_input_setopt has run already and empties the option store on its way
    !> out. They could not travel as an option in any case -- Wannier90 derives them from
    !> the sites in the projections BLOCK of a .win and w90_set_option has no overload to
    !> carry a block -- so in library mode centres stays unallocated and the read at
    !> wannierise.F90:422, inside IF (guiding_centres%enable), runs off the end of it.
    !>
    !> Measured on Khao's bcc Fe, 9 WF of 14 bands, changing nothing but the flag: with
    !> ifx on JURECA rc=139 and Signal 11 before the first spin channel finished; with
    !> gfortran here no crash at all and Omega moved in its fifth digit. The silent one is
    !> the worse of the two, which is why this is a hard error and not a warning.
    IF (this%guiding_centres) THEN
      IF (.NOT. ALLOCATED(this%guide_centre_frac)) &
        CALL juDFT_error('wannierlib: guidingCentres has no centres to guide towards', &
                         hint='the centres are the sites of the trial orbitals. Give a '// &
                              '<wannierproj> list, or drop guidingCentres from '// &
                              '<wannierization>.', calledby='run_w90')
      IF (SIZE(this%guide_centre_frac, 2) /= this%num_wann) &
        CALL juDFT_error('wannierlib: one guiding centre per Wannier function is needed', &
                         calledby='run_w90')
      IF (ALLOCATED(wannierlib_w90main%wann_control%guiding_centres%centres)) &
        DEALLOCATE(wannierlib_w90main%wann_control%guiding_centres%centres)
      ALLOCATE(wannierlib_w90main%wann_control%guiding_centres%centres(3, this%num_wann))
      wannierlib_w90main%wann_control%guiding_centres%centres = this%guide_centre_frac
    END IF

    CALL w90_wannierise(wannierlib_w90main, oUnit, oUnit, ierr)
    IF (ierr /= 0) CALL juDFT_error('w90_wannierise failed in wannierlib adapter', calledby='run_w90')

    !> Again at the end, to the same file: the minimised gauge replaces the projected one,
    !> which is what wannier90.x leaves behind and what its restart expects to find.
    IF (this%export%w90) CALL wannierlib_write_chkpt('postwann')

    !> Transport last, because it reads the gauge: tran_main builds its own real-space
    !> Hamiltonian from u_matrix, u_matrix_opt and eigval, which are exactly what the calls
    !> above have already set, so nothing further is handed to it. That H(R) is Wannier90's
    !> own, with its own Wigner-Seitz convention, and is NOT the one rs="T" writes --
    !> two objects of the same name that must not be read into each other.
    !>
    !> Every rank calls it although tran_main is serial: w90_transport runs it on rank 0 and
    !> then synchronises the error state across the communicator, so a rank that skipped the
    !> call would leave that synchronisation half done.
    IF (this%l_transport) THEN
      CALL w90_transport(wannierlib_w90main, oUnit, oUnit, ierr)
      IF (ierr /= 0) CALL juDFT_error('w90_transport failed in wannierlib adapter', calledby='run_w90')
    END IF

    !> Taken here and not beside the checkpoint write, because what the caller is owed is
    !> what Wannier90 ended with: every stage above rotates this buffer, and a copy made
    !> earlier would be the gauge of a stage that has since been superseded.
    ALLOCATE(mw_chk(this%num_wann, this%num_wann, SIZE(mmn_local, 3), SIZE(mmn_local, 4)), stat=ierr)
    IF (ierr /= 0) CALL juDFT_error('wannierlib failed allocating the overlap handback', &
                                    calledby='run_w90')
    mw_chk = mmn_local(:this%num_wann, :this%num_wann, :, :)

    call timestop('run_w90')
#endif
  END SUBROUTINE run_w90

#ifdef CPP_WANNLIB_API
  !> Ask Wannier90 to write its own checkpoint. The file and its layout are Wannier90's;
  !> what FLEUR decides is when to ask. 'label' is the position it records -- 'postdis'
  !> before the minimisation, 'postwann' after -- and both go to the same <seedname>.chk,
  !> which is how wannier90.x behaves and how its restart reads the position back.
  !>
  !> Every rank calls it: write_chkpt gathers the distributed overlaps itself, so a rank
  !> that skipped the call would leave that gather half done.
  SUBROUTINE wannierlib_write_chkpt(label)
    CHARACTER(LEN=*), INTENT(IN) :: label
    INTEGER :: ierr
    CALL write_chkpt(wannierlib_w90main, label, oUnit, oUnit, ierr)
    IF (ierr /= 0) CALL juDFT_error('write_chkpt failed in wannierlib adapter', &
                                    calledby='wannierlib_write_chkpt')
  END SUBROUTINE wannierlib_write_chkpt
#endif


  !> Export the coarse-mesh b-shell / neighbour information that the Wannier90 kmesh setup
  !> produced, as a plain t_wgauge_bmesh. This is the ONE piece of Wannier90 state the
  !> matrix-element layer needs (for the position / Berry-connection operator), and handing it
  !> over like this keeps wannierlib_w90main private to this module and keeps m_melem_* free of
  !> the Wannier90 library. Call after run_w90 (the centres are only meaningful once wannierised).
  SUBROUTINE wannierlib_get_bmesh(this, kpts, bmesh)
    TYPE(t_wannierlib_wannierize), INTENT(IN) :: this
    TYPE(t_kpts), INTENT(IN) :: kpts
    !> INOUT and not OUT: the topology is already in here, put there before the
    !> wannierisation ran, and OUT would default-initialise it away. What this adds is the
    !> part only Wannier90 knows -- the shell weights and the b vectors it chose.
    TYPE(t_wgauge_bmesh), INTENT(INOUT) :: bmesh
#ifdef CPP_WANNLIB_API
    IF (ALLOCATED(bmesh%wb)) DEALLOCATE(bmesh%wb)
    IF (ALLOCATED(bmesh%bk)) DEALLOCATE(bmesh%bk)
    IF (ALLOCATED(bmesh%centres)) DEALLOCATE(bmesh%centres)
    IF (bmesh%nntot > 0 .AND. wannierlib_w90main%kmesh_info%nntot /= bmesh%nntot) &
      CALL juDFT_error("wannierlib_get_bmesh: Wannier90 counts a different number of "// &
                       "neighbours than the topology already set", calledby="wannierlib_get_bmesh")
    bmesh%nntot = wannierlib_w90main%kmesh_info%nntot
    IF (bmesh%nntot < 1) RETURN
    ! w90 shapes: nnlist(num_kpts, nntot), wb(nntot), bk(3, nntot, num_kpts)
    ALLOCATE(bmesh%wb(bmesh%nntot))
    ALLOCATE(bmesh%bk(3, bmesh%nntot, kpts%nkptf))
    !> The neighbour list may already be here, put there before the wannierisation ran and
    !> read since by whoever built the overlaps. Overwriting it would hand a later spin
    !> channel a different list from the one its overlaps were computed with, so it is only
    !> filled when nobody set it -- and checked against this source when somebody did.
    IF (.NOT.ALLOCATED(bmesh%nnlist)) THEN
      ALLOCATE(bmesh%nnlist(kpts%nkptf, bmesh%nntot))
      bmesh%nnlist = wannierlib_w90main%kmesh_info%nnlist(1:kpts%nkptf, 1:bmesh%nntot)
    ELSE IF (ANY(bmesh%nnlist /= wannierlib_w90main%kmesh_info%nnlist(1:kpts%nkptf, 1:bmesh%nntot))) THEN
      CALL juDFT_error("wannierlib_get_bmesh: the neighbour list already set does not match "// &
                       "the one Wannier90 reports", calledby="wannierlib_get_bmesh")
    END IF
    bmesh%wb     = wannierlib_w90main%kmesh_info%wb(1:bmesh%nntot)
    bmesh%bk     = wannierlib_w90main%kmesh_info%bk(:, 1:bmesh%nntot, 1:kpts%nkptf)
    IF (this%num_wann > 0) THEN
      ALLOCATE(bmesh%centres(3, this%num_wann))
      CALL gauge_centres(bmesh%centres)
    END IF
#else
    bmesh%nntot = 0   ! no Wannier90 library -> no b-mesh; the position operator is skipped
#endif
  END SUBROUTINE wannierlib_get_bmesh

  !> The centres and the spreads of the gauge Wannier90 produced. The spreads are optional
  !> because one caller only places the position operator and has no use for them.
  SUBROUTINE gauge_centres(centres, spreads)
    REAL, INTENT(OUT) :: centres(:, :)
    REAL, INTENT(OUT), OPTIONAL :: spreads(:)
#ifdef CPP_WANNLIB_API
    CALL w90_get_centres(wannierlib_w90main, centres)
    IF (PRESENT(spreads)) CALL w90_get_spreads(wannierlib_w90main, spreads)
#endif
  END SUBROUTINE gauge_centres

  SUBROUTINE report_w90(this)
    TYPE(t_wannierlib_wannierize), INTENT(IN) :: this

    INTEGER :: ierr, iw
    REAL, ALLOCATABLE :: wann_centres(:, :), wann_spreads(:)
    CHARACTER(LEN=30) :: attributes(5)
    CHARACTER(LEN=6) :: attr_names(5)

    IF (.NOT.this%l_wannierize) RETURN

#ifndef CPP_WANNLIB_API
    CALL juDFT_error('wannierlib requires Wannier90 module API (w90_library). Rebuild with CPP_WANNLIB_API and matching w90_library.mod.', &
                     calledby='report_w90')
#else
    IF (this%num_wann <= 0) THEN
      CALL juDFT_error('wannierlib invalid num_wann for report', calledby='report_w90')
    END IF

    ALLOCATE(wann_centres(3, this%num_wann), wann_spreads(this%num_wann), stat=ierr)
    IF (ierr /= 0) CALL juDFT_error('wannierlib failed allocating centres/spreads buffers', calledby='report_w90')
    CALL gauge_centres(wann_centres, wann_spreads)

    WRITE(oUnit,*)
    WRITE(oUnit,'(a)') 'Wannier90 centres and spreads'
    WRITE(oUnit,'(a)') '  iwf        x                  y                  z               spread'
    DO iw = 1, this%num_wann
      WRITE(oUnit,'(i5,4(2x,f18.10))') iw, wann_centres(1, iw), wann_centres(2, iw), wann_centres(3, iw), wann_spreads(iw)
    END DO

    CALL openXMLElementNoAttributes('wannierlibReport')
    attr_names = (/ 'index ', 'x     ', 'y     ', 'z     ', 'spread' /)
    DO iw = 1, this%num_wann
      attributes = ''
      WRITE(attributes(1),'(i0)') iw
      WRITE(attributes(2),'(f20.12)') wann_centres(1, iw)
      WRITE(attributes(3),'(f20.12)') wann_centres(2, iw)
      WRITE(attributes(4),'(f20.12)') wann_centres(3, iw)
      WRITE(attributes(5),'(f20.12)') wann_spreads(iw)
      CALL writeXMLElement('wannierFunction', attr_names, attributes)
    END DO
    CALL closeXMLElement('wannierlibReport')
#endif
  END SUBROUTINE report_w90

END MODULE m_wannierlib_w90_adapter
