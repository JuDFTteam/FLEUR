!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_writeOutSetup
   ! Writes the description of the calculation (structure, basis, method, k-points
   ! and SCF settings) to the out file.
   USE m_constants
   USE m_outfile
   USE m_types_atoms
   USE m_types_banddos
   USE m_types_cell
   USE m_types_field
   USE m_types_hybinp
   USE m_types_input
   USE m_types_lapw, ONLY: lapw_dim_nvd
   USE m_types_kpts
   USE m_types_mpi
   USE m_types_noco
   USE m_types_stars
   USE m_types_sym
   USE m_types_vacuum
   USE m_types_xcpot
!$ USE omp_lib
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: writeOutSetup

CONTAINS

   SUBROUTINE writeOutSetup(fmpi, input, sym, stars, atoms, vacuum, kpts, hybinp, cell, banddos, xcpot, noco, field)
      TYPE(t_mpi), INTENT(IN)     :: fmpi
      TYPE(t_input), INTENT(IN)   :: input
      TYPE(t_sym), INTENT(IN)     :: sym
      TYPE(t_stars), INTENT(IN)   :: stars
      TYPE(t_atoms), INTENT(IN)   :: atoms
      TYPE(t_vacuum), INTENT(IN)  :: vacuum
      TYPE(t_kpts), INTENT(IN)    :: kpts
      TYPE(t_hybinp), INTENT(IN)  :: hybinp
      TYPE(t_cell), INTENT(IN)    :: cell
      TYPE(t_banddos), INTENT(IN) :: banddos
      CLASS(t_xcpot), INTENT(IN)  :: xcpot
      TYPE(t_noco), INTENT(IN)    :: noco
      TYPE(t_field), INTENT(IN)   :: field

      IF (.NOT. out_enabled(OUT_MINIMAL)) RETURN

      CALL write_calculation(input, atoms, hybinp, banddos, noco, field)
      CALL write_lattice(input, cell, vacuum)
      CALL write_atoms(atoms)
      CALL write_basis(input, stars, atoms)
      CALL write_method(input, xcpot, noco, field, atoms)
      CALL write_symmetry(sym, input)
      CALL write_kpoints(kpts, cell)
      CALL write_scf(input)
      CALL write_parallel(fmpi)
   END SUBROUTINE writeOutSetup

   SUBROUTINE write_calculation(input, atoms, hybinp, banddos, noco, field)
      TYPE(t_input), INTENT(IN)   :: input
      TYPE(t_atoms), INTENT(IN)   :: atoms
      TYPE(t_hybinp), INTENT(IN)  :: hybinp
      TYPE(t_banddos), INTENT(IN) :: banddos
      TYPE(t_noco), INTENT(IN)    :: noco
      TYPE(t_field), INTENT(IN)   :: field

      CHARACTER(LEN=1000) :: commandLine
      INTEGER :: dt(8)

      CALL out_section('Calculation')
      CALL date_and_time(values=dt)
      CALL out_kv('Started', TRIM(out_cell(dt(1)))//'-'//two_digits(dt(2))//'-'//two_digits(dt(3))//' '// &
                  two_digits(dt(5))//':'//two_digits(dt(6))//':'//two_digits(dt(7)))
      CALL get_command(commandLine)
      CALL out_kv('Command line', TRIM(commandLine))
      IF (input%film) THEN
         CALL out_kv('System', 'film (two-dimensional periodicity)')
      ELSE
         CALL out_kv('System', 'bulk (three-dimensional periodicity)')
      END IF
      CALL out_kv('Atoms / atom types', TRIM(out_cell(atoms%nat))//' / '//TRIM(out_cell(atoms%ntype)))
      CALL out_kv('Valence electrons', input%zelec)
      CALL out_kv('Spin treatment', spin_description(input, noco))
      CALL out_kv('Forces', input%l_f)
      CALL out_kv('Hybrid functional', hybinp%l_hybrid)
      CALL out_kv('DFT+U', atoms%n_u > 0)
      CALL out_kv('DOS / band structure', banddos%dos .OR. banddos%band)
      CALL out_kv('External magnetic field', field%l_b_field)
   END SUBROUTINE write_calculation

   FUNCTION two_digits(n) RESULT(str)
      INTEGER, INTENT(IN) :: n
      CHARACTER(LEN=2)    :: str
      WRITE (str, '(i2.2)') n
   END FUNCTION two_digits

   FUNCTION spin_description(input, noco) RESULT(str)
      TYPE(t_input), INTENT(IN) :: input
      TYPE(t_noco), INTENT(IN)  :: noco
      CHARACTER(LEN=100)        :: str

      IF (noco%l_ss) THEN
         str = 'spin spiral'
      ELSE IF (noco%l_noco) THEN
         str = 'non-collinear'
      ELSE IF (input%jspins == 2) THEN
         str = 'collinear, spin-polarized'
      ELSE
         str = 'non-magnetic'
      END IF
      IF (noco%l_soc) str = TRIM(str)//' with spin-orbit coupling'
   END FUNCTION spin_description

   SUBROUTINE write_lattice(input, cell, vacuum)
      TYPE(t_input), INTENT(IN)  :: input
      TYPE(t_cell), INTENT(IN)   :: cell
      TYPE(t_vacuum), INTENT(IN) :: vacuum

      INTEGER :: i

      CALL out_section('Lattice')
      CALL out_subsection('Bravais matrix, columns are the lattice vectors (bohr)')
      CALL out_table_header([character(len=12) :: '      ', '     x', '     y', '     z'], [6, 14, 14, 14])
      DO i = 1, 3
         CALL lattice_row('a', i, cell%amat(:, i))
      END DO
      CALL out_subsection('Reciprocal matrix, columns are the reciprocal lattice vectors (1/bohr, including 2 pi)')
      CALL out_table_header([character(len=12) :: '      ', '     x', '     y', '     z'], [6, 14, 14, 14])
      DO i = 1, 3
         CALL lattice_row('b', i, cell%bmat(:, i))
      END DO
      CALL out_blank()
      CALL out_kv('Unit cell volume', cell%vol, 'bohr^3')
      CALL out_kv('Interstitial volume', cell%volint, 'bohr^3')
      IF (input%film) THEN
         CALL out_kv('Film volume (omega tilde)', cell%omtil, 'bohr^3')
         CALL out_kv('Surface area', cell%area, 'bohr^2')
         CALL out_kv('Vacuum boundary z1', cell%z1, 'bohr')
         CALL out_kv('Vacuum region height', vacuum%dvac, 'bohr')
         CALL out_kv('Number of vacua', vacuum%nvac)
      END IF
   END SUBROUTINE write_lattice

   SUBROUTINE lattice_row(name, i, vec)
      CHARACTER(LEN=1), INTENT(IN) :: name
      INTEGER, INTENT(IN)          :: i
      REAL, INTENT(IN)             :: vec(3)

      CHARACTER(LEN=32) :: c(4)

      c(1) = name//TRIM(out_cell(i))
      c(2) = out_cell(vec(1), 8)
      c(3) = out_cell(vec(2), 8)
      c(4) = out_cell(vec(3), 8)
      CALL out_table_row(c)
   END SUBROUTINE lattice_row

   SUBROUTINE write_atoms(atoms)
      TYPE(t_atoms), INTENT(IN) :: atoms

      INTEGER :: n, na
      CHARACTER(LEN=20) :: label
      CHARACTER(LEN=32) :: c(12)
      INTEGER :: i

      CALL out_section('Atoms')
      CALL out_subsection('Atom types')
      CALL out_table_header([character(len=16) :: 'type', 'elem', 'Z', 'rMT(bohr)', 'mesh', 'dx', 'lmax', 'lnsph', 'LOs', 'atoms', 'bmu(muB)', 'MT vol(bohr^3)'], &
                            [4, 4, 4, 10, 8, 6, 4, 5, 4, 6, 9, 15])
      DO n = 1, atoms%ntype
         c(1) = out_cell(n)
         c(2) = element_name(atoms%nz(n))
         c(3) = out_cell(atoms%nz(n))
         c(4) = out_cell(atoms%rmt(n), 6)
         c(5) = out_cell(atoms%jri(n))
         c(6) = out_cell(atoms%dx(n), 4)
         c(7) = out_cell(atoms%lmax(n))
         c(8) = out_cell(atoms%lnonsph(n))
         c(9) = out_cell(atoms%nlo(n))
         c(10) = out_cell(atoms%neq(n))
         c(11) = out_cell(atoms%bmu(n), 3)
         c(12) = out_cell(atoms%volmts(n), 6)
         CALL out_table_row(c)
      END DO
      CALL out_subsection('Atoms (positions: internal | Cartesian in bohr)')
      CALL out_table_header([character(len=12) :: '  nr', 'elem', 'type', 'label     ', '   x_int', '   y_int', '   z_int', '   x_cart', '   y_cart', '   z_cart'], &
                            [4, 4, 4, 10, 10, 10, 10, 11, 11, 11])
      DO na = 1, atoms%nat
         n = atoms%itype(na)
         label = ''
         IF (ALLOCATED(atoms%label)) label = atoms%label(na)
         c(1) = out_cell(na)
         c(2) = element_name(atoms%nz(n))
         c(3) = out_cell(n)
         c(4) = label
         DO i = 1, 3
            c(4 + i) = out_cell(atoms%taual(i, na), 6)
            c(7 + i) = out_cell(atoms%pos(i, na), 6)
         END DO
         CALL out_table_row(c(:10))
      END DO
   END SUBROUTINE write_atoms

   FUNCTION element_name(z) RESULT(name)
      INTEGER, INTENT(IN) :: z
      CHARACTER(LEN=2)    :: name
      name = '??'
      IF (z >= 0 .AND. z <= UBOUND(namat_const, 1)) name = namat_const(z)
   END FUNCTION element_name

   SUBROUTINE write_basis(input, stars, atoms)
      TYPE(t_input), INTENT(IN) :: input
      TYPE(t_stars), INTENT(IN) :: stars
      TYPE(t_atoms), INTENT(IN) :: atoms

      CALL out_section('Basis set and cutoffs')
      CALL out_kv('Plane-wave cutoff Kmax', input%rkmax, '1/bohr')
      CALL out_kv('Density cutoff Gmax', input%gmax, '1/bohr')
      IF (input%film .AND. input%gmaxz > 0.0) CALL out_kv('Vacuum cutoff Gmaxz', input%gmaxz, '1/bohr')
      CALL out_kv('Stars in the density (3D)', stars%ng3)
      IF (input%film) CALL out_kv('Stars in the density (2D)', stars%ng2)
      CALL out_kv('Maximal l in the MT basis', atoms%lmaxd)
      CALL out_kv('Maximal number of plane waves', lapw_dim_nvd)
      CALL out_kv('Local orbitals (total)', atoms%nlotot)
      IF (input%neig > 0) CALL out_kv('Maximal number of bands', input%neig)
   END SUBROUTINE write_basis

   SUBROUTINE write_method(input, xcpot, noco, field, atoms)
      TYPE(t_input), INTENT(IN)  :: input
      CLASS(t_xcpot), INTENT(IN) :: xcpot
      TYPE(t_noco), INTENT(IN)   :: noco
      TYPE(t_field), INTENT(IN)  :: field
      TYPE(t_atoms), INTENT(IN)  :: atoms

      CALL out_section('Method')
      CALL out_kv('XC functional', TRIM(xcpot%inbuild_name))
      CALL out_kv('Relativistic XC corrections', xcpot%l_relativistic)
      CALL out_kv('Core tail correction', input%ctail)
      IF (noco%l_ss) THEN
         CALL out_kv('Spin-spiral q (2pi/a)', TRIM(out_cell(noco%qss_inp(1), 6))//' '//TRIM(out_cell(noco%qss_inp(2), 6))//' '//TRIM(out_cell(noco%qss_inp(3), 6)))
      END IF
      IF (field%l_b_field) THEN
         CALL out_kv('B field strength', field%b_field, 'Htr')
         CALL out_kv('B field theta', field%b_theta, 'rad')
         CALL out_kv('B field phi', field%b_phi, 'rad')
      END IF
      CALL out_kv('Fermi smearing kT', input%tkb, 'Htr')
      CALL out_kv('LDA+U atoms', atoms%n_u)
   END SUBROUTINE write_method

   SUBROUTINE write_symmetry(sym, input)
      TYPE(t_sym), INTENT(IN)   :: sym
      TYPE(t_input), INTENT(IN) :: input

      CALL out_section('Symmetry')
      CALL out_kv('Symmetry operations', sym%nop)
      IF (input%film) CALL out_kv('Operations of the 2D group', sym%nop2)
      CALL out_kv('Inversion symmetry', sym%invs)
      CALL out_kv('Symmorphic', sym%symor)
   END SUBROUTINE write_symmetry

   SUBROUTINE write_kpoints(kpts, cell)
      TYPE(t_kpts), INTENT(IN) :: kpts
      TYPE(t_cell), INTENT(IN) :: cell

      INTEGER :: i
      CHARACTER(LEN=32) :: c(5)

      CALL out_section('k-points')
      CALL out_kv('k-point list', TRIM(ADJUSTL(kpts%kptsName)))
      CALL out_kv('Kind', TRIM(ADJUSTL(kptsKindString_consts(kpts%kptsKind))))
      IF (kpts%kptsKind == KPTS_KIND_MESH) CALL out_kv('Mesh', TRIM(out_cell(kpts%nkpt3(1)))//' x '//TRIM(out_cell(kpts%nkpt3(2)))//' x '//TRIM(out_cell(kpts%nkpt3(3))))
      CALL out_kv('Number of k-points', kpts%nkpt)
      CALL out_kv('Sum of weights', SUM(kpts%wtkpt(:kpts%nkpt)))
      CALL out_subsection('k-point list (internal coordinates)', OUT_DETAILED)
      CALL out_table_header([character(len=12) :: '    nr', '     k1', '     k2', '     k3', ' weight'], [6, 11, 11, 11, 11], OUT_DETAILED)
      DO i = 1, kpts%nkpt
         c(1) = out_cell(i)
         c(2) = out_cell(kpts%bk(1, i), 6)
         c(3) = out_cell(kpts%bk(2, i), 6)
         c(4) = out_cell(kpts%bk(3, i), 6)
         c(5) = out_cell(kpts%wtkpt(i), 6)
         CALL out_table_row(c, OUT_DETAILED)
      END DO
   END SUBROUTINE write_kpoints

   SUBROUTINE write_scf(input)
      TYPE(t_input), INTENT(IN) :: input

      CALL out_section('Self-consistency')
      CALL out_kv('Maximal number of iterations', input%itmax)
      CALL out_kv('Mixing scheme', mixing_name(input%imix))
      CALL out_kv('Mixing parameter alpha', input%alpha)
      CALL out_kv('Spin mixing factor', input%spinf)
      CALL out_kv('Convergence criterion', input%minDistance, 'me/bohr^3')
   END SUBROUTINE write_scf

   FUNCTION mixing_name(imix) RESULT(name)
      INTEGER, INTENT(IN) :: imix
      CHARACTER(LEN=20)   :: name

      SELECT CASE (imix)
      CASE (0)
         name = 'straight'
      CASE (3)
         name = 'Broyden1'
      CASE (5)
         name = 'Broyden2'
      CASE (6)
         name = 'AndersonSF'
      CASE (7)
         name = 'Anderson'
      CASE (9)
         name = 'Pulay'
      CASE (11)
         name = 'pPulay'
      CASE (13)
         name = 'rPulay'
      CASE (15)
         name = 'aPulay'
      CASE DEFAULT
         WRITE (name, '(a,i0)') 'imix=', imix
      END SELECT
   END FUNCTION mixing_name

   SUBROUTINE write_parallel(fmpi)
      TYPE(t_mpi), INTENT(IN) :: fmpi

      INTEGER :: nthreads

      nthreads = 1
!$    nthreads = omp_get_max_threads()
      CALL out_section('Parallelization')
      CALL out_kv('MPI processes', fmpi%isize)
      CALL out_kv('OpenMP threads per process', nthreads)
   END SUBROUTINE write_parallel

END MODULE m_writeOutSetup
