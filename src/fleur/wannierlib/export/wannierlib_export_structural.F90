!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
!>  Where the cell, the atoms and the Wannier centres are, for whichever consumer asked.
!>
!>  These files say where things are rather than what was computed on them, and every
!>  consumer of a real-space operator needs them: an H(R) without the lattice it was built
!>  on is a table of numbers. They used to be written under <export orbitrans="T"> alone,
!>  which left the other dialects to rebuild the cell out of the out.xml by hand -- and a
!>  cell rebuilt by hand is a cell that can be rebuilt transposed.
!>
!>  The dialect decides the name and the unit, not this module: orbitrans reads `lattice`
!>  in Bohr and a Wannier90 reader reads `lattice.dat` in Angstrom. Both come from the
!>  table in m_wannierlib_export_paths, so a new consumer is a column there and not an IF
!>  here.
!>
!>  `kpts` is NOT among them. It is the k path orbitrans resolves on, in the format its own
!>  kptgen expects, so it stays with that consumer: these five describe the crystal and
!>  that one describes a request.
MODULE m_wannierlib_export_structural
   USE m_juDFT
   USE m_constants, ONLY: oUnit, bohr_to_angstrom_const, namat_const
   USE m_types_atoms
   USE m_types_cell
   USE m_types_mpi
   USE m_types_wgauge_bmesh, ONLY: t_wgauge_bmesh
   USE m_types_wannierlib, ONLY: t_wannierlib_wannierize
   USE m_wannierlib_export_paths, ONLY: wannierlib_export_file, wannierlib_export_length_factor
   IMPLICIT NONE
   PRIVATE

   PUBLIC :: wannierlib_export_structural

CONTAINS

   !> Write the five structural files once per run, whatever dialect is active.
   !>
   !> Called unconditionally after the operators, so a run that exports nothing still leaves
   !> its geometry next to the operator files it wrote into the run directory. A run that
   !> never wannierised has no centres and returns without writing, which is also what makes
   !> this safe to call before anyone has asked for anything.
   SUBROUTINE wannierlib_export_structural(this, atoms, cell, bmesh, fmpi, channel, n_channels)
      TYPE(t_wannierlib_wannierize), INTENT(IN) :: this
      TYPE(t_atoms), INTENT(IN) :: atoms
      TYPE(t_cell), INTENT(IN) :: cell
      TYPE(t_wgauge_bmesh), INTENT(IN) :: bmesh
      TYPE(t_mpi), INTENT(IN) :: fmpi
      INTEGER, INTENT(IN) :: channel      !< 1-based index of the spin channel being written
      INTEGER, INTENT(IN) :: n_channels   !< how many channels the run will write in total

      INTEGER, ALLOCATABLE :: nw_atom(:)

      IF (fmpi%irank /= 0) RETURN

      !> The centres are the only one that is computed rather than copied, and they exist
      !> only once Wannier90 has wannierised.
      IF (.NOT. ALLOCATED(bmesh%centres)) RETURN

      !> The cell and the atoms do not depend on the spin channel, so the first one writes
      !> them and the rest leave them alone.
      IF (channel == 1) THEN
         CALL structural_check_lattice_rows(atoms, cell)
         CALL structural_write_lattice(cell)
         CALL structural_write_atom_centers(atoms)
      END IF

      CALL structural_write_wann_centers(bmesh, this%num_wann, channel)

      !> Wannier90's own layout of the same two sets, one file per seedname.
      IF (this%export%xyz) CALL structural_write_xyz(atoms, bmesh, this%num_wann, channel)

      !> Last channel: now the total Wannier count is known.
      IF (channel == n_channels) THEN
         CALL structural_count_wann_per_atom(this, atoms, n_channels, nw_atom)
         CALL structural_write_n_wann_atom(nw_atom)
         WRITE (oUnit, '(a,i0,a)') 'wannierlib: wrote the lattice, the atom centres and the '// &
            'Wannier centres for ', n_channels*this%num_wann, ' Wannier functions'
      END IF
   END SUBROUTINE wannierlib_export_structural

   !> Does a row of the lattice file really hold a Bravais vector?
   !>
   !> orbitrans rebuilds a real-space vector as rpts = n1*a_vecs(1,:) + n2*a_vecs(2,:) +
   !> n3*a_vecs(3,:), so row i of the file has to be Bravais vector i. Here that row is
   !> amat(:,i), a COLUMN of amat, because amat is what turns a fractional coordinate
   !> cartesian: pos = MATMUL(amat, taual) makes a position a combination of amat's
   !> columns, so the columns are the vectors.
   !>
   !> Writing the rows instead would be a transpose, and a cubic cell cannot see it --
   !> its amat is symmetric, which is how the same mistake survived for months in the
   !> k-path code. So the check runs at every export rather than in a test case: rebuild
   !> each atom the way the consumer rebuilds a lattice vector and compare against the
   !> position FLEUR already holds. On a cubic cell it passes either way and costs
   !> nothing; on the first cell that is not, it fires.
   SUBROUTINE structural_check_lattice_rows(atoms, cell)
      TYPE(t_atoms), INTENT(IN) :: atoms
      TYPE(t_cell), INTENT(IN) :: cell
      INTEGER :: ia, i
      REAL :: rebuilt(3), worst

      worst = 0.0
      DO ia = 1, atoms%nat
         rebuilt = 0.0
         DO i = 1, 3
            rebuilt = rebuilt + atoms%taual(i, ia)*cell%amat(:, i)
         END DO
         worst = MAX(worst, MAXVAL(ABS(rebuilt - atoms%pos(:, ia))))
      END DO

      IF (worst > 1.0e-8) &
         CALL juDFT_error('wannierlib: would write a transposed lattice', &
                          hint='rebuilding the atomic positions from the rows this export writes '// &
                          'does not reproduce atoms%pos, so a row is not a Bravais vector', &
                          calledby='wannierlib_export_structural')
   END SUBROUTINE structural_check_lattice_rows

   !> One Bravais vector per line, cartesian, in BOHR: orbitrans multiplies the file by
   !> the Bohr radius on the way in.
   !>
   !> amat carries the vectors as COLUMNS -- pos = MATMUL(cell%amat, taual) is what turns
   !> a fractional coordinate cartesian, so amat(:,i) is Bravais vector i, and the file
   !> wants it as row i. A cubic cell cannot tell the two apart because its amat is
   !> symmetric, so no bulk case would catch this being transposed.
   SUBROUTINE structural_write_lattice(cell)
      TYPE(t_cell), INTENT(IN) :: cell
      INTEGER :: iu, i
      REAL :: f
      f = wannierlib_export_length_factor()
      OPEN (newunit=iu, file=wannierlib_export_file('lattice.dat'), status='replace')
      DO i = 1, 3
         WRITE (iu, '(3(2x,f18.10))') cell%amat(:, i)*f
      END DO
      CLOSE (iu)
   END SUBROUTINE structural_write_lattice

   !> Index then cartesian position, in BOHR, one atom per line. atoms%pos is cartesian
   !> and already in Bohr; taual is the fractional one.
   SUBROUTINE structural_write_atom_centers(atoms)
      TYPE(t_atoms), INTENT(IN) :: atoms
      INTEGER :: iu, ia
      REAL :: f
      f = wannierlib_export_length_factor()
      OPEN (newunit=iu, file=wannierlib_export_file('atom_centers'), status='replace')
      DO ia = 1, atoms%nat
         WRITE (iu, '(i5,3(2x,f18.10))') ia, atoms%pos(:, ia)*f
      END DO
      CLOSE (iu)
   END SUBROUTINE structural_write_atom_centers

   !> Index then centre, one Wannier function per line. The first channel opens the file
   !> and the rest append after it, so the indices run over the whole basis.
   !>
   !> Written in BOHR, so all four structural files share one convention: orbitrans reads
   !> `lattice`, `atom_centers` and `wann_centers` as Bohr and multiplies each by the Bohr
   !> radius on the way in (io_module.f90, lines 401, 563 and 597). The first two already
   !> hold Bohr -- cell%amat and atoms%pos are FLEUR's own -- but w90_get_centres returns
   !> Angstrom, so the centres are the one quantity that has to be converted, and this is
   !> the only place it happens. Everything else, inside FLEUR and in what Wannier90
   !> prints, keeps Angstrom.
   !>
   !> This makes the file differ from the hand conversion it replaces, which passed the
   !> Angstrom values straight through and so came out short by the Bohr radius. That was
   !> invisible in every case run so far: the file feeds nothing but the assignment of
   !> Wannier functions to atoms (atom_projection_index.f90 ranks |r_atom - r_wann| and
   !> gives atom n its N_wann_atom(n) nearest), and with one atom in the cell every
   !> function is assigned to it whatever the scale. With two atoms the mismatch -- the
   !> atom centres correctly scaled, the Wannier centres short by 0.529 -- would decide
   !> the assignment, and with it everything resolved per atom.
   SUBROUTINE structural_write_wann_centers(bmesh, num_wann, channel)
      TYPE(t_wgauge_bmesh), INTENT(IN) :: bmesh
      INTEGER, INTENT(IN) :: num_wann, channel
      INTEGER :: iu, n, offset
      REAL :: f

      IF (SIZE(bmesh%centres, 2) /= num_wann) &
         CALL juDFT_error('wannierlib: got a centre count that is not num_wann', &
                          calledby='wannierlib_export_structural')

      f = wannierlib_export_length_factor()
      offset = (channel - 1)*num_wann
      IF (channel == 1) THEN
         OPEN (newunit=iu, file=wannierlib_export_file('wann_centers'), status='replace')
      ELSE
         OPEN (newunit=iu, file=wannierlib_export_file('wann_centers'), status='old', position='append')
      END IF
      DO n = 1, num_wann
         WRITE (iu, '(i5,3(2x,f18.10))') offset + n, bmesh%centres(:, n)/bohr_to_angstrom_const*f
      END DO
      CLOSE (iu)
   END SUBROUTINE structural_write_wann_centers

   !> How many Wannier functions sit on each atom, one count per line, summed over the
   !> spin channels because that is the basis orbitrans sees.
   !>
   !> A projection carries its atom as the pair (ntype, atom), where `atom` counts within
   !> the equivalence class of its type -- which is what builds A_mn, since the type is
   !> what reaches the radial functions. The index of the atom in the cell is
   !> firstAtom(ntype) + atom - 1, and this file is per atom of the cell, so that is what
   !> indexes it and atoms%nat is what sizes it.
   !>
   !> Reading `atom` as that index instead agrees with it whenever every class holds one
   !> atom, which is every cell of one species -- so a monolayer cannot tell the two
   !> apart. A film of five layers has classes of two, and the file came out with one
   !> line per distinct class size: two counts for five atoms, and the consumer read off
   !> the end of it. The assertion below is what makes that visible here instead.
   !>
   !> A spinor run turns one projection into more than one Wannier function; that ratio is
   !> read off num_wann instead of assumed, and a ratio that is not whole means the
   !> projections do not account for the Wannier functions.
   SUBROUTINE structural_count_wann_per_atom(this, atoms, n_channels, nw_atom)
      TYPE(t_wannierlib_wannierize), INTENT(IN) :: this
      TYPE(t_atoms), INTENT(IN) :: atoms
      INTEGER, INTENT(IN) :: n_channels
      INTEGER, ALLOCATABLE, INTENT(OUT) :: nw_atom(:)
      INTEGER :: nproj, ip, ia, per_proj

      ALLOCATE (nw_atom(atoms%nat))
      nw_atom = 0

      !> Two producers, one answer. A <wannierproj> list STATES which atom each function
      !> belongs to; rho MEASURES it, per function, off the weight the function puts on
      !> each atom. Where the measurement exists it wins, because the list can only be
      !> split uniformly -- num_wann over the entries -- and that is an assumption about
      !> the functions rather than a fact about them.
      IF (ALLOCATED(this%nw_atom)) THEN
         IF (SIZE(this%nw_atom) /= atoms%nat) &
            CALL juDFT_error('wannierlib: <export orbitrans="T"> was handed per-atom '// &
                             'counts for a different number of atoms', &
                             calledby='wannierlib_export_structural')
         !> Already summed over the spin channels by wannierlib_main, so it is NOT
         !> multiplied by n_channels here: that factor is what the <wannierproj> branch
         !> below has to assume because a list says nothing per channel.
         nw_atom = this%nw_atom
      ELSE
         nproj = SIZE(this%proj)
         IF (nproj == 0) &
            CALL juDFT_error('wannierlib: <export orbitrans="T"> found no projections', &
                             hint='state a <wannierproj> list, or <projections from="rho"/> '// &
                                  'so that the atoms are measured', &
                             calledby='wannierlib_export_structural')
         IF (MOD(this%num_wann, nproj) /= 0) &
            CALL juDFT_error('wannierlib: <export orbitrans="T"> cannot split num_wann over the projections', &
                             calledby='wannierlib_export_structural')
         per_proj = this%num_wann/nproj
         DO ip = 1, nproj
            ia = atoms%firstAtom(this%proj(ip)%ntype) + this%proj(ip)%atom - 1
            IF ((ia < 1) .OR. (ia > atoms%nat)) &
               CALL juDFT_error('wannierlib: <export orbitrans="T"> built an atom index '// &
                                'outside the cell', calledby='wannierlib_export_structural')
            nw_atom(ia) = nw_atom(ia) + per_proj*n_channels
         END DO
      END IF

      IF (SUM(nw_atom) /= n_channels*this%num_wann) &
         CALL juDFT_error('wannierlib: <export orbitrans="T"> per-atom counts do not sum '// &
                          'to the Wannier functions there are', &
                          hint='the projections do not account for every Wannier function', &
                          calledby='wannierlib_export_structural')
   END SUBROUTINE structural_count_wann_per_atom

   !> One line per atom, in atom order, with how many Wannier functions sit on it. It is
   !> what lets orbitrans cut the Wannier index into per-atom blocks, and the file has to
   !> exist even where every atom carries the same number.
   SUBROUTINE structural_write_n_wann_atom(nw_atom)
      INTEGER, INTENT(IN) :: nw_atom(:)
      INTEGER :: iu, ia
      OPEN (newunit=iu, file=wannierlib_export_file('N_wann_atom'), status='replace')
      DO ia = 1, SIZE(nw_atom)
         WRITE (iu, '(i5)') nw_atom(ia)
      END DO
      CLOSE (iu)
   END SUBROUTINE structural_write_n_wann_atom

   !> The Wannier centres and the atoms in Wannier90's own XYZ layout.
   !>
   !> The same numbers as wann_centers and atom_centers, in the format every molecular
   !> viewer already opens: "did this function land on the atom it was projected onto"
   !> becomes a file to open instead of two tables to line up by hand.
   !>
   !> Angstrom, fixed by the format and not by the dialect. This file IS the Wannier90
   !> dialect, so it does not take the length factor the other structural files take --
   !> writing it in Bohr beside a reader that assumes Angstrom is the failure this module
   !> exists to avoid, and here the format decides rather than the consumer.
   !>
   !> One file per spin channel, under that channel's seedname, because that is what
   !> Wannier90 writes: a reader looks for <seedname>_centres.xyz and nothing else.
   SUBROUTINE structural_write_xyz(atoms, bmesh, num_wann, channel)
      TYPE(t_atoms), INTENT(IN) :: atoms
      TYPE(t_wgauge_bmesh), INTENT(IN) :: bmesh
      INTEGER, INTENT(IN) :: num_wann, channel
      INTEGER :: iu, n, ia
      CHARACTER(LEN=8) :: chs

      WRITE (chs, '(i0)') channel
      OPEN (newunit=iu, file=wannierlib_export_file('WF'//TRIM(chs)//'_centres.xyz'), &
            status='replace')
      WRITE (iu, '(i6)') num_wann + atoms%nat
      WRITE (iu, '(a)') ' Wannier centres and atoms, written by FLEUR'
      !> No length factor here, and that is deliberate: .xyz is Angstrom by definition of
      !> the format, so this file does not follow the dialect the way lattice.dat does.
      !> Applying the factor would "fix" it into being wrong under orbitrans.
      !>
      !> The centres come from Wannier90 already in Angstrom and go out unchanged.
      DO n = 1, num_wann
         WRITE (iu, '("X",6x,3(f14.8,3x))') bmesh%centres(:, n)
      END DO
      !> atoms%pos is Cartesian and in Bohr; nz is per TYPE, so the atom's type indexes it.
      DO ia = 1, atoms%nat
         WRITE (iu, '(a2,5x,3(f14.8,3x))') namat_const(atoms%nz(atoms%itype(ia))), &
            atoms%pos(:, ia)*bohr_to_angstrom_const
      END DO
      CLOSE (iu)
   END SUBROUTINE structural_write_xyz

END MODULE m_wannierlib_export_structural
