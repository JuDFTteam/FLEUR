!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
!>  Where the real-space operator files land, and under which name.
!>
!>  rs="T" renders every operator ONCE. A consumer's element in <export> does not add
!>  a second rendering next to the first: it decides the directory the one rendering is
!>  written into and the name it is written under. Nothing is copied and nothing is
!>  moved after the fact -- the writers below already take their filename as an
!>  argument, so the choice is made before the file is opened.
!>
!>  The two consumers hardcode what they read:
!>
!>    orbitrans  opens a relative `input/` and INQUIREs for `spin`, `orbital`,
!>               `spin_orbit`, `hoppings`, `rpts`, `bmn`, `cmn`, `fmn` -- generic names
!>               that carry no spin channel and no seedname.
!>    JuWIP      opens `w90files/` (a hardcoded character(len=9) in its source) and reads
!>               OUR names unchanged, because it was written against the files a FLEUR
!>               run already leaves behind.
!>
!>  So JuWIP is a move and orbitrans is a move plus a rename, and both are this table.
!>
!>  What does NOT get renamed: a second spin channel. A collinear two-channel run
!>  wannierises each channel on its own and orbitrans wants one 2N basis, which is a
!>  physical combination (col2ot.py) and not a name. WF2_* therefore keeps its own name
!>  inside the directory rather than colliding with WF1_* over `hoppings`.
MODULE m_wannierlib_export_paths
   USE m_juDFT
   USE m_constants, ONLY: bohr_to_angstrom_const
   USE m_types_wannierlib, ONLY: t_wannierlib_wannierize
   IMPLICIT NONE
   PRIVATE

   PUBLIC :: wannierlib_export_dir_set, wannierlib_export_file, wannierlib_export_dir
   PUBLIC :: wannierlib_export_bare, wannierlib_export_length_factor
   PUBLIC :: wannierlib_export_mirror, wannierlib_export_mirror_path

   !> Empty until a run sets it, which is also what a run without a consumer flag keeps:
   !> the canonical names in the run directory, exactly as before this table existed.
   CHARACTER(LEN=:), ALLOCATABLE :: out_dir
   LOGICAL :: rename_for_orbitrans = .FALSE.

   !> The second dialect, when a run asked for two. Unallocated when it asked for one.
   CHARACTER(LEN=:), ALLOCATABLE :: mirror_dir

   !> One row per exported object: its canonical name, what orbitrans calls it, and
   !> whether the renamed file drops the Wannier90 header.
   !>
   !> This replaces three SELECT CASE and INDEX lookups that had to agree with each
   !> other by hand. A new object is a row; a new dialect is a column.
   TYPE :: t_export_object
      CHARACTER(LEN=16) :: canonical
      CHARACTER(LEN=16) :: orbitrans
      !> Dropped WITH the rename: the name promises the layout, so WF2_hr.dat, which is
      !> never renamed, keeps its header.
      LOGICAL :: bare_renamed
      !> Bare under BOTH names, because this one is not a Wannier90 file to begin with.
      LOGICAL :: bare_always
   END TYPE t_export_object

   TYPE(t_export_object), PARAMETER :: OBJECTS(19) = [ &
      t_export_object('WF1_hr.dat',  'hoppings',   .TRUE.,  .FALSE.), &
      t_export_object('WF1_r.dat',   'position',   .TRUE.,  .FALSE.), &
      t_export_object('WF1_bmn.dat', 'bmn',        .TRUE.,  .FALSE.), &
      t_export_object('WF1_cmn.dat', 'cmn',        .FALSE., .FALSE.), &
      t_export_object('WF1_fmn.dat', 'fmn',        .FALSE., .FALSE.), &
      t_export_object('rspauli.1',   'spin',       .FALSE., .FALSE.), &
      t_export_object('anglmomrs.1', 'orbital',    .FALSE., .FALSE.), &
      t_export_object('rssocmat.1',  'spin_orbit', .FALSE., .FALSE.), &
      !> Read by the third exchange source of io_module, next to J_xc_atom and
      !> J_xc_wann. It lands in H_xc_ext_R, so it has to be bare and in eV.
      t_export_object('rshxc.1',     'H_xc',       .TRUE.,  .TRUE.), &
      !> orbitrans reads `dum, R(1:3)` from this one and ignores our fifth column,
      !> the degeneracy -- list-directed input takes what it asks for.
      t_export_object('wig_vectors', 'rpts',       .FALSE., .FALSE.), &
      !> Neither has an orbitrans name: these two are Wannier90's own formats, so the
      !> mirror links them but the rename leaves them alone.
      t_export_object('WF1_tb.dat',  'WF1_tb.dat',      .FALSE., .FALSE.), &
      t_export_object('WF1_centres.xyz', 'WF1_centres.xyz', .FALSE., .FALSE.), &
      !> The crystal. Every consumer of an O(R) needs it -- an H(R) without the lattice it
      !> was built on is a table of numbers -- and until these rows existed only one got it.
      !> The canonical name carries .dat because that is the Wannier90-side spelling, next
      !> to WF1_hr.dat; orbitrans drops it, as it drops every extension.
      t_export_object('lattice.dat',  'lattice',      .FALSE., .FALSE.), &
      t_export_object('atom_centers', 'atom_centers', .FALSE., .FALSE.), &
      t_export_object('wann_centers', 'wann_centers', .FALSE., .FALSE.), &
      t_export_object('N_wann_atom',  'N_wann_atom',  .FALSE., .FALSE.), &
      !> Written too, and with the same name in every dialect. They are here so that this
      !> table is the full census of what a run leaves behind rather than only of what gets
      !> renamed -- a mirror can only link what it can enumerate.
      t_export_object('ndegen',       'ndegen',       .FALSE., .FALSE.), &
      t_export_object('rstorque.1',   'rstorque.1',   .FALSE., .FALSE.), &
      t_export_object('updown.perpmag', 'updown.perpmag', .FALSE., .FALSE.)]

CONTAINS

   !> The row for a canonical name, or 0 when the object has no entry: a second spin
   !> channel or a diagnostic, which keeps its own name and simply moves.
   PURE FUNCTION export_row(canonical) RESULT(irow)
      CHARACTER(LEN=*), INTENT(IN) :: canonical
      INTEGER :: irow, i

      irow = 0
      DO i = 1, SIZE(OBJECTS)
         IF (TRIM(OBJECTS(i)%canonical) == TRIM(canonical)) THEN
            irow = i
            RETURN
         END IF
      END DO
   END FUNCTION export_row

   !> The length unit the active dialect writes geometry in.
   !>
   !> orbitrans reads Bohr: its lattice feeds a kptgen that works in atomic units. A
   !> Wannier90 reader expects Angstrom, which is what the WF1_hr.dat and WF1_r.dat sitting
   !> beside it are already written in -- so a lattice in Bohr next to them is the kind of
   !> mistake that yields plausible numbers and no complaint.
   PURE FUNCTION wannierlib_export_length_factor() RESULT(f)
      REAL :: f

      IF (rename_for_orbitrans) THEN
         f = 1.0
      ELSE
         f = bohr_to_angstrom_const
      END IF
   END FUNCTION wannierlib_export_length_factor

   !> Decide the directory once per run and create it. Rank 0 creates, every rank records,
   !> because the name is needed wherever a filename is built and only rank 0 opens.
   SUBROUTINE wannierlib_export_dir_set(wl, irank)
      TYPE(t_wannierlib_wannierize), INTENT(IN) :: wl
      INTEGER, INTENT(IN) :: irank
      INTEGER :: stat

      !> Two consumers want the same rendering in two places, and there is still only one
      !> rendering: the first dialect owns the file and the second gets a hard link to it
      !> under the name it reads. A link costs no bytes, which is the whole reason this is
      !> not a copy -- the operators of one run are gigabytes (1.4 GB of WF1_cmn.dat in the
      !> 3Q case), so a copy would be a second copy of the same numbers. And a link may
      !> carry a different name, which is exactly what the rename is.
      rename_for_orbitrans = wl%export%orbitrans
      IF (wl%export%orbitrans) THEN
         out_dir = 'input'
         !> JuWIP reads our names unchanged, so its view needs no rename.
         IF (wl%export%juwip) mirror_dir = 'w90files'
      ELSE IF (wl%export%juwip) THEN
         out_dir = 'w90files'
      ELSE
         out_dir = ''
         RETURN
      END IF

      IF (irank == 0) THEN
         !> Fortran has no portable mkdir, so this is a shell call, as in the orbitrans
         !> export. Raising here beats letting every OPEN below fail on a missing path.
         CALL EXECUTE_COMMAND_LINE('mkdir -p '//out_dir, exitstat=stat)
         IF (stat /= 0) CALL juDFT_error('wannierlib: could not create '//out_dir//'/', &
                                         calledby='wannierlib_export_dir_set')
         IF (ALLOCATED(mirror_dir)) THEN
            CALL EXECUTE_COMMAND_LINE('mkdir -p '//mirror_dir, exitstat=stat)
            IF (stat /= 0) CALL juDFT_error('wannierlib: could not create '//mirror_dir//'/', &
                                            calledby='wannierlib_export_dir_set')
         END IF
      END IF
   END SUBROUTINE wannierlib_export_dir_set

   !> The directory in force, '' when the files stay in the run directory. For the export
   !> that writes structural files of its own and has to land in the same place.
   FUNCTION wannierlib_export_dir() RESULT(d)
      CHARACTER(LEN=:), ALLOCATABLE :: d
      d = ''
      IF (ALLOCATED(out_dir)) d = out_dir
   END FUNCTION wannierlib_export_dir

   !> Canonical name in, path to open out.
   FUNCTION wannierlib_export_file(canonical) RESULT(path)
      CHARACTER(LEN=*), INTENT(IN) :: canonical
      CHARACTER(LEN=:), ALLOCATABLE :: path

      path = TRIM(canonical)
      IF (.NOT. ALLOCATED(out_dir)) RETURN
      IF (LEN(out_dir) == 0) RETURN
      IF (rename_for_orbitrans) path = orbitrans_name(path)
      path = out_dir//'/'//path
   END FUNCTION wannierlib_export_file

   !> The name orbitrans has in its OPEN statements, from the table above.
   PURE FUNCTION orbitrans_name(canonical) RESULT(name)
      CHARACTER(LEN=*), INTENT(IN) :: canonical
      CHARACTER(LEN=:), ALLOCATABLE :: name
      INTEGER :: irow

      irow = export_row(canonical)
      IF (irow == 0) THEN
         name = TRIM(canonical)
      ELSE
         name = TRIM(OBJECTS(irow)%orbitrans)
      END IF
   END FUNCTION orbitrans_name

   !> Does this path hold a matrix orbitrans reads, rather than a Wannier90 file?
   !>
   !> The three Wannier90 layouts open with three header lines, and the 'hr' one follows
   !> them with the degeneracy block. orbitrans reads none of that: it takes `hoppings`,
   !> `position` and `bmn` with list-directed input from the first line, and the
   !> degeneracies from a file of their own. A header reaching it is a syntax error in
   !> the middle of a run, and in `rpts` or `lattice`, whose shape is different, it would
   !> be worse than an error: plausible numbers and no complaint.
   !>
   !> Asked of the RESOLVED path, so the row is looked up in the column the active
   !> dialect wrote: being bare belongs to the name on disk and not to the export flag.
   !> That is what keeps the header on WF2_hr.dat, the second channel of a collinear run,
   !> which is never renamed and so keeps the layout its name promises.
   FUNCTION wannierlib_export_bare(path) RESULT(bare)
      CHARACTER(LEN=*), INTENT(IN) :: path
      LOGICAL :: bare
      INTEGER :: islash, i
      CHARACTER(LEN=:), ALLOCATABLE :: base

      islash = INDEX(path, '/', back=.TRUE.)
      base = TRIM(path(islash + 1:))

      bare = .FALSE.
      DO i = 1, SIZE(OBJECTS)
         IF (rename_for_orbitrans) THEN
            IF (TRIM(OBJECTS(i)%orbitrans) /= base) CYCLE
            bare = OBJECTS(i)%bare_renamed .OR. OBJECTS(i)%bare_always
         ELSE
            IF (TRIM(OBJECTS(i)%canonical) /= base) CYCLE
            bare = OBJECTS(i)%bare_always
         END IF
         RETURN
      END DO
   END FUNCTION wannierlib_export_bare

   !> Where the second dialect needs its OWN file rather than a link, and '' when a link
   !> will do.
   !>
   !> A hard link publishes one set of bytes under two names, which is right only while
   !> both names promise the same layout. For the three rows whose header the rename
   !> strips, they do not: `hoppings` is headerless BECAUSE it is called `hoppings`, and linking
   !> it to `WF1_hr.dat` hands JuWIP a file whose name says the header is there. JuWIP reads
   !> num_wann and nrpts from lines two and three, so it gets the first two integers of the
   !> matrix instead -- the R vector, which is negative -- and its own check reports
   !> n_wf=-1 as a WARNING and carries on.
   !>
   !> So those three are written twice, once per layout, and the mirror skips them. Only the
   !> three pay for it: the big ones (WF1_cmn.dat is 1.1 GB in gamma-FeMn) are bare under
   !> both names and keep sharing their bytes.
   FUNCTION wannierlib_export_mirror_path(path) RESULT(mpath)
      CHARACTER(LEN=*), INTENT(IN) :: path
      CHARACTER(LEN=:), ALLOCATABLE :: mpath, base
      INTEGER :: islash, i

      mpath = ''
      IF (.NOT. ALLOCATED(mirror_dir)) RETURN
      !> Only the renaming dialect drops a header, so only it can disagree with the mirror.
      IF (.NOT. rename_for_orbitrans) RETURN

      islash = INDEX(path, '/', back=.TRUE.)
      base = TRIM(path(islash + 1:))

      DO i = 1, SIZE(OBJECTS)
         IF (TRIM(OBJECTS(i)%orbitrans) /= base) CYCLE
         !> Same layout under both names: one set of bytes is enough.
         IF (.NOT. OBJECTS(i)%bare_renamed) RETURN
         IF (OBJECTS(i)%bare_always) RETURN
         mpath = mirror_dir//'/'//TRIM(OBJECTS(i)%canonical)
         RETURN
      END DO
   END FUNCTION wannierlib_export_mirror_path

   !> Give the second dialect its own view of everything the first one wrote.
   !>
   !> Called once, after the operators and the structural files are on disk. It walks the
   !> TABLE and not the directory -- Fortran cannot list a directory, and a census that is
   !> a table can be audited by a test. That is why every file a run writes has a row
   !> above, including the ones no dialect renames.
   !>
   !> A link that cannot be made is an error rather than a warning. The run was asked for
   !> two consumers, and half a delivery that nobody is told about is the exact failure
   !> mode this module exists to prevent.
   SUBROUTINE wannierlib_export_mirror(n_channels, irank)
      INTEGER, INTENT(IN) :: n_channels, irank
      INTEGER :: i, ch, stat
      LOGICAL :: l_there
      CHARACTER(LEN=20) :: canon
      CHARACTER(LEN=8) :: chs
      CHARACTER(LEN=:), ALLOCATABLE :: src, dst

      IF (irank /= 0) RETURN
      IF (.NOT. ALLOCATED(mirror_dir)) RETURN

      DO ch = 1, MAX(1, n_channels)
         DO i = 1, SIZE(OBJECTS)
            canon = OBJECTS(i)%canonical
            IF (canon(1:3) == 'WF1') THEN
               WRITE (chs, '(i0)') ch
               canon = 'WF'//TRIM(chs)//TRIM(OBJECTS(i)%canonical(4:))
            ELSE IF (ch > 1) THEN
               !> Everything else is written once per run, not once per channel.
               CYCLE
            END IF

            src = wannierlib_export_file(TRIM(canon))
            INQUIRE (file=src, exist=l_there)
            IF (.NOT. l_there) CYCLE

            !> Already written under both names, in each name's own layout, because a link
            !> could not carry both. Overwriting it with `ln -f` here is exactly the bug.
            IF (LEN(wannierlib_export_mirror_path(src)) > 0) CYCLE

            !> The mirror writes canonical names. Only the first dialect renames, and the
            !> only second consumer there is -- JuWIP -- reads our names unchanged. The day
            !> one arrives that renames, this is where its column gets read.
            dst = mirror_dir//'/'//TRIM(canon)

            CALL EXECUTE_COMMAND_LINE('ln -f '//src//' '//dst, exitstat=stat)
            IF (stat /= 0) CALL juDFT_error('wannierlib: could not link '//dst//' to the '// &
                                            'file the other consumer owns', &
                                            hint='both directories must be on one filesystem', &
                                            calledby='wannierlib_export_mirror')
         END DO
      END DO
   END SUBROUTINE wannierlib_export_mirror

END MODULE m_wannierlib_export_paths
