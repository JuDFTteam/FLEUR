!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_outfile
   ! Helpers for the human readable output file 'out'.
   !
   ! Layout: sections start with '## Title', values are written as
   ! 'key ..... : value  unit' and tables use fixed-width columns with an
   ! underlined header. Everything is plain text and also valid markdown.
   !
   ! All routines write to oUnit and do nothing on ranks that have no out file
   ! (see out_set_active), so callers need no rank test.
   USE m_constants, ONLY: oUnit
   IMPLICIT NONE
   PRIVATE

   INTEGER, PARAMETER :: OUT_MINIMAL  = 0 ! setup and iteration summaries only
   INTEGER, PARAMETER :: OUT_NORMAL   = 1 ! default
   INTEGER, PARAMETER :: OUT_DETAILED = 2 ! additional per-atom/per-spin information
   INTEGER, PARAMETER :: OUT_DEBUG    = 3 ! everything that is useful for debugging

   INTEGER, PARAMETER :: KEY_WIDTH = 30
   INTEGER, PARAMETER :: MAX_COLS = 24

   INTEGER :: level = OUT_NORMAL
   LOGICAL :: active = .TRUE.
   LOGICAL :: after_section = .FALSE. ! the last output was a section header
   INTEGER :: null_unit = -1 ! unit connected to the null device, for suppressed output
   INTEGER :: ncols = 0
   INTEGER :: colwidth(MAX_COLS) = 0

   INTERFACE out_kv
      MODULE PROCEDURE out_kv_int, out_kv_real, out_kv_logical, out_kv_string
   END INTERFACE

   INTERFACE out_cell
      MODULE PROCEDURE out_cell_int, out_cell_real
   END INTERFACE

   PUBLIC :: OUT_MINIMAL, OUT_NORMAL, OUT_DETAILED, OUT_DEBUG
   PUBLIC :: out_set_level, out_level, out_set_active, out_enabled, out_level_from_string, out_unit
   PUBLIC :: out_section, out_subsection, out_blank, out_note, out_warn, out_kv
   PUBLIC :: out_table_header, out_table_row, out_cell

CONTAINS

   SUBROUTINE out_set_level(lvl)
      INTEGER, INTENT(IN) :: lvl
      level = MAX(OUT_MINIMAL, MIN(OUT_DEBUG, lvl))
   END SUBROUTINE out_set_level

   INTEGER FUNCTION out_level()
      out_level = level
   END FUNCTION out_level

   ! Switch off all output (ranks without an out file)
   SUBROUTINE out_set_active(is_active)
      LOGICAL, INTENT(IN) :: is_active
      active = is_active
   END SUBROUTINE out_set_active

   ! True if output of the given level is wanted and written on this rank
   LOGICAL FUNCTION out_enabled(lvl)
      INTEGER, INTENT(IN) :: lvl
      out_enabled = active .AND. (level >= lvl)
   END FUNCTION out_enabled

   ! Unit for existing WRITE statements: the out file if output of this level is
   ! wanted, otherwise a unit connected to the null device.
   !    WRITE (out_unit(OUT_DEBUG), FMT=...) ...
   INTEGER FUNCTION out_unit(lvl)
      INTEGER, INTENT(IN) :: lvl
      INTEGER :: ios
      IF (active .AND. level >= lvl) THEN
         out_unit = oUnit
         RETURN
      END IF
!$OMP CRITICAL (out_null_unit)
      IF (null_unit < 0) THEN
         OPEN (NEWUNIT=null_unit, FILE='/dev/null', STATUS='old', ACTION='write', IOSTAT=ios)
         IF (ios /= 0) OPEN (NEWUNIT=null_unit, STATUS='scratch', IOSTAT=ios)
      END IF
!$OMP END CRITICAL (out_null_unit)
      out_unit = null_unit
   END FUNCTION out_unit

   ! Name ('minimal', ..., 'debug') or number (0-3) to level; -1 if not valid
   INTEGER FUNCTION out_level_from_string(str)
      CHARACTER(LEN=*), INTENT(IN) :: str
      INTEGER :: ios, n
      SELECT CASE (TRIM(ADJUSTL(str)))
      CASE ('minimal')
         out_level_from_string = OUT_MINIMAL
      CASE ('normal')
         out_level_from_string = OUT_NORMAL
      CASE ('detailed')
         out_level_from_string = OUT_DETAILED
      CASE ('debug')
         out_level_from_string = OUT_DEBUG
      CASE DEFAULT
         out_level_from_string = -1
         READ (str, *, IOSTAT=ios) n
         IF (ios == 0 .AND. n >= OUT_MINIMAL .AND. n <= OUT_DEBUG) out_level_from_string = n
      END SELECT
   END FUNCTION out_level_from_string

   SUBROUTINE out_blank(lvl)
      INTEGER, INTENT(IN), OPTIONAL :: lvl
      IF (.NOT. wanted(lvl)) RETURN
      WRITE (oUnit, '(a)') ''
   END SUBROUTINE out_blank

   ! '## Title' preceded and followed by an empty line
   ! trailing_text: plain WRITEs follow, so a later subsection keeps its blank line
   SUBROUTINE out_section(title, lvl, trailing_text)
      CHARACTER(LEN=*), INTENT(IN)  :: title
      INTEGER, INTENT(IN), OPTIONAL :: lvl
      LOGICAL, INTENT(IN), OPTIONAL :: trailing_text
      IF (.NOT. wanted(lvl)) RETURN
      WRITE (oUnit, '(/,2a,/)') '## ', TRIM(title)
      after_section = .TRUE.
      IF (PRESENT(trailing_text)) after_section = .NOT. trailing_text
   END SUBROUTINE out_section

   ! '### Title'
   SUBROUTINE out_subsection(title, lvl)
      CHARACTER(LEN=*), INTENT(IN)  :: title
      INTEGER, INTENT(IN), OPTIONAL :: lvl
      LOGICAL :: was_section
      was_section = after_section
      IF (.NOT. wanted(lvl)) RETURN
      IF (.NOT. was_section) WRITE (oUnit, '(a)') ''
      WRITE (oUnit, '(2a)') '### ', TRIM(title)
   END SUBROUTINE out_subsection

   SUBROUTINE out_note(text, lvl)
      CHARACTER(LEN=*), INTENT(IN)  :: text
      INTEGER, INTENT(IN), OPTIONAL :: lvl
      IF (.NOT. wanted(lvl)) RETURN
      WRITE (oUnit, '(2a)') '   ', TRIM(text)
   END SUBROUTINE out_note

   ! Warnings are written at every level
   SUBROUTINE out_warn(text)
      CHARACTER(LEN=*), INTENT(IN) :: text
      IF (.NOT. active) RETURN
      WRITE (oUnit, '(2a)') '   WARNING: ', TRIM(text)
   END SUBROUTINE out_warn

   SUBROUTINE out_kv_string(key, value, unit, lvl)
      CHARACTER(LEN=*), INTENT(IN)           :: key, value
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: unit
      INTEGER, INTENT(IN), OPTIONAL          :: lvl
      IF (.NOT. wanted(lvl)) RETURN
      WRITE (oUnit, '(4a)') '   ', keyfield(key), ' : ', TRIM(ADJUSTL(value)) // unit_suffix(unit)
   END SUBROUTINE out_kv_string

   SUBROUTINE out_kv_int(key, value, unit, lvl)
      CHARACTER(LEN=*), INTENT(IN)           :: key
      INTEGER, INTENT(IN)                    :: value
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: unit
      INTEGER, INTENT(IN), OPTIONAL          :: lvl
      CHARACTER(LEN=32) :: buf
      IF (.NOT. wanted(lvl)) RETURN
      WRITE (buf, '(i0)') value
      CALL out_kv_string(key, buf, unit, lvl)
   END SUBROUTINE out_kv_int

   ! Real value; fmt is a Fortran edit descriptor (default f16.8)
   SUBROUTINE out_kv_real(key, value, unit, fmt, lvl)
      CHARACTER(LEN=*), INTENT(IN)           :: key
      REAL, INTENT(IN)                       :: value
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: unit, fmt
      INTEGER, INTENT(IN), OPTIONAL          :: lvl
      CHARACTER(LEN=64) :: buf, f
      IF (.NOT. wanted(lvl)) RETURN
      f = '(f16.8)'
      IF (PRESENT(fmt)) f = '(' // TRIM(fmt) // ')'
      WRITE (buf, f) value
      CALL out_kv_string(key, buf, unit, lvl)
   END SUBROUTINE out_kv_real

   SUBROUTINE out_kv_logical(key, value, lvl)
      CHARACTER(LEN=*), INTENT(IN)  :: key
      LOGICAL, INTENT(IN)           :: value
      INTEGER, INTENT(IN), OPTIONAL :: lvl
      IF (.NOT. wanted(lvl)) RETURN
      IF (value) THEN
         CALL out_kv_string(key, 'yes', lvl=lvl)
      ELSE
         CALL out_kv_string(key, 'no', lvl=lvl)
      END IF
   END SUBROUTINE out_kv_logical

   ! Header line and underline of a table; widths are the column widths in
   ! characters (a blank is added between columns).
   SUBROUTINE out_table_header(titles, widths, lvl)
      CHARACTER(LEN=*), INTENT(IN)  :: titles(:)
      INTEGER, INTENT(IN)           :: widths(:)
      INTEGER, INTENT(IN), OPTIONAL :: lvl
      CHARACTER(LEN=400) :: line
      INTEGER :: i, pos
      ncols = MIN(SIZE(titles), SIZE(widths), MAX_COLS)
      colwidth(:ncols) = widths(:ncols)
      IF (.NOT. wanted(lvl)) RETURN
      line = ''
      pos = 4
      DO i = 1, ncols
         line(pos:pos + widths(i) - 1) = rjust(titles(i), widths(i))
         pos = pos + widths(i) + 1
      END DO
      WRITE (oUnit, '(a)') TRIM(line)
      line = ''
      pos = 4
      DO i = 1, ncols
         line(pos:pos + widths(i) - 1) = REPEAT('-', widths(i))
         pos = pos + widths(i) + 1
      END DO
      WRITE (oUnit, '(a)') TRIM(line)
   END SUBROUTINE out_table_header

   ! One table row; the cells are formatted with out_cell (or are plain strings)
   SUBROUTINE out_table_row(cells, lvl)
      CHARACTER(LEN=*), INTENT(IN)  :: cells(:)
      INTEGER, INTENT(IN), OPTIONAL :: lvl
      CHARACTER(LEN=400) :: line
      INTEGER :: i, pos
      IF (.NOT. wanted(lvl)) RETURN
      line = ''
      pos = 4
      DO i = 1, MIN(SIZE(cells), ncols)
         line(pos:pos + colwidth(i) - 1) = rjust(cells(i), colwidth(i))
         pos = pos + colwidth(i) + 1
      END DO
      WRITE (oUnit, '(a)') TRIM(line)
   END SUBROUTINE out_table_row

   ! Text right-aligned in a field of w characters (cut if too long)
   FUNCTION rjust(text, w) RESULT(field)
      CHARACTER(LEN=*), INTENT(IN) :: text
      INTEGER, INTENT(IN)          :: w
      CHARACTER(LEN=w)             :: field
      CHARACTER(LEN=LEN(text))     :: t
      INTEGER :: n
      t = ADJUSTL(text)
      n = MIN(LEN_TRIM(t), w)
      field = REPEAT(' ', w - n)//t(:n)
   END FUNCTION rjust

   FUNCTION out_cell_int(value) RESULT(cell)
      INTEGER, INTENT(IN) :: value
      CHARACTER(LEN=32)   :: cell
      WRITE (cell, '(i0)') value
   END FUNCTION out_cell_int

   FUNCTION out_cell_real(value, decimals) RESULT(cell)
      REAL, INTENT(IN)    :: value
      INTEGER, INTENT(IN) :: decimals
      CHARACTER(LEN=32)   :: cell
      CHARACTER(LEN=16)   :: f
      WRITE (f, '(a,i0,a)') '(f0.', decimals, ')'
      WRITE (cell, f) value
      ! f0.d drops the leading zero
      IF (cell(1:1) == '.') cell = '0' // TRIM(cell)
      IF (cell(1:2) == '-.') cell = '-0' // TRIM(cell(2:))
   END FUNCTION out_cell_real

   LOGICAL FUNCTION wanted(lvl)
      INTEGER, INTENT(IN), OPTIONAL :: lvl
      wanted = active
      IF (PRESENT(lvl)) wanted = active .AND. (level >= lvl)
      IF (wanted) after_section = .FALSE.
   END FUNCTION wanted

   FUNCTION keyfield(key) RESULT(field)
      CHARACTER(LEN=*), INTENT(IN) :: key
      CHARACTER(LEN=KEY_WIDTH)     :: field
      INTEGER :: n
      field = ''
      n = MIN(LEN_TRIM(key), KEY_WIDTH - 2)
      field(:n) = key(:n)
      IF (n < KEY_WIDTH - 1) field(n + 2:) = REPEAT('.', KEY_WIDTH - n - 1)
   END FUNCTION keyfield

   FUNCTION unit_suffix(unit) RESULT(s)
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: unit
      CHARACTER(LEN=:), ALLOCATABLE :: s
      s = ''
      IF (PRESENT(unit)) s = '  ' // TRIM(unit)
   END FUNCTION unit_suffix

END MODULE m_outfile
