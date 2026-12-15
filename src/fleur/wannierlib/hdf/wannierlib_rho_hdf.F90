!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------

!> The channel density matrix, its spectrum and its eigenvectors, written whole to
!> densityMatrix.hdf under <projections printMatrix="T"/>.
!>
!> WHY NOT THE out.xml. rho went there through writeXMLElementMatrixPoly, which builds
!> every row in a CHARACTER(LEN=400) and spends 19 of those characters on each complex
!> element. That caps a row at about 21 channels: one atom with lmax=3 fits, two atoms
!> do not, and the run does not report it -- the internal write overflows and the rank
!> dies with SIGKILL while the out file still ends mid-report. Silicon, the smallest
!> two-atom case there is, already crosses it.
!>
!> WHY NOT THE EXPORT ROSTER. wl_hdf_create only makes files on WL_HDF_WHAT, and that
!> list is also the one the checkpoint stamp walks. Those are the files <export> writes
!> for an outside consumer. This one is a diagnostic of the selector, written before
!> anything is wannierised and belonging to no consumer, so it is created here and stays
!> off that list on purpose.
!>
!> WHAT A READER GETS. The eigenvectors are the trial orbitals the selector would hand
!> to Wannier90, so the file is enough to reproduce the choice without rerunning: the
!> matrix, the spectrum, the vectors, and the legend saying which (atom, l, m, spin)
!> each row and column is. Energies are in eV relative to E_F, following the rule that
!> an HDF file of ours carries eV and Angstrom and never Hartree.
!>
!> HOW IT LOOKS FROM OUTSIDE. These arrays are written from Fortran, so a C or Python
!> reader sees the axes in the opposite order, and for the eigenvectors that is not a
!> detail: the columns of vec become ROWS. Measured on Si and Pt -- taking them as
!> columns leaves |RV - V*lambda| at 2.7e-01, as rows it is 2.1e-16. A reader cannot
!> guess that, so the file says it in the 'layout' attribute rather than leaving it to
!> whoever opens it.
MODULE m_wannierlib_rho_hdf
#ifdef CPP_HDF
   USE hdf5
   USE m_hdf_tools
   USE m_wannierlib_hdf_util, ONLY: wr_r1, wr_r3, wr_i1, wl_grp, wl_grp_close
#endif
   USE m_juDFT
   USE m_constants, ONLY: hartree_to_ev_const
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: wl_rho_hdf_write

   !> Bump when the layout changes, so a reader can refuse what it does not know.
   INTEGER, PARAMETER :: RHO_HDF_VERSION = 1

CONTAINS

   !> Write the file. Everything comes in as plain arrays rather than as the selector's
   !> own type: this module then depends on nothing of wannierlib but the HDF helpers,
   !> and the selector keeps chan_atom and chan_lm to itself.
   !>
   !> Complex data goes out as a leading dimension of 2, real part first. HDF5 has no
   !> complex type and the rest of our files already split them this way, so a reader
   !> that knows one knows all of them.
   SUBROUTINE wl_rho_hdf_write(jspin, n_atom, n_chan, n_kpt, rho, ev, vec, &
                               atom, l, m, sp, tr, w_sum, e_lo, e_hi, ef, l_allband)
      INTEGER, INTENT(IN) :: jspin, n_atom, n_chan, n_kpt
      COMPLEX, INTENT(IN) :: rho(:, :)   !! (n_chan, n_chan)
      REAL,    INTENT(IN) :: ev(:)       !! eigenvalues, heaviest first
      COMPLEX, INTENT(IN) :: vec(:, :)   !! their eigenvectors, as columns, same order
      !> The legend, one entry per channel, in the order the rows and columns run.
      INTEGER, INTENT(IN) :: atom(:), l(:), m(:), sp(:)
      REAL,    INTENT(IN) :: tr, w_sum   !! trace of rho, and the window weight
      REAL,    INTENT(IN) :: e_lo, e_hi, ef   !! window edges and E_F, all in Htr
      LOGICAL, INTENT(IN) :: l_allband   !! .TRUE. when there was no frozen window

      CHARACTER(LEN=80) :: filename

#ifdef CPP_HDF
      INTEGER(HID_T) :: fid, gid, cid
      INTEGER :: e, i, j
      REAL, ALLOCATABLE :: buf(:, :, :)
      LOGICAL :: l_ex
#endif

      WRITE (filename, '(a,i0,a)') 'densityMatrix.', MAX(jspin, 1), '.hdf'

#ifndef CPP_HDF
      !> Declaring inside the ifdef and using outside is how a build without the feature
      !> breaks, so the argument list is read here too: this says what it cannot do and
      !> leaves the run alive, because printMatrix is a diagnostic and nothing depends on it.
      IF (n_chan > 0 .AND. n_atom > 0) CONTINUE
      CALL juDFT_warn('wannierlib: <projections printMatrix="T"/> needs a build with HDF5', &
                      hint='configure with HDF5, or read the spectrum from the out file', &
                      calledby='wl_rho_hdf_write')
#else
      IF (SIZE(rho, 1) /= n_chan .OR. SIZE(ev) /= n_chan) &
         CALL juDFT_error('wannierlib: the density matrix does not match the channel count', &
                          calledby='wl_rho_hdf_write')

      INQUIRE (file=TRIM(filename), exist=l_ex)
      IF (l_ex) CALL system('rm '//TRIM(filename))
      CALL h5fcreate_f(TRIM(filename), H5F_ACC_TRUNC_F, fid, e, H5P_DEFAULT_F, H5P_DEFAULT_F)
      CALL h5gopen_f(fid, '/', gid, e)

      CALL io_write_attint0(gid, 'version', RHO_HDF_VERSION)
      CALL io_write_attint0(gid, 'atoms', n_atom)
      CALL io_write_attint0(gid, 'channels', n_chan)
      CALL io_write_attint0(gid, 'spin', jspin)
      CALL io_write_attint0(gid, 'nkpt', n_kpt)
      CALL io_write_attreal0(gid, 'trace', tr)
      CALL io_write_attreal0(gid, 'windowWeight', w_sum)
      !> What no channel can see is the rest: the share of the window the muffin tins
      !> hold. It is the first number to read, so it is an attribute and not a dataset.
      IF (w_sum > 0.0) CALL io_write_attreal0(gid, 'muffinTinFraction', tr / w_sum)
      !> Said here because it cannot be inferred: rho is Hermitian, so transposing it
      !> changes nothing a reader could notice, and the eigenvectors would then be read
      !> the wrong way round in silence.
      CALL io_write_attchar0(gid, 'layout', 'written from Fortran: from C/Python the '// &
         'axes are reversed. rho[i,j,0]+1j*rho[i,j,1] is rho_ij, and '// &
         'eigenvectors[a,i,0]+1j*eigenvectors[a,i,1] is component i of eigenvector a')
      CALL io_write_attlog0(gid, 'allBands', l_allband)
      IF (.NOT. l_allband) THEN
         CALL io_write_attreal0(gid, 'windowLower', (e_lo - ef) * hartree_to_ev_const)
         CALL io_write_attreal0(gid, 'windowUpper', (e_hi - ef) * hartree_to_ev_const)
         CALL io_write_attchar0(gid, 'windowUnits', 'eV from E_F')
      END IF

      !> The legend. Without it the matrix is a square of numbers: nothing else in the
      !> file says that row 7 is the p_z of the second atom.
      CALL wl_grp(gid, 'channels', cid)
      CALL wr_i1(cid, 'atom', [n_chan], atom(1:n_chan))
      CALL wr_i1(cid, 'l', [n_chan], l(1:n_chan))
      CALL wr_i1(cid, 'm', [n_chan], m(1:n_chan))
      CALL wr_i1(cid, 'spin', [n_chan], sp(1:n_chan))
      CALL wl_grp_close(cid)

      ALLOCATE (buf(2, n_chan, n_chan))
      DO j = 1, n_chan
         DO i = 1, n_chan
            buf(1, i, j) = REAL(rho(i, j))
            buf(2, i, j) = AIMAG(rho(i, j))
         END DO
      END DO
      CALL wr_r3(gid, 'rho', [2, n_chan, n_chan], buf)

      DO j = 1, n_chan
         DO i = 1, n_chan
            buf(1, i, j) = REAL(vec(i, j))
            buf(2, i, j) = AIMAG(vec(i, j))
         END DO
      END DO
      CALL wr_r3(gid, 'eigenvectors', [2, n_chan, n_chan], buf)
      DEALLOCATE (buf)

      CALL wr_r1(gid, 'eigenvalues', [n_chan], ev(1:n_chan))

      CALL h5gclose_f(gid, e)
      CALL h5fclose_f(fid, e)
#endif
   END SUBROUTINE wl_rho_hdf_write

END MODULE m_wannierlib_rho_hdf
