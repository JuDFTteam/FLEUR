!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------

!> What the band window selects out of the SCF results: the energy bounds the input
!> left out, and the eigenvalues of the selected bands over the wannierization mesh.
MODULE m_wannierlib_band_window
   USE m_juDFT
   USE m_constants, ONLY: oUnit
   USE m_types_kpts
   USE m_types_input
   USE m_types_wannierlib, ONLY: t_wannierlib_wannierize
   USE m_types_misc
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: wannierlib_default_windows, wannierlib_create_eig, wannierlib_check_bands
   PUBLIC :: wannierlib_num_wann_from_window
CONTAINS

   !> That the bands the wannierization is about to read were actually computed.
   !>
   !> `numbands` in <cutoffs> and `maxBand` in <wannierlib><bands> are two different knobs
   !> with nearly the same name: the first is how many bands FLEUR KEEPS, the second how
   !> many the wannierization READS. Asking for a band that is not there reports nothing --
   !> the read runs past the end of the record and the run dies with
   !>
   !>      Signal 11 detected on PE: 0
   !>      Last timer: IO (read)  /  Timer: wannierlib
   !>
   !> which names neither bands nor windows, and which is insensitive to num_wann, to the
   !> disentanglement and to the operators, so the search goes everywhere except here. On
   !> Si in October 2026 that cost five runs: numbands was left at 0, FLEUR chose seven
   !> bands for the eight valence electrons, and maxBand asked for the eighth.
   !>
   !> Counted from results%neig, which is how many eigenvalues each k-point actually has.
   !> That is the one count free of convention: `numbands` means spinor bands with SOC and
   !> no noco, and per-channel bands under noco, where FLEUR doubles it -- so comparing
   !> against the input value would be right in one case and wrong in the other.
   SUBROUTINE wannierlib_check_bands(this, results, kpts, input, l_spinors)
      TYPE(t_wannierlib_wannierize), INTENT(IN) :: this
      TYPE(t_results), INTENT(IN) :: results
      TYPE(t_kpts),    INTENT(IN) :: kpts
      TYPE(t_input),   INTENT(IN) :: input
      LOGICAL,         INTENT(IN) :: l_spinors

      INTEGER :: ikpt, jsp, nsp, navail, kworst, jworst

      !> Said first, because it is the one an under-specified <bands> actually hits and
      !> the check below would blame the order of two numbers the user never wrote.
      IF (this%num_bands < 1 .OR. this%max_band < 1) CALL juDFT_error( &
         'wannierlib: <bands> does not say how many bands', &
         hint='give numBands or maxBand -- minBand alone leaves the window open at '// &
              'the top. With a <wannierproj> list numBands defaults to twice num_wann; '// &
              'with <projections from="rho"/> there is no count to default from, '// &
              'because deriving it is what rho is for', &
         calledby='wannierlib_check_bands')

      IF (this%min_band < 1 .OR. this%max_band < this%min_band) CALL juDFT_error( &
         'wannierlib: <bands> has minBand and maxBand the wrong way round or below one', &
         calledby='wannierlib_check_bands')

      IF (.NOT. ALLOCATED(results%eig) .OR. .NOT. ALLOCATED(results%neig)) CALL juDFT_error( &
         'wannierlib: the eigenvalues of the SCF are not available to the wannierization', &
         hint='run the wannierization as a separate step on a converged density', &
         calledby='wannierlib_check_bands')

      !> The scarcest k-point of the wannierization mesh, not the first: the count may
      !> differ between k, and the one that crashes is the one with fewest bands.
      nsp = MERGE(1, input%jspins, l_spinors)
      navail = HUGE(navail)
      kworst = 0; jworst = 0
      DO jsp = 1, nsp
         DO ikpt = 1, kpts%nkptf
            IF (results%neig(kpts%bkp(ikpt), jsp) < navail) THEN
               navail = results%neig(kpts%bkp(ikpt), jsp)
               kworst = ikpt; jworst = jsp
            END IF
         END DO
      END DO

      IF (this%max_band > navail .OR. this%max_band > SIZE(results%eig, 1)) THEN
         WRITE (oUnit, '(/,a)')   'wannierlib: maxBand asks for bands that were not computed'
         WRITE (oUnit, '(a,2i8)') '   bands asked for (min, max) :', this%min_band, this%max_band
         WRITE (oUnit, '(a,i8)')  '   bands available, worst k    :', navail
         WRITE (oUnit, '(a,2i8)') '   at k-point / spin           :', kworst, jworst
         WRITE (oUnit, '(a,i8)')  '   room in results%eig         :', SIZE(results%eig, 1)
         CALL juDFT_error( &
            'wannierlib: maxBand is above the number of bands the calculation has', &
            hint='raise numbands in <cutoffs> to at least maxBand and rerun; '// &
                 'numbands="0" lets FLEUR pick, and it picks what the SCF needs, not what '// &
                 'the wannierization reads', &
            calledby='wannierlib_check_bands')
      END IF
   END SUBROUTINE wannierlib_check_bands

   ! Fill in the energy windows the input did not state, from the range the selected bands
   ! actually span ON THE WANNIERIZATION MESH. That is what Wannier90 falls back to when the
   ! classic route leaves dis_win_min/max out of the .win, and it is the only definition that
   ! cannot cut the manifold.
   !
   ! Measuring the range anywhere else is a silent trap: taken from the SCF mesh, which need
   ! not contain Gamma, the minimum comes out ABOVE the true one, states fall outside the
   ! window at some k, and Wannier90 drops them without a word.
   !
   ! A margin of one microhartree is added on each side so that a band sitting exactly on the
   ! edge is not dropped by rounding.
   !
   ! Both spin channels are scanned when there are two, so a single window holds every band
   ! that will be wannierized in either.
   SUBROUTINE wannierlib_default_windows(this, results, kpts, input, l_spinors)
      TYPE(t_wannierlib_wannierize), INTENT(INOUT) :: this
      TYPE(t_results), INTENT(IN) :: results
      TYPE(t_kpts), INTENT(IN) :: kpts
      TYPE(t_input), INTENT(IN) :: input
      LOGICAL, INTENT(IN) :: l_spinors

      REAL, PARAMETER :: margin = 1.0e-6      ! Hartree
      INTEGER :: ikpt, jsp, nsp
      REAL :: emin, emax

      !> With as many bands as Wannier functions there is no subspace to choose, so there is
      !> no window either: w90 runs no disentanglement and the options are never read. Filling
      !> them in anyway hands it bounds for a step it does not take, and it refuses the run.
      IF (this%num_bands <= this%num_wann) RETURN

      !> Each bound is handled on its own: a window left at its 0.0 default was not given.
      !> Testing the pair instead would break a half-stated window -- give only disWinMin
      !> and disWinMax would stay at zero.
      IF (this%dis_win_min /= 0.0 .AND. this%dis_win_max /= 0.0 .AND. this%dis_froz_min /= 0.0) RETURN

      nsp = MERGE(1, input%jspins, l_spinors)
      emin = HUGE(emin)
      emax = -HUGE(emax)
      DO jsp = 1, nsp
         DO ikpt = 1, kpts%nkptf
            emin = MIN(emin, results%eig(this%min_band, kpts%bkp(ikpt), jsp))
            emax = MAX(emax, results%eig(this%max_band, kpts%bkp(ikpt), jsp))
         END DO
      END DO

      !> An empty or degenerate range means the eigenvalues are not in results%eig at the
      !> point this runs, and the window would come out [0,0]: Wannier90 then reports
      !> "energy window contains fewer states than target WFs" at some k, or worse,
      !> disentangles an empty subspace. Refusing here turns a silent wrong window into
      !> a message that names the remedy.
      IF (.NOT. (emax > emin)) THEN
         !> Say what was scanned before giving up. An empty range means either a band pair
         !> that selects nothing or eigenvalues that are not here yet, and the two need
         !> opposite fixes, so the numbers go out rather than being left to be guessed.
         WRITE (oUnit, '(a)') 'wannierlib: the outer energy window could not be derived'
         WRITE (oUnit, '(a,2i8)')  '   bands scanned (min, max)  :', this%min_band, this%max_band
         WRITE (oUnit, '(a,i8)')   '   k-points on the full mesh :', kpts%nkptf
         WRITE (oUnit, '(a,2es16.6)') '   range over those bands   :', emin, emax
         !> The whole array, not just the slice above: if it holds real eigenvalues while the
         !> slice came out flat, the band range is at fault; if the array itself is flat or
         !> absent, the eigenvalues are not here yet. One line separates the two.
         IF (ALLOCATED(results%eig)) THEN
            WRITE (oUnit, '(a,3i8)')     '   shape of results%eig      :', SHAPE(results%eig)
            WRITE (oUnit, '(a,2es16.6)') '   min/max of the whole array:', &
               MINVAL(results%eig), MAXVAL(results%eig)
         ELSE
            WRITE (oUnit, '(a)')         '   results%eig is NOT allocated'
         END IF
         CALL juDFT_error( &
            'wannierlib: the outer energy window cannot be derived from the bands', &
            hint='state disWinMin and disWinMax explicitly in <disentanglement>; '// &
                 'the numbers behind this are in the out file', &
            calledby='wannierlib_default_windows')
      END IF

      IF (this%dis_win_min == 0.0) this%dis_win_min = emin - margin
      IF (this%dis_win_max == 0.0) this%dis_win_max = emax + margin
      !> The frozen window starts where the outer one does unless the input says
      !> otherwise, which is what the established recipes write by hand --
      !> and only for a frozen window that exists. Completing an absent one destroys the
      !> only record that it is absent: dis_froz_max keeps its 0.0 default, and 0.0
      !> Hartree is a legal energy, so on a band window that straddles it "everything
      !> below zero" then reads as a real frozen window. Measured on Ca2N, whose N 2s
      !> sits at -0.29 Htr: one Wannier function instead of five, rc=0, plausible spread.
      IF (this%dis_froz_min == 0.0 .AND. this%dis_froz_max /= 0.0) &
         this%dis_froz_min = this%dis_win_min
   END SUBROUTINE wannierlib_default_windows

   subroutine wannierlib_create_eig(this, results, kpts, jspin, eig)
      TYPE(t_wannierlib_wannierize), INTENT(IN) :: this
      TYPE(t_results), INTENT(IN) :: results
      TYPE(t_kpts), INTENT(IN) :: kpts
      INTEGER, INTENT(IN) :: jspin
      REAL, ALLOCATABLE, INTENT(OUT) :: eig(:, :)

      INTEGER :: nkpt
      allocate (eig(this%num_bands, kpts%nkptf))

      DO nkpt = 1, kpts%nkptf
         eig(:this%num_bands, nkpt) = results%eig(this%min_band:this%max_band, kpts%bkp(nkpt), jspin)
      END DO

   END SUBROUTINE wannierlib_create_eig

   !> num_wann from the frozen window instead of from the typed projections: the most
   !> states the window holds at any ONE k, over the whole mesh and every spin channel.
   !> What rises above the window is left to Wannier90's disentanglement, which is what it
   !> is for.
   !>
   !> The maximum and not the mean, because N_froz(k) VARIES over the mesh while num_wann
   !> cannot: on fcc Pt it runs from 5 to 7 with a mean of 6.09. And not below the maximum
   !> either -- fewer Wannier functions than frozen states at some k is a constraint with no
   !> solution, and Wannier90 answers that by hanging rather than by saying so.
   !>
   !> Over every spin channel together, because num_wann is one number for the whole run:
   !> collinearly the two channels are independent problems but they share the count, so the
   !> one that needs more sets it.
   !>
   !> Eigenvalues only, which is what makes this possible at all. It belongs here, beside
   !> the window derivation, because the count has to be settled before the manifold and the
   !> w90 options are built -- and the channel density matrix cannot be here, since it needs
   !> the eigenvectors of every k. Nor does it need to be: the window decides HOW MANY
   !> functions there are, rho decides WHICH channels they are built from, and those are two
   !> questions answered at two different points of the run.
   SUBROUTINE wannierlib_num_wann_from_window(this, results, kpts, input, l_spinors, irank)
      TYPE(t_wannierlib_wannierize), INTENT(INOUT) :: this
      TYPE(t_results), INTENT(IN) :: results
      TYPE(t_kpts),    INTENT(IN) :: kpts
      TYPE(t_input),   INTENT(IN) :: input
      LOGICAL,         INTENT(IN) :: l_spinors
      INTEGER,         INTENT(IN) :: irank

      INTEGER :: ikpt, jsp, nsp, ib, n_here, n_floor, n_least, k_at, jsp_at
      INTEGER :: n_win, n_roof, k_roof, jsp_roof
      REAL    :: e, n_mean

      !> No frozen window means no disentanglement, and then the BAND window is already the
      !> statement of how many functions there are: every band in it becomes one. So the
      !> floor is num_bands, and the shells of rho cannot move it -- they are capped by
      !> num_bands too. What rho still decides is WHICH channels the functions are built
      !> from, which is the other half of the question and the half that stays open.
      !>
      !> The shells are not asked, and l_num_wann_from_window stays .FALSE. so that they
      !> cannot revise it either -- that flag's contract is that only a count taken from
      !> the frozen window may be revised. Both alternatives were tried and both are
      !> wrong, which is why the count is simply stated here:
      !>
      !>   a floor of 0 lets the shells stop at the single heaviest shell: 5 on
      !>   WannFeBcc, which asks for 6, and 5 on WannFeAFMCol, which asks for 12. A floor
      !>   is what makes the ladder climb.
      !>
      !>   a floor of num_bands asks the ladder to land on num_bands exactly. It does
      !>   land there now that a shell too big for the room left is discarded instead of
      !>   taken -- WannFeBcc reads d(5), p(3) discarded, s(1), and stops on 6 -- but it
      !>   is still not asked for the count, because the band window already states it and
      !>   a derived count that merely agrees would hide which of the two decided.
      !>
      !> Comparing the two bounds to each other does NOT work: 0.0 Hartree is a legal
      !> energy, so an absent dis_froz_max above a negative dis_froz_min looks exactly
      !> like a window ending at zero. Neither bound filled in is the signal, which is
      !> the convention the type states for the outer window too.
      IF (this%dis_froz_max == 0.0 .AND. this%dis_froz_min == 0.0) THEN
         this%num_wann       = this%num_bands
         this%num_wann_floor = this%num_bands
         this%num_wann_roof  = this%num_bands
         IF (irank == 0) THEN
            WRITE (oUnit, '(/,a)')    '  wannierlib: no frozen window, so no disentanglement'
            WRITE (oUnit, '(a,i0,a)') '    the band window states the count : ', this%num_bands, &
                                      ' bands, so that many functions'
            WRITE (oUnit, '(a)')      '    the shells of rho are not asked, only which channels'
         END IF
         RETURN
      END IF

      nsp = MERGE(1, input%jspins, l_spinors)
      n_floor = 0
      n_roof  = HUGE(n_roof)
      n_least = HUGE(n_least)
      n_mean  = 0.0
      k_at    = 0
      jsp_at  = 0
      k_roof   = 0
      jsp_roof = 0
      DO jsp = 1, nsp
         DO ikpt = 1, kpts%nkptf
            n_here = 0
            n_win  = 0
            DO ib = this%min_band, this%max_band
               e = results%eig(ib, kpts%bkp(ikpt), jsp)
               IF (e >= this%dis_froz_min .AND. e <= this%dis_froz_max) n_here = n_here + 1
               IF (e >= this%dis_win_min .AND. e <= this%dis_win_max) n_win = n_win + 1
            END DO
            IF (n_win < n_roof) THEN
               n_roof   = n_win
               k_roof   = ikpt
               jsp_roof = jsp
            END IF
            n_mean  = n_mean + REAL(n_here)
            n_least = MIN(n_least, n_here)
            IF (n_here > n_floor) THEN
               n_floor = n_here
               k_at    = ikpt
               jsp_at  = jsp
            END IF
         END DO
      END DO
      n_mean = n_mean / REAL(MAX(nsp * kpts%nkptf, 1))

      IF (n_floor < 1) &
         CALL juDFT_error( &
            'wannierlib: the frozen window holds no states at any k', &
            hint='disFrozMin/disFrozMax are ABSOLUTE Hartree, not relative to E_F: a '// &
                 'window stated in eV from the Fermi level selects nothing', &
            calledby='wannierlib_num_wann_from_window')

      IF (n_floor > this%num_bands) &
         CALL juDFT_error( &
            'wannierlib: the frozen window holds more states than the band window', &
            hint='raise numBands, or lower disFrozMax: there cannot be more Wannier '// &
                 'functions than there are bands to build them from', &
            calledby='wannierlib_num_wann_from_window')

      !> The floor is a lower bound and the roof an upper one, and they are measured over
      !> the same loop but against different windows, so they can cross: a frozen window
      !> that is thick at one k and an outer window that is thin at another leave no count
      !> that satisfies both. Nothing further down notices. The shells cap themselves at
      !> the room the roof leaves, so they never reach the floor, and the count falls back
      !> to the floor anyway -- above the roof. That reaches Wannier90, which fails inside
      !> the disentanglement without naming either window. The two windows nest here, so
      !> w90's own input checks pass; only the counts cross, and only over the mesh. Said
      !> at the one place where both numbers and the k they come from are known.
      IF (n_floor > n_roof) THEN
         IF (irank == 0) THEN
            WRITE (oUnit, '(/,a)')            '  wannierlib: the two bounds cross'
            WRITE (oUnit, '(a,2f14.6)')       '    frozen window (Htr)      :', &
               this%dis_froz_min, this%dis_froz_max
            WRITE (oUnit, '(a,i0,a,i0,a,i0)') '    it holds, at its thickest k: ', n_floor, &
               ' states, at k ', k_at, ', spin channel ', jsp_at
            WRITE (oUnit, '(a,2f14.6)')       '    outer window (Htr)       :', &
               this%dis_win_min, this%dis_win_max
            WRITE (oUnit, '(a,i0,a,i0,a,i0)') '    it holds, at its thinnest k: ', n_roof, &
               ' states, at k ', k_roof, ', spin channel ', jsp_roof
            WRITE (oUnit, '(a)')              '    the first is a LOWER bound and the '// &
                                              'second an UPPER one: no count satisfies both'
         END IF
         CALL juDFT_error( &
            'wannierlib: the frozen window asks for more functions than the outer window holds', &
            hint='the two bounds cross over the mesh, so no num_wann can satisfy both: '// &
                 'lower disFrozMax, or widen disWinMin/disWinMax. The out file names the '// &
                 'two k points and how many states each window holds there', &
            calledby='wannierlib_num_wann_from_window')
      END IF

      this%num_wann = n_floor
      this%num_wann_floor         = n_floor
      this%num_wann_roof          = MIN(MAX(n_roof, 1), this%num_bands)
      this%l_num_wann_from_window = .TRUE.

      IF (irank == 0) THEN
         WRITE (oUnit, '(/,a)')          '  wannierlib: the floor of the frozen window'
         WRITE (oUnit, '(a,2f14.6)')     '    window (Htr, absolute)   :', this%dis_froz_min, &
                                                                          this%dis_froz_max
         WRITE (oUnit, '(a,i0,a,i0,a)')  '    states it holds          : ', n_least, ' to ', &
            n_floor, ' over the mesh'
         WRITE (oUnit, '(a,f8.3)')       '    mean over k and spin     :', n_mean
         WRITE (oUnit, '(a,i0,a,i0)')    '    the most are at k        : ', k_at, &
            ', spin channel ', jsp_at
         WRITE (oUnit, '(a,i0,a,i0,a)')  '    floor                    : ', n_floor, &
            ' of ', this%num_bands, ' bands'
         WRITE (oUnit, '(a,2f14.6)')     '    outer window (Htr)       :', this%dis_win_min, &
                                                                          this%dis_win_max
         WRITE (oUnit, '(a,i0,a)')       '    it holds, at its thinnest k: ', &
            this%num_wann_roof, ' states, and that is an UPPER bound'
         WRITE (oUnit, '(a)')            '    the floor is a LOWER BOUND, not the count: '// &
                                         'the shells of rho take it from here'
         WRITE (oUnit, '(a)')            '    what rises above the window is left to the '// &
                                         'disentanglement'
      END IF
   END SUBROUTINE wannierlib_num_wann_from_window

END MODULE m_wannierlib_band_window
