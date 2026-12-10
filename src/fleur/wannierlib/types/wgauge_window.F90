!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------

!> The one place that puts the Wannier gauge back on the band index.
!>
!> Wannier90's disentanglement works on the states it keeps at each k and PACKS them: the
!> rows of u_opt run over those states in increasing band order, rows past their count are
!> zeroed (disentangle.F90:287), and the overlaps it was handed are packed to match in
!> place (internal_slim_m, disentangle.F90:206). Nothing in the returned gauge itself says
!> that happened.
!>
!> Everything on the FLEUR side indexes by band: the Bloch overlaps, the matrix elements,
!> the eigenvalues. Contracting a packed u_opt against any of them pairs row 1 with the
!> lowest SELECTED band when it means the lowest band KEPT, so the two differ by however
!> many bands were dropped below -- and agree exactly when none were, which is what the
!> default window does. The result is a defect that stays hidden through every ordinary
!> run and appears the first time someone narrows the window by hand.
!>
!> Which bands were kept is READ here, not inferred. Wannier90 records them in
!> dis_manifold%lwindow over the full band range ("Relative to the total num_bands",
!> disentangle.F90:1449), and fills it over all k on every rank. Re-deriving it by asking
!> which eigenvalues fall inside the outer window agrees only where the kept set is an
!> energy interval, and it is not always one: a projectability disentanglement
!> (disFrozProj) keeps states by how well the trial orbitals span them and so drops states
!> in the MIDDLE of the window, which the same source says in as many words -- "allows me
!> to exclude states in the middle of the outer window" (disentangle.F90:1421). Reading
!> the record also removes the one hazard a derivation can never rule out: a band sitting
!> exactly on the window edge that the two sides round opposite ways.
!>
!> So the gauge is unpacked once, here, as soon as it comes back from the library and
!> before anything reads it. From that point on u_opt(b, :, k) means band b of the
!> selected set, with zero rows for the bands that were dropped, and every consumer --
!> the operators, the interpolation, the overlap cross-check, the electron-phonon
!> interpolation that reads results%U_dis -- is correct without knowing any of this.
MODULE m_wgauge_window
   USE m_juDFT
   USE m_constants, ONLY: oUnit
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: wgauge_unpack_gauge

CONTAINS

   !> lwindow runs over the SELECTED bands, the same slice that was handed to the library,
   !> so a row of lwindow and a row of u_opt are the same band before the packing and have
   !> to be made so again after it.
   SUBROUTINE wgauge_unpack_gauge(u_opt, lwindow, irank)
      COMPLEX, INTENT(INOUT) :: u_opt(:, :, :)   !< (nb,nw,nk) packed in, by band out
      LOGICAL, INTENT(IN)    :: lwindow(:, :)    !< (nb,nk) which bands the library kept
      INTEGER, INTENT(IN)    :: irank            !< only rank 0 reports

      INTEGER :: nb, nw, nk, k, b, p, nin, ncut, ndrop, kworst

      nb = SIZE(u_opt, 1); nw = SIZE(u_opt, 2); nk = SIZE(u_opt, 3)

      !> Without disentanglement there is no window and no packing: u_opt is the
      !> projection itself, already one row per band. The library never ran, so it wrote
      !> no record either, and this returns before reading one rather than reading an
      !> empty one as "every band dropped".
      IF (nb <= nw .OR. nk == 0) RETURN

      !> Said before anything moves. The record comes from the library and the gauge from
      !> the caller's own buffer, so nothing but this makes them the same calculation --
      !> and a mismatch would show up not as an error but as rows shifted in silence.
      IF (SIZE(lwindow, 1) /= nb .OR. SIZE(lwindow, 2) /= nk) &
         CALL juDFT_error("wannierlib: the record of which bands were kept does not match "// &
                          "the gauge it has to unpack", hint='lwindow is (num_bands, '// &
                          'num_kpts) and must come from the disentanglement that built '// &
                          'this gauge', calledby="wgauge_unpack_gauge")

      ncut = 0; ndrop = 0; kworst = 0
      DO k = 1, nk
         nin = COUNT(lwindow(:, k))
         IF (nin < nb) THEN
            ncut = ncut + 1
            IF (nb - nin > ndrop) THEN
               ndrop = nb - nin
               kworst = k
            END IF
         END IF

         !> Fewer states kept than there are Wannier functions is not something that could
         !> have produced the gauge in hand, so reaching here means the record and the
         !> gauge are not from the same disentanglement.
         IF (nin < nw) &
            CALL juDFT_error("wannierlib: fewer bands were kept than there are Wannier "// &
                             "functions", hint='the record of the kept bands and the gauge '// &
                             'read here are not from the same disentanglement', &
                             calledby="wgauge_unpack_gauge")

         IF (nin == nb) CYCLE   ! nothing was dropped: the packing is the identity

         !> THE PREMISE, MEASURED RATHER THAN ASSUMED. Wannier90 zeroes the rows past the
         !> state count it packed into, so those rows are where its count ends. If the
         !> record counted a different number there would be something non-zero here, and
         !> the rows below would be moved to the wrong bands in silence.
         IF (ANY(u_opt(nin + 1:, :, k) /= CMPLX(0.0, 0.0))) &
            CALL juDFT_error("wannierlib: the gauge does not end where the record of the "// &
                             "kept bands says it should", hint='Wannier90 packed a different '// &
                             'number of states into u_opt than lwindow counts here', &
                             calledby="wgauge_unpack_gauge")

         !> Downwards, so a row is read before it is written: counting up, the j-th kept
         !> band sits at band j or higher, so the packed row a band is read from is never
         !> above the band itself and is only reached later in this direction. That holds
         !> however the kept set is scattered through the window, not only when it is one
         !> interval -- which is what makes this the same code for both routes.
         p = nin
         DO b = nb, 1, -1
            IF (lwindow(b, k)) THEN
               u_opt(b, :, k) = u_opt(p, :, k)
               p = p - 1
            END IF
         END DO
         DO b = 1, nb
            IF (.NOT. lwindow(b, k)) u_opt(b, :, k) = CMPLX(0.0, 0.0)
         END DO
      END DO

      !> Said out loud because the alternative is a transformation nobody can see. When the
      !> window keeps everything this routine is the identity, and a run in which it is the
      !> identity looks exactly like a run in which the mapping was applied and was right --
      !> so a green test proves nothing about the mapping unless some case reports a drop.
      !> This line is how that case is found.
      IF (irank == 0) THEN
         IF (ncut == 0) THEN
            WRITE (oUnit, '(a,i0,a)') '  wannierlib: the outer window kept all ', nb, &
               ' bands at every k, so the gauge already ran one row per band'
         ELSE
            WRITE (oUnit, '(5(a,i0),a)') '  wannierlib: the outer window dropped bands at ', &
               ncut, ' of ', nk, ' k points, at most ', ndrop, ' of ', nb, ' at k ', kworst, &
               ' -- the gauge was unpacked back onto the band index'
         END IF
      END IF
   END SUBROUTINE wgauge_unpack_gauge

END MODULE m_wgauge_window
