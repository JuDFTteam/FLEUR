!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_gf_cbs_decompose
   !Decomposition of the eigenstates of a transfer matrix into the states
   !going (or decaying) to the right and to the left, and the embedding
   !potential of a set of states. Used by the CBS mode and by the leads
   !computed on the fly.
   USE m_juDFT
   USE m_constants, ONLY: oUnit
   USE m_gf_types
   USE m_gf_math, ONLY: mat_inverse
   USE m_gf_energies, ONLY: gf_Z
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: gf_cbs_current, gf_cbs_select, gf_cbs_sigma
CONTAINS

   RECURSIVE SUBROUTINE gf_cbs_current(en, nk, gmpi, gfinp, ew, ev, curr, eps_non_bloch_in)
      !Current of every eigenstate (ev: psi in the first, dpsi/dz in the second
      !half). Evanescent states get a pseudo current whose sign gives the
      !direction of decay. Exactly half of the states must go to the right.
      INTEGER, INTENT(IN)        :: en, nk
      TYPE(t_gfmpi), INTENT(IN)  :: gmpi
      TYPE(t_embinp), INTENT(IN) :: gfinp
      !eigenvalues lambda of the transfer matrix
      COMPLEX, INTENT(IN)        :: ew(:)
      COMPLEX, INTENT(IN)        :: ev(:, :)
      REAL, INTENT(OUT)          :: curr(:)
      REAL, INTENT(IN), OPTIONAL :: eps_non_bloch_in

      INTEGER :: n, nv2
      REAL    :: eps_non_bloch
      INTEGER :: n_evanescent, n_decay, n_bloch, n_blochin

      nv2 = SIZE(ev, 1)/2
      IF (PRESENT(eps_non_bloch_in)) THEN
         eps_non_bloch = eps_non_bloch_in
      ELSE
         eps_non_bloch = gfinp%eps_non_bloch
      END IF
      DO n = 1, 2*nv2
         curr(n) = AIMAG(DOT_PRODUCT(ev(1:nv2, n), ev(nv2 + 1:2*nv2, n)))
      END DO

      !evanescent waves must not carry current; the sign of their pseudo
      !current gives the direction of decay
      n_decay = 0
      n_evanescent = 0
      n_blochin = 0
      DO n = 1, 2*nv2
         IF (ABS(ABS(ew(n)) - 1) > eps_non_bloch) THEN
            n_evanescent = n_evanescent + 1
            IF (ABS(ew(n)) > 1) n_decay = n_decay + 1
            IF ((ABS(curr(n)) > gfinp%eps_current .AND. AIMAG(gf_Z(en, 0)) < 1E-10) .AND. gmpi%pe0) THEN
               WRITE (oUnit, *) "WARNING! Evanescent with current detected!"
               WRITE (6, *) "|Lambda|=", ABS(ew(n))
               WRITE (6, *) "curr    =", curr(n)
            END IF
            IF (ABS(curr(n)) > EPSILON(1.0)) THEN
               curr(n) = -ABS(curr(n))*SIGN(1.0, ABS(ew(n)) - 1)
            ELSE
               curr(n) = -SIGN(TINY(1.0), ABS(ew(n)) - 1)
            END IF
         ELSE
            IF (curr(n) > 0) n_blochin = n_blochin + 1
         END IF
      END DO

      IF (COUNT(curr > 0) /= nv2) THEN
         !decomposition failed: retry with a smaller, then a larger threshold
         n_bloch = COUNT(ABS(ABS(ew(:2*nv2)) - 1) < eps_non_bloch)
         IF (eps_non_bloch < gfinp%eps_non_bloch .AND. eps_non_bloch > 5*EPSILON(1.0)) THEN
            WRITE (oUnit, *) "Decomposition of States failed,retry with smaller eps_non_bloch:", eps_non_bloch/2.0
            WRITE (oUnit, *) "Bloch states:", n_bloch, " 'in':", n_blochin
            WRITE (oUnit, *) "Evanescent:", n_evanescent, " decaying:", n_decay
            CALL gf_cbs_current(en, nk, gmpi, gfinp, ew, ev, curr, eps_non_bloch/2.0)
            RETURN
         END IF
         IF (eps_non_bloch < gfinp%eps_non_bloch*1000) THEN
            IF (eps_non_bloch <= 5*EPSILON(1.0)) eps_non_bloch = gfinp%eps_non_bloch
            WRITE (oUnit, *) "Decomposition of States failed,retry with larger eps_non_bloch:", eps_non_bloch*2.0
            WRITE (oUnit, *) "Bloch states:", n_bloch, " 'in':", n_blochin
            WRITE (oUnit, *) "Evanescent:", n_evanescent, " decaying:", n_decay
            CALL gf_cbs_current(en, nk, gmpi, gfinp, ew, ev, curr, eps_non_bloch*2.0)
            RETURN
         END IF
         IF (n_blochin*2 /= n_bloch) THEN
            WRITE (*, *) "CBS failed to decompose into in/out states"
            WRITE (*, *) "Bloch states:", n_bloch, " 'in':", n_blochin
         ELSE
            WRITE (*, *) "CBS failed to decompose into in/out states (evanescent)"
            WRITE (*, *) "evanescent:", n_evanescent, " decaying:", n_decay
         END IF
         WRITE (*, *) "nk   en   n   EW (Re+Im) Direction  Abs(ew)-1"
         DO n = 1, 2*nv2
            WRITE (*, "(3i5,10(e15.4,1x))") nk, en, n, ew(n), curr(n), SIGN(1.0, curr(n)), ABS(ew(n)) - 1
         END DO
         CALL juDFT_error("CBS_decomposition failed")
      END IF
   END SUBROUTINE gf_cbs_current

   FUNCTION gf_cbs_select(curr, dir) RESULT(indx)
      !indices of the states going in direction dir (+1 right, -1 left)
      REAL, INTENT(IN) :: curr(:)
      REAL, INTENT(IN) :: dir
      INTEGER          :: indx(SIZE(curr)/2)

      INTEGER :: n, in, nv2

      nv2 = SIZE(curr)/2
      in = 0
      DO n = 1, 2*nv2
         IF (curr(n)*dir > 0.0) THEN
            in = in + 1
            IF (in > nv2) THEN
               WRITE (*, *) "CBS: Too many states for EmbPot"
               RETURN
            END IF
            indx(in) = n
         END IF
      END DO
      IF (in /= nv2) CALL juDFT_error("CBS: Too few states for EmbPot")
   END FUNCTION gf_cbs_select

   FUNCTION gf_cbs_sigma(psi, delpsi, kappa_max, sign) RESULT(sigma)
      !embedding potential sign*1/2 dpsi psi^-1 of the selected states
      !(normal derivative convention: sign -1 on the left, +1 on the right)
      COMPLEX, INTENT(IN) :: psi(:, :), delpsi(:, :)
      REAL, INTENT(IN)    :: kappa_max
      REAL, INTENT(IN)    :: sign
      COMPLEX             :: sigma(SIZE(psi, 1), SIZE(psi, 2))

      IF (kappa_max < 1E19) CALL juDFT_error("Kappa_max not implemented", calledby="gf_cbs_sigma")
      sigma = mat_inverse(psi)
      sigma = sign*0.5*MATMUL(delpsi, sigma)
   END FUNCTION gf_cbs_sigma
END MODULE m_gf_cbs_decompose
