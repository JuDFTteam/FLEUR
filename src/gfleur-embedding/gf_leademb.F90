!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_gf_leademb
   !Embedding potentials of the leads computed on the fly: the outer layer of
   !the stack (layer 1 for the left, layer nl for the right lead) is one period
   !of the lead. The eigenstates of its transfer matrix (the complex band
   !structure) give the embedding potential at its outer plane.
   USE m_juDFT
   USE m_gf_types
   USE m_gf_math, ONLY: eigenvalues
   USE m_gf_iotmat, ONLY: gf_READ_tmat2
   USE m_gf_io2dmat, ONLY: gf_write2dmat, gf_io2dmat_memorysync, IO2D_EMB
   USE m_gf_cbs_decompose, ONLY: gf_cbs_current, gf_cbs_select, gf_cbs_sigma
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: gf_lead_embpots, gf_lead_sigma
CONTAINS

   SUBROUTINE gf_lead_embpots(embinp, layers, gmpi, nk, jspin, lapw_gf, cell)
      !Embedding potentials of the leads on the fly for the energies of this
      !PE at k-point nk; stored as region 1 side 1 and region nl side 2.
      !The T-matrices of the lead layers must have been computed.
      TYPE(t_embinp), INTENT(IN)  :: embinp
      TYPE(t_layers), INTENT(IN)  :: layers
      TYPE(t_gfmpi), INTENT(IN)   :: gmpi
      INTEGER, INTENT(IN)         :: nk, jspin
      TYPE(t_lapw_gf), INTENT(IN) :: lapw_gf
      TYPE(t_cell), INTENT(IN)    :: cell

      INTEGER :: en, en_loop, side, layer
      COMPLEX, ALLOCATABLE :: tl(:, :), sigma(:, :)

      ALLOCATE (tl(2*lapw_gf%nv2_tot, 2*lapw_gf%nv2_tot), sigma(lapw_gf%nv2_tot, lapw_gf%nv2_tot))
      DO en_loop = 1, gmpi%ke_ENperPE
         en = gmpi%ke_energies(en_loop)
         DO side = 1, 2
            IF (embinp%lead(side) /= GF_LEAD_BULK) CYCLE
            layer = MERGE(1, layers%num_layers, side == 1)
            CALL gf_READ_tmat2(layer, en, nk, jspin, lapw_gf, tl, raw=.TRUE.)
            CALL gf_lead_sigma(side, tl, embinp%lead_shift(:, side), en, nk, jspin, gmpi, &
                               lapw_gf, embinp, cell, sigma)
            CALL gf_write2dmat(IO2D_EMB, layer, side, en, nk, jspin, lapw_gf, sigma)
         END DO
      END DO
      CALL gf_io2dmat_memorysync()
   END SUBROUTINE gf_lead_embpots

   SUBROUTINE gf_lead_sigma(side, tl, dp, en, nk, jspin, gmpi, lapw_gf, embinp, cell, sigma)
      !Embedding potential of a lead at the outer plane of its period.
      !tl maps (psi, dpsi/dz) from the lower to the upper plane of the period;
      !dp is the in-plane shift (fractional) of the lattice translation from
      !one period to the next. Side 1: the lead continues below the lower
      !plane, side 2: above the upper plane.
      INTEGER, INTENT(IN)         :: side
      COMPLEX, INTENT(IN)         :: tl(:, :)
      REAL, INTENT(IN)            :: dp(2)
      INTEGER, INTENT(IN)         :: en, nk, jspin
      TYPE(t_gfmpi), INTENT(IN)   :: gmpi
      TYPE(t_lapw_gf), INTENT(IN) :: lapw_gf
      TYPE(t_embinp), INTENT(IN)  :: embinp
      TYPE(t_cell), INTENT(IN)    :: cell
      COMPLEX, INTENT(OUT)        :: sigma(:, :)

      INTEGER :: n, n2, nh
      INTEGER, ALLOCATABLE :: indx(:)
      REAL    :: dpr(3), kgr(3)
      COMPLEX, ALLOCATABLE :: p(:), t(:, :), ev(:, :), ew(:)
      REAL, ALLOCATABLE    :: curr(:)

      n2 = lapw_gf%nv2_tot
      IF (SIZE(tl, 1) /= 2*n2 .OR. SIZE(tl, 2) /= 2*n2) CALL juDFT_error("BUG: wrong size of the T-matrix", &
                                                                       calledby="gf_lead_sigma")
      !phases of the 2D plane waves for the shift dp (noco: both spin blocks)
      ALLOCATE (p(n2))
      nh = n2
      IF (lapw_gf%nv2(1) /= n2) nh = n2/2
      dpr = MATMUL(cell%amat, [dp(1), dp(2), 0.0])
      DO n = 1, nh
         kgr = MATMUL([REAL(lapw_gf%k1p(n, jspin)), REAL(lapw_gf%k2p(n, jspin)), 0.0], cell%bmat)
         p(n) = EXP(CMPLX(0.0, DOT_PRODUCT(kgr, dpr)))
      END DO
      IF (nh /= n2) p(nh + 1:) = p(:nh)

      ALLOCATE (t(2*n2, 2*n2), ev(2*n2, 2*n2), ew(2*n2), curr(2*n2), indx(n2))
      DO n = 1, n2
         t(n, :) = p(n)*tl(n, :)
         t(n + n2, :) = p(n)*tl(n + n2, :)
      END DO
      CALL eigenvalues(t, ew, ev)
      CALL gf_cbs_current(en, nk, gmpi, embinp, ew, ev, curr)
      IF (side == 1) THEN
         !states going or decaying to the left at the lower plane
         indx = gf_cbs_select(curr, -1.0)
         sigma = gf_cbs_sigma(ev(1:n2, indx), ev(n2 + 1:, indx), embinp%kappa_max, -1.0)
      ELSE
         !states going or decaying to the right, at the upper plane
         ev = MATMUL(tl, ev)
         indx = gf_cbs_select(curr, 1.0)
         sigma = gf_cbs_sigma(ev(1:n2, indx), ev(n2 + 1:, indx), embinp%kappa_max, 1.0)
      END IF
   END SUBROUTINE gf_lead_sigma
END MODULE m_gf_leademb
