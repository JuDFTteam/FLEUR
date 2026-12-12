!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions 
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_forcea8
   USE m_intgr, ONLY: intgr3
   USE m_constants
   USE m_gaunt, ONLY: gaunt1
   USE m_differentiate, ONLY: difcub
   USE m_juDFT
   USE m_types_atoms
   USE m_types_force
   USE m_types_input
   USE m_types_mpi
   USE m_types_misc
   USE m_types_sphhar
   USE m_types_sym
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: force_a8
CONTAINS
   SUBROUTINE force_a8(input,atoms,sym,sphhar,jsp,vr_in,rho,force,fmpi,results)
      !--------------------------------------------------------------------------
      ! Pulay 1st term force contribution à la Rici et al. 
      ! 
      ! Equation A8, Phys. Rev. B 43, 6411
      !--------------------------------------------------------------------------

      IMPLICIT NONE

      TYPE(t_input),   INTENT(IN)    :: input
      TYPE(t_atoms),   INTENT(IN)    :: atoms
      TYPE(t_sym),     INTENT(IN)    :: sym
      TYPE(t_sphhar),  INTENT(IN)    :: sphhar
      TYPE(t_force),   INTENT(IN)    :: force
      TYPE(t_mpi),     INTENT(IN)    :: fmpi
      TYPE(t_results), INTENT(INOUT) :: results

      INTEGER, INTENT(IN) :: jsp 

      REAL, INTENT(IN)    :: vr_in(atoms%jmtd,0:sphhar%nlhd,atoms%ntype)
      REAL, INTENT(IN)    :: rho(:,0:,:,:)!(atoms%jmtd,0:sphhar%nlhd,atoms%ntype,input%jspins)

      ! Local scalars
      COMPLEX, PARAMETER :: czero=CMPLX(0.0,0.0)
      COMPLEX aaa, bbb, ccc, ddd, eee, fff
      REAL    a8_1, a8_2, qval, rr, truerho, truev, xi, s34, s38
      INTEGER i, ir, j, l, l1, l2, lh, lh1, lh2, m1, m2, mem, mem1, mem2, n, nd, na, m

      ! Local arrays
      COMPLEX forc_a8(3), gv(3), f_sum(3), grd1(3,-1:1)
      REAL    rhoaux(atoms%jmtd), rhodif(atoms%jmtd)
      REAL, ALLOCATABLE :: vr(:,:,:), drho(:,:)
      COMPLEX, ALLOCATABLE :: forc_all(:,:)

      ! Statement functions
      REAL    alpha, beta, delta, epslon, gamma, phi 
      INTEGER krondel

      ! Kronecker delta for arguments >=0 AND <0
      krondel(i,j) = MIN(ABS(i)+1,ABS(j)+1)/MAX(ABS(i)+1,ABS(j)+1)* (1+SIGN(1,i)*SIGN(1,j))/2
      alpha(l,m) = (l+1)*0.5e0*SQRT(REAL((l-m)* (l-m-1))/ REAL((2*l-1)* (2*l+1)))
      beta(l,m) = l*0.5e0*SQRT(REAL((l+m+2)* (l+m+1))/ REAL((2*l+1)* (2*l+3)))
      GAMMA(l,m) = (l+1)*0.5e0*SQRT(REAL((l+m)* (l+m-1))/ REAL((2*l-1)* (2*l+1)))
      delta(l,m) = l*0.5e0*SQRT(REAL((l-m+2)* (l-m+1))/ REAL((2*l+1)* (2*l+3)))
      epslon(l,m) = (l+1)*SQRT(REAL((l-m)* (l+m))/ REAL((2*l-1)* (2*l+1)))
      phi(l,m) = l*SQRT(REAL((l-m+1)* (l+m+1))/REAL((2*l+1)* (2*l+3)))

      CALL timestart("force_a8")

      ! Nuclear potential (r*V = -Z) removed from the numerical part; its contribution is
      ! added below in integrated-by-parts form, with the same quadrature as the
      ! singular term of A3, so that both cancel at self-consistency
      vr = vr_in
      DO n = 1, atoms%ntype
         vr(:atoms%jri(n),0,n) = vr(:atoms%jri(n),0,n) + atoms%zatom(n)
      END DO

      ! Gradient components in terms of Ylms, as in force_a3
      s34 = SQRT(3.0/(4.0*pi_const))
      s38 = SQRT(3.0/(8.0*pi_const))
      grd1(1,0) = czero
      grd1(2,0) = czero
      grd1(3,0) = CMPLX(s34,0.0)
      grd1(1,-1) = CMPLX(s38,0.0)
      grd1(2,-1) = CMPLX(0.0,-s38)
      grd1(3,-1) = czero
      grd1(1,1) = CMPLX(-s38,0.0)
      grd1(2,1) = CMPLX(0.0,-s38)
      grd1(3,1) = czero

      WRITE  (oUnit,*)

      ! gaunt1 fills its tables on the first call: do that outside the threaded loop
      a8_1 = gaunt1(0,0,0,0,0,0,atoms%lmaxd)
      ALLOCATE(forc_all(3,atoms%ntype))
      forc_all = czero

      ! Types are independent; only pairs with |l1-l2|=1 contribute (gradient selection rule)
      !$OMP PARALLEL DO DEFAULT(shared) SCHEDULE(dynamic) &
      !$OMP PRIVATE(n,na,nd,i,ir,lh,lh1,lh2,l1,l2,mem,mem1,mem2,m1,m2,gv,forc_a8) &
      !$OMP PRIVATE(xi,rr,qval,a8_1,a8_2,truev,truerho,aaa,bbb,ccc,ddd,eee,fff,rhoaux,rhodif,drho)
      DO n = 1, atoms%ntype
         na = atoms%firstAtom(n)
         IF (atoms%l_geo(n)) THEN
            nd = sym%ntypsy(na)

            DO i = 1,3
               forc_a8(i) = czero
            END DO

            ! Radial derivative of the true density, per lattice harmonic
            ALLOCATE(drho(atoms%jmtd,0:sphhar%nlh(nd)))
            DO lh2 = 0, sphhar%nlh(nd)
               DO ir = 1, atoms%jri(n)
                  rhoaux(ir) = rho(ir,lh2,n,jsp)/ (atoms%rmsh(ir,n)**2)
               END DO
               drho(1,lh2) = difcub(atoms%rmsh(1,n),rhoaux(1),atoms%rmsh(1,n))
               DO ir = 2, atoms%jri(n) - 2
                  drho(ir,lh2) = difcub(atoms%rmsh(ir-1,n),rhoaux(ir-1),atoms%rmsh(ir,n))
               END DO
               drho(atoms%jri(n)-1,lh2) = difcub(atoms%rmsh(atoms%jri(n)-3,n), &
                                                 rhoaux(atoms%jri(n)-3),atoms%rmsh(atoms%jri(n)-1,n))
               drho(atoms%jri(n),lh2) = difcub(atoms%rmsh(atoms%jri(n)-3,n), &
                                               rhoaux(atoms%jri(n)-3),atoms%rmsh(atoms%jri(n),n))
            END DO

            ! TODO: There is no output for this. Do we want some?

            CALL intgr3(rho(:,0,n,jsp),atoms%rmsh(:,n),atoms%dx(n),atoms%jri(n),qval)

            ! Check if the l=0 density is correct.
            ! Note that in general also all l>0 components of the density have
            ! been multiplied by r**2 (see for example checkdop which constructs
            ! the true MT-density at rmt).
            ! The factor sqrt(4*pi) comes from Y_00*\int d\Omega = 1/sqrt(4*pi)*4*pi
8000        FORMAT (' FORCE_A8: valence charge=',1p,e16.8)

            ! PART I of FORCE_A8
            DO lh1 = 0, sphhar%nlh(nd)
               l1 = sphhar%llh(lh1,nd)
               DO lh2 = 0, sphhar%nlh(nd)
                  l2 = sphhar%llh(lh2,nd)
                  IF (ABS(l1-l2) /= 1) CYCLE

                  DO i = 1, 3
                     gv(i) = czero
                  END DO

                  ! Sum over all m for a particular lattice harmonic.
                  DO mem1 = 1, sphhar%nmem(lh1,nd)
                     m1 = sphhar%mlh(mem1,lh1,nd)
                     DO mem2 = 1, sphhar%nmem(lh2,nd)
                        m2 = sphhar%mlh(mem2,lh2,nd)
                        gv(1) = gv(1) + SQRT(2.e0*pi_const/3.e0) * &
                              sphhar%clnu(mem1,lh1,nd)*sphhar%clnu(mem2,lh2,nd)*&
                              (gaunt1(1,l1,l2,-1,m1,m2,atoms%lmaxd) - &
                               gaunt1(1,l1,l2,1,m1,m2,atoms%lmaxd))
                        gv(2) = gv(2) - ImagUnit*SQRT(2.e0*pi_const/3.e0) * &
                              sphhar%clnu(mem1,lh1,nd)*sphhar%clnu(mem2,lh2,nd)*&
                              (gaunt1(1,l1,l2,-1,m1,m2,atoms%lmaxd) + &
                               gaunt1(1,l1,l2,1,m1,m2,atoms%lmaxd))
                        gv(3) = gv(3) + SQRT(4.e0*pi_const/3.e0) * &
                              sphhar%clnu(mem1,lh1,nd)*sphhar%clnu(mem2,lh2,nd)*&
                              gaunt1(1,l1,l2,0,m1,m2,atoms%lmaxd)
                     END DO
                  END DO

                  ! d/dr of the true density (rho/r**2, precomputed above) times vr
                  ! NOTE: Here we should have: vr  = vtrue
                  DO ir = 1, atoms%jri(n)
                     xi = atoms%rmsh(ir,n)
                     rr = xi*xi
                     rhodif(ir) = drho(ir,lh2)*vr(ir,lh1,n)*rr
                  END DO

                  ! NOTE: vr(l=0) is EXPLICITELY multiplied by r/sqrt(4pi) to be
                  ! the TRUE r*V which is needed for the radial Schrödinger eq.
                  ! Here, we need the l=0 component, v_{l=0}(r) which will be
                  ! multiplied by Y_00 in the lm expansion; therefore we MUST
                  ! recorrect vr(l=0) by the inverse factor sqrt(4pi)/r. We do
                  ! the correction for the product array rhodif.
                  IF (lh1.EQ.0) THEN
                     DO ir = 1,atoms%jri(n)
                        rhodif(ir) = rhodif(ir)/atoms%rmsh(ir,n)*sfp_const
                     END DO
                  END IF

                  CALL intgr3(rhodif,atoms%rmsh(1,n),atoms%dx(n),atoms%jri(n),a8_1)

                  DO i = 1,3
                     forc_a8(i) = forc_a8(i) + a8_1*gv(i)
                  END DO

               END DO !lh2 (0:sphhar%nlh(nd))
            END DO ! lh1 (0:sphhar%nlh(nd))

            ! PART II of FORCE_A8
            DO lh1 = 0, sphhar%nlh(nd)
               l1 = sphhar%llh(lh1,nd)
               DO lh2 = 0, sphhar%nlh(nd)
                  l2 = sphhar%llh(lh2,nd)
                  IF (ABS(l1-l2) /= 1) CYCLE
                  DO ir = 1, atoms%jri(n)
                     truev = vr(ir,lh1,n)
                     truerho = rho(ir,lh2,n,jsp)/ (atoms%rmsh(ir,n)**2)
                     rhoaux(ir) = truev*truerho*atoms%rmsh(ir,n)
                  END DO

                  IF (lh1.EQ.0) THEN
                     DO ir = 1,atoms%jri(n)
                        rhoaux(ir) = rhoaux(ir)/atoms%rmsh(ir,n)*sfp_const
                     END DO
                  END IF

                  CALL intgr3(rhoaux,atoms%rmsh(1,n),atoms%dx(n),atoms%jri(n),a8_2)

                  DO i = 1, 3
                     gv(i) = (0.0,0.0)
                  END DO

                  ! Sum over all m for a particular lattice harmonic.
                  DO mem1 = 1, sphhar%nmem(lh1,nd)
                     m1 = sphhar%mlh(mem1,lh1,nd)
                     DO mem2 = 1, sphhar%nmem(lh2,nd)
                        m2 = sphhar%mlh(mem2,lh2,nd)

                        ! NOTE: delta(-m,m')(-1)^m was applied because we have the integrand
                        ! Y nabla Y instead of Y* nabla Y.
                        ! We also know that  Y*(lm) = (-1)^m Y(l,-m)
                        !                and  Y(lm) = (-1)^m Y*(l,-m).
                        ! Therefore  (-1)^m delta(-m,m') appears.

                        aaa = alpha(l2,m2)*sphhar%clnu(mem1,lh1,nd) * &
                                           sphhar%clnu(mem2,lh2,nd) * &
                                           (-1)**m1*krondel(l1,l2-1)* &
                                                    krondel(-m1,m2+1)
                        bbb = beta(l2,m2)*sphhar%clnu(mem1,lh1,nd) *  &
                                          sphhar%clnu(mem2,lh2,nd) *  &
                                          (-1)**m1*krondel(l1,l2+1)*  &
                                                   krondel(-m1,m2+1)
                        ccc = GAMMA(l2,m2)*sphhar%clnu(mem1,lh1,nd) * &
                                           sphhar%clnu(mem2,lh2,nd) * &
                                           (-1)**m1*krondel(l1,l2-1)* &
                                                    krondel(-m1,m2-1)
                        ddd = delta(l2,m2)*sphhar%clnu(mem1,lh1,nd) * &
                                           sphhar%clnu(mem2,lh2,nd) * &
                                           (-1)**m1*krondel(l1,l2+1)* &
                                                    krondel(-m1,m2-1)
                        eee = epslon(l2,m2)*sphhar%clnu(mem1,lh1,nd)* &
                                            sphhar%clnu(mem2,lh2,nd)* &
                                            (-1)**m1*krondel(l1,l2-1)*&
                                                     krondel(-m1,m2)
                        fff = phi(l2,m2)*sphhar%clnu(mem1,lh1,nd) *   &
                                         sphhar%clnu(mem2,lh2,nd) *   &
                                         (-1)**m1*krondel(l1,l2+1)*   &
                                                  krondel(-m1,m2)

                        gv(1) = gv(1) + aaa + bbb - ccc - ddd
                        gv(2) = gv(2) - ImagUnit* (aaa+bbb+ccc+ddd)
                        gv(3) = gv(3) + eee - fff
                     END DO
                  END DO

                  DO i = 1, 3
                     forc_a8(i) = forc_a8(i) + a8_2*gv(i)
                  END DO

               END DO ! lh2 (0:sphhar%nlh(nd))
            END DO ! lh1 (0:sphhar%nlh(nd))

            ! Nuclear part: -(4pi/3) Z [int rho1 dr + R rho1(R)]
            DO lh = 1, sphhar%nlh(nd)
               IF (sphhar%llh(lh,nd).GT.1) EXIT
               gv(:) = czero
               DO mem = 1, sphhar%nmem(lh,nd)
                  gv(:) = gv(:) + sphhar%clnu(mem,lh,nd)*grd1(:,sphhar%mlh(mem,lh,nd))
               END DO
               DO ir = 1, atoms%jri(n)
                  rhoaux(ir) = rho(ir,lh,n,jsp)/atoms%rmsh(ir,n)**2
               END DO
               CALL intgr3(rhoaux,atoms%rmsh(1,n),atoms%dx(n),atoms%jri(n),a8_1)
               forc_a8(:) = forc_a8(:) - 4.0*pi_const/3.0*atoms%zatom(n)* &
                                         (a8_1 + rho(atoms%jri(n),lh,n,jsp)/atoms%rmt(n))*gv(:)
            END DO

            forc_all(:,n) = forc_a8(:)
            DEALLOCATE(drho)
         END IF
      END DO
      !$OMP END PARALLEL DO

      ! Add onto existing forces and write out the result, in type order.
      DO n = 1, atoms%ntype
         IF (atoms%l_geo(n)) THEN
            DO i = 1, 3
               results%force(i,n,jsp) = results%force(i,n,jsp) + REAL(forc_all(i,n))
            END DO
            WRITE (oUnit,FMT=8010) n
            WRITE (oUnit,FMT=8020) (forc_all(i,n),i=1,3)
8010        FORMAT (' FORCES: EQUATION A8 FOR ATOM TYPE',i4)
8020        FORMAT (' FX_A8=',2f10.6,' FY_A8=',2f10.6,' FZ_A8=',2f10.6)
         END IF
      END DO
      DEALLOCATE(forc_all)

      ! Write out the result of a12 (LAPW) or b8 (APW+lo)
      ! here as well.

      IF (.NOT.input%l_useapw) THEN

         WRITE  (oUnit,*)
        
         IF (fmpi%isize.EQ.1) THEN
            DO n=1, atoms%ntype
               IF (atoms%l_geo(n)) THEN
                  WRITE  (oUnit,FMT=8030) n
                  WRITE  (oUnit,FMT=8040) (force%f_a12(i,n),i=1,3)
               END IF
8030           FORMAT (' FORCES: EQUATION A12 FOR ATOM TYPE',i4)
8040           FORMAT (' FX_A12=',2f10.6,' FY_A12=',2f10.6,' FZ_A12=',2f10.6)
            END DO
         ELSE
            WRITE (oUnit,*) "If this was a serial calculation, the A12 force component would be written out here. In parallel it holds no meaning."
         END IF
      ELSE

         WRITE  (oUnit,*)

         DO n=1,atoms%ntype
            IF (atoms%l_geo(n)) THEN
               WRITE  (oUnit,FMT=8090) n
               WRITE  (oUnit,FMT=8100) (force%f_b8(i,n),i=1,3)
            END IF
8090        FORMAT (' FORCES: EQUATION B8 FOR ATOM TYPE',i4)
8100        FORMAT (' FX_B8=',2f10.6,' FY_B8=',2f10.6,' FZ_B8=',2f10.6)
         END DO
      END IF

      WRITE  (oUnit,*)

      IF (fmpi%isize.EQ.1) THEN
         DO n=1,atoms%ntype
            IF (atoms%l_geo(n)) THEN
               WRITE  (oUnit,FMT=8050) n
               WRITE  (oUnit,FMT=8060) (force%f_a21(i,n),i=1,3)
            END IF
8050        FORMAT (' FORCES: EQUATION A21 FOR ATOM TYPE',i4)
8060        FORMAT (' FX_A21=',2f10.6,' FY_A21=',2f10.6,' FZ_A21=',2f10.6)
         END DO
         IF (ANY(ABS(force%f_a21_soc)>0.0)) THEN
            DO n=1,atoms%ntype
               IF (atoms%l_geo(n)) THEN
                  WRITE  (oUnit,FMT=8070) n
                  WRITE  (oUnit,FMT=8080) (force%f_a21_soc(i,n),i=1,3)
               END IF
8070           FORMAT (' FORCES: EQUATION A21 (SOC) FOR ATOM TYPE',i4)
8080           FORMAT (' FX_A21SOC=',2f10.6,' FY_A21SOC=',2f10.6,' FZ_A21SOC=',2f10.6)
            END DO
         END IF
      ELSE
         WRITE (oUnit,*) "If this was a serial calculation, the A21 force component would be written out here. In parallel it holds no meaning."
      END IF


      CALL timestop("force_a8")

   END SUBROUTINE force_a8
END MODULE m_forcea8
