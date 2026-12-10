!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_forcea21
   USE m_forcea21lo
   USE m_forcea21U
   USE m_types_misc
   USE m_types_radfun
   USE m_types_tlmplm
   USE m_types_abc
   USE m_types_potden
   USE m_constants
   USE m_juDFT
   USE m_types_atoms
   USE m_types_cell
   USE m_types_input
   USE m_types_sym
   implicit none
   PRIVATE
   PUBLIC :: force_a21, force_a21_symmetrize
CONTAINS
   SUBROUTINE force_a21(input,atoms,sym ,cell,we,jsp,epar,ne,eig,rf,tlmplm,&
                        vtot,abc,aveccof,bveccof,cveccof,f_a21,results,itype)
      !--------------------------------------------------------------------------
      ! Pulay 2nd and 3rd term force contributions à la Rici et al.
      !
      ! Equation A17 and A20 combined, Phys. Rev. B 43, 6411
      !
      ! Note1: We do NOT include the i**l factors in the alm, blm coming from
      ! to_pulay anymore. Therefore, we can use matrix elements from file 28, 38
      ! DIRECTLY.
      !
      ! Note2: The present version only yields forces for the highest energy window
      ! (=valence states). If semicore forces are wanted as well the tmas and tmat
      ! files have to be saved, indexed and properly used here in force_a21.
      !
      ! 22/june/97: Probably found symmetrization error replacing S^-1 by S
      ! (IS instead of isinv)
      !
      ! With APW+lo the MT surface term of the kinetic energy (B4 of Madsen et al.)
      ! is part of tlmplm%h (radfun%hsurf), so A21 contains it.
      !--------------------------------------------------------------------------


      IMPLICIT NONE

      TYPE(t_input),        INTENT(IN)    :: input
      TYPE(t_atoms),        INTENT(IN)    :: atoms
      TYPE(t_sym),          INTENT(IN)    :: sym
       
      TYPE(t_cell),         INTENT(IN)    :: cell
      TYPE(t_radfun),       INTENT(IN)    :: rf !radial basis of itype
      TYPE(t_tlmplm),       INTENT(IN)    :: tlmplm
      TYPE(t_potden),       INTENT(IN)    :: vtot
      TYPE(t_abc),          INTENT(IN)    :: abc
      TYPE(t_results),      INTENT(INOUT) :: results
      INTEGER,              INTENT(IN)    :: itype

      INTEGER, INTENT(IN) :: jsp, ne

      REAL,    INTENT(IN)    :: we(ne), epar(0:atoms%lmaxd,atoms%ntype)
      REAL,    INTENT(IN)    :: eig(input%neig)
      COMPLEX, INTENT(IN)    :: aveccof(3,ne,0:atoms%lmaxd*(atoms%lmaxd+2),atoms%nat)
      COMPLEX, INTENT(IN)    :: bveccof(3,ne,0:atoms%lmaxd*(atoms%lmaxd+2),atoms%nat)
      COMPLEX, INTENT(IN)    :: cveccof(3,-atoms%llod:atoms%llod,ne,atoms%nlod,atoms%nat)
      COMPLEX, INTENT(INOUT) :: f_a21(3,atoms%ntype)

      REAL,    PARAMETER :: zero=0.0
      COMPLEX, PARAMETER :: czero=CMPLX(0.,0.)
      COMPLEX dtd, dtu, utd, utu
      INTEGER :: i, ie, l1, ll1, lm1, lm2, m1, n, natom
      INTEGER :: natrun, lmplmd, nlm, k, iat

      REAL, ALLOCATABLE :: a21(:,:)
      COMPLEX, ALLOCATABLE :: tmat(:,:), vmat(:,:), wmat(:,:), cmat(:,:)
      COMPLEX forc_a21(3)

      CALL timestart("force_a21")

      lmplmd = (atoms%lmaxd*(atoms%lmaxd+2)* (atoms%lmaxd*(atoms%lmaxd+2)+3))/2

      ALLOCATE(a21(3,atoms%nat))

      n = itype
         natom = atoms%firstAtom(n)
         IF (atoms%l_geo(n)) THEN
            DO natrun = natom,natom + atoms%neq(n) - 1
               a21(:,natrun) = zero
            END DO

            ! Non-spherical part, one ZGEMM per atom: W = V*T with V = [aveccof, bveccof]
            ! (rows: band ie of direction i) and T the conjugated u/udot blocks of tlmplm%h
            CALL timestart("force_a21 nonspherical")
            nlm = (atoms%lmax(n)+1)**2
            ALLOCATE (tmat(2*nlm,2*nlm), vmat(3*ne,2*nlm), wmat(3*ne,2*nlm), cmat(ne,2*nlm))
            DO lm1 = 0, nlm-1
               DO lm2 = 0, nlm-1
                  tmat(lm2+1,     lm1+1)     = CONJG(tlmplm%h(tlmplm%ind(1,lm2,n),tlmplm%ind(1,lm1,n),n,jsp,jsp)) ! utu
                  tmat(nlm+lm2+1, lm1+1)     = CONJG(tlmplm%h(tlmplm%ind(2,lm2,n),tlmplm%ind(1,lm1,n),n,jsp,jsp)) ! utd
                  tmat(lm2+1,     nlm+lm1+1) = CONJG(tlmplm%h(tlmplm%ind(1,lm2,n),tlmplm%ind(2,lm1,n),n,jsp,jsp)) ! dtu
                  tmat(nlm+lm2+1, nlm+lm1+1) = CONJG(tlmplm%h(tlmplm%ind(2,lm2,n),tlmplm%ind(2,lm1,n),n,jsp,jsp)) ! dtd
               END DO
            END DO
            DO natrun = natom,natom + atoms%neq(n) - 1
               iat = natrun - natom + 1
               DO lm1 = 0, nlm-1
                  DO i = 1, 3
                     vmat((i-1)*ne+1:i*ne, lm1+1)     = aveccof(i,:,lm1,natrun)
                     vmat((i-1)*ne+1:i*ne, nlm+lm1+1) = bveccof(i,:,lm1,natrun)
                  END DO
                  cmat(:, lm1+1)     = abc%cof(:ne,lm1,1,iat)
                  cmat(:, nlm+lm1+1) = abc%cof(:ne,lm1,2,iat)
               END DO
               CALL zgemm("N", "N", 3*ne, 2*nlm, 2*nlm, CMPLX(1.0,0.0), vmat, 3*ne, tmat, 2*nlm, &
                          CMPLX(0.0,0.0), wmat, 3*ne)
               DO i = 1, 3
                  DO k = 1, 2*nlm
                     DO ie = 1, ne
                        a21(i,natrun) = a21(i,natrun) + 2.0*AIMAG(CONJG(cmat(ie,k))*wmat((i-1)*ne+ie,k))*we(ie)/atoms%neq(n)
                     END DO
                  END DO
               END DO
            END DO
            DEALLOCATE (tmat, vmat, wmat, cmat)
            CALL timestop("force_a21 nonspherical")

            CALL timestart("force_a21 spherical")
            DO ie = 1,ne
               DO l1 = 0,atoms%lmax(n)
                  ll1 = l1* (l1+1)
                  DO m1 = -l1,l1
                     lm1 = ll1 + m1
                     ! Correct spherical part
                     utu = -eig(ie)
                     utd = 0.0
                     dtu = 0.0
                     dtd = utu*rf%integral(2,2,l1,jsp,jsp)
                     DO i = 1,3
                        DO natrun = natom,natom + atoms%neq(n) - 1
                           a21(i,natrun) = a21(i,natrun) + 2.0*AIMAG(&
                               CONJG(abc%cof(ie,lm1,1,natrun-natom+1))*utu*aveccof(i,ie,lm1,natrun)&
                              +CONJG(abc%cof(ie,lm1,1,natrun-natom+1))*utd*bveccof(i,ie,lm1,natrun)&
                              +CONJG(abc%cof(ie,lm1,2,natrun-natom+1))*dtu*aveccof(i,ie,lm1,natrun)&
                              +CONJG(abc%cof(ie,lm1,2,natrun-natom+1))*dtd*bveccof(i,ie,lm1,natrun)&
                              )*we(ie) /atoms%neq(n)
                        END DO
                     END DO
                  END DO ! m1
               END DO ! l1
            END DO ! ie

            CALL timestop("force_a21 spherical")

            ! Add the local orbital and U contribution to a21:

            CALL timestart("force_a21 lo")
            CALL force_a21_lo(atoms,jsp,n,we,eig,ne,abc,aveccof,bveccof,cveccof,tlmplm,rf,a21)
            CALL timestop("force_a21 lo")

            IF (atoms%n_u+atoms%n_hia>0) THEN
               CALL force_a21_U(atoms,n,jsp,we,ne,rf,vTot%mmpMat(:,:,:,jsp),abc,aveccof,bveccof,cveccof,a21)
            END IF

            CALL force_a21_symmetrize(atoms,sym,cell,n,a21,forc_a21)

            ! Add onto existing forces.

            ! NOTE: results%force is real and therefore only the real part of
            ! forc_a21 is added. In general, force must be real after the k-star
            ! summation. Now, we put the proper operations into real space.
            ! Problem: What happens if in real space there is no inversion anymore?
            ! But we have inversion in k-space due to time reversal symmetry:
            ! E(k)=E(-k)
            ! We argue that k-space inversion is automatically taken into account
            ! if force = (1/2)(forc_a21+conjg(forc_a21)), because time reversal
            ! symmetry means that conjg(PSI) is also a solution of Schrödinger eq.
            ! if PSI is one.

            DO i = 1, 3
               results%force(i,n,jsp) = results%force(i,n,jsp) + REAL(forc_a21(i))
               f_a21(i,n)     = f_a21(i,n)     + forc_a21(i)
            END DO

         END IF ! l_geo(n)
      
      ! The result is written in force_a8.

      CALL timestop("force_a21")

   END SUBROUTINE force_a21

   SUBROUTINE force_a21_symmetrize(atoms,sym,cell,n,a21,forc)
      !! Sum the per-atom A21-type vectors of type n (cartesian, frame of the
      !! representative atom) over the operations leaving the atom invariant.
      TYPE(t_atoms), INTENT(IN)  :: atoms
      TYPE(t_sym),   INTENT(IN)  :: sym
      TYPE(t_cell),  INTENT(IN)  :: cell
      INTEGER,       INTENT(IN)  :: n
      REAL,          INTENT(IN)  :: a21(:,:)
      COMPLEX,       INTENT(OUT) :: forc(3)

      REAL, PARAMETER :: zero=0.0
      INTEGER :: i, j, it, is, isinv, natom, natrun
      REAL    :: vec(3), vecsum(3), gvint(3), starsum(3)

      natom = atoms%firstAtom(n)
      forc(:) = CMPLX(0.0,0.0)
      DO natrun = natom,natom + atoms%neq(n) - 1
         !  to complete summation over stars of k now sum
         !  over all operations which leave (k+G)*R(natrun)*taual(natrun)
         !  invariant. We sum over ALL these operations and not only
         !  the ones needed for the actual star of k. Should be
         !  ok if we divide properly by the number of operations
         !  First, we find operation S where RS=T. T -like R- leaves
         !  the above scalar product invariant (if S=1 then R=T).
         !  R is the operation which generates position of equivalent atom
         !  out of position of representative
         !  S=R^(-1) T
         !  number of ops which leave (k+G)*op*taual invariant: invarind
         !  index of inverse operation of R: irinv
         !  index of operation T: invarop
         !  now, we calculate index of operation S: is
         !
         !  note, that vector in expression A17,A20 + A21 is a
         !  reciprocal lattice vector! other transformation rules
         !
         !  transform recip vector g-g' into internal coordinates

         vec(:) = a21(:,natrun)

         gvint=MATMUL(cell%bmat,vec)/tpi_const
         vecsum(:) = zero

         !-gb2002
         !            irinv = invtab(ngopr(natrun))
         !            DO it = 1,invarind(natrun)
         !               is = multab(irinv,invarop(natrun,it))
         !c  note, actually we need the inverse of S but -in principle
         !c  because {S} is a group and we sum over all S- S should also
         !c  work; to be lucid we take the inverse:
         !                isinv = invtab(is)
         !!               isinv = is
         ! Rotation is alreadt done in to_pulay, here we work only in the
         ! coordinate system of the representative atom (natom):

         DO it = 1,sym%invarind(natom)
            is =sym%invarop(natom,it)
            isinv = sym%invtab(is)
               !-gb 2002
               !  now we have the wanted index of operation with which we have
               !  to rotate gv. Note gv is given in cart. coordinates but
               !  mrot acts on internal ones
               DO i = 1,3
                  vec(i) = zero
                  DO j = 1,3
                     
                        vec(i) = vec(i) + sym%mrot(i,j,isinv)*gvint(j)
                     
               END DO
            END DO
            DO i = 1,3
               vecsum(i) = vecsum(i) + vec(i)
            END DO
         END DO ! end operator loop

         ! Transform from internal to cart. coordinates
         starsum=MATMUL(cell%amat,vecsum)
         DO i = 1,3
            forc(i) = forc(i) + starsum(i)/sym%invarind(natrun)
         END DO
      END DO ! natrun
   END SUBROUTINE force_a21_symmetrize
END MODULE m_forcea21
