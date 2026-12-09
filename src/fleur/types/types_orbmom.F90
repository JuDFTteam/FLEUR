!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------

MODULE m_types_orbmom
   USE m_types_radfun
   USE m_types_atoms
   USE m_types_abc
   USE m_intgr, ONLY: intgr3
   IMPLICIT NONE

   PRIVATE

   
   TYPE, PUBLIC :: t_orbmom
   !! Type representing orbital momentum coefficients.
   !! This type contains allocatable arrays for the orbital momentum components
   !! \(L_z\), \(L_+\), and \(L_-\), which are used in calculations involving
   !! radial functions and angular momentum quantum numbers.
      !> Coefficients for \(L_z\) (radfun, radfun, l, m).
      REAL, ALLOCATABLE :: lz(:, :, :, :)
      !> Coefficients for \(L_+\) (radfun, radfun, l, m).
      COMPLEX, ALLOCATABLE :: lp(:, :, :, :)
      !> Coefficients for \(L_-\) (radfun, radfun, l, m).
      COMPLEX, ALLOCATABLE :: lm(:, :, :, :)

   CONTAINS
      !> Initialize the orbital momentum coefficients.
      PROCEDURE, PASS :: init
      !> Calculate the orbital momentum contributions.
      PROCEDURE, PASS :: calc_orbmom
      !> Compute orbital hyperfine contribution from current k-point accumulation.
      PROCEDURE, PASS :: calc_hff_orbital
   END TYPE t_orbmom

CONTAINS

SUBROUTINE init(thisOrb, radfun, lmax)
   !! Initialize the orbital momentum coefficients.
   !! Allocates and initializes the arrays for \(L_z\), \(L_+\), and \(L_-\)
   !! based on the maximum radial function size and angular momentum quantum number.
      IMPLICIT NONE

      !> The orbital momentum object to initialize.
      CLASS(t_orbmom), INTENT(INOUT) :: thisOrb
      !> Radial function information.
      TYPE(t_radfun), INTENT(IN) :: radfun
      !> Maximum angular momentum quantum number.
      INTEGER, INTENT(IN) :: lmax

      INTEGER :: dim1

      IF (ALLOCATED(thisOrb%lz)) DEALLOCATE(thisOrb%lz)
      IF (ALLOCATED(thisOrb%lp)) DEALLOCATE(thisOrb%lp)
      IF (ALLOCATED(thisOrb%lm)) DEALLOCATE(thisOrb%lm)

      dim1 = maxval(radfun%n_r)
      ALLOCATE(thisOrb%lz(dim1, dim1, 0:lmax, -lmax:lmax))
      ALLOCATE(thisOrb%lp(dim1, dim1, 0:lmax, -lmax:lmax))
      ALLOCATE(thisOrb%lm(dim1, dim1, 0:lmax, -lmax:lmax))
      thisOrb%lz = 0.0
      thisOrb%lp = 0.0
      thisOrb%lm = 0.0
   END SUBROUTINE init

   SUBROUTINE calc_orbmom(orb, abc, atoms, radfun, we, itype, jsp, clmom)
      !! Calculate the orbital momentum contributions.
      !! Computes the orbital momentum coefficients \(L_z\), \(L_+\), and \(L_-\)
      !! for a given atom type and spin channel. The results are accumulated into
      !! the provided `clmom` array.
      IMPLICIT NONE

      !> The orbital momentum object to calculate.
      CLASS(t_orbmom), INTENT(INOUT) :: orb
      !> Matching coefficients.
      TYPE(t_abc), INTENT(IN) :: abc
      !> Atomic structure information.
      TYPE(t_atoms), INTENT(IN) :: atoms
      !> Radial function information.
      TYPE(t_radfun), INTENT(IN) :: radfun
      !> Weights for occupied bands.
      REAL, INTENT(IN) :: we(:)
      !> Accumulated orbital momentum components (x, y, z).
      REAL, INTENT(INOUT) :: clmom(3)

      !> Atom type index.
      INTEGER, INTENT(IN) :: itype
      !> Spin channel index.
      INTEGER, INTENT(IN) :: jsp

      INTEGER :: natom, l, m, lm, i, j, jj
      REAL :: orbz, qmtlz(0:atoms%lmax(itype)), qmtlx(0:atoms%lmax(itype)), qmtly(0:atoms%lmax(itype))
      COMPLEX :: orbp, orbm

      CALL orb%init(radfun, atoms%lmax(itype))

      DO natom = 1, atoms%neq(itype)
         DO l = 0, atoms%lmax(itype)
            !     -----> sum over m
            DO m = -l, l
               lm = l*(l + 1) + m
                  !loop over radial functions
                  DO j = 1, radfun%n_r(l)
                     DO jj = 1, radfun%n_r(l)

                        ! coeff. for lz ->
                        orb%lz(j, jj, l, m) = orb%lz(j, jj, l, m) + sum(& ! sum over occupied bands
                                              we(:)*abc%cof(:, lm, j, natom)*CONJG(abc%cof(:, lm, jj, natom)))
                        ! coeff. for l+ <M'|l+|M>  
                        IF (m < l) THEN
                           orb%lp(j, jj, l, m) = orb%lp(j, jj, l, m) +sum( & ! sum over occupied bands
                                                 we(:)*abc%cof(:, lm, j, natom)*CONJG(abc%cof(:, lm + 1, jj, natom)))
                        ELSE
                           orb%lp(j, jj, l, m) = 0.0
                        END IF
                        ! coeff. for l- <M'|l-|M> 
                        IF (m > -l) THEN
                           orb%lm(j, jj, l, m) = orb%lm(j, jj, l, m) + sum(& ! sum over occupied bands
                                                 we(:)*abc%cof(:, lm, j, natom)*CONJG(abc%cof(:, lm - 1, jj, natom)))
                        ELSE
                           orb%lm(j, jj, l, m) = 0.0
                        END IF
                     end do
                  end do
               
            END DO
         END DO
      end do

      
      DO l = 0,atoms%lmax(itype)
         !--->    lm-decomposed density for each atom type
         orbz=0;orbp=0.0;orbm=0.0
         DO m = -l,l
            DO j=1,radfun%n_r(l)
               DO jj=1,radfun%n_r(l)
                  !lz
                  orbz = orbz+ m * orb%lz(j,jj,l,m) *radfun%integral(j,jj,l,jsp,jsp)
                  ! lx,ly
                  orbp = orbp+SQRT(REAL((l-m)*(l+m+1))) * ( orb%lp(j,jj,l,m) *radfun%integral(j,jj,l,jsp,jsp))
                  orbm = orbm+SQRT(REAL((l+m)*(l-m+1))) * ( orb%lm(j,jj,l,m) *radfun%integral(j,jj,l,jsp,jsp))
               enddo
            ENDDO
         enddo
         qmtlz(l) = orbz/ atoms%neq(itype)
         qmtlx(l) = 0.5*( REAL(orbp)+ REAL(orbm))/ atoms%neq(itype)
         qmtly(l) = 0.5*(AIMAG(orbp)-AIMAG(orbm))/ atoms%neq(itype)
      ENDDO
      clmom(1) = clmom(1)+ sum(qmtlx)
      clmom(2) = clmom(2)+ sum(qmtly)
      clmom(3) = clmom(3)+ sum(qmtlz)
   end subroutine

   SUBROUTINE calc_hff_orbital(orb, atoms, radfun, itype, jsp, hypFineOrbVec)
      !! Compute the orbital hyperfine field vector <L/r³> (global frame) from the
      !! current k-point accumulation in orb%lz, orb%lp and orb%lm.  Must be called
      !! immediately after calc_orbmom (before the next call to calc_orbmom zeroes
      !! them via orb%init).  The caller symmetrizes the vector and projects it on
      !! the spin axis.  Both large and small radial components enter the 1/r³
      !! matrix element.  Results are accumulated (INOUT) so they sum over k-points.
      IMPLICIT NONE

      CLASS(t_orbmom), INTENT(IN)    :: orb
      TYPE(t_atoms),   INTENT(IN)    :: atoms
      TYPE(t_radfun),  INTENT(IN)    :: radfun
      INTEGER,         INTENT(IN)    :: itype, jsp
      REAL,            INTENT(INOUT) :: hypFineOrbVec(:, -1:)  ! (3,-1:3)

      INTEGER :: l, m, j, jj, lmax, jri
      REAL    :: invR3Int, orbz, orbVec(3)
      COMPLEX :: orbp, orbm
      REAL    :: integrand(atoms%jmtd)

      lmax = min(3, atoms%lmax(itype))
      jri = atoms%jri(itype)

      do l = 0, lmax
         orbz = 0.0; orbp = 0.0; orbm = 0.0
         do j = 1, radfun%n_r(l)
            do jj = 1, radfun%n_r(l)
               integrand(1:jri) = (radfun%R(1:jri, 1, j, l, jsp) * radfun%R(1:jri, 1, jj, l, jsp) &
                                 + radfun%R(1:jri, 2, j, l, jsp) * radfun%R(1:jri, 2, jj, l, jsp)) &
                                 / atoms%rmsh(1:jri, itype)**3
               call intgr3(integrand(1:jri), atoms%rmsh(1:jri, itype), atoms%dx(itype), jri, invR3Int)
               do m = -l, l
                  orbz = orbz + m * orb%lz(j, jj, l, m) * invR3Int
                  orbp = orbp + SQRT(REAL((l-m)*(l+m+1))) * orb%lp(j, jj, l, m) * invR3Int
                  orbm = orbm + SQRT(REAL((l+m)*(l-m+1))) * orb%lm(j, jj, l, m) * invR3Int
               end do
            end do
         end do
         ! L_x, L_y from L_+ and L_- as in calc_orbmom
         orbVec(1) = 0.5 * (REAL(orbp) + REAL(orbm))
         orbVec(2) = 0.5 * (AIMAG(orbp) - AIMAG(orbm))
         orbVec(3) = orbz
         orbVec = orbVec / atoms%neq(itype)
         hypFineOrbVec(:, l) = hypFineOrbVec(:, l) + orbVec
         hypFineOrbVec(:, -1) = hypFineOrbVec(:, -1) + orbVec
      end do
   END SUBROUTINE calc_hff_orbital

end module
