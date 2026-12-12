!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_divergence
   USE m_juDFT
#ifdef CPP_MPI
   USE mpi
#endif
   USE m_lattHarmsSphHarmsConv
   USE m_gradYlm
   USE m_gaunt, ONLY: gaunt1
   USE m_constants
   USE m_grdchlh
   USE m_fft2d
   USE m_types_atoms
   USE m_types_cell
   USE m_types_input
   USE m_types_mpi
   USE m_types_parallelloop
   USE m_types_potden
   USE m_types_sphhar
   USE m_types_stars
   USE m_types_sym
   USE m_types_vacuum
   IMPLICIT NONE

   PRIVATE
   PUBLIC :: divergence, vac_grad, divpotgrad

CONTAINS
   SUBROUTINE divergence(fmpi,input,stars,atoms,sphhar,vacuum,sym,cell,bxc,div)

      !--------------------------------------------------------------------------
      ! Use the interstitial/vacuum divergence subroutine and an external MT-gra-
      ! dient routine from juPhon to assemble the divergence of a field into a
      ! t_potden variable. The MT-gradient is first calculated in sperical har-
      ! monics coefficients.
      !--------------------------------------------------------------------------

      IMPLICIT NONE

      TYPE(t_mpi),                  INTENT(IN)    :: fmpi
      TYPE(t_input),                INTENT(IN)    :: input
      TYPE(t_stars),                INTENT(IN)    :: stars
      TYPE(t_atoms),                INTENT(IN)    :: atoms
      TYPE(t_sphhar),               INTENT(IN)    :: sphhar
      TYPE(t_vacuum),               INTENT(IN)    :: vacuum
      TYPE(t_sym),                  INTENT(IN)    :: sym
      TYPE(t_cell),                 INTENT(IN)    :: cell
      TYPE(t_potden), DIMENSION(3), INTENT(INOUT) :: bxc
      TYPE(t_potden),               INTENT(INOUT) :: div

      TYPE(t_potden), DIMENSION(3)                :: grad

      TYPE(t_parallelLoop)           :: mpiLoop

      INTEGER :: i, iType, lh, iAtom, length, ierr
      REAL    :: g0

      COMPLEX, ALLOCATABLE :: grsflm(:,:,:,:)
      COMPLEX, ALLOCATABLE :: divflm(:,:)
      COMPLEX, ALLOCATABLE :: flm(:,:)
      REAL, ALLOCATABLE :: tempArray(:,:,:)

      ALLOCATE(tempArray(SIZE(div%mt,1),0:SIZE(div%mt,2)-1,SIZE(div%mt,3)))

      CALL timestart("MT divergence")
      tempArray = 0.0
      CALL mpiLoop%init(fmpi%irank,fmpi%isize,1,atoms%nat)
      ! gaunt1 (used in gradYlm) fills its tables on the first call
      g0 = gaunt1(0,0,0,0,0,0,atoms%lmaxd)
      ! Threads over types; the atoms of one type keep their order, as each writes tempArray(:,:,iType)
      !$OMP PARALLEL DEFAULT(shared) PRIVATE(iType,iAtom,i,grsflm,divflm,flm)
      ALLOCATE(grsflm(atoms%jmtd,(atoms%lmaxd + 2 )**2, 3, 3))
      ALLOCATE(divflm(atoms%jmtd,(atoms%lmaxd+2)**2))
      ALLOCATE(flm(atoms%jmtd,(atoms%lmaxd+2)**2))
      !$OMP DO SCHEDULE(dynamic)
      DO iType = 1, atoms%ntype
         DO iAtom = atoms%firstAtom(iType), atoms%firstAtom(iType) + atoms%neq(iType) - 1
            IF (iAtom < mpiLoop%bunchMinIndex .OR. iAtom > mpiLoop%bunchMaxIndex) CYCLE
            grsflm = CMPLX(0.0,0.0)
            DO i = 1, 3
               CALL lattHarmsRepToSphHarms(sym, atoms, sphhar, iType, bxc(i)%mt(:,:,iType,1), flm)
               CALL gradYlm(atoms,iAtom,flm,grsflm(:,:,:,i))
            END DO
            divflm = CMPLX(0.0,0.0)
            CALL divYlm(grsflm, divflm)
            CALL sphHarmsRepToLattHarms(sym, atoms, sphhar, iType, divflm, tempArray(:,0:,iType))
         END DO
      END DO
      !$OMP END DO
      DEALLOCATE(grsflm,divflm,flm)
      !$OMP END PARALLEL
      length = SIZE(div%mt,1) * SIZE(div%mt,2) * SIZE(div%mt,3)
#ifdef CPP_MPI
      CALL MPI_ALLREDUCE(tempArray(:,0:,:),div%mt(:,0:,:,1),length,MPI_DOUBLE_PRECISION,MPI_SUM,fmpi%mpi_comm,ierr)
#else
      div%mt(:,0:,:,1) = tempArray(:,0:,:)
#endif
      DEALLOCATE(tempArray)

      CALL timestop("MT divergence")

      CALL timestart("PW divergence")

      div%pw(:,1)=CMPLX(0.0,0.0)

      DO i=1,3
         div%pw(:,1)=div%pw(:,1)+ImagUnit*(cell%bmat(i,1)*stars%kv3(1,:)+cell%bmat(i,2)*stars%kv3(2,:)+cell%bmat(i,3)*stars%kv3(3,:))*bxc(i)%pw(:,1)
      END DO

      CALL timestop("PW divergence")

      IF (input%film) THEN
         CALL timestart("Vac divergence")
         !div%vacxy=CMPLX(0.0,0.0)
         !div%vacz=0.0
         CALL vac_grad(vacuum,stars,cell,bxc(1),grad,9*stars%mx1*stars%mx2)
         !div%vacxy=div%vacxy+grad(1)%vacxy
         !div%vacz=div%vacz+grad(1)%vacz
         div%vac(:vacuum%nmzxyd,2:,:,:)=div%vac(:vacuum%nmzxyd,2:,:,:)+grad(1)%vac(:vacuum%nmzxyd,2:,:,:)
         div%vac(:,1,:,:)=div%vac(:,1,:,:)+grad(1)%vac(:,1,:,:)
         CALL vac_grad(vacuum,stars,cell,bxc(2),grad,9*stars%mx1*stars%mx2)
         !div%vacxy=div%vacxy+grad(2)%vacxy
         !div%vacz=div%vacz+grad(2)%vacz
         div%vac(:vacuum%nmzxyd,2:,:,:)=div%vac(:vacuum%nmzxyd,2:,:,:)+grad(2)%vac(:vacuum%nmzxyd,2:,:,:)
         div%vac(:,1,:,:)=div%vac(:,1,:,:)+grad(2)%vac(:,1,:,:)
         CALL vac_grad(vacuum,stars,cell,bxc(3),grad,9*stars%mx1*stars%mx2)
         !div%vacxy=div%vacxy+grad(3)%vacxy
         !div%vacz=div%vacz+grad(3)%vacz
         div%vac(:vacuum%nmzxyd,2:,:,:)=div%vac(:vacuum%nmzxyd,2:,:,:)+grad(3)%vac(:vacuum%nmzxyd,2:,:,:)
         div%vac(:,1,:,:)=div%vac(:,1,:,:)+grad(3)%vac(:,1,:,:)
         CALL timestop("Vac divergence")
      END IF


   END SUBROUTINE divergence

   SUBROUTINE vac_grad(vacuum,stars,cell,den,grad,ifftd2)


      IMPLICIT NONE
      TYPE(t_vacuum),INTENT(IN)    :: vacuum
      TYPE(t_stars),INTENT(IN)     :: stars
      TYPE(t_cell),INTENT(IN)      :: cell
      TYPE(t_potden),INTENT(IN)    :: den
      TYPE(t_potden),INTENT(INOUT),DIMENSION(3) :: grad
      !     ..
      !     .. Scalar Arguments ..
      INTEGER, INTENT (IN) :: ifftd2

      !     ..
      !     .. Local Scalars ..
      INTEGER :: js,nt,i,iq,irec2,nmz0,nmzdiff,ivac,ip
      REAL    :: rhti,zro,d_15
      !     ..
      !     .. Local Arrays ..
      REAL :: fgz(3)
      REAL, ALLOCATABLE :: af2(:),bf2(:)
      REAL, ALLOCATABLE :: rhdx(:),rhdy(:),rhdz(:)
      REAL, ALLOCATABLE :: rhtdz(:),rhtdzz(:)
      REAL, ALLOCATABLE :: rxydzr(:),rxydzi(:)
      REAL, ALLOCATABLE :: rxydzzr(:),rxydzzi(:),rhtxyr(:),rhtxyi(:)
      REAL, ALLOCATABLE :: rhtxc(:,:),dummy(:)
      COMPLEX, ALLOCATABLE :: fgxy(:,:),fg(:,:),rxydz(:,:),rxydzz(:),cqpw(:)
      COMPLEX, ALLOCATABLE :: rdz(:,:), rdzz(:,:)

      d_15     = 1.e-15
      zro      = 0.0
      nt       = ifftd2

      ALLOCATE (rxydz(vacuum%nmzxy,stars%ng2-1))
      ALLOCATE (rhtdz(vacuum%nmzd),rhtdzz(vacuum%nmzd))
      ALLOCATE (rdz(vacuum%nmzd,stars%ng2),rdzz(vacuum%nmzd,stars%ng2))

      DO ivac=1,vacuum%nvac

         ! the charge density in vacuum is expanded in 2-dim stars on a mesh
         ! in z-direction. the g||.ne.zero-components expand from 1 to nmzxy
         ! the g||.eq.zero-components expand from 1 to nmz
         ! first we calculate vxc in the warping region

         !
         ! calculate first (rhtdz) & second (rhtdzz) derivative of den%vacz(1:nmz)
         !

         CALL grdchlh(vacuum%delz,REAL(den%vac(1:vacuum%nmz,1,ivac,1)),&
                     rhtdz(:),rhtdzz)
         ALLOCATE ( rhtxyr(vacuum%nmzxy), rhtxyi(vacuum%nmzxy),dummy(vacuum%nmzxy) )
         ALLOCATE ( rxydzr(vacuum%nmzxy), rxydzi(vacuum%nmzxy) )
         ALLOCATE ( rxydzzr(vacuum%nmzxy),rxydzzi(vacuum%nmzxy) )

         DO iq = 2, stars%ng2
         !
         ! calculate first (rxydz) & second (rxydzz) derivative of den%vacxy:
         !
            DO ip=1,vacuum%nmzxy
               rhtxyr(ip)=den%vac(ip,iq,ivac,1)
            ENDDO
            CALL grdchlh(vacuum%delz,rhtxyr(:vacuum%nmzxy), rxydzr,rxydzzr)

            DO ip=1,vacuum%nmzxy
               rhtxyi(ip)=aimag(den%vac(ip,iq,ivac,js))
            ENDDO

            CALL grdchlh(vacuum%delz,rhtxyi(:vacuum%nmzxy), rxydzi,rxydzzi)

            DO ip=1,vacuum%nmzxy
               rdz(ip,iq)=cmplx(rxydzr(ip),rxydzi(ip))
            ENDDO

         ENDDO ! loop over 2D stars (iq)

         DEALLOCATE ( rhtxyr,rhtxyi,rxydzr,rxydzi,rxydzzr,rxydzzi )
         DEALLOCATE ( dummy )

         ALLOCATE ( rhdx(0:ifftd2-1),rhdy(0:ifftd2-1) )
         ALLOCATE ( rhdz(0:ifftd2-1))

         ALLOCATE ( cqpw(stars%ng2),af2(0:ifftd2-1) )
         ALLOCATE ( fg(stars%ng2,3),bf2(0:ifftd2-1) )

         af2=0.0
         cqpw = CMPLX(0.0,0.0)
         DO ip = 1,vacuum%nmzxy
            ! loop over warping region

            ! Transform charge and magnetization to real-space.

            CALL fft2d(stars, af2(0),bf2, den%vac(ip,:,ivac,1),+1)

            ! calculate derivatives with respect to x,y in g-space
            ! and transform them to real-space.

            DO iq=2,stars%ng2
               cqpw(iq)=ImagUnit*den%vac(ip,iq,ivac,js)
            ENDDO

            ! d(rho)/atoms%dx is obtained by a FFT of i*gx*den%vac          
            ! dn/x =  FFT(i*gx*den%vac)
            rhti = 0.0
            CALL fft2d(stars, rhdx(0),bf2, cqpw,+1,firstderiv=[1.,0.0,0.],cell=cell)

				! dn/dy =  FFT(i*gy*den%vac)
            rhti = 0.0
            CALL fft2d(    &               
                        stars, rhdy(0),bf2, cqpw, +1,firstderiv=[0.,1.0,0.],cell=cell)

				! dn/dz = FFT(rdz)
            rhti = 0.0
            CALL fft2d(stars, rhdz(0),bf2, rdz(ip,:), +1)

            ! set minimal value of af2 to 1.0e-15
            ! af2=max(af2,10e-13)
				WHERE (af2<d_15) af2=d_15

            ! ----> 2-d back fft to g space
            bf2=0.0
            CALL fft2d(stars, rhdx,bf2, fg(:,1), -1)
            CALL fft2d(stars, rhdy,bf2, fg(:,2), -1)
            CALL fft2d(stars, rhdz,bf2, fg(:,3), -1)

            ! All the components are added to grad%vac
            DO irec2 = 1,stars%ng2
               grad(1)%vac(ip,irec2,ivac,1)=grad(1)%vac(ip,irec2,ivac,1)+fg(irec2,1)
               grad(2)%vac(ip,irec2,ivac,1)=grad(2)%vac(ip,irec2,ivac,1)+fg(irec2,2)
               grad(3)%vac(ip,irec2,ivac,1)=grad(3)%vac(ip,irec2,ivac,1)+fg(irec2,3)
            ENDDO

         END DO ! ip=1,vacuum%nmzxy
         DEALLOCATE ( rhdx,rhdy,rhdz)
         DEALLOCATE ( cqpw,fgxy)

         ! now treat the non-warping region

         nmzdiff = vacuum%nmz - vacuum%nmzxy

         ! The non-warping region runs from nmzxy+1 to nmz.
         ! The values from nmz0 to nmzxy are taken into account in order
         ! to get the real-space derivative smooth around nmzxy+1.

         nmz0= vacuum%nmzxy+1+(6/2)-6
         IF (nmz0 <= 0) THEN ! usually vacuum%nmzxy>6
            nmz0= 1
         END IF

         DEALLOCATE ( af2)

         DO ip = vacuum%nmzxy + 1,vacuum%nmz
            grad(3)%vac(ip,1,ivac,1) = grad(3)%vac(ip,1,ivac,1) + rhtdz(ip-vacuum%nmzxy)
         ENDDO

         DEALLOCATE ( bf2)

      ENDDO    ! loop over vacua (ivac)

   END SUBROUTINE vac_grad

   SUBROUTINE divpotgrad(input,stars,atoms,sphhar,vacuum,sym,cell,pot,grad)


      !--------------------------------------------------------------------------
      ! Use the interstitial/vacuum gradient subroutine and an external MT-gra-
      ! dient routine from juPhon to assemble the gradient of a potenital into a
      ! t_potden variable. The MT-gradient is first calculated in sperical har-
      ! monics coefficients.
      !--------------------------------------------------------------------------

      IMPLICIT NONE

      TYPE(t_input), INTENT(IN)                   :: input
      TYPE(t_stars),INTENT(IN)                    :: stars
      TYPE(t_atoms), INTENT(IN)                   :: atoms
      TYPE(t_sphhar), INTENT(IN)                  :: sphhar
      TYPE(t_vacuum),INTENT(IN)                   :: vacuum
      TYPE(t_sym), INTENT(IN)                     :: sym
      TYPE(t_cell),INTENT(IN)                     :: cell
      TYPE(t_potden), INTENT(IN)                  :: pot
      TYPE(t_potden), dimension(3), INTENT(INOUT) :: grad

      TYPE(t_potden)                              :: denloc
      INTEGER :: i, iType, lh, lhmax, iAtom

      COMPLEX, ALLOCATABLE                        :: flm(:,:)
      COMPLEX, ALLOCATABLE                        :: grsflm(:,:,:)

      CALL timestart("MT potential gradient")

      denloc=pot

      ALLOCATE(flm(atoms%jmtd,(atoms%lmaxd + 2)**2))
      ALLOCATE(grsflm(atoms%jmtd,(atoms%lmaxd + 2 )**2, 3))

      DO iAtom = 1, atoms%nat
         iType = atoms%itype(iAtom)
         flm = CMPLX(0.0,0.0)
         lhmax = sphhar%nlh(sym%ntypsy(atoms%firstAtom(iType)))
         DO lh=0, lhmax
            denloc%mt(:,lh,iType,1) = denloc%mt(:,lh,iType,1)*atoms%rmsh(:, iType)**2
         END DO ! lh
         CALL lattHarmsRepToSphHarms(sym, atoms, sphhar, iType, denloc%mt(:,:,iType,1), flm(:,:))
         grsflm = CMPLX(0.0,0.0)
         CALL gradYlm(atoms,iAtom,flm,grsflm)
         DO i=1,3
            CALL sphHarmsRepToLattHarms(sym, atoms, sphhar, iType, grsflm(:,:,i)/(4.0*pi_const), grad(i)%mt(:,0:,iType,1))
         END DO
      END DO

      DEALLOCATE(grsflm,flm)

      CALL timestop("MT potential gradient")

      CALL timestart("PW potential gradient")

      DO i=1,3
         grad(i)%pw(:,1)=ImagUnit*(cell%bmat(i,1)*stars%kv3(1,:)+cell%bmat(i,2)*stars%kv3(2,:)+cell%bmat(i,3)*stars%kv3(3,:))*pot%pw(:,1)/(4.0*pi_const)
      END DO


      CALL timestop("PW potential gradient")

      IF (input%film) THEN
         CALL timestart("Vac potential gradient")
         CALL vac_grad(vacuum,stars,cell,pot,grad,9*stars%mx1*stars%mx2)
         CALL timestart("Vac potential gradient")
      END IF

   END SUBROUTINE divpotgrad
END MODULE m_divergence
