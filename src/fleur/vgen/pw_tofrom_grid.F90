!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_pw_tofrom_grid
   USE m_juDFT
   USE m_types_fftGrid
   USE m_types_xcpot
   USE m_grdrsis
   USE m_polangle
   USE m_mkgxyz3
   USE m_constants
   USE m_convol
   USE m_types_cell
   USE m_types_stars
   USE m_types_sym
   USE m_types_xcpot_inbuild
   IMPLICIT NONE
   PRIVATE
   REAL,PARAMETER:: d_15=1.e-15

   TYPE(t_fftgrid) :: fftgrid
   INTEGER         :: griddim
   REAL            :: gmax
   REAL            :: gmaxz

   PUBLIC :: init_pw_grid, pw_to_grid, pw_from_grid, finish_pw_grid, grid_divergence
CONTAINS
  SUBROUTINE init_pw_grid(stars,sym,cell,xcpot)
    IMPLICIT NONE
    TYPE(t_stars),INTENT(IN)      :: stars
    TYPE(t_sym),INTENT(IN)        :: sym
    TYPE(t_cell),INTENT(IN)       :: cell
    CLASS(t_xcpot),INTENT(IN),OPTIONAL :: xcpot

      !---> set up pointer for backtransformation of from g-vector in
      !     positive domain of xc density fftbox into stars.
      !     also the x,y,z components of the g-vectors are set up to calculate
      !     derivatives.
      !     in principle this can also be done in main program once.
      !     it is done here to save memory.

    if (present(xcpot)) THEN
      gmax=xcpot%gmaxxc
      gmaxz=stars%gmaxz
      if (xcpot%needs_grad().and.gmax>0.0) then
         if (gmaxz>0.0) then
            call fftgrid%init(cell,sym,gmax,gmaxz)
         else
            call fftgrid%init(cell,sym,gmax)
         end if
      else
         call fftgrid%init((/3*stars%mx1,3*stars%mx2,3*stars%mx3/))
         gmax=stars%gmax
      endif
    else
      gmax=stars%gmax
      gmaxz=stars%gmaxz
      if (gmaxz>0.0) then
         call fftgrid%init(cell,sym,gmax,gmaxz)
      else
         call fftgrid%init(cell,sym,gmax)
      end if
   endif
    griddim=size(fftgrid%grid)

  END SUBROUTINE init_pw_grid

  SUBROUTINE pw_to_grid(dograds,jspins,l_noco,stars,cell,den_pw,grad,xcpot,rho,rhoim,gradim)
    !.....------------------------------------------------------------------
    !------->          abbreviations
    !
    !     ph_wrk: work array containing phase * g_x,gy......
    !     den%pw: charge density stored as stars
    !     rho   : charge density stored in real space
    !     v_xc   : exchange-correlation potential in real space
    !     exc   : exchange-correlation energy density in real space
    !     kxc1d  : dimension of the charge density fft box in the pos. domain
    !     kxc2d  : defined in dimens.f program (subroutine apws).1,2,3 indic
    !     kxc3d  ; a_1, a_2, a_3 directions.
    !     kq(i) : i=1,2,3 actual length of the fft-box for which fft is done
    !     nstr  : number of members (arms) of reciprocal lattice (g) vector
    !             of each star.
    !     nxc3_fft: number of stars in the  charge density  fft-box
    !     ng3   : number of 3 dim. stars in the charge density sphere define
    !             by gmax
    !     kmxxc_fft: number of g-vectors forming the nxc3_fft stars in the
    !               charge density or xc-density sphere
    !     kimax : number of g-vectors forming the ng3 stars in the gmax-sphe
    !     igfft : pointer from the g-sphere (stored as stars) to fft-grid
    !             and     from fft-grid to g-sphere (stored as stars)
    !     pgfft : contains the phases of the g-vectors of sph.
    !     isn   : isn = +1, fft transform for g-space to r-space
    !             isn = -1, vice versa
    !     l_rdm : if true, calculate noco gradients in local frame of density matrix
    !             improves convergence in case of GGA + noco (best with large G_max_xc)
    !
    !-------------------------------------------------------------------
    IMPLICIT NONE

    LOGICAL,INTENT(IN)                    :: dograds
    INTEGER,INTENT(IN)                    :: jspins
    LOGICAL,INTENT(IN)                    :: l_noco
    TYPE(t_stars),INTENT(IN)              :: stars
    TYPE(t_cell),INTENT(IN)               :: cell
    COMPLEX,INTENT(IN)                    :: den_pw(:,:)
    TYPE(t_gradients),INTENT(OUT)         :: grad
    CLASS(t_xcpot), INTENT(IN),OPTIONAL   :: xcpot
    REAL,ALLOCATABLE,INTENT(OUT),OPTIONAL :: rho(:,:),rhoim(:,:)
    !Imaginary part of the derivatives; only for a complex (DFPT) field
    TYPE(t_gradients),INTENT(INOUT),OPTIONAL :: gradim


    INTEGER      :: js,i,idm,ig,ndm,jdm,j
    REAL         :: rhotot,mmx,mmy,mmz,theta,phi,fd(3),sd(3), rhoCutGrad
    COMPLEX      :: rho21
    !     .. Local Arrays ..
    COMPLEX, ALLOCATABLE :: cqpw(:,:),ph_wrk(:)
    REAL,    ALLOCATABLE :: bf3(:)
    REAL,    ALLOCATABLE :: rhd1(:,:,:),rhd2(:,:,:)
    REAL,    ALLOCATABLE :: rhd1im(:,:,:),rhd2im(:,:,:)
    REAL,    ALLOCATABLE :: mx(:),my(:)
    REAL,    ALLOCATABLE :: magmom(:),dmagmom(:,:),ddmagmom(:,:,:)
    REAL,    ALLOCATABLE :: rhodiag(:,:),der(:,:,:),dder(:,:,:,:)
    REAL,    ALLOCATABLE :: sinsqu(:),cossqu(:),sincos(:),rhdd(:,:,:,:)
    COMPLEX, ALLOCATABLE :: exi(:)

    LOGICAL, PARAMETER :: l_rdm=.true.

    ! Allocate arrays
    ALLOCATE( bf3(0:griddim-1))
    IF (dograds) THEN
       IF (PRESENT(rho)) ALLOCATE(rho(0:griddim-1,jspins))
       IF (PRESENT(rhoim)) ALLOCATE(rhoim(0:griddim-1,jspins))
       ALLOCATE( ph_wrk(0:griddim-1),rhd1(0:griddim-1,jspins,3))
       ALLOCATE( rhd2(0:griddim-1,jspins,6) )
       IF (PRESENT(gradim)) ALLOCATE( rhd1im(0:griddim-1,jspins,3),rhd2im(0:griddim-1,jspins,6) )
     ELSE
        IF (PRESENT(rho)) ALLOCATE(rho(0:griddim-1,jspins))
        IF (PRESENT(rhoim)) ALLOCATE(rhoim(0:griddim-1,jspins))
     ENDIF
    IF (l_noco)  THEN
       IF (dograds) THEN
          ALLOCATE( mx(0:griddim-1),my(0:griddim-1),magmom(0:griddim-1))
          IF (l_rdm) THEN
           ALLOCATE( rhodiag(0:griddim-1,jspins),der(0:griddim-1,3,4),dder(0:griddim-1,3,3,4),rhdd(0:griddim-1,2,3,3) )
           ALLOCATE( sinsqu(0:griddim-1),cossqu(0:griddim-1),sincos(0:griddim-1),exi(0:griddim-1) )
          ELSE
            ALLOCATE( dmagmom(0:griddim-1,3),ddmagmom(0:griddim-1,3,3) )
          ENDIF
       ELSE
          ALLOCATE( mx(0:griddim-1),my(0:griddim-1),magmom(0:griddim-1))
       ENDIF
    END IF
!    if (gmaxz>0.0) write(*,*) "Present in pw_to_grid"
    CALL timestart("pw_to_grid: rho on grid")
    IF (PRESENT(rho)) THEN
    !Put den_pw on grid and store into rho(:,1:2)
        DO js=1,jspins
            if (gmaxz>0.0) then
               call fftgrid%putFieldOnGrid(stars,den_pw(:,js),cell,gmax,gmaxz)
            else
               call fftgrid%putFieldOnGrid(stars,den_pw(:,js),cell,gmax)
            end if
            call fftgrid%perform_fft(forward=.false.)
            ! TODO: grid is technically still complex right? The REAL cast happens here:
            !rho(0:,js)=fftgrid%grid
            rho(0:,js)   =  REAL(fftgrid%grid)
            IF (PRESENT(rhoim)) rhoim(0:,js) = AIMAG(fftgrid%grid)
         END DO

       IF (l_noco) THEN
          !  Get mx,my on real space grid and recalculate rho and magmom
          if (gmaxz>0.0) then
             call fftgrid%putFieldOnGrid(stars,den_pw(:,3),cell,gmax,gmaxz)
          else
             call fftgrid%putFieldOnGrid(stars,den_pw(:,3),cell,gmax)
          end if
          call fftgrid%perform_fft(forward=.false.)
          mx=real(fftgrid%grid)
          my=aimag(fftgrid%grid) ! TODO: There is NO magic minus here. This is so scuffed....

          DO i=0,MIN(SIZE(rho,1),size(mx))-1
             rhotot= 0.5*( rho(i,1) + rho(i,2) )
             magmom(i)= SQRT(  (0.5*(rho(i,1)-rho(i,2)))**2 + mx(i)**2 + my(i)**2 )
             IF (l_rdm.AND.dograds) rhodiag(i,1:2) = rho(i,1:2)
             rho(i,1)= rhotot+magmom(i)
             rho(i,2)= rhotot-magmom(i)
             IF (l_rdm.AND.dograds) THEN              ! prepare rotation matrix
                mmx = 2.0 * mx(i)
                mmy = 2.0 * my(i)
                mmz = rhodiag(i,1) - rhodiag(i,2)
                CALL pol_angle(mmx,mmy,mmz,theta,phi)
                cossqu(i) = cos(0.5*theta)**2
                sinsqu(i) = sin(0.5*theta)**2
                sincos(i) = 2.0*sin(0.5*theta)*cos(0.5*theta)
                exi(i)    = exp(-ImagUnit*phi)
             ENDIF
          END DO
       ENDIF
    ENDIF
    CALL timestop("pw_to_grid: rho on grid")
    CALL timestart("pw_to_grid: gradients")
    IF (dograds) THEN
      IF (PRESENT(xcpot)) THEN
         CALL xcpot%alloc_gradients(griddim,jspins,grad)
      END IF


    ! in non-collinear calculations the derivatives of |m| are calculated in real space.


       IF (.not.l_noco) THEN

      ! In collinear calculations all derivatives are calculated in g-spce,
       ndm = 0
       DO idm = 1,3
         fd=0.0;fd(idm)=1
         DO js=1,jspins
            if (gmaxz>0.0) then
               call fftgrid%putFieldOnGrid(stars,den_pw(:,js),cell,gmax,gmaxz,firstderiv=fd)
            else
               call fftgrid%putFieldOnGrid(stars,den_pw(:,js),cell,gmax,firstderiv=fd)
            end if
            call fftgrid%perform_fft(forward=.false.)
            rhd1(0:,js,idm)=REAL(fftgrid%grid)
            IF (PRESENT(gradim)) rhd1im(0:,js,idm)=AIMAG(fftgrid%grid)
         END DO
         IF (allocated(grad%laplace).or.allocated(grad%agrt).or.PRESENT(gradim)) THEN
           !Higher derivatives needed
           DO jdm = 1,idm
             sd=0;sd(jdm)=1
             ndm = ndm + 1
             DO js=1,jspins
                if (gmaxz>0.0) then
                   call fftgrid%putFieldOnGrid(stars,den_pw(:,js),cell,gmax,gmaxz,firstderiv=fd,secondderiv=sd)
                else
                   call fftgrid%putFieldOnGrid(stars,den_pw(:,js),cell,gmax,firstderiv=fd,secondderiv=sd)
                end if
                call fftgrid%perform_fft(forward=.false.)
                rhd2(0:,js,ndm)=REAL(fftgrid%grid)
                IF (PRESENT(gradim)) rhd2im(0:,js,ndm)=AIMAG(fftgrid%grid)
             END DO
           END DO ! jdm
         ENDIF
       END DO   ! idm

       ELSE !noco case

          IF (l_rdm) THEN

             CALL grdrsis( rhodiag(:,1),cell,fftgrid%dimensions,der(:,:,1) )
             CALL grdrsis( rhodiag(:,2),cell,fftgrid%dimensions,der(:,:,2) )
             CALL grdrsis( mx,cell,fftgrid%dimensions,der(:,:,3) )
             CALL grdrsis( my,cell,fftgrid%dimensions,der(:,:,4) )

             DO i=0,griddim-1 ! project on magnetization axis
                DO idm=1,3
                   rho21 = der(i,idm,3) + ImagUnit * der(i,idm,4)
                   rhd1(i,1,idm) = cossqu(i) * der(i,idm,1) + &
                                   sincos(i) * real( exi(i)*rho21 ) + &
                                   sinsqu(i) * der(i,idm,2)
                   rhd1(i,2,idm) = sinsqu(i) * der(i,idm,1) - &
                                   sincos(i) * real( exi(i)*rho21 ) + &
                                   cossqu(i) * der(i,idm,2)
                ENDDO
             ENDDO
             !Now second derivatives
             DO idm = 1,3
                CALL grdrsis( der(:,idm,1),cell,fftgrid%dimensions, dder(:,:,idm,1) )
                CALL grdrsis( der(:,idm,2),cell,fftgrid%dimensions, dder(:,:,idm,2) )
                CALL grdrsis( der(:,idm,3),cell,fftgrid%dimensions, dder(:,:,idm,3) )
                CALL grdrsis( der(:,idm,4),cell,fftgrid%dimensions, dder(:,:,idm,4) )
                DO i=0,griddim-1 ! project on magnetization axis
                  DO jdm=1,3
                    rho21 = dder(i,jdm,idm,3) + ImagUnit * dder(i,jdm,idm,4)
                    rhdd(i,1,jdm,idm) = cossqu(i) * dder(i,jdm,idm,1) + &
                                    sincos(i) * real( exi(i)*rho21 ) + &
                                    sinsqu(i) * dder(i,jdm,idm,2)
                    rhdd(i,2,jdm,idm) = sinsqu(i) * dder(i,jdm,idm,1) - &
                                    sincos(i) * real( exi(i)*rho21 ) + &
                                    cossqu(i) * dder(i,jdm,idm,2)
                  ENDDO
                ENDDO
              ENDDO
              DO j=1,2
                DO i=0,griddim-1
                  rhd2(i,j,1) = rhdd(i,j,1,1)
                  rhd2(i,j,2) = 0.5*(rhdd(i,j,1,2)+rhdd(i,j,2,1)) ! xy - averaging should be unneccessary
                  rhd2(i,j,3) = rhdd(i,j,2,2)
                  rhd2(i,j,4) = 0.5*(rhdd(i,j,1,3)+rhdd(i,j,3,1)) ! zx
                  rhd2(i,j,5) = 0.5*(rhdd(i,j,2,3)+rhdd(i,j,3,2)) ! yz
                  rhd2(i,j,6) = rhdd(i,j,3,3)
                ENDDO
              ENDDO
              DEALLOCATE (rhodiag,der,rhdd,dder,sinsqu,cossqu,sincos,exi)

          ELSE

             CALL grdrsis(magmom,cell,fftgrid%dimensions,dmagmom )

             DO i=0,griddim-1
                DO idm=1,3
                   rhotot= rhd1(i,1,idm)/2.+rhd1(i,2,idm)/2.
                   rhd1(i,1,idm)= rhotot+dmagmom(i,idm)
                   rhd1(i,2,idm)= rhotot-dmagmom(i,idm)
                END DO
             END DO
             !Second derivatives
             DO idm = 1,3
                CALL grdrsis(dmagmom(:,idm),cell,fftgrid%dimensions,ddmagmom(:,:,idm) )
             END DO
             ndm= 0
             DO idm = 1,3
                DO jdm = 1,idm
                   ndm = ndm + 1
                   DO i=0,griddim-1
                      rhotot= rhd2(i,1,ndm)/2.+rhd2(i,2,ndm)/2.
                      rhd2(i,1,ndm)= rhotot + ( ddmagmom(i,jdm,idm) + ddmagmom(i,idm,jdm) )/2.
                      rhd2(i,2,ndm)= rhotot - ( ddmagmom(i,jdm,idm) + ddmagmom(i,idm,jdm) )/2.
                   END DO
                ENDDO !jdm
             ENDDO   !idm
             DEALLOCATE(dmagmom,ddmagmom)
          END IF

       END IF




       !
       !     calculate the quantities such as abs(grad(rho)),.. used in
       !     evaluating the gradient contributions to potential and energy.
       !
       IF (PRESENT(rho)) THEN
          CALL mkgxyz3 (rho,rhd1(0:,:,1),rhd1(0:,:,2),rhd1(0:,:,3),&
               rhd2(0:,:,1),rhd2(0:,:,3),rhd2(0:,:,6), rhd2(0:,:,5),rhd2(0:,:,4),rhd2(0:,:,2),0,grad)
       ELSE
          !Dummy rho (only possible if grad is used for libxc mode)
          !CALL mkgxyz3 (RESHAPE((/0.0/),(/1,1/)),rhd1(0:,:,1),rhd1(0:,:,2),rhd1(0:,:,3),&
          !     rhd2(0:,:,1),rhd2(0:,:,3),rhd2(0:,:,6), rhd2(0:,:,5),rhd2(0:,:,4),rhd2(0:,:,2),grad)

          IF (dograds.and.(.not.PRESENT(xcpot))) THEN
             ALLOCATE(grad%gr(3,griddim,1))
          END IF

          CALL mkgxyz3 (0*rhd1(0:,:,1),rhd1(0:,:,1),rhd1(0:,:,2),rhd1(0:,:,3),&
               rhd2(0:,:,1),rhd2(0:,:,3),rhd2(0:,:,6), rhd2(0:,:,5),rhd2(0:,:,4),rhd2(0:,:,2),0,grad)
       END IF

       IF (PRESENT(gradim)) THEN
          !Only gr and laplace; sigma is a ground state quantity and stays in grad.
          IF (ALLOCATED(gradim%gr)) DEALLOCATE(gradim%gr)
          IF (ALLOCATED(gradim%laplace)) DEALLOCATE(gradim%laplace)
          ALLOCATE(gradim%gr(3,griddim,jspins),gradim%laplace(griddim,jspins))
          CALL mkgxyz3 (0*rhd1im(0:,:,1),rhd1im(0:,:,1),rhd1im(0:,:,2),rhd1im(0:,:,3),&
               rhd2im(0:,:,1),rhd2im(0:,:,3),rhd2im(0:,:,6), rhd2im(0:,:,5),rhd2im(0:,:,4),rhd2im(0:,:,2),0,gradim)
       END IF

    ENDIF
    CALL timestop("pw_to_grid: gradients")
    rhoCutGrad = 3.0e-6
    IF (PRESENT(rho)) THEN
       WHERE(ABS(rho) < d_15) rho = d_15
       IF(PRESENT(xcpot)) THEN
          SELECT TYPE(xcpot)
          TYPE IS (t_xcpot_inbuild)
             IF (dograds) THEN
                ! In the following, gradients at places with very small densities are set to zero. This is done for stability reasons.
                DO i = 1, griddim
                   IF(rho(i-1,1).LT.rhoCutGrad) THEN
                      grad%agru(i) = 0.0
                      grad%g2ru(i) = 0.0
                      grad%gggru(i) = 0.0

                      grad%agrt(i) = grad%agrd(i)
                      grad%g2rt(i) = grad%g2rd(i)
                      grad%gggrt(i) = grad%gggrd(i)
                   END IF

                   IF(rho(i-1,jspins).LT.rhoCutGrad) THEN
                      grad%agrd(i) = 0.0
                      grad%g2rd(i) = 0.0
                      grad%gggrd(i) = 0.0

                      grad%agrt(i) = grad%agru(i)
                      grad%g2rt(i) = grad%g2ru(i)
                      grad%gggrt(i) = grad%gggru(i)
                   END IF

                   IF((rho(i-1,1).LT.rhoCutGrad).AND.(rho(i-1,jspins).LT.rhoCutGrad)) THEN
                      grad%gzgr(i) = 0.0
                   END IF
                END DO
             END IF
          END SELECT
       END IF
    ENDIF
    IF (PRESENT(rhoim)) THEN
       WHERE(ABS(rhoim) < d_15) rhoim = d_15
    ENDIF

  END SUBROUTINE pw_to_grid


  SUBROUTINE pw_from_grid(stars,v_in,v_out_pw,v_out_pw_w)
    IMPLICIT NONE
    TYPE(t_stars),INTENT(IN)      :: stars
    REAL,INTENT(INOUT)            :: v_in(0:,:)
    COMPLEX,INTENT(INOUT)         :: v_out_pw(:,:)
    COMPLEX,INTENT(INOUT),OPTIONAL:: v_out_pw_w(:,:)


    INTEGER              :: js,k,i
    REAL,ALLOCATABLE     :: bf3(:),vcon(:)
    COMPLEX, ALLOCATABLE :: fg3(:)
    if (present(v_out_pw_w)) ALLOCATE( bf3(size(stars%ufft)),vcon(size(stars%ufft)))
    ALLOCATE ( fg3(stars%ng3) )
    DO js = 1,SIZE(v_in,2)
       fftgrid%grid=v_in(0:,js)
       call timestart("pw_from_grid: FFT")
       call fftgrid%perform_fft(forward=.true.)
       call timestop("pw_from_grid: FFT")
       call timestart("pw_from_grid: takeField")
       if (gmaxz>0.0) then
          call fftgrid%takeFieldFromGrid(stars,fg3,gmax,gmaxz)
       else
          call fftgrid%takeFieldFromGrid(stars,fg3,gmax)
       END IF
       call timestop("pw_from_grid: takeField")
       v_out_pw(:,js) = v_out_pw(:,js) + fg3(:)

       !----> add to warped coulomb potential
       IF (present(v_out_pw_w)) THEN
         if (size(fftgrid%grid)==size(stars%ufft)) THEN
            call timestart("pw_from_grid: warped")
            fftgrid%grid=v_in(0:,js)*stars%ufft
            call fftgrid%perform_fft(forward=.true.)
            if (gmaxz>0.0) then
               call fftgrid%takeFieldFromGrid(stars,fg3,gmax,gmaxz)
            else
               call fftgrid%takeFieldFromGrid(stars,fg3,gmax)
            end if
            call timestop("pw_from_grid: warped")
            fg3 = fg3*stars%nstr
         else
          call convol(stars,fg3)
         ENDIF
          v_out_pw_w(:,js) = v_out_pw_w(:,js) + fg3
       ENDIF
    END DO
  END SUBROUTINE pw_from_grid

  SUBROUTINE grid_divergence(cell,h,div)
    !! Divergence of a vector field on the xc FFT grid. Each Cartesian component is transformed
    !! with a plain FFT; the components are not lattice-symmetric scalars, so no star projection.
    IMPLICIT NONE
    TYPE(t_cell),INTENT(IN) :: cell
    REAL,INTENT(IN)         :: h(:,:)    !(points,3)
    REAL,INTENT(OUT)        :: div(:)    !(points)

    INTEGER :: k, idx, d(3), ig(3)
    REAL    :: g(3)

    d = fftgrid%dimensions
    div = 0.0
    DO k = 1, 3
       fftgrid%grid = CMPLX(h(:,k),0.0)
       CALL fftgrid%perform_fft(forward=.TRUE.)
       DO idx = 0, fftgrid%gridLength-1
          ig = [MODULO(idx,d(1)), MODULO(idx/d(1),d(2)), idx/(d(1)*d(2))]
          ig = MERGE(ig-d, ig, 2*ig > d)
          ! Nyquist components of even grids have no real derivative
          IF (ANY(2*ABS(ig) == d)) THEN
             fftgrid%grid(idx) = CMPLX(0.0,0.0)
             CYCLE
          END IF
          g = MATMUL(REAL(ig), cell%bmat)
          fftgrid%grid(idx) = fftgrid%grid(idx)*CMPLX(0.0,-g(k))/fftgrid%gridLength
       END DO
       CALL fftgrid%perform_fft(forward=.FALSE.)
       div = div + REAL(fftgrid%grid)
    END DO
  END SUBROUTINE grid_divergence

  SUBROUTINE finish_pw_grid()
    IMPLICIT NONE
    !IF (ALLOCATED(igxc_fft)) DEALLOCATE(igxc_fft,gxc_fft)
  END SUBROUTINE finish_pw_grid

END MODULE m_pw_tofrom_grid
