!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions 
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
module m_VYukawaFilm

  ! Computation of the film-case Yukawa potential for the preconditioning of the
  ! residual charge density in 5 steps:
  ! 1. pseudo-charge density generation
  ! 2. vacuum potential generation
  ! 3. interstitial potential generation
  ! 4. muffin-tin potential generation
  ! 5. modification for charge neutrality

  ! The Yukawa potential is the solution to the modified Helmholtz equation
  ! ( Delta - lambda^2 ) V_lambda = -4 pi ( rho_out - rho_in )
  ! subject to some conditions. 
  ! The general scheme (steps 1 to 4) is the same as for the Poisson equation --
  ! we use Green function methods for the z-dependent vacuum and interstitial
  ! potentials as well as for the muffin-tin potential and apply Weinert's
  ! method.
  ! You can choose between two variants:
  ! 1. variant: 
  ! zero Dirichlet boundary conditions at +/- infinity; 
  ! multiplication with a decaying exponential in vacuum;
  ! modification in the film for charge neutrality (step 5)
  ! 2. variant:
  ! zero Dirichlet boundary conditions near the film boundary in vacuum (D/2+2R);
  ! modification in the film for charge neutrality (step 5) 
  ! In both cases charge neutrality is broken.
  ! To restore charge neutrality, we need the integral over the potential to be
  ! zero.
  ! In step 5 we therefore solve the modified Helmholtz equation again with
  ! constant right-hand side, for an additive correction to the potential.
  ! The constant is chosen such that the integral over the final potential is
  ! zero.

   use m_constants
   use m_psqpw
   use m_vmts
   use m_ExpSave
   use m_intgr, only: intgz1Reverse
   use m_qsf
   use m_juDFT
   use m_cfft
   use m_lagrange3
   use m_cdntot
   use m_mpi_bc_tool
   use m_types_atoms
   use m_types_cell
   use m_types_input
   use m_types_mpi
   use m_types_noco
   use m_types_nococonv
   use m_types_potden
   use m_types_sphhar
   use m_types_stars
   use m_types_sym
   use m_types_vacuum
   implicit none
   private
   public :: vyukawafilm, vyukawafilmvacuumvariant1, vyukawafilminterstitialvariant1, vyukawafilmvacuumvariant2, &
      vyukawafilminterstitialvariant2, vyukawamodify
  contains 



  subroutine VYukawaFilm( stars, vacuum, cell, sym, input, fmpi, atoms, sphhar,   noco, nococonv,den, &
                          VYukawa )

    implicit none

    type(t_stars),      intent(in)    :: stars
    type(t_vacuum),     intent(in)    :: vacuum
    type(t_cell),       intent(in)    :: cell
    type(t_sym),        intent(in)    :: sym
    type(t_input),      intent(in)    :: input
    type(t_mpi),        intent(in)    :: fmpi
    type(t_atoms),      intent(in)    :: atoms 
    type(t_sphhar),     intent(in)    :: sphhar
     
    type(t_noco),       intent(in)    :: noco
    type(t_nococonv),   intent(in)    :: nococonv
    type(t_potden),     intent(inout) :: den

    type(t_potden),     intent(inout) :: VYukawa

    complex, allocatable              :: psq(:)
    complex                           :: alphm(stars%ng2,2)
    real                              :: dh_prec
    real                              :: coshdh(stars%ng2)
 
    ! PSEUDO-CHARGE DENSITY

    allocate( psq(stars%ng3) )
    call psqpw( fmpi, atoms, sphhar, stars, vacuum, cell, input, sym,   &
                den, 1, .false., VYukawa%potdenType, &
                psq )
    ! psqpw provides psq on rank 0 only, but all ranks set up the potential
    call mpi_bc( psq, 0, fmpi%mpi_comm )

    ChooseVariant: if ( .true. ) then

      ! VACUUM POTENTIAL

      call timestart("VYukawaFilm: vacuum")
      call VYukawaFilmVacuumVariant1( &
              stars, vacuum, cell, sym, input, atoms%rmt(1), &
              psq, den%vac(:vacuum%nmzxyd,2:,:,1), REAL(den%vac(:,1,:,1)), & ! TODO: AN TB; den reinpacken statt Einzelgrößen!!
              VYukawa%vac(:,:,:,1), alphm )
      call timestop("VYukawaFilm: vacuum")

      ! INTERSTITIAL POTENTIAL

      call timestart("VYukawaFilm: interstitial")
      call VYukawaFilmInterstitialVariant1( &
              stars, vacuum, cell, sym, input, &
              psq, VYukawa%vac(:,:,:,1), alphm, &
              VYukawa%pw(:,1) )
      call timestop("VYukawaFilm: interstitial")

    else ChooseVariant

      ! VACUUM POTENTIAL

      call VYukawaFilmVacuumVariant2( &
              stars, vacuum, cell, sym, input, 2*atoms%rmt(1), &
              psq, den%vac(:vacuum%nmzxyd,2:,:,1), REAL(den%vac(:,1,:,1)), & ! TODO: AN TB; den reinpacken statt Einzelgrößen!!
              VYukawa%vac(:,:,:,1), alphm, dh_prec, coshdh )

      ! INTERSTITIAL POTENTIAL

      call VYukawaFilmInterstitialVariant2( &
              stars, vacuum, cell, sym, input, &
              psq, VYukawa%vac(:vacuum%nmzxyd,2:,:,:), REAL(VYukawa%vac(:,1,:,:)), alphm, dh_prec, coshdh, &
              VYukawa%pw(:,1) )

    end if ChooseVariant

    ! MUFFIN-TIN POTENTIAL

    call timestart("VYukawaFilm: vmts")
    call vmts( input, fmpi, stars, sphhar, atoms, sym, cell, .FALSE., &
               VYukawa, den, 1 )
    ! vmts provides the MT potential on rank 0 only, but all ranks integrate it in VYukawaModify
    call mpi_bc( VYukawa%mt, 0, fmpi%mpi_comm )
    call timestop("VYukawaFilm: vmts")
 
    ! MODIFICATION FOR CHARGE NEUTRALITY

    call timestart("VYukawaFilm: modify")
    call VYukawaModify( stars, vacuum, cell, sym, input, fmpi, atoms, sphhar, noco, nococonv,&
                        den, &
                        VYukawa )
    call timestop("VYukawaFilm: modify")

  end subroutine VYukawaFilm



  subroutine VYukawaFilmVacuumVariant1( &
                stars, vacuum, cell, sym, input, rmt, &
                psq, rhtxy, rht, &
                VVnew, alphm )

    ! 1. part: Compute the contribution from the interstitial charge density to the vacuum potential as a function of q_xy and z (analytic expression for integral)
    ! 2. part: Compute the contribution from the vacuum charge density to the vacuum potential as a function of q_xy and z by numerical integration

    implicit none

    type(t_stars),  intent(in)  :: stars
    type(t_vacuum), intent(in)  :: vacuum
    type(t_cell),   intent(in)  :: cell
    type(t_sym),    intent(in)  :: sym
    type(t_input),  intent(in)  :: input
    real,           intent(in)  :: rmt
    complex,        intent(in)  :: psq(stars%ng3)
    complex,        intent(in)  :: rhtxy(vacuum%nmzxyd,stars%ng2-1,2)
    real,           intent(in)  :: rht(vacuum%nmzd,2) 

    complex,        intent(out) :: VVnew(vacuum%nmzd,stars%ng2,2)
    complex,        intent(out) :: alphm(stars%ng2,2)                ! these are the integrals in upper and lower vacuum, now including the first star---integral for star ig2 is in alphm(ig2,ivac) 

    complex                     :: sum_qz(2,stars%ng2)
    complex                     :: c_ph(-stars%mx3:stars%mx3,stars%ng2)
    complex                     :: signIqz
    real                        :: g_damped(stars%ng2), qz, sign, vcons(stars%ng2) 
    real                        :: exp_m(vacuum%nmz,stars%ng2), exp_p(vacuum%nmz,stars%ng2)
    real                        :: expDg(stars%ng2)
    real                        :: z(vacuum%nmz)
    integer                     :: iz, irec2, irec2r, irec3, ivac, iqz
    complex                     :: phas
    complex                     :: fa(vacuum%nmzxy,2:stars%ng2), fb(vacuum%nmzxy,2:stars%ng2)
    complex                     :: alpha(vacuum%nmzxy,2:stars%ng2,2), beta(vacuum%nmzxy,2:stars%ng2,2), gamma(vacuum%nmzxy,2:stars%ng2)
    real                        :: ga(vacuum%nmz), gb(vacuum%nmz)
    real                        :: delta(vacuum%nmz,2), epsilon(vacuum%nmz,2), zeta(vacuum%nmz)
    complex                     :: VVxy(vacuum%nmzxy,2:stars%ng2,2) ! this is the qxy /= 0 part of the vacuum potential
    real                        :: VVz(vacuum%nmz,2)                ! this is the qxy  = 0 part of the vacuum potential


    ! DEFINITIONS / ALLOCATIONS / INITIALISATIONS    
    
    do iz = 1, vacuum%nmz
      z(iz) = ( iz - 1 ) * vacuum%delz
    end do
    do irec2 = 1, stars%ng2
      g_damped(irec2) = sqrt( stars%sk2(irec2) ** 2 + input%preconditioning_param ** 2 )
      vcons(irec2) = tpi_const / g_damped(irec2)
      do iz = 1, vacuum%nmz
        exp_m(iz,irec2) = exp_save( - g_damped(irec2) * z(iz) )
        exp_p(iz,irec2) = exp_save(   g_damped(irec2) * z(iz) )
      end do
      expDg(irec2)  = exp_save( -2 * cell%z1 * g_damped(irec2) )
    end do
    sum_qz = (0.,0.)
    VVxy = (0.,0.)
    VVz = 0.
   

    ! CONTRIBUTION FROM THE INTERSTITIAL CHARGE DENSITY

    do irec2 = 1, stars%ng2
      do ivac = 1, vacuum%nvac
        sign = 3. - 2. * ivac
        do iqz = -stars%mx3, stars%mx3
          irec3 = stars%ig(stars%kv2(1,irec2),stars%kv2(2,irec2),iqz)
          ! use only stars within the g_max sphere -> stars outside the sphere have per definition index ig3n = 0
          if ( irec3 /= 0 ) then
            c_ph(iqz,irec2) = stars%rgphs(stars%kv2(1,irec2),stars%kv2(2,irec2),iqz)
            qz = iqz * cell%bmat(3,3)
            signIqz = sign * ImagUnit * qz 
            sum_qz(ivac,irec2) = sum_qz(ivac,irec2) + c_ph(iqz,irec2) * psq(irec3) * ( exp( signIqz * cell%z1 ) - exp( - signIqz * cell%z1 ) * expDg(irec2) ) / ( signIqz + g_damped(irec2) )
          endif
        enddo
        if( irec2 /= 1 ) then
          VVxy(1:vacuum%nmzxy,irec2,ivac) = vcons(irec2) * sum_qz(ivac,irec2) * exp_m(1:vacuum%nmzxy,irec2)
        else
          VVz(1:vacuum%nmz,ivac)          = vcons(1)     * sum_qz(ivac,1)     * exp_m(1:vacuum%nmz,1)
        end if
      enddo
    enddo


    ! CONTRIBUTION FROM THE VACUUM CHARGE DENSITY

    exp_m = 0.0
    exp_p = 0.0
    g_damped(1) = sqrt( stars%sk2(1) ** 2 + input%preconditioning_param ** 2 )
    do iz = 1, vacuum%nmz
      exp_m(iz,1) = exp_save(-g_damped(1) * (z(iz)+cell%z1))
      exp_p(iz,1) = exp_save( g_damped(1) * (z(iz)+cell%z1))
    end do
    do irec2 = 2, stars%ng2
      g_damped(irec2) = sqrt( stars%sk2(irec2) ** 2 + input%preconditioning_param ** 2 )
      do iz = 1, vacuum%nmzxy
        exp_m(iz,irec2) = exp_save(-g_damped(irec2) * (z(iz)+cell%z1))
        exp_p(iz,irec2) = exp_save( g_damped(irec2) * (z(iz)+cell%z1))
      end do
    end do

    ! case irec2 > 1:
    do irec2 = 2, stars%ng2
      do ivac = 1, vacuum%nvac
        ! integrands:
        fa(1:vacuum%nmzxy,irec2) = rhtxy(1:vacuum%nmzxy,irec2-1,ivac) * exp_m(1:vacuum%nmzxy,irec2)
        fb(1:vacuum%nmzxy,irec2) = rhtxy(1:vacuum%nmzxy,irec2-1,ivac) * exp_p(1:vacuum%nmzxy,irec2)
        ! integrals:
        ! alpha(z,q_xy,ivac) = int_z^infty rho(z',q_xy,ivac) exp(-sqrt(q_xy**2+prec_param**2)*z') dz'
        ! beta (z,q_xy,ivac) = int_{D/2}^z rho(z',q_xy,ivac) exp(+sqrt(q_xy**2+prec_param**2)*z') dz'
        ! where for z < 0 the lower vacuum charge density (ivac=2) is defined by rho(q_xy,z,ivac=2) := rho(q_xy,-z,ivac=2)
        call intgz1Reverse( fa(:,irec2), vacuum%delz, vacuum%nmzxy, alpha(:,irec2,ivac), .true. ) 
        call qsfComplex( vacuum%delz, fb(:,irec2), beta(:,irec2,ivac), vacuum%nmzxy, 1 )
        ! alphm(q_xy,ivac) = alpha(D/2,q_xy,ivac) --- these integrals are also needed for the interstitial potential
        alphm(irec2,ivac) = alpha(1,irec2,ivac)
      end do
    end do
    ! lower vacuum from the upper one; the source star may come later in the list
    if ( vacuum%nvac == 1 ) then
      do irec2 = 2, stars%ng2
        call stars%map_2nd_vac(vacuum,irec2,irec2r,phas)
        alphm(irec2,2) = phas * alphm(irec2r,1)
      end do
    end if
    do irec2 = 2, stars%ng2
      do ivac = 1, vacuum%nvac
        gamma(1:vacuum%nmzxy,irec2) = exp_m(1:vacuum%nmzxy,irec2) * ( alphm(irec2,mod(ivac,2)+1) + beta(1:vacuum%nmzxy,irec2,ivac) ) &
                                    + exp_p(1:vacuum%nmzxy,irec2) *                               alpha(1:vacuum%nmzxy,irec2,ivac) ! mod(ivac,2)+1 outputs the other ivac value 
        where ( 2. * gamma(:,irec2) == gamma(:,irec2) ) gamma(:,irec2) = cmplx( 0., 0. )
        VVxy(1:vacuum%nmzxy,irec2,ivac) = VVxy(1:vacuum%nmzxy,irec2,ivac) + vcons(irec2) * gamma(1:vacuum%nmzxy,irec2) 
      end do
    end do

    ! case irec2 = 1:
    do ivac = 1, vacuum%nvac
      ga(1:vacuum%nmz) = rht(1:vacuum%nmz,ivac) * exp_m(1:vacuum%nmz,1)
      gb(1:vacuum%nmz) = rht(1:vacuum%nmz,ivac) * exp_p(1:vacuum%nmz,1)
      call intgz1Reverse( ga(:), vacuum%delz, vacuum%nmz, delta(:,ivac), .true. ) ! integrals 
      call qsf( vacuum%delz, gb(:), epsilon(:,ivac), vacuum%nmz, 1 )
      alphm(1,ivac) = delta(1,ivac)
    end do
    if ( vacuum%nvac == 1 ) alphm(1,2) = alphm(1,1)
    do ivac = 1, vacuum%nvac
      zeta(1:vacuum%nmz) = exp_m(1:vacuum%nmz,1) * ( alphm(1,mod(ivac,2)+1) + epsilon(1:vacuum%nmz,ivac) ) &
                         + exp_p(1:vacuum%nmz,1) *                              delta(1:vacuum%nmz,ivac) 
      where ( 2. * zeta == zeta ) zeta = 0.
      VVz(1:vacuum%nmz,ivac) = VVz(1:vacuum%nmz,ivac) + vcons(1) * zeta(1:vacuum%nmz)
    end do

    ! damping in vacuum:
    do ivac = 1, vacuum%nvac
      VVz(1:vacuum%nmz,ivac) = VVz(1:vacuum%nmz,ivac) * exp( -0.1 / rmt * z(1:vacuum%nmz) )
      do irec2 = 2, stars%ng2
        VVxy(1:vacuum%nmzxy,irec2,ivac) = VVxy(1:vacuum%nmzxy,irec2,ivac) * exp( -0.1 / rmt * z(1:vacuum%nmzxy) )
      end do
    end do
    VVnew(:vacuum%nmz,1,:)=VVz
    VVnew(:vacuum%nmzxy,2:,:)=VVxy
  end subroutine VYukawaFilmVacuumVariant1



  subroutine VYukawaFilmInterstitialVariant1( &
                stars, vacuum, cell, sym, input, &
                psq, VVnew, alphm, &
                VIq )

    ! main parts:
    ! 1. part: Compute the contribution from the interstitial charge density to the interstitial potential as a function of q_xy and z (analytic expression for integral)
    ! 2. part: Add the contribution from the vacuum charge density to the interstitial potential, which had already been computed earlier for the vacuum potential
 
    ! 4. part: Compute the coefficients V^I(q_xy,q_z) from the function V^I(q_xy,z) by a 1D Fourier transform:
    !          V^I(q_xy,z) = sum_{q_z} V^I(q_xy,q_z) * exp( ImagUnit * q_z * z )
    ! In order to be able to match the interstitial and vacuum potentials smoothly at the interface, the Fourier transform is done
    ! in a slightly larger region. -> 3. part
    ! 3. part: Interpolate the vacuum potential in a small region surrounding the slab

    implicit none

    type(t_stars),  intent(in)  :: stars
    type(t_vacuum), intent(in)  :: vacuum
    type(t_cell),   intent(in)  :: cell
    type(t_sym),    intent(in)  :: sym
    type(t_input),  intent(in)  :: input
    complex,        intent(in)  :: psq(stars%ng3)
    complex,        intent(in)  :: VVnew(vacuum%nmzd,stars%ng2,2)
    complex,        intent(in)  :: alphm(stars%ng2,2)

    complex,        intent(out) :: VIq(stars%ng3)

    real                        :: partitioning, rz, qz, q
    real                        :: sigmaEdge, wgtEdge, wgt ! erf blend across the +-D~/2 edge
    integer                     :: irec2, irec2r,irec3, iz, jz, ivac, iqz, nfft, nzmax, nzmin, nzdh, nLower, nUpper, jvac
    integer                     :: jm, ivacm
    complex, allocatable        :: VIz(:,:), eta(:,:)
    complex                     :: VIqz(-stars%mx3:stars%mx3,stars%ng2), c_ph(-stars%mx3:stars%mx3,stars%ng2)
    complex                     :: vcons1(stars%ng3),phas
    real                        :: VIzReal(3*stars%mx3,stars%ng2), VIzImag(3*stars%mx3,stars%ng2)
    real, allocatable           :: exp_m(:,:), exp_p(:,:)
    real, allocatable           :: z(:)
    real                        :: g_damped(stars%ng2), vcons2(stars%ng2), expDhg(stars%ng2)

    ! DEFINITIONS / ALLOCATIONS / INITIALISATIONS

    ! grid points z_i:
    nfft = 3 * stars%mx3                                  ! number of grid points for Fourier transform
    partitioning = 1. / real( nfft )
    nzmax = nfft / 2                                      ! index of maximal z below D~/2 
    nzmin = nzmax - nfft + 1                              ! index of minimal z above -D~/2
    nzdh = ceiling( cell%z1 / cell%amat(3,3) * nfft ) - 1 ! index of maximal z below D/2
    ! width of the erf blend across the cell edge; same choice as in vgen_coulomb
    sigmaEdge = ( cell%amat(3,3) - 2 * cell%z1 ) / 8.0
    ! the blend interpolates the vacuum potential up to a distance D~-2*z1 from the
    ! interface, twice as far as the plain z-loop needs, and lagrange3 reads jz:jz+2
    ! unguarded for the G_||=0 star
    if ( ( cell%amat(3,3) - 2 * cell%z1 ) / vacuum%delz + 3 > vacuum%nmz ) &
      call juDFT_error( "Vacuum mesh too short for the film potential edge blend", &
                        hint="Increase nmz or reduce dTilda-dVac", calledby="VYukawaFilm" )
    allocate( z(nzmin:nzmax) )
    ! definition of z_i:        ! indexing: z_0 = 0; positive indices for z > 0; negative indices for z < 0
    do iz = nzmin, nzmax
      z(iz) = cell%amat(3,3) * iz * partitioning
    end do
    ! other variables:
    allocate( VIz(nzmin:nzmax,stars%ng2), eta(nzmin:nzmax,stars%ng2) )
    allocate( exp_m(nzmin:nzmax,stars%ng2), exp_p(nzmin:nzmax,stars%ng2) )
    do irec2 = 1, stars%ng2
      g_damped(irec2) = sqrt( stars%sk2(irec2) ** 2 + input%preconditioning_param ** 2 )
      vcons2(irec2) = -1. / ( 2. * g_damped(irec2) )
      do iz = nzmin, nzmax
        exp_m(iz,irec2) = exp_save( - g_damped(irec2) * (z(iz)+cell%z1) )
        exp_p(iz,irec2) = exp_save(   g_damped(irec2) * (z(iz)-cell%z1) )
      end do
    end do
    do irec3 = 1, stars%ng3
      vcons1(irec3) = fpi_const * psq(irec3) / ( stars%sk3(irec3) ** 2 + input%preconditioning_param ** 2 )
    end do
    VIz = (0.,0.)
    VIq = (0.,0.)


    ! CONTRIBUTION FROM THE INTERSTITIAL CHARGE DENSITY
    
    ! compute V^I(q_xy,z) as a function of q_xy and z
    do irec2 = 1, stars%ng2  
      do iz = -nzdh, nzdh
        do iqz = -stars%mx3, stars%mx3
          irec3 = stars%ig(stars%kv2(1,irec2),stars%kv2(2,irec2),iqz)
          if ( irec3 /= 0 ) then ! use only stars within the g_max sphere
            c_ph(iqz,irec2) = stars%rgphs(stars%kv2(1,irec2),stars%kv2(2,irec2),iqz)
            qz = iqz * cell%bmat(3,3)
            VIz(iz,irec2) = VIz(iz,irec2) &
                          + vcons1(irec3) * c_ph(iqz,irec2) * &
                            ( exp( ImagUnit * qz * z(iz) ) &
                            + vcons2(irec2) * &
                              ( ( g_damped(irec2) + ImagUnit * qz ) * exp_p(iz,irec2) * exp(   ImagUnit * qz * cell%z1 ) &
                              + ( g_damped(irec2) - ImagUnit * qz ) * exp_m(iz,irec2) * exp( - ImagUnit * qz * cell%z1 ) ) )
          end if
        enddo
      end do
    ! irec2 loop continues


    ! CONTRIBUTION FROM THE VACUUM CHARGE DENSITY

      do iz = nzmin, nzmax
        exp_m(iz,irec2) = exp_save( - g_damped(irec2) * z(iz) )
        exp_p(iz,irec2) = exp_save(   g_damped(irec2) * z(iz) )
      end do

    ! irec2 loop continues
      eta(-nzdh:nzdh,irec2) = exp_m(-nzdh:nzdh,irec2) * alphm(irec2,2) + exp_p(-nzdh:nzdh,irec2) * alphm(irec2,1)
      where ( 2.0 * eta(:,irec2) == eta(:,irec2) ) eta(:,irec2) = cmplx( 0.0, 0.0 )
      VIz(-nzdh:nzdh,irec2) = VIz(-nzdh:nzdh,irec2) + tpi_const / g_damped(irec2) * eta(-nzdh:nzdh,irec2)
    ! irec2 loop continues
    
    
    ! INTERPOLATION IN VACUUM REGION

    ! use Lagrange polynomials of order 3 to interpolate the vacuum potential outside I
    ! q, q-1 and q-2 (scaled with +/-1 or +/-0.5) are the factors of the Lagrange basis polynomials
    ! irec2 loop continues
      do ivac = 1, 2
        select case( ivac )
          case( 1 )
            nUpper = nzmax; nLower =  nzdh + 1
          case( 2 )
            nLower = nzmin; nUpper = -nzdh - 1
        end select
        do iz = nLower, nUpper
          ! The periodic continuation of the interstitial potential jumps at the cell edge
          ! z = +-amat(3,3)/2, because the two vacua carry different potentials. Blend the
          ! two sides of that edge with an error-function weight, exactly as in
          ! vgen_coulomb: jm=1 is the near side (vacuum ivac at distance |z|-z1), jm=2 the
          ! periodic image (the other vacuum at distance amat(3,3)-|z|-z1). The weight is
          ! 1 for |z| <= z1, so the film region is untouched, and 1/2 on the edge itself.
          wgtEdge = 0.5 * ( 1.0 + erf( ( cell%amat(3,3) / 2.0 - abs( z(iz) ) ) &
                                     / ( sqrt( 2.0 ) * sigmaEdge ) ) )
          VIz(iz,irec2) = cmplx( 0.0, 0.0 )
          do jm = 1, 2
            if ( jm == 1 ) then
              ivacm = ivac    ; wgt =       wgtEdge
              rz = (                    abs( z(iz) ) - cell%z1 ) / vacuum%delz + 1.0
            else
              ivacm = 3 - ivac; wgt = 1.0 - wgtEdge
              rz = ( cell%amat(3,3) - abs( z(iz) ) - cell%z1 ) / vacuum%delz + 1.0
            end if
            if ( wgt == 0.0 ) cycle
            jvac = min( ivacm, vacuum%nvac )
            jz = rz      ! index of maximal vacuum grid point below z_i
            q = rz - jz  ! factor in Lagrange basis polynomials
            if ( irec2 == 1 ) then
              VIz(iz,irec2) = VIz(iz,irec2) + wgt &
                            * lagrange3( q, REAL(VVnew(jz,1,jvac)), REAL(VVnew(jz+1,1,jvac)), &
                                            REAL(VVnew(jz+2,1,jvac)) )
            else if ( jz + 2 <= vacuum%nmzxy ) then
              irec2r = irec2
              phas   = cmplx(1.0,0.0)
              ! gather the lower-vacuum value of star irec2 from the upper vacuum
              if ( vacuum%nvac==1 .and. ivacm == 2 ) call stars%map_2nd_vac(vacuum,irec2,irec2r,phas)
              VIz(iz,irec2) = VIz(iz,irec2) + wgt * phas &
                            * lagrange3( q, VVnew(jz,  irec2r,jvac), &
                                            VVnew(jz+1,irec2r,jvac), &
                                            VVnew(jz+2,irec2r,jvac) )
            end if
          end do
        end do
      end do
    end do ! irec2


    ! 1D FOURIER TRANSFORM TO FIND THE COEFFICIENTS V^I(q_xy,q_z)

    ! change the indexing for the subroutine cfft, and split real and imaginary parts
    VIzReal(1:nzmax+1,:) =  real( VIz(0:nzmax,:) ); VIzReal(nzmax+2:nfft,:) =  real( VIz(nzmin:-1,:) )
    VIzImag(1:nzmax+1,:) = aimag( VIz(0:nzmax,:) ); VIzImag(nzmax+2:nfft,:) = aimag( VIz(nzmin:-1,:) )
 
    ! V^I(q_xy,z) = sum_{q_z} V^I(q_xy,q_z) * exp( ImagUnit * q_z * z )
    do irec2 = 1, stars%ng2
      call cfft( VIzReal(:,irec2), VIzImag(:,irec2), nfft, nfft, nfft, -1 )
    ! irec2 loop continues

    ! reorder
      VIqz(0,irec2) = cmplx( VIzReal(1,irec2), VIzImag(1,irec2) )
      do iqz = 1, stars%mx3
        VIqz( iqz,irec2) = cmplx( VIzReal(iqz+1,     irec2), VIzImag(iqz+1,     irec2) )
        VIqz(-iqz,irec2) = cmplx( VIzReal(nfft+1-iqz,irec2), VIzImag(nfft+1-iqz,irec2) )
      end do
   
    ! add the computed components to V^I(q_xy,q_z):
      do iqz= -stars%mx3, stars%mx3
        irec3 = stars%ig(stars%kv2(1,irec2),stars%kv2(2,irec2),iqz)
        if ( irec3 /= 0 ) VIq(irec3) = VIq(irec3) + VIqz(iqz,irec2) * conjg( stars%rgphs(stars%kv2(1,irec2),stars%kv2(2,irec2),iqz) ) &
                                          * partitioning / ( stars%nstr(irec3) / stars%nstr2(irec2) )
      end do
    end do


  end subroutine VYukawaFilmInterstitialVariant1



  subroutine VYukawaFilmVacuumVariant2( &
                stars, vacuum, cell, sym, input, rmt, &
                psq, rhtxy, rht, &
                VVnew, alphm, dh_prec, coshdh )

    ! 1. part: Compute the contribution from the interstitial charge density to the vacuum potential as a function of q_xy and z (analytic expression for integral)
    ! 2. part: Compute the contribution from the vacuum charge density to the vacuum potential as a function of q_xy and z by numerical integration

    implicit none

    type(t_stars),  intent(in)  :: stars
    type(t_vacuum), intent(in)  :: vacuum
    type(t_cell),   intent(in)  :: cell
    type(t_sym),    intent(in)  :: sym
    type(t_input),  intent(in)  :: input
    real,           intent(in)  :: rmt
    complex,        intent(in)  :: psq(stars%ng3)
    complex,        intent(in)  :: rhtxy(vacuum%nmzxyd,stars%ng2-1,2)
    real,           intent(in)  :: rht(vacuum%nmzd,2) 

    complex,        intent(out) :: VVnew(vacuum%nmzd,stars%ng2,2)
    complex,        intent(out) :: alphm(stars%ng2,2)                ! these are the integrals in upper and lower vacuum, now including the first star---integral for star ig2 is in alphm(ig2,ivac) 
    real,           intent(out) :: dh_prec
    real,           intent(out) :: coshdh(stars%ng2)

    integer                                             :: iz, irec2, irec2r, irec3, ivac, iqz, nzdhprec, sign
    complex                                             :: phas
    real                                                :: dh, qz, qxy_numerics 
    real, allocatable                                   :: z(:)
    complex, dimension(stars%ng2)                       :: sum_qz
    complex, dimension(stars%ng3)                       :: vcons3
    real, dimension(stars%ng2)                          :: g_damped, vcons2
    complex, dimension(-stars%mx3:stars%mx3,stars%ng2)  :: c_ph, quotq
    real, allocatable                                   :: quotz(:,:), sinhz(:,:)
    real, dimension(-1:1,stars%ng2)                     :: quotvardh
    complex, dimension(-stars%mx3:stars%mx3)            :: expdhqz
    complex, allocatable                                :: fa(:,:), fb(:,:)
    complex, allocatable                                :: alpha(:,:,:), beta(:,:,:), gamma(:,:)
    real, allocatable                                   :: ga(:), gb(:)
    real, allocatable                                   :: delta(:,:), epsilon(:,:), zeta(:)
    
    complex                     :: VVxy(vacuum%nmzxyd,2:stars%ng2,2) ! this is the qxy /= 0 part of the vacuum potential
    real                        :: VVz(vacuum%nmzd,2)                ! this is the qxy  = 0 part of the vacuum potential

    ! DEFINITIONS / ALLOCATIONS / INITIALISATIONS    
    
    dh = cell%z1 ! half the thickness of the film
    nzdhprec = ceiling( rmt / vacuum%delz ) ! index of dh_prec, see below
    dh_prec = dh + ( nzdhprec - 1 ) * vacuum%delz ! dh_prec is about dh + R; preconditioning boundary
    qxy_numerics = sqrt( ( 100 / dh_prec ) ** 2 - input%preconditioning_param ** 2 )
    allocate( z(nzdhprec) )
    allocate( quotz(-nzdhprec:nzdhprec,stars%ng2) )
    allocate( sinhz(nzdhprec,stars%ng2) )
    do iz = 1, nzdhprec ! new boundary
      z(iz) = ( iz - 1 ) * vacuum%delz + dh
    end do
    do irec2 = 1, stars%ng2
      g_damped(irec2) = sqrt( stars%sk2(irec2) ** 2 + input%preconditioning_param ** 2 )
      vcons2(irec2) = fpi_const / g_damped(irec2)
      coshdh(irec2) = cosh( g_damped(irec2) * ( dh_prec - dh ) )
      if( stars%sk2(irec2) < qxy_numerics ) then ! numerics ok
        do iz = 1, nzdhprec
          quotz( iz,irec2) = ( cosh( g_damped(irec2) * z(iz) ) / cosh( g_damped(irec2) * dh_prec ) &
                             + sinh( g_damped(irec2) * z(iz) ) / sinh( g_damped(irec2) * dh_prec ) ) / 2
          quotz(-iz,irec2) = ( cosh( g_damped(irec2) * z(iz) ) / cosh( g_damped(irec2) * dh_prec ) &
                             - sinh( g_damped(irec2) * z(iz) ) / sinh( g_damped(irec2) * dh_prec ) ) / 2
        end do
        quotvardh( 1,irec2) = ( cosh( g_damped(irec2) * dh ) / sinh( g_damped(irec2) * dh_prec ) &
                              + sinh( g_damped(irec2) * dh ) / cosh( g_damped(irec2) * dh_prec ) ) / 2
        quotvardh(-1,irec2) = ( cosh( g_damped(irec2) * dh ) / sinh( g_damped(irec2) * dh_prec ) &
                              - sinh( g_damped(irec2) * dh ) / cosh( g_damped(irec2) * dh_prec ) ) / 2
      else ! numerical treatment necessary
        do iz = 1, nzdhprec
          quotz( iz,irec2) = exp_save( g_damped(irec2) * (  z(iz) - dh_prec ) )
          quotz(-iz,irec2) = exp_save( g_damped(irec2) * ( -z(iz) - dh_prec ) )
        end do
        quotvardh( 1,irec2) = quotz( 1,irec2)
        quotvardh(-1,irec2) = quotz(-1,irec2)
      end if
      do iz = 1, nzdhprec
        sinhz(iz,irec2) = sinh( g_damped(irec2) * ( dh_prec - z(iz) ) )
      end do
      do iqz = -stars%mx3, stars%mx3
        quotq(iqz,irec2) = ImagUnit * iqz * cell%bmat(3,3) / g_damped(irec2)
      end do
    end do
    sum_qz = (0.,0.)
    VVxy = (0.,0.)
    VVz = 0.
    do irec3 = 1, stars%ng3
      vcons3(irec3) = fpi_const * psq(irec3) / ( stars%sk3(irec3) ** 2 + input%preconditioning_param ** 2 )
    end do
    do iqz = -stars%mx3, stars%mx3
      expdhqz(iqz) = exp( ImagUnit * iqz * cell%bmat(3,3) * dh )
    end do


    ! CONTRIBUTION FROM THE INTERSTITIAL CHARGE DENSITY

    do ivac = 1, vacuum%nvac
      sign = 3 - 2 * ivac
      do irec2 = 1, stars%ng2
        do iqz = -stars%mx3, stars%mx3
          irec3 = stars%ig(stars%kv2(1,irec2),stars%kv2(2,irec2),iqz)
          ! use only stars within the g_max sphere -> stars outside the sphere have per definition index ig3n = 0
          if ( irec3 /= 0 ) then
            c_ph(iqz,irec2) = stars%rgphs(stars%kv2(1,irec2),stars%kv2(2,irec2),iqz)
            sum_qz(irec2) = sum_qz(irec2) + &
                            c_ph(iqz,irec2) * vcons3(irec3) * &
                            ( ( quotvardh( 1,irec2) - sign * quotq(iqz,irec2) * quotz( 1,irec2) ) * expdhqz( sign*iqz) &
                            - ( quotvardh(-1,irec2) - sign * quotq(iqz,irec2) * quotz(-1,irec2) ) * expdhqz(-sign*iqz) )
          endif
        enddo
        if( irec2 /= 1 ) then
          VVxy(1:nzdhprec,irec2,ivac) = sum_qz(irec2) * sign * sinhz(1:nzdhprec,irec2)
        else
          VVz( 1:nzdhprec,      ivac) = sum_qz(1)     * sign * sinhz(1:nzdhprec,1)
        end if
      enddo
    enddo


    ! CONTRIBUTION FROM THE VACUUM CHARGE DENSITY

    allocate( fa(nzdhprec,2:stars%ng2), fb(nzdhprec,2:stars%ng2) )
    allocate( alpha(nzdhprec,2:stars%ng2,2), beta(nzdhprec,2:stars%ng2,2), gamma(nzdhprec,2:stars%ng2) )
    ! case irec2 > 1:
    do irec2 = 2, stars%ng2
      do ivac = 1, vacuum%nvac
        ! integrands:
        fa(1:nzdhprec,irec2) = rhtxy(1:nzdhprec,irec2-1,ivac) * sinhz(1:nzdhprec,irec2)
        fb(1:nzdhprec,irec2) = rhtxy(1:nzdhprec,irec2-1,ivac) * quotz(1:nzdhprec,irec2)
        ! integrals:
        ! alpha(z,q_xy,ivac) = int_z^infty rho(z',q_xy,ivac) sinhz dz'
        ! beta (z,q_xy,ivac) = int_{D/2}^z rho(z',q_xy,ivac) quotz dz'
        ! where for z < 0 the lower vacuum charge density (ivac=2) is defined by rho(q_xy,z,ivac=2) := rho(q_xy,-z,ivac=2)
        call intgz1Reverse( fa(:,irec2), vacuum%delz, nzdhprec, alpha(:,irec2,ivac), .false. ) 
        call qsfComplex( vacuum%delz, fb(:,irec2), beta(:,irec2,ivac), nzdhprec, 1 )
        ! alphm(q_xy,ivac) = alpha(D/2,q_xy,ivac) --- these integrals are also needed for the interstitial potential
        alphm(irec2,ivac) = alpha(1,irec2,ivac)
      end do
    end do
    ! lower vacuum from the upper one; the source star may come later in the list
    if ( vacuum%nvac == 1 ) then
      do irec2 = 2, stars%ng2
        call stars%map_2nd_vac(vacuum,irec2,irec2r,phas)
        alphm(irec2,2) = phas * alphm(irec2r,1)
      end do
    end if
    do irec2 = 2, stars%ng2
      do ivac = 1, vacuum%nvac
        gamma(1:nzdhprec,irec2) = quotz(-1:-nzdhprec:-1,irec2) * alphm(irec2,mod(ivac,2)+1) &
                                + quotz(1:nzdhprec,irec2) * alpha(1:nzdhprec,irec2,ivac) &
                                + sinhz(1:nzdhprec,irec2) * beta(1:nzdhprec,irec2,ivac)
        VVxy(1:nzdhprec,irec2,ivac) = VVxy(1:nzdhprec,irec2,ivac) + vcons2(irec2) * gamma(1:nzdhprec,irec2) 
      end do
    end do


    allocate( ga(nzdhprec), gb(nzdhprec) )
    allocate( delta(nzdhprec,2), epsilon(nzdhprec,2), zeta(nzdhprec) )
    ! case irec2 = 1:
    do ivac = 1, vacuum%nvac
      ga(1:nzdhprec) = rht(1:nzdhprec,ivac) * sinhz(1:nzdhprec,1)
      gb(1:nzdhprec) = rht(1:nzdhprec,ivac) * quotz(1:nzdhprec,1)
      call intgz1Reverse( ga(:), vacuum%delz, nzdhprec, delta(:,ivac), .false. ) 
      call qsf( vacuum%delz, gb(:), epsilon(:,ivac), nzdhprec, 1 )
      alphm(1,ivac) = delta(1,ivac)
    end do
    if ( vacuum%nvac == 1 ) alphm(1,2) = alphm(1,1)
    do ivac = 1, vacuum%nvac
      zeta(1:nzdhprec) = quotz(-1:-nzdhprec:-1,1) * alphm(1,mod(ivac,2)+1) &
                       + quotz(1:nzdhprec,1) * delta(1:nzdhprec,ivac) &
                       + sinhz(1:nzdhprec,1) * epsilon(1:nzdhprec,ivac) 
      VVz(1:nzdhprec,ivac) = VVz(1:nzdhprec,ivac) + vcons2(1) * zeta(1:nzdhprec)
    end do

    VVnew(:nzdhprec,1,:)=VVz(1:nzdhprec,:)
    VVnew(:nzdhprec,2:,:)=VVxy(:nzdhprec,2:,:)
  end subroutine VYukawaFilmVacuumVariant2



  subroutine VYukawaFilmInterstitialVariant2( &
                stars, vacuum, cell, sym, input, &
                psq, VVxy, VVz, alphm, dh_prec, coshdh, &
                VIq )

    ! main parts:
    ! 1. part: Compute the contribution from the interstitial charge density to the interstitial potential as a function of q_xy and z (analytic expression for integral)
    ! 2. part: Add the contribution from the vacuum charge density to the interstitial potential, which had already been computed earlier for the vacuum potential
 
    ! 4. part: Compute the coefficients V^I(q_xy,q_z) from the function V^I(q_xy,z) by a 1D Fourier transform:
    !          V^I(q_xy,z) = sum_{q_z} V^I(q_xy,q_z) * exp( ImagUnit * q_z * z )
    ! In order to be able to match the interstitial and vacuum potentials smoothly at the interface, the Fourier transform is done
    ! in a slightly larger region. -> 3. part
    ! 3. part: Interpolate the vacuum potential in a small region surrounding the slab

    implicit none

    type(t_stars),  intent(in)  :: stars
    type(t_vacuum), intent(in)  :: vacuum
    type(t_cell),   intent(in)  :: cell
    type(t_sym),    intent(in)  :: sym
    type(t_input),  intent(in)  :: input
    complex,        intent(in)  :: psq(stars%ng3)
    complex,        intent(in)  :: VVxy(vacuum%nmzxyd,2:stars%ng2,2)
    real,           intent(in)  :: VVz(vacuum%nmzd,2)
    complex,        intent(in)  :: alphm(stars%ng2,2)
    real,           intent(in)  :: dh_prec
    real,           intent(in)  :: coshdh(stars%ng2)

    complex,        intent(out) :: VIq(stars%ng3)

    real                                               :: partitioning, rz, qz, q, qxy_numerics
    real                                               :: sigmaEdge, wgtEdge, wgt ! erf blend across the +-D~/2 edge
    integer                                            :: irec2, irec3, iz, jz, ivac, iqz, jvac,irec2r
    integer                                            :: nfft, nzmax, nzmin, nzdh, nLower, nUpper
    integer                                            :: jm, ivacm
    complex, allocatable                               :: VIz(:,:), eta(:,:)
    complex, allocatable                               :: expzqz(:,:)
    complex, dimension(-stars%mx3:stars%mx3,stars%ng2) :: VIqz, c_ph
    complex, dimension(-stars%mx3:stars%mx3,stars%ng2) :: qquot, qquottrigp, qquottrigm
    complex, dimension(stars%ng3)                      :: vcons3
    real, dimension(3*stars%mx3,stars%ng2)             :: VIzReal, VIzImag
    real, allocatable                                  :: quotz(:,:), sinhz(:,:)
    real, allocatable                                  :: z(:)
    real, dimension(stars%ng2)                         :: g_damped, vcons2
    complex                                            :: phas

    ! DEFINITIONS / ALLOCATIONS / INITIALISATIONS

    ! grid points z_i:
    qxy_numerics = sqrt( ( 100 / dh_prec ) ** 2 - input%preconditioning_param ** 2 )
    nfft = 3 * stars%mx3                                  ! number of grid points for Fourier transform
    partitioning = 1. / real( nfft )
    nzmax = nfft / 2                                      ! index of maximal z below D~/2 
    nzmin = nzmax - nfft + 1                              ! index of minimal z above -D~/2
    nzdh = ceiling( cell%z1 / cell%amat(3,3) * nfft ) - 1 ! index of maximal z below D/2
    ! width of the erf blend across the cell edge; same choice as in vgen_coulomb
    sigmaEdge = ( cell%amat(3,3) - 2 * cell%z1 ) / 8.0
    ! the blend interpolates the vacuum potential up to a distance D~-2*z1 from the
    ! interface, twice as far as the plain z-loop needs, and lagrange3 reads jz:jz+2
    ! unguarded for the G_||=0 star
    if ( ( cell%amat(3,3) - 2 * cell%z1 ) / vacuum%delz + 3 > vacuum%nmz ) &
      call juDFT_error( "Vacuum mesh too short for the film potential edge blend", &
                        hint="Increase nmz or reduce dTilda-dVac", calledby="VYukawaFilm" )
    allocate( z(nzmin:nzmax) )
    ! definition of z_i:        ! indexing: z_0 = 0; positive indices for z > 0; negative indices for z < 0
    do iz = nzmin, nzmax
      z(iz) = cell%amat(3,3) * iz * partitioning
    end do
    ! other variables:
    allocate( VIz(nzmin:nzmax,stars%ng2) )
    allocate( eta(-nzdh:nzdh,stars%ng2) )
    allocate( sinhz(-nzdh:nzdh,stars%ng2) )
    allocate( quotz(-nzdh:nzdh,stars%ng2) )
    allocate( expzqz(-nzdh:nzdh,-stars%mx3:stars%mx3) )
    do irec2 = 1, stars%ng2
      g_damped(irec2) = sqrt( stars%sk2(irec2) ** 2 + input%preconditioning_param ** 2 )
      vcons2(irec2) = fpi_const / g_damped(irec2)
      if( stars%sk2(irec2) < qxy_numerics ) then ! numerics ok
        do iz = -nzdh, nzdh
          quotz( iz,irec2) = ( cosh( g_damped(irec2) * z(iz) ) / cosh( g_damped(irec2) * dh_prec ) &
                             + sinh( g_damped(irec2) * z(iz) ) / sinh( g_damped(irec2) * dh_prec ) ) / 2
        end do
      else ! numerical treatment necessary
        do iz = -nzdh, nzdh
          quotz( iz,irec2) = exp_save( g_damped(irec2) * (  z(iz) - dh_prec ) )
        end do
      end if
      do iz = -nzdh, nzdh
        sinhz(iz,irec2) = sinh( g_damped(irec2) * ( dh_prec - z(iz) ) )
        do iqz = -stars%mx3, stars%mx3
          expzqz(iz,iqz) = exp( ImagUnit * iqz * cell%bmat(3,3) * z(iz) )
        end do
      end do
      do iqz = -stars%mx3, stars%mx3
        qquot(iqz,irec2) = ImagUnit * iqz * cell%bmat(3,3) / g_damped(irec2)
        qquottrigp(iqz,irec2) = coshdh(irec2) + sinhz(nzdh,irec2) * qquot(iqz,irec2)
        qquottrigm(iqz,irec2) = coshdh(irec2) - sinhz(nzdh,irec2) * qquot(iqz,irec2)
      end do
    end do
    do irec3 = 1, stars%ng3
      vcons3(irec3) = fpi_const * psq(irec3) / ( stars%sk3(irec3) ** 2 + input%preconditioning_param ** 2 )
    end do
    VIz = (0.,0.)
    VIq = (0.,0.)


    ! CONTRIBUTION FROM THE INTERSTITIAL CHARGE DENSITY
    
    ! compute V^I(q_xy,z) as a function of q_xy and z
    do irec2 = 1, stars%ng2  
      do iz = -nzdh, nzdh
        do iqz = -stars%mx3, stars%mx3
          irec3 = stars%ig(stars%kv2(1,irec2),stars%kv2(2,irec2),iqz)
          if ( irec3 /= 0 ) then ! use only stars within the g_max sphere
            c_ph(iqz,irec2) = stars%rgphs(stars%kv2(1,irec2),stars%kv2(2,irec2),iqz)
            qz = iqz * cell%bmat(3,3)
            VIz(iz,irec2) = VIz(iz,irec2) &
                          + vcons3(irec3) * c_ph(iqz,irec2) * &
                            ( expzqz(iz,iqz) &
                            - qquottrigp(iqz,irec2) * expzqz( nzdh,iqz) * quotz( iz,irec2) &
                            - qquottrigm(iqz,irec2) * expzqz(-nzdh,iqz) * quotz(-iz,irec2) )
          end if
        enddo
      end do
    ! irec2 loop continues


    ! CONTRIBUTION FROM THE VACUUM CHARGE DENSITY

    ! irec2 loop continues
      eta(-nzdh:nzdh,irec2) = quotz(nzdh:-nzdh:-1,irec2) * alphm(irec2,2) &
                            + quotz(-nzdh:nzdh,   irec2) * alphm(irec2,1)
      VIz(-nzdh:nzdh,irec2) = VIz(-nzdh:nzdh,irec2) + vcons2(irec2) * eta(-nzdh:nzdh,irec2)
    ! irec2 loop continues
   
    
    ! INTERPOLATION IN VACUUM REGION

    ! use Lagrange polynomials of order 3 to interpolate the vacuum potential outside I
    ! q, q-1 and q-2 (scaled with +/-1 or +/-0.5) are the factors of the Lagrange basis polynomials
    ! irec2 loop continues
      do ivac = 1, 2
        select case( ivac )
          case( 1 )
            nUpper = nzmax; nLower =  nzdh + 1
          case( 2 )
            nLower = nzmin; nUpper = -nzdh - 1
        end select
        do iz = nLower, nUpper
          ! The periodic continuation of the interstitial potential jumps at the cell edge
          ! z = +-amat(3,3)/2, because the two vacua carry different potentials. Blend the
          ! two sides of that edge with an error-function weight, exactly as in
          ! vgen_coulomb: jm=1 is the near side (vacuum ivac at distance |z|-z1), jm=2 the
          ! periodic image (the other vacuum at distance amat(3,3)-|z|-z1). The weight is
          ! 1 for |z| <= z1, so the film region is untouched, and 1/2 on the edge itself.
          wgtEdge = 0.5 * ( 1.0 + erf( ( cell%amat(3,3) / 2.0 - abs( z(iz) ) ) &
                                     / ( sqrt( 2.0 ) * sigmaEdge ) ) )
          VIz(iz,irec2) = cmplx( 0.0, 0.0 )
          do jm = 1, 2
            if ( jm == 1 ) then
              ivacm = ivac    ; wgt =       wgtEdge
              rz = (                    abs( z(iz) ) - cell%z1 ) / vacuum%delz + 1.0
            else
              ivacm = 3 - ivac; wgt = 1.0 - wgtEdge
              rz = ( cell%amat(3,3) - abs( z(iz) ) - cell%z1 ) / vacuum%delz + 1.0
            end if
            if ( wgt == 0.0 ) cycle
            jvac = min( ivacm, vacuum%nvac )
            jz = rz      ! index of maximal vacuum grid point below z_i
            q = rz - jz  ! factor in Lagrange basis polynomials
            if ( irec2 == 1 ) then
              VIz(iz,irec2) = VIz(iz,irec2) + wgt &
                            * lagrange3( q, VVz(jz,jvac), VVz(jz+1,jvac), VVz(jz+2,jvac) )
            else if ( jz + 2 <= vacuum%nmzxy ) then
              irec2r = irec2
              phas   = cmplx(1.0,0.0)
              ! gather the lower-vacuum value of star irec2 from the upper vacuum
              if ( vacuum%nvac==1 .and. ivacm == 2 ) call stars%map_2nd_vac(vacuum,irec2,irec2r,phas)
              VIz(iz,irec2) = VIz(iz,irec2) + wgt * phas &
                            * lagrange3( q, VVxy(jz,  irec2r,jvac), &
                                            VVxy(jz+1,irec2r,jvac), &
                                            VVxy(jz+2,irec2r,jvac) )
            end if
          end do
        end do
      end do
    end do ! irec2


    ! 1D FOURIER TRANSFORM TO FIND THE COEFFICIENTS V^I(q_xy,q_z)

    ! change the indexing for the subroutine cfft, and split real and imaginary parts
    VIzReal(1:nzmax+1,:) =  real( VIz(0:nzmax,:) ); VIzReal(nzmax+2:nfft,:) =  real( VIz(nzmin:-1,:) )
    VIzImag(1:nzmax+1,:) = aimag( VIz(0:nzmax,:) ); VIzImag(nzmax+2:nfft,:) = aimag( VIz(nzmin:-1,:) )
 
    ! V^I(q_xy,z) = sum_{q_z} V^I(q_xy,q_z) * exp( ImagUnit * q_z * z )
    do irec2 = 1, stars%ng2
      call cfft( VIzReal(:,irec2), VIzImag(:,irec2), nfft, nfft, nfft, -1 )
    ! irec2 loop continues

    ! reorder
      VIqz(0,irec2) = cmplx( VIzReal(1,irec2), VIzImag(1,irec2) )
      do iqz = 1, stars%mx3
        VIqz( iqz,irec2) = cmplx( VIzReal(iqz+1,     irec2), VIzImag(iqz+1,     irec2) )
        VIqz(-iqz,irec2) = cmplx( VIzReal(nfft+1-iqz,irec2), VIzImag(nfft+1-iqz,irec2) )
      end do
   
    ! add the computed components to V^I(q_xy,q_z):
      do iqz= -stars%mx3, stars%mx3
        irec3 = stars%ig(stars%kv2(1,irec2),stars%kv2(2,irec2),iqz)
        if ( irec3 /= 0 ) VIq(irec3) = VIq(irec3) + VIqz(iqz,irec2) * conjg( stars%rgphs(stars%kv2(1,irec2),stars%kv2(2,irec2),iqz) ) &
                                          * partitioning / ( stars%nstr(irec3) / stars%nstr2(irec2) )
      end do
    end do


  end subroutine VYukawaFilmInterstitialVariant2



  subroutine VYukawaModify( stars, vacuum, cell, sym, input, fmpi, atoms, sphhar, noco, nococonv,den, &
                            VYukawa )

    ! This subroutine adds a potential to the previously computed Yukawa
    ! potential to ensure charge neutrality.
    ! The added potential itself is a solution to the modified Helmholtz
    ! equation with constant right-hand side, where the constant is chosen such
    ! that charge neutrality is obtained.
    ! The charge is distributed only over the film region, and we therefore 
    ! solve the differential equation subject to a boundary condition on the 
    ! film surface, in contrast to the basic Yukawa potential above. 

    implicit none

    type(t_stars),      intent(in)    :: stars
    type(t_vacuum),     intent(in)    :: vacuum
    type(t_nococonv),   intent(in)    :: nococonv
    type(t_cell),       intent(in)    :: cell
    type(t_sym),        intent(in)    :: sym
    type(t_input),      intent(in)    :: input
    type(t_mpi),        intent(in)    :: fmpi
    type(t_atoms),      intent(in)    :: atoms
    type(t_sphhar),     intent(in)    :: sphhar
    type(t_noco),       intent(in)    :: noco
    type(t_potden),     intent(inout) :: den
    type(t_potden),     intent(inout) :: VYukawa

    integer                           :: n, lh, irec3, iz, iqz, nfft, nzmax, nzmin, nzdh
    real                              :: q0, qhat, qbar, ldh, partitioning, dh
    real                              :: q(input%jspins), qis(input%jspins), qmt(atoms%ntype,input%jspins),qvac(2,input%jspins), qtot, qistot
    complex                           :: psq(stars%ng3)
    type(t_potden)                    :: VYukawaModification
    real, allocatable                 :: z(:)
    real                              :: VIzReal(3*stars%mx3), VIzImag(3*stars%mx3)
    complex, allocatable              :: VIz(:)
    complex                           :: VIqz(-stars%mx3:stars%mx3)


    ! DEFINITIONS / ALLOCATIONS / INITIALISATIONS

    ! constants:
    dh = cell%z1   ! half the width of the film
    ! indexing of grid points z_i:
    nfft = 3 * stars%mx3   ! number of grid points for Fourier transform
    partitioning = 1. / real( nfft )
    nzmax = nfft / 2           ! index of maximal z below D~/2 
    nzmin = nzmax - nfft + 1   ! index of minimal z above -D~/2
    nzdh = ceiling( dh / cell%amat(3,3) * nfft ) - 1   ! index of maximal z below D/2
    allocate( z(nzmin:nzmax) )
    ! definition of grid points z_i:
    ! indexing: z_0 = 0; positive indices for z > 0; negative indices for z < 0
    do iz = nzmin, nzmax
      z(iz) = cell%amat(3,3) * iz * partitioning
    end do

    ! INTEGRATION OF THE PREVIOUSLY COMPUTED YUKAWA POTENTIAL

    ! initialise VYukawaModification with in-going VYukawa and prepare for integration
    call VYukawaModification%init( stars, atoms, sphhar, vacuum, noco, input%jspins, 4 )
    call VYukawaModification%copyPotDen( VYukawa )
    do n = 1, atoms%ntype
      do lh = 0, sphhar%nlhd    
        VYukawaModification%mt(1:atoms%jri(n),lh,n,1) = VYukawaModification%mt(1:atoms%jri(n),lh,n,1) * atoms%rmsh(1:atoms%jri(n),n) ** 2
      end do
    end do

    ! integrate the potential over the film region
    call timestart("VYukawaModify: integrate_cdn")
    call integrate_cdn( stars,nococonv, atoms, sym, vacuum, input, cell,   VYukawaModification, q, qis, qmt, qvac, qtot, qistot  )
    call timestop("VYukawaModify: integrate_cdn")
    q0 = qtot / cell%area
    ldh = input%preconditioning_param * dh
    qhat = ( q0 / ( 2 * dh ) ) / ( sinh(ldh) / ( ldh * cosh( ldh ) ) - 1 )
    qbar = input%preconditioning_param ** 2 / fpi_const *  qhat

    ! SET UP CONSTANT CHARGE DENSITY

    ! instead of den%pw(1,1) = qbar we directly set the pseudo charge density
    den%mt = 0; den%pw = 0; den%vac = 0   
    do n = 1, atoms%ntype
      den%mt(1:atoms%jri(n),0,n,1) = sfp_const * qbar * atoms%rmsh(1:atoms%jri(n),n) ** 2
    end do
    psq = cmplx(0.0,0.0); psq(1) = qbar

    ! CALCULATE THE INTERSTITIAL POTENTIAL AS A FUNCTION OF z

    ! initialise and calculate out-going modification potential; reuse VYukawaModification
    VYukawaModification%mt = 0; VYukawaModification%pw = 0; VYukawaModification%vac = 0

    allocate( VIz(nzmin:nzmax) )
    VIz = (0.,0.)
    do iz = -nzdh, nzdh
      VIz(iz) = qhat * ( 1 - cosh( input%preconditioning_param * z(iz) ) / cosh( ldh ) ) 
    end do

    ! 1D FOURIER TRANSFORM TO FIND THE 3D-FOURIER COEFFICIENTS

    ! change the indexing for the subroutine cfft, and split real and imaginary parts
    VIzReal(1:nzmax+1) =  real( VIz(0:nzmax) ); VIzReal(nzmax+2:nfft) = real( VIz(nzmin:-1) )
    VIzImag(1:nzmax+1) = aimag( VIz(0:nzmax) ); VIzImag(nzmax+2:nfft) = aimag( VIz(nzmin:-1) )

    call cfft( VIzReal(:), VIzImag(:), nfft, nfft, nfft, -1 )

    ! reorder
    VIqz = 0
    VIqz(0) = cmplx( VIzReal(1), VIzImag(1) )
    do iqz = 1, stars%mx3
      VIqz( iqz) = cmplx( VIzReal(iqz+1     ), VIzImag(iqz+1     ) )
      VIqz(-iqz) = cmplx( VIzReal(nfft+1-iqz), VIzImag(nfft+1-iqz) )
    end do

    ! add the computed components
    do iqz= -stars%mx3, stars%mx3
      irec3 = stars%ig(stars%kv2(1,1),stars%kv2(2,1),iqz)
      if ( irec3 /= 0 ) VYukawaModification%pw(irec3,1) = VYukawaModification%pw(irec3,1) + VIqz(iqz) * partitioning / ( stars%nstr(irec3) / stars%nstr2(1) )
    end do

    ! MUFFIN-TIN POTENTIAL

    call timestart("VYukawaModify: vmts")
    call Vmts( input, fmpi, stars, sphhar, atoms, sym, cell, .FALSE., &
               VYukawaModification, den, 1 )
    call timestop("VYukawaModify: vmts")

    ! APPLYING THE MODIFICATION TO THE YUKAWA POTENTIAL

    call VYukawa%AddPotDen( VYukawa, VYukawaModification )

  end subroutine VYukawaModify



end module m_VYukawaFilm
