!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_fleur
   !! Legacy comment from before reformatting:
   !!
   !! Based on flapw7 (c.l.fu, m.weinert, e.wimmer):
   !! full potential linearized augmented plane wave method for thin
   !! films and superlattices (version 7 ---- general symmetry)
   !! symmetry part       ---  e.wimmer
   !! potential generator ---  c.l.fu,r.podloucky
   !! matrix elements     ---  m.weinert
   !! charge density      ---  c.l.fu
   !!                          c.l.fu        1987
   !!
   !! 2nd variation diagon.  --- r.-q. wu      1992
   !! forces a la Yu et al   --- r.podloucky   1995
   !! full relativistic core --- a.shick       1996
   !! broyden mixing         --- r.pentcheva   1996
   !! gga (pw91, pbe)        --- t.asada       1997
   !! local orbitals         --- p.kurz        1997
   !! automatic symmetry     --- w.hofer       1997
   !! core tails & start     --- r.abt         1998
   !! spin orbit coupling    --- a.shick,x.nie 1998
   !! non-colinear magnet.   --- p.kurz        1999
   !! one-dimensional        --- y.mokrousov   2002
   !! exchange parameters    --- m.lezaic      2004
   !!                            g.bihlmayer, s.bluegel 1999
   USE m_types_forcetheo_extended
   USE m_constants
   USE m_optional
   USE m_cdn_io
   USE m_mixing_history
   USE m_qfix
   USE m_vgen
   USE m_vgen_coulomb
   USE m_writexcstuff
   USE m_eigen
   USE m_secvar_soc
   USE m_fermie
   USE m_cdngen
   USE m_totale
   USE m_potdis
   USE m_mix
   USE m_xmlOutput
   USE m_juDFT_time
   USE m_calc_hybrid
   USE m_rdmft
   USE m_io_hybrid
   USE m_dwigner
   USE m_ylm
   USE m_assign_enpara_potential
   USE m_plot
   USE m_usetup
   USE m_hubbard1_setup
   USE m_writeCFOutput
   USE m_mpi_bc_tool
   USE m_eig66_io
   USE m_writeBasis
   USE m_RelaxSpinAxisMagn
   USE m_dfpt
   USE m_abcoeff_store
   USE m_make_stars
   USE m_dfpt_vefield
   USE m_checkdopall
   USE m_store_load_hybrid
   USE m_wannierlib_main
   USE m_types_moessbauerParams
!$ USE omp_lib
   USE m_judft
   USE m_types_lapw
   USE m_types_enpara
   USE m_types_field
   USE m_types_fleurinput
   USE m_types_forcetheo
   USE m_types_greensf
   USE m_types_hub1data
   USE m_types_hybdat
   USE m_types_input
   USE m_types_mpdata
   USE m_types_mpi
   USE m_types_nococonv
   USE m_types_potden
   USE m_types_misc
   USE m_types_sliceplot
   USE m_types_sphhar
   USE m_types_stars
   USE m_types_xcpot
   USE m_types_xcpot_inbuild
#ifdef CPP_MPI
   USE mpi
#endif
   implicit none
   PRIVATE
   PUBLIC :: fleur_execute

CONTAINS
   SUBROUTINE fleur_execute(fmpi, fi, sphhar, stars, nococonv, forcetheo, enpara, results, &
                            xcpot, hybdat, mpdata)
      !! This routine is the main program of the FLEUR code.

      !For vTot1 efield WIP


      TYPE(t_mpi),        INTENT(INOUT) :: fmpi
      TYPE(t_fleurinput), INTENT(IN)    :: fi
      CLASS(t_xcpot),     INTENT(IN)    :: xcpot
      TYPE(t_sphhar),     INTENT(IN)    :: sphhar
      TYPE(t_stars),      INTENT(IN)    :: stars
      TYPE(t_nococonv),   INTENT(INOUT) :: nococonv
      TYPE(t_results),    INTENT(INOUT) :: results

      CLASS(t_forcetheo), INTENT(INOUT) :: forcetheo
      TYPE(t_enpara),     INTENT(INOUT) :: enpara
      TYPE(t_hybdat),     INTENT(INOUT) :: hybdat
      TYPE(t_mpdata),     INTENT(INOUT) :: mpdata

      ! TODO: This is just fi%input with neig=2*neig and should be refactored out.
      TYPE(t_input) :: input_soc
      ! fi%input with l_f switched off in iterations without force evaluation
      TYPE(t_input) :: input_iter

      TYPE(t_field)    :: field2
      TYPE(t_potden)   :: vTot, vx, vCoul, vxc, exc, vTau
      TYPE(t_potden)   :: inDen, outDen, EnergyDen, sliceDen,coreden
      TYPE(t_potden)   :: kinEDout ! MetaGGA: output kinetic energy density; EnergyDen holds the input one
      TYPE(t_hub1data) :: hub1data
      TYPE(t_moessbauerParams) :: moessbauerParams

      TYPE(t_greensf), ALLOCATABLE :: greensFunction(:)
      TYPE(t_log_message)  :: log
      CLASS(t_xcpot),allocatable::xcpot_iter

      INTEGER :: eig_id, archiveType, num_threads
      INTEGER :: iter, iterHF, i, n, i_gf
      INTEGER :: wannierspin
      LOGICAL :: l_opti, l_cont, l_qfix, l_real, l_olap, l_error, l_dummy
      LOGICAL :: l_lastIter, l_writehistory, l_exist, l_useAuxGGA, l_forceIter
      CHARACTER(len=:), ALLOCATABLE :: scf_status
      REAL    :: fix, sfscale, rdummy, tempDistance
      REAL    :: mmpmatDistancePrev, occDistancePrev
      REAL    :: iterRuntime
      INTEGER :: tempI, tempK, tempJSP

#ifdef CPP_MPI
      INTEGER :: ierr
#endif

      ! Check, whether we already have a suitable density file and if not,
      ! generate a starting density.
      CALL optional(fmpi, fi%atoms, sphhar, fi%vacuum, stars, fi%input, &
                    fi%sym, fi%cell, fi%field, fi%sliceplot, xcpot, fi%noco)

      iter = 0
      iterHF = 0
      l_cont = (iter < fi%input%itmax)

      ! Read in last Hubbard 1 distances
      l_error = .TRUE.
      IF (fi%atoms%n_hia>0 .AND. fmpi%irank==0) CALL readPrevmmpDistances(mmpmatDistancePrev,occDistancePrev,l_error)

      CALL hub1data%init(fi%atoms, fi%input, fi%hub1inp, fmpi, mmpmatDistancePrev, occDistancePrev, l_error)
      CALL hub1data%mpi_bc(fmpi%mpi_comm)

      IF(fi%atoms%n_hia>0 .AND. .NOT.l_error .AND. .NOT.fi%hub1inp%l_forceHIAiteration) THEN
         !Set the current HIA distance to the read in value
         !Prevents too many HIA iterations after restart
         results%last_mmpmatDistance = mmpmatDistancePrev
         results%last_occDistance = occDistancePrev
      END IF
      CALL mpi_bc(results%last_mmpmatDistance,0,fmpi%mpi_comm)
      CALL mpi_bc(results%last_occDistance,0,fmpi%mpi_comm)

      IF (fmpi%irank==0) CALL openXMLElementNoAttributes('scfLoop')

      ! Initialize (and load) the input density inDen
      CALL timestart("Load inDen")

      ! Warning on strange choice of switches before starting density is generated.
      IF (fi%input%l_onlyMtStDen .AND. .NOT. ANY(fi%noco%l_unrestrictMT)) THEN
         CALL juDFT_warn("l_onlyMtStDen='T' and l_mtNocoPot='F' makes no sense.", calledby='types_input')
      END IF

      CALL inDen%init(stars, fi%atoms, sphhar, fi%vacuum, fi%noco, fi%input%jspins, POTDEN_TYPE_DEN)

      archiveType = CDN_ARCHIVE_TYPE_CDN1_const
      IF (fi%noco%l_noco) archiveType = CDN_ARCHIVE_TYPE_NOCO_const
      IF (ANY(fi%noco%l_unrestrictMT)) archiveType = CDN_ARCHIVE_TYPE_FFN_const

      IF (fmpi%irank==0) CALL readDensity(stars, fi%noco, fi%vacuum, fi%atoms, fi%cell, sphhar, &
                                              fi%input, fi%sym, archiveType, CDN_INPUT_DEN_const, 0, &
                                              results%ef, results%last_distance, l_qfix, inDen,b_constr=nococonv%b_con)
      ! Reject the MetaGGA cases that are not implemented, before a long run rather than after.
      ! pwden_kinEnergyDen reads only the first spinor block of zMat and the MT kinetic energy
      ! density is built from denmatrix(jspin,jspin) only, so noco would give a wrong tau.
      IF (xcpot%is_MetaGGA().AND.fi%noco%l_noco) &
         CALL judft_error("MetaGGA is not implemented for non-collinear magnetism", calledby="fleur")
      ! tau is never computed in the vacuum: EnergyDen%vac is allocated and zeroed but never
      ! written, vacden has no tau path, and vvac_xc takes no tau argument. The vacuum would
      ! therefore silently get the auxiliary GGA (or abort inside eval_vxc without one).
      IF (xcpot%is_MetaGGA().AND.fi%input%film) &
         CALL judft_error("MetaGGA is not implemented for film geometries (no tau in the vacuum)", &
                          calledby="fleur", hint="Use a bulk geometry, or a non-MetaGGA functional.")
      ! The core tau is built from the core states inside the spheres only, so a frozen core
      ! or core tails in the interstitial would leave tau inconsistent with the core density.
      IF (xcpot%is_MetaGGA().AND.fi%input%frcor) &
         CALL judft_error("MetaGGA is not implemented with a frozen core", calledby="fleur", &
                          hint="Set /calculationSetup/coreElectrons/@frcor to F.")
      IF (xcpot%is_MetaGGA().AND.fi%input%ctail) &
         CALL judft_error("MetaGGA is not implemented with core tails in the interstitial", calledby="fleur", &
                          hint="Set /calculationSetup/coreElectrons/@ctail to F.")
      ! Core and valence states see different potentials, and the force code has no V_tau terms
      IF (xcpot%is_MetaGGA().AND.fi%input%l_f) &
         CALL judft_error("Forces are not implemented for MetaGGA functionals", calledby="fleur", &
                          hint="Set /calculationSetup/geometryOptimization/@l_f to F.")
      ! Radial basis functions and core states are generated with the auxiliary GGA
      IF (xcpot%needs_MetaGGA_ham().AND..NOT.xcpot%has_aux_gga()) &
         CALL judft_error("A MetaGGA needs an auxiliary GGA for the radial basis and the core states", &
                          calledby="fleur", hint='Add e.g. <AuxGGA exchange="117" correlation="130"/> '// &
                          '(RPBE, recommended for SCAN and TPSS) to the xcFunctional element.')

                                              ! Load persisted kinetic energy density for MetaGGA (if available)
      IF (xcpot%is_MetaGGA()) THEN
         CALL EnergyDen%init(stars, fi%atoms, sphhar, fi%vacuum, fi%noco, fi%input%jspins, POTDEN_TYPE_EnergyDen)
         IF (fmpi%irank==0) THEN
            INQUIRE(FILE='kinED.hdf', EXIST=l_dummy)
            INQUIRE(FILE='kinED', EXIST=l_exist)
            IF (l_dummy .OR. l_exist) THEN
               CALL readDensity(stars, fi%noco, fi%vacuum, fi%atoms, fi%cell, sphhar, &
                             fi%input, fi%sym, CDN_ARCHIVE_TYPE_CDN_const, CDN_INPUT_DEN_const, &
                             0, rdummy, rdummy, l_dummy, EnergyDen, inFilename='kinED')
            ELSE 
               EnergyDen%pw(1,:)=kinEnergyDenMarker_const ! very negative value: not loaded
            ENDIF
         ENDIF   
         CALL EnergyDen%distribute(fmpi%mpi_comm)
      END IF
      call mpi_bc(results%last_distance, 0, fmpi%mpi_comm)

      !IF (fi%noco%l_alignMT .AND. fmpi%irank .EQ. 0) THEN
         !CALL initRelax(fi%noco, nococonv, fi%atoms, fi%input, fi%vacuum, sphhar, stars, fi%sym,   fi%cell, inDen)
         !CALL doRelax(fi%vacuum, sphhar, stars, fi%sym,   fi%cell, fi%noco, nococonv, fi%input, fi%atoms, inDen)
      !END IF

      CALL timestart("Qfix main")
      CALL qfix(fmpi, stars,nococonv, fi%atoms, fi%sym, fi%vacuum, sphhar, fi%input, fi%cell, fi%field, inDen, fi%noco%l_noco, .FALSE., .FALSE., .FALSE., fix)
      !CALL magMoms(fi%input,fi%atoms,fi%noco,nococonv,den=inDen)
      CALL timestop("Qfix main")

      IF (fmpi%irank==0) THEN
         CALL writeDensity(stars, fi%noco, fi%vacuum, fi%atoms, fi%cell, sphhar, fi%input, fi%sym,   archiveType, CDN_INPUT_DEN_const, &
                           0, -1.0, results%ef, results%last_mmpmatDistance, results%last_occDistance, .FALSE., inDen)
      END IF

      IF (ANY(fi%noco%l_alignMT)) CALL toLocalSpinFrame(fmpi, fi%vacuum, sphhar, stars, fi%sym, fi%cell, &
                                                        fi%noco, nococonv, fi%input, fi%atoms, .TRUE., inDen, .TRUE.)
      CALL timestop("Load inDen")

      ! Initialize potentials
      CALL timestart("Initialize potentials")
      CALL vTot%init(stars,  fi%atoms, sphhar, fi%vacuum, fi%noco, fi%input%jspins, POTDEN_TYPE_POTTOT)
      CALL vCoul%init(stars, fi%atoms, sphhar, fi%vacuum, fi%noco, fi%input%jspins, POTDEN_TYPE_POTCOUL)
      CALL vx%init(stars,    fi%atoms, sphhar, fi%vacuum, fi%noco, fi%input%jspins, POTDEN_TYPE_POTTOT)
      CALL vxc%init(stars,   fi%atoms, sphhar, fi%vacuum, fi%noco, fi%input%jspins, POTDEN_TYPE_POTTOT)
      CALL exc%init(stars,   fi%atoms, sphhar, fi%vacuum, fi%noco, fi%input%jspins, POTDEN_TYPE_POTTOT)
      ! V_tau for MetaGGA: stores dE_xc/d(tau) in lattice harmonics / star coefficients
      CALL timestop("Initialize potentials")

      ! Initialize Green's function
      CALL timestart("Initialize GF")
      ALLOCATE (greensFunction(MAX(1, fi%gfinp%n)))
      IF (fi%gfinp%n > 0) THEN
         DO i_gf = 1, fi%gfinp%n
            CALL greensFunction(i_gf)%init(fi%gfinp%elem(i_gf), fi%gfinp, fi%atoms, fi%input, nkpt=fi%kpts%nkpt)
         END DO
      END IF
      CALL timestop("Initialize GF")

      ! Open/allocate eigenvector storage
      CALL timestart("Open/allocate eigenvector storage")
      IF (fi%noco%l_soc .AND. .NOT.fi%noco%l_noco .AND. &
          (fi%wannierlib%l_wannierize .OR. fi%input%l_f)) THEN
         ! Weed up and down spinor components for SOC MLWFs and for forces.
         ! When jspins=1 Fleur usually writes only the up-spinor into the eig-file.
         ! Make sure we always get up and down spinors when SOC=true.
         wannierspin = 2
      ELSE
         wannierspin = fi%input%jspins
      END IF

      l_olap = fi%hybinp%l_hybrid .OR. fi%input%l_rdmft
      eig_id = open_eig(fmpi%mpi_comm, lapw_dim_nbasfcn, fi%input%neig, fi%kpts%nkpt, wannierspin, fi%noco%l_noco, &
                        .NOT.fi%INPUT%eig66(1), fi%input%l_real, fi%noco%l_soc, fi%INPUT%eig66(1), l_olap, fmpi%n_size)
      
      ! The hybrid implementation doesn't use spinors. In the case of SOC calculations, a separate eig file has to be created
      ! It contains those eigenvalues/vectors found in the 'eigen' subroutine
      IF (fi%noco%l_soc .AND. fi%hybinp%l_hybrid) THEN
         hybdat%eig_id = open_eig(fmpi%mpi_comm, lapw_dim_nbasfcn, fi%input%neig, fi%kpts%nkpt, wannierspin, fi%noco%l_noco, &
         .NOT.fi%INPUT%eig66(1), fi%input%l_real, .FALSE., fi%INPUT%eig66(1), l_olap, fmpi%n_size)
      ELSE
         hybdat%eig_id = eig_id
      ENDIF
 
      call abcoeff_store_init(fi%input, fi%noco, fi%kpts, fi%atoms)

      CALL timestop("Open/allocate eigenvector storage")

      ! Perform some pre-scf-loop checks (start)
      CALL timestart("Pre-scf sanity check")
      IF (fi%input%gw .EQ. 2) THEN
         IF (ABS(results%last_distance).GT.fi%input%mindistance) THEN
            CALL juDFT_warn('Performing spex="2" step without a selfconsistent density!')
         END IF
      END IF
      CALL timestop("Pre-scf sanity check")

      ! Start the scf loop.
      l_lastIter = .FALSE.
      l_writehistory = .FALSE.
      scfloop: DO WHILE (l_cont)
         iterRuntime = cputime()
         iter = iter + 1
         l_lastIter = l_lastIter.OR.(iter.EQ.fi%input%itmax)
         hub1data%overallIteration = hub1data%overallIteration + 1

         IF (fmpi%irank==0) CALL openXMLElementFormPoly('iteration', (/'numberForCurrentRun', 'overallNumber      '/), &
                                                        (/iter, inden%iter/), RESHAPE((/19, 13, 5, 5/), (/2, 2/)))

         ! TODO: What is commented out here and should it perhaps be removed?

! !$       !+t3e
! !$       IF (fi%input%alpha.LT.10.0) THEN
! !$
! !$          IF (iter.GT.1) THEN
! !$             fi%input%alpha = fi%input%alpha - NINT(fi%input%alpha)
! !$          END IF

         !CALL resetIterationDependentTimers()

         CALL timestart("Iteration")
         IF (fmpi%irank==0) THEN
            WRITE (oUnit, FMT=8100) iter
8100        FORMAT(/, 10x, '   iter=  ', i5)
         END IF !fmpi%irank==0

         ! Forces only from a nearly converged density or in the last iteration; distance < 0 means unknown
         l_forceIter = fi%input%l_f .AND. (l_lastIter .OR. (results%last_distance >= 0.0 .AND. &
                                                           results%last_distance < fi%input%mindistance))
         input_iter = fi%input
         input_iter%l_f = l_forceIter
         IF (fi%input%l_f .AND. .NOT.l_forceIter .AND. fmpi%irank==0) THEN
            WRITE (oUnit, "(a,f14.8,a,f14.8,a)") " Forces not evaluated: last distance", results%last_distance, &
                                                 " (unknown if < 0) not below minDistance", fi%input%mindistance, " me/bohr^3"
         END IF

         l_useAuxGGA = .FALSE.
         ! create_from_aux aborts without an <AuxGGA> element, so only take this path when one
         ! is actually configured (l_bj makes is_MetaGGA() true without implying an aux GGA).
         IF (xcpot%is_MetaGGA().AND.xcpot%has_aux_gga()) THEN
            IF (real(EnergyDen%pw(1,1)) < kinEnergyDenUnset_const) l_useAuxGGA = .TRUE.
         ENDIF
         if (l_useAuxGGA) then
            ! In the first iteration, we do not have a valid kinetic energy density, so we use an auxiliary GGA potential for the XC part.
            CALL xcpot%create_from_aux(xcpot_iter)
            print *,"Using auxiliary GGA potential for the first iteration of MetaGGA calculation."
         else
            xcpot_iter = xcpot
         endif
         CALL inDen%distribute(fmpi%mpi_comm)
         CALL nococonv%mpi_bc(fmpi%mpi_comm)

         ! Plot the input density if specified
         IF (fi%sliceplot%iplot .NE. 0) THEN
            IF (.NOT.fi%sliceplot%slice) THEN
               CALL makeplots(stars, fi%atoms, sphhar, fi%vacuum, fi%input, fmpi, fi%sym, fi%cell, &
                              fi%noco, nococonv, inDen, PLOT_INPDEN, fi%sliceplot)
               IF (xcpot%is_MetaGGA()) THEN
                  ! Only plot the kinetic energy density once it actually holds one; the test
                  ! used to be inverted and plotted the "not set" sentinel instead.
                  if (real(EnergyDen%pw(1,1)) > kinEnergyDenUnset_const) &
                     CALL makeplots(stars, fi%atoms, sphhar, fi%vacuum, fi%input, fmpi, fi%sym, fi%cell, &
                                    fi%noco, nococonv, EnergyDen, PLOT_ENERGYDEN, fi%sliceplot)
               ENDIF
                                 
            ELSE
               CALL sliceDen%init(stars, fi%atoms, sphhar, fi%vacuum, fi%noco, fi%input%jspins, POTDEN_TYPE_DEN)
               IF (fmpi%irank .EQ. 0) CALL readDensity(stars, fi%noco, fi%vacuum, fi%atoms, fi%cell, sphhar, &
                                                       fi%input, fi%sym,  archiveType, &
                                                       CDN_INPUT_DEN_const, 0, rdummy, tempDistance, l_dummy, sliceDen, inFilename='cdn_slice')
               CALL sliceden%distribute(fmpi%mpi_comm)
               call nococonv%mpi_bc(fmpi%mpi_comm)
               CALL makeplots(stars, fi%atoms, sphhar, fi%vacuum, fi%input, fmpi,   fi%sym, fi%cell, &
                              fi%noco, nococonv, sliceDen, PLOT_INPDEN, fi%sliceplot)
            END IF
            IF (fi%sliceplot%iplot .EQ. 2) THEN
               ! Collective stop: all ranks call juDFT_end so it does a clean
               ! MPI_BARRIER+MPI_FINALIZE instead of a single-rank MPI_ABORT.
               CALL juDFT_end("Stopped self consistency loop after plots have been generated.", fmpi%irank)
            END IF
         END IF

         !HF
         IF (fi%hybinp%l_hybrid) THEN
            hybdat%l_calhf = (results%last_distance >= 0.0) .AND. (results%last_distance < fi%input%minDistance)
            SELECT TYPE (xcpot_iter)
            TYPE IS (t_xcpot_inbuild)
               CALL calc_hybrid(fi, mpdata, hybdat, fmpi, nococonv, stars, enpara, &
                                hybdat%results, xcpot_iter, vTot, iter, iterHF)
            END SELECT

#ifdef CPP_MPI
            CALL MPI_Barrier(fmpi%mpi_comm, ierr)
#endif
            IF (hybdat%l_calhf) THEN
               CALL mixing_history_reset(fmpi)
               iter = 0
            END IF
         END IF

         ! Optionally scale up the magnetization density before the potential calculation.
         IF (ANY(fi%noco%l_unrestrictMT).AND.fi%noco%l_scaleMag) THEN
            sfscale = fi%noco%mag_scale
            CALL inDen%SpinsToChargeAndMagnetisation()
            inDen%mt(:, 0:, :, 2:4) = sfscale*inDen%mt(:, 0:, :, 2:4)
            inDen%pw(:, 2:3) = sfscale*inDen%pw(:, 2:3)
            inDen%vac(:, :, :, 2:3) = sfscale*inDen%vac(:, :, :, 2:3)
            CALL inDen%ChargeAndMagnetisationToSpins()
         END IF

         CALL timestart("generation of potential")
         CALL moessbauerParams%init(fi%input, fi%noco, fi%atoms)
         ! xcpot_iter, not xcpot: in the bootstrap iteration this is the auxiliary GGA, so the
         ! XC potential is built from the same functional that eigen and totale then use,
         ! instead of evaluating the MetaGGA against a kinetic energy density that does not
         ! exist yet.
         CALL vgen(hybdat, fi%field, input_iter, xcpot_iter, fi%atoms, sphhar, stars, fi%vacuum, fi%sym, &
                   fi%cell,   fi%sliceplot, fmpi, results, fi%noco, nococonv, EnergyDen, inDen, vTot, vx, vCoul, vxc, exc, vTau, &
                   moessbauerParams)
         CALL timestop("generation of potential")

     
         ! Scale the magnetization back.
         IF (ANY(fi%noco%l_unrestrictMT).AND.fi%noco%l_scaleMag) THEN
            CALL inDen%SpinsToChargeAndMagnetisation()
            inDen%mt(:, 0:, :, 2:4) = inDen%mt(:, 0:, :, 2:4)/sfscale
            inDen%pw(:, 2:3) = inDen%pw(:, 2:3)/sfscale
            inDen%vac(:, :, :, 2:3) = inDen%vac(:, :, :, 2:3)/sfscale
            CALL inDen%ChargeAndMagnetisationToSpins()
         END IF

         ! Set up HIA stuff.
         IF (hub1data%l_runthisiter .AND. fi%atoms%n_hia > 0) THEN
            DO i_gf = 1, fi%gfinp%n
               CALL greensFunction(i_gf)%mpi_bc(fmpi%mpi_comm)
            END DO
            IF (ALL(greensFunction(fi%gfinp%hiaElem)%l_calc)) THEN
               hub1data%iter = hub1data%iter + 1
               CALL hubbard1_setup(fi%atoms, fi%cell, fi%gfinp, fi%hub1inp, fi%input, fmpi, fi%noco, fi%kpts, sphhar, fi%sym, nococonv, vTot, &
                                   greensFunction(fi%gfinp%hiaElem), hub1data, results, inDen)
            ELSE
               IF (fmpi%irank .EQ. 0) WRITE (*, *) 'Not all Greens Functions available: Running additional iteration'
               hub1data%l_runthisiter = .FALSE. !To prevent problems in mixing later on
            END IF
         END IF

         ! Set up DFT+U stuff.
         IF (fi%atoms%n_u + fi%atoms%n_hia > 0) THEN
            CALL u_setup(fi%atoms, fi%input, fi%noco, fmpi, hub1data, inDen, vTot, results)
         END IF

#ifdef CPP_MPI
         CALL MPI_BARRIER(fmpi%mpi_comm, ierr)
#endif

         CALL forcetheo%start(vtot, fmpi%irank==0)
         forcetheoloop: DO WHILE (forcetheo%next_job(fmpi,l_lastIter, fi%atoms, fi%noco, nococonv))

            call abcoeff_store_free() !Use new abcoeffs 

            CALL timestart("H generation and diagonalization (total)")

            CALL timestart("eigen")

            CALL timestart("Updating energy parameters")
            CALL assign_enpara_potential(enpara, fmpi, fi%atoms, fi%input, vToT, &
                                        xcpot_iter, vxc, inDen, sphhar, fi%sym, stars, &
                                        fi%vacuum, fi%noco, EnergyDen)
            CALL enpara%update(fmpi, fi%atoms, fi%vacuum, fi%input, vToT, hub1data)
            CALL timestop("Updating energy parameters")

            IF (fi%hybinp%l_hybrid) hybdat%results%te_hfex%valence = 0.0

            IF (.NOT. fi%input%eig66(1)) THEN
               CALL eigen(fi, fmpi, stars, sphhar, xcpot_iter, forcetheo, enpara, nococonv,  &
                          hybdat, iter, eig_id, results, inDen, vToT, vx, hub1data, vTau=vTau)
            END IF
            ! TODO: What is commented out here and should it perhaps be removed?
! !$          eig_idList(pc) = eig_id
            CALL timestop("eigen")

            ! Add all HF contributions to the total energy
            IF( fi%input%jspins .EQ. 1 .AND. fi%hybinp%l_hybrid ) THEN
               hybdat%results%te_hfex%valence = 2*hybdat%results%te_hfex%valence
               IF(hybdat%l_calhf) hybdat%results%te_hfex%core = 2*hybdat%results%te_hfex%core
            END IF
            ! Send all result of local total energies to the r ! TODO: Is half the comment missing?
            IF (fi%hybinp%l_hybrid) THEN
               results%te_hfex=hybdat%results%te_hfex
#ifdef CPP_MPI
               CALL fmpi%set_root_comm()
               IF (fmpi%n_rank==0) THEN
                  IF (fmpi%irank==0) THEN
                     CALL MPI_Reduce(MPI_IN_PLACE, results%te_hfex%valence, 1, MPI_REAL8, MPI_SUM, 0, fmpi%root_comm, ierr)
                  ELSE
                     CALL MPI_Reduce(results%te_hfex%valence, MPI_IN_PLACE, 1, MPI_REAL8, MPI_SUM, 0, fmpi%root_comm, ierr)
                  END IF
               END IF
#endif
            END IF
            
            CALL timestart("2nd variation SOC")
            IF (fi%noco%l_soc .AND. .NOT. fi%noco%l_noco .AND. .NOT. fi%INPUT%eig66(1)) THEN
               IF (fi%hybinp%l_hybrid) hybdat%results = results !Store old eigenvalues for later call to fermie
               CALL secvar_soc(eig_id, fmpi, nococonv, vTot, enpara, fi, results)
            ENDIF
            CALL timestop("2nd variation SOC")
            CALL timestop("H generation and diagonalization (total)")

#ifdef CPP_MPI
            CALL MPI_BARRIER(fmpi%mpi_comm, ierr)
#endif

            ! Fermi level and occupancies
            input_soc = input_iter
            IF (fi%noco%l_soc .AND. (.NOT. fi%noco%l_noco)) input_soc%neig = 2*fi%input%neig
            

            IF (fi%input%gw>0) THEN
               IF (fmpi%irank==0) THEN
                  CALL writeBasis(input_soc, fi%noco, nococonv, fi%kpts, fi%atoms, fi%sym, fi%cell, enpara, &
                                  hub1data, vTot, vCoul, vx, fmpi, results, eig_id, sphhar, stars, fi%vacuum)
               END IF
               IF (fi%input%gw==2) THEN
                  CALL juDFT_end("SPEX data written. Fleur ends.", fmpi%irank)
               END IF
            END IF


            CALL timestart("determination of fermi energy")

            CALL fermie(eig_id, fmpi, fi%kpts, input_soc, fi%noco, enpara%epara_min, fi%cell, results)
            
            IF (fi%noco%l_soc .AND. (.NOT. fi%noco%l_noco) .AND. fi%hybinp%l_hybrid) THEN
               CALL fermie(hybdat%eig_id, fmpi, fi%kpts, fi%input, fi%noco, enpara%epara_min, fi%cell, hybdat%results)
            else
               IF (fi%hybinp%l_hybrid) hybdat%results = results
            endif   
            IF (fi%hybinp%l_hybrid) CALL store_state_weights_hybrid(fi, fmpi, results)
#ifdef CPP_MPI
            CALL MPI_BCAST(results%ef, 1, MPI_DOUBLE_PRECISION, 0, fmpi%mpi_comm, ierr)
            CALL MPI_BCAST(results%w_iks, SIZE(results%w_iks), MPI_DOUBLE_PRECISION, 0, fmpi%mpi_comm, ierr)
            if (fi%hybinp%l_hybrid) then 
               CALL MPI_BCAST(hybdat%results%ef, 1, MPI_DOUBLE_PRECISION, 0, fmpi%mpi_comm, ierr)
               CALL MPI_BCAST(hybdat%results%w_iks, SIZE(hybdat%results%w_iks), MPI_DOUBLE_PRECISION, 0, fmpi%mpi_comm, ierr)
            endif   
#endif            
            CALL timestop("determination of fermi energy")

            IF (fi%wannierlib%l_wannierize) THEN
               CALL timestart("wannierlib")
               CALL wannierlib_main(fi%wannierlib, fi%atoms, fi%cell, input_soc, fi%kpts, fi%sym, fi%noco, nococonv, stars, enpara, fmpi, &
                                    vTot, results, eig_id, fi%vacuum, sphhar)
               CALL timestop("wannierlib")
               IF (.NOT. fi%dfpt%l_dfpt) CALL juDFT_end("Wannierization done. Fleur ends.", fmpi%irank)
            END IF

            !ENDIF


            IF (forcetheo%eval(eig_id, fi%atoms, fi%kpts, fi%sym, fi%cell, fi%noco, nococonv, input_soc, fmpi,   enpara, vToT, results)) THEN
               CYCLE forcetheoloop
            END IF

            ! Check if the greensFunction have to be calculated
            IF (fi%gfinp%n > 0) THEN
               DO i_gf = 1, fi%gfinp%n
                  ! Either the set distance has been reached (or is negative)
                  greensFunction(i_gf)%l_calc = (results%last_distance >= 0.0 .AND. &
                                                 results%last_distance < fi%gfinp%minCalcDistance) &
                                                .OR. fi%gfinp%minCalcDistance < 0.0 & !No minCalcDistance distance set
                                                .OR. iter == fi%input%itmax !Maximum iteration  reached
                  ! or we are in the first iteration for Hubbard 1
                  IF (fi%atoms%n_hia > 0) THEN
                     greensFunction(i_gf)%l_calc = greensFunction(i_gf)%l_calc .OR. (iter == 1 .AND. (hub1data%iter == 0 &
                                                                                                      .AND. ALL(ABS(vTot%mmpMat(:, :, fi%atoms%n_u + 1:fi%atoms%n_u + fi%atoms%n_hia, :)) .LT. 1e-12)))
                  END IF
               END DO
            END IF

            ! charge density generation
            CALL timestart("generation of new charge density (total)")
            CALL outDen%init(stars, fi%atoms, sphhar, fi%vacuum, fi%noco, fi%input%jspins, POTDEN_TYPE_DEN)
            outDen%iter = inDen%iter
            CALL cdngen(eig_id, fmpi, input_soc, fi%xas, fi%banddos, fi%sliceplot, fi%vacuum, &
                        fi%kpts, fi%atoms, sphhar, stars, fi%sym, fi%gfinp, fi%hub1inp, &
                        enpara, fi%cell, fi%field, fi%noco, nococonv, vTot, results,   fi%corespecinput, &
                        archiveType, xcpot, outDen, kinEDout, coreden,greensFunction, hub1data,vxc,exc,&
                        moessbauerParams, vTau=vTau)
            ! The density matrix for DFT+Hubbard1 only changes in hubbard1_setup and is kept constant otherwise
            outDen%mmpMat(:, :, fi%atoms%n_u + 1:fi%atoms%n_u + fi%atoms%n_hia, :) = inDen%mmpMat(:, :, fi%atoms%n_u + 1:fi%atoms%n_u + fi%atoms%n_hia, :)

            IF (fi%sliceplot%iplot/=0) THEN
               ! Plot the full output density.
               CALL makeplots(stars, fi%atoms, sphhar, fi%vacuum, fi%input, fmpi, fi%sym, fi%cell, &
                              fi%noco, nococonv, outDen, PLOT_OUTDEN_Y_CORE, fi%sliceplot)

               IF ((fi%sliceplot%iplot .NE. 0) .AND. (fi%sliceplot%iplot .LT. 64) .AND. (MODULO(fi%sliceplot%iplot, 2) .NE. 1)) THEN
                  ! Collective stop (see above): pass fmpi%irank so all ranks finalize cleanly.
                  CALL juDFT_end("Stopped self consistency loop after plots have been generated.", fmpi%irank)
               END IF
            END IF

            IF (fi%input%l_rdmft) THEN
               SELECT TYPE (xcpot_iter)
               TYPE IS (t_xcpot_inbuild)
                  CALL rdmft(eig_id, fmpi, fi, enpara, stars, &
                             sphhar, vTot, vCoul, nococonv, xcpot_iter, mpdata, hybdat, &
                             results, archiveType, outDen)
               END SELECT
            END IF

#ifdef CPP_MPI
            CALL MPI_BCAST(enpara%evac, SIZE(enpara%evac), MPI_DOUBLE_PRECISION, 0, fmpi%mpi_comm, ierr)
            CALL MPI_BCAST(enpara%evac0, SIZE(enpara%evac0), MPI_DOUBLE_PRECISION, 0, fmpi%mpi_comm, ierr)
            CALL MPI_BCAST(enpara%el0, SIZE(enpara%el0), MPI_DOUBLE_PRECISION, 0, fmpi%mpi_comm, ierr)
            CALL MPI_BCAST(enpara%ello0, SIZE(enpara%ello0), MPI_DOUBLE_PRECISION, 0, fmpi%mpi_comm, ierr)

            ! TODO: This might be broken at the moment. Fix!
            !IF (fi%noco%l_noco) THEN
            !   DO n = 1, fi%atoms%ntype
            !      IF (fi%noco%l_relax(n)) THEN
            !         CALL MPI_BCAST(nococonv%alph(n), 1, MPI_DOUBLE_PRECISION, 0, fmpi%mpi_comm, ierr)
            !         CALL MPI_BCAST(nococonv%beta(n), 1, MPI_DOUBLE_PRECISION, 0, fmpi%mpi_comm, ierr)
            !      END IF
            !   END DO
            !   IF (any(fi%noco%l_constrained)) THEN
            !      CALL MPI_BCAST(nococonv%b_con, SIZE(nococonv%b_con), MPI_DOUBLE_PRECISION, 0, fmpi%mpi_comm, ierr)
            !   END IF
            !END IF
#endif
            CALL timestop("generation of new charge density (total)")

            IF (fi%dfpt%l_dfpt) THEN
               ! Sideline the actual scf loop for a phonon calculation.
               ! It is assumed that the density was converged beforehand.
                CALL timestop("Iteration")
                CALL timestart("DFPT")
                CALL dfpt(fi, sphhar, stars, nococonv, fi%kpts, fmpi, results, enpara, outDen, vTot, vxc, eig_id, xcpot, hybdat, mpdata, forcetheo)
                CALL timestop("DFPT")
                CALL juDFT_end("DFPT calculation finished.",fmpi%irank)
            END IF

            !CRYSTAL FIELD OUTPUT
            IF(ANY(fi%atoms%l_outputCFpot(:)).OR.ANY(fi%atoms%l_outputCFcdn(:))) THEN
               CALL hub1data%mpi_bc(fmpi%mpi_comm)
               CALL writeCFOutput(fi,stars,hybdat,sphhar,xcpot_iter,EnergyDen,outDen,hub1data,nococonv,enpara,fmpi)
               CALL juDFT_end("Crystal Field Output written",fmpi%irank)
            END IF

            ! TODO: What is commented out here and should it perhaps be removed?
! !$             !----> output potential and potential difference
! !$             IF (disp) THEN
! !$                reap = .FALSE.
! !$                CALL timestart("generation of potential (total)")
! !$                CALL vgen(fi%hybinp,reap,fi%input,xcpot_iter, fi%atoms,sphhar,stars,fi%vacuum,fi%sym,&
! !$                     fi%cell, fi%sliceplot,fmpi, results,fi%noco,outDen,inDenRot,vTot,vx,vCoul)
! !$                CALL timestop("generation of potential (total)")
! !$
! !$                CALL potdis(stars,fi%vacuum,fi%atoms,sphhar, fi%input,fi%cell,fi%sym)
! !$             END IF

            CALL moessbauerParams%printAll(fmpi, fi%atoms)

            ! total energy
            CALL timestart('determination of total energy')
            CALL totale(fmpi, fi%atoms, sphhar, stars, fi%vacuum, fi%sym, input_iter, fi%noco, fi%cell,   &
                        xcpot_iter, hybdat, vTot, vCoul, iter, inDen, results)
            CALL timestop('determination of total energy')
         END DO forcetheoloop

         CALL forcetheo%postprocess(fi,results,fmpi)

         CALL enpara%mix(fmpi%mpi_comm, fi%atoms, fi%vacuum, fi%input, vTot)
         field2 = fi%field
         ! Rotating from local MT frame in global frame for mixing
         ! TODO: Should this be done before the total energy calculation already?
         
         CALL toGlobalSpinFrame(fi%noco, nococonv, fi%vacuum, sphhar, stars, fi%sym, fi%cell, fi%input, fi%atoms, inDen,  fmpi)
         CALL toGlobalSpinFrame(fi%noco, nococonv, fi%vacuum, sphhar, stars, fi%sym, fi%cell, fi%input, fi%atoms, outDen, fmpi, .TRUE.)
         
         ! mix input and output densities
         IF (xcpot%is_MetaGGA()) THEN
            ! tau is mixed along with the density. Without an input tau (first iteration) the
            ! output tau serves as input, so it passes the mixing unchanged.
            IF (REAL(EnergyDen%pw(1,1)) < kinEnergyDenUnset_const) CALL EnergyDen%copyPotDen(kinEDout)
            CALL mix_charge(field2, fmpi, stars, &
                            fi%atoms, sphhar, fi%vacuum, fi%input, fi%sym, fi%cell, fi%noco, nococonv, &
                            archiveType, xcpot, iter, inDen, outDen,  results, coreDen, hub1data%l_runthisiter, fi%sliceplot, &
                            inTau=EnergyDen, outTau=kinEDout)
            CALL EnergyDen%distribute(fmpi%mpi_comm)
            ! Persist the mixed tau for a restart, like the mixed density
            IF (fmpi%irank==0) CALL writeDensity(stars, fi%noco, fi%vacuum, fi%atoms, fi%cell, sphhar, fi%input, fi%sym, &
                                                 CDN_ARCHIVE_TYPE_CDN_const, CDN_INPUT_DEN_const, 0, -1.0, 0.0, -1.0, -1.0, &
                                                 .FALSE., EnergyDen, inFilename='kinED')
         ELSE
            CALL mix_charge(field2, fmpi, stars, &
                            fi%atoms, sphhar, fi%vacuum, fi%input, fi%sym, fi%cell, fi%noco, nococonv, &
                            archiveType, xcpot, iter, inDen, outDen,  results, coreDen, hub1data%l_runthisiter, fi%sliceplot)
         END IF
         IF (judft_was_argument("-mix_io")) CALL mixing_history_close(fmpi, fi%input%imix)
         
         ! Rotating to the local MT frame
         CALL toLocalSpinFrame(fmpi, fi%vacuum, sphhar, stars, fi%sym, fi%cell, fi%noco, &
                               nococonv, fi%input, fi%atoms, .TRUE., inDen, .TRUE.)
     
         iterRuntime = cputime() - iterRuntime
                         
         IF (fmpi%irank==0) THEN
            WRITE (oUnit, FMT=8130) iter
8130        FORMAT(/, 5x, '******* it=', i3, '  is completed********', /,/)
            call log%add("Iteration",int2str(iter))
            IF (fi%hybinp%l_hybrid) THEN
               WRITE (*, *) "Iteration:", iter, " Distance:", results%last_distance, " hyb distance:", hybdat%results%last_distance
               call log%add("Hybrid-distance",float2str(hybdat%results%last_distance))
            ELSE
               WRITE (*, '(a,i6,a,f17.8,a,f12.3,a)') " Iteration:", iter, "   Distance:", results%last_distance, " me/bohr^3   Runtime:", iterRuntime, " s"
            ENDIF
            call log%add("Distance",float2str(results%last_distance))
            call log%report(logmode_info)
         END IF ! fmpi%irank.EQ.0
         CALL timestop("Iteration")

#ifdef CPP_MPI
         CALL MPI_BCAST(results%last_distance, 1, MPI_DOUBLE_PRECISION, 0, fmpi%mpi_comm, ierr)
         CALL MPI_BARRIER(fmpi%mpi_comm, ierr)
#endif

         CALL scf_continue(fi, fmpi, xcpot, forcetheo, hybdat, results, vTot, iter, iterHF, hub1data, &
                           l_lastIter, l_cont, l_writehistory, scf_status)

         ! TODO: What is commented out here and should it perhaps be removed?
         !CALL writeTimesXML()

         IF (fmpi%irank .EQ. 0) THEN
            IF (isCurrentXMLElement("iteration")) CALL closeXMLElement('iteration')
         END IF

         IF (fi%sliceplot%iplot .NE. 0) THEN
            ! Plot the mixed density, the last plottable density of the iteration, then stop.
            ! Collective stop (see above): pass fmpi%irank so all ranks finalize cleanly.
            CALL makeplots(stars, fi%atoms, sphhar, fi%vacuum, fi%input, fmpi,   fi%sym, &
                           fi%cell, fi%noco, nococonv, inDen, PLOT_MIXDEN_Y_CORE, fi%sliceplot)
            CALL juDFT_end("Stopped self consistency loop after plots have been generated.", fmpi%irank)
         END IF

      END DO scfloop ! DO WHILE (l_cont)

      ! Write the mixing history to allow a restart
      IF (l_writehistory) CALL mixing_history_close(fmpi, fi%input%imix)

      IF (fmpi%irank == 0) THEN
         IF (.NOT. ALLOCATED(scf_status)) scf_status = "none"
         call log%add("SCF-status", scf_status)
         call log%add("Iterations", int2str(iter))
         call log%add("Distance", float2str(results%last_distance))
         call log%report(logmode_status)
      END IF

      CALL add_usage_data("Iterations", iter)

      IF (fmpi%irank .EQ. 0) CALL closeXMLElement('scfLoop')

      CALL close_eig(eig_id)
      IF (fi%noco%l_soc .AND. fi%hybinp%l_hybrid) CALL close_eig(hybdat%eig_id)
      CALL juDFT_end("all done", fmpi%irank)
   END SUBROUTINE fleur_execute

   SUBROUTINE scf_continue(fi, fmpi, xcpot, forcetheo, hybdat, results, vTot, iter, iterHF, hub1data, &
                           l_lastIter, l_cont, l_writehistory, scf_status)
      !! Decide whether the SCF loop continues, why it stops and whether the mixing history is written.

      TYPE(t_fleurinput), INTENT(IN)    :: fi
      TYPE(t_mpi),        INTENT(IN)    :: fmpi
      CLASS(t_xcpot),     INTENT(IN)    :: xcpot
      CLASS(t_forcetheo), INTENT(IN)    :: forcetheo
      TYPE(t_hybdat),     INTENT(IN)    :: hybdat
      TYPE(t_results),    INTENT(IN)    :: results
      TYPE(t_potden),     INTENT(IN)    :: vTot
      INTEGER,            INTENT(IN)    :: iter, iterHF
      TYPE(t_hub1data),   INTENT(INOUT) :: hub1data
      LOGICAL,            INTENT(INOUT) :: l_lastIter
      LOGICAL,            INTENT(OUT)   :: l_cont, l_writehistory
      CHARACTER(len=:), ALLOCATABLE, INTENT(INOUT) :: scf_status

      LOGICAL :: l_forceTheorem, l_exist, l_maxiter, l_walltime
#ifdef CPP_MPI
      INTEGER :: ierr
#endif

      l_cont = .TRUE.
      ! l_walltime: the wall-clock check stopped the loop
      l_walltime = .FALSE.
      IF (fi%hybinp%l_hybrid) THEN
         IF (hybdat%l_calhf) THEN
            l_cont = l_cont .AND. (iterHF < fi%input%itmax)
            l_cont = l_cont .AND. (fi%input%mindistance <= results%last_distance)
            l_walltime = l_cont
            CALL check_time_for_next_iteration(iterHF, l_cont)
            l_walltime = l_walltime .AND. .NOT. l_cont
         ELSE
            l_cont = l_cont .AND. (iter < 100) ! Security stop for non-converging nested PBE calculations
         END IF

      ELSE IF (fi%atoms%n_hia > 0) THEN
         l_cont = l_cont .AND. (iter < fi%input%itmax) !The SCF cycle reached the maximum iteration
         l_cont = l_cont .AND. ((fi%input%mindistance <= results%last_distance) .OR. fi%input%l_f)
         !If we have converged run hia if the density matrix has not converged
         hub1data%l_runthisiter = .NOT. l_cont .AND. (fi%hub1inp%minoccDistance <= results%last_occdistance &
                                                      .OR. results%last_occdistance <= 0.0 .OR. results%last_mmpMatdistance <= 0.0 &
                                                      .OR. fi%hub1inp%minmatDistance <= results%last_mmpMatdistance)
         !Run after first overall iteration to generate a starting density matrix
         hub1data%l_runthisiter = hub1data%l_runthisiter .OR. (iter == 1 .AND. (hub1data%iter == 0 &
                                                         .AND. ALL(ABS(vTot%mmpMat(:, :, fi%atoms%n_u + 1:fi%atoms%n_u + fi%atoms%n_hia, :)) .LT. 1e-12)))
         hub1data%l_runthisiter = hub1data%l_runthisiter .AND. (iter < fi%input%itmax)
         hub1data%l_runthisiter = hub1data%l_runthisiter .AND. (hub1data%iter < fi%hub1inp%itmax)
         !Prevent that the scf loop terminates
         l_cont = l_cont .OR. hub1data%l_runthisiter
         l_walltime = l_cont
         CALL check_time_for_next_iteration(hub1data%overallIteration, l_cont)
         l_walltime = l_walltime .AND. .NOT. l_cont
      ELSE
         l_cont = l_cont .AND. (iter < fi%input%itmax)
         ! MetaGGAs need at least 2 iterations: the first one runs on the auxiliary GGA
         ! (or on no kinetic energy density at all), so stopping after it would mean never
         ! evaluating the real functional. Must use the same predicate as the bootstrap
         ! test in fleur_execute, or a potential-only MetaGGA takes the bootstrap without
         ! getting the extra iteration.
         l_cont = l_cont .AND. ((fi%input%mindistance <= results%last_distance) .OR. fi%input%l_f &
                                .OR. (xcpot%is_MetaGGA() .and. iter == 1))
         l_walltime = l_cont
         CALL check_time_for_next_iteration(iter, l_cont)
         l_walltime = l_walltime .AND. .NOT. l_cont
      END IF

      IF (fi%hybinp%l_hybrid) THEN
         l_maxiter = (iterHF >= fi%input%itmax) .OR. (iter >= 100)
      ELSE
         l_maxiter = (iter >= fi%input%itmax)
      END IF

      ! Reason for stopping the SCF loop, reported in runlog.json
      IF (.NOT. l_cont) THEN
         IF (results%last_distance >= 0.0 .AND. results%last_distance < fi%input%mindistance) THEN
            scf_status = "converged"
         ELSE IF (l_maxiter) THEN
            scf_status = "max_iterations"
         ELSE
            scf_status = "walltime"
         END IF
      END IF

      ! Add extra iteration for force theorem if necessary
      l_forceTheorem = .FALSE.
      SELECT TYPE(forcetheo)
         TYPE IS(t_forcetheo_mae)
            l_forceTheorem = .TRUE.
         TYPE IS(t_forcetheo_dmi)
            l_forceTheorem = .TRUE.
         TYPE IS(t_forcetheo_jij)
            l_forceTheorem = .TRUE.
         TYPE IS(t_forcetheo_ssdisp)
            l_forceTheorem = .TRUE.
      END SELECT

      IF(l_forceTheorem.AND..NOT.l_cont) THEN
         IF(.NOT.l_lastIter) THEN
            l_lastIter = .TRUE.
            l_cont = .TRUE.
         END IF
      ELSE IF(l_forceTheorem.AND.l_lastIter) THEN
         l_cont = .FALSE.
      END IF

      ! IF file JUDFT_NO_MORE_ITERATIONS is present in the directory, don't do any more iterations
      IF(fmpi%irank.EQ.0) THEN
         l_exist = .FALSE.
         INQUIRE (file='JUDFT_NO_MORE_ITERATIONS', exist=l_exist)
         IF (l_exist) THEN
            l_cont = .FALSE.
            scf_status = "stop_file"
         END IF
         ! Write the mixing history only if a restart may continue the SCF loop
         l_writehistory = .NOT. l_cont .AND. (l_maxiter .OR. l_walltime .OR. l_exist)
      END IF
#ifdef CPP_MPI
      CALL MPI_BCAST(l_cont,1,MPI_LOGICAL,0,fmpi%mpi_comm,ierr)
      CALL MPI_BCAST(l_writehistory,1,MPI_LOGICAL,0,fmpi%mpi_comm,ierr)
#endif
   END SUBROUTINE scf_continue
END MODULE m_fleur
