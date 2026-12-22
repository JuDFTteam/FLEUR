!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_gf_init
   !Setup of the embedding calculation. Replaces the old gf_setup:
   !instead of reading a gf_setup.hdf dumped by a modified FLEUR, each
   !layer is initialized from its own inp.xml via gf_fleur_init_layer;
   !gf_inp only carries the GF-specific control parameters.
#ifdef CPP_MPI
   USE mpi
#endif
   USE m_juDFT
   USE m_constants
   USE m_gf_types
   USE m_gf_out
   USE m_gf_version
   USE m_gf_iogfinp, ONLY: gf_rgfinp
   USE m_gf_fleur_init_layer
   USE m_gf_energies, gf_energies_init => init
   USE m_gf_energies, ONLY: init
   USE m_gf_mpi_groups
   USE m_gf_writetrans
   USE m_gf_apws, ONLY: gf_apws_dim
   USE m_gf_stepsanaly, ONLY: gf_initstepsanaly, gf_calcstepsanaly
   USE m_gf_io2dmat, ONLY: io2dmat_init => init
   USE m_gf_iotmat, ONLY: init_tmat_storage
   USE m_gf_embedding, ONLY: gf_checkemb
   USE m_gf_embtransform, ONLY: gf_embtransform
   USE m_gf_iodop, ONLY: gf_iodop_readvacemb
   USE m_gaunt, ONLY: gaunt_init
   USE m_xmlOutput
#ifdef CPP_HDF
   USE m_hdf_tools, ONLY: hdf_init
#endif
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: gf_init
CONTAINS
   SUBROUTINE gf_init(gmpi, embinp, gfmix, layers, ld, gkpts)
      IMPLICIT NONE
      TYPE(t_gfmpi), INTENT(INOUT)  :: gmpi !fmpi%mpi_comm must be set
      TYPE(t_embinp), INTENT(OUT)   :: embinp
      TYPE(t_gfmix), INTENT(OUT)    :: gfmix
      TYPE(t_layers), INTENT(OUT)   :: layers
      TYPE(t_gflayer), ALLOCATABLE, INTENT(OUT) :: ld(:)
      TYPE(t_kpts), INTENT(OUT)     :: gkpts !the common 2D BZ k-points

      INTEGER :: i, outxmlFileID, ierr, nl
      LOGICAL :: l_tmatmemory, l_exist
      REAL    :: zplanes(2), c, vref, delz
      LOGICAL :: l_vref
      REAL, ALLOCATABLE :: vz(:, :)
      CHARACTER(len=100) :: filename_add, xml_add

#ifdef CPP_MPI
      CALL MPI_COMM_RANK(gmpi%fmpi%mpi_comm, gmpi%fmpi%irank, ierr)
      CALL MPI_COMM_SIZE(gmpi%fmpi%mpi_comm, gmpi%fmpi%isize, ierr)
#else
      gmpi%fmpi%irank = 0; gmpi%fmpi%isize = 1; gmpi%fmpi%mpi_comm = 1
#endif
      gmpi%pe0 = gmpi%fmpi%irank == 0
#ifdef CPP_HDF
      CALL hdf_init()
#endif
      CALL timestart("Setup")

      !open the out/inf files and say hello
      CALL gf_hello()
      CALL gf_out_newheader('SETUP of the Calculation')

      !one xml-output stream for the whole gfleur run; the per-layer
      !input reading documents itself into it
      outxmlFileID = -1
      IF (gmpi%pe0) THEN
         xml_add = ""
         CALL startFleur_XMLOutput(xml_add)
         outxmlFileID = getXMLOutputUnitNumber()
      ELSE
         !the FLEUR kernels called by every PE write xml elements: the other
         !PEs discard them
         CALL startXMLOutput("/dev/null", "fleurOutput")
      END IF

      !Read the gf_inp-file (control parameters + layer decomposition)
      CALL timestart("reading setup")
      CALL gf_rgfinp(embinp, gfmix, layers)

      !Initialize each layer from its own inp.xml
      ALLOCATE (ld(layers%num_layers))
      DO i = 1, layers%num_layers
         WRITE (filename_add, "(a,i0,a)") TRIM(layers%prefix), i, "_"
         CALL timestart("init layer "//TRIM(filename_add))
         CALL gf_fleur_init_layer(gmpi%fmpi, TRIM(filename_add), outxmlFileID, ld(i))
         !distribute the GF-specific star cutoffs
         ld(i)%stars_gf%gmax_pot = embinp%gmax_pot
         ld(i)%stars_gf%gmax_decouple = embinp%gmax_decouple
         ld(i)%stars_gf%gmax_inp = ld(i)%stars%gmax
         CALL timestop("init layer "//TRIM(filename_add))
      END DO

      !gaunt tables sized for the largest lmax over all layers
      !(gaunt_init only acts on its first call)
      CALL gaunt_init(MAXVAL(ld(:)%fi%atoms%lmaxd) + 1)

      !cross-layer consistency checks
      CALL priv_check_layers(ld, layers)
      IF (ld(1)%fi%noco%l_noco) THEN
         IF (ANY(ld(:)%fi%noco%l_ss)) CALL juDFT_error("Spin spirals are not supported by gfleur", &
                                                       calledby="gf_init")
      END IF

      !SOC is the first-variation SOC of the noco Hamiltonian
      IF (.NOT. ld(1)%fi%noco%l_noco .AND. ANY(ld(:)%fi%noco%l_soc)) &
         CALL juDFT_error("SOC needs l_noco=T in gfleur", &
                          hint="the second-variation SOC of collinear inputs is not available", calledby="gf_init")
      !Without the spectral representation the full G is the only way to get DOS/charge
      IF (.NOT. embinp%l_spectral .AND. .NOT. embinp%l_fullgreen .AND. (embinp%l_dos .OR. embinp%l_charge)) THEN
         embinp%l_fullgreen = .TRUE.
         IF (gmpi%pe0) THEN
            WRITE (*, *) "NOTE: spectral=F with dos/charge, fullgreen=T is used"
            WRITE (oUnit, *) "NOTE: spectral=F with dos/charge, fullgreen=T is used"
         END IF
      END IF
      !nogno: G is kept in the eigenbasis of the spectral representation
      embinp%l_nogno = (embinp%l_spectral .AND. .NOT. embinp%l_fullgreen .AND. (embinp%l_dos .OR. embinp%l_charge))

      !the 2D BZ is common to all layers - use the set of the first one
      gkpts = ld(1)%fi%kpts
      CALL timestop("reading setup")

      !read the energy contour
      CALL gf_out_newheader('Energy Grid for GFleur')
      CALL gf_energies_init(gmpi%pe0)

      !Setup the k x layer x energy parallelization
      CALL gf_setup_mpi_groups(gmpi, layers, gkpts, gf_noen())

      !GF-specific LAPW dimensions (cylinder basis, global 2D lists)
      CALL gf_out_newheader('LAPW basis dimensions')
      DO i = 1, layers%num_layers
         CALL gf_apws_dim(ld(i)%fi%input%jspins, ld(i)%nococonv%qss, gkpts, embinp, &
                          ld(i)%fi%cell, ld(i)%fi%input%rkmax, &
                          (/MINVAL(ld(i)%fi%atoms%rmt*ld(i)%fi%atoms%lmax), &
                            MAXVAL(ld(i)%fi%atoms%rmt*ld(i)%fi%atoms%lmax)/), &
                          ld(i)%lapw_gf, i)
         !the cylinder basis can exceed the standard lapw_dim results
         ld(i)%nvd = MAX(ld(i)%nvd, ld(i)%lapw_gf%nvd)
         ld(i)%nv2d = MAX(ld(i)%nv2d, ld(i)%lapw_gf%nv2d)
         ld(i)%nbasfcn = ld(i)%lapw_gf%nvd + ld(i)%fi%atoms%nlotot
         IF (ld(i)%fi%noco%l_noco) ld(i)%nbasfcn = 2*ld(i)%nbasfcn
      END DO
      !the embedding potentials are passed between the layers in one 2D basis
      DO i = 2, layers%num_layers
         IF (priv_same_2dbasis(ld(i)%lapw_gf, ld(1)%lapw_gf)) CYCLE
         IF (ANY(embinp%lead == GF_LEAD_BULK)) THEN
            CALL juDFT_error("The 2D plane-wave basis of the layers differs", &
                             hint="all layers need the same Kmax (rkmax) and in-plane lattice", calledby="gf_init")
         ELSE
            CALL juDFT_warn("The 2D plane-wave basis of the layers differs", &
                            hint="all layers need the same Kmax (rkmax) and in-plane lattice", calledby="gf_init")
         END IF
      END DO

      !the outer layer of a lead computed on the fly keeps its potential and density
      ld(1)%l_frozen = (embinp%lead(1) == GF_LEAD_BULK)
      ld(layers%num_layers)%l_frozen = ld(layers%num_layers)%l_frozen .OR. (embinp%lead(2) == GF_LEAD_BULK)
      IF (gmpi%pe0 .AND. ANY(embinp%lead == GF_LEAD_BULK)) THEN
         WRITE (oUnit, "(a)") "Leads computed on the fly from the outer layers:"
         IF (embinp%lead(1) == GF_LEAD_BULK) WRITE (oUnit, "(a,2f10.6)") &
            "  left : layer 1, frozen, period shift", embinp%lead_shift(:, 1)
         IF (embinp%lead(2) == GF_LEAD_BULK) WRITE (oUnit, "(a,i0,a,2f10.6)") &
            "  right: layer ", layers%num_layers, ", frozen, period shift", embinp%lead_shift(:, 2)
      END IF

      !Setup of the analytical step functions of the layers
      CALL timestart("Setup of step-functions")
      DO i = 1, layers%num_layers
         CALL gf_initstepsanaly(ld(i)%stars, embinp%napw(i))
         IF (gmpi%pe0) THEN
            !height of the physical region: from &LAYERS or the full cell
            IF (layers%c(i) > 0.0) THEN
               CALL gf_calcstepsanaly(i, ld(i)%fi%cell, ld(i)%stars, embinp%napw(i), &
                                      ld(i)%fi%atoms, layers%c(i))
            ELSE
               CALL gf_calcstepsanaly(i, ld(i)%fi%cell, ld(i)%stars, embinp%napw(i), &
                                      ld(i)%fi%atoms, ld(i)%fi%cell%amat(3, 3))
            END IF
         END IF
      END DO
      CALL timestop("Setup of step-functions")

      !energy reference of the run: the potential at the end of the vacuum of
      !the upper (or, with vacleft only, the lower) side
      l_vref = .FALSE.
      vref = 0.0
      IF (embinp%l_surface .OR. embinp%l_vacleft) THEN
         IF (embinp%l_simplevacuum) THEN
            l_vref = .TRUE.
            vref = embinp%vacuum_energy
         ELSE IF (gf_iodop_readvacemb(MERGE(2, 1, embinp%l_surface), delz, vz)) THEN
            l_vref = .TRUE.
            vref = SUM(vz(SIZE(vz, 1), 1:MIN(2, SIZE(vz, 2))))/MIN(2, SIZE(vz, 2))
         END IF
      END IF

      !substrate embedding potential mapped to the cell of layer 1
      INQUIRE (FILE="incomm_inp", EXIST=l_exist)
      IF (l_exist .AND. embinp%lead(1) == GF_LEAD_BULK) CALL juDFT_error( &
         "incomm_inp maps a substrate onto the left side, which is a lead computed on the fly", &
         hint="use left='file' in &LEADS", calledby="gf_init")
      IF (l_exist) THEN
         CALL timestart("incomm transform")
         CALL gf_embtransform(gmpi, ld(1), gkpts, l_vref, vref)
         CALL timestop("incomm transform")
      END IF

      !distance of the outer planes to the outermost atom planes
      nl = layers%num_layers
      zplanes = -1.0
      IF (ld(1)%fi%atoms%nat > 0) THEN
         c = MERGE(layers%c(1), ld(1)%fi%cell%amat(3, 3), layers%c(1) > 0.0)
         zplanes(1) = MINVAL(ld(1)%fi%atoms%pos(3, :)) + c/2.0
      END IF
      IF (ld(nl)%fi%atoms%nat > 0) THEN
         c = MERGE(layers%c(nl), ld(nl)%fi%cell%amat(3, 3), layers%c(nl) > 0.0)
         zplanes(2) = c/2.0 - MAXVAL(ld(nl)%fi%atoms%pos(3, :))
      END IF

      !open the 2D-matrix store (embedding potentials, G, T)
      CALL timestart("init io2dmat")
      IF (l_vref) THEN
         CALL io2dmat_init(gkpts, embinp, ld(1)%lapw_gf, ld(1)%fi%sym, layers, &
                           ld(1)%fi%input%jspins, ld(1)%fi%noco%l_noco, gmpi, l_tmatmemory, &
                           cell=ld(1)%fi%cell, l_soc=ld(1)%fi%noco%l_soc, zplanes=zplanes, vref=vref)
      ELSE
         CALL io2dmat_init(gkpts, embinp, ld(1)%lapw_gf, ld(1)%fi%sym, layers, &
                           ld(1)%fi%input%jspins, ld(1)%fi%noco%l_noco, gmpi, l_tmatmemory, &
                           cell=ld(1)%fi%cell, l_soc=ld(1)%fi%noco%l_soc, zplanes=zplanes)
      END IF
      CALL timestop("init io2dmat")
      IF (l_tmatmemory) THEN
         CALL init_tmat_storage(ld(1)%fi%noco%l_noco, gf_noen(), layers%num_layers, &
                                SIZE(ld(1)%lapw_gf%global2dList, 2))
      END IF

      !the embedding planes of the potential files must match the layer setup
      IF (embinp%l_addemb) CALL gf_checkemb(layers, ld(1)%fi%cell%amat)

      !sanity checks on the input switches
      CALL priv_setup_test(embinp, gfmix, layers%num_layers)

      IF (embinp%l_hdfio) THEN
         !open file for transmission data if needed
         IF (embinp%curr /= 0) CALL gf_writetrans_hdfopen(gmpi, gkpts, ld(1)%fi%sym, &
                                                          layers%num_layers, ld(1)%fi%input%jspins)
      END IF

      CALL gf_out_newheader('GF-SETUP done')
      CALL timestop("Setup")
   END SUBROUTINE gf_init

   !<-- S: priv_check_layers(ld,layers)
   SUBROUTINE priv_check_layers(ld, layers)
      !cross-layer consistency: all layers must share the in-plane cell,
      !the k-point set and the number of spins
      IMPLICIT NONE
      TYPE(t_gflayer), INTENT(IN) :: ld(:)
      TYPE(t_layers), INTENT(IN)  :: layers

      INTEGER :: i
      REAL, PARAMETER :: eps = 1.0E-8

      !&LAYERS d/dt should match dVac/dTilda of the layer inp.xml
      DO i = 1, layers%num_layers
         IF (layers%dt(i) > 0.0 .AND. ABS(layers%dt(i) - ld(i)%fi%cell%amat(3, 3)) > 1.0E-6) &
            CALL juDFT_warn("&LAYERS dt differs from dTilda of the layer inp.xml", calledby="gf_init")
         IF (layers%d(i) > 0.0 .AND. ABS(layers%d(i) - ld(i)%fi%vacuum%dvac) > 1.0E-6) &
            CALL juDFT_warn("&LAYERS d differs from dVac of the layer inp.xml", calledby="gf_init")
      END DO

      DO i = 2, layers%num_layers
         IF (ld(i)%fi%input%jspins /= ld(1)%fi%input%jspins) &
            CALL juDFT_error("jspins differs between the layers", calledby="gf_init")
         IF (ld(i)%fi%noco%l_noco .NEQV. ld(1)%fi%noco%l_noco) &
            CALL juDFT_error("l_noco differs between the layers", calledby="gf_init")
         IF (ANY(ABS(ld(i)%fi%cell%amat(1:2, 1:2) - ld(1)%fi%cell%amat(1:2, 1:2)) > eps)) &
            CALL juDFT_error("The in-plane lattices of the layers differ", calledby="gf_init")
         IF (ld(i)%fi%kpts%nkpt /= ld(1)%fi%kpts%nkpt) &
            CALL juDFT_error("The k-point sets of the layers differ", calledby="gf_init")
         IF (ANY(ABS(ld(i)%fi%kpts%bk(1:2, :) - ld(1)%fi%kpts%bk(1:2, :)) > eps)) &
            CALL juDFT_error("The k-point sets of the layers differ", calledby="gf_init")
      END DO
   END SUBROUTINE priv_check_layers
   !>

   !<-- S: priv_setup_test(embinp,gfmix)
   LOGICAL FUNCTION priv_same_2dbasis(a, b)
      TYPE(t_lapw_gf), INTENT(IN) :: a, b
      priv_same_2dbasis = .FALSE.
      IF (ABS(a%rkmax - b%rkmax) > 1.0E-8) RETURN
      IF (ANY(SHAPE(a%global2Dlist) /= SHAPE(b%global2Dlist))) RETURN
      priv_same_2dbasis = ALL(a%global2Dlist == b%global2Dlist)
   END FUNCTION priv_same_2dbasis

   SUBROUTINE priv_setup_test(embinp, gfmix, nl)
      !-----------------------------------------------
      !   Test the input for correct combination of switches
      !   More tests should be added here!!!
      !           (last modified: 2004-00-00) D. Wortmann
      !-----------------------------------------------
      IMPLICIT NONE
      TYPE(t_embinp), INTENT(IN)   :: embinp
      TYPE(t_gfmix), INTENT(INOUT) :: gfmix
      INTEGER, INTENT(IN)          :: nl

      LOGICAL :: ok
      ok = .TRUE.

      !<-- Things that only should be warned about
      IF (.NOT. embinp%l_charge .AND. gfmix%iter > 0) THEN
         WRITE (oUnit, *) "WARNING, using iter>0 in non-selfconsistent calculation"
      END IF
      !>
      !<-- Tests that should disappear sometime :-)
      IF (embinp%npw /= 0) &
         CALL juDFT_error("Region II can only be treated analytically", calledby="gf_init")
      !>
      !<-- Test for CBS-mode
      IF (embinp%l_CBS) THEN
         gfmix%iter = 1
         IF (.NOT. embinp%l_gmat .AND. .NOT. embinp%l_tmat) ok = error( &
                                       "Check the tmat,gmat-switches for CBS-mode")
         IF (embinp%l_charge) ok = error("charge-generation cannot be used in CBS-MODE")
         IF (embinp%l_addemb) ok = error("l_addemb cannot be used in CBS-mode")
      END IF
      !>
      !<-- Test for sc
      IF (embinp%l_charge) THEN
         IF (.NOT. embinp%l_addemb) ok = error( &
                                    "Addemb must be specified for generation of charge")
         !the Coulomb matching of a single layer to the field of the vacuum is not accurate
         IF (embinp%l_surface .AND. nl - COUNT(embinp%lead == GF_LEAD_BULK) == 1) ok = error( &
            "charge mode of a surface needs at least two layers between the lead and the vacuum")
      END IF
      !>
      !Test for current
      IF (embinp%curr /= 0) THEN
         IF (.NOT. embinp%l_addemb) ok = error( &
                                    "Addemb must be specified for calculation of conductances")
      END IF
      !<-- leads computed on the fly
      IF (ANY(embinp%lead == GF_LEAD_BULK)) THEN
         IF (embinp%l_CBS) ok = error("a lead computed on the fly ('bulk' in &LEADS) cannot be used in CBS-mode")
         IF (.NOT. embinp%l_gmat) ok = error("a lead computed on the fly ('bulk' in &LEADS) needs gmat=t")
         IF (.NOT. embinp%l_nohelpregion) ok = error("a lead computed on the fly ('bulk' in &LEADS) needs nohelpregion=t")
         IF (embinp%l_charge .AND. nl - COUNT(embinp%lead == GF_LEAD_BULK) < 1) ok = &
            error("charge mode: no layer left between the leads computed on the fly")
         IF (embinp%l_charge .AND. embinp%l_totalmix) ok = &
            error("totalmix cannot be used with leads computed on the fly")
      END IF
      !>
      !<-- unsorted misc tests
      IF (embinp%l_IEC .AND. embinp%l_addemb) ok = error( &
                                              "in IEC mode you must set addemb = F!")
      !>

      IF (gfmix%iter == 0 .AND. (embinp%l_gmat .OR. embinp%l_CBS .OR. embinp%curr /= 0)) THEN
         WRITE (*, *) "WARNING: iter=0 in &SC, the calculation itself is skipped (setup only)"
         WRITE (oUnit, *) "WARNING: iter=0 in &SC, the calculation itself is skipped (setup only)"
      END IF

      IF (.NOT. ok) CALL juDFT_error("GF-setup:setup_test")

   CONTAINS
      !Error Message output!
      FUNCTION error(string)
         CHARACTER(LEN=*), INTENT(IN) :: string
         LOGICAL :: error
         WRITE (oUnit, *) "Setup Error in gf_init detected"
         WRITE (oUnit, *) string
         WRITE (*, *) "Setup Error in gf_init detected"
         WRITE (*, *) string
         error = .FALSE.
      END FUNCTION error
   END SUBROUTINE priv_setup_test
   !>
END MODULE m_gf_init
