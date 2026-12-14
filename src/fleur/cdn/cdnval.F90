!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------

MODULE m_cdnval
   USE m_juDFT
#ifdef CPP_MPI
   use mpi
#endif
   use m_constants
   use m_outfile
   use m_eig66_io
   use m_mcdinit
   use m_sympsi
   use m_nmat
   use m_vacden
   use m_pwden
   use m_forcea8
   use m_forcea21soc
   use m_force_sf
   use m_checkdopall
   use m_greensfBZint
   use m_greensfCalcImagPart
   use m_local_hamiltonian
   use m_greensfCalcScalarProducts
   use m_abcof
   use m_qmtsl
   use m_qintsl
   use m_corespec, only: l_cs
   use m_corespec_io, only: corespec_init
   use m_corespec_eval, only: corespec_gaunt, corespec_rme, corespec_dos, corespec_ddscs
   use m_xmlOutput
   use m_types_dos
   use m_types_mcd
   use m_types_slab
   use m_types_jDOS
   use m_types_dmdos
   use m_types_vacDOS
   use m_types_orbcomp
   use m_types_denmatrix
   use m_types_radfun
   use m_types_moessbauerParams
   use m_l_like
   use m_types_abc
   use m_types_orbmom, only: t_orbmom
   use m_addContribsA21A12
   use m_nIJmat
   use m_pwden_kinEnergyDen
   use m_types_sym
   use m_types_cell
#ifdef CPP_MPI
   use m_mpi_col_den
#endif
   use m_types_atoms
   use m_types_banddos
   use m_types_cdnval
   use m_types_corespecinput
   use m_types_enpara
   use m_types_force
   use m_types_gfinp
   use m_types_greensfcoeffs
   use m_types_hub1data
   use m_types_hub1inp
   use m_types_input
   use m_types_kpts
   use m_types_lapw
   use m_types_mat
   use m_types_mpi
   use m_types_noco
   use m_types_nococonv
   use m_types_potden
   use m_types_misc
   use m_types_scalargf
   use m_types_sphhar
   use m_types_stars
   use m_types_tlmplm
   use m_types_usdus
   use m_types_vacuum
   implicit none
   private
   public :: cdnval, priv_sym_clmom

CONTAINS

   SUBROUTINE cdnval(eig_id, fmpi, kpts, jspin, noco, nococonv, input, banddos, cell, atoms, enpara, stars, &
                     vacuum, sphhar, sym, vTot, cdnvalJob, den, dos, vacdos, results, &
                     moments, moessbauerParams, gfinp, hub1inp, hub1data, coreSpecInput, mcd, slab, orbcomp, jDOS, greensfImagPart, &
                     dmdos, l_kinEnergyDen, kinEnergyDen)

      !************************************************************************************
      !     This is the FLEUR valence density generator
      !******** ABBREVIATIONS *************************************************************
      !     noccbd   : number of occupied bands
      !     pallst   : if set to .true. bands above the Fermi-Energy are taken into account
      !     ener     : band energy averaged over all bands and k-points,
      !                wheighted with the l-like charge of each atom type
      !     sqal     : l-like charge of each atom type. sum over all k-points and bands
      !************************************************************************************

      !USE m_cdnmt       ! calculate the density and orbital moments etc.
      !USE m_orbmom      ! coeffd for orbital moments
      
      IMPLICIT NONE

      TYPE(t_results), INTENT(INOUT) :: results
      TYPE(t_mpi), INTENT(IN)    :: fmpi

      TYPE(t_enpara), INTENT(IN)    :: enpara
      TYPE(t_banddos), INTENT(IN)    :: banddos
      TYPE(t_input), INTENT(IN)    :: input
      TYPE(t_vacuum), INTENT(IN)    :: vacuum
      TYPE(t_noco), INTENT(IN)    :: noco
      TYPE(t_nococonv), INTENT(IN)    :: nococonv
      TYPE(t_sym), INTENT(IN)    :: sym
      TYPE(t_stars), INTENT(IN)    :: stars
      TYPE(t_cell), INTENT(IN)    :: cell
      TYPE(t_kpts), INTENT(IN)    :: kpts
      TYPE(t_sphhar), INTENT(IN)    :: sphhar
      TYPE(t_atoms), INTENT(IN)    :: atoms
      TYPE(t_gfinp), INTENT(IN)    :: gfinp
      TYPE(t_hub1inp), INTENT(IN)    :: hub1inp
      TYPE(t_potden), INTENT(IN)    :: vTot
      TYPE(t_cdnvalJob), INTENT(IN)    :: cdnvalJob
      TYPE(t_potden), INTENT(INOUT) :: den
      TYPE(t_dos), INTENT(INOUT) :: dos
      TYPE(t_vacdos), INTENT(INOUT) :: vacdos
      TYPE(t_moments), INTENT(INOUT) :: moments
      TYPE(t_moessbauerParams), OPTIONAL, INTENT(INOUT) :: moessbauerParams
      TYPE(t_hub1data), OPTIONAL, INTENT(INOUT) :: hub1data
      TYPE(t_coreSpecInput), OPTIONAL, INTENT(IN)    :: coreSpecInput
      TYPE(t_mcd), INTENT(INOUT) :: mcd
      TYPE(t_slab), INTENT(INOUT) :: slab
      TYPE(t_orbcomp), INTENT(INOUT) :: orbcomp
      TYPE(t_jDOS), INTENT(INOUT) :: jDOS
      TYPE(t_greensfImagPart), OPTIONAL, INTENT(INOUT) :: greensfImagPart
      TYPE(t_dmdos), OPTIONAL, INTENT(INOUT) :: dmdos
      LOGICAL, OPTIONAL, INTENT(IN)       :: l_kinEnergyDen
      TYPE(t_potden), OPTIONAL, INTENT(INOUT) :: kinEnergyDen

      ! Scalar Arguments
      INTEGER, INTENT(IN)    :: eig_id, jspin

      ! Local Scalars
      INTEGER :: ikpt, ikpt_i, jsp_start, jsp_end, ispin, jsp, max_length_k_list, nk
      INTEGER :: iErr, nbands, noccbd, iType, ispinpr, ispin123
      INTEGER :: skip_t, skip_tt, nbasfcn,abc_itype, l
      LOGICAL :: l_real, l_corespec, l_empty, l_doKED
      LOGICAL :: l_moessbauerHFF, l_dmdos, l_socForceDn, l_socForceNoco

      ! Local Arrays
      REAL, ALLOCATABLE  :: we(:), eig(:)
      REAL                  :: bkpt(3), spinAxis(3)
      INTEGER, ALLOCATABLE  :: ev_list(:)

      TYPE(t_lapw)              :: lapw
      TYPE(t_orbmom)            :: orb
      TYPE(t_denmatrix), allocatable      :: denmatrix(:, :, :)
      TYPE(t_force)             :: force
      TYPE(t_usdus)             :: usdus
      TYPE(t_mat)               :: zMat, zMatDn
      TYPE(t_tlmplm)            :: tlmplm
      TYPE(t_greensfBZintCoeffs):: greensfBZintCoeffs
      TYPE(t_scalarGF), ALLOCATABLE :: scalarGF(:)
      TYPE(t_eigVecCoeffs)      :: eigVecCoeffs
      TYPE(t_radfun)             :: radfun(atoms%ntype)
      TYPE(t_abc), allocatable    :: abc(:, :)
      TYPE(t_abc)                 :: abcDn, abcSoc(2)
      TYPE(t_force)               :: forceSoc(2)

      CALL timestart("cdnval")

      l_moessbauerHFF = .FALSE.
      IF (PRESENT(moessbauerParams)) l_moessbauerHFF = moessbauerParams%l_hyperfine

      call timestart("init")
      l_real = sym%invs .AND. (.NOT. noco%l_soc) .AND. (.NOT. noco%l_noco) .AND. atoms%n_hia == 0
      l_doKED = .FALSE.
      IF (PRESENT(l_kinEnergyDen)) l_doKED = l_kinEnergyDen
      ! jspins=1 with SOC: the densities use the doubled up-spinor component, but the
      ! force terms need both components (stored in spin record 2 by secvar_soc)
      l_socForceDn = input%l_f .AND. noco%l_soc .AND. (.NOT. noco%l_noco) .AND. (input%jspins == 1)
      ! SOC in the first variation: the SOC part of A21 couples both local spin components
      l_socForceNoco = input%l_f .AND. noco%l_soc .AND. noco%l_noco .AND. (.NOT. noco%l_ss)

      ! Klueppelberg (force level 3)
      IF (input%l_f .AND. (input%f_level .GE. 3)) THEN
         CALL init_sf(sym, cell, atoms)
      END IF

      l_dmdos = .FALSE.
      IF (PRESENT(dmdos)) l_dmdos = dmdos%l_initialized
      IF (noco%l_mperp .OR. banddos%l_jDOS .OR. (l_dmdos .AND. noco%l_noco)) THEN
         ! when the off-diag. part of the density matrix, i.e. m_x and
         ! m_y, is calculated inside the muffin-tins (l_mperp = T), cdnval
         ! is called only once. therefore, several spin loops have been
         ! added. if l_mperp = F, these loops run only from jspin - jspin.
         jsp_start = 1
         jsp_end = 2
      ELSE
         jsp_start = jspin
         jsp_end = jspin
      END IF

      allocate (denmatrix(jsp_start:jsp_end, jsp_start:jsp_end, atoms%ntype))
      DO ispin = jsp_start, jsp_end
         DO jsp = jsp_start, jsp_end
            DO itype = 1, atoms%ntype
               call denmatrix(ispin, jsp, itype)%init(itype, atoms, input, sphhar)
            end do
         end do
      end do
      allocate (abc(jsp_start:jsp_end, merge(1,atoms%ntype,atoms%n_v==0)))

      !Do we need to consider the unoccupied states
      l_empty = banddos%dos .or. banddos%band
      IF (gfinp%n > 0 .AND. PRESENT(greensfImagPart)) THEN
         l_empty = l_empty .OR. greensfImagPart%l_calc
      END IF

!

      ! Initializations
      CALL usdus%init(atoms, input%jspins)
      CALL force%init1(input, atoms)
      !CALL orb%init(atoms,noco,jsp_start,jsp_end)

      !Greens function always considers the empty states
      IF (gfinp%n > 0 .AND. PRESENT(greensfImagPart)) THEN
         IF (greensfImagPart%l_calc) THEN
            CALL greensfBZintCoeffs%init(gfinp, atoms, noco, SIZE(cdnvalJob%ev_list))
            CALL greensfCalcScalarProducts(gfinp, atoms, input, enpara, noco, sphhar, vTot, fmpi, hub1data=hub1data, &
                                           scalarProducts=scalarGF)
         END IF
      END IF

     
      ! calculation of core spectra (EELS) initializations -start-
      l_coreSpec = .FALSE.
      IF (PRESENT(coreSpecInput)) THEN
         CALL corespec_init(input, atoms, coreSpecInput)
         IF (l_cs .AND. (fmpi%isize .NE. 1)) CALL juDFT_error('EELS + fmpi not implemented', calledby='cdnval')
         IF (l_cs .AND. jspin .EQ. 1) CALL corespec_gaunt()
         l_coreSpec = l_cs
      END IF
      ! calculation of core spectra (EELS) initializations -end-

      IF (fmpi%irank == 0) THEN
         WRITE (out_unit(OUT_DETAILED), FMT=8000) jspin
         CALL openXMLElementPoly('mtCharges', (/'spin'/), (/jspin/))
      END IF
8000  FORMAT(/, /, 10x, 'valence density: spin=', i2)
      DO iType = 1, atoms%ntype
         CALL radfun(iType)%generate_radial_functions(atoms, input, enpara, fmpi, vTot, iType, usdus_out=usdus)
         ASSOCIATE (f => radfun(iType)%r(:, :, 1, :, :), g => radfun(iType)%r(:, :, 2, :, :))
            IF (banddos%l_mcd) CALL mcd_init(atoms, banddos, input, vTot%mt(:, 0, :, :), g, f, mcd, iType, jspin)
            IF (l_coreSpec) CALL corespec_rme(atoms, input, iType, 29, input%jspins, jspin, results%ef, &
                                              atoms%msh, vTot%mt(:, 0, :, :), f, g)
         END ASSOCIATE
      END DO
      ! k-independent muffin-tin Hamiltonian (all atom types and spins) for the A21/A12 force terms
      IF (input%l_f) CALL local_ham(sphhar, atoms, sym, noco, nococonv, enpara, fmpi, vtot, &
                                    vtot, den, input, hub1inp, hub1data, tlmplm, alpha_hybrid=0.0, l_forces=.TRUE.)

      skip_tt = dot_product(enpara%skiplo(:atoms%ntype, jspin), atoms%neq(:atoms%ntype))
      IF (noco%l_soc .OR. noco%l_noco) skip_tt = 2*skip_tt

      jsp = MERGE(1, jspin, noco%l_noco)
      call timestop("init")
      
      max_length_k_list = size(cdnvalJob%k_list)
#ifdef CPP_MPI
      CALL MPI_ALLREDUCE(MPI_IN_PLACE, max_length_k_list, 1, MPI_INTEGER, MPI_MAX, fmpi%mpi_comm, ierr)
#endif
      DO ikpt_i = 1, size(cdnvalJob%k_list)
         call timestart("init k-loop")
         ikpt = cdnvalJob%k_list(ikpt_i)
         bkpt = kpts%bk(:, ikpt)

         CALL lapw%init(input, noco, nococonv, kpts, atoms, sym, ikpt, cell, fmpi)
         skip_t = skip_tt
         ev_list = cdnvaljob%compact_ev_list(ikpt_i, l_empty)
         noccbd = SIZE(ev_list)
         we = cdnvalJob%weights(ev_list, ikpt)
         eig = results%eig(ev_list, ikpt, jsp)

         IF (cdnvalJob%l_evp) THEN
            IF (minval(ev_list) > skip_tt) skip_t = 0
            IF (maxval(ev_list) <= skip_tt) skip_t = noccbd
            IF ((minval(ev_list) <= skip_tt) .AND. (maxval(ev_list) > skip_tt)) skip_t = mod(skip_tt, noccbd)
         END IF

         nbasfcn = MERGE(lapw%nv(1) + lapw%nv(2) + 2*atoms%nlotot, lapw%nv(1) + atoms%nlotot, noco%l_noco)
         CALL zMat%init(l_real, nbasfcn, noccbd)
         CALL read_eig(eig_id, ikpt, jsp, list=ev_list, neig=nbands, zmat=zMat)
         IF (l_socForceDn) THEN
            CALL zMatDn%init(l_real, nbasfcn, noccbd)
            CALL read_eig(eig_id, ikpt, 2, list=ev_list, neig=nbands, zmat=zMatDn)
         END IF
#ifdef CPP_MPI
         CALL MPI_BARRIER(fmpi%mpi_comm, iErr) ! Synchronizes the RMA operations
#endif

         call timestop("init k-loop")
         IF (noccbd .LE. 0) CYCLE ! Note: This jump has to be after the MPI_BARRIER is called
         ! Upload the eigenvectors once per k-point; the copyin clauses of the
         ! coefficient kernels then find them present.
         !$acc enter data copyin(zMat, zMat%data_r, zMat%data_c)
         IF (gfinp%n > 0 .AND. PRESENT(greensfImagPart)) THEN
            IF (greensfImagPart%l_calc) THEN
               CALL eigVecCoeffs%init(input, atoms, jsp, noccbd, gfinp%l_mperp)
               IF (gfinp%l_mperp .AND. noco%l_noco) THEN
                  DO ispin = 1, input%jspins
                     CALL abcof_new(input, atoms, sym, cell, lapw, noccbd, usdus, noco, nococonv, ispin, eigVecCoeffs, zMat)
                  END DO
               ELSE
                  CALL abcof_new(input, atoms, sym, cell, lapw, noccbd, usdus, noco, nococonv, jsp, eigVecCoeffs, zMat)
               END IF
            END IF
         END IF
         ! The force coefficient arrays are reset per atom type in calc_abc
         IF (input%l_f) THEN
            CALL timestart("force init2")
            CALL force%init2(noccbd, input, atoms)
            IF (l_socForceNoco .AND. jspin == 1) THEN
               CALL forceSoc(1)%init2(noccbd, input, atoms)
               CALL forceSoc(2)%init2(noccbd, input, atoms)
            END IF
            CALL timestop("force init2")
         END IF
         call timestart("Atoms loop")
         ! valence density in the atomic spheres
         !!$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(itype, ispin, ispinpr, ispin123, abc_itype, abc) &
         !!$OMP SHARED(radfun, atoms, input, enpara,  fmpi, vTot, noccbd, ev_list, we) &
         !!$OMP SHARED( eig, usdus, slab,noco, nococonv, hub1data,sym, jsp_start, jsp_end,force, cell,lapw,zmat,den,dos,banddos,ikpt,mcd,jdos,moments,denmatrix,sphhar,hub1inp,tlmplm,results,jspin,nbasfcn,bkpt,orbcomp,orb) 
         !orb probably should be private
         DO itype = 1, atoms%ntype
            abc_itype=min(itype,size(abc,2)) !abc might be only needed for a single itype
            DO ispin = jsp_start, jsp_end
               CALL timestart("abc init")
               call abc(ispin, abc_itype)%init(input, atoms, noccbd, itype)
               CALL timestop("abc init")
               IF (input%l_f) THEN
                  ! also the force coefficients, from the same matching coefficients
                  call abc(ispin, abc_itype)%calc_abc(input, atoms, sym, cell, lapw, noccbd, radfun(itype), noco, nococonv, ispin, itype, &
                                                      zMat, eig, force)
               ELSE
                  call abc(ispin, abc_itype)%calc_abc(input, atoms, sym, cell, lapw, noccbd, radfun(itype), noco, nococonv, ispin, itype, zMat)
               END IF
               DO ispinpr = jsp_start, ispin
                  ispin123 = merge(ispin, 3, ispin == ispinpr) !sometimes the "3rd" spin is the off-diagonal part
                  CALL timestart("MT dos/mcd/orbcomp/slab/orbmom")
                  !Calculate the density matrix for LDA+U and related methods
                  IF (atoms%n_u + atoms%n_opc .GT. 0) THEN
                     CALL n_mat(atoms, radfun(itype), sym, noccbd, we, abc(ispin, abc_itype), &
                                abc(ispinpr, abc_itype), den%mmpMat(:, :, :, ispin123), itype, ispin, ispinpr)
                  END IF

                  ! Determine weights for DOS and Bandstructures
                  call dos%calc_mt_dos(abc(ispin, abc_itype), abc(ispinpr, abc_itype), banddos, radfun(itype), &
                                       atoms, ev_list, itype, ikpt, ispin, ispinpr)
                  IF (l_dmdos) call dmdos%calc_dm(abc(ispin, abc_itype), abc(ispinpr, abc_itype), radfun(itype), &
                                                  atoms, sym, ev_list, itype, ikpt, ispin, ispinpr)
                  if (ispin == ispinpr) THEN
                     !No off-diagonal contributions yet
                     call mcd%calc_mt_mcd(banddos, atoms, ev_list, abc(ispin, abc_itype), itype, ikpt, ispin)
                     call orbcomp%calc_orb_comp(atoms, banddos, radfun(itype), abc(ispin, abc_itype), abc(ispin, abc_itype), &
                                                   ev_list, itype, ikpt, ispin, ispin)
                     !IF(l_coreSpec) CALL corespec_dos(atoms,usdus,ispin,atoms%lmaxd*(atoms%lmaxd+2),kpts%nkpt,ikpt,input%neig,&
                     !                                 noccbd,results%ef,banddos%sig_dos,eig,we,egVecCoeffs) 
                     ! ToDO this code has to be adjusted to not use the egVecCoeffs anymore

                     CALL slab%calc_mt_slab(itype,ispin,ikpt,atoms,ev_list,noccbd,abc(ispin,abc_itype),radfun(itype))                            
                  end if
                  !Decomposition into total angular momentum states
                  IF (banddos%l_jdos.and.ispinpr == jsp_end) call jDOS%calc_jDOS(ikpt, noccbd, ev_list, we, atoms, banddos, input, nococonv, itype, radfun(itype), abc(1, abc_itype), abc(2, abc_itype))
                     
                  IF (noco%l_soc .and. ispin == ispinpr) CALL orb%calc_orbmom(abc(ispin, abc_itype), atoms, radfun(itype), we, itype, &
                                                                              ispin, moments%clmom(:, itype, ispin))
                  IF (noco%l_soc .AND. ispin == ispinpr .AND. l_moessbauerHFF &
                      .AND. PRESENT(moessbauerParams)) &
                     CALL orb%calc_hff_orbital(atoms, radfun(itype), itype, ispin, moessbauerParams%hypFineOrbVec(:, :, itype, ispin))
                  CALL timestop("MT dos/mcd/orbcomp/slab/orbmom")

                  !Now calculate the density matrix as needed to construct the charge
                  call denmatrix(ispin, ispinpr, itype)%rhonmt(atoms, sphhar, we, noccbd, itype, &
                                                               sym, ispin==ispinpr, abc(ispin, abc_itype), abc(ispinpr, abc_itype))
               end do !loop over ispinpr
               IF (input%l_f) THEN
                  !Calculate force contributions
                  CALL addContribsA21A12(force, input, atoms, sym, cell, enpara, &
                        radfun(itype), tlmplm, vtot, abc(ispin,abc_itype), noccbd, ispin, eig, MERGE(0.5*we, we, l_socForceDn), &
                        results, jsp_start, jspin, nbasfcn, zMat, lapw, &
                                         sphhar, lapw%gvec(1, :, :), lapw%gvec(2, :, :), lapw%gvec(3, :, :), bkpt, itype)
                  IF (l_socForceDn) THEN
                     ! Spin-down spinor component in the same first-variation basis
                     CALL abcDn%init(input, atoms, noccbd, itype)
                     CALL abcDn%calc_abc(input, atoms, sym, cell, lapw, noccbd, radfun(itype), noco, nococonv, ispin, itype, &
                                         zMatDn, eig, force)
                     CALL addContribsA21A12(force, input, atoms, sym, cell, enpara, &
                           radfun(itype), tlmplm, vtot, abcDn, noccbd, ispin, eig, 0.5*we, results, jsp_start, jspin, nbasfcn, zMatDn, lapw, &
                                            sphhar, lapw%gvec(1, :, :), lapw%gvec(2, :, :), lapw%gvec(3, :, :), bkpt, itype)
                  END IF
               END IF

            END DO ! end loop over ispin
            IF (l_socForceNoco .AND. jspin == 1) THEN
               DO ispin = 1, 2
                  CALL abcSoc(ispin)%init(input, atoms, noccbd, itype)
                  CALL abcSoc(ispin)%calc_abc(input, atoms, sym, cell, lapw, noccbd, radfun(itype), noco, nococonv, ispin, itype, &
                                              zMat, eig, forceSoc(ispin))
               END DO
               CALL force_a21_soc(atoms, sym, cell, nococonv, tlmplm%rsoc, itype, noccbd, we, abcSoc(1), abcSoc(2), &
                                  forceSoc(1), forceSoc(2), force%f_a21_soc, results)
            END IF
         END DO !loop over itypes
         !!$OMP END PARALLEL DO
         call timestop("Atoms loop")
         call timestart("valence density in the interstitial and vacuum region")
         IF (atoms%n_v.GT.0) CALL nIJ_mat(lbound(abc,1),input,atoms,noccbd,radfun,we,abc,cell,kpts,ikpt,den%nIJ_llp_mmp,enpara,vTot) 

         ! valence density in the interstitial and vacuum region has to be called only once (if jspin=1) in the non-collinear case
         IF (.NOT. ((jspin .EQ. 2) .AND. noco%l_noco)) THEN
            ! valence density in the interstitial region
            CALL pwden(stars, kpts, banddos, input, fmpi, noco, nococonv, cell, atoms, sym, ikpt, &
                       jspin, lapw, noccbd, ev_list, we, eig, den, results, force%f_b8, zMat, dos)
            ! charge of each valence state in this k-point of the SBZ in the layer interstitial region of the film
            CALL slab%calc_int_slab(jspin, ikpt, stars, atoms, sym, cell, noccbd, ev_list, lapw, zMat)
            ! valence density in the vacuum region
            IF (input%film) THEN
               CALL vacden(vacuum, stars, input, cell, atoms, noco, nococonv, banddos, &
                           we, ikpt, jspin, REAL(vTot%vac(:, 1, :, :)), noccbd, ev_list, lapw, enpara%evac, den, zMat, vacdos, dos)
            END IF
            
         END IF
         call timestop("valence density in the interstitial and vacuum region")
         ! Interstitial kinetic energy density
         IF (l_doKED) THEN
            IF (.NOT. ((jspin .EQ. 2) .AND. noco%l_noco)) THEN
               CALL pwden_kinEnergyDen(stars, kpts, input, cell, atoms, sym, &
                                        ikpt, jspin, lapw, noccbd, we, kinEnergyDen, zMat)
            END IF
         END IF
         IF (input%l_sympsi .and. allocated(dos%jsym)) THEN
            CALL sympsi(lapw, jspin, sym, noccbd, cell, eig, noco, dos%jsym(:, ikpt, jspin), zMat)
         END IF
         IF (gfinp%n > 0 .AND. PRESENT(greensfImagPart)) THEN
            IF (greensfImagPart%l_calc) THEN
               IF (gfinp%l_mperp) THEN
                  DO ispin = 1, 3
                     CALL greensfBZint(ikpt, noccbd, ispin, gfinp, sym, atoms, noco, nococonv, input, kpts, &
                                       scalarGF, eigVecCoeffs, greensfBZintCoeffs)
                     CALL greensfCalcImagPart_single_kpt(ikpt, ikpt_i, ev_list, ispin, gfinp, atoms, input, kpts, noco, fmpi, &
                                                         results, greensfBZintCoeffs, greensfImagPart)
                  END DO
               ELSE
                  CALL greensfBZint(ikpt, noccbd, jsp, gfinp, sym, atoms, noco, nococonv, input, kpts, &
                                    scalarGF, eigVecCoeffs, greensfBZintCoeffs)
                  CALL greensfCalcImagPart_single_kpt(ikpt, ikpt_i, ev_list, jsp, gfinp, atoms, input, kpts, noco, fmpi, &
                                                      results, greensfBZintCoeffs, greensfImagPart)
               END IF
            END IF
         END IF
         !$acc exit data delete(zMat%data_r, zMat%data_c, zMat)
      END DO ! end of k-point loop

#ifdef CPP_MPI
      !print *,"Remaining Barriers:",size(cdnvalJob%k_list)+1,max_length_k_list
      DO nk = size(cdnvalJob%k_list) + 1, max_length_k_list
         CALL MPI_BARRIER(fmpi%MPI_COMM, ierr)
      END DO
      DO ispin = jsp_start, jsp_end
         CALL mpi_col_den(fmpi, sphhar, atoms, stars, vacuum, input, noco, ispin, dos, vacdos, &
                          results, den, mcd, slab, orbcomp, jDOS, dmdos)
         DO ispinpr = jsp_start, ispin
            DO itype = 1, atoms%ntype
               call denmatrix(ispin, ispinpr, itype)%mpi_collect(fmpi)
            end do
         END DO
      END DO
      IF (l_doKED) THEN
         CALL MPI_ALLREDUCE(MPI_IN_PLACE, kinEnergyDen%pw(:, jspin), &
                            size(kinEnergyDen%pw, 1), MPI_DOUBLE_COMPLEX, MPI_SUM, fmpi%mpi_comm, iErr)
      END IF

      ! Reduce orbital moments: each rank accumulated clmom from its own k-points.
      ! Only reduce the spin components updated in this cdnval call (jsp_start:jsp_end),
      ! because cdnval is called once per jspin for non-mperp. Reducing the full array
      ! would multiply spin-1 clmom by N_ranks on the jspin=2 call.
      IF (noco%l_soc) THEN
         CALL MPI_ALLREDUCE(MPI_IN_PLACE, moments%clmom(1,1,jsp_start), &
                            SIZE(moments%clmom(:,:,jsp_start:jsp_end)), &
                            MPI_DOUBLE_PRECISION, MPI_SUM, fmpi%mpi_comm, iErr)
         IF (l_moessbauerHFF .AND. PRESENT(moessbauerParams)) THEN
            CALL MPI_ALLREDUCE(MPI_IN_PLACE, moessbauerParams%hypFineOrbVec(1,-1,1,jsp_start), &
                               SIZE(moessbauerParams%hypFineOrbVec(:,:,:,jsp_start:jsp_end)), &
                               MPI_DOUBLE_PRECISION, MPI_SUM, fmpi%mpi_comm, iErr)
         END IF
      END IF
#endif

      IF (noco%l_soc) THEN
         DO itype = 1, atoms%ntype
            DO ispin = jsp_start, jsp_end
               CALL priv_sym_clmom(sym, cell, moments%clmom(:, itype, ispin))
            END DO
         END DO
         ! Orbital hyperfine field: symmetrize <L/r^3> like clmom, project on the spin axis
         IF (l_moessbauerHFF .AND. PRESENT(moessbauerParams)) THEN
            DO itype = 1, atoms%ntype
               spinAxis = priv_spin_axis(noco, nococonv, itype)
               DO ispin = jsp_start, jsp_end
                  DO l = -1, 3
                     CALL priv_sym_clmom(sym, cell, moessbauerParams%hypFineOrbVec(:, l, itype, ispin))
                     moessbauerParams%hypFineContribs(l, itype, ispin, 3) = &
                        DOT_PRODUCT(spinAxis, moessbauerParams%hypFineOrbVec(:, l, itype, ispin))
                  END DO
               END DO
            END DO
         END IF
      END IF

      IF (gfinp%n > 0 .AND. PRESENT(greensfImagPart)) THEN
         IF (greensfImagPart%l_calc) THEN
            call timestart("Green's function: Imag Part collect")
            do ispin = MERGE(1, jsp_start, gfinp%l_mperp), MERGE(3, jsp_end, gfinp%l_mperp)
               CALL greensfImagPart%collect(ispin, fmpi%mpi_comm)
            end do
            call timestop("Green's function: Imag Part collect")
         END IF
      END IF

      IF (fmpi%irank == 0) THEN
         call timestart("print l-like charge")
         DO itype = 1, atoms%ntype
            call print_l_like_charge(lbound(denmatrix, 1), atoms, radfun(itype), denmatrix, itype)
         ENDDO
         call timestop("print l-like charge")
         IF (l_moessbauerHFF .AND. PRESENT(moessbauerParams)) THEN
            DO itype = 1, atoms%ntype
               DO ispin = jsp_start, jsp_end
                  moessbauerParams%hypFineContribs(:, itype, ispin, 1) = moessbauerParams%hypFineContribs(:, itype, ispin, 1) &
                     + denmatrix(ispin, ispin, itype)%hff_contact(radfun(itype), atoms, itype, ispin)
                  moessbauerParams%hypFineContribs(:, itype, ispin, 2) = moessbauerParams%hypFineContribs(:, itype, ispin, 2) &
                     + denmatrix(ispin, ispin, itype)%hff_dipolar(radfun(itype), atoms, sphhar, sym, itype, ispin, &
                                                                  priv_spin_axis(noco, nococonv, itype))
               END DO
            END DO
         END IF
         CALL timestart("denmatrix_to_full")
         !$OMP PARALLEL DO PRIVATE(itype, ispin, ispinpr) DEFAULT(NONE) SHARED(radfun,jsp_start,jsp_end,denmatrix, atoms, fmpi,hub1data,enpara,den, input, sphhar, noco, sym, vTot, moments)
         DO itype = 1, atoms%ntype
            DO ispin = jsp_start, jsp_end
               do ispinpr=jsp_start, ispin
                  call denmatrix(ispin,ispinpr,itype)%to_full_density(ispin,ispinpr, itype, input, &
                                           sphhar, atoms, noco, sym, radfun(itype),  den%mt, moments=moments)
               enddo
            enddo
         END DO
         !$OMP END PARALLEL DO
         CALL timestop("denmatrix_to_full")
         IF (l_doKED) THEN
            CALL timestart("denmatrix_to_kinEnergyDen")
            DO itype = 1, atoms%ntype
               call denmatrix(jspin, jspin, itype)%to_kinetic_energy_density( &
                    jspin, jspin, itype, input, sphhar, atoms, noco, sym, radfun(itype), &
                    kinEnergyDen%mt)
            END DO
            CALL timestop("denmatrix_to_kinEnergyDen")
         END IF
         call timestart("write mtCharges")
         IF (l_coreSpec) CALL corespec_ddscs(jspin, input%jspins)
         DO ispin = jsp_start, jsp_end
            IF (input%cdinf) THEN
               WRITE (oUnit, FMT=8210) ispin
8210           FORMAT(/, 5x, 'check continuity of cdn for spin=', i2)
               CALL checkDOPAll(input, sphhar, stars, atoms, sym, vacuum, cell, den, ispin)
            END IF
            IF (input%l_f) CALL force_a8(input, atoms, sym, sphhar, ispin, vTot%mt(:, :, :, ispin), den%mt, force, fmpi, results)
         END DO
         CALL closeXMLElement('mtCharges')
         call timestop("write mtCharges")
      END IF

      CALL timestop("cdnval")

   END SUBROUTINE cdnval

   FUNCTION priv_spin_axis(noco, nococonv, itype) RESULT(spinAxis)
      ! Spin quantization axis of atom type itype in the global frame (as in orbMoments)
      TYPE(t_noco),     INTENT(IN) :: noco
      TYPE(t_nococonv), INTENT(IN) :: nococonv
      INTEGER,          INTENT(IN) :: itype
      REAL                         :: spinAxis(3)

      REAL :: theta, phi

      theta = 0.0
      phi = 0.0
      IF (noco%l_noco) THEN
         theta = nococonv%beta(itype)
         phi = nococonv%alph(itype)
      ELSE IF (noco%l_soc) THEN
         theta = nococonv%theta
         phi = nococonv%phi
      END IF
      spinAxis = (/SIN(theta)*COS(phi), SIN(theta)*SIN(phi), COS(theta)/)
   END FUNCTION priv_spin_axis

   SUBROUTINE priv_sym_clmom(sym, cell, L)
      ! Symmetrize the orbital moment pseudovector L over all crystal symmetry
      ! operations. L is accumulated from the symmetry-reduced BZ: each
      ! representative k-point carries the full star weight but contributes
      ! only its own L value, not the average over all star members. For
      ! components of L that are invariant under the symmetry group this is
      ! exact, but components that are not invariant acquire spurious
      ! contributions. Averaging det(R)*R_cart*L over all operations projects
      ! L onto the physically correct invariant subspace regardless of crystal
      ! structure or magnetization direction.
      IMPLICIT NONE
      TYPE(t_sym),  INTENT(IN)    :: sym
      TYPE(t_cell), INTENT(IN)    :: cell
      REAL,         INTENT(INOUT) :: L(3)

      INTEGER :: iop, det
      REAL    :: L_sum(3), mrot_r(3,3), R_cart(3,3), amatinv(3,3)

      ! cell%bmat = tpi_const * amat^{-1}  (see types_cell.f90)
      amatinv = cell%bmat / tpi_const

      L_sum = 0.0
      DO iop = 1, sym%nop
         mrot_r = REAL(sym%mrot(:, :, iop))
         R_cart = MATMUL(cell%amat, MATMUL(mrot_r, amatinv))
         det = sym%mrot(1,1,iop)*(sym%mrot(2,2,iop)*sym%mrot(3,3,iop) - sym%mrot(2,3,iop)*sym%mrot(3,2,iop)) &
              -sym%mrot(1,2,iop)*(sym%mrot(2,1,iop)*sym%mrot(3,3,iop) - sym%mrot(2,3,iop)*sym%mrot(3,1,iop)) &
              +sym%mrot(1,3,iop)*(sym%mrot(2,1,iop)*sym%mrot(3,2,iop) - sym%mrot(2,2,iop)*sym%mrot(3,1,iop))
         L_sum = L_sum + det * MATMUL(R_cart, L)
      END DO
      L = L_sum / sym%nop
   END SUBROUTINE priv_sym_clmom

   !TODO: this has to be added again...
   !IF(gfinp%n>0 .AND. PRESENT(greensfImagPart)) THEN
   !IF(greensfImagPart%l_calc) THEN
   !do ispin = MERGE(1,jsp_start,gfinp%l_mperp),MERGE(3,jsp_end,gfinp%l_mperp)
   !  CALL greensfBZint(ikpt,noccbd,ispin,gfinp,sym,atoms,noco,nococonv,input,kpts,&
   !                    scalarGF,egVecCoeffs,greensfBZintCoeffs) !TODO
   !  CALL greensfCalcImagPart_single_kpt(ikpt,ikpt_i,ev_list,ispin,gfinp,atoms,input,kpts,noco,fmpi,&
   !                    results,greensfBZintCoeffs,greensfImagPart)
   !enddo
   !ENDIF
   !ENDIF

END MODULE m_cdnval
