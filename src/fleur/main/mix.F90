!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_mix

  !------------------------------------------------------------------------
  !  mixing of charge densities or potentials:
  !    IMIX = 0 : linear mixing
  !    IMIX = 3 : Broyden's First method
  !    IMIX = 5 : Broyden's Second method
  !    IMIX = 7 : Generalized Anderson method
  !------------------------------------------------------------------------

   use m_juDFT
   use m_constants
   use m_cdn_io
   use m_dfpt_cdn_io, only: writeDfptDensity
   use m_stmix
   use m_broyden
   use m_qfix
   use m_umix
   use m_vmix
   use m_checkMMPmat
   use m_kerker
   use m_pulay
   use m_a_pulay
   use m_anderson_sf
   use m_types_mixvector
   use m_distance
   use m_mixing_history
   use m_RelaxSpinAxisMagn
   use m_plot
   use m_types_atoms
   use m_types_cell
   use m_types_field
   use m_types_input
   use m_types_mpi
   use m_types_noco
   use m_types_nococonv
   use m_types_potden
   use m_types_misc
   use m_types_sliceplot
   use m_types_sphhar
   use m_types_stars
   use m_types_sym
   use m_types_vacuum
   use m_types_xcpot
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: mix_charge
contains

  SUBROUTINE mix_charge( field,   fmpi,&
       stars, atoms, sphhar, vacuum, input, sym, cell, noco, nococonv,&
         archiveType, xcpot, iteration, inDen, outDen, results, coreDen, l_runhia, sliceplot,&
         dfpt_tag, inTau, outTau, dfpt_qvec)

    implicit none


    type(t_input),     intent(in)    :: input
    type(t_vacuum),    intent(in)    :: vacuum
    type(t_noco),      intent(in)    :: noco
    type(t_nococonv),  intent(in)    :: nococonv
    TYPE(t_sym),TARGET,INTENT(in)    :: sym
    TYPE(t_stars),TARGET,INTENT(in)  :: stars
    TYPE(t_cell),TARGET,INTENT(in)   :: cell
    TYPE(t_sphhar),TARGET,INTENT(in) :: sphhar
    type(t_field),     intent(inout) :: field
    TYPE(t_sliceplot), INTENT(IN)    :: sliceplot

    type(t_mpi),       intent(in)    :: fmpi
    TYPE(t_atoms),TARGET,INTENT(in)  :: atoms
    class(t_xcpot), intent(in)       :: xcpot
    type(t_potden),    intent(inout) :: outDen
    type(t_results),   intent(inout) :: results
    type(t_potden),    intent(inout) :: inDen
    integer,           intent(in)    :: archiveType
    integer,           intent(inout) :: iteration
    LOGICAL,           INTENT(IN)    :: l_runhia

    
    type(t_potden), OPTIONAL , intent(inout) :: coreDen
    CHARACTER(len=*), OPTIONAL, INTENT(IN) :: dfpt_tag
    REAL,             OPTIONAL, INTENT(IN) :: dfpt_qvec(3)
    ! MetaGGA kinetic energy densities: mixed with the coefficients of the density (passive)
    type(t_potden), OPTIONAL, INTENT(INOUT) :: inTau, outTau

    real                             :: fix
    type(t_potden)                   :: resDen, vYukawa
    TYPE(t_mixvector),ALLOCATABLE    :: sm(:), fsm(:)
    TYPE(t_mixvector)                :: fsm_mag
    LOGICAL                          :: l_densitymatrix, l_firstItU, l_firstItV, l_densitymatrixV, ldavLinMix, l_dfpt
    INTEGER                          :: it,maxiter
    REAL                             :: sf_new_mode_eig,sf_step_rel,sf_push_rel,sf_res_along_dir_rel
    INTEGER                          :: sf_escape_state
    LOGICAL                          :: sf_restart
    INTEGER                          :: indStart_noDenmatmixing, indEnd_noDenmatmixing
    LOGICAL                          :: l_exist


    CALL timestart("Charge Density Mixing")
    l_densitymatrix = .FALSE.
    l_densitymatrixV = .FALSE.
    l_firstItU = .FALSE.
    l_firstItV = .FALSE.
    ldavLinMix = .FALSE.
    l_dfpt = PRESENT(dfpt_tag)
    !The density/potential matrices for DFT+U are split into two parts
    ! 1:atoms%n_u Are the elements for normal DFT+U
    ! atoms%n_u+1:atoms%n_u+atoms%n_hia are the elements for DFT+Hubbard 1
    ! atoms%n_u+atoms%n_hia+1:atoms%n_u+atoms%n_hia+atoms%n_opc are the elements for DFT+OPC
    !The latter are never mixed and held constant
    indStart_noDenmatmixing = atoms%n_u + 1
    indEnd_noDenmatmixing = atoms%n_u + atoms%n_hia + atoms%n_opc

    IF (atoms%n_u>0) THEN
       l_firstItU = ALL(inDen%mmpMat(:,:,1:atoms%n_u,:)==0.0)
       l_densitymatrix=.NOT.input%ldaulinmix.AND..NOT.l_firstItU
       IF (fmpi%irank==0) CALL u_mix(input,atoms,noco,inDen%mmpMat,outDen%mmpMat)
    ENDIF

    IF (atoms%n_v.GT.0) THEN
       l_firstItV = ALL(inDen%nIJ_llp_mmp(:,:,:,:).EQ.0.0)
       l_densitymatrixV = .NOT.ldavlinmix.AND..NOT.l_firstItV
       IF (fmpi%irank==0) CALL v_mix(input,atoms,noco,inDen%nIJ_llp_mmp,outDen%nIJ_llp_mmp)
    ENDIF

    CALL timestart("Reading of distances")
    IF (iteration==1) CALL mixvector_reset(.TRUE.)
    ! History files do not contain tau, so a run that mixes tau never continues an old history
    IF (iteration==1 .AND. PRESENT(inTau)) CALL mixing_history_reset(fmpi)
    CALL mixvector_init(fmpi%mpi_comm,l_densitymatrix,l_densitymatrixV,input,vacuum,noco,stars,cell,sphhar,atoms,sym,l_dfpt,&
                        l_tau=PRESENT(inTau))
    CALL timestart("read history")
    IF (.NOT.l_dfpt) THEN
      CALL mixing_history_open(fmpi,input%maxiter)
    ELSE
      CALL mixing_history_open(fmpi,input%maxiter,dfpt_history_basename(dfpt_tag))
    END IF

    CALL timestop("read history")
    maxiter=MERGE(1,input%maxiter,input%imix==0)
    IF (.NOT.l_dfpt) THEN
      CALL mixing_history(input%imix,maxiter,inden,outden,sm,fsm,it,vacuum%nmzxyd,inTau=inTau,outTau=outTau)
    ELSE
      IF (iteration==1) CALL dfpt_mixing_history_reset()
      CALL mixing_history(input%imix,maxiter,inden,outden,sm,fsm,it,vacuum%nmzxyd)
    END IF

    IF (.NOT.l_dfpt) THEN
      CALL distance(fmpi%irank,cell%vol,input%jspins,vacuum%nmzxyd,fsm(it),inDen,outDen,results,fsm_Mag)
    ELSE
      ! TODO: For now dfpt_distance handles Re/Im separately. Maybe that is not all to necessary.
      CALL dfpt_distance(fmpi%irank,cell%vol,input%jspins,vacuum%nmzxyd,fsm(it),inDen,outDen,results,fsm_Mag)
    END IF
    CALL timestop("Reading of distances")

    IF (.NOT.l_dfpt) THEN
      ! Preconditioner for relaxation of Magnetic moments
      CALL timestart("Preconditioner(M)")
      !if (results%last_distance<0.5) 
      call precond_noco(it,vacuum,sphhar,stars,sym ,cell,noco,nococonv,input,atoms,inden,outden,coreden,fsm(it))
      CALL timestop("Preconditioner(M)")
    END IF



    ! KERKER PRECONDITIONER
    IF( input%preconditioning_param /= 0 .AND. .NOT.l_dfpt)  THEN
       CALL timestart("Preconditioner")
       CALL kerker( field,  fmpi, &
                    stars, atoms, sphhar, vacuum, input, sym, cell, noco, nococonv,&
                      inDen, outDen, fsm(it) )
       !Store modified density in history
       CALL timestart("kerker: history_store")
       CALL mixing_history_store(fsm(it))
       CALL timestop("kerker: history_store")
       CALL timestop("Preconditioner")
    END IF

    if (atoms%n_u>0.and.fmpi%irank.ne.0.and.input%ldaulinmix) inden%mmpMat(:,:,:atoms%n_u,:)=0.0
    if (atoms%n_v>0.and.fmpi%irank.ne.0.and.ldavlinmix) inden%nIJ_llp_mmp(:,:,:,:) = 0.0

    !mixing of the densities
    CALL timestart("Mixing")
    SELECT CASE(input%imix)
    CASE(0)
       IF (fmpi%irank==0) WRITE(oUnit, fmt='(a,f10.5,a,f10.5)' ) &
            'STRAIGHT MIXING: alpha=',input%alpha," spin-mixing=",MERGE(input%alpha*input%spinf,0.,input%jspins>1)
       CALL stmix(atoms,input,noco,fsm(it),fsm_mag,sm(it))
    CASE(3,5)
       CALL judft_error("Broyden 1/2 method not implemented")
    CASE(7)
       IF (fmpi%irank==0) WRITE(oUnit, fmt='(a,f10.5,a,i0)' ) &
            'GENERALIZED ANDERSON MIXING: alpha=',input%alpha," History-length=",it-1
       Call broyden(input%alpha,fsm,sm,l_dfpt)
    CASE(6)
       CALL anderson_sf(input%alpha,fsm,sm,l_dfpt,sf_new_mode_eig,sf_step_rel,sf_restart,sf_escape_state, &
                        sf_push_rel,sf_res_along_dir_rel)
       IF (fmpi%irank==0) WRITE(oUnit, fmt='(a,f10.5,a,i0,a,es10.3,a,es10.3,a,i0,a,es10.3,a,f8.4,a,l1)' ) &
            'SADDLE-FREE ANDERSON MIXING: alpha=',input%alpha," History-length=",it-1, &
            " new unstable mode=",sf_new_mode_eig," step/(alpha*|F|)=",sf_step_rel," escape state=",sf_escape_state, &
            " push/(alpha*|F|)=",sf_push_rel," F_u/F_u,max=",sf_res_along_dir_rel," history restarted=",sf_restart
       IF (sf_restart) CALL mixing_history_limit(1)
    CASE(9)
       IF (fmpi%irank==0) WRITE(oUnit, fmt='(a,f10.5,a,i0,a,i0)' ) &
            'PULAY MIXING: alpha=',input%alpha," History-length=",it-1,"/",input%maxiter
       CALL pulay(input%alpha,fsm,sm,0,l_dfpt)
    CASE(11)
       IF (fmpi%irank==0) WRITE(oUnit, fmt='(a,f10.5,a,i0,a,i0)' ) &
            'PERIODIC PULAY MIXING: alpha=',input%alpha," History-length=",it-1,"/",input%maxiter
       CALL pulay(input%alpha,fsm,sm,input%maxiter,l_dfpt)
    CASE(13)
       IF (fmpi%irank==0) WRITE(oUnit, fmt='(a,f10.5,a,i0,a,i0)' ) &
            'RESTARTED PULAY MIXING: alpha=',input%alpha," History-length=",it-1,"/",input%maxiter
       CALL pulay(input%alpha,fsm,sm,0,l_dfpt)
       IF (it==input%maxiter) CALL mixing_history_limit(0) !Restarting Pulay
    CASE(15)
       IF (fmpi%irank==0) WRITE(oUnit, fmt='(a,f10.5,a,i0,a,i0)' ) &
            'ADAPTED PULAY MIXING: alpha=',input%alpha," History-length=",it-1,"/",input%maxiter
       CALL a_pulay(input%alpha,fsm,sm,l_dfpt)
    CASE DEFAULT
       CALL judft_error("Unknown Mixing schema")
    END SELECT
    CALL timestop("Mixing")

    CALL timestart("Postprocessing")
    !extracte mixed density
    inDen%pw=0.0;inDen%mt=0.0
    IF (l_dfpt) inDen%mtIm=0.0
    IF (ALLOCATED(inDen%vac)) inden%vac=0.0
    IF (ALLOCATED(inDen%mmpMat).AND.l_densitymatrix) inden%mmpMat(:,:,:atoms%n_u,:)=0.0
    IF (ALLOCATED(inDen%nIJ_llp_mmp).AND.l_densitymatrixV) inden%nIJ_llp_mmp(:,:,:,:)=CMPLX(0.0,0.0)
    IF (PRESENT(inTau)) THEN
      ! to_density collects by summation over the PEs
      inTau%pw=0.0; inTau%mt=0.0
      IF (ALLOCATED(inTau%vac)) inTau%vac=0.0
      IF (ALLOCATED(inTau%mmpMat)) inTau%mmpMat=0.0
      IF (ALLOCATED(inTau%nIJ_llp_mmp)) inTau%nIJ_llp_mmp=CMPLX(0.0,0.0)
    END IF
    IF (.NOT.l_dfpt) THEN
      CALL sm(it)%to_density(inDen,vacuum%nmzxyd,tau=inTau)
    ELSE
      CALL sm(it)%to_density(inDen,vacuum%nmzxyd)
    END IF

    IF (atoms%n_u>0.AND.l_firstItU) THEN
       !No density matrix was present
       !but is now created...
       inden%mmpMAT(:,:,:atoms%n_u,:)=outden%mmpMat(:,:,:atoms%n_u,:)
       !Delete the history without U
       CALL mixing_history_reset(fmpi)
       CALL mixvector_reset()
    ENDIF

    IF (atoms%n_v>0.AND.l_firstItV) THEN
       !No density matrix was present
       !but is now created...
       inden%nIJ_llp_mmp(:,:,:,:) = outden%nIJ_llp_mmp(:,:,:,:)
       !Delete the history without U
       CALL mixing_history_reset(fmpi)
       CALL mixvector_reset()
    ENDIF


    IF(atoms%n_u>0) THEN
       !When the mixing of the density matrix is done together
       !with the charge density depending on the mixing scheme
       !it can become unstable
       !Check whether the mixed density matrix makes sense
       !And correct invalid elements
       CALL checkMMPmat(1,atoms%n_u,l_densitymatrix,fmpi,atoms,input,outden,inden)
    ENDIF

    IF(atoms%n_hia+atoms%n_opc>0) THEN
       !For LDA+HIA we don't use any mixing of the density matrices we just pass it on
       inDen%mmpMat(:,:,indStart_noDenmatmixing:indEnd_noDenmatmixing,:) = &
               outDen%mmpMat(:,:,indStart_noDenmatmixing:indEnd_noDenmatmixing,:)
       IF(l_runhia) THEN
          iteration = 1
          CALL mixing_history_reset(fmpi)
          CALL mixvector_reset()
       ENDIF
    ENDIF

    if(iteration == 1 .and. xcpot%vx_is_MetaGGA()) then
       CALL mixing_history_reset(fmpi)
       CALL mixvector_reset()
    endif

    call timestart("qfix")
    !fix charge of the new density
    IF (fmpi%irank==0.AND..NOT.l_dfpt) CALL qfix(fmpi,stars,nococonv,atoms,sym,vacuum, sphhar,input,cell,field,inDen,noco%l_noco,.FALSE.,.FALSE.,.FALSE., fix)
    call timestop("qfix")

    CALL stars%fill_2nd_vac(vacuum,inDen%vac)

    call timestart("Density output")
    !write out mixed density (but not for a plotting run)
    IF ((fmpi%irank==0).AND.(sliceplot%iplot==0)) THEN
       IF (.NOT.l_dfpt) THEN
          IF (fmpi%irank==0.and..NOT.judft_was_argument("-store_all").AND..NOT.l_dfpt) THEN
             INQUIRE(file='cdn_old.hdf',exist=l_exist)
             IF (l_exist) CALL system("rm cdn_old.hdf")
             CALL system("mv cdn.hdf cdn_old.hdf")
          END IF
          CALL writeDensity(stars,noco,vacuum,atoms,cell,sphhar,input,sym ,archiveType,CDN_INPUT_DEN_const,&
               1,results%last_distance,results%ef,results%last_mmpmatDistance,results%last_occDistance,.TRUE.,inDen,b_constr=nococonv%b_con)
          CALL writeCoreDensity(input,atoms,outDen%mtCore,inDen%tec,inDen%qint)
       ELSE
          CALL writeDfptDensity(stars,noco,vacuum,atoms,cell,sphhar,input,sym,archiveType,dfpt_tag,dfpt_qvec,results%last_distance,results%ef,inDen)
       END IF
    END IF

#ifdef CPP_HDF
    ! TODO: Could be a neat option for DFPT as well.
    IF (fmpi%irank==0.and.judft_was_argument("-last_extra").AND..NOT.l_dfpt) THEN
       INQUIRE(file='cdn_last.hdf',exist=l_exist)
       IF (l_exist) CALL system("rm cdn_last.hdf")
       CALL writeDensity(stars,noco,vacuum,atoms,cell,sphhar,input,sym ,archiveType,CDN_INPUT_DEN_const,&
            1,results%last_distance,results%ef,results%last_mmpmatDistance,results%last_occDistance,.TRUE.,&
            inDen,inFilename='cdn_last')
       CALL writeCoreDensity(input,atoms,outDen%mtCore,inDen%tec,inDen%qint,'cdn_last')
    END IF
#endif
    call timestop("Density output")
    inDen%iter = inDen%iter + 1

    CALL timestop("Postprocessing")
    CALL timestop("Charge Density Mixing")
  END SUBROUTINE mix_charge

END MODULE m_mix
