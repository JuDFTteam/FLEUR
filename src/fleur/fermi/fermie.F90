!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions 
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_fermie
  USE m_juDFT
#ifdef CPP_MPI 
   use mpi 
#endif 
   use m_constants
   use m_outfile
   use m_eig66_io, only: read_eig, write_eig
   use m_sort
   use m_fertri
   use m_ferhis
   use m_fergwt
   use m_fertetra
   use m_xmlOutput
   use m_types_cell
   use m_types_input
   use m_types_kpts
   use m_types_mpi
   use m_types_noco
   use m_types_misc
   implicit none
   private
   public :: fermie
  !-----------------------------------------------------------------------
  !     determines the fermi energy by
  !            gaussian-integration method                          c.l.fu
  !            triangular method (or tetrahedrons)
  !            or fermi-function                                    p.kurz
  !----------------------------------------------------------------------
CONTAINS
  SUBROUTINE fermie(eig_id,fmpi,kpts,input,noco,e_min,cell,results,l_output_param)

    !---------------------------------------------------f--------------------
    !
    !     a fist (T=0) approximation to the fermi-energy is determined
    !     by:
    !           zelec = sum { spindg * we }
    !                       e=<ef
    !
    !     TREE STRUCTURE: fermie----sort
    !                           ----fergwt
    !                           ----fertri---triang
    !                                     |--dosint
    !                                     |--dosef -- trisrt
    !                                     +--doswt
    !                           ----ferhis---ef_newton
    !
    !-----------------------------------------------------------------------


    IMPLICIT NONE

    TYPE(t_results), INTENT(INOUT) :: results
    TYPE(t_mpi),     INTENT(IN)    :: fmpi
    TYPE(t_input),   INTENT(IN)    :: input
    TYPE(t_noco),    INTENT(IN)    :: noco
    TYPE(t_cell),    INTENT(IN)    :: cell
    TYPE(t_kpts),    INTENT(IN)    :: kpts
    !     ..
    !     .. Scalar Arguments ..
    INTEGER, INTENT (IN) :: eig_id
    REAL,INTENT(IN)      :: e_min
    !     .. Logical Arguments ..
    LOGICAL,INTENT(IN),OPTIONAL :: l_output_param
    !     ..
    !     .. Array Arguments ..
    !REAL,    INTENT (OUT):: w(:,:,:) !(input%neig,kpts%nkpt,dimension%jspd)
    !     ..
    !     .. Local Scalars ..
    REAL del  ,spindg,ssc ,ws,zc,weight,efermi,seigv,bandgap,sigma
    INTEGER i,idummy,j,jsp,k,l,n,nbands,nstef,nv,nmat,nspins,ex,min_kpt
    INTEGER n_help,m_spins,mspin,sslice(2)
    LOGICAL :: l_output,l_output_stored
    !     ..
    !     .. Local Arrays ..
    !
    INTEGER :: idxeig(SIZE(results%w_iks)),idxjsp(SIZE(results%w_iks)),idxkpt(SIZE(results%w_iks)),INDEX(SIZE(results%w_iks))
    REAL    :: energies(SIZE(results%w_iks)),we(SIZE(results%w_iks))
    REAL    :: fixedMomentFermiEnergies(2) ,zelec
    real,allocatable :: w_iks(:,:,:),we_stored(:)
    real              :: seigv_stored,ef_stored(3), spinDepTS(2)
    CHARACTER(LEN=20)    :: attributes(5)

    !--- J constants
    !--- J constants

#ifdef CPP_MPI
    INTEGER, PARAMETER :: comm = MPI_COMM_SELF
    INTEGER*4 :: nv_mpi(2)
    INTEGER ierr
#endif

    !     ..
    !     ..
    !***********************************************************************
    !                  ABBREVIATIONS
    !
    !     eig        : array of eigenvalues
    !     wtkpt      : list of the weights of each k-point (from inp-file)
    !     energies   : linear list of the eigenvalues
    !     we         : list of weights of the eigenvalues in e
    !     zelec      : number of electrons
    !     spindg     : spindegeneracy (2 in nonmagnetic calculations)
    !     seigv      : weighted sum of the occupied valence eigenvalues
    !     ts         : entropy contribution to the free energy
    !
    !***********************************************************************
    !     .. Data statements ..
    DATA del/1.0e-6/

    ! initiliaze e
    energies = 0

    ! Logical that controls the output
    IF (.NOT.present(l_output_param)) THEN
      l_output = .true.
    ELSE
      l_output = l_output_param
    ENDIF

    IF ( fmpi%irank == 0 .and. l_output) WRITE (out_unit(OUT_DETAILED),FMT=8000)
8000 FORMAT (/,/,1x,'fermi energy and band-weighting factors:')
    !
    !---> READ IN EIGENVALUES
    !

    zelec=input%zelec
    if (noco%l_soc .AND. (.NOT. noco%l_noco)) zelec = zelec*2.0
    spindg = 2.0/REAL(input%jspins)
    n = 0
    ssc = 0.0
    n_help = 0
    !
    !---> pk non-collinear
    IF (noco%l_noco) THEN
       nspins = 1
    ELSE
       nspins = input%jspins
    ENDIF
    !---> pk non-collinear
    !
    IF (fmpi%irank == 0. .and. .NOT.judft_was_argument("-minimalOutput") .and. l_output) CALL openXMLElementNoAttributes('eigenvalues')
    
    DO jsp = 1,nspins
       DO  k = 1,kpts%nkpt
          IF (fmpi%irank == 0) THEN
             if(input%eig66(1))CALL read_eig(eig_id,k,jsp,neig=results%neig(k,jsp),eig=results%eig(:,k,jsp))
             if (l_output) then
             WRITE (out_unit(OUT_DETAILED),'(a2,3f10.5,a12,f12.6)') 'at',kpts%bk(:,k), " k-weight:", kpts%wtkpt(k)
             WRITE (out_unit(OUT_DETAILED),'(i5,a14)') results%neig(k,jsp),' eigenvalues :'
             WRITE (out_unit(OUT_DETAILED),'(8f12.6)') (results%eig(i,k,jsp),i=1,results%neig(k,jsp))
             end if
             IF(.NOT.judft_was_argument("-minimalOutput") .and. l_output) THEN
                attributes = ''
                WRITE(attributes(1),'(i0)') jsp
                WRITE(attributes(2),'(i0)') k
                WRITE(attributes(3),'(f15.8)') kpts%bk(1,k)
                WRITE(attributes(4),'(f15.8)') kpts%bk(2,k)
                WRITE(attributes(5),'(f15.8)') kpts%bk(3,k)
                CALL writeXMLElementPoly('eigenvaluesAt',(/'spin','ikpt','k_x ','k_y ','k_z '/),attributes,results%eig(1:results%neig(k,jsp),k,jsp))
             END IF
          END IF
#ifdef CPP_MPI
          CALL MPI_BARRIER(fmpi%mpi_comm,ierr)
#endif
       END DO
    ENDDO
    !finished reading of eigenvalues
    IF (fmpi%irank == 0 .and. .NOT.judft_was_argument("-minimalOutput") .and. l_output) CALL closeXMLElement('eigenvalues')
  IF (fmpi%irank == 0) THEN

    IF (.NOT.input%isFixedMomentCalc) THEN
       !this is a standard calculation
       m_spins=1
    else
       !total moment is fixed
       m_spins=2
    END IF

    spinDepTS = 0.0
    results%seigv = 0.0e0
    do mspin=1,m_spins
       IF (m_spins    == 1) THEN
          sslice = (/1,nspins/)
       ELSE
          sslice = (/mspin,mspin/)
          nspins = 1
       ENDIF
       n = 0
       DO jsp = sslice(1),sslice(2)
          !Generate a list of energies
          DO  k = 1,kpts%nkpt
             !
             !--->          STORE EIGENVALUES AND WEIGHTS IN A LINEAR LIST. AND MEMORIZE
             !--->          CONECTION TO THE ORIGINAL ARRAYS
             !
             DO  j = 1,results%neig(k,jsp)
                energies(n+j) = results%eig(j,k,jsp)
                we(n+j) = kpts%wtkpt(k)
                idxeig(n+j) = j+n_help
                idxkpt(n+j) = k
                idxjsp(n+j) = jsp
             END DO
             !--->          COUNT THE NUMBER OF EIGENVALUES
             n = n + results%neig(k,jsp)
          END DO
       END DO

       CALL sort(index(:n),energies)

       !     Check if no deep eigenvalue is found
       IF (e_min-MINVAL(energies(1:n))>1.0) THEN
          if (l_output) then
             WRITE(oUnit,*) 'WARNING: Too low eigenvalue detected:'
             WRITE(oUnit,*) 'min E=', MINVAL(energies(1:n)),' min(enpara)=',e_min
          endif
          CALL juDFT_warn("Too low eigenvalue detected",calledby="fermi", &
                          hint ="If the lowest eigenvalue is more than 1Htr below "//&
                                "the lowest energy parameter, you probably have picked up"//&
                                " a ghoststate")
       END IF

       if (abs(input%charge_excited)>0.0) &
         call judft_warn("Use the exited charge feature only in spin-polarized calculations")
       DO ex=merge(4,1,abs(input%charge_excited)>0.0),1,-1
         !
         !---> DETERMINE EF BY SUMMING WEIGHTS
         !
         weight = zelec/spindg
         select case(ex)
         case(4)
            weight = weight+input%charge_excited/spindg
            l_output_stored=l_output
            l_output=.false.
            we_stored=we
         case(3)
            weight = weight-(input%charge_excited+input%charge_shift)/spindg
            we_stored=we
         case(2)   
            weight = weight-input%charge_shift/spindg
            we_stored=we
         end select

         seigv=0.0
         IF(m_spins /= 1) weight = weight/2.0  -(mspin-1.5)*input%fixed_moment
         ws = 0.0e0
         l = 0
         DO WHILE ((ws+del).LT.weight)
            l = l + 1
            IF (l.GT.n) THEN
               IF ( fmpi%irank == 0 .and. l_output) THEN
                  WRITE (oUnit,FMT=8010) n,ws,weight
               END IF
               CALL juDFT_error("Not enough wavefunctions",calledby="fermie")
   8010         FORMAT (/,10x,'error: not enough wavefunctions.',i10,2d20.10)
            END IF
            ws = ws + we(INDEX(l))
            seigv =seigv + energies(INDEX(l))*we(INDEX(l))*spindg
            !IF (l_output) WRITE (oUnit,FMT='(2f10.7)') energies(index(l)),we(index(l))
         END DO
         results%ef = -100000.0
         IF(l.GT.0) THEN
            results%ef = energies(INDEX(l))
         END IF
         nstef = l
         zc = zelec
         IF(m_spins /= 1) THEN
            zc = zc/2.0-(mspin-1.5)*input%fixed_moment
            idxjsp = 1 !assume single spin in following calculations
            if (l_output) then 
               IF (mspin == 1) THEN
                  WRITE(out_unit(OUT_DETAILED),*) "Fixed total moment calculation"
                  WRITE(out_unit(OUT_DETAILED),*) "Moment:",input%fixed_moment
                  write(out_unit(OUT_DETAILED),*) "First Spin:"
               ELSE
                  WRITE(out_unit(OUT_DETAILED),*) "Second Spin:"
               ENDIF
            end if 
         ENDIF

         IF ( fmpi%irank == 0 .and. l_output) WRITE (out_unit(OUT_DETAILED),FMT=8020) results%ef,nstef,seigv,ws,ssc

         !+po
         results%ts = 0.0
         !-po
         results%w_iks(:,:,sslice(1):sslice(2)) = 0.0
         results%bandgap = 0.0
         IF(input%bz_integration==BZINT_METHOD_HIST) THEN
            CALL ferhis(input%tkb,kpts,fmpi,index,idxeig,idxkpt,idxjsp,nspins, n,&
                  nstef,ws,spindg,weight,energies,results%neig(:,sslice(1):sslice(2)),&
                  we, noco,cell,results%ef,results%seigv,results%w_iks(:,:,sslice(1):sslice(2)),results,spinDepTS(sslice(1):sslice(2)),l_output)
            IF (mspin.EQ.2) THEN
               results%ts = spinDepTS(1) + spinDepTS(2)
            END IF
         ELSE IF (input%bz_integration==BZINT_METHOD_GAUSS) THEN
            CALL fergwt(kpts,input,zelec,fmpi,results%neig(:,sslice(1):sslice(2)), results%eig(:,:,sslice(1):sslice(2)),&
                        results%ef,results%w_iks(:,:,sslice(1):sslice(2)),results%seigv,l_output)
         ELSE IF (input%bz_integration==BZINT_METHOD_TRIA) THEN
            CALL fertri(input,noco,kpts,fmpi%irank, results%neig(:,sslice(1):sslice(2)),nspins,zc,results%eig(:,:,sslice(1):sslice(2)),spindg,&
                  results%ef,results%seigv,results%w_iks(:,:,sslice(1):sslice(2)),l_output)
         ELSE IF (input%bz_integration==BZINT_METHOD_TETRA) THEN
            CALL fertetra(input,zelec,noco,kpts,fmpi,results%neig(:,sslice(1):sslice(2)), results%eig(:,:,sslice(1):sslice(2)),&
                           results%ef,results%w_iks(:,:,sslice(1):sslice(2)),results%seigv,l_output)
         ENDIF

         select case(ex)
         case(4)
            w_iks=results%w_iks
            we=we_stored
            ef_stored(3)=results%ef
            seigv_stored=results%seigv
            results%seigv=0.0
         case(3)
            w_iks=w_iks+results%w_iks
            ef_stored(2)=results%ef
            we=we_stored
            seigv_stored=results%seigv+seigv_stored
            results%seigv=0.0
         case(2)
            w_iks=w_iks-results%w_iks
            we=we_stored
            l_output=l_output_stored
            ef_stored(1)=results%ef
            seigv_stored=-1*results%seigv+seigv_stored
            results%seigv=0.0
         end select   
      enddo !loop over possible excited occupations

      if (allocated(w_iks)) then 
         if (l_output) write(out_unit(OUT_DETAILED),*) "Non-standard occupation:"
         if (l_output) write(out_unit(OUT_DETAILED),*) "charge_exited:",input%charge_excited
         if (l_output) write(out_unit(OUT_DETAILED),*) "charge_shift:",input%charge_shift
         if (l_output) write(out_unit(OUT_DETAILED),*) "ef(+charge):",ef_stored(3)
         if (l_output) write(out_unit(OUT_DETAILED),*) "ef(-charge-shift):",ef_stored(2)
         if (l_output) write(out_unit(OUT_DETAILED),*) "ef(-shift):",ef_stored(1)
         results%w_iks=w_iks
         results%seigv=seigv_stored
      endif   

       IF (mspin == 2 .AND. l_output) THEN
          WRITE(oUnit,*) "Different Fermi-energies for both spins:"
          WRITE(oUnit,"(a,f0.3,a,f0.4,a,f0.4,a,f0.4)") "Fixed Moment:" &
               ,input%fixed_moment,"   Difference(EF):",efermi," - ",results%ef,"="&
               ,efermi-results%ef
       ENDIF
       efermi = results%ef
       fixedMomentFermiEnergies(mspin) = efermi
    enddo

    IF (m_spins == 2) nspins = 2

    IF (l_output) THEN
       attributes = ''
       WRITE(attributes(1),'(f20.10)') results%ef
       WRITE(attributes(2),'(a)') 'Htr'
       IF (fmpi%irank.EQ.0) THEN
          CALL writeXMLElement('FermiEnergy',(/'value','units'/),attributes(1:2))
          IF (m_spins.EQ.2) THEN
             WRITE(attributes(1),'(f20.10)') fixedMomentFermiEnergies(1)
             WRITE(attributes(2),'(f20.10)') fixedMomentFermiEnergies(2)
             WRITE(attributes(3),'(a)') 'Htr'
             CALL writeXMLElement('FixedTotalMoment',(/'fermiEnergyUp  ','fermiEnergyDown', 'units          '/),attributes(1:3))
          END IF
       END IF
    END IF

    if (noco%l_soc .AND. (.NOT. noco%l_noco)) THEN
       !In case of SOC, the eigenvalues are double counted, so we need to divide the sum of eigenvalues by 2
      results%seigv = results%seigv / 2.0
      results%ts = results%ts / 2.0
    endif  
    !Code to calculate the direct bandgap
    DO j=1,nspins
      bandgap = 1E99
      min_kpt=1
      kloop:DO k=1,kpts%nkpt
         DO n=1,results%neig(k,j)
            if (results%eig(n,k,j).GT.results%ef) EXIT
         ENDDO
         !Now n is the index of the lowest unoccupied state
         if (n>1.and.n.LE.results%neig(k,j)) THEN
            if (bandgap>results%eig(n,k,j)-results%eig(n-1,k,j)) then
               bandgap=results%eig(n,k,j)-results%eig(n-1,k,j)
               min_kpt=k
            end if
         else
            exit kloop
         endif
      ENDDO kloop
      if (k==kpts%nkpt+1) then
         write(out_unit(OUT_DETAILED),*) "Direct bandgap for spin ",j,": ",bandgap," Htr"
         write(out_unit(OUT_DETAILED),*) "at k-point ",min_kpt," with k-vector ",kpts%bk(:,min_kpt)
      endif
   enddo

   !--->   density of states at the Fermi energy on the coarse k-mesh
   !        Gaussian smearing with width input%tkb (consistent with the
   !        double-delta binning used for the el-ph phonon linewidths).
   !        results%dos_ef is the total DOS (both spins) in states/Htr.
   sigma = input%tkb
   results%dos_ef = 0.0
   IF (sigma>0.0) THEN
      DO jsp = 1,nspins
         DO k = 1,kpts%nkpt
            DO i = 1,results%neig(k,jsp)
               results%dos_ef = results%dos_ef + kpts%wtkpt(k)*spindg &
                  * EXP(-0.5*((results%eig(i,k,jsp)-results%ef)/sigma)**2) &
                  / (SQRT(tpi_const)*sigma)
            END DO
         END DO
      END DO
   END IF
   IF (l_output) WRITE (out_unit(OUT_DETAILED),'(/,10x,a,f20.10,a)') &
      'density of states at E_F (Gauss, both spins): ',results%dos_ef,' states/Htr'

   END IF

    RETURN
8020 FORMAT (/,'FERMIE:',/,&
         &       10x,'first approx. to ef    (T=0)  :',f11.6,' htr',&
         &       '   (energy of the highest occ. eigenvalue)',/,&
         &       10x,'number of occ. states  (T=0)  :',i11,/,&
         &       10x,'first approx. to seigv (T=0)  :',f11.6,' htr',/,&
         &       10x,'sum of weights of occ. states :',f11.6,/,&
         &       10x,'sum of semicore charge        :',f11.6,' e',/)
  END SUBROUTINE fermie
END MODULE m_fermie
