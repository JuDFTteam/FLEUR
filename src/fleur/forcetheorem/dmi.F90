!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------

MODULE m_types_dmi
  USE m_types_forcetheo
  USE m_judft
  USE m_calculator
  USE m_constants
  USE m_types_potden
  USE m_xmlOutput
  USE m_outfile
  USE m_types_nococonv
  USE m_types_mpi
  USE m_ssomat
#ifdef CPP_MPI
  USE mpi
  USE m_mpi_bc_tool
#endif
  USE m_types_atoms
  USE m_types_cell
  USE m_types_enpara
  USE m_types_fleurinput
  USE m_types_input
  USE m_types_kpts
  USE m_types_noco
  USE m_types_misc
  USE m_types_sym
  IMPLICIT NONE
  PRIVATE
  TYPE,EXTENDS(t_forcetheo) :: t_forcetheo_dmi
     INTEGER :: q_done
     REAL,ALLOCATABLE:: qvec(:,:)
     REAL,ALLOCATABLE:: theta(:)
     REAL,ALLOCATABLE:: phi(:)
     real,ALLOCATABLE:: ef(:) !shifts of fermi energy
     REAL,ALLOCATABLE:: evsum(:,:,:)
     REAL,ALLOCATABLE:: h_so(:,:,:,:)
   CONTAINS
     PROCEDURE :: start   =>dmi_start
     PROCEDURE :: next_job=>dmi_next_job
     PROCEDURE :: eval    =>dmi_eval
     PROCEDURE :: postprocess => dmi_postprocess
     PROCEDURE :: init   => dmi_init !not overloaded
     PROCEDURE :: dist   => dmi_dist !not overloaded
  END TYPE t_forcetheo_dmi
  PUBLIC t_forcetheo_dmi
CONTAINS


  SUBROUTINE dmi_init(this,q,theta,phi,ef_shifts,ntype)
    IMPLICIT NONE
    CLASS(t_forcetheo_dmi),INTENT(INOUT):: this
    REAL,INTENT(in)                     :: q(:,:)
    REAL,INTENT(IN)                     :: theta(:),phi(:),ef_shifts(:)
    INTEGER,INTENT(IN)                  :: ntype
    this%l_needs_vectors=.true.
    this%theta=theta
    this%phi=phi
    this%ef=ef_shifts

    IF (SIZE(this%phi).NE.SIZE(this%theta)) CALL &
         judft_error("Lists for theta/phi must have the same length in DMI force theorem calculations")

    ! use same definition of rotation angles as in noco-routines
    this%theta=-this%theta
    this%phi=this%phi+pi_const


    ALLOCATE(this%qvec(3,SIZE(q,2)))
    this%qvec=q

    ALLOCATE(this%evsum(size(this%ef),0:SIZE(this%phi),SIZE(q,2)))
    ALLOCATE(this%h_so(0:ntype,size(this%ef),SIZE(this%phi),SIZE(q,2)))

    this%evsum=0;this%h_so=0.0
  END SUBROUTINE dmi_init

  SUBROUTINE dmi_start(this,potden,l_io)
    IMPLICIT NONE
    CLASS(t_forcetheo_dmi),INTENT(INOUT):: this
    TYPE(t_potden) ,INTENT(INOUT)       :: potden
    LOGICAL,INTENT(IN)                  :: l_io
    this%q_done=0
    CALL this%t_forcetheo%start(potden,l_io) !call routine of basis type

    IF (SIZE(potden%pw,2)<2) RETURN
    !Average out magnetic part of potential/charge in INT+Vacuum
    potden%pw(:,1)=(potden%pw(:,1)+potden%pw(:,2))/2.0
    potden%pw(:,2)=potden%pw(:,1)
    potden%vac(:,:,:,1)=(potden%vac(:,:,:,1)+potden%vac(:,:,:,2))/2.0
    potden%vac(:,:,:,2)=potden%vac(:,:,:,1)
    !Off diagonal part
    IF (SIZE(potden%pw,2)==3) THEN
       potden%pw(:,3)=0.0
       potden%vac(:,:,:,3)=0.0
    END IF

  END SUBROUTINE  dmi_start

  LOGICAL FUNCTION dmi_next_job(this,fmpi,lastiter,atoms,noco,nococonv)
    IMPLICIT NONE
    CLASS(t_forcetheo_dmi),INTENT(INOUT):: this
    TYPE(t_mpi), INTENT(IN)             :: fmpi
    LOGICAL,INTENT(IN)                  :: lastiter
    TYPE(t_atoms),INTENT(IN)            :: atoms
    !Stuff that might be modified...
    TYPE(t_noco),INTENT(IN) :: noco
    TYPE(t_nococonv),INTENT(INOUT) :: nococonv
    INTEGER                 :: itype
    CHARACTER(LEN=12):: attributes(2)
    CHARACTER(LEN=100):: title
    IF (.NOT.lastiter) THEN
       dmi_next_job=this%t_forcetheo%next_job(fmpi,lastiter,atoms,noco,nococonv)
       RETURN
    ENDIF
    !OK, now we start the DMI-loop
    this%l_in_forcetheo_loop = .true.
    this%q_done=this%q_done+1
    dmi_next_job=(this%q_done<=SIZE(this%qvec,2)) !still q-vectors to do
    IF (.NOT.dmi_next_job) RETURN

    !Now modify the noco-file
    nococonv%qss=this%qvec(:,this%q_done)
    if (.not.noco%l_spav) call judft_warn("l_spav=T should be set in DMI force theorem mode")
    !Modify the alpha-angles
    DO iType = 1,atoms%ntype
       nococonv%alph(iType) = noco%alph_inp(iType) + tpi_const*dot_PRODUCT(nococonv%qss,atoms%taual(:,atoms%firstAtom(itype)))
    END DO
    IF (.NOT.this%l_io) RETURN

    IF (fmpi%irank .EQ. 0) THEN
       IF (this%q_done.NE.1) CALL closeXMLElement('Forcetheorem_Loop')
       WRITE(title,'(a,i0,a,i0,a,3f9.5,a)') 'Force theorem DMI: q-vector ',this%q_done,' of ',&
            SIZE(this%qvec,2),' (q=',this%qvec(:,this%q_done),')'
       CALL out_section(TRIM(title))
       WRITE(attributes(1),'(a)') 'DMI'
       WRITE(attributes(2),'(i5)') this%q_done
       CALL openXMLElementPoly('Forcetheorem_Loop',(/'calculationType','No             '/),attributes)
    END IF
  END FUNCTION dmi_next_job

  SUBROUTINE dmi_postprocess(this,fi,results,fmpi)
    IMPLICIT NONE
    CLASS(t_forcetheo_dmi),INTENT(INOUT):: this
    TYPE(t_fleurinput),INTENT(IN)   :: fi
    TYPE(t_results),INTENT(IN)      :: results
    TYPE(t_mpi),INTENT(IN)          :: fmpi
    !Locals
    INTEGER:: n,q,i,nef,ierr
    CHARACTER(LEN=20):: attributes(6)
    CHARACTER(LEN=16) :: atom_name
    CHARACTER(LEN=32) :: c(5)
    CHARACTER(LEN=100) :: title
    IF (this%q_done==0) RETURN
    IF (this%l_io) THEN
       !Now output the results
       CALL closeXMLElement('Forcetheorem_Loop')
       CALL out_section('Force theorem DMI: results (Htr)')
       DO q=1,SIZE(this%evsum,3)
          DO nef=1,SIZE(this%ef,1)
             WRITE(title,'(a,i0,a,f8.4)') 'q-vector ',q,', ef-shift ',this%ef(nef)
             CALL out_subsection(TRIM(title)//'   (ev-sum without SOC: '//TRIM(out_cell(this%evsum(nef,0,q),8))//')')
             CALL out_table_header([CHARACTER(LEN=16) :: 'theta','phi','ev-sum','H_so (all)'],[10,10,16,16])
             DO n=1,SIZE(this%evsum,2)-1
                c(1) = out_cell(this%theta(n),5)
                c(2) = out_cell(this%phi(n),5)
                c(3) = out_cell(this%evsum(nef,n,q),8)
                c(4) = out_cell(this%h_so(0,nef,n,q),8)
                CALL out_table_row(c(1:4))
             END DO
             IF (SIZE(this%h_so,1)>1) THEN
                CALL out_table_header([CHARACTER(LEN=16) :: 'atom','theta','phi','H_so'],[6,10,10,16],OUT_DETAILED)
                DO n=1,SIZE(this%evsum,2)-1
                   DO i=1,SIZE(this%h_so,1)-1
                      c(1) = out_cell(i)
                      c(2) = out_cell(this%theta(n),5)
                      c(3) = out_cell(this%phi(n),5)
                      c(4) = out_cell(this%h_so(i,nef,n,q),8)
                      CALL out_table_row(c(1:4),OUT_DETAILED)
                   END DO
                END DO
             END IF
          END DO
       END DO
       attributes = ''
       WRITE(attributes(2),'(i5)') SIZE(this%evsum,1)
       WRITE(attributes(3),'(i5)') SIZE(this%evsum,2)-1
       WRITE(attributes(1),'(i5)') SIZE(this%evsum,3)
       WRITE(attributes(4),'(a)') 'Htr'
       CALL openXMLElement('Forcetheorem_DMI',(/'qPoints','ef     ','Angles ','units  '/),attributes(:4))
       DO q=1,SIZE(this%evsum,3)
          WRITE(attributes(2),'(i5)') q
          DO nef=1,size(this%ef,1)
             WRITE(attributes(3),'(f10.5)') this%ef(nef)
             WRITE(attributes(4),'(f15.8)') this%evsum(nef,0,q)
             CALL writeXMLElementForm('Entry',(/'q       ','ef-shift','ev-sum  '/),attributes(2:4),RESHAPE((/1,8,6,5,12,12/),(/3,2/)))
             DO n=1,SIZE(this%evsum,2)-1
                WRITE(attributes(4),'(f15.8)') this%theta(n)
                WRITE(attributes(5),'(f15.8)') this%phi(n)
                WRITE(attributes(6),'(f15.8)') this%evsum(nef,n,q)
                CALL writeXMLElementForm('Entry',(/'q       ','ef-shift','theta   ','phi     ','ev-sum  '/),attributes(2:6),RESHAPE((/1,8,5,3,6,5,20,20,20,20/),(/5,2/)))
                write(attributes(6),'(f15.8)') this%h_so(0,nef,n,q)
                CALL writeXMLElementForm('allAtoms',(/'q       ','ef-shift','theta   ','phi     ','H_so    '/),attributes(2:6),RESHAPE((/1,8,5,3,6,5,20,20,20,20/),(/5,2/)))
                DO i=1,size(this%h_so,1)-1
                   write(attributes(6),'(f15.8)') this%h_so(i,nef,n,q)
                   write(attributes(1),'(i0)') i
                   CALL writeXMLElementForm('singleAtom',(/'atomType','q       ','ef-shift','theta   ','phi     ','H_so    '/),attributes,RESHAPE((/8,8,1,5,3,6,5,5,20,20,20,20/),(/6,2/)))
                END DO
             END DO
          END DO
       END DO
       CALL closeXMLElement('Forcetheorem_DMI')
    ENDIF

#ifdef CPP_MPI
    CALL MPI_BARRIER(MPI_COMM_WORLD,ierr) ! This barrier is placed to ensure that the output above this line is actually written out.
#endif

    CALL judft_end("Forcetheorem DMI", fmpi%irank)
  END SUBROUTINE dmi_postprocess

  SUBROUTINE dmi_dist(this,fmpi)
    IMPLICIT NONE
    CLASS(t_forcetheo_dmi),INTENT(INOUT):: this
    TYPE(t_mpi),INTENT(in):: fmpi

    INTEGER:: i,q,ierr,n
#ifdef CPP_MPI
    CALL mpi_bc(this%theta,0,fmpi%mpi_comm)
    CALL mpi_bc(this%phi,0,fmpi%mpi_comm)
    CALL mpi_bc(this%qvec,0,fmpi%mpi_comm)
    CALL mpi_bc(this%ef,0,fmpi%mpi_comm)
#endif
  END SUBROUTINE dmi_dist

  FUNCTION dmi_eval(this,eig_id,atoms,kpts,sym,&
       cell,noco,nococonv, input,fmpi,  enpara,v,results)RESULT(skip)
    IMPLICIT NONE
    CLASS(t_forcetheo_dmi),INTENT(INOUT):: this
    LOGICAL :: skip
    !Stuff that might be used...
    TYPE(t_mpi),INTENT(IN)         :: fmpi

     
    TYPE(t_input),INTENT(IN)       :: input
    TYPE(t_noco),INTENT(IN)        :: noco
    TYPE(t_nococonv),INTENT(IN)    :: nococonv
    TYPE(t_sym),INTENT(IN)         :: sym
    TYPE(t_cell),INTENT(IN)        :: cell
    TYPE(t_kpts),INTENT(IN)        :: kpts
    TYPE(t_atoms),INTENT(IN)       :: atoms
    TYPE(t_enpara),INTENT(IN)      :: enpara
    TYPE(t_potden),INTENT(IN)      :: v
    TYPE(t_results),INTENT(IN)     :: results
    INTEGER,INTENT(IN)             :: eig_id
    skip=.FALSE.
    IF (this%q_done==0) RETURN

    CALL ssomat(this%evsum(:,:,this%q_done),this%h_so(:,:,:,this%q_done),this%theta,this%phi,eig_id,atoms,kpts,sym,&
                cell,noco,nococonv, input,fmpi,  enpara,v,results,this%ef+results%ef)
    skip=.TRUE.

  END FUNCTION  dmi_eval


END MODULE m_types_dmi
