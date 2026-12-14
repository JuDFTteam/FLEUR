!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------

MODULE m_types_mae
  USE m_types_forcetheo
  USE m_judft
  USE m_calculator
  USE m_socsym
  USE m_types_potden
  USE m_xmlOutput
  USE m_outfile
  USE m_constants
  USE m_types_mpi
#ifdef CPP_MPI
  USE mpi
#endif
  USE m_types_atoms
  USE m_types_cell
  USE m_types_enpara
  USE m_types_fleurinput
  USE m_types_input
  USE m_types_kpts
  USE m_types_noco
  USE m_types_nococonv
  USE m_types_misc
  USE m_types_sym
  IMPLICIT NONE
  PRIVATE
  TYPE,EXTENDS(t_forcetheo) :: t_forcetheo_mae
     INTEGER :: directions_done
     REAL,ALLOCATABLE:: theta(:)
     REAL,ALLOCATABLE:: phi(:)
     REAL,ALLOCATABLE:: evsum(:)
   CONTAINS
     PROCEDURE :: start   =>mae_start
     PROCEDURE :: next_job=>mae_next_job
     PROCEDURE :: eval    =>mae_eval
     PROCEDURE :: postprocess => mae_postprocess
     PROCEDURE :: init   => mae_init !not overloaded
     PROCEDURE :: dist   => mae_dist !not overloaded
  END TYPE t_forcetheo_mae
  PUBLIC t_forcetheo_mae
CONTAINS


  SUBROUTINE mae_init(this,theta,phi,cell,sym)
    IMPLICIT NONE
    CLASS(t_forcetheo_mae),INTENT(INOUT):: this
    TYPE(t_cell),INTENT(IN)             :: cell
    TYPE(t_sym),INTENT(IN)              :: sym
    REAL,INTENT(in)                     :: theta(:),phi(:)

    INTEGER::n
    LOGICAL::error(sym%nop)
    this%l_needs_vectors=.true.
   
    this%phi=phi
    this%theta=theta

    IF (SIZE(this%phi).NE.SIZE(this%theta)) CALL &
         judft_error("Lists for theta/phi must have the same length in MAE force theorem calculations")
    DO n=1,SIZE(this%phi)
       CALL soc_sym(sym%nop,sym%mrot,this%theta(n),this%phi(n),cell%amat,error)
       IF (ANY(error)) CALL judft_warn("Force theorem choice of SOC-SQA breaks symmetry")
    END DO
    ALLOCATE(this%evsum(SIZE(this%phi)))
    this%evsum=0
  END SUBROUTINE mae_init


  SUBROUTINE mae_start(this,potden,l_io)
    IMPLICIT NONE
    CLASS(t_forcetheo_mae),INTENT(INOUT):: this
    TYPE(t_potden) ,INTENT(INOUT)       :: potden
    LOGICAL,INTENT(IN)                  :: l_io
    this%directions_done=0
    CALL this%t_forcetheo%start(potden,l_io) !call routine of basis type
  END SUBROUTINE  mae_start


  LOGICAL FUNCTION mae_next_job(this,fmpi,lastiter,atoms,noco,nococonv)
    IMPLICIT NONE
    CLASS(t_forcetheo_mae),INTENT(INOUT):: this
    TYPE(t_mpi), INTENT(IN)             :: fmpi
    LOGICAL,INTENT(IN)                  :: lastiter
    TYPE(t_atoms),INTENT(IN)            :: atoms
    TYPE(t_noco),INTENT(IN)             :: noco
    !Stuff that might be modified...
    TYPE(t_nococonv),INTENT(INOUT) :: nococonv
    CHARACTER(LEN=12):: attributes(2)
    CHARACTER(LEN=100):: title
       IF (.NOT.lastiter) THEN
          mae_next_job=this%t_forcetheo%next_job(fmpi,lastiter,atoms,noco,nococonv)
          RETURN
       ENDIF
       !OK, now we start the MAE-loop
       this%l_in_forcetheo_loop = .true.
       this%directions_done=this%directions_done+1
       mae_next_job=(this%directions_done<=SIZE(this%phi)) !still angles to do
       IF (.NOT.mae_next_job) RETURN

       nococonv%theta=this%theta(this%directions_done)
       nococonv%phi=this%phi(this%directions_done)
       if (.not.noco%l_soc) call judft_error("Force theorem mode for MAE requires l_soc=T")
       !noco%l_soc=.true.
       IF (fmpi%irank .EQ. 0) THEN
          WRITE (*, *) "Started a Forcetheorem Loop"
          IF (this%directions_done.NE.1.AND.this%l_io) CALL closeXMLElement('Forcetheorem_Loop')
          WRITE(title,'(a,i0,a,i0,a,f9.5,a,f9.5,a)') 'Force theorem MAE: direction ',this%directions_done,' of ',&
               SIZE(this%phi),' (theta=',this%theta(this%directions_done),', phi=',this%phi(this%directions_done),')'
          CALL out_section(TRIM(title))
          WRITE(attributes(1),'(a)') 'MAE'
          WRITE(attributes(2),'(i5)') this%directions_done
          CALL openXMLElementPoly('Forcetheorem_Loop',(/'calculationType','No             '/),attributes)
       END IF
  END FUNCTION mae_next_job

  FUNCTION mae_eval(this,eig_id,atoms,kpts,sym,&
       cell,noco,nococonv, input,fmpi,  enpara,v,results)RESULT(skip)
    IMPLICIT NONE
    CLASS(t_forcetheo_mae),INTENT(INOUT):: this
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
    IF (this%directions_done==0) THEN
       skip=.FALSE.
       RETURN
    ENDIF
    this%evsum(this%directions_done)=results%seigv
    skip=.TRUE.
  END FUNCTION  mae_eval

  SUBROUTINE mae_postprocess(this,fi,results,fmpi)
    IMPLICIT NONE
    CLASS(t_forcetheo_mae),INTENT(INOUT):: this
    TYPE(t_fleurinput),INTENT(IN)   :: fi
    TYPE(t_results),INTENT(IN)      :: results
    TYPE(t_mpi),INTENT(IN)          :: fmpi
    !Locals
    INTEGER:: n
    CHARACTER(LEN=16):: attributes(3)
    CHARACTER(LEN=32):: c(4)
    IF (this%directions_done==0) THEN
       RETURN
    ENDIF

    IF (this%l_io) THEN
       !Now output the results
       CALL closeXMLElement('Forcetheorem_Loop')
       WRITE (*, *) "Finished last Forcetheorem Loop"
       CALL out_section('Force theorem MAE: sum of eigenvalues per direction')
       CALL out_table_header([CHARACTER(LEN=16) :: 'theta','phi','ev-sum (Htr)','rel. (meV)'],[10,10,16,12])
       DO n=1,SIZE(this%evsum)
          c(1) = out_cell(this%theta(n),5)
          c(2) = out_cell(this%phi(n),5)
          c(3) = out_cell(this%evsum(n),8)
          c(4) = out_cell((this%evsum(n)-MINVAL(this%evsum))*hartree_to_ev_const*1000.0,4)
          CALL out_table_row(c)
       END DO
       CALL out_note('rel.: sum of eigenvalues relative to the lowest direction')
       attributes = ''
       WRITE(attributes(1),'(i5)') SIZE(this%evsum)
       WRITE(attributes(2),'(a)') 'Htr'
       CALL openXMLElement('Forcetheorem_MAE',(/'Angles','units '/),attributes(:2))
       DO n=1,SIZE(this%evsum)
          WRITE(attributes(1),'(f12.7)') this%theta(n)
          WRITE(attributes(2),'(f12.7)') this%phi(n)
          WRITE(attributes(3),'(f16.9)') this%evsum(n)
          CALL writeXMLElementForm('Angle',(/'theta ','phi   ','ev-sum'/),attributes,&
               RESHAPE((/5,3,6,12,12,16/),(/3,2/)))
       END DO
       CALL closeXMLElement('Forcetheorem_MAE')
    ENDIF
    CALL judft_end("Forcetheorem MAE", fmpi%irank)
  END SUBROUTINE mae_postprocess

  SUBROUTINE mae_dist(this,fmpi)
    IMPLICIT NONE
    CLASS(t_forcetheo_mae),INTENT(INOUT):: this
    TYPE(t_mpi),INTENT(in):: fmpi

    INTEGER:: i,ierr
#ifdef CPP_MPI
    IF (fmpi%irank==0) i=SIZE(this%theta)
    call MPI_BCAST(i,1,MPI_INTEGER,0,fmpi%mpi_comm,ierr)
    IF (fmpi%irank.NE.0) ALLOCATE(this%phi(i),this%theta(i),this%evsum(i));this%evsum=0.0
    CALL MPI_BCAST(this%phi,i,MPI_DOUBLE_PRECISION,0,fmpi%mpi_comm,ierr)
    CALL MPI_BCAST(this%theta,i,MPI_DOUBLE_PRECISION,0,fmpi%mpi_comm,ierr)
#endif
  END SUBROUTINE mae_dist
END MODULE m_types_mae
