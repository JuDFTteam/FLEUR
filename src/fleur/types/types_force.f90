!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------

MODULE m_types_force

   USE m_types_atoms
   USE m_types_input
   IMPLICIT NONE
 
   PRIVATE
 
   TYPE t_force
     COMPLEX, ALLOCATABLE :: f_a12(:,:)
     COMPLEX, ALLOCATABLE :: f_a21(:,:)
     COMPLEX, ALLOCATABLE :: f_a21_soc(:,:) !SOC part of A21 (first variation)
     COMPLEX, ALLOCATABLE :: f_b8(:,:)

     COMPLEX, ALLOCATABLE :: e1cof(:,:,:)
     COMPLEX, ALLOCATABLE :: e2cof(:,:,:)
     COMPLEX, ALLOCATABLE :: aveccof(:,:,:,:)
     COMPLEX, ALLOCATABLE :: bveccof(:,:,:,:)
     COMPLEX, ALLOCATABLE :: cveccof(:,:,:,:,:)

     COMPLEX, ALLOCATABLE :: acoflo(:,:,:,:)
     COMPLEX, ALLOCATABLE :: bcoflo(:,:,:,:)

   CONTAINS
     PROCEDURE,PASS :: init1 => force_init1
     PROCEDURE,PASS :: init2 => force_init2
  END TYPE t_force

  PUBLIC t_force

CONTAINS

  SUBROUTINE force_init1(thisForce,input,atoms)


    IMPLICIT NONE

    CLASS(t_force),     INTENT(INOUT) :: thisForce
    TYPE(t_input),      INTENT(IN)    :: input
    TYPE(t_atoms),      INTENT(IN)    :: atoms

    IF (input%l_f) THEN
       ALLOCATE (thisForce%f_a12(3,atoms%ntype))
       ALLOCATE (thisForce%f_a21(3,atoms%ntype))
       ALLOCATE (thisForce%f_a21_soc(3,atoms%ntype))
       ALLOCATE (thisForce%f_b8(3,atoms%ntype))
    ELSE
       ALLOCATE (thisForce%f_a12(1,1))
       ALLOCATE (thisForce%f_a21(1,1))
       ALLOCATE (thisForce%f_a21_soc(1,1))
       ALLOCATE (thisForce%f_b8(1,1))
    END IF

    thisForce%f_a12 = CMPLX(0.0,0.0)
    thisForce%f_a21 = CMPLX(0.0,0.0)
    thisForce%f_a21_soc = CMPLX(0.0,0.0)
    thisForce%f_b8 = CMPLX(0.0,0.0)

  END SUBROUTINE force_init1

  SUBROUTINE force_init2(thisForce,noccbd,input,atoms)


    IMPLICIT NONE

    CLASS(t_force),     INTENT(INOUT) :: thisForce
    TYPE(t_input),      INTENT(IN)    :: input
    TYPE(t_atoms),      INTENT(IN)    :: atoms
    INTEGER,            INTENT(IN)    :: noccbd

    LOGICAL :: l_same

    ! Keep the arrays if the shape is unchanged; reallocating touches fresh pages each time
    IF (input%l_f) THEN
       l_same = ALLOCATED(thisForce%e1cof) .AND. ALLOCATED(thisForce%cveccof)
       IF (l_same) l_same = SIZE(thisForce%e1cof,1) == noccbd .AND. &
                            SIZE(thisForce%e1cof,2) == atoms%lmaxd*(atoms%lmaxd+2)+1 .AND. &
                            SIZE(thisForce%e1cof,3) == atoms%nat .AND. &
                            SIZE(thisForce%cveccof,2) == 2*atoms%llod+1 .AND. &
                            SIZE(thisForce%cveccof,4) == atoms%nlod
    ELSE
       l_same = ALLOCATED(thisForce%e1cof)
       IF (l_same) l_same = SIZE(thisForce%e1cof) == 1
    END IF
    IF (.NOT.l_same) THEN
       IF (ALLOCATED(thisForce%e1cof)) DEALLOCATE(thisForce%e1cof)
       IF (ALLOCATED(thisForce%e2cof)) DEALLOCATE(thisForce%e2cof)
       IF (ALLOCATED(thisForce%acoflo)) DEALLOCATE(thisForce%acoflo)
       IF (ALLOCATED(thisForce%bcoflo)) DEALLOCATE(thisForce%bcoflo)
       IF (ALLOCATED(thisForce%aveccof)) DEALLOCATE(thisForce%aveccof)
       IF (ALLOCATED(thisForce%bveccof)) DEALLOCATE(thisForce%bveccof)
       IF (ALLOCATED(thisForce%cveccof)) DEALLOCATE(thisForce%cveccof)

       IF (input%l_f) THEN
          ALLOCATE (thisForce%e1cof(noccbd,0:atoms%lmaxd*(atoms%lmaxd+2),atoms%nat))
          ALLOCATE (thisForce%e2cof(noccbd,0:atoms%lmaxd*(atoms%lmaxd+2),atoms%nat))
          ALLOCATE (thisForce%acoflo(-atoms%llod:atoms%llod,noccbd,atoms%nlod,atoms%nat))
          ALLOCATE (thisForce%bcoflo(-atoms%llod:atoms%llod,noccbd,atoms%nlod,atoms%nat))
          ALLOCATE (thisForce%aveccof(3,noccbd,0:atoms%lmaxd*(atoms%lmaxd+2),atoms%nat))
          ALLOCATE (thisForce%bveccof(3,noccbd,0:atoms%lmaxd*(atoms%lmaxd+2),atoms%nat))
          ALLOCATE (thisForce%cveccof(3,-atoms%llod:atoms%llod,noccbd,atoms%nlod,atoms%nat))
       ELSE
          ALLOCATE (thisForce%e1cof(1,1,1))
          ALLOCATE (thisForce%e2cof(1,1,1))
          ALLOCATE (thisForce%acoflo(1,1,1,1))
          ALLOCATE (thisForce%bcoflo(1,1,1,1))
          ALLOCATE (thisForce%aveccof(1,1,1,1))
          ALLOCATE (thisForce%bveccof(1,1,1,1))
          ALLOCATE (thisForce%cveccof(1,1,1,1,1))
       END IF
    END IF

    thisForce%e1cof = CMPLX(0.0,0.0)
    thisForce%e2cof = CMPLX(0.0,0.0)
    thisForce%acoflo = CMPLX(0.0,0.0)
    thisForce%bcoflo = CMPLX(0.0,0.0)
    thisForce%aveccof = CMPLX(0.0,0.0)
    thisForce%bveccof = CMPLX(0.0,0.0)
    thisForce%cveccof = CMPLX(0.0,0.0)

  END SUBROUTINE force_init2

 

END MODULE m_types_force
