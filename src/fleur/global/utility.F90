!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------

MODULE m_utility
  USE m_juDFT
   IMPLICIT NONE
  PRIVATE
  PUBLIC :: getcomputerarchitectures, getprecision, gettargetstructureproperties, getadditionalcompilationflags

   CONTAINS

     
   SUBROUTINE getComputerArchitectures(architectures, numArchitectures)
      IMPLICIT NONE
      INTEGER         , INTENT(OUT) :: numArchitectures
      CHARACTER(LEN=*), INTENT(OUT) :: architectures(11)
      numArchitectures = 0
      architectures = ''
#ifdef CPP_AIX
      numArchitectures = numArchitectures + 1
      architectures(numArchitectures) = 'AIX'
#endif
   END SUBROUTINE getComputerArchitectures

   SUBROUTINE getPrecision(precisionString)
      IMPLICIT NONE
      CHARACTER(LEN=*), INTENT(OUT) :: precisionString
      
      REAL    :: dummy
      INTEGER :: realLength
      
      dummy = 0.0
      realLength = STORAGE_SIZE(dummy)
      
      IF(realLength.EQ.64) THEN
         precisionString = 'DOUBLE'        
      ELSE IF (realLength.EQ.32) THEN
!         precisionString = 'SINGLE'
         CALL juDFT_error("You compiled with single precision, this is most probably wrong!",calledby ="dimens")
      ELSE
         WRITE(*,*) 'real length: ', realLength
         CALL juDFT_error("You compiled with unknown precision, this is most probably wrong!",calledby ="dimens")
      END IF

   END SUBROUTINE getPrecision

   SUBROUTINE getTargetStructureProperties(specifiers, numSpecifiers)
      IMPLICIT NONE
      INTEGER         , INTENT(OUT) :: numSpecifiers
      CHARACTER(LEN=*), INTENT(OUT) :: specifiers(11)
      numSpecifiers = 0
      specifiers = ''
   END SUBROUTINE getTargetStructureProperties

   SUBROUTINE getAdditionalCompilationFlags(flags, numFlags)
      IMPLICIT NONE
      INTEGER         , INTENT(OUT) :: numFlags
      CHARACTER(LEN=*), INTENT(OUT) :: flags(11)
      numFlags = 0
      flags = ''
#ifdef CPP_MPI
      numFlags = numFlags + 1
      flags(numFlags) = 'CPP_MPI'
#endif
#ifdef CPP_HDF
      numFlags = numFlags + 1
      flags(numFlags) = 'CPP_HDF'
#endif
#ifdef CPP_LIBXC
      numFlags = numFlags + 1
      flags(numFlags) = 'CPP_LIBXC'
#endif
#ifdef CPP_WANNLIB_API
      numFlags = numFlags + 1
      flags(numFlags) = 'CPP_WANNLIB_API'
#endif
#ifdef CPP_EDSOLVER
      numFlags = numFlags + 1
      flags(numFlags) = 'CPP_EDSOLVER'
#endif
#ifdef CPP_SCALAPACK
      numFlags = numFlags + 1
      flags(numFlags) = 'CPP_SCALAPACK'
#endif
#ifdef CPP_ELPA
      numFlags = numFlags + 1
      flags(numFlags) = 'CPP_ELPA'
#endif
#ifdef CPP_CHASE
      numFlags = numFlags + 1
      flags(numFlags) = 'CPP_CHASE'
#endif
#ifdef CPP_NOSPMVEC
      numFlags = numFlags + 1
      flags(numFlags) = '+NOSPMVEC'
#endif
#ifdef CPP_IRAPPROX
      numFlags = numFlags + 1
      flags(numFlags) = '+IRAPPROX'
#endif
   END SUBROUTINE getAdditionalCompilationFlags

END MODULE m_utility
