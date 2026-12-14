!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_writeOutIteration
   ! Header and summary of one self-consistency iteration in the out file.
   ! The summary repeats the main numbers that are also written to out.xml.
   USE m_outfile
   USE m_types_misc
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: writeOutIterationStart, writeOutIterationSummary

CONTAINS

   SUBROUTINE writeOutIterationStart(iter)
      INTEGER, INTENT(IN) :: iter

      CALL out_section('Iteration '//TRIM(out_cell(iter)), trailing_text=.TRUE.)
   END SUBROUTINE writeOutIterationStart

   SUBROUTINE writeOutIterationSummary(iter, results, runtime)
      INTEGER, INTENT(IN)         :: iter
      TYPE(t_results), INTENT(IN) :: results
      REAL, INTENT(IN)            :: runtime

      CALL out_section('Summary of iteration '//TRIM(out_cell(iter)))
      CALL out_kv('Total energy', results%tote, 'Htr', 'f20.10')
      CALL out_kv('Free energy', results%tote - results%ts, 'Htr', 'f20.10')
      CALL out_kv('Fermi energy', results%ef, 'Htr', 'f20.10')
      CALL out_kv('Band gap', results%bandgap, 'Htr', 'f20.10')
      IF (results%last_distance >= 0.0) CALL out_kv('Density distance', results%last_distance, 'me/bohr^3', 'f20.8')
      CALL out_kv('Runtime of iteration', runtime, 's', 'f20.3')
      CALL out_blank()
   END SUBROUTINE writeOutIterationSummary

END MODULE m_writeOutIteration
