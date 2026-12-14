!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_forcew
   !-----------------------------------------------------------------------------
   ! Printing force components
   !-----------------------------------------------------------------------------

#ifdef CPP_MPI
   USE mpi 
#endif
   USE m_constants
   USE m_outfile
   USE m_xmlOutput
   USE m_relaxation
   USE m_rotate_forces
   USE m_judft
   USE m_types_atoms
   USE m_types_cell
   USE m_types_input
   USE m_types_mpi
   USE m_types_misc
   USE m_types_sym
   USE m_types_vacuum
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: force_w

CONTAINS
   SUBROUTINE force_w(fmpi,input,atoms,sym,results,cell ,vacuum)
      IMPLICIT NONE

      TYPE(t_mpi),     INTENT(IN)    :: fmpi
      TYPE(t_results), INTENT(INOUT) :: results
       
      TYPE(t_input),   INTENT(IN)    :: input
      TYPE(t_sym),     INTENT(IN)    :: sym
      TYPE(t_cell),    INTENT(IN)    :: cell
      TYPE(t_atoms),   INTENT(IN)    :: atoms
      TYPE(t_vacuum),  INTENT(IN)    :: vacuum

      REAL maxAbsForceDist , driftForce
      INTEGER i, jsp, n, nat1, ierr, iAtom , iDir 
      REAL eps_force
      LOGICAL :: l_new, l_forceConverged, l_problem 
      REAL forcetot(3,atoms%ntype)
      CHARACTER(LEN=20) :: attributes(7)

      ! Write spin-dependent forces
      l_problem = .FALSE. 

      CALL timestart("force_w: output and convergence check")
      IF (fmpi%irank==0) THEN
         DO n = 1, atoms%ntype
            nat1 = atoms%firstAtom(n)
            IF (atoms%l_geo(n)) THEN
               IF (input%jspins.EQ.2) THEN
                  DO jsp = 1,input%jspins
                     WRITE (out_unit(OUT_DETAILED),FMT=8000) jsp, n, (atoms%pos(i,nat1),i=1,3), &
                                                    (results%force(i,n,jsp),i=1,3)
                  END DO
               END IF

8000           FORMAT ('SPIN-',i1,1x,'FORCE FOR ATOM TYPE=',i3,2x,&
                       'X=',f7.3,3x,'Y=',f7.3,3x,'Z=',f7.3,5x,&
                       ' FX_SP =',f9.6,' FY_SP =',f9.6,' FZ_SP =',f9.6)
            END IF
         END DO

         ! Write total forces
         CALL out_section('Forces on atoms (Htr/bohr)')
         IF (input%l_f) CALL openXMLElement('totalForcesOnRepresentativeAtoms',(/'units'/),(/'Htr/bohr'/))
         forcetot = 0.0
         if (allocated(results%force_vdw)) THEN
            forcetot=forcetot+results%force_vdw
            CALL out_note('vdW forces included in total force')
         endif

         DO n = 1,atoms%ntype
            nat1 = atoms%firstAtom(n)
            IF (atoms%l_geo(n)) THEN
               DO jsp = 1,input%jspins
                  forcetot(:,n) = forcetot(:,n) + results%force(:,n,jsp)
               END DO

               
               WRITE (oUnit,FMT=8010) n, (atoms%pos(i,nat1),i=1,3), &
                                         (forcetot(i,n),i=1,3)

8010           FORMAT (' TOTAL FORCE FOR ATOM TYPE=',i3,2x,&
                       'X=',f7.3,3x,'Y=',f7.3,3x,'Z=',f7.3,/,22x,&
                       ' FX_TOT=',f9.6,' FY_TOT=',f9.6,' FZ_TOT=',f9.6)

               WRITE(attributes(1),'(i0)') n
               WRITE(attributes(2),'(f12.6)') atoms%pos(1,nat1)
               WRITE(attributes(3),'(f12.6)') atoms%pos(2,nat1)
               WRITE(attributes(4),'(f12.6)') atoms%pos(3,nat1)
               WRITE(attributes(5),'(f12.8)') forcetot(1,n)
               WRITE(attributes(6),'(f12.8)') forcetot(2,n)
               WRITE(attributes(7),'(f12.8)') forcetot(3,n)

               IF (input%l_f) THEN
                  CALL writeXMLElementFormPoly('forceTotal',(/'atomType',&
                       'x       ','y       ','z       ',&
                       'F_x     ','F_y     ','F_z     '/),attributes,&
                        RESHAPE((/8,1,1,1,3,3,3,6,12,12,12,12,12,12/),(/7,2/)))
               END IF
            END IF
         END DO
         IF (input%l_f) CALL closeXMLElement('totalForcesOnRepresentativeAtoms')

         ! Check convergence of force by comparing force with old_force
         maxAbsForceDist=MAXVAL(ABS(forcetot - results%force_old))
         results%force_old(:,:)=forcetot !Store for next iteration
         results%force=0.0

         l_forceConverged=maxAbsForceDist<input%force_converged
         l_forceConverged=l_forceConverged.and.(results%last_distance.LE.input%mindistance)
         l_forceConverged=l_forceConverged.and.(results%last_distance.GE.0.0)
         ! In the first iteration results%last_distance is initialized to -1.0.

         IF (.NOT.l_forceConverged) THEN
            WRITE (oUnit,8020) input%force_converged,maxAbsForceDist
8020        FORMAT ('No new positions, force convergence required=',f8.5,'; max force distance=',f8.5)
         END IF
      END IF

      CALL timestop("force_w: output and convergence check")

      CALL timestart("force_w: bcast")
#ifdef CPP_MPI
      CALL MPI_BCAST(l_forceConverged,1,MPI_LOGICAL,0,fmpi%mpi_comm,ierr)
#endif
      CALL timestop("force_w: bcast")

      IF (l_forceConverged.AND.input%l_f.AND.(input%f_level.GE.0).AND.(fmpi%irank==0)) THEN
         CALL rotate_forces(atoms%ntype,atoms%ntype,atoms%nat,sym%nop,results%tote,&
                            cell%omtil,atoms%neq,sym%mrot,cell%amat,cell%bmat,&
                            atoms%taual,sym%tau,forcetot,atoms%label)
      END IF


      IF (l_forceConverged .and. fmpi%irank == 0 .and. input%l_f .and. input%l_driftForce) THEN    
         DO iDir = 1,3 
            IF ( ANY( atoms%relax(iDir,:)==1 ) .AND. ANY(atoms%relax(iDir,:) ==0 ) ) l_problem = .TRUE. ! Not all atoms along iDir are relaxed   
            driftForce = 0.0
            DO iAtom= 1 , atoms%ntype
               driftForce =  driftForce + forcetot(iDir,iAtom)
            END DO 
            forcetot(iDir,:) = forcetot(iDir,:) - driftForce / atoms%ntype
            IF (l_problem) call juDFT_warn("Not all atoms along one direction are being relaxed. Take the driftForce&
            & correction with caution and consider relaxing all atoms.",calledby="force_w.F90")
            write(oUnit,*) "Force direction" , iDir , "corrected by driftForce", driftForce / atoms%ntype  
         END DO 
      END IF  


      IF (l_forceConverged.AND.input%l_f) CALL relaxation(fmpi,input,atoms,cell,sym ,vacuum,forcetot,results%tote)

   END SUBROUTINE force_w

END MODULE m_forcew
