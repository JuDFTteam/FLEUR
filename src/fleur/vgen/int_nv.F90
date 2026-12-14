!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions 
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_intnv
  !     ************************************************
  !     calculates the integral of charge density 
  !     and potential in the unit cell
  !     ************************************************
   USE m_constants
   USE m_outfile
   USE m_intgr, ONLY: intgr3, intgz0
   USE m_types_atoms
   USE m_types_cell
   USE m_types_input
   USE m_types_potden
   USE m_types_sphhar
   USE m_types_stars
   USE m_types_sym
   USE m_types_vacuum
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: int_nv
CONTAINS
  SUBROUTINE int_nv(ispin,stars,vacuum,atoms,sphhar,cell,sym,input ,vpot,den,RESULT)


    IMPLICIT NONE
    !     ..
    !     .. Scalar Arguments ..
    REAL  RESULT
    INTEGER,INTENT(IN)        :: ispin
    TYPE(t_stars),INTENT(IN)  :: stars
    TYPE(t_vacuum),INTENT(IN) :: vacuum
    TYPE(t_atoms),INTENT(IN)  :: atoms
    TYPE(t_sphhar),INTENT(IN) :: sphhar
    TYPE(t_cell),INTENT(IN)   :: cell
    TYPE(t_sym),INTENT(IN)    :: sym
    TYPE(t_input),INTENT(IN)  :: input
     
    TYPE(t_potden),INTENT(IN) :: vpot,den

  
    !     ..
    !     .. Local Scalars ..
    REAL dpdot,facv,tis,tmt,tvac,tvact
    INTEGER i,ip,ivac,j,k2,lh,n,npz,nat
    LOGICAL tail
    !     ..
    !     .. Local Arrays ..
    REAL dpj(atoms%jmtd),dpz(vacuum%nmzd)
    !     ..
    !     ..
    !     -----> CALCULATE DENSITY-POTENTIAL INTEGRALS
    !
    !  ******************* INTERSTITIAL REGION**********************
    !
    !  -> warping has been moved to vgen and visxc resp. ...gustav
    !
    tis = cell%omtil * REAL( DOT_PRODUCT(vpot%pw_w(:stars%ng3,ispin),den%pw(:stars%ng3,ispin)))

    WRITE (out_unit(OUT_DETAILED),FMT=8020) tis
8020 FORMAT (/,10x,'interstitial :',t40,ES20.10)

    RESULT = RESULT + tis
    !
    !   ******************M.T. SPHERES*******************
    !
    tmt = 0.
    DO n = 1,atoms%ntype
       nat = atoms%firstAtom(n)
       DO lh = 0,sphhar%nlh(sym%ntypsy(nat))
          DO j = 1,atoms%jri(n)
             dpj(j) = den%mt(j,lh,n,ispin)*vpot%mt(j,lh,n,ispin)
          ENDDO
          CALL intgr3(dpj,atoms%rmsh(1,n),atoms%dx(n),atoms%jri(n),dpdot)
          tmt = tmt + dpdot*atoms%neq(n)
       ENDDO
    ENDDO
    WRITE (out_unit(OUT_DETAILED),FMT=8030) tmt
8030 FORMAT (/,10x,'muffin tin spheres :',t40,ES20.10)
    RESULT = RESULT + tmt
    !
    ! *********** VACUUM REGION**************
    !
    IF (input%film ) THEN
       npz = vacuum%nmz + 1
       tail = .TRUE.
       facv=2.0/vacuum%nvac
       tvac = 0.
       tvact = 0.
       !     set array dpz to zero
       dpz=0.0
       DO ivac = 1,vacuum%nvac
          DO ip = 1,vacuum%nmz
             dpz(npz-ip) = REAL(den%vac(ip,1,ivac,ispin))*REAL(vpot%vac(ip,1,ivac,ispin))
             !         --->  WARPING REGION
          ENDDO
          DO  k2 = 2,stars%ng2
             DO  ip = 1,vacuum%nmzxy
                dpz(npz-ip) = dpz(npz-ip) + stars%nstr2(k2)*den%vac(ip,k2,ivac,ispin)*&
                     &                          CONJG(vpot%vac(ip,k2,ivac,ispin))
             ENDDO
          ENDDO
          CALL intgz0(dpz,vacuum%delz,vacuum%nmz,tvac,tail)
          tvact = tvact + cell%area*tvac*facv
       ENDDO
       WRITE (out_unit(OUT_DETAILED),FMT=8040) tvact
8040   FORMAT (/,10x,'vacuum :',t40,f20.10)
       RESULT = RESULT + tvact
    
    END IF

  END SUBROUTINE int_nv
END MODULE m_intnv
