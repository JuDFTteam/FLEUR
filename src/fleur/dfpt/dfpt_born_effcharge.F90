!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------

module m_dfpt_born_effcharge
    use m_convol
    use m_dfpt_dynmat
    use m_dfpt_vefield
    USE m_intgr, ONLY: intgr3
    USE m_step_function
    USE m_constants
    USE m_types_fftGrid
    USE m_xmlOutput
    USE m_types_fleurinput
    USE m_types_mpi
    USE m_types_potden
    USE m_types_sphhar
    USE m_types_stars

    implicit none
    PRIVATE
    PUBLIC :: dfpt_born_eff_charge_element, dfpt_born_eff_charge_final

contains

    subroutine dfpt_born_eff_charge_element(fi,stars,starsq,sphhar,fmpi,rho,denIn1,grRho,BEC_element,BEC_contributions_element,iDir_den,iDType,iQ,q_sign)


        type(t_fleurinput), intent(in)     :: fi
        type(t_sphhar),    intent(in)      :: sphhar
        TYPE(t_stars),      INTENT(IN)     :: stars, starsq
        type(t_potden), intent(in)         :: rho
        type(t_potden), intent(in)         :: denIn1
        type(t_potden),optional, intent(in)     ::grRho
        TYPE(t_mpi),        intent(in)     :: fmpi
        complex, intent(inout)             :: BEC_element
        complex, intent(inout)             :: BEC_contributions_element(:)
        integer, intent(in)                :: iDir_den,iQ,q_sign,iDType

        type(t_potden)                     :: vExt1
        TYPE(t_fftgrid)                    :: fftgrid_dummy
        complex, allocatable               :: pwwq2(:),denIn1_pw(:),rho_pw(:),theta1full(:,:,:)
        complex                            :: tempval_pw,tempval_mt,tempval_SF_IR,tempval_grrho
        real, allocatable                  :: denIn1_mt(:,:,:),denIn1_mt_Im(:,:,:),rho_mt(:,:,:), grRho_mt(:,:,:)
        integer                            :: iType
        real                               :: int_mt_r,phase_arg

        ALLOCATE(pwwq2(starsq%ng3))
        ALLOCATE(denIn1_pw(starsq%ng3))
        ALLOCATE(rho_pw(stars%ng3))
        ALLOCATE(denIn1_mt(fi%atoms%jmtd,0:sphhar%nlhd,fi%atoms%ntype),denIn1_mt_Im(fi%atoms%jmtd,0:sphhar%nlhd,fi%atoms%ntype))
        ALLOCATE(rho_mt(fi%atoms%jmtd,0:sphhar%nlhd,fi%atoms%ntype))
        ALLOCATE(theta1full(0:27*starsq%mx1*starsq%mx2*starsq%mx3-1,fi%atoms%ntype,3))

        !remove spin dependence
        denIn1_pw  = (denIn1%pw(:,1)+denIn1%pw(:,fi%input%jspins))/(3.0-fi%input%jspins)
        denIn1_mt = (denIn1%mt(:,0:,:,1)+denIn1%mt(:,0:,:,fi%input%jspins))/(3.0-fi%input%jspins)
        denIn1_mt_Im = (denIn1%mtIm(:,0:,:,1)+denIn1%mtIm(:,0:,:,fi%input%jspins))/(3.0-fi%input%jspins)
        rho_pw = (rho%pw(:,1)+rho%pw(:,fi%input%jspins))/(3.0-fi%input%jspins)
        rho_mt = (rho%mt(:,0:,:,1)+rho%mt(:,0:,:,fi%input%jspins))/(3.0-fi%input%jspins)

        tempval_pw = CMPLX(0.0,0.0)

        call vExt1%init(starsq, fi%atoms, sphhar, fi%vacuum, fi%noco, fi%input%jspins, POTDEN_TYPE_POTTOT, l_dfpt=.TRUE.)
        call dfpt_vefield(fi%dfpt,starsq,fi%atoms,fi%sym,sphhar,fi%cell,vExt1,iQ)
        phase_arg = tpi_const*dot_product(fi%dfpt%qvec_efield(:,iQ),fi%atoms%taual(:,fi%atoms%firstAtom(iDType)))

        !interstitial
        pwwq2 = CMPLX(0.0,0.0)
        CALL dfpt_convol_big(1, starsq, stars, vExt1%pw(:,1), CMPLX(1.0,0.0)*stars%ufft, pwwq2)
        CALL dfpt_int_pw(starsq, fi%cell, denIn1_pw, pwwq2, tempval_pw)
        BEC_element = BEC_element + 2*tempval_pw
        BEC_contributions_element(1) = BEC_contributions_element(1) + tempval_pw
        BEC_contributions_element(8) =  BEC_contributions_element(8) +2*tempval_pw

        !MT integral:
        do iType = 1, fi%atoms%ntype
            tempval_mt = CMPLX(0.0,0.0)
            call dfpt_int_mt(fi%atoms, sphhar, fi%sym, iType, denIn1_mt, denIn1_mt_Im, vExt1%mt(:,0:,:,1), vExt1%mtIm(:,0:,:,1), tempval_mt)
            BEC_element =  BEC_element + 2*tempval_mt
            BEC_contributions_element(2) =  BEC_contributions_element(2) + tempval_mt
            BEC_contributions_element(8+iType) =  BEC_contributions_element(8+iType) + tempval_mt
            BEC_contributions_element(8) =  BEC_contributions_element(8) + 2*tempval_mt
        end do

        !surface integral MT
        if (iQ .eq. iDir_den) then
            int_mt_r =0.0
            call intgr3(rho_mt(:,0,iDType),fi%atoms%rmsh(1,iDType),fi%atoms%dx(iDType),fi%atoms%jri(iDType),int_mt_r)
            BEC_element = BEC_element+exp(ImagUnit*phase_arg)*(fi%atoms%zatom(iDType)-int_mt_r*sfp_const)
            BEC_contributions_element(3) =  BEC_contributions_element(3)  -int_mt_r*sfp_const
            BEC_contributions_element(7) =  BEC_contributions_element(7)  -int_mt_r*sfp_const
            BEC_contributions_element(6) =  BEC_contributions_element(6)  +fi%atoms%zatom(iDType)
            BEC_contributions_element(8) = BEC_contributions_element(8)+fi%atoms%zatom(iDType)
        end if

        !surface integral IR
        pwwq2 = CMPLX(0.0,0.0)
        theta1full = CMPLX(0.0,0.0)
        CALL stepf_analytical(fi%sym, starsq, fi%atoms, fi%input, fi%cell, fmpi, fftgrid_dummy,q_sign*fi%dfpt%qvec_efield(:,iQ), iDType, iDir_den, 1, theta1full)
        fftgrid_dummy%grid = theta1full(0:, iDType, iDir_den)
        CALL fftgrid_dummy%perform_fft(forward=.false.)
        theta1full(0:, iDType, iDir_den) = fftgrid_dummy%grid

        tempval_SF_IR = CMPLX(0.0,0.0)
        CALL dfpt_convol_big(2, stars, starsq, rho_pw, theta1full(0:,iDType,iDir_den), pwwq2)
        CALL dfpt_int_pw(starsq, fi%cell,pwwq2, vExt1%pw(:,1),   tempval_SF_IR)
        BEC_element = BEC_element+ 2*tempval_SF_IR
        BEC_contributions_element(4) =  BEC_contributions_element(4) + tempval_SF_IR
        BEC_contributions_element(7) =  BEC_contributions_element(7) +2*tempval_SF_IR

        !calculate gradient integral:
        tempval_grrho = 0.0
        grRho_mt =(grRho%mt(:,0:,:,1)+grRho%mt(:,0:,:,fi%input%jspins))/(3.0-fi%input%jspins)
        call dfpt_int_mt(fi%atoms, sphhar, fi%sym, iDType, grRho_mt, grRho_mt*0, vExt1%mt(:,0:,:,1), vExt1%mtIm(:,0:,:,1), tempval_grrho)
        BEC_contributions_element(5) = BEC_contributions_element(5) + tempval_grrho
        BEC_contributions_element(7) =  BEC_contributions_element(7)  +2*tempval_grrho
        BEC_contributions_element(8) = BEC_contributions_element(8)-2*tempval_grrho

        BEC_element = BEC_element*exp(-ImagUnit*phase_arg)

    end subroutine dfpt_born_eff_charge_element



    subroutine dfpt_born_eff_charge_final(fi,born_eff_charge,born_eff_charge_contributions)
        !! Imposes the acoustic sum rule on the BEC if requested and writes them to stdout, born_eff_charge and out.xml.

        type(t_fleurinput), intent(in)    :: fi
        complex, intent(inout)   :: born_eff_charge(:,:,:)
        complex, intent(inout)   :: born_eff_charge_contributions(:,:,:,:)
        integer                  :: iDType,iDir, j
        complex                  :: asr_sum(3,3)
        character(len=20)        :: atom_string
        character(len=20)        :: filename
        integer                  ::i
        CHARACTER(LEN=20)        :: attributes(2)

        if (fi%dfpt%l_sumrule_bec) then
            asr_sum = sum(born_eff_charge, dim=1)
            do iDType = 1, fi%atoms%ntype
                born_eff_charge(iDType,:,:) = born_eff_charge(iDType,:,:) - asr_sum(:,:)/fi%atoms%ntype
            end do
        end if

        atom_string = 'atom No:'

        open( 111, file="born_eff_charge", status='replace', action='write', form='formatted')
        write(*,*) '-------------------------' 
        if (fi%dfpt%l_sumrule_bec) then
            write(*,*) "Born Effective Charge (with sum rule)"
        else
            write(*,*) "Born Effective Charge (without sum rule)"
        end if
        do iDType = 1, fi%atoms%ntype
            write(*,'(A,I4,1X,A)') atom_string, iDType,fi%atoms%speciesName(iDType)
            write(111,'(A,I4,1X,A)') atom_string, iDType,fi%atoms%speciesName(iDType)
            do iDir = 1,3
                do j = 1,2
                    write(111,'(es16.8)', ADVANCE='NO') real(born_eff_charge(iDType,iDir,j)) 
                    write(111, '(A)', ADVANCE='NO') ' ' 
                    write(*,'(es16.8)', ADVANCE='NO') real(born_eff_charge(iDType,iDir,j))
                    write(*, '(A)', ADVANCE='NO') ' ' 
                end do
            write(111,'(es16.8)')real(born_eff_charge(iDType,iDir,3))
            write(*,'(es16.8)')real(born_eff_charge(iDType,iDir,3))
            end do
        end do
        close(111)
        write(*,*) '-------------------------'

        !save in out.xml
        CALL openXMLElementNoAttributes('DFPTEfield')
        do iDType = 1, fi%atoms%ntype
            do iDir = 1,3
                attributes = ''
                WRITE(attributes(1),'(i0)') iDType
                WRITE(attributes(2),'(i0)') iDir
                CALL writeXMLElementPoly('borneffcharge',(/ 'iDtype' , 'iDir  '/), attributes,real(born_eff_charge(iDType,iDir,:)))
            end do
        end do
        CALL closeXMLElement('DFPTEfield')

        ! Turn off debugging stuff
        IF (.FALSE.) THEN
            IF (fi%dfpt%l_efield) THEN
                call write_born_effective_charge(112, "born_eff_charge", born_eff_charge, atom_string, fi)
                call write_born_effective_charge(112, "born_eff_charge_MT", -born_eff_charge_contributions(:,:,:,1), atom_string, fi)
                call write_born_effective_charge(112, "born_eff_charge_MT_1", -born_eff_charge_contributions(:,:,:,2), atom_string, fi)
                call write_born_effective_charge(112, "born_eff_charge_MT_2", -born_eff_charge_contributions(:,:,:,3), atom_string, fi)
            ELSE
                call write_born_effective_charge(112, "born_eff_charge_cmplx", born_eff_charge, atom_string, fi)
                call write_born_effective_charge(113, "born_eff_charge_IR", born_eff_charge_contributions(:,:,:,1), atom_string, fi)
                call write_born_effective_charge(114, "born_eff_charge_MT", born_eff_charge_contributions(:,:,:,2), atom_string, fi)
                call write_born_effective_charge(115, "born_eff_charge_SF-MT", born_eff_charge_contributions(:,:,:,3), atom_string, fi)
                call write_born_effective_charge(116, "born_eff_charge_SF-IR", born_eff_charge_contributions(:,:,:,4), atom_string, fi)
                call write_born_effective_charge(117, "born_eff_charge_grRho", born_eff_charge_contributions(:,:,:,5), atom_string, fi)
                call write_born_effective_charge(118, "born_eff_charge_Zbare", born_eff_charge_contributions(:,:,:,6), atom_string, fi)
                call write_born_effective_charge(119, "born_eff_charge_SF", born_eff_charge_contributions(:,:,:,7), atom_string, fi)
                call write_born_effective_charge(120, "born_eff_charge_pulay_only", born_eff_charge_contributions(:,:,:,8), atom_string, fi)
                DO i =1,fi%atoms%nat
                    write(filename, '("born_eff_charge_MT_",i0)') i
                    call write_born_effective_charge(120, filename, born_eff_charge_contributions(:,:,:,8+i), atom_string, fi)
                END DO
            END IF
        END IF
    
    end subroutine dfpt_born_eff_charge_final

    subroutine write_born_effective_charge(file_id, filename, BEC_contribution, atom_string, fi)

        integer, intent(in) :: file_id
        character(len=*), intent(in) :: filename
        complex, intent(in) :: BEC_contribution(:,:,:)
        character(len=*), intent(in) :: atom_string
        type(t_fleurinput), intent(in) :: fi
    
        integer :: iDType, iDir, j
    
        open(file_id, file=filename, status='replace', action='write', form='formatted')
        
        do iDType = 1, fi%atoms%ntype
            write(file_id,'(A,I4,1X,A)') atom_string, iDType,fi%atoms%speciesName(iDType)
    
            do iDir = 1, 3
                do j = 1, 2
                    write(file_id, '(2es16.8)', ADVANCE='NO') BEC_contribution(iDType, iDir, j)
                    write(file_id, '(A)', ADVANCE='NO') ' '
                end do
    
                write(file_id, '(2es16.8)') BEC_contribution(iDType, iDir, 3)
            end do
        end do
    
        close(file_id)
    end subroutine write_born_effective_charge

end module 