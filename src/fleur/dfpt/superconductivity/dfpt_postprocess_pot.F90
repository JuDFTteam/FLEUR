!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------

module m_dfpt_postprocess_pot

#ifdef CPP_MPI
    USE mpi
#endif
    USE m_juDFT


    USE m_constants
    USE m_cdn_io
    USE m_dfpt_cdn_io, ONLY: dfptDensityArchiveName, readDfptDensity
    USE m_make_stars
    USE m_dfpt_dynmat_eig
    USE m_dfpt_dynmat_io
    USE m_eigen
    USE m_dfpt_vgen
    USE m_dfpt_elph_mat
    USE m_fermie
    USE m_dfpt_generate_gradient
    USE m_dfpt_lambda
    USE m_types_enpara
    USE m_types_fleurinput
    USE m_types_forcetheo
    USE m_types_hub1data
    USE m_types_hybdat
    USE m_types_kpts
    USE m_types_mpi
    USE m_types_nococonv
    USE m_types_potden
    USE m_types_misc
    USE m_types_sphhar
    USE m_types_stars
    USE m_types_sternheimerjob
    USE m_types_sym
    USE m_types_xcpot
    
    implicit none
    PRIVATE
    PUBLIC :: dfpt_postprocess_elph


contains 

    subroutine dfpt_postprocess_elph(fmpi,fi,stars,sphhar,xcpot,forcetheo,enpara,nococonv,hybdat, &
                                  rho, vTot, vxc,results,eig_id,resultsq,q_eig_id,l_real,sym_full)


        type(t_mpi), intent(in)       :: fmpi
        type(t_fleurinput),intent(in) :: fi 
        type(t_stars), intent(in)     :: stars
        type(t_sphhar), intent(in)    :: sphhar
        class(t_xcpot), intent(in)       :: xcpot
        type(t_forcetheo),intent(inout) :: forcetheo 
        type(t_enpara), intent(inout) :: enpara
        type(t_nococonv), intent(in)  :: nococonv
        type(t_hybdat), intent(inout) :: hybdat
        type(t_potden), intent(in)    :: rho
        type(t_potden), intent(in)    :: vTot
        type(t_potden), intent(in)    :: vxc
        type(t_results), intent(in)   :: results
        type(t_results),intent(inout) :: resultsq

        integer, intent(in) :: eig_id, q_eig_id
        logical, intent(in) :: l_real
        type(t_sym), intent(in), optional :: sym_full ! symmetry of a desymmetrized input, unfolds fi%dfpt%qvec

        type(t_hub1data) :: hub1data
        type(t_stars) :: starsq
        type(t_kpts)  :: kqpts
        type(t_sternheimerJob) :: sternheimerJob
        type(t_potden) :: vTot1, den1, rho_local
        type(t_results) :: dummy_results

        ! Symmetry unfolding of the q axis (see dfpt_lambda.F90, README_symmetry.md)
        type(t_sym)   :: sym_qpts
        type(t_kpts)  :: qpts
        logical :: l_fullsym
        integer :: ispin
        complex, allocatable :: lambda(:,:,:,:)
        integer, allocatable :: mapped_kpt(:,:)
        real,    allocatable :: eig_win(:,:)
        complex, allocatable :: gmatCartBZ(:,:,:,:,:,:) ! (nu',nu,local kpoints,jsp,iPerturb,iQfull)
        integer, allocatable :: k_list_inv(:)           ! inverse of fmpi%k_list: local slot of a global k, returns 0 if k is not on this rank


        type(t_potden) :: grRho3(3), grVtot3(3), grVext3(3), grVc3(3),grgrVext3x3(3,3)

        integer :: ikpt, iQ ,iDir, iDtype, iPerturb ,iArray, iMode, killcont(6), bandWindowSize
        integer :: bandWindow(2)
        complex :: pref 
        complex, allocatable :: dynMats(:,:,:) 
        complex, allocatable :: gmatCart(:,:,:,:,:,:) ! (nu',nu,local kpoints,jsp,iPerturb,iQ)
        complex, allocatable :: gmatQ(:,:,:,:)        ! (nu',nu,kpoints,iPerturb) one irreducible q and spin, all k
        integer, allocatable :: q_list(:)

        character(len=64) :: dfpt_tag

#ifdef CPP_MPI 
        integer :: ierr
#endif 

        ! killcont can be used to blot out certain contricutions to the
        ! perturbed matrices.
        ! In this order: V1_pw_pw, T1_pw, S1_pw, V1_MT, ikGH0_MT, ikGS0_MT
        killcont = [1,1,1,1,1,1]

        call sternheimerJob%init(fi,l_phonon=.true.)
        call dummy_results%init(fi%input, fi%atoms, fi%kpts, fi%noco)

        call rho_local%copyPotDen(rho)
        
        allocate(q_list(fi%dfpt%qvec%nkpt))
        q_list = (/(iArray, iArray=1,fi%dfpt%qvec%nkpt, 1)/)

        ! Determine the band window for the electron-phonon matrix elements.
        if (fi%wannierlib%l_wannierize) then
           bandWindow = [fi%wannierlib%min_band, fi%wannierlib%max_band]
        else
           if (.not. allocated(fi%dfpt%bandWindow)) &
              call juDFT_error("dfpt bandWindow is required when not wannierizing",calledby="construct_elph_mat")
           bandWindow = fi%dfpt%bandWindow
        end if

        if (bandWindow(1) < 1 .or. bandWindow(2) < bandWindow(1)) &
           call juDFT_error("Invalid band window in construct_elph_mat",calledby="construct_elph_mat")

        bandWindowSize = bandWindow(2) - bandWindow(1) + 1

        ! gmatCart and gmatCartBZ are distributed over the k-points of fmpi%k_list
        if (fmpi%n_size > 1) call juDFT_error("el-ph matrix elements require one MPI task per k-point (n_size=1)", &
                                              hint="Use at most as many MPI tasks as k-points", calledby="dfpt_postprocess_elph")
        allocate(k_list_inv(fi%kpts%nkpt), source=0)
        k_list_inv(fmpi%k_list) = [(ikpt, ikpt = 1, size(fmpi%k_list))]

        allocate(dynMats(3*fi%atoms%nat,3*fi%atoms%nat,size(q_list)))
        allocate(gmatCart(bandWindowSize,bandWindowSize,size(fmpi%k_list),fi%input%jspins,3*fi%atoms%nat,size(q_list)))
        dynMats = cmplx(0.0,0.0)
        !gmat = cmplx(0,0)
        gmatCart= cmplx(0.0,0.0)

        call timestart("Gradient generation")
        call dfpt_generate_gradient(sternheimerJob,fi,fmpi,sphhar,hybdat,xcpot,nococonv,stars,rho,vTot,grRho3,grVtot3,grVc3,grVext3,grgrVext3x3)
        call timestop("Gradient generation")

        do iQ = 1 , size(q_list)
            call timestart("q-point elph")
            if (fmpi%irank==0) write(*,'(a,3f8.3)') "Computing electron phonon interaction for q:" , fi%dfpt%qvec%bk(:,iQ)
            if (fmpi%irank == 0 ) then 
                call timestart("dynMat IO")
                ! Read in eigenvectors and eigenvalues for given q-point
                ! Be careful only irank 0 has eigenVals and eigenVecs allocated 
                call read_dynmat_q("dynmat.hdf", iQ, dynMats(:,:,iQ))
                call timestop("dynMat IO")
            end if 

            do iDtype = 1 , fi%atoms%nat
                call timestart("Typeloop")
                do iDir = 1 , 3
                    call timestart("Dirloop")
                    
                    dfpt_tag = dfptDensityArchiveName(sternheimerJob%kind_name(), q_list(iQ), iDtype, iDir)
                    
                    iPerturb = iDir+3*(iDtype-1)


                    call make_stars(starsq, fi%sym, fi%atoms, fi%vacuum, sphhar, fi%input, fi%cell, fi%noco, fmpi, fi%dfpt%qvec%bk(:,iQ), iDtype, iDir,sternheimerJob%l_efield)
                    starsq%ufft = stars%ufft

                    call den1%init(starsq, fi%atoms, sphhar, fi%vacuum, fi%noco, fi%input%jspins, POTDEN_TYPE_POTTOT, l_dfpt=.TRUE.)

                    call vTot1%init(starsq, fi%atoms, sphhar, fi%vacuum, fi%noco, fi%input%jspins, POTDEN_TYPE_POTTOT, l_dfpt=.TRUE.)
                    
                    ! allocate the pw_w part
                    allocate( vTot1%pw_w(size(vTot1%pw,1),size(vTot1%pw,2)))

                    if (fmpi%irank==0) then 
                        call timestart("den1 IO")
                        ! We write out the density response in the sternheimer iteration 
                        ! read in the densities
                        call readDfptDensity(starsq, fi%noco, fi%vacuum, fi%atoms, fi%cell, sphhar, fi%input, fi%sym, CDN_ARCHIVE_TYPE_CDN1_const, &
                                             dfpt_tag, fi%dfpt%qvec%bk(:,iQ), dummy_results%ef, dummy_results%last_distance, den1)
                        call timestop("den1 IO")
                        
                        ! add the gradient to the density that we store
                        ! as we need den1 = z^(1) - grad as the input of dfpt_vgen
                        den1%mt(:,0:,iDtype,:) = den1%mt(:,0:,iDtype,:) - grRho3(iDir)%mt(:,0:,iDtype,:)
                    end if                     

#ifdef CPP_MPI
                    call den1%distribute(fmpi%mpi_comm)
#endif 
                    call timestart("Generating Potential Perturbation")
                    call dfpt_vgen(sternheimerJob,hybdat,fi%field,fi%input,xcpot,fi%atoms,sphhar,stars,fi%vacuum,fi%sym,&
                                    fi%dfpt,fi%cell,fmpi,fi%noco,nococonv,rho_local,vTot,&
                                    starsq,vTot1,.TRUE.,den1,iDtype,iDir,[1,1])
                    call timestop("Generating Potential Perturbation")
                    ! The matrix element needs the gradient correction in the MT 
                    vTot1%mt(:,0:,iDtype,:) = vTot1%mt(:,0:,iDtype,:) + grVtot3(iDir)%mt(:,0:,iDtype,:)

                    ! construct the electron-phonon element in cartesian basis 
                    call timestart("generate elph element")
                    call construct_elph_element(sternheimerJob,fi,sphhar,results,fmpi,enpara,nococonv,starsq,vTot1,vTot,rho, fi%dfpt%qvec%bk(:, iQ),&
                                        eig_id,q_eig_id,iDir,iDtype,killcont,l_real,gmatCart(:,:,:,:,iPerturb,iQ),bandWindow)

                    call timestop("generate elph element")
                    
                    ! reset some variables 
                    call starsq%reset_stars()
                    call vTot1%reset_dfpt()
                    call den1%reset_dfpt()
                    
                call timestop("Dirloop")
                end do ! iDir
                call timestop("Typeloop")
            end do ! iDtype

            call timestop("q-point elph")
        end do !iQ

#ifdef CPP_MPI
    call mpi_bcast(dynMats, size(dynMats), mpi_double_complex, 0, fmpi%mpi_comm, ierr)
#endif

        ! Symmetry unfolding of the el-ph elements onto the full q Brillouin zone.
        ! Without sym_full and fullsym_inp.xml the input mesh and its group are used, where the
        ! unfolding degenerates to a copy plus the time-reversal partners.
        inquire(file="fullsym_inp.xml",EXIST=l_fullsym)

        call timestart("elph symmetry unfolding")
        if (present(sym_full)) then
            sym_qpts = sym_full
            qpts = fi%dfpt%qvec
            call dfpt_check_sym_full(fi, sym_qpts)
        else if (l_fullsym) then
            if (fmpi%irank==0) write(*,*) "fullsym_inp.xml found: unfolding el-ph elements onto the full q BZ"
            call dfpt_read_fullsym(fmpi,fi,sym_qpts,qpts)
        else
            sym_qpts  = fi%sym
            qpts = fi%dfpt%qvec
        end if

        allocate(gmatCartBZ(bandWindowSize,bandWindowSize,size(fmpi%k_list),fi%input%jspins,3*fi%atoms%nat,qpts%nkptf))
        gmatCartBZ = cmplx(0.0,0.0)
        allocate(gmatQ(bandWindowSize,bandWindowSize,fi%kpts%nkpt,3*fi%atoms%nat))

        ! Construct the phases between rotation and what the solver at k' produced
        do ispin = 1 , fi%input%jspins
            call dfpt_build_lambda(fi,sym_qpts,fmpi,enpara,vTot,nococonv,stars,eig_id,ispin,bandWindow,lambda,mapped_kpt,eig_win)
            if (fmpi%irank==0) call dfpt_check_lambda(fi,lambda,eig_win,1e-6)
            ! the unfolding needs all source k-points: collect one irreducible q at a time
            do iQ = 1, size(q_list)
                gmatQ = cmplx(0.0,0.0)
                gmatQ(:,:,fmpi%k_list,:) = gmatCart(:,:,:,ispin,:,iQ)
#ifdef CPP_MPI
                call MPI_ALLREDUCE(MPI_IN_PLACE, gmatQ, size(gmatQ), MPI_DOUBLE_COMPLEX, MPI_SUM, fmpi%mpi_comm, ierr)
#endif
                call dfpt_unfold_gmat(fi,sym_qpts,qpts,ispin,iQ,lambda,mapped_kpt,fmpi%k_list,k_list_inv,gmatQ,gmatCartBZ)
            end do
            deallocate(lambda,mapped_kpt,eig_win)
        end do
        deallocate(gmatCart, gmatQ)
        call timestop("elph symmetry unfolding")

        
        ! Perform Wannier interpolation
        if (fi%wannierlib%l_wannierize) then
            call timestart("Wannier Interpolation elph")
            if (fmpi%irank==0) write(*,*) "Starting the interpolation of the matrix element"
            call el_ph_wannier(fmpi,fi,results,dynMats,gmatCartBZ,qpts,sym_qpts,fmpi%k_list)
            call timestop("Wannier Interpolation elph")
        end if

    end subroutine dfpt_postprocess_elph


end module m_dfpt_postprocess_pot
