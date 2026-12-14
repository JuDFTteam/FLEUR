!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
!<@brief
!<The eigen routine sets up and solves the generalized eigenvalue problem
!More description at end of file
MODULE m_eigen
#ifdef CPP_MPI
   use mpi
#endif
   USE m_juDFT
   USE m_constants
   USE m_outfile
   USE m_eigen_hssetup
   USE m_pot_io
   USE m_eigen_diag
   USE m_local_Hamiltonian
   USE m_util
   USE m_eig66_io, ONLY: write_eig, read_eig
   USE m_xmlOutput
   USE m_symmetrize_matrix
   USE m_unfold_band_kpts
   USE m_types_mpimat
   USE m_store_load_hybrid
   USE m_npy
   USE m_types_mat
   USE m_types_enpara
   USE m_types_fleurinput
   USE m_types_forcetheo
   USE m_types_hub1data
   USE m_types_hybdat
   USE m_types_kpts
   USE m_types_lapw
   USE m_types_mpi
   USE m_types_nococonv
   USE m_types_potden
   USE m_types_misc
   USE m_types_sphhar
   USE m_types_stars
   USE m_types_tlmplm
   USE m_types_xcpot
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: eigen
CONTAINS
   !>The eigenvalue problem is constructed and solved in this routine. The following steps are performed:
   !> 1. Preparation: generate energy parameters, open eig-file
   !> 2. CALL to local_ham() : this constructs the local Hamiltonian (i.e. the Hamiltonian in the \f$ u,\dot u, u_{lo} \f$ basis) LDA+U is also added here
   !> 3. within the (collinear)spin and k-point loop: CALL to eigen_hssetup() to generate the matrices, CALL to eigen_diag() to perform diagonalization
   !> 4. writing (saving) of eigenvectors
   !>
   !>@author D. Wortmann
   !
   ! Modifications done to use this with DFPT phonons:
   ! a) We need additional MT-integrals from dfpt_tlmplm that cover the potential variation V1.
   ! b) The eigenvalues are to be evaluated for k+q, not k.
   ! c) Additionally, load in the occupied states for k without q.
   ! d) The work isn't done once the eigenvectors and eigenvalues are found. There is post-
   !    processing to gain the perturbed eigenvalues and eigenvectors.
   ! e) The latter are the actual output for the routine when used for DFPT. They are saved
   !    the same way as the eigenvalues before, but for a shifted eig_id.
   SUBROUTINE eigen(fi,fmpi,stars,sphhar,xcpot,forcetheo,enpara,nococonv,&
                    hybdat,iter,eig_id,results,inden,pot,potx,hub1data,&
                    bqpt, hmat_out, smat_out, vTau)

      !USE m_hsefunctional
      !USE m_icorrkeys


      IMPLICIT NONE

      type(t_fleurinput), intent(in)    :: fi
      TYPE(t_results),INTENT(INOUT):: results
      CLASS(t_xcpot),INTENT(IN)    :: xcpot
      TYPE(t_mpi),INTENT(IN)       :: fmpi
      CLASS(t_forcetheo),INTENT(IN):: forcetheo
      TYPE(t_hybdat), INTENT(INOUT):: hybdat
      TYPE(t_enpara),INTENT(INOUT) :: enpara
      TYPE(t_nococonv),INTENT(IN)  :: nococonv
      TYPE(t_stars),INTENT(IN)     :: stars
      TYPE(t_sphhar),INTENT(IN)    :: sphhar
      TYPE(t_potden),INTENT(IN)    :: inden !
      TYPE(t_hub1data),INTENT(INOUT):: hub1data
      TYPE(t_potden), INTENT(IN)   :: potx
      TYPE(t_potden),INTENT(IN)    :: pot

!    EXTERNAL MPI_BCAST    !only used by band_unfolding to broadcast the gvec

      ! Scalar Arguments
      INTEGER,INTENT(IN)    :: iter
      INTEGER,INTENT(IN)    :: eig_id

      REAL,    OPTIONAL, INTENT(IN) :: bqpt(3)
      CLASS(t_mat), OPTIONAL, INTENT(INOUT) :: hmat_out, smat_out
      TYPE(t_potden), OPTIONAL, INTENT(IN) :: vTau

      ! Local Scalars
      INTEGER jsp,nk,ne_all,ne_found,neigd2,dim_mat
      INTEGER nk_i,n_size,n_rank
      LOGICAL l_needs_vectors

      ! Local Arrays
      INTEGER              :: ierr
      INTEGER              :: neigBuffer(fi%kpts%nkpt,fi%input%jspins)

      COMPLEX              :: unfoldingBuffer(SIZE(results%unfolding_weights,1),fi%kpts%nkpt,fi%input%jspins) ! needed for unfolding bandstructure fmpi case

      INTEGER, ALLOCATABLE :: nvBuffer(:,:), nvBufferTemp(:,:), k_selection(:)
      REAL,    ALLOCATABLE :: bkpt(:)
      REAL,    ALLOCATABLE :: eig(:), eigBuffer(:,:,:)

      TYPE(t_tlmplm)            :: td
      TYPE(t_lapw)              :: lapw
      CLASS(t_mat), ALLOCATABLE :: zMat
      CLASS(t_mat), ALLOCATABLE :: hmat,smat
      CLASS(t_mat), ALLOCATABLE :: smat_unfold !used for unfolding bandstructure
      TYPE(t_kpts)              :: kpts_mod!kqpts ! basically kpts, but with q added onto each one.
    
      ! Variables for HF or fi%hybinp functional calculation
      INTEGER                   :: dealloc_stat, iqdir
      character(len=300)        :: errmsg
      real                      :: alpha_hybrid

      REAL :: qphon(3)

      !ALLOCATE(k_selection(16))
      !k_selection = [25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40]
      ALLOCATE(k_selection(1))
      !k_selection = [40,61,453]
      k_selection = [-1]


      !kqpts = fi%kpts
      kpts_mod = fi%kpts

      l_needs_vectors = .true.
      if (forcetheo%l_in_forcetheo_loop) then
         l_needs_vectors = forcetheo%l_needs_vectors
      endif

      ! Modify this from kpts only in DFPT case.
      ALLOCATE(bkpt(3))
      IF (PRESENT(bqpt)) THEN
          DO nk_i = 1, size(fmpi%k_list)
              !kqpts%bk(:, nk_i) = kqpts%bk(:, nk_i) + bqpt
              nk=fmpi%k_list(nk_i)
              bkpt = fi%kpts%bk(:, nk)
              DO iqdir = 1, 3
                 !IF (bkpt(iqdir)+bqpt(iqdir)>=0.5) bkpt(iqdir) = bkpt(iqdir) - 1.0
                 !IF (bkpt(iqdir)+bqpt(iqdir)<-0.5) bkpt(iqdir) = bkpt(iqdir) + 1.0
                 !IF (bkpt(iqdir)+bqpt(iqdir)>=0.5.AND.ABS(bqpt(iqdir))>1e-8) bkpt(iqdir) = bkpt(iqdir) - 1.0
                 !IF (bkpt(iqdir)+bqpt(iqdir)<-0.5.AND.ABS(bqpt(iqdir))>1e-8) bkpt(iqdir) = bkpt(iqdir) + 1.0
              END DO
              kpts_mod%bk(:, nk) = bkpt
          END DO
      END IF


      ALLOCATE(eig(fi%input%neig))
      ALLOCATE(eigBuffer(fi%input%neig,fi%kpts%nkpt,fi%input%jspins))
      ALLOCATE(nvBuffer(fi%kpts%nkpt,MERGE(1,fi%input%jspins,fi%noco%l_noco)),nvBufferTemp(fi%kpts%nkpt,MERGE(1,fi%input%jspins,fi%noco%l_noco)))

      !IF (fmpi%irank.EQ.0) CALL openXMLElementFormPoly('iteration',(/'numberForCurrentRun','overallNumber      '/),(/iter,pot%iter/),&
      !                                                RESHAPE((/19,13,5,5/),(/2,2/)))

      ! Set up and solve the eigenvalue problem
      !   loop over spins
      !     set up k-point independent t(l'm',lm) matrices

      alpha_hybrid = MERGE(xcpot%get_exchange_weight(),0.0,hybdat%l_subvxc)
      IF (xcpot%needs_MetaGGA_ham()) THEN
         CALL local_ham(sphhar,fi%atoms,fi%sym,fi%noco,nococonv,enpara,fmpi,pot,potx,inden,fi%input,fi%hub1inp,hub1data,td,alpha_hybrid=alpha_hybrid,vTau=vTau)
      ELSE
         CALL local_ham(sphhar,fi%atoms,fi%sym,fi%noco,nococonv,enpara,fmpi,pot,potx,inden,fi%input,fi%hub1inp,hub1data,td,alpha_hybrid=alpha_hybrid)
      ENDIF
      neigBuffer = 0
      results%neig = 0
      results%eig = 1.0e300
      eigBuffer = 1.0e300
      unfoldingBuffer = CMPLX(0.0,0.0)
      nvBuffer = 0
      nvBufferTemp = 0

      DO jsp = 1, MERGE(1,fi%input%jspins,fi%noco%l_noco)
         k_loop:DO nk_i = 1,size(fmpi%k_list)
            nk=fmpi%k_list(nk_i)

            bkpt = kpts_mod%bk(:, nk)
            ! Set up lapw list
            !CALL lapw%init(fi%input,fi%noco,nococonv, kqpts, fi%atoms, fi%sym, nk, fi%cell, fmpi)
            CALL lapw%init(fi%input,fi%noco,nococonv, kpts_mod, fi%atoms, fi%sym, nk, fi%cell, fmpi, bqpt)

            call timestart("Setup of H&S matrices")
            IF (xcpot%needs_MetaGGA_ham()) THEN
               CALL eigen_hssetup(jsp,fmpi,fi,results,inDen,potx,xcpot,enpara,nococonv,stars,sphhar,hybdat,td,pot,lapw,nk,smat,hmat,vTau=vTau)
            ELSE
               CALL eigen_hssetup(jsp,fmpi,fi,results,inDen,potx,xcpot,enpara,nococonv,stars,sphhar,hybdat,td,pot,lapw,nk,smat,hmat)
            ENDIF
            CALL timestop("Setup of H&S matrices")

            IF (PRESENT(hmat_out)) THEN
               IF (hmat_out%l_real) THEN
                  dim_mat = SIZE(smat%data_r(:,1))

                  CALL smat_out%init(.TRUE., dim_mat, dim_mat, fmpi%sub_comm, MPIMAT_ROWCYCLIC)
                  CALL hmat_out%init(smat_out)

                  hmat_out%data_r(:dim_mat,:dim_mat) = hmat%data_r
                  smat_out%data_r(:dim_mat,:dim_mat) = smat%data_r
               ELSE
                  dim_mat = SIZE(smat%data_c(:,1))

                  CALL smat_out%init(.FALSE., dim_mat, dim_mat, fmpi%sub_comm, MPIMAT_ROWCYCLIC)
                  CALL hmat_out%init(smat_out)

                  hmat_out%data_c(:dim_mat,:dim_mat) = hmat%data_c
                  smat_out%data_c(:dim_mat,:dim_mat) = smat%data_c
               END IF
            END IF

            IF (ANY(nk==k_selection)) THEN
!               CALL save_npy(int2str(eig_id)//"_"//int2str(nk)//"_h0.npy",hmat%data_r)
!               CALL save_npy(int2str(eig_id)//"_"//int2str(nk)//"_s0.npy",smat%data_r)
!               CALL save_npy(int2str(eig_id)//"_"//int2str(nk)//"_vk.npy",lapw%vk)
!               CALL save_npy(int2str(eig_id)//"_"//int2str(nk)//"_gvec.npy",lapw%gvec)
               write(9530,*) nk, lapw%bkpt, qphon
            END IF
            nvBuffer(nk,jsp) = lapw%nv(jsp)

            ne_all=fi%input%neig
            IF(ne_all < 0) ne_all = lapw%nmat
            IF(ne_all > lapw%nmat) ne_all = lapw%nmat

            !Try to symmetrize matrix
            !CALL symmetrize_matrix(fmpi,fi%noco,kqpts,nk,hmat,smat,.FALSE.)
            IF (.NOT.PRESENT(bqpt)) THEN
               CALL symmetrize_matrix(fmpi,fi%noco,kpts_mod,nk,hmat,smat,.FALSE.)
            END IF

            IF (fi%banddos%unfoldband .AND. (.NOT. fi%noco%l_soc)) THEN
               select type(smat)
               type is (t_mat)
                  allocate(t_mat::smat_unfold)
                  select type(smat_unfold)
                  type is (t_mat)
                     smat_unfold=smat
                     smat_unfold%data_c=CONJG(smat%data_c)
                  end select
               type is (t_mpimat)
                  allocate(t_mpimat::smat_unfold)
                  select type(smat_unfold)
                  type is (t_mpimat)
                     smat_unfold=smat
                     smat_unfold%data_c=CONJG(smat%data_c)
                  end select
               end select
            END IF

            ! Solve generalized eigenvalue problem.
            !     ne_all ... number of eigenpairs searched (and found) on this node
            !                on input, overall number of eigenpairs searched,
            !                on output, local number of eigenpairs found
            !     eig ...... all eigenvalues, output
            !     zMat ..... local eigenvectors, output
            if (fmpi%pe_diag) THEN
              CALL eigen_diag(hmat,smat,ne_all,eig,zMat,nk)
            ELSE
              ne_all=0
            endif
            CALL smat%free()
            CALL hmat%free()
            DEALLOCATE(hmat,smat, stat=dealloc_stat, errmsg=errmsg)
            if(dealloc_stat /= 0) call juDFT_error("deallocate failed for hmat or smat",&
                                                   hint=errmsg, calledby="eigen.F90")

            ! Output results
            CALL timestart("EV output")
            ne_found=ne_all
            
            IF (fmpi%n_rank == 0) THEN
                ! Only process 0 writes out the value of ne_all and the
                ! eigenvalues.
#ifdef CPP_MPI
                call MPI_COMM_RANK(fmpi%diag_sub_comm,n_rank,ierr)
                call MPI_COMM_SIZE(fmpi%diag_sub_comm,n_size,ierr)
#else
                n_rank = 0; n_size=1;
#endif

                if (l_needs_vectors) then
                  call write_eig(eig_id, nk,jsp,ne_found,ne_all,eig(:ne_all),n_start=n_size,n_end=n_rank,zMat=zMat)
                  IF (fi%noco%l_soc .AND. fi%hybinp%l_hybrid) &
                     CALL write_eig(hybdat%eig_id, nk,jsp,ne_found,ne_all,eig(:ne_all),n_start=n_size,n_end=n_rank,zMat=zMat)
                else
                  CALL write_eig(eig_id, nk,jsp,ne_found,ne_all,eig(:ne_all))
                  IF (fi%noco%l_soc .AND. fi%hybinp%l_hybrid) &
                     CALL write_eig(hybdat%eig_id, nk,jsp,ne_found,ne_all,eig(:ne_all))
               endif
               eigBuffer(:ne_all,nk,jsp) = eig(:ne_all)
            ELSE
                if (fmpi%pe_diag.and.l_needs_vectors) THEN 
                  CALL write_eig(eig_id, nk,jsp,ne_found,n_start=fmpi%n_size,n_end=fmpi%n_rank,zMat=zMat)
                  IF (fi%noco%l_soc .AND. fi%hybinp%l_hybrid) &
                     CALL write_eig(hybdat%eig_id, nk,jsp,ne_found,n_start=fmpi%n_size,n_end=fmpi%n_rank,zMat=zMat)
                ENDIF
            ENDIF
            neigBuffer(nk,jsp) = ne_found
#if defined(CPP_MPI)
            ! RMA synchronization
            CALL MPI_BARRIER(fmpi%MPI_COMM,ierr)
#endif
            CALL timestop("EV output")

            IF (fi%banddos%unfoldband .AND. (.NOT. fi%noco%l_soc)) THEN
               IF(modulo (fi%kpts%nkpt,fmpi%n_size).NE.0) call juDFT_error("number fi%kpts needs to be multiple of number fmpi threads",&
                   hint=errmsg, calledby="eigen.F90")
               CALL calculate_plot_w_n(fi%banddos,fi%cell,kpts_mod,zMat,lapw,nk,jsp,eig,results,fi%input,fi%atoms,unfoldingBuffer,fmpi,fi%noco%l_soc,smat_unfold=smat_unfold)
               CALL smat_unfold%free()
               DEALLOCATE(smat_unfold, stat=dealloc_stat, errmsg=errmsg)
               if(dealloc_stat /= 0) call juDFT_error("deallocate failed for smat_unfold",&
                                                      hint=errmsg, calledby="eigen.F90")
            END IF

            IF (allocated(zmat)) THEN
              call zMat%free()
              deallocate(zMat)
            ENDIF
         END DO  k_loop
#ifdef CPP_MPI
         !print *,"Remaining Barriers:",size(fmpi%k_list)+1,fmpi%max_length_k_list
         DO nk=size(fmpi%k_list)+1,fmpi%max_length_k_list
            CALL MPI_BARRIER(fmpi%MPI_COMM,ierr)
         ENDDO
#endif            
      END DO ! spin loop ends

      neigd2 = MIN(fi%input%neig,lapw%dim_nbasfcn())
#ifdef CPP_MPI
      IF (fi%banddos%unfoldband .AND. (.NOT. fi%noco%l_soc)) THEN
         results%unfolding_weights = CMPLX(0.0,0.0)
       CALL MPI_ALLREDUCE(unfoldingBuffer,results%unfolding_weights,SIZE(results%unfolding_weights,1)*SIZE(results%unfolding_weights,2)*SIZE(results%unfolding_weights,3),MPI_DOUBLE_COMPLEX,MPI_SUM,fmpi%mpi_comm,ierr)
      END IF
      CALL MPI_ALLREDUCE(neigBuffer,results%neig,fi%kpts%nkpt*fi%input%jspins,MPI_INTEGER,MPI_MAX,fmpi%mpi_comm,ierr)
      CALL MPI_ALLREDUCE(eigBuffer(:neigd2,:,:),results%eig(:neigd2,:,:),neigd2*fi%kpts%nkpt*fi%input%jspins,MPI_DOUBLE_PRECISION,MPI_MIN,fmpi%mpi_comm,ierr)
      CALL MPI_ALLREDUCE(nvBuffer(:,:),nvBufferTemp(:,:),size(nvbuffer),MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
      CALL MPI_BARRIER(fmpi%MPI_COMM,ierr)
#else
      results%neig(:,:) = neigBuffer(:,:)
      results%eig(:neigd2,:,:) = eigBuffer(:neigd2,:,:)
      results%unfolding_weights(:,:,:) = unfoldingBuffer(:,:,:)
      nvBufferTemp(:,:) = nvBuffer(:,:)
#endif
      !CALL save_npy(int2str(eig_id)//"_eig0.npy",results%eig(:neigd2,:,1))

      IF(fmpi%irank.EQ.0) THEN
         WRITE(out_unit(OUT_DETAILED),'(a)') ''
         WRITE(out_unit(OUT_DETAILED),'(a)') '              basis set size:'
         WRITE(out_unit(OUT_DETAILED),'(a)') '      jsp    ikpt     nv      LOs  overall'
         DO jsp = 1, MERGE(1,fi%input%jspins,fi%noco%l_noco)
            DO nk = 1, fi%kpts%nkpt
               WRITE(out_unit(OUT_DETAILED),'(5i8)') jsp, nk, nvBufferTemp(nk,jsp), fi%atoms%nlotot, nvBufferTemp(nk,jsp) + fi%atoms%nlotot
            END DO
         END DO
      END IF

      enpara%epara_min = MINVAL(enpara%el0)
      enpara%epara_min = MIN(MINVAL(enpara%ello0),enpara%epara_min)
   END SUBROUTINE eigen
END MODULE m_eigen
