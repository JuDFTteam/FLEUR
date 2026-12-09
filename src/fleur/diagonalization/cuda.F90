!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
module m_cuda_diag
   use m_types_mat
   use m_types_mpimat
   use m_judft
#ifdef CPP_CUSOLVER
   use cusolverDn
#endif
   use m_types_solver
   implicit none
   private
   public :: cuda_gev, cuda_std, t_solver_cuda
#ifdef CPP_CUSOLVER
   public :: handle
#endif
!**********************************************************
!     Solve the generalized eigenvalue problem
!     using the cusolver library
!**********************************************************
   type, extends(t_solver)::t_solver_cuda
   contains
      procedure        :: solve_gev => cuda_GEV
      procedure        :: solve_std_dp => cuda_std
   end type
   public :: get_solver_cuda

#ifdef CPP_CUSOLVER
   type(cusolverDnHandle)  :: handle
#endif

contains

   function get_solver_cuda() result(solver)
      class(t_solver), allocatable :: solver
      allocate (t_solver_cuda :: solver)
      solver%name = "cuda"
#ifdef CPP_CUSOLVER
      solver%available = .true.
#else
      solver%available = .false.
#endif
      solver%parallel = .false.
      solver%serial = .true.
      solver%generalized = .true.
      solver%standard = .true.
      solver%single_precision = .false.
      solver%transform = .false.
      solver%GPU = .true.
      solver%use_sp = .false.
   end function

   subroutine cuda_gev(self, hmat, smat, ne, eig, zmat, ikpt)
    !!Simple driver to solve Generalized Eigenvalue Problem using CuSolverDN
      implicit none
      class(t_solver_cuda) ::self
      class(t_mat), intent(INOUT) :: hmat, smat
      integer, intent(INOUT)      :: ne
      class(t_mat), allocatable, intent(OUT)    :: zmat
      real, intent(OUT)           :: eig(:)
      integer, intent(IN)         :: ikpt

#ifdef CPP_CUSOLVER
      integer                 :: istat, ne_found, lwork_d, devinfo(1)
      real, allocatable        :: work_d(:), eig_tmp(:)
      complex, allocatable     :: work_c(:)

      call timestart("CUDA GEV")
      call timestart("cuda: init handle")
      call cuda_init_handle()
      call timestop("cuda: init handle")

      call timestart("cuda: alloc")
      allocate (t_mat::zmat)
      allocate (eig_tmp(hmat%matsize1))
      call zmat%alloc(hmat%l_real, hmat%matsize1, ne)
      call timestop("cuda: alloc")
    !!$acc Data copyin(hmat,smat)
      if (hmat%l_real) then
         associate (h => hmat%data_r, s => smat%data_r)
            ! only the eigenvectors in the first ne_found columns of h are copied back
            call timestart("cuda: H2D")
            !$ACC DATA copyin(s,h) COPYOUT(eig_tmp)
            call timestop("cuda: H2D")
            call timestart("cuda: bufferSize")
            !$ACC HOST_DATA USE_DEVICE(s,h,eig_tmp)
            istat = cusolverDnDsygvdx_bufferSize(handle, CUSOLVER_EIG_TYPE_1, CUSOLVER_EIG_MODE_VECTOR, CUSOLVER_EIG_RANGE_I, &
                                                 CUBLAS_FILL_MODE_UPPER, hmat%matsize1, h, hmat%matsize1, &
                                                 s, smat%matsize1, 0.0, 0.0, 1, ne, ne_found, eig_tmp, lwork_d)
            !$acc end host_data
            if (istat /= CUSOLVER_STATUS_SUCCESS) call judft_error('cusolverDnZhegvdx_buffersize failed')
            call timestop("cuda: bufferSize")
            call timestart("cuda: work alloc")
            allocate (work_d(lwork_d))
            !$ACC DATA create(work_d,devinfo)
            call timestop("cuda: work alloc")
            call timestart("cuda: solve")
            !$ACC HOST_DATA USE_DEVICE(s,h,eig_tmp,work_d,devinfo)
            istat = cusolverDnDsygvdx(handle, CUSOLVER_EIG_TYPE_1, CUSOLVER_EIG_MODE_VECTOR, CUSOLVER_EIG_RANGE_I, &
                                      CUBLAS_FILL_MODE_UPPER, hmat%matsize1, h, hmat%matsize1, &
                                      s, smat%matsize1, 0.0, 0.0, 1, ne, ne_found, eig_tmp, work_d, lwork_d, devinfo(1))
            !$ACC END HOST_DATA
            !$acc update self(devinfo)
            call timestop("cuda: solve")
            !$ACC END DATA
            call timestart("cuda: D2H")
            if (istat == CUSOLVER_STATUS_SUCCESS .and. devinfo(1) == 0) then
               !$acc update self(h(:, 1:ne_found))
            end if
            call timestop("cuda: D2H")
            call timestart("cuda: end data")
            !$ACC END DATA
            call timestop("cuda: end data")
            if (istat /= CUSOLVER_STATUS_SUCCESS) call judft_error('cusolverDnDsygvdx failed')
            if (devinfo(1) /= 0) call judft_error("cusolverDnDsygvdx failed", no=devinfo(1))
            call timestart("cuda: copy to zmat")
            ne = ne_found
            call zmat%alloc(hmat%l_real, hmat%matsize1, ne_found)
            zmat%data_r = h(:, :ne_found)
            eig = eig_tmp(:ne)
            call timestop("cuda: copy to zmat")
         end associate
      else
         associate (h => hmat%data_c, s => smat%data_c)
            call timestart("cuda: H2D")
            !$ACC DATA copyin(s,h) COPYOUT(eig_tmp)
            call timestop("cuda: H2D")
            call timestart("cuda: bufferSize")
            !$ACC HOST_DATA USE_DEVICE(s,h,eig_tmp)
            istat = cusolverDnZhegvdx_bufferSize(handle, CUSOLVER_EIG_TYPE_1, CUSOLVER_EIG_MODE_VECTOR, CUSOLVER_EIG_RANGE_I, &
                                                 CUBLAS_FILL_MODE_UPPER, hmat%matsize1, h, hmat%matsize1, &
                                                 s, smat%matsize1, 0.0, 0.0, 1, ne, ne_found, eig_tmp, lwork_d)
            !$acc end host_data
            if (istat /= CUSOLVER_STATUS_SUCCESS) write (*, *) 'cusolverDnZhegvdx_buffersize failed'
            call timestop("cuda: bufferSize")
            call timestart("cuda: work alloc")
            allocate (work_c(lwork_d))
            !$ACC DATA create(work_c,devinfo)
            call timestop("cuda: work alloc")
            call timestart("cuda: solve")
            !$ACC HOST_DATA USE_DEVICE(s,h,eig_tmp,work_c,devinfo)
            istat = cusolverDnZhegvdx(handle, CUSOLVER_EIG_TYPE_1, CUSOLVER_EIG_MODE_VECTOR, CUSOLVER_EIG_RANGE_I, &
                                      CUBLAS_FILL_MODE_UPPER, hmat%matsize1, h, hmat%matsize1, &
                                      s, smat%matsize1, 0.0, 0.0, 1, ne, ne_found, eig_tmp, work_c, lwork_d, devinfo(1))
            !$ACC END HOST_DATA
            !$acc update self(devinfo)
            call timestop("cuda: solve")
            if (istat /= CUSOLVER_STATUS_SUCCESS) then
               write (*, *) devinfo
               call judft_error('cusolverDnZhegvdx failed')
            end if
            if (devinfo(1) /= 0) call judft_error("cusolverDnZhegvdx failed", no=devinfo(1))
            !$ACC END DATA
            call timestart("cuda: D2H")
            !$acc update self(h(:, 1:ne_found))
            call timestop("cuda: D2H")
            call timestart("cuda: end data")
            !$ACC END DATA
            call timestop("cuda: end data")
            call timestart("cuda: copy to zmat")
            ne = ne_found
            call zmat%alloc(hmat%l_real, hmat%matsize1, ne_found)
            zmat%data_c = h(:, :ne_found)
            eig = eig_tmp(:ne)
            call timestop("cuda: copy to zmat")

         end associate
      end if
#endif

      call timestop("CUDA GEV")

   end subroutine

#ifdef CPP_CUSOLVER
   subroutine cuda_init_handle()
      !! Create the cusolver handle once
      integer :: istat
      logical, save :: firstcall = .true.
      if (firstcall) then
         firstcall = .false.
         istat = cusolverDnCreate(handle)
         if (istat /= CUSOLVER_STATUS_SUCCESS) call judft_error('handle creation failed')
      end if
   end subroutine
#endif

   subroutine cuda_std(self, hmat, ne, eig, zmat)
      !! Standard eigenvalue problem using CuSolverDN (lowest ne eigenpairs)
      implicit none
      class(t_solver_cuda)        :: self
      class(t_mat), intent(INOUT) :: hmat
      integer, intent(INOUT)      :: ne
      class(t_mat), allocatable, intent(OUT) :: zmat
      real, intent(OUT)           :: eig(:)

#ifdef CPP_CUSOLVER
      integer                 :: istat, ne_found, lwork_d, devinfo(1), n
      real, allocatable       :: work_d(:), eig_tmp(:)
      complex, allocatable    :: work_c(:)

      call timestart("CUDA STD")
      call cuda_init_handle()

      n = hmat%matsize1
      if (n /= hmat%matsize2) call judft_error("Non-square matrix in cuda_std")
      allocate (t_mat::zmat)
      allocate (eig_tmp(n))
      if (hmat%l_real) then
         associate (h => hmat%data_r)
            !$ACC DATA copyin(h) COPYOUT(eig_tmp)
            !$ACC HOST_DATA USE_DEVICE(h,eig_tmp)
            istat = cusolverDnDsyevdx_bufferSize(handle, CUSOLVER_EIG_MODE_VECTOR, CUSOLVER_EIG_RANGE_I, &
                                                 CUBLAS_FILL_MODE_UPPER, n, h, n, 0.0, 0.0, 1, ne, ne_found, eig_tmp, lwork_d)
            !$ACC END HOST_DATA
            if (istat /= CUSOLVER_STATUS_SUCCESS) call judft_error('cusolverDnDsyevdx_bufferSize failed')
            allocate (work_d(lwork_d))
            !$ACC DATA create(work_d,devinfo)
            !$ACC HOST_DATA USE_DEVICE(h,eig_tmp,work_d,devinfo)
            istat = cusolverDnDsyevdx(handle, CUSOLVER_EIG_MODE_VECTOR, CUSOLVER_EIG_RANGE_I, &
                                      CUBLAS_FILL_MODE_UPPER, n, h, n, 0.0, 0.0, 1, ne, ne_found, eig_tmp, work_d, lwork_d, devinfo(1))
            !$ACC END HOST_DATA
            !$acc update self(devinfo)
            !$ACC END DATA
            if (istat == CUSOLVER_STATUS_SUCCESS .and. devinfo(1) == 0) then
               !$acc update self(h(:, 1:ne_found))
            end if
            !$ACC END DATA
            if (istat /= CUSOLVER_STATUS_SUCCESS) call judft_error('cusolverDnDsyevdx failed')
            if (devinfo(1) /= 0) call judft_error("cusolverDnDsyevdx failed", no=devinfo(1))
            ne = ne_found
            call zmat%alloc(hmat%l_real, n, ne_found)
            zmat%data_r = h(:, :ne_found)
         end associate
      else
         associate (h => hmat%data_c)
            !$ACC DATA copyin(h) COPYOUT(eig_tmp)
            !$ACC HOST_DATA USE_DEVICE(h,eig_tmp)
            istat = cusolverDnZheevdx_bufferSize(handle, CUSOLVER_EIG_MODE_VECTOR, CUSOLVER_EIG_RANGE_I, &
                                                 CUBLAS_FILL_MODE_UPPER, n, h, n, 0.0, 0.0, 1, ne, ne_found, eig_tmp, lwork_d)
            !$ACC END HOST_DATA
            if (istat /= CUSOLVER_STATUS_SUCCESS) call judft_error('cusolverDnZheevdx_bufferSize failed')
            allocate (work_c(lwork_d))
            !$ACC DATA create(work_c,devinfo)
            !$ACC HOST_DATA USE_DEVICE(h,eig_tmp,work_c,devinfo)
            istat = cusolverDnZheevdx(handle, CUSOLVER_EIG_MODE_VECTOR, CUSOLVER_EIG_RANGE_I, &
                                      CUBLAS_FILL_MODE_UPPER, n, h, n, 0.0, 0.0, 1, ne, ne_found, eig_tmp, work_c, lwork_d, devinfo(1))
            !$ACC END HOST_DATA
            !$acc update self(devinfo)
            !$ACC END DATA
            if (istat == CUSOLVER_STATUS_SUCCESS .and. devinfo(1) == 0) then
               !$acc update self(h(:, 1:ne_found))
            end if
            !$ACC END DATA
            if (istat /= CUSOLVER_STATUS_SUCCESS) call judft_error('cusolverDnZheevdx failed')
            if (devinfo(1) /= 0) call judft_error("cusolverDnZheevdx failed", no=devinfo(1))
            ne = ne_found
            call zmat%alloc(hmat%l_real, n, ne_found)
            zmat%data_c = h(:, :ne_found)
         end associate
      end if
      eig(:min(size(eig), ne)) = eig_tmp(:min(size(eig), ne))
      call timestop("CUDA STD")
#else
      call judft_error("FLEUR was built without cuSOLVER", calledby="cuda_std")
#endif
   end subroutine

end module m_cuda_diag
