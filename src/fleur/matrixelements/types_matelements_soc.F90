!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions 
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
!>  Spin-orbit matrix elements <psi_m | H_so | psi_n> at one k-point, as the four
!>  2x2 spinor blocks.
!>
!>  Muffin-tin only: the operator lives inside the spheres, so the plane-wave
!>  coefficients are never touched. zMat and radfun arrive unused -- the radial
!>  integrals are precomputed in rsoc%rso and the angular part in rsoc%soangl, so
!>  what is left here is contracting both against the abc coefficients, site by
!>  site and l by l.
!>
!>  The ket band index is distributed row-cyclically over sub_comm; with one rank
!>  the loop is the serial one.
!>
!>  Like the spin and orbital providers, the accumulation forms c_i * conj(c_j),
!>  which is the conjugate of the <i|H_so|j> this type documents. The consumer
!>  undoes it.
MODULE m_types_matelements_soc
    USE m_types_matelements
    USE m_types_mat
    USE m_types_rsoc
    USE m_types_atoms
    USE m_types_input
    USE m_types_mpi
    USE m_types_enpara
    USE m_types_lapw
    USE m_types_cell
    USE m_types_noco
    USE m_types_nococonv
    USE m_types_sym
    USE m_types_potden
    USE m_judft
    USE m_types_abc
    USE m_types_radfun
    IMPLICIT NONE
   !> Only the type. init and calc_matrix_elements are reached through it -- secvar_soc
   !> and melem_coarse both call them as bindings -- so they are not part of the surface.
    PRIVATE
    PUBLIC :: t_matelements_soc

    TYPE, EXTENDS(t_matelements) :: t_matelements_soc
        TYPE(t_atoms),  POINTER :: atoms  => NULL()
        TYPE(t_noco),   POINTER :: noco   => NULL()
        TYPE(t_input),  POINTER :: input  => NULL()
        TYPE(t_sym),    POINTER :: sym    => NULL()
        TYPE(t_cell),   POINTER :: cell   => NULL()
        TYPE(t_enpara), POINTER :: enpara => NULL()
        TYPE(t_lapw),   POINTER :: lapw   => NULL()
        TYPE(t_potden), POINTER :: vtot   => NULL()
        TYPE(t_rsoc),   POINTER :: rsoc   => NULL()
        TYPE(t_mpi),    POINTER :: fmpi   => NULL()
        TYPE(t_nococonv),POINTER :: nococonv => NULL()
    CONTAINS
        PROCEDURE :: init => soc_init
        PROCEDURE :: calc_matrix_elements => soc_calc_matrix_elements
    END TYPE t_matelements_soc

CONTAINS

    SUBROUTINE soc_init(this, atoms, noco, input, sym, cell, enpara, lapw, vtot, rsoc,  fmpi, nococonv)
        CLASS(t_matelements_soc), INTENT(INOUT) :: this
        TYPE(t_atoms),  TARGET, INTENT(IN) :: atoms
        TYPE(t_noco),   TARGET, INTENT(IN) :: noco
        TYPE(t_input),  TARGET, INTENT(IN) :: input
        TYPE(t_sym),    TARGET, INTENT(IN) :: sym
        TYPE(t_cell),   TARGET, INTENT(IN) :: cell
        TYPE(t_enpara), TARGET, INTENT(IN) :: enpara
        TYPE(t_lapw),   TARGET, INTENT(IN) :: lapw
        TYPE(t_potden), TARGET, INTENT(IN) :: vtot
        TYPE(t_rsoc),   TARGET, INTENT(IN) :: rsoc
        TYPE(t_mpi),    TARGET, INTENT(IN) :: fmpi
        TYPE(t_nococonv), TARGET, INTENT(IN) :: nococonv

        !SOC is a spinor operator coupling the two spin channels, while the
        !first-variation wave functions are pure spin states; the result
        !matrix hence has a 2x2 spinor structure
        this%spinoroperator = .TRUE.
        this%spinorwavefcts = .FALSE.


        this%atoms  => atoms
        this%noco   => noco
        this%input  => input
        this%sym    => sym
        this%cell   => cell
        this%enpara => enpara
        this%lapw   => lapw
        this%vtot   => vtot
        this%rsoc   => rsoc
        this%fmpi   => fmpi
        this%nococonv => nococonv
    END SUBROUTINE soc_init

    SUBROUTINE soc_calc_matrix_elements(this, zmat, abc, radfun)

        CLASS(t_matelements_soc), INTENT(INOUT) :: this
        TYPE(t_mat),    INTENT(IN) :: zMat(:)   !unused, SOC works on the abc coefficients only
        TYPE(t_abc),    INTENT(IN) :: abc(:,:)  !(2,ntype)
        TYPE(t_radfun), INTENT(IN) :: radfun(:) !unused, the radial integrals are precomputed in rsoc

        INTEGER :: num_bands
        INTEGER :: n, l, m, ll1, jcof, icof
        INTEGER :: j, jl, i1, j1, na, m1
        INTEGER :: nb, nloc, nl, nrl, nrmax
        REAL    :: rs
        COMPLEX :: sa
        COMPLEX, ALLOCATABLE :: s(:,:,:), b(:,:,:)

        IF (.NOT.ALLOCATED(this%mat)) THEN
            CALL judft_bug("soc_calc_matrix_elements: The result matrix is not allocated.")
        END IF
        IF (SIZE(this%mat,1) /= 2 .OR. SIZE(this%mat,2) /= 2 ) THEN
            CALL judft_bug("soc_calc_matrix_elements: The matrix must be a 2x2 spinor matrix.")
        END IF
        IF (SIZE(abc,1) /= 2 .OR. SIZE(abc,2) /= this%atoms%ntype) THEN
            CALL judft_bug("soc_calc_matrix_elements: The abc coefficients must have shape (2,ntype).")
        END IF
        num_bands = SIZE(abc(1,1)%cof,1)
        !matsize1 equals the global number of bands also for the row-cyclic
        !distributed t_mpimat blocks (full rows are local there)
        IF (this%mat(1,1)%matsize1 /= num_bands) THEN
            CALL judft_bug("soc_calc_matrix_elements: The matrix size does not match the abc coefficients.")
        END IF

        !Ket bands handled by this rank: j = n_rank+1, n_rank+1+n_size, ... (row-cyclic),
        !stored in local column jl = (j-1)/n_size + 1.
        nb = num_bands
        nloc = 0
        IF (this%fmpi%n_rank+1 <= nb) nloc = (nb - this%fmpi%n_rank - 1)/this%fmpi%n_size + 1
        IF (nloc == 0) RETURN
        nrmax = SIZE(this%rsoc%rso,1)
        ALLOCATE(s(nloc, 2*this%atoms%lmaxd+1, nrmax), b(nloc, 2*this%atoms%lmaxd+1, nrmax))

        CALL timestart("SOC matrix elements")
        DO n = 1,this%atoms%ntype
         DO j1=1,2
            DO i1=1,2
               DO na = 1, this%atoms%neq(n)
                  DO l = 1,this%atoms%lmax(n)
                     ll1 = l*(l+1)
                     nl = 2*l+1
                     nrl = abc(1,n)%n_r(l)
                     !s(j,m,jcof) = sum_m1 soangl(l,m1,j1,l,m,i1) * conj(c_j1(j,lm1,jcof))
                     CALL timestart("SOC angular contraction")
                     s(:,1:nl,1:nrl) = CMPLX(0.,0.)
                     DO jcof = 1,nrl
                        DO m = -l,l
                           DO m1 = -l,l
                              sa = this%rsoc%soangl(l,m1,j1,l,m,i1)
                              DO jl = 1,nloc
                                 j = this%fmpi%n_rank + 1 + (jl-1)*this%fmpi%n_size
                                 s(jl,m+l+1,jcof) = s(jl,m+l+1,jcof) + sa*conjg(abc(j1,n)%cof(j,ll1+m1,jcof,na))
                              ENDDO
                           ENDDO
                        ENDDO
                     ENDDO
                     CALL timestop("SOC angular contraction")
                     CALL timestart("SOC radial contraction")
                     !b(j,m,icof) = sum_jcof rso(icof,jcof) * s(j,m,jcof)
                     b(:,1:nl,1:nrl) = CMPLX(0.,0.)
                     DO jcof = 1,nrl
                        DO icof = 1,nrl
                           rs = this%rsoc%rso(icof,jcof,n,l,i1,j1)
                           b(:,1:nl,icof) = b(:,1:nl,icof) + rs*s(:,1:nl,jcof)
                        ENDDO
                     ENDDO
                     CALL timestop("SOC radial contraction")
                     CALL timestart("SOC zgemm")
                     !mat(i,j) += sum_{m,icof} c_i1(i,lm,icof) * b(j,m,icof)
                     DO icof = 1,nrl
                        CALL zgemm('N','T',nb,nloc,nl,CMPLX(1.,0.), &
                                   abc(i1,n)%cof(:,ll1-l:ll1+l,icof,na),SIZE(abc(i1,n)%cof,1), &
                                   b(:,:,icof),nloc,CMPLX(1.,0.), &
                                   this%mat(i1,j1)%data_c,SIZE(this%mat(i1,j1)%data_c,1))
                     ENDDO
                     CALL timestop("SOC zgemm")
                  ENDDO ! l
               ENDDO  ! na
            ENDDO   !i1 spin
         ENDDO !!j1 spin
      ENDDO !n atom types
      CALL timestop("SOC matrix elements")

      !> The result is conj(<i|H_so|j>) = sum c_i*conj(c_j)*conj(soangl(i-part,j-part)),
      !> and conj(soangl(a,b)) = soangl(b,a) as soangl is Hermitian.

    END SUBROUTINE soc_calc_matrix_elements
END MODULE m_types_matelements_soc  
