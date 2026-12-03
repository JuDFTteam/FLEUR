!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_hsmt_nonsph
   USE m_juDFT
   USE m_hsmt_fjgj
   USE m_hsmt_ab
   USE m_abcoeff_store
#ifdef _OPENACC
   USE cublas
#endif
   USE m_types_atoms
   USE m_types_cell
   USE m_types_lapw
   USE m_types_mat
   USE m_types_mpi
   USE m_types_noco
   USE m_types_nococonv
   USE m_types_sym
   USE m_types_tlmplm
   IMPLICIT NONE
   PRIVATE
   PUBLIC hsmt_nonsph

CONTAINS
   SUBROUTINE hsmt_nonsph(n,fmpi,sym,atoms,ilSpinPr,ilSpin,igSpinPr,igSpin,chi,noco,nococonv,cell,lapw,td,fjgj,hmat,set0,lapwq,fjgjq)
#ifdef _OPENACC
#define CPP_zgemm cublaszgemm
#define CPP_zherk cublaszherk
#define CPP_data_c data_c
#else
#define CPP_zgemm zgemm
#define CPP_zherk zherk
#define CPP_data_c hmat%data_c
#endif

      TYPE(t_mpi),      INTENT(IN) :: fmpi
      TYPE(t_sym),      INTENT(IN) :: sym
      TYPE(t_noco),     INTENT(IN) :: noco
      TYPE(t_nococonv), INTENT(IN) :: nococonv
      TYPE(t_cell),     INTENT(IN) :: cell
      TYPE(t_atoms),    INTENT(IN) :: atoms
      TYPE(t_lapw),     INTENT(IN) :: lapw
      TYPE(t_tlmplm),   INTENT(IN) :: td
      TYPE(t_fjgj),     INTENT(IN) :: fjgj

      INTEGER,          INTENT(IN) :: n, ilSpinPr, ilSpin, igSpinPr, igSpin
      COMPLEX,          INTENT(IN) :: chi
      LOGICAL,          INTENT(IN) :: set0  !if true, initialize the hmat matrix with zeros

      CLASS(t_mat),INTENT(INOUT)     ::hmat

      TYPE(t_lapw), OPTIONAL, INTENT(IN) :: lapwq ! Additional set of lapw, in case
      TYPE(t_fjgj), OPTIONAL, INTENT(IN) :: fjgjq ! the left and right ones differ.

      INTEGER :: nn, na, ab_size, l, ll, size_ab_select, nv_select
      INTEGER :: size_data_c, size_ab, size_ab2 !these data-dimensions are not available so easily in openacc, hence we store them
      INTEGER :: ikGPr, ikG
      REAL    :: rchi
      COMPLEX :: cchi
      LOGICAL :: l_samelapw, l_herk, l_reused

      COMPLEX, ALLOCATABLE :: ab1(:,:),ab_select(:,:)
      COMPLEX, ALLOCATABLE :: abCoeffs(:,:), ab2(:,:), h_loc(:,:), data_c(:,:)

      COMPLEX, ALLOCATABLE :: abCoeffsPr(:,:)
      TYPE(t_lapw) :: lapwPr
      TYPE(t_fjgj) :: fjgjPr

      CALL timestart("non-spherical setup")
      CALL timestart("nonsph-init")
      l_samelapw = .FALSE.
      IF (.NOT.PRESENT(lapwq)) l_samelapw = .TRUE.
      IF (.NOT.l_samelapw) THEN
         lapwPr = lapwq
         fjgjPr = fjgjq
      ELSE
         lapwPr = lapw
         fjgjPr = fjgj
      END IF
      !$acc data copyin(fjgjPr,fjgjPr%fj,fjgjPr%gj)
      size_ab = maxval(lapw%nv)

      IF (fmpi%n_size==1) Then
         size_ab_select=size_ab
      ELSE
         size_ab_select=lapwPr%num_local_cols(igSpin)
      END IF

      ALLOCATE(ab_select(size_ab_select, 2 * atoms%lmaxd * (atoms%lmaxd + 2) + 2))
      ! abCoeffs and abCoeffsPr are allocated below and filled in hsmt_ab.
      ALLOCATE(ab1(size_ab, 2 * atoms%lmaxd * (atoms%lmaxd + 2) + 2))

      IF (igSpinPr.NE.igSpin) THEN
         ALLOCATE(ab2(lapwPr%nv(igSpinPr), 2 * atoms%lmaxd * (atoms%lmaxd + 2) + 2))
         size_ab2 = lapwPr%nv(igSpinPr)
      ELSE
         ALLOCATE(ab2(1,1))
         size_ab2 = 1
      END IF

#ifndef _OPENACC
      IF (hmat%l_real) THEN
         IF (ANY(SHAPE(hmat%data_c)/=SHAPE(hmat%data_r))) THEN
            DEALLOCATE(hmat%data_c)
            ALLOCATE(hmat%data_c(SIZE(hmat%data_r, 1), SIZE(hmat%data_r, 2)))
         END IF
         !$OMP PARALLEL DO DEFAULT(shared)
         DO l = 1, size(hmat%data_c, 2)
            hmat%data_c(:,l) = 0.0
         END DO
         !$OMP END PARALLEL DO
      END IF
      size_data_c = size(hmat%data_c, 1)
#else
      IF (hmat%l_real) THEN
         ALLOCATE(data_c(SIZE(hmat%data_r, 1), SIZE(hmat%data_r, 2)))
         size_data_c = size(data_c, 1)
      ELSE
         ALLOCATE(data_c(SIZE(hmat%data_c, 1), SIZE(hmat%data_c, 2)))
         size_data_c = size(data_c, 1)
      END IF
#endif

      ALLOCATE(h_loc(SIZE(td%h_loc_nonsph, 1), SIZE(td%h_loc_nonsph, 1)))
      h_loc = td%h_loc_nonsph(0:, 0:, n, ilSpinPr, ilSpin)

#ifdef _OPENACC
      !$acc enter data create(ab2,ab1,data_c,ab_select)copyin(h_loc)
      !$acc kernels present(data_c) default(none)
      data_c(:, :)=0.0
      !$acc end kernels
#endif
      CALL timestop("nonsph-init")
      DO nn = 1,atoms%neq(n)
         na = atoms%firstAtom(n) - 1 + nn
         IF ((sym%invsat(na)==0) .OR. (sym%invsat(na)==1)) THEN
            rchi = MERGE(REAL(chi), REAL(chi)*2, (sym%invsat(na)==0))
            cchi = MERGE(chi, chi*2, (sym%invsat(na)==0))

            ! abCoeffs for \sigma_{\alpha} and \sigma_{g}
            ! Denoted in comments as a
            ! [local spin primed -> '; global spin primed -> pr]
            CALL timestart("hsmt_ab_1")
            ! Own the abCoeffs mapping in the caller's scope -- see types_abc.F90 for why
            ! hsmt_ab must not do the `enter data` on its own dummy argument.
            l_reused = .FALSE.
            ab_size = hsmt_ab_size(atoms, n, .TRUE.)
            IF (ALLOCATED(abCoeffs)) THEN
               IF (SIZE(abCoeffs,1)/=ab_size .OR. SIZE(abCoeffs,2)/=lapw%nv(igSpin)) THEN
                  !$acc exit data delete(abCoeffs)
                  DEALLOCATE(abCoeffs)
               END IF
            END IF
            IF (.NOT.ALLOCATED(abCoeffs)) THEN
               l_reused = abcoeff_store_alloc(abCoeffs, ab_size, lapw%nv(igSpin), lapw%nk, igSpin, ilSpin, na, .TRUE., .TRUE.)
               IF (l_reused) THEN
                  !$acc enter data copyin(abCoeffs)
               ELSE
                  !$acc enter data create(abCoeffs)
               END IF
            END IF
            CALL hsmt_ab(sym, atoms, noco, nococonv, ilSpin, igSpin, n, na, cell, &
                       & lapw, fjgj, abCoeffs, ab_size, .TRUE., l_store=.TRUE., l_skip=l_reused)
            CALL timestop("hsmt_ab_1")
            CALL timestart("zgemm1")
            IF (l_samelapw.AND.(ilSpinPr==ilSpin)) THEN
               !!$acc update device(ab)
               !$acc host_data use_device(abCoeffs,ab1,h_loc)
               CALL CPP_zgemm("C", "N", lapw%nv(igSpin), ab_size, ab_size, cmplx(1.0, 0.0), &
                            & abCoeffs, SIZE(abCoeffs, 1), h_loc, size(td%h_loc_nonsph, 1), &
                            & cmplx(0.0, 0.0), ab1, size_ab)
               !$acc end host_data
            ELSE ! Needed, because t^H .NE. t!
               !!$acc update device(ab)
               !$acc host_data use_device(abCoeffs,ab1,h_loc)
               CALL CPP_zgemm("C", "C", lapw%nv(igSpin), ab_size, ab_size, cmplx(1.0, 0.0), &
                            & abCoeffs, SIZE(abCoeffs, 1), h_loc, size(td%h_loc_nonsph, 1), &
                            & cmplx(0.0, 0.0), ab1, size_ab)
               !$acc end host_data
            END IF
            CALL timestop("zgemm1")

            ! ab1 = MATMUL(TRANSPOSE(abCoeffs(:ab_size,:lapw%nv(igSpin))),h_loc(:ab_size,:ab_size,n,ilSpin))
            ! In locally diagonal case:
            ! ab1 = a^H * L (lower triangular matrix from Cholesky decomposition)
            ! Locally offdiagonal case:
            ! ab1 = a^H * t (potential matrix in lmp lm etc.)
            ! .NOT.l_samelapw:
            ! ab1 = a^H * t^H
            CALL timestart("select")

            ! The zherk branch below does not use ab_select
            l_herk = (igSpinPr==igSpin) .AND. (ilSpinPr==ilSpin) .AND. l_samelapw .AND. (fmpi%n_size==1)
#ifdef _OPENACC
            l_herk = .FALSE.
#endif
            IF (.NOT.l_herk) THEN
            ! Of these ab1 coeffs only a part is needed in case of MPI parallelism
            nv_select = lapw%nv(igSpin)
            !$acc kernels default(none) present(ab_select,ab1)copyin(fmpi)
            IF (fmpi%n_size>1) THEN
               ab_select(:, :) = ab1(fmpi%n_rank+1:nv_select:fmpi%n_size, :)
            ELSE
               ab_select(:, :) = ab1(:, :) !All of ab1 needed
            END IF
            !$acc end kernels
            END IF
            CALL timestop("select")

            IF (igSpinPr==igSpin) THEN
               IF (ilSpinPr==ilSpin) THEN
                  IF (l_samelapw) THEN
                     IF (fmpi%n_size==1) THEN !use z-herk trick on single PE
                        CALL timestart("zherk")
                        !$acc host_data use_device(data_c,ab1)
                        IF (set0 .and. nn == 1) THEN
                           !CPP_data_c = CMPLX(0.0,0.0)
                           CALL CPP_zherk("U", "N", lapw%nv(igSpinPr), ab_size, Rchi, &
                                        & ab1, size_ab, 0.0, CPP_data_c, size_data_c)
                        ELSE
                           CALL CPP_zherk("U", "N", lapw%nv(igSpinPr), ab_size, Rchi, &
                                        & ab1, size_ab, 1.0, CPP_data_c, size_data_c)
                        END IF
                        !$acc end host_data
                        ! conjgsolve:
                        ! data_c += Rchi * a^H * H * a
                        ! [only upper triangle]
                        CALL timestop("zherk")

                     ELSE ! zgemm case
                        CALL timestart("zgemm2")

                        !$acc host_data use_device(data_c,ab1,ab_select)
                        IF (set0 .and. nn == 1) THEN
                           !CPP_data_c = CMPLX(0.0,0.0)
                           CALL CPP_zgemm("N", "C", lapw%nv(igSpinPr), size_ab_select, ab_size, cchi, &
                                        & ab1, size_ab, ab_select, lapw%num_local_cols(igSpinPr), &
                                        & CMPLX(0.0, 0.0), CPP_data_c, size_data_c)
                        ELSE
                           CALL CPP_zgemm("N", "C", lapw%nv(igSpinPr), size_ab_select, ab_size, cchi, &
                                        & ab1, size_ab, ab_select, lapw%num_local_cols(igSpinPr), &
                                        & CMPLX(1.0, 0.0), CPP_data_c, size_data_c)
                        END IF
                        !$acc end host_data
                        CALL timestop("zgemm2")

                        ! conjgsolve:
                        ! ab_select = a^H * L
                        ! ab1 = a^H * L
                        ! data_c += cchi * ab1 * abselect^H
                        !         = cchi * a^H * H * a
                     END IF
                  ELSE ! Case for additional q on left vector.
                     CALL timestart("hsmt_ab_2")
                     ! Own the abCoeffs mapping in the caller's scope -- see types_abc.F90 for why
                     ! hsmt_ab must not do the `enter data` on its own dummy argument.
                     ab_size = hsmt_ab_size(atoms, n, .TRUE.)
                     IF (ALLOCATED(abCoeffsPr)) THEN
                        IF (SIZE(abCoeffsPr,1)/=ab_size .OR. SIZE(abCoeffsPr,2)/=lapwPr%nv(igSpin)) THEN
                           !$acc exit data delete(abCoeffsPr)
                           DEALLOCATE(abCoeffsPr)
                        END IF
                     END IF
                     IF (.NOT.ALLOCATED(abCoeffsPr)) THEN
                        ALLOCATE(abCoeffsPr(ab_size, lapwPr%nv(igSpin)))
                        !$acc enter data create(abCoeffsPr)
                     END IF
                     CALL hsmt_ab(sym, atoms, noco, nococonv, ilSpin, igSpin, n, na, cell, &
                                & lapwPr, fjgjPr, abCoeffsPr, ab_size, .TRUE.)
                     !!$acc update device (abCoeffsPr)
                     CALL timestop("hsmt_ab_2")
                     CALL timestart("zgemm3")

                     !$acc host_data use_device(abCoeffsPr,data_c,ab1,ab_select)
                     IF (set0 .and. nn == 1) THEN
                        CALL CPP_zgemm("C", "C", lapwPr%nv(igSpin), size_ab_select, ab_size, chi, &
                                     & abCoeffsPr, SIZE(abCoeffsPr, 1), ab_select, size_ab_select, &
                                     & CMPLX(0.0, 0.0), CPP_data_c, SIZE_data_c)
                     ELSE
                        CALL CPP_zgemm("C", "C", lapwPr%nv(igSpin), size_ab_select, ab_size, chi, &
                                     & abCoeffsPr, SIZE(abCoeffsPr, 1), ab_select, size_ab_select, &
                                     & CMPLX(1.0, 0.0), CPP_data_c, SIZE_data_c)
                     END IF
                     !$acc end host_data
                     CALL timestop("zgemm3")

                     ! data_c += chi * aq * abselect^H
                     !         = chi * aq^H * t * a
                  END IF
               ELSE !This is the case of a local off-diagonal contribution.
                  !It is not Hermitian, so we NEED to use zgemm CALL

                  ! abCoeffs for \sigma_{\alpha}^{'} and \sigma_{g}
                  CALL timestart("hsmt_ab_3")
                  ! Own the abCoeffs mapping in the caller's scope -- see types_abc.F90 for why
                  ! hsmt_ab must not do the `enter data` on its own dummy argument.
                  ab_size = hsmt_ab_size(atoms, n, .TRUE.)
                  IF (ALLOCATED(abCoeffsPr)) THEN
                     IF (SIZE(abCoeffsPr,1)/=ab_size .OR. SIZE(abCoeffsPr,2)/=lapwPr%nv(igSpin)) THEN
                        !$acc exit data delete(abCoeffsPr)
                        DEALLOCATE(abCoeffsPr)
                     END IF
                  END IF
                  IF (.NOT.ALLOCATED(abCoeffsPr)) THEN
                     ALLOCATE(abCoeffsPr(ab_size, lapwPr%nv(igSpin)))
                     !$acc enter data create(abCoeffsPr)
                  END IF
                  CALL hsmt_ab(sym, atoms, noco, nococonv, ilSpinPr, igSpin, n, na, cell, &
                             & lapwPr, fjgjPr, abCoeffsPr, ab_size, .TRUE.)
                  !!$acc update device(abCoeffsPr)
                  CALL timestop("hsmt_ab_3")
                  CALL timestart("zgemm4")

                  !$acc host_data use_device(abCoeffsPr,data_c,ab1,ab_select)
                  IF (set0 .and. nn == 1) THEN
                     !CPP_data_c = CMPLX(0.0,0.0)
                     CALL CPP_zgemm("C", "C", lapwPr%nv(igSpinPr), size_ab_select, ab_size, chi, &
                                  & abCoeffsPr, SIZE(abCoeffsPr, 1), ab_select, size_ab_select, &
                                  & CMPLX(0.0, 0.0), CPP_data_c, SIZE_data_c)
                  ELSE
                     CALL CPP_zgemm("C", "C", lapwPr%nv(igSpinPr), size_ab_select, ab_size, chi, &
                                  & abCoeffsPr, SIZE(abCoeffsPr, 1), ab_select, size_ab_select, &
                                  & CMPLX(1.0, 0.0), CPP_data_c, SIZE_data_c)
                  END IF
                  !$acc end host_data
                  CALL timestop("zgemm4")

                  ! conjgsolve:
                  ! ab_select = a^H * t
                  ! abCoeffs = a'
                  ! data_c += chi * abCoeffs^H * ab_select^H
                  !         = chi * a'^H * t * a
                  ! .NOT.l_samelapw:
                  ! ab_select = a^H * t^H
                  ! abCoeffs = aq'
                  ! data_c += chi * abCoeffs^H * ab_select^H
                  !         = chi * aq'^H * t * a
               END IF
            ELSE  !here the l_ss off-diagonal part starts
               !Second set of abCoeffs is needed
               ! abCoeffs for \sigma_{\alpha}^{'} and \sigma_{g}^{'}
               CALL timestart("hsmt_ab_4")
               ! Own the abCoeffs mapping in the caller's scope -- see types_abc.F90 for why
               ! hsmt_ab must not do the `enter data` on its own dummy argument.
               ab_size = hsmt_ab_size(atoms, n, .TRUE.)
               IF (ALLOCATED(abCoeffsPr)) THEN
                  IF (SIZE(abCoeffsPr,1)/=ab_size .OR. SIZE(abCoeffsPr,2)/=lapwPr%nv(igSpinPr)) THEN
                     !$acc exit data delete(abCoeffsPr)
                     DEALLOCATE(abCoeffsPr)
                  END IF
               END IF
               IF (.NOT.ALLOCATED(abCoeffsPr)) THEN
                  ALLOCATE(abCoeffsPr(ab_size, lapwPr%nv(igSpinPr)))
                  !$acc enter data create(abCoeffsPr)
               END IF
               CALL hsmt_ab(sym, atoms, noco, nococonv, ilSpinPr, igSpinPr, n, na, cell, &
                          & lapwPr, fjgjPr, abCoeffsPr, ab_size, .TRUE.)
               CALL timestop("hsmt_ab_4")
               IF (ilSpinPr==ilSpin) THEN
                  CALL timestart("zgemm5")

                  IF (l_samelapw) THEN
                     !!$acc update device (abCoeffs)
                     !$acc host_data use_device(abCoeffsPr,h_loc,ab2)
                     CALL CPP_zgemm("C", "N", lapwPr%nv(igSpinPr), ab_size, ab_size, CMPLX(1.0, 0.0), &
                                  & abCoeffsPr, SIZE(abCoeffsPr, 1), h_loc, size(td%h_loc_nonsph, 1), &
                                  & CMPLX(0.0, 0.0), ab2, size_ab2)
                     !$acc end host_data
                     !Multiply for Hamiltonian
                     !$acc host_data use_device(ab2,ab1,data_c,ab_select)
                     CALL CPP_zgemm("N", "C", lapwPr%nv(igSpinPr), lapwPr%num_local_cols(igSpin), ab_size, chi, &
                                  & ab2, size_ab2, ab_select, size_ab_select, &
                                  & CMPLX(1.0, 0.0), CPP_data_c, size_data_c)
                     !$acc end host_data
                     ! conjgsolve:
                     ! ab2 = aPr'^H * L
                     ! ab_select = a^H * L
                     ! data_c += chi * ab2 * ab_select^H
                     !         = chi * aPr'^H * H * a
                  ELSE
                     !$acc host_data use_device(abCoeffsPr,data_c,ab_select)
                     IF (set0 .AND. nn == 1) THEN
                        !CPP_data_c = CMPLX(0.0,0.0)
                        CALL CPP_zgemm("C", "C", lapwPr%nv(igSpinPr), lapwPr%num_local_cols(igSpin), ab_size, cchi, &
                                     & abCoeffsPr, SIZE(abCoeffsPr, 1), ab_select, size_ab_select, &
                                     & CMPLX(0.0, 0.0), CPP_data_c, SIZE_data_c)
                     ELSE
                        CALL CPP_zgemm("C", "C", lapwPr%nv(igSpinPr), lapwPr%num_local_cols(igSpin), ab_size, cchi, &
                                     & abCoeffsPr, SIZE(abCoeffsPr, 1), ab_select, size_ab_select, &
                                     CMPLX(1.0, 0.0), CPP_data_c, SIZE_data_c)
                     END IF
                     !$acc end host_data
                     ! abCoeffs = aqPr'
                     ! ab_select = a^H * t^H
                     ! data_c += cchi * abCoeffs^H *  abselect^H
                     !         = cchi * aqPr'^H * t * a
                  END IF
                  call timestop("zgemm5")
               ELSE
                  call timestart("zgemm6")
                  !$acc host_data use_device(abCoeffsPr,ab1,data_c,ab_select)
                  IF (set0 .AND. nn == 1) THEN
                     !CPP_data_c = CMPLX(0.0,0.0)
                     CALL CPP_zgemm("C", "C", lapwPr%nv(igSpinPr), lapwPr%num_local_cols(igSpin), ab_size, cchi, &
                                  & abCoeffsPr, SIZE(abCoeffsPr, 1), ab_select, size_ab_select, &
                                  & CMPLX(0.0, 0.0), CPP_data_c, SIZE_data_c)
                  ELSE
                     CALL CPP_zgemm("C", "C", lapwPr%nv(igSpinPr), lapwPr%num_local_cols(igSpin), ab_size, cchi, &
                                  & abCoeffsPr, SIZE(abCoeffsPr, 1), ab_select, size_ab_select, &
                                  CMPLX(1.0, 0.0), CPP_data_c, SIZE_data_c)
                  END IF
                  !$acc end host_data
                  ! conjgsolve:
                  ! ab_select = a^H * t
                  ! abCoeffs = aPr'
                  ! data_c += chi * abCoeffs^H * ab_select^H
                  !         = chi * aPr'^H * t * a
                  ! .NOT.l_samelapw:
                  ! ab_select = a^H * t^H
                  ! abCoeffs = aqPr'
                  ! data_c += chi * abCoeffs^H * ab_select^H
                  !         = chi * aqPr'^H * t * a
                  call timestop("zgemm6")
               END IF
            END IF
            ! Release the device copies and host arrays before the next nn.
            ! the storage keeps the host copy
            ! (includes waiting for the preceding asynchronous cuBLAS work)
            CALL timestart("nonsph: abCoeffs store/free")
            IF (l_use_abcoeff_store) THEN
               !$acc update self(abCoeffs)
            END IF
            !$acc exit data delete(abCoeffs)
            ! Hand the (unprimed) abCoeffs to the optional store for later reuse
            ! (no-op unless storage is enabled).
            CALL abcoeff_store_save(abCoeffs, lapw%nk, igSpin, ilSpin, na, .TRUE.)
            IF (ALLOCATED(abCoeffs)) DEALLOCATE(abCoeffs)
            IF (ALLOCATED(abCoeffsPr)) THEN
               !$acc exit data delete(abCoeffsPr)
               ! abCoeffsPr (primed lapwPr/fjgjPr) takes no part in the storage at
               ! all: the hsmt_ab calls above are made without l_store, so it is
               ! neither retrieved from nor saved to the slot it would share with
               ! the unprimed abCoeffs.
               DEALLOCATE(abCoeffsPr)
            END IF
            CALL timestop("nonsph: abCoeffs store/free")
         END IF
      END DO

      ! (includes waiting for the preceding asynchronous cuBLAS work)
      CALL timestart("nonsph: accumulate+cleanup")
#ifdef _OPENACC
         IF (hmat%l_real) THEN
            !$acc kernels present(hmat,hmat%data_r,data_c) default(none)
            hmat%data_r = hmat%data_r + real(data_c)
            !$acc end kernels
         ELSE
            if (set0) THEN
               !$acc kernels present(hmat,hmat%data_c,data_c) default(none)
               hmat%data_c =  data_c
               !$acc end kernels
            else
               !$acc kernels present(hmat,hmat%data_c,data_c) default(none)
               hmat%data_c = hmat%data_c + data_c
               !$acc end kernels
            endif
         END IF
      
#else
      IF (hmat%l_real) THEN
         !$OMP PARALLEL DO DEFAULT(shared)
         DO l = 1, size(hmat%data_c, 2)
            hmat%data_r(:, l) = hmat%data_r(:, l) + REAL(hmat%data_c(:, l))
         END DO
         !$OMP END PARALLEL DO
      END IF
#endif
     !$acc exit data delete(ab2,ab1,data_c,ab_select,h_loc)
      DEALLOCATE(ab_select,ab1,ab2,h_loc)
      IF (ALLOCATED(data_c)) DEALLOCATE(data_c)
      !$acc end data
      CALL timestop("nonsph: accumulate+cleanup")
      CALL timestop("non-spherical setup")
   END SUBROUTINE hsmt_nonsph

END MODULE m_hsmt_nonsph
