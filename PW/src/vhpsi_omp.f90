!
! Copyright (C) 2001-2025 Quantum ESPRESSO Foundation
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
#if defined(__OPENMP_GPU)
!-----------------------------------------------------------------------
MODULE hubbard_omp
  !-----------------------------------------------------------------------
  !! Device copy of the Hubbard projectors \(\texttt{wfcU}\) for the OpenMP
  !! offload build. \(\texttt{wfcU}\) is rewritten on the host in many places
  !! (for every k-point, after ionic steps, in the linear-response codes), so
  !! the copy is refreshed whenever any element of \(\texttt{wfcU}\) differs
  !! from what was last uploaded, instead of at every place that changes it.
  !
  USE kinds, ONLY : DP
  !
  IMPLICIT NONE
  SAVE
  PRIVATE
  !
  PUBLIC :: wfcU_d, sync_wfcU_d, hub_proj_omp_k, hub_proj_omp_gamma
  PUBLIC :: zgemm_dev, calbec_dev
  !
  INTERFACE calbec_dev
     MODULE PROCEDURE calbec_dev_k, calbec_dev_gamma
  END INTERFACE
  !
  COMPLEX(DP), ALLOCATABLE :: wfcU_d(:,:)
  !! copy of wfcU that is mapped on the device; the host side records what
  !! the device holds
  !
CONTAINS
  !
  !-----------------------------------------------------------------------
  SUBROUTINE sync_wfcU_d()
    !---------------------------------------------------------------------
    !! Makes \(\texttt{wfcU_d}\) on the device equal to \(\texttt{wfcU}\).
    !
    USE ldaU,             ONLY : wfcU
    !
    IMPLICIT NONE
    !
    INTEGER :: j
    !
    IF ( ALLOCATED(wfcU_d) ) THEN
       IF ( ANY( SHAPE(wfcU_d) /= SHAPE(wfcU) ) ) THEN
          !$omp target exit data map(delete:wfcU_d)
          DEALLOCATE( wfcU_d )
       ENDIF
    ENDIF
    !
    IF ( ALLOCATED(wfcU_d) ) THEN
       ! Every element is compared: a change of the atomic positions can
       ! leave any given set of rows as it was (the rows whose G-vector is
       ! perpendicular to the displacement).
       DO j = 1, SIZE(wfcU,2)
          IF ( ANY( wfcU_d(:,j) /= wfcU(:,j) ) ) EXIT
       ENDDO
       IF ( j > SIZE(wfcU,2) ) RETURN
    ELSE
       ALLOCATE( wfcU_d(SIZE(wfcU,1),SIZE(wfcU,2)) )
       !$omp target enter data map(alloc:wfcU_d)
    ENDIF
    !
    CALL ZCOPY( SIZE(wfcU), wfcU, 1, wfcU_d, 1 )
    !$omp target update to(wfcU_d)
    !
  END SUBROUTINE sync_wfcU_d
  !
  !-----------------------------------------------------------------------
  SUBROUTINE hub_proj_omp_k( npw, m, psi, proj )
    !---------------------------------------------------------------------
    !! proj = <wfcU|psi> computed on the device, for psi on the host: k
    !! points (sum over npw plane waves) and noncollinear spinors (sum over
    !! both components). The sum over processors is included.
    !
    USE becmod,           ONLY : calbec
    USE control_flags,    ONLY : offload_omp
    USE noncollin_module, ONLY : noncolin
    USE mp_bands,         ONLY : intra_bgrp_comm
    USE mp,               ONLY : mp_sum
    !
    IMPLICIT NONE
    !
    INTEGER, INTENT(IN) :: npw, m
    COMPLEX(DP), INTENT(IN) :: psi(:,:)
    COMPLEX(DP), INTENT(OUT) :: proj(:,:)
    !
    INTEGER :: ldw, nwfc
    !
    CALL sync_wfcU_d()
    ldw = SIZE(wfcU_d,1)
    nwfc = SIZE(wfcU_d,2)
    ! "always": a mapping of psi left by the caller may hold older data.
    !$omp target data map(always,to:psi)
    IF ( noncolin ) THEN
       !$omp target data map(from:proj)
       CALL MYZGEMM2( 'C', 'N', nwfc, m, ldw, (1.0_dp,0.0_dp), wfcU_d, ldw, &
                      psi, ldw, (0.0_dp,0.0_dp), proj, nwfc, .TRUE. )
       !$omp end target data
       CALL mp_sum( proj(:,1:m), intra_bgrp_comm )
    ELSE
       CALL calbec( offload_omp, npw, wfcU_d, psi, proj, m )
    ENDIF
    !$omp end target data
    !
  END SUBROUTINE hub_proj_omp_k
  !
  !-----------------------------------------------------------------------
  SUBROUTINE hub_proj_omp_gamma( npw, m, psi, proj )
    !---------------------------------------------------------------------
    !! Gamma-point version of \(\texttt{hub_proj_omp_k}\).
    !
    USE becmod,           ONLY : calbec
    USE control_flags,    ONLY : offload_omp
    !
    IMPLICIT NONE
    !
    INTEGER, INTENT(IN) :: npw, m
    COMPLEX(DP), INTENT(IN) :: psi(:,:)
    REAL(DP), INTENT(OUT) :: proj(:,:)
    !
    CALL sync_wfcU_d()
    !$omp target data map(always,to:psi)
    CALL calbec( offload_omp, npw, wfcU_d, psi, proj, m )
    !$omp end target data
    !
  END SUBROUTINE hub_proj_omp_gamma
  !
  !-----------------------------------------------------------------------
  SUBROUTINE zgemm_dev( transa, transb, m, n, k, alpha, a, lda, b, ldb, &
                        beta, c, ldc )
    !---------------------------------------------------------------------
    !! ZGEMM on the device for operands that live on the host: a and b are
    !! uploaded and c is downloaded at every call. Meant for the products
    !! over plane waves in routines that otherwise run on the host.
    !
    IMPLICIT NONE
    !
    CHARACTER(LEN=1), INTENT(IN) :: transa, transb
    INTEGER, INTENT(IN) :: m, n, k, lda, ldb, ldc
    COMPLEX(DP), INTENT(IN) :: alpha, beta
    COMPLEX(DP), INTENT(IN) :: a(lda,*), b(ldb,*)
    COMPLEX(DP), INTENT(INOUT) :: c(ldc,*)
    !
    INTEGER :: na, nb, ra, rb
    !
    IF ( m <= 0 .OR. n <= 0 ) RETURN
    IF ( k <= 0 ) THEN
       CALL ZGEMM( transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc )
       RETURN
    ENDIF
    ! rows and columns of a and b that the product reads
    ra = k
    na = m
    IF ( transa == 'N' .OR. transa == 'n' ) THEN
       ra = m
       na = k
    ENDIF
    rb = n
    nb = k
    IF ( transb == 'N' .OR. transb == 'n' ) THEN
       rb = k
       nb = n
    ENDIF
    ! Callers pass array elements as the start of a block, so only the
    ! storage the product touches is mapped.
    CALL zgemm_dev_mapped( transa, transb, m, n, k, alpha, a, lda*(na-1)+ra, lda, &
                           b, ldb*(nb-1)+rb, ldb, beta, c, ldc*(n-1)+m, ldc )
    !
  END SUBROUTINE zgemm_dev
  !
  !-----------------------------------------------------------------------
  SUBROUTINE zgemm_dev_mapped( transa, transb, m, n, k, alpha, a, la, lda, &
                               b, lb, ldb, beta, c, lc, ldc )
    !---------------------------------------------------------------------
    !! Maps the la, lb and lc elements that the product touches and calls
    !! the device ZGEMM.
    !
    IMPLICIT NONE
    !
    CHARACTER(LEN=1), INTENT(IN) :: transa, transb
    INTEGER, INTENT(IN) :: m, n, k, la, lda, lb, ldb, lc, ldc
    COMPLEX(DP), INTENT(IN) :: alpha, beta
    COMPLEX(DP), INTENT(IN) :: a(la), b(lb)
    COMPLEX(DP), INTENT(INOUT) :: c(lc)
    !
    !$omp target data map(always,to:a,b) map(always,tofrom:c)
    CALL MYZGEMM2( transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, .TRUE. )
    !$omp end target data
    !
  END SUBROUTINE zgemm_dev_mapped
  !
  !-----------------------------------------------------------------------
  SUBROUTINE calbec_dev_k( offload, npw, beta, psi, betapsi )
    !---------------------------------------------------------------------
    !! \(\texttt{calbec}\) on the device for beta and psi that live on the
    !! host (uploaded at every call). The first argument only keeps the
    !! argument list of the host call.
    !
    USE kinds,         ONLY : offload_kind_cpu
    USE becmod,        ONLY : calbec
    USE control_flags, ONLY : offload_omp
    !
    IMPLICIT NONE
    !
    TYPE(offload_kind_cpu), INTENT(IN) :: offload
    INTEGER, INTENT(IN) :: npw
    COMPLEX(DP), INTENT(IN) :: beta(:,:), psi(:,:)
    COMPLEX(DP), INTENT(OUT) :: betapsi(:,:)
    !
    !$omp target data map(always,to:beta,psi)
    CALL calbec( offload_omp, npw, beta, psi, betapsi )
    !$omp end target data
    !
  END SUBROUTINE calbec_dev_k
  !
  !-----------------------------------------------------------------------
  SUBROUTINE calbec_dev_gamma( offload, npw, beta, psi, betapsi )
    !---------------------------------------------------------------------
    !! Gamma-point version of \(\texttt{calbec_dev_k}\).
    !
    USE kinds,         ONLY : offload_kind_cpu
    USE becmod,        ONLY : calbec
    USE control_flags, ONLY : offload_omp
    !
    IMPLICIT NONE
    !
    TYPE(offload_kind_cpu), INTENT(IN) :: offload
    INTEGER, INTENT(IN) :: npw
    COMPLEX(DP), INTENT(IN) :: beta(:,:), psi(:,:)
    REAL(DP), INTENT(OUT) :: betapsi(:,:)
    !
    !$omp target data map(always,to:beta,psi)
    CALL calbec( offload_omp, npw, beta, psi, betapsi )
    !$omp end target data
    !
  END SUBROUTINE calbec_dev_gamma
  !
END MODULE hubbard_omp
!
!-----------------------------------------------------------------------
SUBROUTINE vhpsi_omp( ldap, np, mps, psip, hpsi )
  !-----------------------------------------------------------------------
  !! Adds the Hubbard potential applied to \(\texttt{psip}\) to
  !! \(\texttt{hpsi}\), both on the device (OpenMP offload). Covers what
  !! \(\texttt{vhpsi}\) and \(\texttt{vhpsi_nc}\) do on the host: DFT+U,
  !! DFT+U+J, background states, DFT+U+V, and the noncollinear cases.
  !
  !! The two products with the projectors, proj = <wfcU|psip> and
  !! hpsi += wfcU * coeff, run on the device. The coefficients
  !! coeff = V_hub * proj involve only the (number of projectors) x
  !! (number of bands) array proj and are computed on the host.
  !
  USE kinds,            ONLY : DP
  USE becmod,           ONLY : calbec
  USE control_flags,    ONLY : gamma_only, offload_omp
  USE noncollin_module, ONLY : noncolin, npol
  USE lsda_mod,         ONLY : current_spin
  USE scf,              ONLY : v
  USE ions_base,        ONLY : nat, ntyp => nsp, ityp
  USE ldaU,             ONLY : nwfcU, lda_plus_u_kind, Hubbard_l, Hubbard_l2, &
                               Hubbard_l3, is_hubbard, is_hubbard_back,       &
                               backall, offsetU, offsetU_back, offsetU_back1, &
                               ldim_u, neighood, at_sc, phase_fac, Hubbard_V, &
                               v_nsg
  USE mp_bands,         ONLY : intra_bgrp_comm
  USE mp,               ONLY : mp_sum
  USE hubbard_omp,      ONLY : wfcU_d, sync_wfcU_d
  !
  IMPLICIT NONE
  !
  INTEGER, INTENT(IN) :: ldap
  !! leading dimension of arrays psip, hpsi (per spinor component)
  INTEGER, INTENT(IN) :: np
  !! true dimension of psip, hpsi
  INTEGER, INTENT(IN) :: mps
  !! number of states psip
  COMPLEX(DP), INTENT(IN) :: psip(ldap*npol,mps)
  !! the wavefunction
  COMPLEX(DP), INTENT(INOUT) :: hpsi(ldap*npol,mps)
  !! Hamiltonian dot psi
  !
  ! ... local variables
  !
  REAL(DP),    ALLOCATABLE :: rproj(:,:), rcoeff(:,:)
  COMPLEX(DP), ALLOCATABLE :: proj(:,:), coeff(:,:)
  INTEGER :: ldw, nrow
  !
  CALL start_clock( 'vhpsi' )
  !
  CALL sync_wfcU_d()
  ldw = ldap*npol
  ALLOCATE( proj(nwfcU,mps), coeff(nwfcU,mps) )
  !
  ! ... proj = <wfcU|psip>
  !
  IF ( gamma_only ) THEN
     ALLOCATE( rproj(nwfcU,mps), rcoeff(nwfcU,mps) )
     CALL calbec( offload_omp, np, wfcU_d, psip, rproj, mps )
     proj(:,:) = CMPLX( rproj(:,:), 0.0_dp, KIND=DP )
  ELSEIF ( noncolin ) THEN
     !$omp target data map(from:proj)
     CALL MYZGEMM2( 'C', 'N', nwfcU, mps, ldw, (1.0_dp,0.0_dp), wfcU_d, ldw, &
                    psip, ldw, (0.0_dp,0.0_dp), proj, nwfcU, .TRUE. )
     !$omp end target data
     CALL mp_sum( proj, intra_bgrp_comm )
  ELSE
     CALL calbec( offload_omp, np, wfcU_d, psip, proj, mps )
  ENDIF
  !
  ! ... coeff = V_hub * proj
  !
  coeff(:,:) = (0.0_dp,0.0_dp)
  IF ( lda_plus_u_kind == 0 .OR. lda_plus_u_kind == 1 ) THEN
     IF ( noncolin ) THEN
        CALL coeff_U_nc()
     ELSE
        CALL coeff_U()
     ENDIF
  ELSEIF ( lda_plus_u_kind == 2 ) THEN
     IF ( noncolin ) THEN
        CALL coeff_UV_nc()
     ELSE
        CALL coeff_UV()
     ENDIF
  ENDIF
  !
  ! ... hpsi = hpsi + wfcU * coeff
  !
  IF ( gamma_only ) THEN
     rcoeff(:,:) = DBLE( coeff(:,:) )
     !$omp target data map(to:rcoeff)
     CALL MYDGEMM2( 'N', 'N', 2*np, mps, nwfcU, 1.0_dp, wfcU_d, 2*ldw, rcoeff, &
                    nwfcU, 1.0_dp, hpsi, 2*ldw, .TRUE. )
     !$omp end target data
     DEALLOCATE( rproj, rcoeff )
  ELSE
     nrow = np
     IF ( noncolin ) nrow = ldw
     !$omp target data map(to:coeff)
     CALL MYZGEMM2( 'N', 'N', nrow, mps, nwfcU, (1.0_dp,0.0_dp), wfcU_d, ldw, &
                    coeff, nwfcU, (1.0_dp,0.0_dp), hpsi, ldw, .TRUE. )
     !$omp end target data
  ENDIF
  !
  DEALLOCATE( proj, coeff )
  !
  CALL stop_clock( 'vhpsi' )
  !
  RETURN
  !
CONTAINS
  !
  !-----------------------------------------------------------------------
  INTEGER FUNCTION hub_col( na, m )
    !---------------------------------------------------------------------
    !! Column of wfcU holding projector m of atom na, where m runs over the
    !! standard states first and then over the background states.
    !
    INTEGER, INTENT(IN) :: na, m
    INTEGER :: nt
    !
    nt = ityp(na)
    hub_col = offsetU(na) + m
    IF ( m > 2*Hubbard_l(nt)+1 ) &
       hub_col = offsetU_back(na) - 2*Hubbard_l(nt) - 1 + m
    IF ( backall(nt) .AND. m > 2*Hubbard_l(nt)+1+2*Hubbard_l2(nt)+1 ) &
       hub_col = offsetU_back1(na) - 2*Hubbard_l(nt) - 2 - 2*Hubbard_l2(nt) + m
    !
  END FUNCTION hub_col
  !
  !-----------------------------------------------------------------------
  SUBROUTINE coeff_U()
    !---------------------------------------------------------------------
    !! DFT+U (and +J), collinear: v%ns and, for the background, v%nsb.
    !
    INTEGER :: na, nt, ldim, ldim0, off
    !
    DO na = 1, nat
       nt = ityp(na)
       IF ( is_hubbard(nt) ) THEN
          ldim = 2*Hubbard_l(nt) + 1
          off = offsetU(na)
          coeff(off+1:off+ldim,:) = coeff(off+1:off+ldim,:) + &
               MATMUL( v%ns(1:ldim,1:ldim,current_spin,na), proj(off+1:off+ldim,:) )
       ENDIF
       IF ( is_hubbard_back(nt) ) THEN
          ldim = 2*Hubbard_l2(nt) + 1
          off = offsetU_back(na)
          coeff(off+1:off+ldim,:) = coeff(off+1:off+ldim,:) + &
               MATMUL( v%nsb(1:ldim,1:ldim,current_spin,na), proj(off+1:off+ldim,:) )
          IF ( backall(nt) ) THEN
             ldim0 = 2*Hubbard_l2(nt) + 1
             ldim  = 2*Hubbard_l3(nt) + 1
             off = offsetU_back1(na)
             coeff(off+1:off+ldim,:) = coeff(off+1:off+ldim,:) + &
                  MATMUL( v%nsb(ldim0+1:ldim0+ldim,ldim0+1:ldim0+ldim,current_spin,na), &
                          proj(off+1:off+ldim,:) )
          ENDIF
       ENDIF
    ENDDO
    !
  END SUBROUTINE coeff_U
  !
  !-----------------------------------------------------------------------
  SUBROUTINE coeff_UV()
    !---------------------------------------------------------------------
    !! DFT+U+V, collinear. For each pair (I,J) of the neighbour list:
    !! -V_IJ/2 * [ n^IJ |phi^I><phi^J|psi> + n^JI |phi^J><phi^I|psi> ],
    !! with v_nsg = -V_IJ * n^JI and the Bloch phase of J on the first term.
    !
    INTEGER :: na1, na2, nt1, nt2, equiv_na2, viz, m1, m2, c1, c2
    COMPLEX(DP) :: phase, vv
    !
    DO na1 = 1, nat
       nt1 = ityp(na1)
       IF ( .NOT. ( is_hubbard(nt1) .OR. is_hubbard_back(nt1) ) ) CYCLE
       DO viz = 1, neighood(na1)%num_neigh
          na2 = neighood(na1)%neigh(viz)
          equiv_na2 = at_sc(na2)%at
          nt2 = ityp(equiv_na2)
          phase = phase_fac(na2)
          IF ( .NOT. ( is_hubbard(nt2) .OR. is_hubbard_back(nt2) ) ) CYCLE
          IF ( Hubbard_V(na1,na2,1) == 0.d0 .AND. Hubbard_V(na1,na2,2) == 0.d0 .AND. &
               Hubbard_V(na1,na2,3) == 0.d0 .AND. Hubbard_V(na1,na2,4) == 0.d0 .AND. &
               ALL( v_nsg(:,:,viz,na1,current_spin) == 0.0d0 ) ) CYCLE
          DO m1 = 1, ldim_u(nt1)
             c1 = hub_col( na1, m1 )
             DO m2 = 1, ldim_u(nt2)
                c2 = hub_col( equiv_na2, m2 )
                vv = v_nsg(m2,m1,viz,na1,current_spin) * 0.5d0
                IF ( gamma_only ) THEN
                   coeff(c1,:) = coeff(c1,:) + DBLE(vv) * proj(c2,:)
                   coeff(c2,:) = coeff(c2,:) + DBLE(vv) * proj(c1,:)
                ELSE
                   coeff(c1,:) = coeff(c1,:) + phase * CONJG(vv) * proj(c2,:)
                   coeff(c2,:) = coeff(c2,:) + CONJG(phase) * vv * proj(c1,:)
                ENDIF
             ENDDO
          ENDDO
       ENDDO
    ENDDO
    !
  END SUBROUTINE coeff_UV
  !
  !-----------------------------------------------------------------------
  SUBROUTINE coeff_U_nc()
    !---------------------------------------------------------------------
    !! DFT+U (and +J), noncollinear: v%ns_nc couples the spinor components.
    !
    INTEGER :: na, nt, ldim, off, is1, is2, r0, c0
    !
    DO na = 1, nat
       nt = ityp(na)
       IF ( .NOT. is_hubbard(nt) ) CYCLE
       ldim = 2*Hubbard_l(nt) + 1
       off = offsetU(na)
       DO is1 = 1, npol
          DO is2 = 1, npol
             r0 = off + ldim*(is1-1)
             c0 = off + ldim*(is2-1)
             coeff(r0+1:r0+ldim,:) = coeff(r0+1:r0+ldim,:) + &
                  MATMUL( v%ns_nc(1:ldim,1:ldim,npol*(is1-1)+is2,na), proj(c0+1:c0+ldim,:) )
          ENDDO
       ENDDO
    ENDDO
    !
  END SUBROUTINE coeff_U_nc
  !
  !-----------------------------------------------------------------------
  SUBROUTINE coeff_UV_nc()
    !---------------------------------------------------------------------
    !! DFT+U+V, noncollinear.
    !
    INTEGER :: na1, na2, nt1, nt2, equiv_na2, viz, m1, m2, is1, is2, c1, c2, &
               ldim1, ldim2
    COMPLEX(DP) :: phase, vv
    !
    DO na1 = 1, nat
       nt1 = ityp(na1)
       IF ( .NOT. is_hubbard(nt1) ) CYCLE
       ldim1 = ldim_u(nt1)
       DO viz = 1, neighood(na1)%num_neigh
          na2 = neighood(na1)%neigh(viz)
          equiv_na2 = at_sc(na2)%at
          nt2 = ityp(equiv_na2)
          phase = phase_fac(na2)
          ldim2 = ldim_u(nt2)
          IF ( .NOT. is_hubbard(nt2) ) CYCLE
          IF ( Hubbard_V(na1,na2,1) == 0.d0 .AND. &
               ALL( v_nsg(:,:,viz,na1,:) == 0.0d0 ) ) CYCLE
          DO is1 = 1, npol
             DO is2 = 1, npol
                DO m1 = 1, ldim1
                   c1 = offsetU(na1) + m1 + ldim1*(is1-1)
                   DO m2 = 1, ldim2
                      c2 = offsetU(equiv_na2) + m2 + ldim2*(is2-1)
                      vv = v_nsg(m2,m1,viz,na1,npol*(is2-1)+is1) * 0.5d0
                      coeff(c1,:) = coeff(c1,:) + phase * CONJG(vv) * proj(c2,:)
                      coeff(c2,:) = coeff(c2,:) + CONJG(phase) * vv * proj(c1,:)
                   ENDDO
                ENDDO
             ENDDO
          ENDDO
       ENDDO
    ENDDO
    !
  END SUBROUTINE coeff_UV_nc
  !
END SUBROUTINE vhpsi_omp
#else
!-----------------------------------------------------------------------
MODULE hubbard_omp
  !-----------------------------------------------------------------------
  !! Empty without OpenMP offload. CMake's Fortran dependency scan does not
  !! evaluate the preprocessor condition above, so it expects this module
  !! in every build.
  !
  IMPLICIT NONE
  !
END MODULE hubbard_omp
!
!-----------------------------------------------------------------------
SUBROUTINE vhpsi_omp( ldap, np, mps, psip, hpsi )
  !-----------------------------------------------------------------------
  !! Only used with OpenMP offload.
  !
  USE kinds,            ONLY : DP
  USE noncollin_module, ONLY : npol
  !
  IMPLICIT NONE
  !
  INTEGER, INTENT(IN) :: ldap, np, mps
  COMPLEX(DP), INTENT(IN) :: psip(ldap*npol,mps)
  COMPLEX(DP), INTENT(INOUT) :: hpsi(ldap*npol,mps)
  !
  CALL errore( 'vhpsi_omp', 'called without OpenMP offload', 1 )
  !
END SUBROUTINE vhpsi_omp
#endif
