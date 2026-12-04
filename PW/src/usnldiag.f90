!
! Copyright (C) 2001-2024 Quantum ESPRESSO Foundation
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!
!-----------------------------------------------------------------------
SUBROUTINE usnldiag (npw, npol, h_diag, s_diag)
  !-----------------------------------------------------------------------
  !!
  !!    Compute the diagonal part of the H and S matrices.
  !!    Needed on input:
  !!    - kinetic energy (g2kin)
  !!    - Vloc(G=0) (v_of_0)
  !!    - nonlocal pseudopotential terms
  !!    With OpenACC, g2kin and PP terms must be present on device
  !!    On output:
  !!    - Hamiltonian    diagonal (h_diag)
  !!    - Overlap matrix diagonal (s_diag)
  !!    With OpenACC, h_diag and s_diag are on device if ACC variables;
  !!    otherwise, they are computed on device and copied to host
  !!
  USE kinds,            ONLY: DP
  USE ions_base,        ONLY: nat, ityp, ntyp => nsp
  USE wvfct,            ONLY: npwx, g2kin
  USE lsda_mod,         ONLY: current_spin
  USE uspp,             ONLY: deeq, vkb, qq_at, qq_so, deeq_nc, ofsbeta
  USE uspp_param,       ONLY: upf, nh, nhm
  USE noncollin_module, ONLY: noncolin, lspinorb
  USE scf,              ONLY: v_of_0
#if defined(__OPENMP_GPU)
  USE uspp_init,        ONLY: vkb_on_device
#endif
  !
  IMPLICIT NONE
  !
  INTEGER, INTENT(in) :: npw
  ! number of plane waves
  INTEGER, INTENT(in) :: npol
  ! number of polarizations (2 for noncolinear, 1 for colinear)
  REAL(dp), INTENT(out) :: h_diag (npwx,npol)
  ! the diagonal part of the hamiltonian
  REAL(dp), INTENT(out) :: s_diag (npwx,npol)
  ! the diagonal part of the S matrix
  !
  INTEGER :: i
  !$acc data present( g2kin ) present_or_copyout( h_diag, s_diag )
  !
  !$acc parallel loop
  DO i = 1, npw
     h_diag(i,1:npol) = g2kin(i) + v_of_0
     s_diag(i,1:npol) = 1.d0
  END DO
  !
  IF (noncolin) THEN
     CALL usnldiag_nc ( )
  ELSE
     CALL usnldiag_k ( )
  END IF
  ! 
  !$acc end data
  !
CONTAINS
  !
  !-----------------------------------------------------------------------
  SUBROUTINE usnldiag_nc ( ) 
    !-----------------------------------------------------------------------
    !
    COMPLEX(DP), ALLOCATABLE :: pc1(:,:,:), pc2(:,:,:)
    !$acc declare device_resident(pc1, pc2)
    COMPLEX(DP) :: ac
    INTEGER :: ig, ikb, jkb, ih, jh, na, nt, ipol, nhnt, offset
    !
    IF ( nhm == 0 ) RETURN
    !
    !$acc data present ( vkb, deeq_nc, qq_so, qq_at )
    ALLOCATE( pc1(nhm,nhm,npol), pc2(nhm,nhm,npol) )
    DO nt = 1, ntyp
       nhnt = nh(nt)
       DO na = 1, nat
          IF (ityp (na) == nt) THEN
             offset = ofsbeta(na)
             !$acc parallel loop collapse(2)
             DO ih = 1, nhnt
                DO jh = 1, nhnt
                   ! Note: in order to keep the code simple, here we deal
                   !       with the generale case of nondiagonal "deeq" only,
                   !       but for non-US and non-multiprojector case, the
                   !       diagonal ih = jh terms are the only nonzero terms
                   pc1(ih,jh,1) = deeq_nc (ih, jh, na, 1)
                   pc1(ih,jh,2) = deeq_nc (ih, jh, na, 4)
                   IF (lspinorb) THEN
                      pc2(ih,jh,1) = qq_so(ih, jh, 1, nt)
                      pc2(ih,jh,2) = qq_so(ih, jh, 4, nt)
                   ELSE
                      pc2(ih,jh,1) = qq_at (ih, jh, na)
                      pc2(ih,jh,2) = qq_at (ih, jh, na)
                   ENDIF
                ENDDO
             ENDDO
             !$acc parallel loop collapse(2)
             DO ig = 1, npw
                DO ipol = 1, npol
                   !$acc loop seq collapse(2)
                   DO ih = 1, nhnt
                      DO jh = 1, nhnt
                         ikb = offset + ih
                         jkb = offset + jh
                         ac = vkb (ig, ikb) *conjg( vkb (ig, jkb))
                         h_diag (ig,ipol) = h_diag (ig,ipol) + pc1(ih,jh,ipol) * ac
                         s_diag (ig,ipol) = s_diag (ig,ipol) + pc2(ih,jh,ipol) * ac
                      ENDDO
                   ENDDO
                ENDDO
             ENDDO
          ENDIF
       ENDDO
    ENDDO
    DEALLOCATE( pc2, pc1 )
    !$acc end data 
  END SUBROUTINE usnldiag_nc
  !
  !-----------------------------------------------------------------------
  SUBROUTINE usnldiag_k ( ) 
    !-----------------------------------------------------------------------
    !
    REAL(DP), ALLOCATABLE :: pr1(:,:), pr2(:,:)
    !$acc declare device_resident(pr1, pr2)
    REAL(DP)    :: ar
    INTEGER :: ig, ikb, jkb, ih, jh, na, nt, nhnt, offset
    !
    IF ( nhm == 0 ) RETURN
    !
#if defined(__OPENMP_GPU)
    ! Lux: vkb is current on the device (init_us_2 keeps host and device equal);
    ! do the npw x nat x nh^2 sum there, return h_diag/s_diag to the host.
    IF ( npw > 0 ) THEN
       IF ( vkb_on_device( vkb ) ) THEN
          CALL usnldiag_k_omp ( )
          RETURN
       END IF
    END IF
#endif
    !$acc data present ( vkb, deeq, qq_at )
    ALLOCATE( pr1(nhm,nhm), pr2(nhm,nhm) )
    DO nt = 1, ntyp
       nhnt = nh(nt)
       DO na = 1, nat
          IF (ityp (na) == nt) THEN
             offset = ofsbeta(na)
             !$acc parallel loop collapse(2)
             DO ih = 1, nhnt
                DO jh = 1, nhnt
                   ! Note: in order to keep the code simple, here we deal
                   !       with the generale case of nondiagonal "deeq" only,
                   !       but for non-US and non-multiprojector case, the
                   !       diagonal ih = jh terms are the only nonzero terms
                   pr1(ih,jh) = deeq (ih, jh, na, current_spin)
                   pr2(ih,jh) = qq_at (ih, jh, na)
                ENDDO
             ENDDO
             !$acc parallel loop 
             DO ig = 1, npw
                !$acc loop seq collapse(2)
                DO ih = 1, nhnt
                   DO jh = 1, nhnt
                      ikb = offset + ih
                      jkb = offset + jh
                      ! The diagonal is real
                      ar = vkb (ig, ikb) *conjg( vkb (ig, jkb))
                      h_diag (ig,1) = h_diag (ig,1) + pr1(ih,jh) * ar
                      s_diag (ig,1) = s_diag (ig,1) + pr2(ih,jh) * ar
                   ENDDO
                ENDDO
             ENDDO
          ENDIF
       ENDDO
    ENDDO
    DEALLOCATE( pr2, pr1 )
    !$acc end data 
    !
  END SUBROUTINE usnldiag_k
  !
#if defined(__OPENMP_GPU)
  !-----------------------------------------------------------------------
  SUBROUTINE usnldiag_k_omp ( )
    !-----------------------------------------------------------------------
    !! Same sums as usnldiag_k, on the device.
    REAL(DP), ALLOCATABLE :: pr1(:,:,:), pr2(:,:,:)
    REAL(DP) :: ar, hs, ss
    INTEGER :: ig, ih, jh, na, nt, nhnt, offset
    !
    ALLOCATE( pr1(nhm,nhm,nat), pr2(nhm,nhm,nat) )
    DO na = 1, nat
       pr1(:,:,na) = deeq(1:nhm, 1:nhm, na, current_spin)
       pr2(:,:,na) = qq_at(1:nhm, 1:nhm, na)
    END DO
    !$omp target teams distribute parallel do private(hs, ss, ar, nt, na, nhnt, offset, ih, jh) &
    !$omp&   map(to: pr1, pr2, ityp, nh, ofsbeta) map(tofrom: h_diag(1:npw,1), s_diag(1:npw,1))
    DO ig = 1, npw
       hs = 0.0_DP
       ss = 0.0_DP
       DO nt = 1, ntyp
          nhnt = nh(nt)
          DO na = 1, nat
             IF ( ityp(na) == nt ) THEN
                offset = ofsbeta(na)
                DO ih = 1, nhnt
                   DO jh = 1, nhnt
                      ar = DBLE( vkb(ig, offset+ih) * CONJG( vkb(ig, offset+jh) ) )
                      hs = hs + pr1(ih,jh,na) * ar
                      ss = ss + pr2(ih,jh,na) * ar
                   END DO
                END DO
             END IF
          END DO
       END DO
       h_diag(ig,1) = h_diag(ig,1) + hs
       s_diag(ig,1) = s_diag(ig,1) + ss
    END DO
    DEALLOCATE( pr2, pr1 )
    !
  END SUBROUTINE usnldiag_k_omp
#endif
  !
END SUBROUTINE usnldiag
