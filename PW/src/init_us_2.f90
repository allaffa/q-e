!
! Copyright (C) 2001-2021 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
MODULE uspp_init
  !
  PRIVATE
  PUBLIC :: init_us_2, gen_us_dj, gen_us_dy
#if defined(__OPENMP_GPU)
  PUBLIC :: vkb_on_device
#endif
  !
CONTAINS
  !
  !----------------------------------------------------------------------
  SUBROUTINE init_us_2( npw_, igk_, q_, vkb_, run_on_gpu_ )
    !----------------------------------------------------------------------
    !! Wrapper to call init_us_2_base.  
    !! Calculates beta functions (Kleinman-Bylander projectors), with
    !! structure factor, for all atoms, in reciprocal space.
    !
    USE kinds,        ONLY : DP
    USE ions_base,    ONLY : nat, ityp, tau
    USE cell_base,    ONLY : tpiba, omega
    USE gvect,        ONLY : eigts1, eigts2, eigts3, mill, g
    USE wvfct,        ONLY : npwx
    USE uspp,         ONLY : nkb
    USE fft_base ,    ONLY : dfftp
    !
    IMPLICIT NONE
    !
    INTEGER, INTENT(IN) :: npw_
    !! number of PWs 
    INTEGER, INTENT(IN) :: igk_(npw_)
    !! indices of G in the list of q+G vectors
    REAL(DP), INTENT(IN) :: q_(3)
    !! q vector (2pi/a units)
    COMPLEX(DP), INTENT(OUT) :: vkb_(npwx,nkb)
    !! beta functions (npw_ <= npwx)
    LOGICAL, OPTIONAL, INTENT(IN) :: run_on_gpu_
    !! if false (default), copy output vkb back to CPU using OpenACC:
    !! allows to use this accelerated routine in non-accelerated code
    !
    LOGICAL :: run_on_gpu
    !
    run_on_gpu = .FALSE.
    IF (PRESENT(run_on_gpu_)) run_on_gpu = run_on_gpu_
    !
    CALL start_clock( 'init_us_2' )
    !
#if defined(__OPENMP_GPU)
    ! Lux: if vkb_ is mapped on the device, build it there and copy it back,
    ! so the host copy (authoritative in the OpenMP build) stays valid.
    IF ( nkb > 0 .AND. npw_ > 0 ) THEN
     IF ( vkb_on_device( vkb_ ) ) THEN
       CALL init_us_2_omp( npw_, igk_, q_, vkb_ )
       CALL stop_clock( 'init_us_2' )
       RETURN
     END IF
    END IF
#endif
    !$acc data present_or_copyin ( igk_(1:npw_) ) &
    !$acc      present ( mill(:,:),g(:,:),eigts1(:,:),eigts2(:,:), eigts3(:,:) ) &
    !$acc      present_or_copyout( vkb_(1:npwx,1:nkb) )
    CALL init_us_2_acc( npw_, npwx, igk_, q_, nat, tau, ityp, tpiba, omega, &
                        dfftp%nr1, dfftp%nr2, dfftp%nr3, eigts1, eigts2,    &
                        eigts3, mill, g, vkb_ )
    IF (.not.run_on_gpu) THEN
       CONTINUE
       !$acc update self(vkb_)
    ENDIF
    !$acc end data
#if defined(__OPENMP_GPU)
    !$omp target update to(vkb_)
#endif
    !
    CALL stop_clock( 'init_us_2' )
    !
    !
  END SUBROUTINE init_us_2
  !
#if defined(__OPENMP_GPU)
  !----------------------------------------------------------------------
  LOGICAL FUNCTION vkb_on_device( vkb_ )
    !----------------------------------------------------------------------
    USE kinds,         ONLY : DP
    USE omp_lib,       ONLY : omp_target_is_present, omp_get_default_device
    USE iso_c_binding, ONLY : c_loc
    IMPLICIT NONE
    COMPLEX(DP), INTENT(IN), TARGET :: vkb_(:,:)
    vkb_on_device = ( omp_target_is_present( c_loc(vkb_), omp_get_default_device() ) /= 0 )
  END FUNCTION vkb_on_device
  !
  !----------------------------------------------------------------------
  SUBROUTINE init_us_2_omp( npw_, igk_, q_, vkb_ )
    !----------------------------------------------------------------------
    !! Same result as init_us_2_acc. Y_lm(q+G) and the interpolated beta(|q+G|)
    !! are computed on the host (cheap, once per type); the projectors with
    !! structure factors for all atoms (the expensive part) on the device.
    !! vkb_ must be mapped on the device; on return host and device agree.
    !
    USE kinds,        ONLY : DP
    USE constants,    ONLY : tpi
    USE ions_base,    ONLY : nat, ityp, tau
    USE cell_base,    ONLY : tpiba
    USE gvect,        ONLY : eigts1, eigts2, eigts3, mill, g
    USE wvfct,        ONLY : npwx
    USE uspp,         ONLY : nkb, nhtol, nhtolm, indv
    USE uspp_param,   ONLY : lmaxkb, nbetam, nhm, nh, nsp
    USE beta_mod,     ONLY : interp_beta
    !
    IMPLICIT NONE
    !
    INTEGER, INTENT(IN) :: npw_
    INTEGER, INTENT(IN) :: igk_(npw_)
    REAL(DP), INTENT(IN) :: q_(3)
    COMPLEX(DP), INTENT(INOUT) :: vkb_(npwx,nkb)
    !
    INTEGER :: ig, na, nt, ih, jkb, lmx, l
    REAL(DP) :: arg
    INTEGER,     ALLOCATABLE :: mk(:,:), ofs(:)
    REAL(DP),    ALLOCATABLE :: gk(:,:), qg(:), ylm(:,:), vq(:,:), vqa(:,:,:)
    COMPLEX(DP), ALLOCATABLE :: phase(:)
    COMPLEX(DP) :: prefl(0:3)
    !
    IF ( lmaxkb < 0 ) RETURN
    lmx = (lmaxkb+1)**2
    ALLOCATE( gk(3,npw_), qg(npw_), ylm(npw_,lmx), vq(npw_,nbetam), &
              vqa(npw_,nbetam,nsp), mk(3,npw_), ofs(nat), phase(nat) )
    !
    DO ig = 1, npw_
       gk(:,ig) = q_(:) + g(:,igk_(ig))
       qg(ig)   = SUM( gk(:,ig)**2 )
       mk(:,ig) = mill(:,igk_(ig))
    END DO
    CALL ylmr2( lmx, npw_, gk, qg, ylm )
    qg(:) = SQRT( qg(:) ) * tpiba
    DO nt = 1, nsp
       CALL interp_beta( nt, npw_, qg, vq )
       vqa(:,:,nt) = vq(:,:)
    END DO
    !
    ! same projector ordering as init_us_2_acc: all atoms of type 1, then type 2...
    jkb = 0
    DO nt = 1, nsp
       DO na = 1, nat
          IF ( ityp(na) == nt ) THEN
             ofs(na) = jkb
             jkb = jkb + nh(nt)
          END IF
       END DO
    END DO
    DO na = 1, nat
       arg = SUM( q_(:) * tau(:,na) ) * tpi
       phase(na) = CMPLX( COS(arg), -SIN(arg), KIND=DP )
    END DO
    prefl = [ (1.0_DP,0.0_DP), (0.0_DP,-1.0_DP), (-1.0_DP,0.0_DP), (0.0_DP,1.0_DP) ] ! (-i)^l
    !
    !$omp target data map(to:ylm, vqa, mk, ofs, phase, prefl, ityp, nh, nhtol, nhtolm, indv, &
    !$omp&                   eigts1, eigts2, eigts3)
    !$omp target teams distribute parallel do collapse(3) private(nt, l)
    DO na = 1, nat
       DO ih = 1, nhm
          DO ig = 1, npw_
             nt = ityp(na)
             IF ( ih <= nh(nt) ) THEN
                l = MOD( nhtol(ih,nt), 4 )
                vkb_(ig, ofs(na)+ih) = ylm(ig, nhtolm(ih,nt)) * vqa(ig, indv(ih,nt), nt) * &
                     eigts1(mk(1,ig),na) * eigts2(mk(2,ig),na) * eigts3(mk(3,ig),na) * &
                     phase(na) * prefl(l)
             END IF
          END DO
       END DO
    END DO
    IF ( npw_ < npwx ) THEN
       !$omp target teams distribute parallel do collapse(2)
       DO jkb = 1, nkb
          DO ig = npw_+1, npwx
             vkb_(ig,jkb) = (0.0_DP, 0.0_DP)
          END DO
       END DO
    END IF
    !$omp end target data
    !$omp target update from(vkb_)
    !
    DEALLOCATE( gk, qg, ylm, vq, vqa, mk, ofs, phase )
    !
  END SUBROUTINE init_us_2_omp
#endif
  !
  !----------------------------------------------------------------------
  SUBROUTINE gen_us_dj( ik, dvkb )
    !----------------------------------------------------------------------
    !! Wrapper to call gen_us_dj: same as init_us_2, but with the derivative
    !! of the Bessel functions dj_l/dq instead of j_l(qr) in the integral
    !
    USE kinds,        ONLY : DP
    USE ions_base,    ONLY : nat, ntyp=>nsp, ityp, tau
    USE cell_base,    ONLY : tpiba, omega
    USE gvect,        ONLY : eigts1, eigts2, eigts3, mill, g
    USE wvfct,        ONLY : npwx
    USE uspp,         ONLY : nkb
    USE fft_base,     ONLY : dfftp
    USE klist,        ONLY : xk, ngk, igk_k
    !
    IMPLICIT NONE
    !
    INTEGER, INTENT(IN) :: ik
    !! k-point index
    COMPLEX(DP), INTENT(OUT) :: dvkb(npwx,nkb)
    !! beta functions computed with dj_l/dq
    !
    ! CALL start_clock( 'gen_us_dj' )
    !
    !$acc data present_or_copyout( dvkb )
    CALL gen_us_dj_base( ngk(ik), npwx, igk_k(1,ik), xk(1,ik), nat, tau, &
                         ityp, ntyp, tpiba, omega, dfftp%nr1, dfftp%nr2, &
                         dfftp%nr3, eigts1, eigts2, eigts3, mill, g, dvkb )
    !$acc end data
    !
    ! CALL stop_clock( 'gen_us_dj' )
    !
  END SUBROUTINE gen_us_dj
  !
  !----------------------------------------------------------------------
  SUBROUTINE gen_us_dy( ik, u, dvkb )
    !----------------------------------------------------------------------
    !! wrapper to call gen_us_dj: same as init_us_2, but with the derivative
    !! of the spherical harmonics dY_lm/dq instead of Y_lm(q) in the integral
    !
    USE kinds,        ONLY : DP
    USE ions_base,    ONLY : nat, ntyp=>nsp, ityp, tau
    USE cell_base,    ONLY : tpiba, omega
    USE gvect,        ONLY : eigts1, eigts2, eigts3, mill, g
    USE wvfct,        ONLY : npwx
    USE uspp,         ONLY : nkb
    USE fft_base ,    ONLY : dfftp
    USE klist,        ONLY : xk, ngk, igk_k
    !
    IMPLICIT NONE
    !
    INTEGER, INTENT(IN) :: ik
    !! k-point index
    REAL(dp), INTENT(IN) :: u(3)
    !! k-point index
    COMPLEX(DP), INTENT(OUT) :: dvkb(npwx,nkb)
    !! beta functions computed with dY_lm/dq
    !
    ! CALL start_clock( 'gen_us_dy' )
    !
    !$acc data present_or_copyout( dvkb )
    CALL gen_us_dy_base( ngk(ik), npwx, igk_k(1,ik), xk(1,ik), nat, tau, &
                         ityp, ntyp, tpiba, omega, dfftp%nr1, dfftp%nr2, &
                         dfftp%nr3, eigts1, eigts2, eigts3, mill, g, u, dvkb )
    !$acc end data
    !
    ! CALL stop_clock( 'gen_us_d' )
    !
  END SUBROUTINE gen_us_dy
  !
END MODULE
