!
! Copyright (C) 2001-2024 Quantum ESPRESO Foundation
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
#define TEST_NEW_PRECONDITIONING
!
!-----------------------------------------------------------------------
subroutine g_psi (lda, n, m, npol, psi, e)
  !---------------------------------------------------------------------
  USE kinds
  USE g_psi_mod, ONLY : h_diag, s_diag
#if defined(__OPENMP_GPU)
  USE omp_lib,       ONLY : omp_target_is_present, omp_get_default_device
  USE iso_c_binding, ONLY : c_loc
#endif
  !
  IMPLICIT NONE
  !
  INTEGER, intent(in) :: lda
  !! leading dimension of psi
  INTEGER,intent(in) :: n
  !! real dimension of psi
  INTEGER,intent(in) :: m
  !! number of bands
  INTEGER, intent(in) :: npol
  !! number of polarizations
  COMPLEX(DP), intent(inout), TARGET :: psi(lda, npol, m)
  !! wavefunctions (psi)
  REAL(DP), intent(in) :: e(m)
  !! Kohn-Sham eigenvalues
  !
  !    Local variables
  !
  real(DP), parameter :: eps = 1.0d-4
  !! a small number
  real(DP) :: scala = 1.0_dp
  !! scaling factor
  real(DP) :: x, denm
  !! various factors
  integer :: k, i, ipol
  ! do loop counters
  !
  call start_clock_gpu ('g_psi')
  !
#if defined(__OPENMP_GPU)
  ! Lux: when psi is already on the device (Davidson), precondition it there
  ! instead of on the host; otherwise fall through to the host loop below.
  IF ( omp_target_is_present( c_loc(psi), omp_get_default_device() ) /= 0 ) THEN
     !$omp target teams distribute parallel do collapse(3) private(x, denm) &
     !$omp&   map(to:h_diag, s_diag)  ! whole arrays: (1:n,1:npol) is not contiguous when npol=2
     do ipol=1,npol
        do k = 1, m
           do i = 1, n
              x = (h_diag(i,ipol) - e(k)*s_diag(i,ipol))*scala
              denm = 0.5_dp*(1.d0+x+sqrt(1.d0+(x-1)*(x-1.d0)))/scala
              psi (i, ipol, k) = psi (i, ipol, k) * (1.0_dp / denm)  ! real recip.: no __divdc3 on device
           enddo
        enddo
     enddo
     call stop_clock ('g_psi')
     RETURN
  END IF
#endif
  !$acc parallel loop collapse(3) present(h_diag, s_diag, psi, e)
  do ipol=1,npol
     do k = 1, m
        do i = 1, n
#ifdef TEST_NEW_PRECONDITIONING
           x = (h_diag(i,ipol) - e(k)*s_diag(i,ipol))*scala
           denm = 0.5_dp*(1.d0+x+sqrt(1.d0+(x-1)*(x-1.d0)))/scala
#else
           !
           ! denm = g2+v(g=0)-e(k)*s  with  |denm| >= eps
           !
           denm = h_diag (i,ipol) - e (k) * s_diag (i,ipol)
           if (abs (denm) < eps) denm = sign (eps, denm)
#endif
           psi (i, ipol, k) = psi (i, ipol, k) / denm
        enddo
     enddo
  enddo
  call stop_clock ('g_psi')
  !
end subroutine g_psi
