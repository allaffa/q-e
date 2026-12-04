!
! Lux (MI355X) port: GPU generalized Hermitian/symmetric eigensolver through
! rocSOLVER for the OpenMP-offload build (__OPENMP_GPU + __ROCBLAS, i.e. QE_ENABLE_ROCM).
!
! laxlib_cdiaghg / laxlib_rdiaghg keep their host interface (h, s, v host
! arrays, both h and s unchanged on output). Here the n x n blocks are packed,
! moved to the device, solved with rocsolver_zhegvd / rocsolver_dsygvd (all
! eigenpairs, divide and conquer), and the first m eigenvectors are copied
! back. Falls back to LAPACK (returns use=.FALSE.) for small n or when
! disabled.
!
! Environment:
!   QE_ROCSOLVER=0          disable (always LAPACK)
!   QE_ROCSOLVER_MIN_N=<n>  smallest matrix order solved on the GPU (default 256)
!
MODULE laxlib_rocsolver
! Empty in builds without OpenMP offload and rocBLAS (CMake still expects the .mod file).
#if defined(__OPENMP_GPU) && defined(__ROCBLAS)
  USE iso_c_binding
  IMPLICIT NONE
  PRIVATE
  include 'laxlib_kinds.fh'
  !
  PUBLIC :: lax_rocsolver_use, lax_rocsolver_zhegvd, lax_rocsolver_dsygvd
  !
  INTEGER(c_int), PARAMETER :: rocblas_fill_upper = 121
  INTEGER(c_int), PARAMETER :: rocblas_evect_original = 211
  INTEGER(c_int), PARAMETER :: rocblas_eform_ax = 221
  !
  TYPE(c_ptr), SAVE :: handle = c_null_ptr
  LOGICAL,     SAVE :: initialized = .FALSE.
  LOGICAL,     SAVE :: enabled = .TRUE.
  INTEGER,     SAVE :: min_n = 256
  !
  INTERFACE
     FUNCTION rocblas_create_handle_( h ) BIND(C, NAME="rocblas_create_handle")
       IMPORT :: c_ptr, c_int
       TYPE(c_ptr) :: h
       INTEGER(c_int) :: rocblas_create_handle_
     END FUNCTION
     FUNCTION hipDeviceSynchronize_( ) BIND(C, NAME="hipDeviceSynchronize")
       IMPORT :: c_int
       INTEGER(c_int) :: hipDeviceSynchronize_
     END FUNCTION
     FUNCTION rocsolver_zhegvd_( h, itype, evect, uplo, n, A, lda, B, ldb, D, E, info ) &
          BIND(C, NAME="rocsolver_zhegvd")
       IMPORT :: c_ptr, c_int
       TYPE(c_ptr),    VALUE :: h
       INTEGER(c_int), VALUE :: itype, evect, uplo, n, lda, ldb
       TYPE(c_ptr),    VALUE :: A, B, D, E, info
       INTEGER(c_int) :: rocsolver_zhegvd_
     END FUNCTION
     FUNCTION rocsolver_dsygvd_( h, itype, evect, uplo, n, A, lda, B, ldb, D, E, info ) &
          BIND(C, NAME="rocsolver_dsygvd")
       IMPORT :: c_ptr, c_int
       TYPE(c_ptr),    VALUE :: h
       INTEGER(c_int), VALUE :: itype, evect, uplo, n, lda, ldb
       TYPE(c_ptr),    VALUE :: A, B, D, E, info
       INTEGER(c_int) :: rocsolver_dsygvd_
     END FUNCTION
  END INTERFACE
  !
CONTAINS
  !
  SUBROUTINE init_( )
    CHARACTER(len=32) :: val
    INTEGER :: ln, st, ios
    IF ( initialized ) RETURN
    initialized = .TRUE.
    CALL get_environment_variable( 'QE_ROCSOLVER', val, ln, st )
    IF ( st == 0 .AND. ln > 0 ) THEN
       IF ( val(1:1) == '0' .OR. val(1:1) == 'n' .OR. val(1:1) == 'N' &
            .OR. val(1:1) == 'f' .OR. val(1:1) == 'F' ) enabled = .FALSE.
    END IF
    CALL get_environment_variable( 'QE_ROCSOLVER_MIN_N', val, ln, st )
    IF ( st == 0 .AND. ln > 0 ) THEN
       READ( val(1:ln), *, IOSTAT=ios ) min_n
       IF ( ios /= 0 ) min_n = 256
    END IF
    IF ( enabled ) THEN
       IF ( rocblas_create_handle_( handle ) /= 0 ) THEN
          enabled = .FALSE.
          WRITE(*,'(5X,"laxlib_rocsolver: rocblas_create_handle failed, using LAPACK")')
       END IF
    END IF
  END SUBROUTINE init_
  !
  LOGICAL FUNCTION lax_rocsolver_use( n )
    INTEGER, INTENT(IN) :: n
    CALL init_( )
    lax_rocsolver_use = enabled .AND. ( n >= min_n )
  END FUNCTION lax_rocsolver_use
  !
  !----------------------------------------------------------------------------
  SUBROUTINE lax_rocsolver_zhegvd( n, m, h, s, ldh, e, v, info )
    !! H v = e S v, Hermitian, upper triangle used. h, s unchanged.
    INTEGER,     INTENT(IN)  :: n, m, ldh
    COMPLEX(DP), INTENT(IN)  :: h(ldh,n), s(ldh,n)
    REAL(DP),    INTENT(OUT) :: e(n)
    COMPLEX(DP), INTENT(OUT) :: v(ldh,m)
    INTEGER,     INTENT(OUT) :: info
    !
    COMPLEX(DP), ALLOCATABLE, TARGET :: a(:,:), b(:,:)
    REAL(DP),    ALLOCATABLE, TARGET :: w(:), wk(:)
    INTEGER(c_int), ALLOCATABLE, TARGET :: dinfo(:)
    INTEGER(c_int) :: stat, nn
    INTEGER :: i, j
    !
    nn = INT( n, c_int )
    ALLOCATE( a(n,n), b(n,n), w(n), wk(n), dinfo(1) )
    DO j = 1, n
       DO i = 1, n
          a(i,j) = h(i,j)
          b(i,j) = s(i,j)
       END DO
    END DO
    dinfo(1) = 0
    !$omp target data map(tofrom:a) map(to:b) map(from:w) map(alloc:wk) map(tofrom:dinfo)
    !$omp target data use_device_addr(a, b, w, wk, dinfo)
    stat = rocsolver_zhegvd_( handle, rocblas_eform_ax, rocblas_evect_original, &
                              rocblas_fill_upper, nn, c_loc(a), nn, c_loc(b), nn, &
                              c_loc(w), c_loc(wk), c_loc(dinfo) )
    !$omp end target data
    IF ( hipDeviceSynchronize_( ) /= 0 .AND. stat == 0 ) stat = -1
    !$omp end target data
    !
    info = INT( dinfo(1) )
    IF ( stat /= 0 ) info = -1000 - INT( stat )
    IF ( info == 0 ) THEN
       e(1:n) = w(1:n)
       DO j = 1, m
          v(1:n,j) = a(1:n,j)
          IF ( ldh > n ) v(n+1:ldh,j) = ( 0.0_DP, 0.0_DP )
       END DO
    END IF
    DEALLOCATE( a, b, w, wk, dinfo )
  END SUBROUTINE lax_rocsolver_zhegvd
  !
  !----------------------------------------------------------------------------
  SUBROUTINE lax_rocsolver_dsygvd( n, m, h, s, ldh, e, v, info )
    !! H v = e S v, real symmetric, upper triangle used. h, s unchanged.
    INTEGER,  INTENT(IN)  :: n, m, ldh
    REAL(DP), INTENT(IN)  :: h(ldh,n), s(ldh,n)
    REAL(DP), INTENT(OUT) :: e(n)
    REAL(DP), INTENT(OUT) :: v(ldh,m)
    INTEGER,  INTENT(OUT) :: info
    !
    REAL(DP), ALLOCATABLE, TARGET :: a(:,:), b(:,:), w(:), wk(:)
    INTEGER(c_int), ALLOCATABLE, TARGET :: dinfo(:)
    INTEGER(c_int) :: stat, nn
    INTEGER :: i, j
    !
    nn = INT( n, c_int )
    ALLOCATE( a(n,n), b(n,n), w(n), wk(n), dinfo(1) )
    DO j = 1, n
       DO i = 1, n
          a(i,j) = h(i,j)
          b(i,j) = s(i,j)
       END DO
    END DO
    dinfo(1) = 0
    !$omp target data map(tofrom:a) map(to:b) map(from:w) map(alloc:wk) map(tofrom:dinfo)
    !$omp target data use_device_addr(a, b, w, wk, dinfo)
    stat = rocsolver_dsygvd_( handle, rocblas_eform_ax, rocblas_evect_original, &
                              rocblas_fill_upper, nn, c_loc(a), nn, c_loc(b), nn, &
                              c_loc(w), c_loc(wk), c_loc(dinfo) )
    !$omp end target data
    IF ( hipDeviceSynchronize_( ) /= 0 .AND. stat == 0 ) stat = -1
    !$omp end target data
    !
    info = INT( dinfo(1) )
    IF ( stat /= 0 ) info = -1000 - INT( stat )
    IF ( info == 0 ) THEN
       e(1:n) = w(1:n)
       DO j = 1, m
          v(1:n,j) = a(1:n,j)
          IF ( ldh > n ) v(n+1:ldh,j) = 0.0_DP
       END DO
    END IF
    DEALLOCATE( a, b, w, wk, dinfo )
  END SUBROUTINE lax_rocsolver_dsygvd
  !
#endif
END MODULE laxlib_rocsolver
