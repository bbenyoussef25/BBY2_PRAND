!=======================================================================
! prng_streams : per-processor random-number streams for serial
!                emulation of the parallel 3D tissue-growth CA
!
!   Schemes (select with prng_init):
!     PRNG_SERIAL  one MLCG stream (m = 2^31-1, a = 62089911), Listing 1
!     PRNG_LEAP    leaping / leapfrog: processor i uses multiplier
!                  A = a^P mod m (Eqs. 3-5 of the Applied Sciences draft)
!     PRNG_BLOCK   block splitting: processor i uses multiplier a on the
!                  block of L consecutive draws starting at (i-1)*L
!     PRNG_MRG     MRG32k3a (L'Ecuyer 1999), processor i uses RngStreams
!                  stream i (streams are 2^127 draws apart)
!
!   Conventions (identical to Listing 1 of the paper):
!     * the MLCG state is advanced first, then u = x/m is returned, so the
!       serial stream with seed y1 returns y2/m, y3/m, ...
!     * LEAP:  interleaving processors 1..P draw by draw reproduces the
!              serial stream exactly (processor i returns y_{i+1},
!              y_{P+i+1}, ...).
!     * BLOCK: concatenating the blocks 1..P reproduces the serial stream
!              (processor i returns y_{(i-1)L+2}, ...).
!     * MRG:   stream 1 starts from the package seed (default 12345 x 6),
!              exactly as RngStreams' first created stream.
!
!   Usage:
!     use prng_streams
!     call prng_init(PRNG_LEAP, nproc=16, seed=123_int64)
!     call prng_init(PRNG_BLOCK, nproc=16, seed=123_int64, block_len=L)
!     call prng_init(PRNG_MRG, nproc=16, stream_offset=16*(rep-1))
!     u = prng_u01(ip)            ! next uniform in (0,1) for processor ip
!     ok = prng_blocks_ok()       ! BLOCK: no processor exceeded its block
!     n = prng_ndraws(ip)         ! number of draws made by processor ip
!
!   Standard Fortran 2008; compile e.g.  gfortran -O2 -c prng_streams.f90
!=======================================================================
module prng_streams
  use, intrinsic :: iso_fortran_env, only: int64, real64
  implicit none
  private

  integer, parameter, public :: PRNG_SERIAL = 0, PRNG_LEAP = 1, &
                                PRNG_BLOCK = 2, PRNG_MRG = 3

  ! ---- MLCG parameters (Listing 1) ----
  integer(int64), parameter, public :: MLCG_M = 2147483647_int64
  integer(int64), parameter, public :: MLCG_A = 62089911_int64

  ! ---- MRG32k3a parameters (L'Ecuyer 1999) ----
  integer(int64), parameter :: M1 = 4294967087_int64, M2 = 4294944443_int64
  integer(int64), parameter :: A12 = 1403580_int64,  A13N = 810728_int64
  integer(int64), parameter :: A21 = 527612_int64,   A23N = 1370589_int64
  real(real64),   parameter :: NORM = 2.328306549295727688e-10_real64  ! 1/(M1+1)
  ! Jump-ahead matrices A1^(2^127) mod M1 and A2^(2^127) mod M2 (RngStreams)
  integer(int64), parameter :: J1(3,3) = reshape([ &
       2427906178_int64, 3580155704_int64,  949770784_int64, &
        226153695_int64, 1230515664_int64, 3580155704_int64, &
       1988835001_int64,  986791581_int64, 1230515664_int64], [3,3], order=[2,1])
  integer(int64), parameter :: J2(3,3) = reshape([ &
       1464411153_int64,  277697599_int64, 1610723613_int64, &
         32183930_int64, 1464411153_int64, 1022607788_int64, &
       2824425944_int64,   32183930_int64, 2093834863_int64], [3,3], order=[2,1])

  ! ---- module state ----
  integer :: scheme_ = -1, nproc_ = 0
  integer(int64) :: mult_ = 0, blocklen_ = 0
  integer(int64), allocatable :: x_(:)        ! MLCG state per processor
  integer(int64), allocatable :: g_(:,:)      ! MRG32k3a state (6, nproc)
  integer(int64), allocatable :: count_(:)    ! draws per processor

  public :: prng_init, prng_u01, prng_ndraws, prng_blocks_ok, prng_free
  public :: prng_save, prng_load   ! 2026 v1.1: checkpoint / restart
  public :: mlcg_powmod, prng_scheme_name

contains

  !---------------------------------------------------------------------
  ! a^e mod MLCG_M by binary exponentiation (products < 2^62: no overflow)
  pure function mlcg_powmod(a, e) result(r)
    integer(int64), intent(in) :: a, e
    integer(int64) :: r, b, k
    r = 1_int64; b = modulo(a, MLCG_M); k = e
    do while (k > 0)
      if (iand(k, 1_int64) == 1_int64) r = modulo(r*b, MLCG_M)
      b = modulo(b*b, MLCG_M)
      k = ishft(k, -1)
    end do
  end function mlcg_powmod

  !---------------------------------------------------------------------
  ! (a*b) mod m for 0 <= a,b < m < 2^32 without 64-bit overflow
  pure function mulmod32(a, b, m) result(r)
    integer(int64), intent(in) :: a, b, m
    integer(int64) :: r, ahi, alo
    ahi = ishft(a, -16); alo = iand(a, 65535_int64)
    r = modulo(ahi*b, m)                 ! < 2^48
    r = modulo(r*65536_int64 + alo*b, m) ! < 2^49
  end function mulmod32

  pure function matvec_mod(A, v, m) result(w)
    integer(int64), intent(in) :: A(3,3), v(3), m
    integer(int64) :: w(3)
    integer :: i, k
    do i = 1, 3
      w(i) = 0
      do k = 1, 3
        w(i) = modulo(w(i) + mulmod32(A(i,k), v(k), m), m)
      end do
    end do
  end function matvec_mod

  !---------------------------------------------------------------------
  subroutine prng_init(scheme, nproc, seed, block_len, stream_offset, mrg_seed)
    integer, intent(in) :: scheme, nproc
    integer(int64), intent(in), optional :: seed          ! MLCG y1 in [1, m-1]
    integer(int64), intent(in), optional :: block_len     ! BLOCK: L
    integer,        intent(in), optional :: stream_offset ! MRG: skip streams
    integer(int64), intent(in), optional :: mrg_seed(6)   ! MRG package seed
    integer(int64) :: y1, s(6), e
    integer :: i, k, off

    call prng_free()
    if (nproc < 1) stop 'prng_init: nproc must be >= 1'
    scheme_ = scheme; nproc_ = nproc
    allocate(count_(nproc)); count_ = 0

    select case (scheme)
    case (PRNG_SERIAL, PRNG_LEAP, PRNG_BLOCK)
      if (.not. present(seed)) stop 'prng_init: seed required for MLCG schemes'
      y1 = seed
      if (y1 < 1 .or. y1 >= MLCG_M) stop 'prng_init: seed must be in [1, m-1]'
      allocate(x_(nproc))
      if (scheme == PRNG_SERIAL) then
        if (nproc /= 1) stop 'prng_init: PRNG_SERIAL requires nproc = 1'
        mult_ = MLCG_A; x_(1) = y1
      else if (scheme == PRNG_LEAP) then
        mult_ = mlcg_powmod(MLCG_A, int(nproc, int64))
        do i = 1, nproc
          ! state s_i with A*s_i = a^i*y1, i.e. s_i = a^(i-P) y1  (mod m)
          e = modulo(int(i - nproc, int64), MLCG_M - 1_int64)
          x_(i) = modulo(mlcg_powmod(MLCG_A, e) * y1, MLCG_M)
        end do
      else
        if (.not. present(block_len)) stop 'prng_init: block_len required for PRNG_BLOCK'
        if (block_len < 1) stop 'prng_init: block_len must be >= 1'
        if (block_len * int(nproc, int64) > MLCG_M - 1_int64) &
             stop 'prng_init: P*L exceeds the MLCG period'
        blocklen_ = block_len; mult_ = MLCG_A
        do i = 1, nproc
          e = int(i - 1, int64) * block_len
          x_(i) = modulo(mlcg_powmod(MLCG_A, e) * y1, MLCG_M)
        end do
      end if

    case (PRNG_MRG)
      s = 12345_int64
      if (present(mrg_seed)) s = mrg_seed
      off = 0
      if (present(stream_offset)) off = stream_offset
      allocate(g_(6, nproc))
      do k = 1, off
        call mrg_jump(s)
      end do
      do i = 1, nproc
        g_(:, i) = s
        call mrg_jump(s)
      end do

    case default
      stop 'prng_init: unknown scheme'
    end select
  end subroutine prng_init

  subroutine mrg_jump(s)
    integer(int64), intent(inout) :: s(6)
    s(1:3) = matvec_mod(J1, s(1:3), M1)
    s(4:6) = matvec_mod(J2, s(4:6), M2)
  end subroutine mrg_jump

  !---------------------------------------------------------------------
  ! next uniform in (0,1) from the stream of (virtual) processor ip
  function prng_u01(ip) result(u)
    integer, intent(in) :: ip
    real(real64) :: u
    integer(int64) :: p1, p2
    count_(ip) = count_(ip) + 1
    if (scheme_ == PRNG_MRG) then
      p1 = modulo(A12*g_(2,ip) - A13N*g_(1,ip), M1)
      g_(1,ip) = g_(2,ip); g_(2,ip) = g_(3,ip); g_(3,ip) = p1
      p2 = modulo(A21*g_(6,ip) - A23N*g_(4,ip), M2)
      g_(4,ip) = g_(5,ip); g_(5,ip) = g_(6,ip); g_(6,ip) = p2
      if (p1 > p2) then
        u = real(p1 - p2, real64) * NORM
      else
        u = real(p1 - p2 + M1, real64) * NORM
      end if
    else
      x_(ip) = modulo(mult_ * x_(ip), MLCG_M)
      u = real(x_(ip), real64) / real(MLCG_M, real64)
    end if
  end function prng_u01

  !---------------------------------------------------------------------
  integer(int64) function prng_ndraws(ip)
    integer, intent(in) :: ip
    prng_ndraws = count_(ip)
  end function prng_ndraws

  ! BLOCK scheme: .true. if no processor used more than its block of L draws
  logical function prng_blocks_ok()
    prng_blocks_ok = .true.
    if (scheme_ == PRNG_BLOCK) prng_blocks_ok = all(count_ <= blocklen_)
  end function prng_blocks_ok

  function prng_scheme_name() result(name)
    character(len=16) :: name
    select case (scheme_)
    case (PRNG_SERIAL); name = 'serial'
    case (PRNG_LEAP);   name = 'leaping'
    case (PRNG_BLOCK);  name = 'block-splitting'
    case (PRNG_MRG);    name = 'MRG32k3a'
    case default;       name = 'uninitialized'
    end select
  end function prng_scheme_name

  subroutine prng_free()
    if (allocated(x_)) deallocate(x_)
    if (allocated(g_)) deallocate(g_)
    if (allocated(count_)) deallocate(count_)
    scheme_ = -1; nproc_ = 0; mult_ = 0; blocklen_ = 0
  end subroutine prng_free

  !---------------------------------------------------------------------
  ! 2026 v1.1: write / read the complete generator state on an open
  ! unformatted stream unit (checkpoint and restart of a run)
  subroutine prng_save(u)
    integer, intent(in) :: u
    write(u) scheme_, nproc_, mult_, blocklen_
    write(u) allocated(x_), allocated(g_), allocated(count_)
    if (allocated(x_)) write(u) x_
    if (allocated(g_)) write(u) g_
    if (allocated(count_)) write(u) count_
  end subroutine prng_save

  subroutine prng_load(u)
    integer, intent(in) :: u
    logical :: ax, ag, ac
    call prng_free()
    read(u) scheme_, nproc_, mult_, blocklen_
    read(u) ax, ag, ac
    if (ax) then
      allocate(x_(nproc_)); read(u) x_
    end if
    if (ag) then
      allocate(g_(6, nproc_)); read(u) g_
    end if
    if (ac) then
      allocate(count_(nproc_)); read(u) count_
    end if
  end subroutine prng_load

end module prng_streams
