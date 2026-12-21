!=======================================================================
! ca_streams : one random-number stream interface for the serial,
!              emulated and MPI versions of the 3D tissue-growth CA
!              (Paper 4, 2026).
!
! Generators
!   CAS_MLCG     the original MLCG, m = 2^31-1, a = 62089911; stream r of
!                P uses leaping (multiplier a^P), as in the Applied
!                Sciences paper. Kept as the reference; period 2^31-2.
!   CAS_MRG      MRG32k3a (L'Ecuyer 1999; L'Ecuyer et al. 2002). Stream
!                number n = replicate*nrank_max + rank, reached by
!                jump-ahead of n*2^127 draws in O(log n) matrix products.
!                Identical to RngStreams stream n (and to prng_streams).
!   CAS_PHILOX   Philox4x32-10 (Salmon et al. 2011; Random123). Key =
!                (replicate, rank); counter = (block index lo, hi, c2, c3)
!                with c2 = c3 = 0 for sequential streams. 2^64 blocks of
!                four 32-bit words per (replicate, rank).
!
! Sequential use (one stream per rank and replicate):
!   type(ca_stream) :: s
!   call cas_create(s, CAS_PHILOX, replicate=7, rank=myrank, nrank=P)
!   u = cas_u01(s)                       ! uniform in (0,1)
!
! Counter-based use (draws keyed by site and step, independent of P):
!   u = cas_u01_at(replicate, site, step, j)   ! j = 0..3: word of block
!
! Uniforms: MLCG x/m; MRG32k3a as RngStreams (resolution 2^-32);
! Philox (x + 0.5) * 2^-32, as Random123's u01_open (never 0 or 1).
! Standard Fortran 2008 plus ISO_C_BINDING; build with philox_c.c and
! the Random123 headers (header-only, BSD licence).
!=======================================================================
module ca_streams
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use, intrinsic :: iso_c_binding, only: c_int32_t
  implicit none
  private

  integer, parameter, public :: CAS_MLCG = 1, CAS_MRG = 2, CAS_PHILOX = 3

  integer(int64), parameter :: MLCG_M = 2147483647_int64, MLCG_A = 62089911_int64
  integer(int64), parameter :: M1 = 4294967087_int64, M2 = 4294944443_int64
  integer(int64), parameter :: A12 = 1403580_int64,  A13N = 810728_int64
  integer(int64), parameter :: A21 = 527612_int64,   A23N = 1370589_int64
  real(real64),   parameter :: NORM = 2.328306549295727688e-10_real64
  real(real64),   parameter :: TWO32I = 2.3283064365386963e-10_real64  ! 2^-32
  integer(int64), parameter :: TWO32 = 4294967296_int64
  integer(int64), parameter :: J1(3,3) = reshape([ &
       2427906178_int64, 3580155704_int64,  949770784_int64, &
        226153695_int64, 1230515664_int64, 3580155704_int64, &
       1988835001_int64,  986791581_int64, 1230515664_int64], [3,3], order=[2,1])
  integer(int64), parameter :: J2(3,3) = reshape([ &
       1464411153_int64,  277697599_int64, 1610723613_int64, &
         32183930_int64, 1464411153_int64, 1022607788_int64, &
       2824425944_int64,   32183930_int64, 2093834863_int64], [3,3], order=[2,1])

  type, public :: ca_stream
    integer        :: gen = 0
    integer(int64) :: draws = 0
    ! MLCG
    integer(int64) :: x = 0, mult = 0
    ! MRG32k3a
    integer(int64) :: g(6) = 0
    ! Philox
    integer(c_int32_t) :: key(2) = 0, ctr(4) = 0, buf(4) = 0
    integer        :: used = 4
  end type ca_stream

  interface
    subroutine c_philox(ctr, key, out) bind(C, name='ca_philox4x32_10')
      import :: c_int32_t
      integer(c_int32_t), intent(in)  :: ctr(4), key(2)
      integer(c_int32_t), intent(out) :: out(4)
    end subroutine c_philox
  end interface

  public :: cas_create, cas_u01, cas_u01_at, cas_name, cas_philox_block
  public :: cas_mrg_state, mrg_jump_n

contains

  pure function mulmod32(a, b, m) result(r)
    integer(int64), intent(in) :: a, b, m
    integer(int64) :: r, ahi, alo
    ahi = ishft(a, -16); alo = iand(a, 65535_int64)
    r = modulo(ahi*b, m)
    r = modulo(r*65536_int64 + alo*b, m)
  end function mulmod32

  pure function matmul_mod(A, B, m) result(C)
    integer(int64), intent(in) :: A(3,3), B(3,3), m
    integer(int64) :: C(3,3)
    integer :: i, j, k
    do i = 1, 3
      do j = 1, 3
        C(i,j) = 0
        do k = 1, 3
          C(i,j) = modulo(C(i,j) + mulmod32(A(i,k), B(k,j), m), m)
        end do
      end do
    end do
  end function matmul_mod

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

  pure function mlcg_powmod(a, e) result(r)
    integer(int64), intent(in) :: a, e
    integer(int64) :: r, b, k
    r = 1; b = modulo(a, MLCG_M); k = e
    do while (k > 0)
      if (iand(k, 1_int64) == 1) r = modulo(r*b, MLCG_M)
      b = modulo(b*b, MLCG_M); k = ishft(k, -1)
    end do
  end function mlcg_powmod

  ! state s advanced by n streams (n*2^127 draws): O(log n) products
  pure subroutine mrg_jump_n(s, n)
    integer(int64), intent(inout) :: s(6)
    integer(int64), intent(in) :: n
    integer(int64) :: P1(3,3), P2(3,3), k
    P1 = J1; P2 = J2; k = n
    do while (k > 0)
      if (iand(k, 1_int64) == 1) then
        s(1:3) = matvec_mod(P1, s(1:3), M1)
        s(4:6) = matvec_mod(P2, s(4:6), M2)
      end if
      P1 = matmul_mod(P1, P1, M1); P2 = matmul_mod(P2, P2, M2)
      k = ishft(k, -1)
    end do
  end subroutine mrg_jump_n

  !---------------------------------------------------------------------
  ! replicate >= 0, 0 <= rank < nrank; seed: MLCG y1 (default 1) or
  ! MRG package seed (default 12345 x 6). nrank_max (MRG) fixes the
  ! stream numbering so that runs with different P never share streams.
  subroutine cas_create(s, gen, replicate, rank, nrank, seed, nrank_max)
    type(ca_stream), intent(out) :: s
    integer, intent(in) :: gen, replicate, rank, nrank
    integer(int64), intent(in), optional :: seed
    integer, intent(in), optional :: nrank_max
    integer(int64) :: y1, nmax
    if (rank < 0 .or. rank >= nrank) stop 'cas_create: 0 <= rank < nrank'
    if (replicate < 0) stop 'cas_create: replicate >= 0'
    s%gen = gen; s%draws = 0
    select case (gen)
    case (CAS_MLCG)
      y1 = 1; if (present(seed)) y1 = seed
      ! replicate r starts 2^24 r draws further on (disjoint only while a
      ! run uses fewer than 2^24 draws: the period limit Paper 4 is about)
      y1 = modulo(mlcg_powmod(MLCG_A, modulo(int(replicate, int64)*16777216_int64, MLCG_M - 1)) * y1, MLCG_M)
      s%mult = mlcg_powmod(MLCG_A, int(nrank, int64))
      s%x = modulo(mlcg_powmod(MLCG_A, modulo(int(rank + 1 - nrank, int64), MLCG_M - 1)) * y1, MLCG_M)
    case (CAS_MRG)
      s%g = 12345_int64
      if (present(seed)) s%g = seed
      nmax = 1024; if (present(nrank_max)) nmax = nrank_max
      if (nrank > nmax) stop 'cas_create: nrank > nrank_max'
      call mrg_jump_n(s%g, int(replicate, int64) * nmax + rank)
    case (CAS_PHILOX)
      s%key = [int(replicate, c_int32_t), int(rank, c_int32_t)]
      s%ctr = 0; s%used = 4
    case default
      stop 'cas_create: unknown generator'
    end select
  end subroutine cas_create

  pure function u32_to_u01(w) result(u)
    integer(c_int32_t), intent(in) :: w
    real(real64) :: u
    integer(int64) :: x
    x = int(w, int64); if (x < 0) x = x + TWO32
    u = (real(x, real64) + 0.5_real64) * TWO32I
  end function u32_to_u01

  function cas_u01(s) result(u)
    type(ca_stream), intent(inout) :: s
    real(real64) :: u
    integer(int64) :: p1, p2
    s%draws = s%draws + 1
    select case (s%gen)
    case (CAS_MRG)
      p1 = modulo(A12*s%g(2) - A13N*s%g(1), M1)
      s%g(1) = s%g(2); s%g(2) = s%g(3); s%g(3) = p1
      p2 = modulo(A21*s%g(6) - A23N*s%g(4), M2)
      s%g(4) = s%g(5); s%g(5) = s%g(6); s%g(6) = p2
      if (p1 > p2) then
        u = real(p1 - p2, real64) * NORM
      else
        u = real(p1 - p2 + M1, real64) * NORM
      end if
    case (CAS_PHILOX)
      if (s%used == 4) then
        call c_philox(s%ctr, s%key, s%buf)
        s%ctr(1) = s%ctr(1) + 1_c_int32_t          ! wraps through 2^32 (bit pattern)
        if (s%ctr(1) == 0) s%ctr(2) = s%ctr(2) + 1_c_int32_t
        s%used = 0
      end if
      s%used = s%used + 1
      u = u32_to_u01(s%buf(s%used))
    case default
      s%x = modulo(s%mult * s%x, MLCG_M)
      u = real(s%x, real64) / real(MLCG_M, real64)
    end select
  end function cas_u01

  ! counter-based draw keyed by (replicate, site, step), word j = 0..3;
  ! the same on any number of ranks and in any update order
  function cas_u01_at(replicate, site, step, j) result(u)
    integer, intent(in) :: replicate, j
    integer(int64), intent(in) :: site, step
    real(real64) :: u
    integer(c_int32_t) :: ctr(4), key(2), out(4)
    ctr = [int(iand(site, 4294967295_int64), c_int32_t), int(ishft(site, -32), c_int32_t), &
           int(iand(step, 4294967295_int64), c_int32_t), int(ishft(step, -32), c_int32_t)]
    key = [int(replicate, c_int32_t), int(-1, c_int32_t)]   ! rank word -1: never used by sequential streams
    call c_philox(ctr, key, out)
    u = u32_to_u01(out(j + 1))
  end function cas_u01_at

  subroutine cas_philox_block(ctr, key, out)
    integer(c_int32_t), intent(in)  :: ctr(4), key(2)
    integer(c_int32_t), intent(out) :: out(4)
    call c_philox(ctr, key, out)
  end subroutine cas_philox_block

  function cas_mrg_state(s) result(g)
    type(ca_stream), intent(in) :: s
    integer(int64) :: g(6)
    g = s%g
  end function cas_mrg_state

  function cas_name(gen) result(name)
    integer, intent(in) :: gen
    character(len=12) :: name
    select case (gen)
    case (CAS_MLCG);   name = 'MLCG-leap'
    case (CAS_MRG);    name = 'MRG32k3a'
    case (CAS_PHILOX); name = 'Philox4x32'
    case default;      name = 'unknown'
    end select
  end function cas_name
end module ca_streams
