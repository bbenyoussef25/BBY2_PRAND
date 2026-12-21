!=======================================================================
! Random-number layer of the Paper 1 code (2026).
!   CA_RNG=mlcg (default): the original MLCG, m = 2^31-1, a = 62089911,
!                          seed y1 = CA_SEED (identical to the old randmlc)
!   CA_RNG=mrg           : MRG32k3a, RngStreams stream number CA_STREAM
!                          (streams 2^127 draws apart; one stream per run)
!   CA_RNG=philox        : Philox4x32-10 (Random123), key (CA_STREAM, 0)
!                          (Paper 4 stream layer, ca_streams)
! randmlc keeps its old interface so that the CA routines are unchanged.
!=======================================================================
module rng_p1_state
  use, intrinsic :: iso_fortran_env, only: int64
  use ca_streams, only: ca_stream
  implicit none
  type(ca_stream) :: phx
  integer :: rng_mode = 0          ! 0 = MLCG, 1 = MRG32k3a, 2 = Philox
  integer(int64) :: mlcg_x = 0
  logical :: started = .false.
end module rng_p1_state

subroutine rng_setup(mode, seed, stream)
  use, intrinsic :: iso_fortran_env, only: int64
  use rng_p1_state
  use prng_streams
  use ca_streams
  implicit none
  integer, intent(in) :: mode, stream
  integer(int64), intent(in) :: seed
  rng_mode = mode
  if (mode == 2) then
    call cas_create(phx, CAS_PHILOX, replicate=stream, rank=0, nrank=1)
  else if (mode == 1) then
    call prng_init(PRNG_MRG, nproc=1, stream_offset=stream)
  else
    if (seed < 1 .or. seed >= MLCG_M) stop 'rng_setup: seed must be in [1, m-1]'
    mlcg_x = seed
  end if
  started = .true.
end subroutine rng_setup

real(8) function randmlc(iseed)
  use, intrinsic :: iso_fortran_env, only: int64
  use rng_p1_state
  use prng_streams
  use ca_streams
  implicit none
  integer(int64) :: iseed
  integer(int64) :: icrng
  common /list9/ icrng
  if (.not. started) call rng_setup(0, iseed, 0)
  if (rng_mode == 2) then
    randmlc = cas_u01(phx)
  else if (rng_mode == 1) then
    randmlc = prng_u01(1)
  else
    mlcg_x = modulo(MLCG_A * mlcg_x, MLCG_M)
    randmlc = dble(mlcg_x) / dble(MLCG_M)
  end if
  icrng = icrng + 1
end function randmlc

! 2026 v1.1: checkpoint / restart of the random-number layer
subroutine rng_save(u)
  use rng_p1_state
  use prng_streams
  implicit none
  integer, intent(in) :: u
  write(u) rng_mode, mlcg_x, started
  call prng_save(u)
end subroutine rng_save

subroutine rng_load(u)
  use rng_p1_state
  use prng_streams
  implicit none
  integer, intent(in) :: u
  read(u) rng_mode, mlcg_x, started
  call prng_load(u)
end subroutine rng_load
