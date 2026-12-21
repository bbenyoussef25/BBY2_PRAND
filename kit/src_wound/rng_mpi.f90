!=======================================================================
! rng_mpi.f90 : random numbers of the MPI wound code (Paper 4, 2026).
! One stream per rank, chosen by environment variables, so that P = 1
! reproduces the serial Paper 1 code (p1-sweep-v1.3) draw for draw:
!   CA_RNG=mlcg   (default) MLCG m = 2^31-1, a = 62089911, seed CA_SEED;
!                 rank r of P leaps (multiplier a^P, start a^(r+1) y1)
!   CA_RNG=mrg    MRG32k3a, rank r uses RngStreams stream CA_STREAM*P + r
!   CA_RNG=philox Philox4x32-10, rank r uses key (CA_STREAM, r)
! randmlc keeps the interface of the CA routines.
!=======================================================================
module rng_mpi_state
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use ca_streams, only: ca_stream
  implicit none
  integer :: rmode = 0                 ! 0 MLCG, 1 MRG32k3a, 2 Philox
  integer :: rstream = 0, rrank = 0, rnranks = 1
  integer(int64) :: ndraw = 0
  type(ca_stream) :: cs
  character(len=8) :: rname = 'mlcg'
end module rng_mpi_state

subroutine rng_mpi_setup(mode, seed, stream, rank, nranks)
  use, intrinsic :: iso_fortran_env, only: int64
  use rng_mpi_state
  use prng_streams, only: prng_init, PRNG_MRG
  use ca_streams, only: cas_create, CAS_MLCG, CAS_PHILOX
  implicit none
  integer, intent(in) :: mode, stream, rank, nranks
  integer(int64), intent(in) :: seed
  rmode = mode; rstream = stream; rrank = rank; rnranks = nranks; ndraw = 0
  select case (mode)
  case (1)
    call prng_init(PRNG_MRG, nproc=1, stream_offset=stream*nranks + rank); rname = 'mrg'
  case (2)
    call cas_create(cs, CAS_PHILOX, replicate=stream, rank=rank, nrank=nranks); rname = 'philox'
  case default
    if (seed < 1 .or. seed > 2147483646_int64) stop 'CA_SEED must be in [1, 2^31-2]'
    call cas_create(cs, CAS_MLCG, replicate=0, rank=rank, nrank=nranks, seed=seed); rname = 'mlcg'
  end select
end subroutine rng_mpi_setup

real(8) function randmlc(iseed)
  use, intrinsic :: iso_fortran_env, only: int64
  use rng_mpi_state
  use prng_streams, only: prng_u01
  use ca_streams, only: cas_u01
  implicit none
  integer(int64) :: iseed
  integer(int64) :: icrng
  common /list9/ icrng
  if (rmode == 1) then
    randmlc = prng_u01(1)
  else
    randmlc = cas_u01(cs)
  end if
  ndraw = ndraw + 1
  icrng = icrng + 1
end function randmlc

! collective: draws per rank and timings; rank 0 prints and appends to
! run_summary.dat and timing.dat
subroutine rng_summary(iter, days, gx, gy, gz, wall, tcomm, twait)
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use rng_mpi_state
  use mpi
  implicit none
  integer, intent(in) :: iter, gx, gy, gz
  real, intent(in) :: days
  double precision, intent(in) :: wall, tcomm, twait
  integer(int64) :: dmax, dmin, dsum
  double precision :: tin(3), tmax(3), tsum(3)
  integer :: ierr
  call MPI_REDUCE(ndraw, dmax, 1, MPI_INTEGER8, MPI_MAX, 0, MPI_COMM_WORLD, ierr)
  call MPI_REDUCE(ndraw, dmin, 1, MPI_INTEGER8, MPI_MIN, 0, MPI_COMM_WORLD, ierr)
  call MPI_REDUCE(ndraw, dsum, 1, MPI_INTEGER8, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
  tin = [wall, tcomm, twait]
  call MPI_REDUCE(tin, tmax, 3, MPI_DOUBLE_PRECISION, MPI_MAX, 0, MPI_COMM_WORLD, ierr)
  call MPI_REDUCE(tin, tsum, 3, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
  if (rrank /= 0) return
  write(6,'(a,a,a,i0,a,i0)') ' RNG = ', trim(rname), ', stream = ', rstream, ', P = ', rnranks
  write(6,'(a,i0,a,i0,a,i0)') ' Draws per rank: min = ', dmin, ', max = ', dmax, ', total = ', dsum
  write(6,'(a,f10.4)') ' R = draws / sites = ', real(dsum,real64)/(real(gx,real64)*gy*gz)
  write(6,'(a,3f12.3)') ' Wall, exchange, barrier wait (s, max over ranks): ', tmax
  write(6,'(a,3f12.3)') ' Wall, exchange, barrier wait (s, mean over ranks):', tsum/rnranks
  open(unit=42, file='run_summary.dat', status='unknown', position='append')
  write(42,'(a,1x,i0,1x,i0,3(1x,i0),1x,i0,1x,f10.4,3(1x,i0),1x,f10.4)') trim(rname), rstream, rnranks, &
       gx, gy, gz, iter, days, dmax, dmin, dsum, real(dsum,real64)/(real(gx,real64)*gy*gz)
  close(42)
  open(unit=43, file='timing.dat', status='unknown', position='append')
  write(43,'(a,1x,i0,1x,i0,3(1x,i0),1x,i0,6(1x,f12.4))') trim(rname), rstream, rnranks, gx, gy, gz, iter, &
       tmax, tsum/rnranks
  close(43)
end subroutine rng_summary
