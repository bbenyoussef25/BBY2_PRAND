!=======================================================================
! rng_arms.f90 : drop-in replacement for randmze.f and randmlc.f of the
!                parallel (MPI, slab) tissue-growth code, with three
!                stream constructions selected at run time:
!
!   leap   leaping (leapfrog), exactly as the original randmze/randmlc:
!          rank r (= myid) starts from a^r * y1 and uses A = a^P mod m,
!          so it returns a^(P+r) y1, a^(2P+r) y1, ...
!   block  block splitting: rank r uses multiplier a on the block of
!          L consecutive draws starting at a^(r*L) * y1
!   mrg    MRG32k3a (L'Ecuyer 1999), rank r uses RngStreams stream
!          rep*P + r (streams are 2^127 draws apart)
!   philox Philox4x32-10 (Random123), rank r uses key (rep, r) and
!          counters 0, 1, 2, ... (Paper 4 stream layer, ca_streams)
!
! Replicates.  For the two MLCG arms, replicate k uses the base seed
!    y1(k) = a^(k*P*L) * y1   (mod m),
! so the replicates use disjoint, consecutive segments of length P*L of
! the single MLCG cycle, and the leap and block arms use the same
! segments.  For MRG32k3a, replicate k uses streams k*P ... k*P+P-1.
!
! Input file rng.data (optional; without it: leap, y1 = 123, k = 0):
!    leap        ! scheme: leap | block | mrg
!    123         ! y1: base seed of the MLCG arms, 1 <= y1 <= m-1
!    0           ! k: replicate index (0, 1, 2, ...)
!    8000000     ! L: block length per rank (block arm; replicate spacing
!                !    of both MLCG arms; must satisfy (k+1)*P*L < m)
!
! u = x/m is evaluated in double precision.  (The original randmlc.f
! evaluated seed2/REAL(m) in single precision, which keeps 24 bits and
! rounds x/m to exactly 1.0 for the 64 largest states, giving
! out-of-range indices.)  In double precision 0 < u < 1 always.
! MRG32k3a returns its native double output.
!=======================================================================
module rng_arms_state
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use ca_streams, only: ca_stream
  implicit none
  type(ca_stream) :: phx
  integer, parameter :: ARM_LEAP = 1, ARM_BLOCK = 2, ARM_MRG = 3, ARM_PHILOX = 4
  integer(int64), parameter :: MM = 2147483647_int64, AA = 62089911_int64
  integer        :: arm = ARM_LEAP, rep = 0, nranks = 1, rank = 0
  integer(int64) :: y1 = 123_int64, blen = 0_int64
  integer(int64) :: mult = AA, state = 0_int64, ndraw = 0_int64
  real(real64)   :: denom
  character(len=8) :: armname = 'leap'
contains
  pure function powmod(a, e) result(r)
    integer(int64), intent(in) :: a, e
    integer(int64) :: r, b, k
    r = 1_int64; b = modulo(a, MM); k = e
    do while (k > 0)
      if (iand(k, 1_int64) == 1_int64) r = modulo(r*b, MM)
      b = modulo(b*b, MM)
      k = ishft(k, -1)
    end do
  end function powmod
end module rng_arms_state

!-----------------------------------------------------------------------
! Called once by every rank (replaces randmze.f).  iseed is ignored for
! the arms (the base seed comes from rng.data) but is set to the rank's
! starting state for compatibility.
subroutine randmze(iseed)
  use rng_arms_state
  use prng_streams, only: prng_init, PRNG_MRG
  use ca_streams, only: cas_create, CAS_PHILOX
  implicit none
  integer(int64), intent(inout) :: iseed
  integer :: myid, nprocs, root, mypred, mysucc, ios
  common /mpistuff/ myid, nprocs, root, mypred, mysucc
  character(len=16) :: word
  integer(int64) :: ybase, e
  integer(int64) :: ndiv(6), nmig(6)
  common /dircnt/ ndiv, nmig

  rank = myid; nranks = nprocs
  denom = real(real(MM), real64)          ! = REAL(m) of the original code
  y1 = iseed
  open(unit=41, file='rng.data', status='old', action='read', iostat=ios)
  if (ios == 0) then
    read(41, *) word
    read(41, *) y1
    read(41, *) rep
    read(41, *) blen
    close(41)
    select case (trim(adjustl(word)))
    case ('leap');  arm = ARM_LEAP
    case ('block'); arm = ARM_BLOCK
    case ('mrg');   arm = ARM_MRG
    case ('philox'); arm = ARM_PHILOX
    case default
      if (rank == 0) write(6,*) 'rng.data: unknown scheme ', trim(word)
      stop 1
    end select
    armname = trim(adjustl(word))
  end if

  if (arm == ARM_PHILOX) then
    call cas_create(phx, CAS_PHILOX, replicate=rep, rank=rank, nrank=nranks)
    iseed = 0
  else if (arm /= ARM_MRG) then
    if (y1 < 1 .or. y1 > MM-1) stop 'rng.data: y1 must be in [1, m-1]'
    if (rep > 0 .and. blen <= 0) stop 'rng.data: L > 0 needed for replicates'
    if (int(rep+1, int64) * int(nranks, int64) * blen > MM - 1) &
         stop 'rng.data: (k+1)*P*L exceeds the MLCG period'
    if (arm == ARM_BLOCK .and. blen <= 0) stop 'rng.data: block arm needs L > 0'
    ! base seed of this replicate
    ybase = modulo(powmod(AA, int(rep, int64)*int(nranks, int64)*blen) * y1, MM)
    if (arm == ARM_LEAP) then
      mult = powmod(AA, int(nranks, int64))
      e = int(rank, int64)
    else
      mult = AA
      e = int(rank, int64) * blen
    end if
    state = modulo(powmod(AA, e) * ybase, MM)
    iseed = state
  else
    ! one RngStreams stream per rank; only this rank's stream is kept
    call prng_init(PRNG_MRG, nproc=1, stream_offset=rep*nranks + rank)
    iseed = 0
  end if
  ndraw = 0
  ndiv = 0; nmig = 0
end subroutine randmze

!-----------------------------------------------------------------------
! Next uniform for this rank (replaces randmlc.f).  Same interface:
! REAL*8 FUNCTION RANDMLC(ISEED) with INTEGER*8 ISEED.
real(8) function randmlc(iseed)
  use rng_arms_state
  use prng_streams, only: prng_u01
  use ca_streams, only: cas_u01
  implicit none
  integer(int64), intent(inout) :: iseed
  integer(int64) :: icrng
  common /list9/ icrng
  if (arm == ARM_PHILOX) then
    randmlc = cas_u01(phx)
  else if (arm == ARM_MRG) then
    randmlc = prng_u01(1)                     ! native double
  else
    state = modulo(mult * state, MM)
    randmlc = real(state, real64) / real(MM, real64)  ! double precision: 0 < u < 1
    iseed = state
  end if
  ndraw = ndraw + 1
  icrng = icrng + 1
end function randmlc

!-----------------------------------------------------------------------
! Collective, called by every rank after the main loop: draws per rank
! (min/max/total) and, for the block arm, whether any rank overran its
! block.  Rank 0 prints a summary and appends one line to run_summary.dat:
!   arm rep P nx ny nz iter days confluence avgspeed maxdraw mindraw
!   totdraw R overrun wallclock div(1:6) mig(1:6)
! (div/mig: number of divisions / new migration directions chosen
!  towards east, north, west, south, up, down)
subroutine rng_summary(iter, days, cover, avgpix, gx, gy, gz, wall, tcomm, twait)
  use rng_arms_state
  use mpi
  implicit none
  integer, intent(in) :: iter, gx, gy, gz
  real, intent(in) :: days, cover, avgpix
  double precision, intent(in) :: wall, tcomm, twait
  double precision :: tin(3), tmax(3), tsum(3)
  integer(int64) :: dmax, dmin, dsum
  integer(int64) :: ndiv(6), nmig(6), tdiv(6), tmig(6)
  common /dircnt/ ndiv, nmig
  integer :: ierr
  logical :: overrun
  call MPI_REDUCE(ndraw, dmax, 1, MPI_INTEGER8, MPI_MAX, 0, MPI_COMM_WORLD, ierr)
  call MPI_REDUCE(ndraw, dmin, 1, MPI_INTEGER8, MPI_MIN, 0, MPI_COMM_WORLD, ierr)
  call MPI_REDUCE(ndraw, dsum, 1, MPI_INTEGER8, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
  call MPI_REDUCE(ndiv, tdiv, 6, MPI_INTEGER8, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
  call MPI_REDUCE(nmig, tmig, 6, MPI_INTEGER8, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
  tin = [wall, tcomm, twait]
  call MPI_REDUCE(tin, tmax, 3, MPI_DOUBLE_PRECISION, MPI_MAX, 0, MPI_COMM_WORLD, ierr)
  call MPI_REDUCE(tin, tsum, 3, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
  if (rank /= 0) return
  overrun = .false.
  if (arm == ARM_BLOCK) overrun = (dmax > blen)
  write(6,'(a,a,a,i0,a,i0)') ' RNG arm = ', trim(armname), ', replicate = ', rep, ', P = ', nranks
  write(6,'(a,i0,a,i0,a,i0)') ' Draws per rank: min = ', dmin, ', max = ', dmax, ', total = ', dsum
  write(6,'(a,f8.3)') ' R = total draws / sites = ', real(dsum,real64)/(real(gx,real64)*gy*gz)
  if (arm == ARM_BLOCK) then
    write(6,'(a,i0,a,f6.3)') ' Block length L = ', blen, ', max/L = ', real(dmax)/real(blen)
    if (overrun) write(6,*) '*** WARNING: a rank overran its block (streams overlap). Increase L. ***'
  end if
  write(6,'(a,3f12.3)') ' Wall, exchange, barrier wait (s, max over ranks): ', tmax
  write(6,'(a,3f12.3)') ' Wall, exchange, barrier wait (s, mean over ranks):', tsum/nranks
  open(unit=43, file='timing.dat', status='unknown', position='append')
  write(43,'(a,1x,i0,1x,i0,3(1x,i0),1x,i0,6(1x,f12.4))') trim(armname), rep, nranks, gx, gy, gz, iter, &
       tmax, tsum/nranks
  close(43)
  open(unit=42, file='run_summary.dat', status='unknown', position='append')
  write(42,'(a,1x,i0,1x,i0,3(1x,i0),1x,i0,1x,f10.4,1x,f10.7,1x,es12.5,3(1x,i0),1x,f9.4,1x,l1,1x,f12.2,12(1x,i0))') &
       trim(armname), rep, nranks, gx, gy, gz, iter, days, cover, avgpix, dmax, dmin, dsum, &
       real(dsum,real64)/(real(gx,real64)*gy*gz), overrun, wall, tdiv, tmig
  close(42)
end subroutine rng_summary
