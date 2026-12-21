!=======================================================================
! Division-time (cell-cycle) distribution of the Paper 1 code (2026).
!   CA_DIVDIST=hist (default): the original 3-class histogram given by
!       his1..his3 in cell3d.data (12-18, 18-24, 24-30 h), sampled exactly
!       as before (one uniform, table incr)
!   CA_DIVDIST=shift_exp: shifted exponential (Smith-Martin), T = Tmin + E,
!       E ~ Exp(mean td - Tmin); CA_TMIN = Tmin (h, default 12),
!       CA_TDMEAN = td (h, default 17.3, the histogram mean); T is rounded to whole time steps
!       (at most 9000 steps)
!   CA_DIVDIST=normal: normal distribution, mean CA_TDMEAN (h), standard
!       deviation CA_TDSD (h, default sqrt(2) h, i.e. variance 2 h**2 as in
!       Cheng et al. 2006), rounded to whole time steps and truncated to
!       [1, 9000] steps; two uniforms per draw (Box-Muller)
! igrodraw returns the initial value of the phase counter (10 + steps to
! division). divdist_setup also solves the Euler-Lotka equation
!   2 * sum_k p_k exp(-r k dt) = 1
! for the free-growth rate r of the discrete distribution actually used.
!=======================================================================
module divdist_state
  implicit none
  integer :: divmode = 0                  ! 0 = histogram, 1 = shifted exponential, 2 = normal
  real(8) :: tdsd_h = 1.4142135623730951d0
  real(8) :: tmin_h = 12.0d0, tdmean_h = 17.3d0, lam = 1.0d0/5.3d0, dt_h = 0.2d0
  integer :: kbase = 59                   ! histogram: steps = kbase + gronum
  integer, parameter :: kmax = 9000
  real(8) :: r_el = 0.0d0, tmean_steps = 0.0d0
end module divdist_state

subroutine divdist_setup(mode, tmin, tdmean, dt, istart, incr, part, tdsd)
  use divdist_state
  implicit none
  integer, intent(in) :: mode, istart, part
  real(8), intent(in) :: tmin, tdmean, incr(part+1), tdsd
  real(4), intent(in) :: dt
  real(8), allocatable :: p(:)
  integer :: k, it
  real(8) :: a, b, f, rlo, rhi, rmid, s
  divmode = mode; tmin_h = tmin; tdmean_h = tdmean; dt_h = dble(dt); tdsd_h = tdsd
  kbase = nint(istart/dt) - 1
  allocate(p(0:kmax)); p = 0.0d0
  if (divmode == 2) then
    if (tdsd <= 0.0d0) stop 'CA_TDSD must be positive'
    do k = 1, kmax              ! P(k-0.5 <= T/dt < k+0.5), tails folded into k = 1 and kmax
      a = ((k - 0.5d0) * dt_h - tdmean) / (tdsd * sqrt(2.0d0))
      b = ((k + 0.5d0) * dt_h - tdmean) / (tdsd * sqrt(2.0d0))
      if (k == 1) a = -40.0d0
      if (k == kmax) b = 40.0d0
      p(k) = 0.5d0 * (erf(b) - erf(a))
    end do
  else if (divmode == 1) then
    if (tdmean <= tmin) stop 'CA_TDMEAN must exceed CA_TMIN'
    lam = 1.0d0 / (tdmean - tmin)
    do k = 1, kmax - 1          ! P(k-0.5 <= (Tmin+E)/dt < k+0.5)
      a = max(0.0d0, (k - 0.5d0) * dt_h - tmin)
      b = max(0.0d0, (k + 0.5d0) * dt_h - tmin)
      if (lam * a < 700.0d0) p(k) = exp(-lam * a) - exp(-lam * min(b, a + 700.0d0 / lam))
    end do
    a = lam * max(0.0d0, (kmax - 0.5d0) * dt_h - tmin)
    if (a < 700.0d0) p(kmax) = exp(-a)
  else
    do k = 1, part
      p(kbase + k) = incr(k+1) - incr(k)
    end do
  end if
  tmean_steps = 0.0d0
  do k = 1, kmax
    tmean_steps = tmean_steps + k * p(k)
  end do
  ! Euler-Lotka by bisection: f(r) = 2 sum p_k exp(-r k dt) - 1, decreasing in r
  rlo = 0.0d0; rhi = 5.0d0
  do it = 1, 200
    rmid = 0.5d0 * (rlo + rhi)
    s = 0.0d0
    do k = 1, kmax
      if (p(k) > 1.0d-300 .and. rmid * k * dt_h < 700.0d0) s = s + p(k) * exp(-rmid * k * dt_h)
    end do
    f = 2.0d0 * s - 1.0d0
    if (f > 0.0d0) then
      rlo = rmid
    else
      rhi = rmid
    end if
  end do
  r_el = 0.5d0 * (rlo + rhi)
  write(6,'(a,i2,a,f9.4,a,f9.4,a,f9.6,a,f9.6,a,f8.4)') ' divdist ', divmode, &
       '  mean T (h) ', tmean_steps * dt_h, '  Tmin (h) ', tmin_h, &
       '  r Euler-Lotka (1/h) ', r_el, '  ln2/meanT ', log(2.0d0) / (tmean_steps * dt_h), &
       '  doubling ln2/r (h) ', log(2.0d0) / r_el
  deallocate(p)
end subroutine divdist_setup

integer function igrodraw(incr, part)
  use divdist_state
  implicit none
  integer, intent(in) :: part
  real(8), intent(in) :: incr(part+1)
  real(8) :: u, v, e, randmlc
  integer(8) :: iseed
  integer :: i, gronum, k
  common /list13/ iseed
  u = randmlc(iseed)
  if (divmode == 2) then
    v = randmlc(iseed)
    if (u < 1.0d-300) u = 1.0d-300
    e = sqrt(-2.0d0 * log(u)) * cos(6.283185307179586d0 * v)
    k = nint((tdmean_h + tdsd_h * e) / dt_h)
    if (k < 1) k = 1
    if (k > kmax) k = kmax
    igrodraw = k + 10
  else if (divmode == 1) then
    e = -log(1.0d0 - u) / lam
    k = nint((tmin_h + e) / dt_h)
    if (k < 1) k = 1
    if (k > kmax) k = kmax
    igrodraw = k + 10
  else
    gronum = part
    do i = 1, part
      if (u >= incr(i) .and. u < incr(i+1)) then
        gronum = i
        exit
      end if
    end do
    igrodraw = kbase + gronum + 10
  end if
end function igrodraw
