program test_streams
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use, intrinsic :: iso_c_binding, only: c_int32_t
  use ca_streams
  use prng_streams
  implicit none
  integer :: nfail = 0, i, k, p, P0
  integer(c_int32_t) :: ctr(4), key(2), out(4), ref(4)
  type(ca_stream) :: s, sr(8)
  real(real64) :: u, v, t0, t1, acc
  integer :: nlist(5) = [0, 1, 5, 1023, 3079]
  character(len=64) :: line(3)
  ! ---- 1. Philox4x32-10 known-answer vectors (Random123 tests/kat_vectors)
  line(1) = '00000000 00000000 00000000 00000000 00000000 00000000'
  line(2) = 'ffffffff ffffffff ffffffff ffffffff ffffffff ffffffff'
  line(3) = '243f6a88 85a308d3 13198a2e 03707344 a4093822 299f31d0'
  do i = 1, 3
    read(line(i)(1:35), '(4(z8,1x))') ctr
    read(line(i)(37:53), '(2(z8,1x))') key
    call cas_philox_block(ctr, key, out)
    select case (i)
    case (1); ref = [int(z'6627e8d5',c_int32_t), int(z'e169c58d',c_int32_t), int(z'bc57ac4c',c_int32_t), int(z'9b00dbd8',c_int32_t)]
    case (2); ref = [int(z'408f276d',c_int32_t), int(z'41c83b0e',c_int32_t), int(z'a20bc7c6',c_int32_t), int(z'6d5451fd',c_int32_t)]
    case (3); ref = [int(z'd16cfe09',c_int32_t), int(z'94fdcceb',c_int32_t), int(z'5001e420',c_int32_t), int(z'24126ea1',c_int32_t)]
    end select
    call check(all(out == ref), 'Philox4x32-10 KAT vector '//char(48+i))
  end do
  ! ---- 2. MRG32k3a stream n = RngStreams stream n (prng_streams, jumped one by one)
  do k = 1, size(nlist)
    call cas_create(s, CAS_MRG, replicate=nlist(k)/1024, rank=mod(nlist(k),1024), nrank=1024)
    call prng_init(PRNG_MRG, nproc=1, stream_offset=nlist(k))
    acc = 0
    do i = 1, 100000
      u = cas_u01(s); v = prng_u01(1); acc = max(acc, abs(u - v))
    end do
    call check(acc == 0, 'MRG32k3a stream equals RngStreams stream (jump by squaring)')
  end do
  call cas_create(s, CAS_MRG, 0, 0, 1)
  write(*,'(a,f16.12)') '  first MRG32k3a draw, stream 0, default seed: ', cas_u01(s)
  ! ---- 3. MLCG leap: ranks interleaved reproduce the serial stream
  P0 = 8
  do p = 0, P0-1
    call cas_create(sr(p+1), CAS_MLCG, replicate=3, rank=p, nrank=P0, seed=12345_int64)
  end do
  call cas_create(s, CAS_MLCG, replicate=3, rank=0, nrank=1, seed=12345_int64)
  acc = 0
  do i = 1, 20000
    do p = 1, P0
      acc = max(acc, abs(cas_u01(sr(p)) - cas_u01(s)))
    end do
  end do
  call check(acc == 0, 'MLCG leaping: 8 interleaved ranks = serial stream')
  ! ---- 4. Philox sequential stream = blocks with counter 0,1,2,...
  call cas_create(s, CAS_PHILOX, replicate=7, rank=3, nrank=16)
  acc = 0
  do i = 0, 999
    ctr = [int(i, c_int32_t), 0_c_int32_t, 0_c_int32_t, 0_c_int32_t]; key = [7_c_int32_t, 3_c_int32_t]
    call cas_philox_block(ctr, key, out)
    do k = 1, 4
      u = cas_u01(s)
      v = real(int(out(k), int64), real64)
      if (v < 0) v = v + 4294967296d0
      acc = max(acc, abs(u - (v + 0.5d0) / 4294967296d0))
    end do
  end do
  call check(acc == 0, 'Philox sequential stream = counter blocks 0,1,2,...')
  ! ---- 5. counter-based draws are in (0,1) and keyed by site/step
  u = cas_u01_at(1, 123456789012_int64, 77_int64, 2)
  v = cas_u01_at(1, 123456789012_int64, 77_int64, 2)
  call check(u == v .and. u > 0 .and. u < 1, 'site/step draw reproducible')
  call check(cas_u01_at(1, 1_int64, 77_int64, 2) /= cas_u01_at(2, 1_int64, 77_int64, 2), 'site/step draw depends on replicate')
  ! ---- 6. cost per draw
  do k = 1, 3
    call cas_create(s, k, 0, 0, 1)
    acc = 0
    call cpu_time(t0)
    do i = 1, 50000000
      acc = acc + cas_u01(s)
    end do
    call cpu_time(t1)
    write(*,'(2x,a12,f7.2,a,f10.6)') cas_name(k), (t1-t0)/50d6*1d9, ' ns per draw;  mean u =', acc/50d6
  end do
  call cpu_time(t0)
  acc = 0
  do i = 1, 20000000
    acc = acc + cas_u01_at(0, int(i,int64), 5_int64, mod(i,4))
  end do
  call cpu_time(t1)
  write(*,'(2x,a12,f7.2,a,f10.6)') 'Philox-site', (t1-t0)/20d6*1d9, ' ns per draw;  mean u =', acc/20d6
  if (nfail == 0) then
    print *, 'ALL TESTS PASSED'
  else
    print *, nfail, ' TESTS FAILED'; stop 1
  end if
contains
  subroutine check(ok, what)
    logical, intent(in) :: ok
    character(*), intent(in) :: what
    if (ok) then
      write(*,'(a,a)') '  PASS  ', what
    else
      write(*,'(a,a)') '  FAIL  ', what; nfail = nfail + 1
    end if
  end subroutine check
end program test_streams
