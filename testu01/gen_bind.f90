! C-callable wrappers of the ca_streams generators for TestU01:
! P streams (replicate 0, ranks 0..P-1) interleaved draw by draw.
module gen_bind
  use, intrinsic :: iso_c_binding
  use ca_streams
  implicit none
  type(ca_stream), allocatable :: st(:)
  integer :: np = 1, cur = 0
contains
  subroutine gb_init(gen, nstreams) bind(C, name='gb_init')
    integer(c_int), value :: gen, nstreams
    integer :: r
    np = nstreams; cur = 0
    if (allocated(st)) deallocate(st)
    allocate(st(np))
    do r = 0, np - 1
      call cas_create(st(r+1), int(gen), replicate=0, rank=r, nrank=np, seed=12345_c_int64_t)
    end do
  end subroutine gb_init
  real(c_double) function gb_u01() bind(C, name='gb_u01')
    cur = cur + 1; if (cur > np) cur = 1
    gb_u01 = cas_u01(st(cur))
  end function gb_u01
end module gen_bind
