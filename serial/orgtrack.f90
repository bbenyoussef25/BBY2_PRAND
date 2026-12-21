!=======================================================================
! Cell origin tracking (Paper 1 code, 2026), for visualization and
! analysis only: it does not affect the dynamics or the random numbers.
!   org = 0: a cell present at seeding that has not divided since
!   org = 1: a cell produced by division after seeding (both the mother
!            and the daughter are marked at every division)
! The flag moves with the cell. org_init must be called after seeding.
!=======================================================================
module orgtrack_state
  implicit none
  integer(1), allocatable :: org(:,:,:)
end module orgtrack_state

subroutine org_init(npx, npy, npz)
  use orgtrack_state
  implicit none
  integer, intent(in) :: npx, npy, npz
  if (allocated(org)) deallocate(org)
  allocate(org(npx, npy, npz)); org = 0_1
end subroutine org_init

subroutine org_move(i, j, k, i2, j2, k2)
  use orgtrack_state
  implicit none
  integer, intent(in) :: i, j, k, i2, j2, k2
  if (.not. allocated(org)) return
  org(i2, j2, k2) = org(i, j, k); org(i, j, k) = 0_1
end subroutine org_move

subroutine org_born(i, j, k)
  use orgtrack_state
  implicit none
  integer, intent(in) :: i, j, k
  if (.not. allocated(org)) return
  org(i, j, k) = 1_1
end subroutine org_born

integer function org_get(i, j, k)
  use orgtrack_state
  implicit none
  integer, intent(in) :: i, j, k
  org_get = 0
  if (allocated(org)) org_get = org(i, j, k)
end function org_get

! 2026 v1.1: checkpoint / restart of the origin flags
subroutine org_save(u)
  use orgtrack_state
  implicit none
  integer, intent(in) :: u
  write(u) allocated(org)
  if (allocated(org)) write(u) org
end subroutine org_save

subroutine org_load(u)
  use orgtrack_state
  implicit none
  integer, intent(in) :: u
  logical :: a
  read(u) a
  if (a) read(u) org
end subroutine org_load
