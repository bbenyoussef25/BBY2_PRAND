c
c     2026 (Paper 1): cell-cell adhesion of an adhesive cell line.
c     A cell at site (i,j,k) that is about to move into a free neighbour
c     site first has to detach from its n occupied neighbour sites
c     (6-neighbourhood, recounted at every attempt): it detaches with
c     probability (1-q)**n. With n = 0 it always detaches and no random
c     number is drawn. q = 0 is never passed (the routine is not called).
c
      subroutine adhere3d(x,npx,npy,npz,i,j,k,q,detach)
      implicit none
      integer*4 npx,npy,npz,i,j,k,n
      integer*4 x(npx,npy,npz)
      real*8    q,u,randmlc
      logical   detach
      integer*8 iseed
      common /list13/ iseed
      call nbcount(x,npx,npy,npz,i,j,k,n)
      detach = .true.
      if (n .gt. 0) then
         u = randmlc(iseed)
         if (u .ge. (1.0d0-q)**n) detach = .false.
      end if
      return
      end
