c
c     2026 (Paper 4): neighbour counts and adhesion on the local slab with
c     ghost layers x(.,.,0) and x(.,.,npz+1). The ghost layers hold the
c     faces of the neighbouring slabs, or 9999 (wall) at the two ends of
c     the global array, so that z needs no bounds checks.
c
c     number of occupied neighbour sites (walls and masked sites: no)
      subroutine nbcount(x,npx,npy,npz,i,j,k,n)
      implicit none
      integer*4 npx,npy,npz,i,j,k,n
      integer*4 x(npx,npy,0:npz+1)
      n = 0
      if (i.lt.npx) then
         if (x(i+1,j,k).ne.0 .and. x(i+1,j,k).ne.9999) n = n + 1
      end if
      if (i.gt.1) then
         if (x(i-1,j,k).ne.0 .and. x(i-1,j,k).ne.9999) n = n + 1
      end if
      if (j.lt.npy) then
         if (x(i,j+1,k).ne.0 .and. x(i,j+1,k).ne.9999) n = n + 1
      end if
      if (j.gt.1) then
         if (x(i,j-1,k).ne.0 .and. x(i,j-1,k).ne.9999) n = n + 1
      end if
      if (x(i,j,k+1).ne.0 .and. x(i,j,k+1).ne.9999) n = n + 1
      if (x(i,j,k-1).ne.0 .and. x(i,j,k-1).ne.9999) n = n + 1
      return
      end
c
c     number of empty neighbour sites (walls and masked sites: not empty)
      subroutine emcount(x,npx,npy,npz,i,j,k,n)
      implicit none
      integer*4 npx,npy,npz,i,j,k,n
      integer*4 x(npx,npy,0:npz+1)
      n = 0
      if (i.lt.npx) then
         if (x(i+1,j,k).eq.0) n = n + 1
      end if
      if (i.gt.1) then
         if (x(i-1,j,k).eq.0) n = n + 1
      end if
      if (j.lt.npy) then
         if (x(i,j+1,k).eq.0) n = n + 1
      end if
      if (j.gt.1) then
         if (x(i,j-1,k).eq.0) n = n + 1
      end if
      if (x(i,j,k+1).eq.0) n = n + 1
      if (x(i,j,k-1).eq.0) n = n + 1
      return
      end
c
c     adhesion (rule move): detach from the n occupied neighbours with
c     probability (1-q)**n; no draw when n = 0
      subroutine adhere3d(x,npx,npy,npz,i,j,k,q,detach)
      implicit none
      integer*4 npx,npy,npz,i,j,k,n
      integer*4 x(npx,npy,0:npz+1)
      real*8    q,u,randmlc
      logical   detach
      integer*8 iseed
      common /list13/ iseed
      detach = .true.
      call nbcount(x,npx,npy,npz,i,j,k,n)
      if (n .gt. 0) then
         u = randmlc(iseed)
         if (u .ge. (1.0d0-q)**n) detach = .false.
      end if
      return
      end
