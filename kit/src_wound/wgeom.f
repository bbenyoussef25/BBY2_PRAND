c
c     2026 (Paper 4): geometry of the wound in global coordinates.
c     The MPI code splits the global array NPX x NPY x (NPZ*P) into slabs
c     along z. CA_WAXIS=z (default) puts the wound axis (and the depth
c     direction of an open wound) along z, exactly as the serial code;
c     CA_WAXIS=x puts it along x, so that a thin tissue (depth along x)
c     can be split into many slabs. With (u,v,w) = (x,y,z) for axis z and
c     (y,z,x) for axis x, the serial formulas apply to (u,v,w):
c       cylinder  (u-cu)^2+(v-cv)^2 <= cir^2+1 (CA_WEVEN: even diameter)
c       slab      |u-cu| <= cir
c       depth     the wound is cut only where w > NW - iwdep, and only
c                 for st_height <= w <= end_height
c     ir is the bin of the front profile (distance from axis or plane).
c
      subroutine wsite(i,j,kg,ir,inwnd,indep)
      implicit none
      integer*4 i,j,kg,ir
      logical   inwnd,indep
      integer*4 iaxis,nu,nv,nw,cu,cv,iwdep,cir,st_height,end_height
      logical   wslab,weven
      integer*4 u,v,w
      common /wgeo/ iaxis,nu,nv,nw,cu,cv,iwdep,wslab,weven
      common /list4/ cir
      common /list12/ st_height,end_height
      if (iaxis .eq. 0) then
         u = i
         v = j
         w = kg
      else
         u = j
         v = kg
         w = i
      end if
      if (wslab) then
         ir = abs(u-cu)
         inwnd = ir .le. cir
      else if (weven) then
         ir = int(sqrt(real((u-cu)-0.5)**2+real((v-cv)-0.5)**2))
         inwnd = (2*(u-cu)-1)**2+(2*(v-cv)-1)**2 .le. 4*cir**2
      else
         ir = int(sqrt(real((u-cu)**2+(v-cv)**2)))
         inwnd = (u-cu)**2+(v-cv)**2 .le. cir**2+1
      end if
      indep = w .gt. nw-iwdep
      if (.not. indep) inwnd = .false.
      if (w.lt.st_height .or. w.gt.end_height) inwnd = .false.
      return
      end
