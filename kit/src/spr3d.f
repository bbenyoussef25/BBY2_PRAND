c
c     Each processor initially seeds a number of cells (=ncells) in a
c     random fashion (ie, sparsely) in the 3D cellular space it owns 
c     and assigns each cell a random state consisting of a direction 
c     index, a persistence counter, and a phase change counter.
c
      subroutine spr3d(x,y,npx,npy,npz,part,dt,istart)
c
      implicit none
c
      integer   i,ix,iy,iz
      integer   j,part,idir,idirset,igroset,gronum
      integer   nwait0,nwait,istart
      integer   x(npx,npy,0:npz+1),y(npx,npy,0:npz+1)
      integer   npx,npy,npz,ncells
      integer*8 iseed
      real      dt,incr(90+1)
      real*8    randmlc,groran
      logical   motion,mask
c
      common /divparams/ incr
c
      common /list1/ ncells,nwait0,nwait
      common /list2/ motion,mask
      common /list13/ iseed
c
      do 30 i=1,ncells
         ix=int(randmlc(iseed)*npx+1)
         iy=int(randmlc(iseed)*npy+1)
         iz=int(randmlc(iseed)*npz+1)
         do while (x(ix,iy,iz) .ne. 0) 
            ix=int(randmlc(iseed)*npx+1)
            iy=int(randmlc(iseed)*npy+1)
            iz=int(randmlc(iseed)*npz+1)
         end do
         idir=int(randmlc(iseed)*7)
         if (idir.eq.0) then
            idirset=nwait0*10000
         else
            idirset=idir*1000000+nwait*10000
         end if
         groran=randmlc(iseed)
         do 22 j=1,part
            if(groran.ge.incr(j).and.groran.lt.incr(j+1))then
               gronum=j
               goto 24
            end if
 22      continue
 24      igroset=istart/dt-1+gronum+10
         x(ix,iy,iz)=idirset+igroset
         y(ix,iy,iz)=x(ix,iy,iz)
 30   continue
c     
      return
      end


