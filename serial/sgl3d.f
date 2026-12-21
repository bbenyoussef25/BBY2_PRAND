c
c     This subroutine seeds a single cell in the center of the 3D
c     cellular array. This cell's state will have randomly assigned
c     direction index (=idir) and phase counter, and an initial 
c     persistence counter of 2.
c
      subroutine sgl3d(x,y,out,incr,npx,npy,npz,part,dt,istart)
c
      implicit none
      integer*4 i,cx,cy,cz,part
      integer*4 idir,idirset,igroset,gronum
      integer*4 nwait0,nwait,istart
      integer*4 npx,npy,npz,ncells
      integer*4 x(npx,npy,npz),y(npx,npy,npz)
      integer*1 out(npx,npy,npz)
      integer*8 iseed
      real*4    dt
      real*8    incr(part+1),groran,randmlc
      logical   motion,mask,movie
c
      common /list1/ ncells,nwait0,nwait
      common /list2/ motion,mask,movie
      common /list13/ iseed
c     
      cx=(npx+1)/2
      cy=(npy+1)/2
      cz=(npz+1)/2
      idir=int(randmlc(iseed)*7)
      if (idir.eq.0) then
         idirset=nwait0*10000
      else
         idirset=idir*1000000+nwait*10000
      end if
      groran=randmlc(iseed)
      do 181 i=1,part
         if(groran.ge.incr(i).and.groran.lt.incr(i+1))then
            gronum=i
            goto 182
         end if
 181  continue
 182  igroset=istart/dt-1+gronum+10
      x(cx,cy,cz)=idirset+igroset
      y(cx,cy,cz)=x(cx,cy,cz)
      if (movie) out(cx,cy,cz)=1
      ncells=1
c
      return
      end
