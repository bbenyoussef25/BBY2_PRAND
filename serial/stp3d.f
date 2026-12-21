c
c     This subroutine seeds the cells in a stripe area covering the 
c     entire xy plane with a value in the third dimension, z, equal to 
c     height. Here, mask is equal to .false. and height is < npz.
c     
c     We, then, assign to each cell a randomly chosen direction index, 
c     a persistence counter that is equal to nwait/nwait0, and a  
c     randomly chosen phase counter based on the discrete distribution 
c     of division times of these cells.
c   
      subroutine stp3d(x,y,out,incr,npx,npy,npz,part,dt,istart)
c
      implicit none
c
      integer*4 i,j,k,l
      integer*4 idir,idirset,igroset,gronum
      integer*4 nwait0,nwait,istart
      integer*4 height,part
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
      common /list5/ height
      common /list13/ iseed
c
      do 170 k=1,height
         do 172 j=1,npy
            do 175 i=1,npx
               idir=int(randmlc(iseed)*7)
               if (idir.eq.0) then
                  idirset=nwait0*10000
               else
                  idirset=idir*1000000+nwait*10000
               end if
               groran=randmlc(iseed)
               do 180 l=1,part
                  if(groran.ge.incr(l).and.groran.lt.incr(l+1))then
                     gronum=l
                     goto 185
                  end if
 180           continue
 185           igroset=istart/dt-1+gronum+10
               x(i,j,k)=idirset+igroset
               y(i,j,k)=x(i,j,k)
               if (movie) out(i,j,k)=1
 175        continue
 172     continue
 170  continue
      ncells=npx*npy*height
c
      return
      end
