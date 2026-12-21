c
c     The purpose of this subroutine is to initially seed the cells
c     in a confluent central sedding area ( in 3 dimensions, this is
c     either a disk--thin--; or a cylinder--thick-- ). This is done 
c     on every node, in parallel.
c
      subroutine crl3d(x,y,npx,npy,npz,part,dt,istart)
c
      implicit none
      integer   i,j,k,l,part
      integer   idir,idirset,igroset,gronum
      integer   nwait0,nwait,istart
      integer   cx,cy,cir,st_height,end_height
      integer   x(npx,npy,0:npz+1),y(npx,npy,0:npz+1)
      integer   npx,npy,npz,ncells
      integer*8 iseed
      real      dt, incr(90+1)
      real*8    rand_i,groran,randmlc
      logical   motion,mask
c
      common /divparams/ incr
c
      common /list1/ ncells,nwait0,nwait
      common /list2/ motion,mask
      common /list4/ cir
      common /list12/ st_height,end_height
      common /list13/ iseed
c
c     Seed the cells within the selected area and assign to each one a 
c     randomly chosen direction index, a persistence counter that is
c     equal to nwait or nwait0, and a randomly chosen phase counter based 
c     on the division times of these cells.
c
      cx=(npx+1)/2
      cy=(npy+1)/2
      ncells=0
      do 150 k=1,npz
         if (k.ge.st_height.and.k.le.end_height) then
            do 155 j=1,npy
               do 160 i=1,npx
                  if ((((i-cx)**2+(j-cy)**2).le.(cir**2+1)).and.
     1                 (y(i,j,k).ne.9999)) then
                     rand_i = randmlc(iseed)
                     idir=int(rand_i*7)
                     if (idir.eq.0) then
                        idirset=nwait0*10000
                     else
                        idirset=idir*1000000+nwait*10000
                     end if
                     groran = randmlc(iseed)
                     do 167 l=1,part
                        if(groran.ge.incr(l).and.groran.lt.incr(l+1)) 
     1                       then      
                           gronum=l
                           goto 165
                        end if
 167                 continue
 165                 igroset=istart/dt-1+gronum+10
                     x(i,j,k)=idirset+igroset
                     y(i,j,k)=x(i,j,k)
                     ncells=ncells+1
                  end if
 160           continue
 155        continue
         end if
 150  continue
c
      return
      end
