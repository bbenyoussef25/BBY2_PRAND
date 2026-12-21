c
c     This procedure handles those cells that did not move during
c     the current step: It counts the number of cells that are ready
c     for proliferation and updates the phase counters of those that 
c     are not.
c
      subroutine stay3d(x,y,colmat,rowmat,xymat,npx,npy,npz,xx,yy,zz,
     >     ntot)
c
      implicit none
c
      integer   i,j,k
      integer   nrow,ncol,nxy,c_stat
      integer   npx,npy,npz,ntot,count
      integer   x(npx,npy,0:npz+1),y(npx,npy,0:npz+1)
      integer   colmat(npx),rowmat(npy),xymat(npz)
      integer   xx(ntot),yy(ntot),zz(ntot)
c
      common /groparams/ count
c     
c     Randomly choose a cell, & obtain its state. Then, check to see if 
c     it's ready for division. If so, save its indices and increment count.
c     Else, decrement its cell phase counter by one.
c
      count=0
      do 68 k=1,npz
         nxy=xymat(k)
         do 66 j=1,npy
            nrow=rowmat(j)
            do 64 i=1,npx
               ncol=colmat(i)
               if (y(ncol,nrow,nxy) .ne. 0 .and. y(ncol,nrow,nxy) 
     1              .ne. 9999) then     
                  c_stat=y(ncol,nrow,nxy)
                  if (mod(c_stat,10000).lt.11) then
                     count=count+1
                     xx(count)=ncol
                     yy(count)=nrow
                     zz(count)=nxy
                  else
                     x(ncol,nrow,nxy)=x(ncol,nrow,nxy)-1
                  end if
               end if
 64         continue
 66      continue
 68   continue
c
      return
      end




