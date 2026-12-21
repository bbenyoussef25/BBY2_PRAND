c
c     Cells that do not move in this step (serial stay3d of p1-sweep-v1.3
c     on the local slab): list the cells ready to divide, run down the
c     phase counter of the others (and, with CA_COUNT=time, the
c     persistence / pause counter).
c
      subroutine stay3d(x,y,colmat,rowmat,xymat,npx,npy,npz,
     1     xx,yy,zz,ntot,count)
      implicit none
      integer*4 i,j,k
      integer*4 nrow,ncol,nxy
      integer*4 npx,npy,npz,ntot,stat,count
      integer*4 x(npx,npy,0:npz+1),y(npx,npy,0:npz+1)
      integer*4 colmat(npx),rowmat(npy),xymat(npz)
      integer*4 xx(ntot),yy(ntot),zz(ntot)
      integer*4 itcount
      common /p1count/ itcount
      count=0
      do 68 k=1,npz
         nxy=xymat(k)
         do 66 j=1,npy
            nrow=rowmat(j)
            do 64 i=1,npx
               ncol=colmat(i)
               if (y(ncol,nrow,nxy) .ne. 0 .and. y(ncol,nrow,nxy) 
     1              .ne. 9999) then     
                  stat=y(ncol,nrow,nxy)
                  if (mod(stat,10000).lt.11) then
                     count=count+1
                     xx(count)=ncol
                     yy(count)=nrow
                     zz(count)=nxy
                  else
                     if (itcount.eq.1 .and.
     >                    mod(stat,10000000).ge.10000) then
                        x(ncol,nrow,nxy)=x(ncol,nrow,nxy)-10001
                     else
                        x(ncol,nrow,nxy)=x(ncol,nrow,nxy)-1
                     end if
                  end if
               end if
 64         continue
 66      continue
 68   continue
      return
      end
