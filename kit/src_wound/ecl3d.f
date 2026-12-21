c
c     Wound seeding of the local slab (serial ecl3d of p1-sweep-v1.3 with
c     global coordinates): every site outside the wound is filled with a
c     cell with a random direction index and a drawn (and, with random
c     ages, randomly advanced) phase counter. Each rank seeds its own
c     slab with its own stream; with P = 1 the draws are those of the
c     serial code.
c
      subroutine ecl3d(x,y,incr,npx,npy,npz,part,kofs)
      implicit none
      integer*4 i,j,k,part,kofs,ir
      integer*4 idir,idirset,igroset
      integer*4 nwait0,nwait
      integer*4 npx,npy,npz,ncells
      integer*4 x(npx,npy,0:npz+1),y(npx,npy,0:npz+1)
      integer*8 iseed
      real*8    incr(part+1),rand_i,randmlc
      integer*4 igrodraw
      logical   inwnd,indep
      real*8    adhq
      integer*4 adhmode,ncyc
      logical   randage,wslab0
      common /p1opt/ adhq,adhmode,randage,wslab0
      integer*4 iaxis,nu,nv,nw,cu,cv,iwdep,st_height,end_height,w
      logical   wslab,weven
      common /wgeo/ iaxis,nu,nv,nw,cu,cv,iwdep,wslab,weven
      common /list12/ st_height,end_height
      common /list1/ ncells,nwait0,nwait
      common /list13/ iseed
      integer*8 ndivs,nseeds
      common /p4cons/ ndivs,nseeds
c
      ncells = 0
      do 150 k=1,npz
         do 155 j=1,npy
            do 160 i=1,npx
               if (iaxis .eq. 0) then
                  w = k + kofs
               else
                  w = i
               end if
               if (w.lt.st_height .or. w.gt.end_height) goto 160
               call wsite(i,j,k+kofs,ir,inwnd,indep)
               if ((.not.inwnd).and.(y(i,j,k).ne.9999)) then
                  rand_i = randmlc(iseed)
                  idir=int(rand_i*7)
                  if (idir.eq.0) then
                     idirset=nwait0*10000
                  else
                     idirset=idir*10000000+nwait*10000
                  end if
                  igroset=igrodraw(incr,part)
                  if (randage) then
                     ncyc = igroset - 10
                     igroset = 11 + int(randmlc(iseed)*ncyc)
                     if (igroset .gt. 10+ncyc) igroset = 10+ncyc
                  end if
                  x(i,j,k)=idirset+igroset
                  y(i,j,k)=x(i,j,k)
                  ncells = ncells + 1
                  nseeds = nseeds + 1
               end if
 160        continue
 155     continue
 150  continue
      return
      end
