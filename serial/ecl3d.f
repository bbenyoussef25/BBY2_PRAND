c
c     The purpose of this subroutine is to initially seed the cells
c     in a seeding area surrounding an empty cylinder. The surrounding 
c     area is completely filled with cells.
c
      subroutine ecl3d(x,y,out,incr,npx,npy,npz,part,dt,istart)
c
      implicit none
      integer*4 i,j,k,l,part
      integer*4 idir,idirset,igroset,gronum
      integer*4 nwait0,nwait,istart
      integer*4 cx,cy,cir,st_height,end_height
      integer*4 npx,npy,npz,ncells
      integer*4 x(npx,npy,npz),y(npx,npy,npz)
      integer*1 out(npx,npy,npz)
      integer*8 iseed
      real*4    dt
      real*8    incr(part+1),rand_i,groran,randmlc
      integer*4 igrodraw
      logical   motion,mask,movie,inwnd
      real*8    adhq
      integer*4 adhmode,ncyc
      logical   randage,wslab
      common /p1opt/ adhq,adhmode,randage,wslab
      integer*4 iwdep
      common /p1dep/ iwdep
      logical   weven
      common /p1wev/ weven
c
      common /list1/ ncells,nwait0,nwait
      common /list2/ motion,mask,movie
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
      ncells = 0
      do 150 k=1,npz
         if (k.ge.st_height.and.k.le.end_height) then
            do 155 j=1,npy
               do 160 i=1,npx
c     2026: planar wound |i-cx| <= cir with CA_WOUND=slab
                  if (wslab) then
                     inwnd = abs(i-cx) .le. cir
                  else if (weven) then
                     inwnd = (2*(i-cx)-1)**2+(2*(j-cy)-1)**2 .le.
     >                    4*cir**2
                  else
                     inwnd = ((i-cx)**2+(j-cy)**2).le.(cir**2+1)
                  end if
c     2026: wound depth (CA_WDEPTH): only the top iwdep layers are cut
                  if (k .le. npz-iwdep) inwnd = .false.
                  if ((.not.inwnd).and.(y(i,j,k).ne.9999)) then
                     rand_i = randmlc(iseed)
                     idir=int(rand_i*7)
                     if (idir.eq.0) then
                        idirset=nwait0*10000
                     else
                        idirset=idir*10000000+nwait*10000
                     end if
                     igroset=igrodraw(incr,part)
c     2026: random initial cycle age (CA_RANDAGE=1): the phase counter
c     starts anywhere in the drawn cycle instead of at its beginning
                     if (randage) then
                        ncyc = igroset - 10
                        igroset = 11 + int(randmlc(iseed)*ncyc)
                        if (igroset .gt. 10+ncyc) igroset = 10+ncyc
                     end if
                     x(i,j,k)=idirset+igroset
                     y(i,j,k)=x(i,j,k)
                     ncells = ncells + 1
                     if (movie) out(i,j,k)=1
                  end if
 160           continue
 155        continue
         end if
 150  continue
c
      return
      end
