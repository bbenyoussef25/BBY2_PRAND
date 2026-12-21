c
c     Division of one cell on the local slab (serial growft3d of
c     p1-sweep-v1.3) with the slab faces of the MPI code: the z-neighbours
c     of the face layers are the ghost layers (neighbouring slab or wall);
c     a daughter placed in a ghost site crosses to the neighbouring slab
c     (s5 up, s6 down; sent by xchg).
c
      subroutine growft3d(x,xx,yy,zz,incr,npx,npy,npz,part,s5,s6)
      implicit  none
      integer*4 i,npx,npy,npz
      integer*4 nwait0,nwait,part
      integer*4 idir,idirset,igroset,countg,prodir
      integer*4 v(6),indbig(6),procol,prorow,proz
      integer*4 x(npx,npy,0:npz+1),s5(npx,npy),s6(npx,npy)
      integer*4 ncells,xx,yy,zz
      integer*8 iseed
      real*8    rand_i,awg7
      real*8    awg(6),weighg(6),cutofg(7)
      real*8    randmlc,dice1,dice2
      integer*4 igrodraw
      real*8    sumweg,sumwng,incr(part+1)
      integer*4 idx(6),idy(6),idz(6)
      data idx /1,0,-1,0,0,0/
      data idy /0,1,0,-1,0,0/
      data idz /0,0,0,0,1,-1/
      common /list1/ ncells,nwait0,nwait
      common /list11/ awg7
      common /list13/ iseed
      common /list15/ awg
      logical nodiv
      common /woundf/ nodiv
      integer*8 ndivs,nseeds
      common /p4cons/ ndivs,nseeds
c
      do 10 i=1,6
         v(i)=0
 10   continue
      if (x(xx,yy,zz).ne.9999.and.x(xx,yy,zz).ne.0) then
         if (xx.eq.1) v(3)=9999
         if (xx.eq.npx) v(1)=9999
         if (yy.eq.1) v(4)=9999
         if (yy.eq.npy) v(2)=9999
         if (xx.lt.npx) then
            if (x(xx+1,yy,zz).ne.0) v(1)=9999
         end if
         if (yy.lt.npy) then
            if (x(xx,yy+1,zz).ne.0) v(2)=9999
         end if
         if (xx.gt.1) then
            if (x(xx-1,yy,zz).ne.0) v(3)=9999
         end if
         if (yy.gt.1) then
            if (x(xx,yy-1,zz).ne.0) v(4)=9999
         end if
         if (x(xx,yy,zz+1).ne.0) v(5)=9999
         if (x(xx,yy,zz-1).ne.0) v(6)=9999
      end if
c
      countg=0
      sumweg=0.0
      do 70  i=1,6
        if (v(i).eq.0) then
          countg=countg+1
          indbig(countg)=i
          weighg(countg)=awg(i)
          sumweg=sumweg+weighg(countg)
        end if
 70   continue
      sumwng=1.0-awg7
c
      if (countg.eq.0) then
         prodir=0 
      else
         dice1 = randmlc(iseed)
         if (dice1.lt.sumwng) then
            dice2 = randmlc(iseed)
            if (dice2.le.sumweg) then
               cutofg(1)=0.0
               do 80 i=2,countg
                  cutofg(i)=cutofg(i-1)+weighg(i-1)/sumweg
 80            continue
               cutofg(countg+1)=1.0
               do 90 i=1,countg
                  if(dice2.ge.cutofg(i).and.dice2.lt.cutofg(i+1))then
                     prodir=indbig(i)
                     goto 100
                  end if
 90            continue
            else
               prodir=0
            end if  
         else
            prodir=0
         end if
      end if
 100  continue
      if (nodiv) prodir = 0
c
      if (prodir.eq.0) then 
         x(xx,yy,zz)=int(x(xx,yy,zz)/10000)*10000 + igrodraw(incr,part)
      else
         procol=xx+idx(prodir)
         prorow=yy+idy(prodir)
         proz=zz+idz(prodir)
         x(xx,yy,zz)=int(x(xx,yy,zz)/10000)*10000 + igrodraw(incr,part)
         ncells=ncells+1
         ndivs=ndivs+1
         rand_i = randmlc(iseed)
         idir=int(rand_i*7)
         if (idir.eq.0) then
            idirset=nwait0*10000
         else
            idirset=idir*10000000+nwait*10000
         end if
         igroset=igrodraw(incr,part)
         x(procol,prorow,proz)=idirset+igroset
         if (proz.eq.npz+1) s5(procol,prorow) = idirset+igroset
         if (proz.eq.0) s6(procol,prorow) = idirset+igroset
      end if
      return
      end
c
c     divisions of the listed cells in list order; ipart as in moveft3d:
c     1 cells in the middle planes 3..npz-2, 2 cells next to the faces
c
      subroutine growlist(x,xx,yy,zz,count,incr,npx,npy,npz,part,
     >     s5,s6,ipart)
      implicit none
      integer*4 npx,npy,npz,count,part,ipart,j
      integer*4 x(npx,npy,0:npz+1),s5(npx,npy),s6(npx,npy)
      integer*4 xx(*),yy(*),zz(*)
      real*8    incr(part+1)
      logical   inner
      do j=1,count
         inner = zz(j).ge.3 .and. zz(j).le.npz-2
         if ((ipart.eq.1 .and. inner) .or.
     >       (ipart.eq.2 .and. .not.inner)) then
            call growft3d(x,xx(j),yy(j),zz(j),incr,npx,npy,npz,part,
     >           s5,s6)
         end if
      end do
      return
      end
