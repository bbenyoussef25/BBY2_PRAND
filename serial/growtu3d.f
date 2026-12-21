c
c     This subroutine describes cell division in the case of periodic 
c     boundaries in 1 of the 3 dimensions. Masking of sites is 
c     disabled.
c
      subroutine growtu3d(x,xx,yy,zz,incr,npx,npy,npz,part,dt,istart)
c
      implicit  none
c
      integer*4 i,npx,npy,npz
      integer*4 nwait0,nwait,gronum,part,istart
      integer*4 idir,idirset,igroset,countg,prodir
      integer*4 v(6),indbig(6),procol,prorow,proz
      integer*2 x(npx,npy,npz)
      integer*4 xpos,ypos,zpos,xneg,yneg,zneg
      integer*4 ncells,xx,yy,zz
      integer*8 iseed
      real*4    dt
      real*8    rand_i,awg7
      real*8    awg(6),weighg(6),cutofg(7)
      real*8    randmlc,dice1,dice2,groran
      real*8    sumweg,sumwng,incr(part+1)
      character*1 onedim
      character*2 twodim
c
      common /list1/ ncells,nwait0,nwait
      common /list11/ awg7
      common /list13/ iseed
      common /list14/ onedim,twodim
      common /list15/ awg
c
c     initially, all neighbors of a cell are equal to zero (empty 
c     neighborhood):1=east; 2=north; 3=west; 4=south; 5=up, and 6=down.
c
      do 10 i=1,6
         v(i)=0
 10   continue
c
c     Scan the neighborhood of a cell (an occupied site) to see where a 
c     cell cannot grow (i.e., cannot move its daughter cell). This depends
c     on which dimension having the periodic connections.
c
      if (x(xx,yy,zz).ne.9999.and.x(xx,yy,zz).ne.0) then
         if (onedim .eq. 'x') then
            xpos=mod(xx,npx)+1
            if (xx.eq.1) then
               xneg=npx
            else
               xneg=xx-1
            end if
            if (yy.eq.1) then
               v(4)=9999
            end if
            if (yy.eq.npy) then
               v(2)=9999
            end if
            if (zz.eq.1) then
               v(6)=9999
            end if
            if (zz.eq.npz) then
               v(5)=9999
            end if
            if (x(xpos,yy,zz).ne.0)                   v(1)=9999
            if (yy.lt.npy) then
               if (x(xx,yy+1,zz).ne.0)                v(2)=9999
            end if
            if (x(xneg,yy,zz).ne.0)                   v(3)=9999
            if (yy.gt.1) then
               if (x(xx,yy-1,zz).ne.0)                v(4)=9999
            end if
            if (zz.lt.npz) then
               if (x(xx,yy,zz+1).ne.0)                v(5)=9999
            end if
            if (zz.gt.1) then
               if (x(xx,yy,zz-1).ne.0)                v(6)=9999
            end if
         else if (onedim .eq. 'z') then
            zpos=mod(zz,npz)+1
            if (zz.eq.1) then
               zneg=npz
            else
               zneg=zz-1
            end if
            if (xx.eq.1) then
               v(3)=9999
            end if
            if (xx.eq.npx) then
               v(1)=9999
            end if
            if (yy.eq.1) then
               v(4)=9999
            end if
            if (yy.eq.npy) then
               v(2)=9999
            end if
            if (xx.lt.npx) then
               if (x(xx+1,yy,zz).ne.0)                v(1)=9999
            end if
            if (yy.lt.npy) then
               if (x(xx,yy+1,zz).ne.0)                v(2)=9999
            end if
            if (xx.gt.1) then
               if (x(xx-1,yy,zz).ne.0)                v(3)=9999
            end if
            if (yy.gt.1) then
               if (x(xx,yy-1,zz).ne.0)                v(4)=9999
            end if
            if (x(xx,yy,zpos).ne.0)                   v(5)=9999
            if (x(xx,yy,zneg).ne.0)                   v(6)=9999
         else if (onedim .eq. 'y') then
            ypos=mod(yy,npy)+1
            if (yy.eq.1) then
               yneg=npy
            else
               yneg=yy-1
            end if
            if (zz.eq.1) then
               v(6)=9999
            end if
            if (zz.eq.npz) then
               v(5)=9999
            end if
            if (xx.eq.1) then
               v(3)=9999
            end if
            if (xx.eq.npx) then
               v(1)=9999
            end if
            if (xx.lt.npx) then
               if (x(xx+1,yy,zz).ne.0)                v(1)=9999
            end if
            if (x(xx,ypos,zz).ne.0)                   v(2)=9999
            if (xx.gt.1) then
               if (x(xx-1,yy,zz).ne.0)                v(3)=9999
            end if
            if (x(xx,yneg,zz).ne.0)                   v(4)=9999
            if (zz.lt.npz) then 
               if (x(xx,yy,zz+1).ne.0)                v(5)=9999
            end if
            if (zz.gt.1) then
               if (x(xx,yy,zz-1).ne.0)                v(6)=9999
            end if
         end if
      end if
c
c     count the number of free sites available for growth as well as
c     obtain the sum of their growth probabilities.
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
c     Randomly select a site for the daughter cell, i.e. for the current
c     cell to divide into (if there is one or more free sites). Else, 
c     stay where you are.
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
c
c     If no neighboring sites are available for growth, then randomly 
c     assign a new cell phase counter to the original cell. Else, save  
c     the new coordinates of the new site for the daughter cell.
c
      if (prodir.eq.0) then 
         groran = randmlc(iseed)
         do 105 i=1,part
            if (groran.ge.incr(i).and.groran.lt.incr(i+1)) then
               gronum=i
               goto 107
            end if
 105     continue
 107     x(xx,yy,zz)=int(x(xx,yy,zz)/100)*100+istart/dt-1+gronum+10         
c           
      else
         if (onedim .eq. 'x') then
            if (prodir .eq. 1) then
               procol=xpos
               prorow=yy
               proz=zz
            else if (prodir .eq. 2 .and. yy .lt. npy) then
               procol=xx
               prorow=yy+1
               proz=zz
            else if (prodir .eq. 3) then
               procol=xneg
               prorow=yy
               proz=zz
            else if (prodir .eq. 4 .and. yy .gt. 1) then
               procol=xx
               prorow=yy-1
               proz=zz
            else if (prodir .eq. 5 .and. zz .lt. npz) then
               procol=xx
               prorow=yy
               proz=zz+1
            else if (prodir .eq. 6 .and. zz .gt. 1) then
               procol=xx
               prorow=yy
               proz=zz-1
            end if
         else if (onedim .eq. 'z') then
            if (prodir .eq. 1 .and. xx .lt. npx) then
               procol=xx+1
               prorow=yy
               proz=zz
            else if (prodir .eq. 2 .and. yy .lt. npy) then
               procol=xx
               prorow=yy+1
               proz=zz  
            else if (prodir .eq. 3 .and. xx .gt. 1) then
               procol=xx-1
               prorow=yy
               proz=zz 
            else if (prodir .eq. 4 .and. yy .gt. 1) then
               procol=xx
               prorow=yy-1
               proz=zz
            else if (prodir .eq. 5) then
               procol=xx
               prorow=yy
               proz=zpos
            else if (prodir .eq. 6) then
               procol=xx
               prorow=yy
               proz=zneg
            end if   
         else if (onedim .eq. 'y') then
            if (prodir .eq. 1 .and. xx .lt. npx) then
               procol=xx+1
               prorow=yy
               proz=zz
            else if (prodir .eq. 2) then
               procol=xx
               prorow=ypos
               proz=zz
            else if (prodir .eq. 3 .and. xx .gt. 1) then
               procol=xx-1
               prorow=yy
               proz=zz
            else if (prodir .eq. 4) then
               procol=xx
               prorow=yneg
               proz=zz
            else if (prodir .eq. 5 .and. zz .lt. npz) then
               procol=xx
               prorow=yy
               proz=zz+1
            else if (prodir .eq. 6 .and. zz .gt. 1) then
               procol=xx
               prorow=yy
               proz=zz-1
            end if   
         end if
c
c     Randomly assign a new phase counter to the mother cell after
c     giving birth to another cell.
c
         groran = randmlc(iseed)
         do 200 i=1,part
            if (groran.ge.incr(i).and.groran.lt.incr(i+1)) then
               gronum=i
               goto 210
            end if
 200     continue
c     
 210     x(xx,yy,zz)=int(x(xx,yy,zz)/100)*100+istart/dt-1+gronum+10
c
c     Increase the total number of cells by one. Then, randomly choose 
c     a new persistence and phase change counters for the new born cell. 
c     If the randomly picked direction index is equal to the stationary 
c     state, then wait there for two time steps; and RETURN.
c
         ncells=ncells+1
         rand_i = randmlc(iseed)
         idir=int(rand_i*7)
         if (idir.eq.0) then
            idirset=nwait0*100
         else
            idirset=idir*1000+nwait*100
         end if
         groran = randmlc(iseed)
         do 220 i=1,part
            if (groran.ge.incr(i).and.groran.lt.incr(i+1)) then
               gronum=i
               goto 230
            end if
 220     continue
 230     igroset=istart/dt-1+gronum+10
         x(procol,prorow,proz)=idirset+igroset
c
      end if
c      
      return
      end
