c
c     This subroutine describes cell division in the case of fixed 
c     boundaries in 3D (it accommodates a 7-digit state):
c
      subroutine growft3d(x,xx,yy,zz,incr,npx,npy,npz,part,dt,istart)
c
      implicit  none
c
      integer*4 i,npx,npy,npz
      integer*4 nwait0,nwait,gronum,part,istart
      integer*4 idir,idirset,igroset,countg,prodir
      integer*4 v(6),indbig(6),procol,prorow,proz
      integer*4 x(npx,npy,npz)
      integer*4 ncells,xx,yy,zz
      integer*8 iseed
      real*4    dt
      real*8    rand_i,awg7
      real*8    awg(6),weighg(6),cutofg(7)
      real*8    randmlc,dice1,dice2,groran
      integer*4 igrodraw
      real*8    sumweg,sumwng,incr(part+1)
c
      common /list1/ ncells,nwait0,nwait
      common /list11/ awg7
      common /list13/ iseed
      common /list15/ awg
      logical nodiv
      common /woundf/ nodiv
c
c     initially, all neighbors of a cell are equal to zero (empty 
c     neighborhood):1=east; 2=north; 3=west; 4=south; 5=up, and 6=down.
c
      do 10 i=1,6
         v(i)=0
 10   continue
c
c     Scan the neighborhood of a cell (an occupied site) to see where a 
c     cell cannot grow (i.e., cannot move its daughter cell).
c
      if (x(xx,yy,zz).ne.9999.and.x(xx,yy,zz).ne.0) then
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
         if (zz.eq.1) then
            v(6)=9999
         end if
         if (zz.eq.npz) then
            v(5)=9999
         end if
c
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
         if (zz.lt.npz) then
            if (x(xx,yy,zz+1).ne.0) v(5)=9999
         end if
         if (zz.gt.1) then
            if (x(xx,yy,zz-1).ne.0) v(6)=9999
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
c     wound test: division switched off (migration-only runs)
      if (nodiv) prodir = 0
c
c     If no neighboring sites are available for growth, then randomly 
c     assign a new cell phase counter to the original cell. Else, save  
c     the new coordinates of the new site for the daughter cell.
c
      if (prodir.eq.0) then 
c     2026: division time drawn by igrodraw (histogram or shifted exp.)
         x(xx,yy,zz)=int(x(xx,yy,zz)/10000)*10000 + igrodraw(incr,part)
c           
      else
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
         else if (prodir .eq. 5 .and. zz .lt. npz) then
            procol=xx
            prorow=yy
            proz=zz+1
         else if (prodir .eq. 6 .and. zz .gt. 1) then
            procol=xx
            prorow=yy
            proz=zz-1
         end if
c
c     Randomly assign a new phase counter to the mother cell after
c     giving birth to another cell.
c
         x(xx,yy,zz)=int(x(xx,yy,zz)/10000)*10000 + igrodraw(incr,part)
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
            idirset=nwait0*10000
         else
            idirset=idir*10000000+nwait*10000
         end if
         igroset=igrodraw(incr,part)
         x(procol,prorow,proz)=idirset+igroset
c     2026: mother and daughter are cells born after seeding (orgtrack)
         call org_born(xx,yy,zz)
         call org_born(procol,prorow,proz)
c
      end if
c      
      return
      end
