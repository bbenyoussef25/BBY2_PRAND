c
c     This subroutine describes parallel cell division in the case of 
c     fixed boundaries in 3D for each local subarray owned by a node.
c
      subroutine growft3d(x,xg,yg,zg,npx,npy,npz,part,dt,istart,
     1     ntot,sending5,sending6,gmdir)
c
      implicit  none
      include 'mpif.h'
c
      integer   i,j,k,npx,npy,npz,count,ntot
      integer   nwait0,nwait,gronum,part,istart
      integer   idir,idirset,igroset,countg,prodir
      integer   v(6),indbig(6),procol,prorow,proz
      integer   x(npx,npy,0:npz+1),sending5(npx,npy)
      integer   xg(ntot),yg(ntot),zg(ntot)
      integer   ncells,xx,yy,zz,sending6(npx,npy)
      integer   gmdir(npx,npy,0:npz+1)
      integer*8 iseed
c
      integer   myid, nprocs, ierr, stat(MPI_STATUS_SIZE)
      integer   root, mypred, mysucc
c
      real      dt,sumweg,sumwng,incr(90+1)
      real      awg7,awg(6),weighg(6),cutofg(7)
      real*8    randmlc,dice1,dice2,groran,rand_i
c
      common /groparams/ count
      common /divparams/ incr
      common /mpistuff/ myid,nprocs,root,mypred,mysucc
c
      common /list1/ ncells,nwait0,nwait
      common /list11/ awg7
      common /list13/ iseed
      integer*8 ndiv(6),nmig(6)
      common /dircnt/ ndiv,nmig
      common /list15/ awg
c
c     Initializations:
c
      do j=1, npy
         do i=1, npx
            sending5(i, j) = 0
            sending6(i, j) = 0
         end do
      end do
c
      do k=0, npz+1
         do j=1, npy
            do i=1, npx
               gmdir(i,j,k) = 0
            end do
         end do
      end do
c
c     Begin:
c
      do j=1, count
         xx = xg(j)
         yy = yg(j)
         zz = zg(j)
c
c     initially, all neighbors of a cell are equal to zero (empty 
c     neighborhood):1=east; 2=north; 3=west; 4=south; 5=up, and 6=down.
c
         do i=1,6
            v(i)=0
         end do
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
c     
c     Is this an interior cell or a boundary cell?
c     We start with an interior cell:
c                     ----------------
c
            if ((zz .gt. 1 .and. zz .lt. npz) .or.
     >           (myid .eq. 0 .and. zz .lt. npz) .or.
     >           (myid .eq. (nprocs-1) .and. zz .gt. 1)) then
c
c     Continue scanning the neighborhood of this cell.
c
               if (zz.eq.1) then
                  v(6)=9999
               end if
               if (zz.eq.npz) then
                  v(5)=9999
               end if
c     
               if (zz.lt.npz) then
                  if (x(xx,yy,zz+1).ne.0) v(5)=9999
               end if
               if (zz.gt.1) then
                  if (x(xx,yy,zz-1).ne.0) v(6)=9999
               end if
c     
c     count the number of free sites available for growth as well as
c     obtain the sum of their growth probabilities.
c     
               countg=0
               sumweg=0.0
               do i=1,6
                  if (v(i).eq.0) then
                     countg=countg+1
                     indbig(countg)=i
                     weighg(countg)=awg(i)
                     sumweg=sumweg+weighg(countg)
                  end if
               end do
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
                        do i=2,countg
                           cutofg(i)=cutofg(i-1)+weighg(i-1)/sumweg
                        end do
                        cutofg(countg+1)=1.0
                        do i=1,countg
                           if(dice2 .ge. cutofg(i) .and. dice2 .lt. 
     >                          cutofg(i+1)) then
                              prodir=indbig(i)
                              goto 100
                           end if
                        end do
                     else
                        prodir=0
                     end if  
                  else
                     prodir=0
                  end if
               end if
 100           continue
c     
c     If no neighboring sites are available for growth, then randomly 
c     assign a new cell phase counter to the original cell. Else, save  
c     the new coordinates of the new site for the daughter cell.
c     
               if (prodir.gt.0) ndiv(prodir)=ndiv(prodir)+1
               if (prodir.eq.0) then 
                  groran = randmlc(iseed)
                  do i=1,part
                     if (groran .ge. incr(i) .and. groran .lt. 
     >                    incr(i+1)) then
                        gronum=i
                        goto 107
                     end if
                  end do
 107              x(xx,yy,zz) = int(x(xx,yy,zz)/10000)*10000+istart/dt-1 + 
     >                 gronum+10         
c     
               else
                  if (prodir .eq. 1 .and. xx .lt. npx) then
                     procol=xx+1
                     prorow=yy
                     proz=zz
                     gmdir(xx+1,yy,zz) = 1
                  else if (prodir .eq. 2 .and. yy .lt. npy) then
                     procol=xx
                     prorow=yy+1
                     proz=zz
                     gmdir(xx,yy+1,zz) = 2
                  else if (prodir .eq. 3 .and. xx .gt. 1) then
                     procol=xx-1
                     prorow=yy
                     proz=zz
                     gmdir(xx-1,yy,zz) = 3
                  else if (prodir .eq. 4 .and. yy .gt. 1) then
                     procol=xx
                     prorow=yy-1
                     proz=zz
                     gmdir(xx,yy-1,zz) = 4
                  else if (prodir .eq. 5 .and. zz .lt. npz) then
                     procol=xx
                     prorow=yy
                     proz=zz+1
                     gmdir(xx,yy,zz+1) = 5
                  else if (prodir .eq. 6 .and. zz .gt. 1) then
                     procol=xx
                     prorow=yy
                     proz=zz-1
                     gmdir(xx,yy,zz-1) = 6
                  end if
c     
c     Randomly assign a new phase counter to the mother cell after
c     giving birth to another cell.
c     
                  groran = randmlc(iseed)
                  do i=1,part
                     if (groran.ge.incr(i).and.groran.lt.incr(i+1)) then
                        gronum=i
                        goto 210
                     end if
                  end do
c     
 210              x(xx,yy,zz) = int(x(xx,yy,zz)/10000)*10000+istart/dt-1 + 
     >                 gronum+10
c     
c     (Increase the total number of cells by one.) Randomly choose 
c     a new persistence and phase change counters for the new born cell. 
c     If the randomly picked direction index is equal to the stationary 
c     state, then wait there for nwait0 time steps.
c     
                  rand_i = randmlc(iseed)
                  idir=int(rand_i*7)
                  if (idir.eq.0) then
                     idirset=nwait0*10000
                  else
                     idirset=idir*1000000+nwait*10000
                  end if
                  groran = randmlc(iseed)
                  do i=1,part
                     if (groran .ge. incr(i) .and. groran .lt. 
     >                    incr(i+1)) then
                        gronum=i
                        goto 230
                     end if
                  end do
c     
 230              igroset=istart/dt-1+gronum+10
                  x(procol,prorow,proz)=idirset+igroset
               end if
c     
c     We separately deal with the boundary cell:
c                                ----------------
c
            else if ((myid .gt. 0 .and. zz .eq. 1) .or.
     >              (myid .lt. (nprocs-1) .and. zz .eq. npz)) then
c     
c     Complete the scanning of the neighborhood of this boundary cell to
c     see where it cannot grow (i.e., cannot move its daughter cell).
c     
               if (zz.le.npz) then
                  if (x(xx,yy,zz+1).ne.0) v(5)=9999
               end if
               if (zz.ge.1) then
                  if (x(xx,yy,zz-1).ne.0) v(6)=9999
               end if
c     
c     count the number of free sites available for growth as well as
c     obtain the sum of their growth probabilities.
c     
               countg=0
               sumweg=0.0
               do i=1,6
                  if (v(i).eq.0) then
                     countg=countg+1
                     indbig(countg)=i
                     weighg(countg)=awg(i)
                     sumweg=sumweg+weighg(countg)
                  end if
               end do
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
                        do i=2,countg
                           cutofg(i)=cutofg(i-1)+weighg(i-1)/sumweg
                        end do
                        cutofg(countg+1)=1.0
                        do i=1,countg
                           if(dice2 .ge. cutofg(i) .and. dice2 .lt. 
     >                          cutofg(i+1)) then
                              prodir=indbig(i)
                              goto 1000
                           end if
                        end do
                     else
                        prodir=0
                     end if  
                  else
                     prodir=0
                  end if
               end if
c     
 1000          continue
c     
c     If no neighboring sites are available for growth, then randomly 
c     assign a new cell phase counter to the original cell. Else, save  
c     the new coordinates of the new site for the daughter cell.
c     
               if (prodir.gt.0) ndiv(prodir)=ndiv(prodir)+1
               if (prodir.eq.0) then 
                  groran = randmlc(iseed)
                  do i=1,part
                     if (groran .ge. incr(i) .and. groran .lt. 
     >                    incr(i+1)) then
                        gronum=i
                        goto 207
                     end if
                  end do
c     
 207              x(xx,yy,zz)=int(x(xx,yy,zz)/10000)*10000+istart/dt-1 + 
     >                 gronum+10         
c     
               else
                  if (prodir .eq. 1 .and. xx .lt. npx) then
                     procol=xx+1
                     prorow=yy
                     proz=zz
                     gmdir(xx+1,yy,zz) = 1
                  else if (prodir .eq. 2 .and. yy .lt. npy) then
                     procol=xx
                     prorow=yy+1
                     proz=zz
                     gmdir(xx,yy+1,zz) = 2
                  else if (prodir .eq. 3 .and. xx .gt. 1) then
                     procol=xx-1
                     prorow=yy
                     proz=zz
                     gmdir(xx-1,yy,zz) = 3
                  else if (prodir .eq. 4 .and. yy .gt. 1) then
                     procol=xx
                     prorow=yy-1
                     proz=zz
                     gmdir(xx,yy-1,zz) = 4
                  else if (prodir .eq. 5) then
c     
                     procol=xx
                     prorow=yy
                     proz=zz+1
                     gmdir(xx,yy,zz+1) = 5
c     
                  else if (prodir .eq. 6) then
c
                     procol=xx
                     prorow=yy
                     proz=zz-1
                     gmdir(xx,yy,zz-1) = 6
                  end if
c     
c     Randomly assign a new phase counter to the mother cell after
c     giving birth to another cell, while keeping the same direction 
c     index and persistence counter.
c     
                  groran = randmlc(iseed)
                  do i=1,part
                     if (groran .ge. incr(i) .and. groran .lt. 
     >                    incr(i+1)) then
                        gronum=i
                        goto 310
                     end if
                  end do
c     
 310              x(xx,yy,zz) = int(x(xx,yy,zz)/10000)*10000+istart/dt-1 + 
     >                 gronum+10
c     
c     (Increase the total number of cells by one.) Randomly choose 
c     a new persistence and phase change counters for the new born cell. 
c     If the randomly picked direction index is equal to the stationary 
c     state, then wait there for two time steps.
c
c     fix 2026: a face cell dividing inward (up from layer 1, down from
c     layer npz) keeps its daughter in the slab; before, the daughter was
c     also sent to the neighbouring slab, duplicating the cell.
                  if ((prodir .eq. 1 .and. xx .lt. npx) .or.
     1                 (prodir .eq. 2 .and. yy .lt. npy) .or. 
     1                 (prodir .eq. 3 .and. xx .gt. 1) .or.
     1                 (prodir .eq. 4 .and. yy .gt. 1) .or.
     1                 (prodir .eq. 5 .and. zz .lt. npz) .or.
     1                 (prodir .eq. 6 .and. zz .gt. 1)) then
                     rand_i = randmlc(iseed)
                     idir=int(rand_i*7)
                     if (idir.eq.0) then
                        idirset=nwait0*10000
                     else
                        idirset=idir*1000000+nwait*10000
                     end if
                     groran = randmlc(iseed)
                     do i=1,part
                        if (groran .ge. incr(i) .and. groran .lt. 
     1                       incr(i+1)) then
                           gronum=i
                           goto 330
                        end if
                     end do
c     
 330                 igroset=istart/dt-1+gronum+10
                     x(procol,prorow,proz)=idirset+igroset
c     
c
                  else if (prodir .eq. 5) then
                     rand_i = randmlc(iseed)
                     idir=int(rand_i*7)
                     if (idir.eq.0) then
                        idirset=nwait0*10000
                     else
                        idirset=idir*1000000+nwait*10000
                     end if
                     groran = randmlc(iseed)
                     do i=1,part
                        if (groran .ge. incr(i) .and. groran .lt. 
     >                       incr(i+1)) then
                           gronum=i
                           goto 530
                        end if
                     end do
c     
 530                 igroset=istart/dt-1+gronum+10
                     x(procol,prorow,proz)=idirset+igroset
                     sending5(procol,prorow)=idirset+igroset
c     
c     
                  else if (prodir .eq. 6) then
                     rand_i = randmlc(iseed)
                     idir=int(rand_i*7)
                     if (idir.eq.0) then
                        idirset=nwait0*10000
                     else
                        idirset=idir*1000000+nwait*10000
                     end if
                     groran = randmlc(iseed)
                     do i=1,part
                        if (groran .ge. incr(i) .and. groran .lt. 
     >                       incr(i+1)) then
                           gronum=i
                           goto 630
                        end if
                     end do
c     
 630                 igroset=istart/dt-1+gronum+10
                     x(procol,prorow,proz) = idirset+igroset
                     sending6(procol,prorow) = idirset+igroset
                  end if
c
               end if
c     
            end if
c     
         end if
c
      end do
c
      return
      end





