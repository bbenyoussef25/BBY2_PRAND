c
c     This subroutine describes parallel cell motion in the case of 
c     fixed boundaries in 3 dimensions for each local subarray owned 
c     by a node.
c
      subroutine moveft3d(x,y,xx,yy,zz,npx,npy,npz,ntot,rowmat,colmat,
     >     xymat,sending5,sending6,gmdir)
c    
      implicit    none
      include 'mpif.h'
      integer*8 ndiv(6),nmig(6)
      common /dircnt/ ndiv,nmig
c
      integer     ntot,count,c_stat,marked
      integer     npx,npy,npz,nwait0,nwait
      integer     x(npx,npy,0:npz+1),y(npx,npy,0:npz+1)
      integer     i,ii,jj,kk,rest,nrow,ncol,nxy
      integer     rowmat(npy),colmat(npx),xymat(npz)
      integer     predir,nexdir,v(6)
      integer     ncells,xx(ntot),yy(ntot),zz(ntot)
      integer     sending5(npx,npy),sending6(npx,npy)
      integer     gmdir(npx,npy,0:npz+1)
c
      integer     myid, nprocs, ierr, stat(MPI_STATUS_SIZE)
      integer     root, mypred, mysucc
c
      real        pix
      logical     turn
c
      common /mpistuff/ myid,nprocs,root,mypred,mysucc
c
      common /groparams/ count
      common /spdparams2/ pix
c
      common /list1/ ncells,nwait0,nwait
c
c     Initializations:
c     
      count=0
      pix=0.0
c
      do jj=1, npy
         do ii=1, npx
            sending5(ii, jj) = 0
            sending6(ii, jj) = 0
         end do
      end do
c
      do kk=0, npz+1
         do jj=1, npy
            do ii=1, npx
               gmdir(ii,jj,kk) = 0
            end do
         end do
      end do
c
c     Obtain the state information (direction index, etc.) of an occupied 
c     site and see whether it is ready for division or not. If not ready
c     to divide, the cell can move if possible.
c
      do 300 kk=1,npz
         nxy=xymat(kk)
         do 250 jj=1,npy
            nrow=rowmat(jj)
            do 220 ii=1,npx
               ncol=colmat(ii)
               if(y(ncol,nrow,nxy) .ne. 0 .and. y(ncol,nrow,nxy) 
     1              .ne. 9999) then
                  c_stat=y(ncol,nrow,nxy)
                  predir=int(c_stat/1000000)
                  if (mod(c_stat,10000).lt.11) then
                     count=count+1
                     xx(count)=ncol
                     yy(count)=nrow
                     zz(count)=nxy
                  else 
                     do i=1,6
                        v(i)=0
                     end do
c
c     Is persistence counter equal to zero? If so, then the cell is 
c     ready to change its direction of motion --> turn = .true.
c
                     turn=.false.
                     rest=mod(c_stat,1000000)
                     if (rest.lt.10000) turn=.true.
c
c     Scan the neighborhood of a cell to determine where it can move to
c
                     if (ncol.eq.1) then
                        v(3)=9999
                     end if
                     if (ncol.eq.npx) then
                        v(1)=9999
                     end if
                     if (nrow.eq.1) then 
                        v(4)=9999
                     end if
                     if (nrow.eq.npy) then
                        v(2)=9999
                     end if
c
                     if (ncol.lt.npx) then
                        if (x(ncol+1,nrow,nxy).ne.0) v(1)=9999
                     end if
                     if (nrow.lt.npy) then
                        if (x(ncol,nrow+1,nxy).ne.0) v(2)=9999
                     end if
                     if (ncol.gt.1) then
                        if (x(ncol-1,nrow,nxy).ne.0) v(3)=9999
                     end if
                     if (nrow.gt.1) then
                        if (x(ncol,nrow-1,nxy).ne.0) v(4)=9999
                     end if
c
c                    Is this an interior cell or a boundary cell?
c                    We start with an interior cell:
c                                    ----------
c
                     if ((nxy .gt. 1 .and. nxy .lt. npz) .or.
     >                    (myid .eq. 0 .and. nxy .lt. npz) .or.
     >                    (myid .eq. (nprocs-1) .and. nxy .gt. 1)) then
c 
c                    Complete scanning the neighborhood of this cell.
c    
                        if (nxy.eq.1) then
                           v(6)=9999
                        end if
                        if (nxy.eq.npz) then
                           v(5)=9999
                        end if
c
                        if (nxy.lt.npz) then
                           if (x(ncol,nrow,nxy+1).ne.0) v(5)=9999
                        end if
                        if (nxy.gt.1) then
                           if (x(ncol,nrow,nxy-1).ne.0) v(6)=9999
                        end if
c     
c     Call the direction change routine if turn is true. Else, the cell 
c     either enters the stationary state, continue to move in the same 
c     direction (if that is allowed), or remains where it is (completely 
c     surrounded by other cells) while decrementing the persistence and 
c     cell phase counters.
c
                        if (turn) then
                           call movdir3d(predir,v,nexdir)
                           if (nexdir.gt.0) nmig(nexdir)=nmig(nexdir)+1
                        else
                           if (predir.eq.0) then
                              nexdir=predir
                           else
                              if (v(predir).eq.0) then
                                 nexdir=predir
                              else
                                 x(ncol,nrow,nxy)=x(ncol,nrow,nxy)-10001
                                 nexdir=0
                                 goto 200
                              end if
                           end if
                        end if
c     
c     Make the cell wait 1 hour (2 time steps) if it enters the stationary 
c     state. Else decrement the persistence and cell phase counters by 1.
c
                        if (nexdir.eq.0) then
                           if (turn) then
                              x(ncol,nrow,nxy) = nwait0 * 10000 + 
     1                             mod(c_stat,10000) - 1         
                           else
                              x(ncol,nrow,nxy)=mod(c_stat,1000000)-10001
                           end if
c
c     Depending on the next direction of cell motion, we change the 
c     state of the cell accordingly. The directions are: East, North, 
c     West, South, Up, and down respectively.
c
                        else if(nexdir.eq.1.and.ncol.lt.npx) then
                           gmdir(ncol+1,nrow,nxy) = 1
                           if (turn) then
                              x(ncol+1,nrow,nxy)=1000000+nwait*10000+
     1                             mod(c_stat,10000)-1
                              x(ncol,nrow,nxy)=0
                           else
                              x(ncol+1,nrow,nxy) = 1000000 + 
     1                             mod(c_stat,1000000) - 10001          
                              x(ncol,nrow,nxy)=0
                           end if
c
                        else if(nexdir.eq.2.and.nrow.lt.npy) then
                           gmdir(ncol,nrow+1,nxy) = 2
                           if (turn) then
                              x(ncol,nrow+1,nxy)=2000000+nwait*10000+
     1                             mod(c_stat,10000)-1
                              x(ncol,nrow,nxy)=0
                           else
                              x(ncol,nrow+1,nxy) = 2000000 + 
     1                             mod(c_stat,1000000) - 10001
                              x(ncol,nrow,nxy)=0
                           end if
c     
                        else if(nexdir.eq.3.and.ncol.gt.1) then
                           gmdir(ncol-1,nrow,nxy) = 3
                           if (turn) then
                              x(ncol-1,nrow,nxy)=3000000+nwait*10000+
     1                             mod(c_stat,10000)-1
                              x(ncol,nrow,nxy)=0
                           else
                              x(ncol-1,nrow,nxy) = 3000000 + 
     1                             mod(c_stat,1000000) - 10001
                              x(ncol,nrow,nxy)=0
                           end if 
c
                        else if(nexdir.eq.4.and.nrow.gt.1) then
                           gmdir(ncol,nrow-1,nxy) = 4 
                           if (turn) then
                              x(ncol,nrow-1,nxy)=4000000+nwait*10000+
     1                             mod(c_stat,10000)-1
                              x(ncol,nrow,nxy)=0
                           else
                              x(ncol,nrow-1,nxy) = 4000000 + 
     1                             mod(c_stat,1000000) - 10001
                              x(ncol,nrow,nxy)=0
                           end if
c     
                        else if(nexdir.eq.5.and.nxy.lt.npz) then
                           gmdir(ncol,nrow,nxy+1) = 5
c
                           if (turn) then
                              x(ncol,nrow,nxy+1)=5000000+nwait*10000+
     1                             mod(c_stat,10000)-1
                              x(ncol,nrow,nxy)=0
                           else
                              x(ncol,nrow,nxy+1) = 5000000 + 
     1                             mod(c_stat,1000000) - 10001
                              x(ncol,nrow,nxy)=0
                           end if
c     
                        else if(nexdir.eq.6.and.nxy.gt.1) then
                           gmdir(ncol,nrow,nxy-1) = 6
                           if (turn) then
                              x(ncol,nrow,nxy-1)=6000000+nwait*10000+
     1                             mod(c_stat,10000)-1
                              x(ncol,nrow,nxy)=0
                           else
                              x(ncol,nrow,nxy-1) = 6000000 + 
     1                             mod(c_stat,1000000) - 10001
                              x(ncol,nrow,nxy)=0
                           end if
                        end if
c
c     Compute the distance covered after the cell has moved or not.
c
 200                    continue
                        if (nexdir.eq.0) then
                           pix=pix + 0.0
                        else
                           pix=pix + 1.0
                        end if      
c
c                    We now process the cells on the boundary:
c                                                   ----------
c
                     else if ((myid .gt. 0 .and. nxy .eq. 1) .or.
     >                       (myid .lt. (nprocs-1) .and. nxy .eq. npz)) 
     >                       then
c
c                    Complete scanning the neighborhood of this cell.
c
                        if (nxy.le.npz) then
                           if (x(ncol,nrow,nxy+1).ne.0) v(5)=9999
                        end if
                        if (nxy.ge.1) then
                           if (x(ncol,nrow,nxy-1).ne.0) v(6)=9999
                        end if
c     
c     Call the direction change routine if turn is true. Else, the cell 
c     either enters the stationary state, continue to move in the same 
c     direction (if that is allowed), or remains where it is (completely 
c     surrounded by other cells) while decrementing the persistence and 
c     cell phase counters.
c
                        if (turn) then
                           call movdir3d(predir,v,nexdir)
                           if (nexdir.gt.0) nmig(nexdir)=nmig(nexdir)+1
                        else
                           if (predir.eq.0) then
                              nexdir=predir
                           else
                              if (v(predir).eq.0) then
                                 nexdir=predir
                              else
                                 x(ncol,nrow,nxy)=x(ncol,nrow,nxy)-10001
                                 nexdir=0
                                 goto 201
                              end if
                           end if
                        end if
c     
c     Make the cell wait 1 hour (2 time steps) if it enters the stationary 
c     state. Else decrement the persistence and cell phase counters by 1.
c
                        if (nexdir.eq.0) then
                           if (turn) then
                              x(ncol,nrow,nxy) = nwait0 * 10000 + 
     1                             mod(c_stat,10000) - 1         
                           else
                              x(ncol,nrow,nxy)=mod(c_stat,1000000)-10001
                           end if
c     
c     Depending on the next direction of cell motion, we change the 
c     state of the cell accordingly. The directions are: East (1), 
c     North (2), West (3), South (4), Up (5), and Down (6), respectively.
c     
                        else if(nexdir.eq.1.and.ncol.lt.npx) then
                           gmdir(ncol+1,nrow,nxy) = 1
                           if (turn) then
                              x(ncol+1,nrow,nxy)=1000000+nwait*10000+
     1                             mod(c_stat,10000)-1
                              x(ncol,nrow,nxy)=0
                           else
                              x(ncol+1,nrow,nxy) = 1000000 + 
     1                             mod(c_stat,1000000) - 10001          
                              x(ncol,nrow,nxy)=0
                           end if
c     
                        else if(nexdir.eq.2.and.nrow.lt.npy) then
                           gmdir(ncol,nrow+1,nxy) = 2
                           if (turn) then
                              x(ncol,nrow+1,nxy)=2000000+nwait*10000+
     1                             mod(c_stat,10000)-1
                              x(ncol,nrow,nxy)=0
                           else
                              x(ncol,nrow+1,nxy) = 2000000 + 
     1                             mod(c_stat,1000000) - 10001
                              x(ncol,nrow,nxy)=0
                           end if
c     
                        else if(nexdir.eq.3.and.ncol.gt.1) then
                           gmdir(ncol-1,nrow,nxy) = 3
                           if (turn) then
                              x(ncol-1,nrow,nxy)=3000000+nwait*10000+
     1                             mod(c_stat,10000)-1
                              x(ncol,nrow,nxy)=0
                           else
                              x(ncol-1,nrow,nxy) = 3000000 + 
     1                             mod(c_stat,1000000) - 10001
                              x(ncol,nrow,nxy)=0
                           end if 
c     
                        else if(nexdir.eq.4.and.nrow.gt.1) then
                           gmdir(ncol,nrow-1,nxy) = 4
                           if (turn) then
                              x(ncol,nrow-1,nxy)=4000000+nwait*10000+
     1                             mod(c_stat,10000)-1
                              x(ncol,nrow,nxy)=0
                           else
                              x(ncol,nrow-1,nxy) = 4000000 + 
     1                             mod(c_stat,1000000) - 10001
                              x(ncol,nrow,nxy)=0
                           end if
c     
c     fix 2026: inward z-moves of face cells (stay inside the slab);
c     previously these matched no branch and the cell froze in place.
                        else if(nexdir.eq.5.and.nxy.lt.npz) then
                           gmdir(ncol,nrow,nxy+1) = 5
c
                           if (turn) then
                              x(ncol,nrow,nxy+1)=5000000+nwait*10000+
     1                             mod(c_stat,10000)-1
                              x(ncol,nrow,nxy)=0
                           else
                              x(ncol,nrow,nxy+1) = 5000000 + 
     1                             mod(c_stat,1000000) - 10001
                              x(ncol,nrow,nxy)=0
                           end if
c     
                        else if(nexdir.eq.6.and.nxy.gt.1) then
                           gmdir(ncol,nrow,nxy-1) = 6
                           if (turn) then
                              x(ncol,nrow,nxy-1)=6000000+nwait*10000+
     1                             mod(c_stat,10000)-1
                              x(ncol,nrow,nxy)=0
                           else
                              x(ncol,nrow,nxy-1) = 6000000 + 
     1                             mod(c_stat,1000000) - 10001
                              x(ncol,nrow,nxy)=0
                           end if
                        else if(nexdir.eq.5.and.nxy.eq.npz) then
                           gmdir(ncol,nrow,nxy+1) = 5
c     
                           if (turn) then
                              sending5(ncol,nrow) = 5000000+nwait*10000 + 
     1                             mod(c_stat,10000)-1
                              x(ncol,nrow,nxy+1) = 5000000 + nwait*10000 + 
     1                             mod(c_stat,10000)-1
                              x(ncol,nrow,nxy) = 0
                           else
                              sending5(ncol,nrow) = 5000000 + 
     1                             mod(c_stat,1000000) - 10001
                              x(ncol,nrow,nxy+1) = 5000000 + 
     1                             mod(c_stat,1000000) - 10001
                              x(ncol,nrow,nxy) = 0
                           end if
c     
                        else if(nexdir.eq.6.and.nxy.eq.1) then
                           gmdir(ncol,nrow,nxy-1) = 6
c
                           if (turn) then
                              sending6(ncol,nrow) = 6000000+nwait*10000 +
     1                             mod(c_stat,10000)-1
                              x(ncol,nrow,nxy-1) = 6000000 + nwait*10000 + 
     1                             mod(c_stat,10000)-1
                              x(ncol,nrow,nxy) = 0
                           else
                              sending6(ncol,nrow) = 6000000 + 
     1                             mod(c_stat,1000000) - 10001
                              x(ncol,nrow,nxy-1) = 6000000 + 
     1                             mod(c_stat,1000000) - 10001
                              x(ncol,nrow,nxy) = 0
                           end if
c     
                        end if
c     
c     Compute the distance covered whether the cell has moved or not.
c     Remember that the motion, if it took place, originated from 
c     the current node, and so we update the distance here (accordingly).
c     
 201                    continue
                        if (nexdir.eq.0) then
                           pix=pix + 0.0
                        else
                           pix=pix + 1.0
                        end if      
                     end if
                  end if
c     
               end if
c     
 220        continue
 250     continue         
 300  continue
c     
      return
      end
