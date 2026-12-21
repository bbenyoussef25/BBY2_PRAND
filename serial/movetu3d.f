c
c     This subroutine describes cell motion in the case of periodic 
c     boundaries in 1 of the 3 dimensions. Masking of sites is 
c     disabled.
c
      subroutine movetu3d(x,y,count,xx,yy,zz,npx,npy,npz,ntot,rowmat,
     1     colmat,xymat,pix,num)
c    
      implicit  none
c
      integer*4 ntot,count,stat,nwait0,nwait
      integer*4 npx,npy,npz,nrow,ncol,nxy
      integer*2 x(npx,npy,npz),y(npx,npy,npz)
      integer*4 i,ii,jj,kk,rest
      integer*4 rowmat(npy),colmat(npx),xymat(npz)
      integer*4 predir,nexdir,v(6)
      integer*4 xpos,ypos,zpos,xneg,yneg,zneg
      integer*4 num,ncells,xx(ntot),yy(ntot),zz(ntot)
      real*8    pix
      logical   turn
      character*1 onedim
      character*2 twodim
c
      common /list1/ ncells,nwait0,nwait
      common /list14/ onedim,twodim
c
c     Initialize the following three variables.
c     
      count=0
      num=0
      pix=0.0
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
                  stat=y(ncol,nrow,nxy)
                  predir=int(stat/1000)
                  num=num+1
                  if (mod(stat,100).lt.11) then
                     count=count+1
                     xx(count)=ncol
                     yy(count)=nrow
                     zz(count)=nxy
                  else  
                     do 30 i=1,6
                        v(i)=0
 30                  continue
c
c     Is persistence counter equal to zero? If so, then the cell is ready to
c     change its direction of motion --> turn = .true.
c
                     turn=.false.
                     rest=mod(stat,1000)
                     if (rest.lt.100) turn=.true.
c
c     Scan the neighborhood of a cell to determine where it can move to.
c
                     if (onedim.eq.'x') then
                        xpos=mod(ncol,npx)+1
                        if (ncol.eq.1) then
                           xneg=npx
                        else
                           xneg=ncol-1
                        end if
                        if (nrow.eq.1) then
                           v(4)=9999
                        end if
                        if (nrow.eq.npy) then
                           v(2)=9999
                        end if
                        if (nxy.eq.1) then
                           v(6)=9999
                        end if
                        if (nxy.eq.npz) then
                           v(5)=9999
                        end if
                        if (x(xpos,nrow,nxy).ne.0)      v(1)=9999
                        if (nrow.lt.npy) then
                           if (x(ncol,nrow+1,nxy).ne.0) v(2)=9999
                        end if
                        if (x(xneg,nrow,nxy).ne.0)      v(3)=9999
                        if (nrow.gt.1) then
                           if (x(ncol,nrow-1,nxy).ne.0) v(4)=9999
                        end if
                        if (nxy.lt.npz) then
                           if (x(ncol,nrow,nxy+1).ne.0) v(5)=9999
                        end if
                        if (nxy.gt.1) then
                           if (x(ncol,nrow,nxy-1).ne.0) v(6)=9999
                        end if
c 
                    else if (onedim.eq.'z') then
                        zpos=mod(nxy,npz)+1
                        if (nxy.eq.1) then
                           zneg=npz
                        else
                           zneg=nxy-1
                        end if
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
                        if (x(ncol,nrow,zpos).ne.0)     v(5)=9999
                        if (x(ncol,nrow,zneg).ne.0)     v(6)=9999
c
                     else if (onedim.eq.'y') then
                        ypos=mod(nrow,npy)+1
                        if (nrow.eq.1) then
                           yneg=npy
                        else
                           yneg=nrow-1
                        end if
                        if (nxy.eq.1) then
                           v(6)=9999
                        end if
                        if (nxy.eq.npz) then
                           v(5)=9999
                        end if
                        if (ncol.eq.1) then
                           v(3)=9999
                        end if
                        if (ncol.eq.npx) then
                           v(1)=9999
                        end if
                        if (ncol.lt.npx) then
                           if (x(ncol+1,nrow,nxy).ne.0) v(1)=9999
                        end if
                        if (x(ncol,ypos,nxy).ne.0)      v(2)=9999
                        if (ncol.gt.1) then
                           if (x(ncol-1,nrow,nxy).ne.0) v(3)=9999
                        end if
                        if (x(ncol,yneg,nxy).ne.0)      v(4)=9999
                        if (nxy.lt.npz) then
                           if (x(ncol,nrow,nxy+1).ne.0) v(5)=9999
                        end if
                        if (nxy.gt.1) then
                           if (x(ncol,nrow,nxy-1).ne.0) v(6)=9999
                        end if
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
                     else
                        if (predir.eq.0) then
                           nexdir=predir
                        else
                           if (v(predir).eq.0) then
                              nexdir=predir
                           else
                              x(ncol,nrow,nxy)=x(ncol,nrow,nxy)-101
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
                           x(ncol,nrow,nxy)=nwait0*100+mod(stat,100)-1         
                        else
                           x(ncol,nrow,nxy)=mod(stat,1000)-101
                        end if
c
c     Depending on the next direction of cell motion, we change the 
c     state of the cell accordingly. The directions are: East, North, 
c     West, South, Up, and down respectively.
c
                     else
                        if (onedim.eq.'x') then
                           if(nexdir.eq.1) then
                              if (turn) then
                                 x(xpos,nrow,nxy)=1000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(xpos,nrow,nxy)=1000+mod(stat,1000)
     1                                -101              
                                 x(ncol,nrow,nxy)=0
                              end if
c     
                           else if(nexdir.eq.2.and.nrow.lt.npy) then
                              if (turn) then
                                 x(ncol,nrow+1,nxy)=2000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(ncol,nrow+1,nxy)=2000+mod(stat,1000)        
     1                                -101     
                                 x(ncol,nrow,nxy)=0
                              end if
c
                           else if(nexdir.eq.3) then
                              if (turn) then
                                 x(xneg,nrow,nxy)=3000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(xneg,nrow,nxy)=3000+mod(stat,1000)
     1                                -101
                                 x(ncol,nrow,nxy)=0
                              end if 
c     
                           else if(nexdir.eq.4.and.nrow.gt.1) then
                              if (turn) then
                                 x(ncol,nrow-1,nxy)=4000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(ncol,nrow-1,nxy)=4000+mod(stat,1000)
     1                                -101
                                 x(ncol,nrow,nxy)=0
                              end if
c     
                           else if(nexdir.eq.5.and.nxy.lt.npz) then
                              if (turn) then
                                 x(ncol,nrow,nxy+1)=5000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(ncol,nrow,nxy+1)=5000 + 
     1                                mod(stat,1000)-101
                                 x(ncol,nrow,nxy)=0
                              end if
c     
                           else if(nexdir.eq.6.and.nxy.gt.1) then
                              if (turn) then
                                 x(ncol,nrow,nxy-1)=6000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(ncol,nrow,nxy-1)=6000 + 
     1                                mod(stat,1000)-101
                                 x(ncol,nrow,nxy)=0
                              end if
                           end if
c
                        else if(onedim.eq.'z') then         
                           if(nexdir.eq.1.and.ncol.lt.npx) then
                              if (turn) then
                                 x(ncol+1,nrow,nxy)=1000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(ncol+1,nrow,nxy)=1000+mod(stat,1000)        
     1                                -101              
                                 x(ncol,nrow,nxy)=0
                              end if
c     
                           else if(nexdir.eq.2.and.nrow.lt.npy) then
                              if (turn) then
                                 x(ncol,nrow+1,nxy)=2000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(ncol,nrow+1,nxy)=2000 + 
     1                                mod(stat,1000)-101
                                 x(ncol,nrow,nxy)=0
                              end if
c        
                           else if(nexdir.eq.3.and.ncol.gt.1) then
                              if (turn) then
                                 x(ncol-1,nrow,nxy)=3000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(ncol-1,nrow,nxy)=3000+mod(stat,1000)        
     1                                -101
                                 x(ncol,nrow,nxy)=0
                              end if 
c        
                           else if(nexdir.eq.4.and.nrow.gt.1) then
                              if (turn) then
                                 x(ncol,nrow-1,nxy)=4000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(ncol,nrow-1,nxy)=4000 + 
     1                                mod(stat,1000)-101
                                 x(ncol,nrow,nxy)=0
                              end if
c      
                           else if(nexdir.eq.5) then
                              if (turn) then
                                 x(ncol,nrow,zpos)=5000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(ncol,nrow,zpos)=5000 + 
     1                                mod(stat,1000)-101
                                 x(ncol,nrow,nxy)=0
                              end if
c     
                           else if(nexdir.eq.6) then
                              if (turn) then
                                 x(ncol,nrow,zneg)=6000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(ncol,nrow,zneg)=6000 + 
     1                                mod(stat,1000)-101
                                 x(ncol,nrow,nxy)=0
                              end if
                           end if 
c     
                        else if(onedim.eq.'y') then        
                           if(nexdir.eq.1.and.ncol.lt.npx) then
                              if (turn) then
                                 x(ncol+1,nrow,nxy)=1000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(ncol+1,nrow,nxy)=1000 + 
     1                                mod(stat,1000)-101          
                                 x(ncol,nrow,nxy)=0
                              end if
c     
                           else if(nexdir.eq.2) then
                              if (turn) then
                                 x(ncol,ypos,nxy)=2000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(ncol,ypos,nxy)=2000 + 
     1                                mod(stat,1000)-101
                                 x(ncol,nrow,nxy)=0
                              end if
c     
                           else if(nexdir.eq.3.and.ncol.gt.1) then
                              if (turn) then
                                 x(ncol-1,nrow,nxy)=3000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(ncol-1,nrow,nxy)=3000 + 
     1                                mod(stat,1000)-101
                                 x(ncol,nrow,nxy)=0
                              end if 
c     
                           else if(nexdir.eq.4) then
                              if (turn) then
                                 x(ncol,yneg,nxy)=4000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(ncol,yneg,nxy)=4000 + 
     1                                mod(stat,1000)-101
                                 x(ncol,nrow,nxy)=0
                              end if 
c     
                           else if(nexdir.eq.5.and.nxy.lt.npz) then
                              if (turn) then
                                 x(ncol,nrow,nxy+1)=5000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(ncol,nrow,nxy+1)=5000 + 
     1                                mod(stat,1000)-101
                                 x(ncol,nrow,nxy)=0
                              end if
c     
                           else if(nexdir.eq.6.and.nxy.gt.1) then
                              if (turn) then
                                 x(ncol,nrow,nxy-1)=6000+nwait*100+
     1                                mod(stat,100)-1
                                 x(ncol,nrow,nxy)=0
                              else
                                 x(ncol,nrow,nxy-1)=6000 + 
     1                                mod(stat,1000)-101
                                 x(ncol,nrow,nxy)=0
                              end if
                           end if
                        end if
                     end if
c
c     Increment the number of cells, that did not proliferate, by one, 
c     then compute the distance covered after the cell has moved or not.
c
 200                 continue
                     if (nexdir.eq.0) then
                        pix=pix+0.0
                     else
                        pix=pix+1.0
                     end if      
                  end if
               end if
 220        continue
 250     continue         
 300  continue
c
      return
      end
