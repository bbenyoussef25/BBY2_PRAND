c
c     This subroutine describes cell motion in the case of fixed boundaries
c     in 3 dimensions (this routine accommodates a 7-digit state: 1 
c     leftmost for the direction index, the next 2 digits represent the
c     persistence counter, and the rest the cell phase counter)
c
      subroutine moveft3d(x,y,count,xx,yy,zz,npx,npy,npz,ntot,rowmat,
     1     colmat,xymat,pix,num)
c    
      implicit    none
c
      integer*4   ntot,count,stat
      integer*4   npx,npy,npz,nwait0,nwait
      integer*4   x(npx,npy,npz),y(npx,npy,npz)
      integer*4   i,ii,jj,kk,rest,nrow,ncol,nxy
      integer*4   rowmat(npy),colmat(npx),xymat(npz)
      integer*4   predir,nexdir,v(6)
      integer*4   ncells,xx(ntot),yy(ntot),zz(ntot)
      integer*4   num, num_coll
      real*8      pix
      logical     turn
c     2026 (Paper 1): cell-cell adhesion of stationary (state-0) cells
      real*8      adhq,uadh,pdet,randmlc
      integer*4   adhmode,nnb,iwait
      logical     randage,wslab,anyfree,detach
      integer*4   idx(6),idy(6),idz(6),ib,jb,kb,ncoll7
      logical     blocked
      common /p1coll/ ncoll7
      data idx /1,0,-1,0,0,0/
      data idy /0,1,0,-1,0,0/
      data idz /0,0,0,0,1,-1/
      integer*8   num_held
      common /p1held/ num_held
      integer*8   iseed
      common /p1opt/ adhq,adhmode,randage,wslab
      common /list13/ iseed
c
      common /list1/ ncells,nwait0,nwait
      common /list16/ num_coll
c
c     Initialize the following:
c     
      count=0
      num=0
      pix=0.0
      num_coll = 0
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
                  predir=int(stat/10000000)
                  num = num + 1
                  if (mod(stat,10000).lt.11) then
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
                     rest=mod(stat,10000000)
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
                     if (nxy.eq.1) then
                        v(6)=9999
                     end if
                     if (nxy.eq.npz) then
                        v(5)=9999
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
c
c     2026, adhesion option (b) (CA_ADH=b): a stationary cell whose
c     pause has ended detaches only with probability (1-q)**n, where n
c     is the number of occupied neighbour sites, recounted every step;
c     otherwise it stays stationary for one more step. One extra draw,
c     made only when q > 0 and a neighbour site is free. q = 0 gives
c     the original rule.
c
                        if (predir.eq.0 .and. adhmode.eq.2 .and.
     >                       adhq.gt.0.0d0) then
                           anyfree = .false.
                           do i=1,6
                              if (v(i).eq.0) anyfree = .true.
                           end do
                           if (anyfree) then
                              call nbcount(x,npx,npy,npz,ncol,nrow,
     >                             nxy,nnb)
                              pdet = (1.0d0-adhq)**nnb
                              uadh = randmlc(iseed)
                              if (uadh .ge. pdet) then
                                 x(ncol,nrow,nxy)=mod(stat,10000)-1
                                 nexdir=0
                                 goto 200
                              end if
                           end if
                        end if
c     2026: a cell leaving the collision state 7 picks any free site
                        if (predir.eq.7) then
                           call movdir3d(0,v,nexdir)
                        else
                           call movdir3d(predir,v,nexdir)
                        end if
                     else
                        if (predir.eq.0) then
                           nexdir=predir
                        else if (predir.eq.7) then
c     2026: collision state 7: stay, both counters run down
                           x(ncol,nrow,nxy)=stat-10001
                           nexdir=0
                           goto 200
                        else
                           if (v(predir).eq.0) then
                              nexdir=predir
                           else
c     2026, collision state 7 (Cheng et al. 2006; CA_COLL_H = E(T7) > 0):
c     a cell whose next site is occupied by another cell stops for E(T7)
c     in state 7, and so does the cell it hit; when E(T7) has passed
c     each moves to a randomly chosen free site. With E(T7) = 0 (default) the original rule: the
c     cell keeps its direction and its persistence counter runs down.
                              ib = ncol+idx(predir)
                              jb = nrow+idy(predir)
                              kb = nxy+idz(predir)
                              blocked = .false.
                              if (ib.ge.1 .and. ib.le.npx .and.
     >                            jb.ge.1 .and. jb.le.npy .and.
     >                            kb.ge.1 .and. kb.le.npz) then
                                 if (x(ib,jb,kb).ne.0 .and.
     >                               x(ib,jb,kb).ne.9999) blocked=.true.
                              end if
                              if (ncoll7.gt.0 .and. blocked) then
                                 x(ncol,nrow,nxy)=70000000 +
     >                                ncoll7*10000 + mod(stat,10000)-1
c     the cell that was hit also enters (or restarts) state 7, as in
c     Cheng et al. (2006); its phase counter is kept. Both copies are set
c     so that the state holds whether or not it has been processed in
c     this step.
                                 x(ib,jb,kb)=70000000 + ncoll7*10000 +
     >                                mod(x(ib,jb,kb),10000)
                                 if (y(ib,jb,kb).ne.0 .and.
     >                               y(ib,jb,kb).ne.9999)
     >                                y(ib,jb,kb)=70000000 +
     >                                ncoll7*10000 +
     >                                mod(y(ib,jb,kb),10000)
                              else
                                 x(ncol,nrow,nxy)=x(ncol,nrow,nxy)-10001
                              end if
                              nexdir=0
                              num_coll = num_coll + 1
                              goto 200
                           end if
                        end if
                     end if
c
c     2026, adhesion of an adhesive cell line (rule 'move', the default):
c     before any move into a free site, by a moving cell or by a
c     stationary cell starting to move, the cell must detach from its
c     neighbours (adhere3d). If it does not, it stays where it is for this
c     step: it keeps the direction it was going to take, and its
c     persistence and phase counters run on (a cell that was turning
c     takes the new direction and a new persistence count).
c
                     if (nexdir.ne.0 .and. adhmode.eq.3 .and.
     >                    adhq.gt.0.0d0) then
                        call adhere3d(x,npx,npy,npz,ncol,nrow,nxy,
     >                       adhq,detach)
                        if (.not. detach) then
                           if (turn) then
                              x(ncol,nrow,nxy)=nexdir*10000000 +
     >                             nwait*10000 + mod(stat,10000)-1
                           else
                              x(ncol,nrow,nxy)=stat-10001
                           end if
                           num_held = num_held + 1
                           nexdir=0
                           goto 200
                        end if
                     end if
c     
c     Make the cell wait 1 hour (2 time steps) if it enters the stationary 
c     state. Else decrement the persistence and cell phase counters by 1.
c
                     if (nexdir.eq.0) then
                        if (turn) then
c
c     2026, adhesion option (a) (CA_ADH=a): the pause set on entering the
c     stationary state is nwait0 + nint((1-q)**(-n) - 1) steps, n counted
c     once, at entry (the same mean extra wait as option (b) at fixed n);
c     at most 999 steps (three-digit counter). q = 0: the original rule.
c
                           iwait = nwait0
                           if (adhmode.eq.1 .and. adhq.gt.0.0d0) then
                              call nbcount(x,npx,npy,npz,ncol,nrow,
     >                             nxy,nnb)
                              iwait = nwait0 + nint((1.0d0-adhq)**
     >                             (-nnb) - 1.0d0)
                              if (iwait .gt. 999) iwait = 999
                           end if
                           x(ncol,nrow,nxy)=iwait*10000 + 
     >                          mod(stat,10000)-1         
                        else
                           x(ncol,nrow,nxy)=mod(stat,10000000)-10001
                        end if
c
c     Depending on the next direction of cell motion, we change the 
c     state of the cell accordingly. The directions are: East, North, 
c     West, South, Up, and down respectively.
c
                     else if(nexdir.eq.1.and.ncol.lt.npx) then
                        if (turn) then
                           x(ncol+1,nrow,nxy)=10000000+nwait*10000+
     1                          mod(stat,10000)-1
                           x(ncol,nrow,nxy)=0
                        else
                           x(ncol+1,nrow,nxy) = 10000000 + 
     1                          mod(stat,10000000)-10001          
                           x(ncol,nrow,nxy)=0
                        end if
c
                     else if(nexdir.eq.2.and.nrow.lt.npy) then
                        if (turn) then
                           x(ncol,nrow+1,nxy)=20000000+nwait*10000+
     1                          mod(stat,10000)-1
                           x(ncol,nrow,nxy)=0
                        else
                           x(ncol,nrow+1,nxy) = 20000000 + 
     1                          mod(stat,10000000)-10001
                           x(ncol,nrow,nxy)=0
                        end if
c     
                     else if(nexdir.eq.3.and.ncol.gt.1) then
                        if (turn) then
                           x(ncol-1,nrow,nxy)=30000000+nwait*10000+
     1                          mod(stat,10000)-1
                           x(ncol,nrow,nxy)=0
                        else
                           x(ncol-1,nrow,nxy)=30000000 + 
     1                          mod(stat,10000000)-10001
                           x(ncol,nrow,nxy)=0
                        end if 
c
                     else if(nexdir.eq.4.and.nrow.gt.1) then
                        if (turn) then
                           x(ncol,nrow-1,nxy)=40000000+nwait*10000+
     1                          mod(stat,10000)-1
                           x(ncol,nrow,nxy)=0
                        else
                           x(ncol,nrow-1,nxy)=40000000 + 
     1                          mod(stat,10000000)-10001
                           x(ncol,nrow,nxy)=0
                        end if
c
                     else if(nexdir.eq.5.and.nxy.lt.npz) then
                        if (turn) then
                           x(ncol,nrow,nxy+1)=50000000+nwait*10000+
     1                          mod(stat,10000)-1
                           x(ncol,nrow,nxy)=0
                        else
                           x(ncol,nrow,nxy+1)=50000000 + 
     1                          mod(stat,10000000)-10001
                           x(ncol,nrow,nxy)=0
                        end if
c
                     else if(nexdir.eq.6.and.nxy.gt.1) then
                        if (turn) then
                           x(ncol,nrow,nxy-1)=60000000+nwait*10000+
     1                          mod(stat,10000)-1
                           x(ncol,nrow,nxy)=0
                        else
                           x(ncol,nrow,nxy-1)=60000000 + 
     1                          mod(stat,10000000)-10001
                           x(ncol,nrow,nxy)=0
                        end if
                     end if
c     2026: the origin flag (orgtrack.f90) moves with the cell
                     if (nexdir.ge.1 .and. x(ncol,nrow,nxy).eq.0) then
                        call org_move(ncol,nrow,nxy,
     >                       ncol+idx(nexdir),nrow+idy(nexdir),
     >                       nxy+idz(nexdir))
                     end if
c
c     Increment the number of cells, that did not proliferate, by one, 
c     then compute the distance covered after the cell has moved or not.
c
 200                 continue
                     if (nexdir.eq.0) then
                        pix=pix + 0.0
                     else
                        pix=pix + 1.0
                     end if      
                  end if
               end if
 220        continue
 250     continue         
 300  continue
c
      return
      end
c
c     2026: number of occupied neighbour sites (6-neighbourhood) of site
c     (i,j,k); masked sites (9999) and the array boundary do not count.
c
      subroutine nbcount(x,npx,npy,npz,i,j,k,n)
      implicit none
      integer*4 npx,npy,npz,i,j,k,n
      integer*4 x(npx,npy,npz)
      n = 0
      if (i.lt.npx) then
         if (x(i+1,j,k).ne.0 .and. x(i+1,j,k).ne.9999) n = n + 1
      end if
      if (i.gt.1) then
         if (x(i-1,j,k).ne.0 .and. x(i-1,j,k).ne.9999) n = n + 1
      end if
      if (j.lt.npy) then
         if (x(i,j+1,k).ne.0 .and. x(i,j+1,k).ne.9999) n = n + 1
      end if
      if (j.gt.1) then
         if (x(i,j-1,k).ne.0 .and. x(i,j-1,k).ne.9999) n = n + 1
      end if
      if (k.lt.npz) then
         if (x(i,j,k+1).ne.0 .and. x(i,j,k+1).ne.9999) n = n + 1
      end if
      if (k.gt.1) then
         if (x(i,j,k-1).ne.0 .and. x(i,j,k-1).ne.9999) n = n + 1
      end if
      return
      end
c
c     2026: number of empty neighbour sites (6-neighbourhood) of site
c     (i,j,k); walls (array boundary) and masked sites (9999) are not
c     empty.
c
      subroutine emcount(x,npx,npy,npz,i,j,k,n)
      implicit none
      integer*4 npx,npy,npz,i,j,k,n
      integer*4 x(npx,npy,npz)
      n = 0
      if (i.lt.npx) then
         if (x(i+1,j,k).eq.0) n = n + 1
      end if
      if (i.gt.1) then
         if (x(i-1,j,k).eq.0) n = n + 1
      end if
      if (j.lt.npy) then
         if (x(i,j+1,k).eq.0) n = n + 1
      end if
      if (j.gt.1) then
         if (x(i,j-1,k).eq.0) n = n + 1
      end if
      if (k.lt.npz) then
         if (x(i,j,k+1).eq.0) n = n + 1
      end if
      if (k.gt.1) then
         if (x(i,j,k-1).eq.0) n = n + 1
      end if
      return
      end
