c
c     Cell motion on the local slab (serial moveft3d of p1-sweep-v1.3,
c     7-digit state: direction x 10^7 + counter x 10^4 + phase), with the
c     slab faces of the MPI code (Paper 4, 2026):
c     * the z-neighbours of the face layers are the ghost layers 0 and
c       npz+1 (faces of the neighbouring slabs, or 9999 = wall at the
c       ends of the global array), so z needs no bounds checks;
c     * a cell that moves into a ghost site crosses to the neighbouring
c       slab: its new state is put in s5 (up) or s6 (down) and sent by
c       xchg; it is also written into the ghost copy so that later cells
c       of this slab see the site as occupied;
c     * collision state 7 (CA_COLL_H > 0): when the cell that is hit lies
c       in a ghost layer, the hit is flagged in h5 / h6 and applied by the
c       neighbouring rank (xchg), with the same rule as in the serial code.
c     With P = 1 the ghost layers are walls and the routine draws the same
c     random numbers in the same order as the serial code.
c
      subroutine moveft3d(x,y,count,xx,yy,zz,npx,npy,npz,ntot,rowmat,
     1     colmat,xymat,pix,num,s5,s6,h5,h6,ipart,ireset)
      implicit    none
      integer*4   ntot,count,stat
      integer*4   npx,npy,npz,nwait0,nwait
      integer*4   x(npx,npy,0:npz+1),y(npx,npy,0:npz+1)
      integer*4   s5(npx,npy),s6(npx,npy),h5(npx,npy),h6(npx,npy)
      integer*4   i,ii,jj,kk,rest,nrow,ncol,nxy
      integer*4   rowmat(npy),colmat(npx),xymat(npz)
      integer*4   predir,nexdir,v(6),newst
      integer*4   ncells,xx(ntot),yy(ntot),zz(ntot)
      integer*4   num, num_coll
      real*8      pix
      logical     turn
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
      integer*4   ipart,ireset
      logical     inner
      integer*8   iseed
      common /p1opt/ adhq,adhmode,randage,wslab
      common /list13/ iseed
      common /list1/ ncells,nwait0,nwait
      common /list16/ num_coll
c
      if (ireset.eq.1) then
         count=0
         num=0
         pix=0.0
         num_coll = 0
      end if
c
c     ipart (split exchange, Paper 4): 0 all planes; 1 middle planes
c     3..npz-2 only (their cells cannot reach a face plane); 2 the four
c     planes next to the faces only (1, 2, npz-1, npz)
c
      do 300 kk=1,npz
         nxy=xymat(kk)
         inner = nxy.ge.3 .and. nxy.le.npz-2
         if (ipart.eq.1 .and. .not.inner) goto 300
         if (ipart.eq.2 .and. inner) goto 300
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
                     turn=.false.
                     rest=mod(stat,10000000)
                     if (rest.lt.10000) turn=.true.
c
c     neighbourhood: walls in x and y; in z the ghost layers
c
                     if (ncol.eq.1) v(3)=9999
                     if (ncol.eq.npx) v(1)=9999
                     if (nrow.eq.1) v(4)=9999
                     if (nrow.eq.npy) v(2)=9999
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
                     if (x(ncol,nrow,nxy+1).ne.0) v(5)=9999
                     if (x(ncol,nrow,nxy-1).ne.0) v(6)=9999
c
                     if (turn) then
c     adhesion rule stat (CA_ADH=stat)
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
                        if (predir.eq.7) then
                           call movdir3d(0,v,nexdir)
                        else
                           call movdir3d(predir,v,nexdir)
                        end if
                     else
                        if (predir.eq.0) then
                           nexdir=predir
                        else if (predir.eq.7) then
                           x(ncol,nrow,nxy)=stat-10001
                           nexdir=0
                           goto 200
                        else
                           if (v(predir).eq.0) then
                              nexdir=predir
                           else
c     collision state 7 (CA_COLL_H > 0); the cell hit may be in a ghost layer
                              ib = ncol+idx(predir)
                              jb = nrow+idy(predir)
                              kb = nxy+idz(predir)
                              blocked = .false.
                              if (ib.ge.1 .and. ib.le.npx .and.
     >                            jb.ge.1 .and. jb.le.npy) then
                                 if (x(ib,jb,kb).ne.0 .and.
     >                               x(ib,jb,kb).ne.9999) blocked=.true.
                              end if
                              if (ncoll7.gt.0 .and. blocked) then
                                 x(ncol,nrow,nxy)=70000000 +
     >                                ncoll7*10000 + mod(stat,10000)-1
                                 x(ib,jb,kb)=70000000 + ncoll7*10000 +
     >                                mod(x(ib,jb,kb),10000)
                                 if (kb.ge.1 .and. kb.le.npz) then
                                    if (y(ib,jb,kb).ne.0 .and.
     >                                  y(ib,jb,kb).ne.9999)
     >                                   y(ib,jb,kb)=70000000 +
     >                                   ncoll7*10000 +
     >                                   mod(y(ib,jb,kb),10000)
                                 else if (kb.eq.npz+1) then
                                    h5(ib,jb) = 1
                                    if (s5(ib,jb).ne.0) s5(ib,jb)=
     >                                   x(ib,jb,kb)
                                 else
                                    h6(ib,jb) = 1
                                    if (s6(ib,jb).ne.0) s6(ib,jb)=
     >                                   x(ib,jb,kb)
                                 end if
                              else
                                 x(ncol,nrow,nxy)=x(ncol,nrow,nxy)-10001
                              end if
                              nexdir=0
                              num_coll = num_coll + 1
                              goto 200
                           end if
                        end if
                     end if
c     adhesion rule move (default rule of an adhesive cell line)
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
                     if (nexdir.eq.0) then
                        if (turn) then
c     adhesion rule entry (CA_ADH=entry)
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
                     else
c     move to the free neighbour site in direction nexdir (E N W S U D)
                        if (turn) then
                           newst = nexdir*10000000+nwait*10000+
     1                          mod(stat,10000)-1
                        else
                           newst = nexdir*10000000 +
     1                          mod(stat,10000000)-10001
                        end if
                        ib = ncol+idx(nexdir)
                        jb = nrow+idy(nexdir)
                        kb = nxy+idz(nexdir)
                        x(ib,jb,kb) = newst
                        x(ncol,nrow,nxy) = 0
                        if (kb.eq.npz+1) s5(ib,jb) = newst
                        if (kb.eq.0) s6(ib,jb) = newst
                     end if
 200                 continue
                     if (nexdir.ne.0) pix=pix + 1.0
                  end if
               end if
 220        continue
 250     continue         
 300  continue
      return
      end
