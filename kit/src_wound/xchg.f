c
c     Boundary protocol of the slab decomposition (alternating roles, as
c     in the November 2026 MPI growth code), extended for the wound model
c     (Paper 4, 2026) with a third plane that carries collision hits.
c
c     In every step the ranks take two roles, role = mod(myid+iter,2), so
c     that neighbouring slabs always have opposite roles:
c       role 0 ("first"):  computes its moves (or divisions), sends the
c                          cells that cross a slab face, its updated face
c                          layer and its collision hits to both
c                          neighbours, then receives theirs;
c       role 1 ("second"): first receives the crossers, faces and hits of
c                          its neighbours, then computes and sends.
c     A crossing cell always finds its target site empty, so no cell is
c     lost or duplicated and no extra random numbers are drawn. A hit
c     flag puts the face cell that was hit into the collision state 7,
c     x = 7*10^7 + ncoll7*10^4 + phase, in both copies x and y, as the
c     serial code does for a cell hit inside the array; the cell is
c     always still there when the flag arrives.
c
c     mode 0: send then receive (first role)
c     mode 1: receive only      (second role, before computing)
c     mode 2: send only         (second role, after computing)
c
      subroutine xchg(x,y,s5,s6,h5,h6,npx,npy,npz,mode)
      implicit none
      include 'mpif.h'
      integer npx,npy,npz,mode
      integer x(npx,npy,0:npz+1),y(npx,npy,0:npz+1)
      integer s5(npx,npy),s6(npx,npy),h5(npx,npy),h6(npx,npy)
      integer, allocatable, save :: bup(:,:,:),bdn(:,:,:),
     >     rfp(:,:,:),rfs(:,:,:)
      integer i,j,n,ierr,nr
      integer req(4),sts(MPI_STATUS_SIZE,4)
      integer myid,nprocs,root,mypred,mysucc
      integer ncoll,ncoll7
      common /mpistuff/ myid,nprocs,root,mypred,mysucc
      common /xcoll/ ncoll
      common /p1coll/ ncoll7
c
      if (.not. allocated(bup)) then
         allocate(bup(npx,npy,3),bdn(npx,npy,3),rfp(npx,npy,3),
     >        rfs(npx,npy,3))
      end if
      n = 3*npx*npy
      nr = 0
      if (mode .le. 1) then
         call MPI_IRECV(rfp,n,MPI_INTEGER,mypred,21,MPI_COMM_WORLD,
     >        req(1),ierr)
         call MPI_IRECV(rfs,n,MPI_INTEGER,mysucc,22,MPI_COMM_WORLD,
     >        req(2),ierr)
         nr = 2
      end if
      if (mode .ne. 1) then
         do j=1,npy
            do i=1,npx
               bup(i,j,1) = s5(i,j)
               bup(i,j,2) = x(i,j,npz)
               bup(i,j,3) = h5(i,j)
               bdn(i,j,1) = s6(i,j)
               bdn(i,j,2) = x(i,j,1)
               bdn(i,j,3) = h6(i,j)
            end do
         end do
         call MPI_ISEND(bup,n,MPI_INTEGER,mysucc,21,MPI_COMM_WORLD,
     >        req(nr+1),ierr)
         call MPI_ISEND(bdn,n,MPI_INTEGER,mypred,22,MPI_COMM_WORLD,
     >        req(nr+2),ierr)
         nr = nr + 2
      end if
      call MPI_WAITALL(nr,req,sts,ierr)
      if (mode .eq. 2) return
c
c     insert the crossers, apply the hits, refresh the ghost layers
c
      if (mypred .ne. MPI_PROC_NULL) then
         do j=1,npy
            do i=1,npx
               if (rfp(i,j,1) .ne. 0) then
                  if (x(i,j,1) .eq. 0) then
                     x(i,j,1) = rfp(i,j,1)
                  else
                     ncoll = ncoll + 1
                  end if
               end if
               if (rfp(i,j,3) .ne. 0) call hit7(x(i,j,1),y(i,j,1))
               x(i,j,0) = rfp(i,j,2)
            end do
         end do
      end if
      if (mysucc .ne. MPI_PROC_NULL) then
         do j=1,npy
            do i=1,npx
               if (rfs(i,j,1) .ne. 0) then
                  if (x(i,j,npz) .eq. 0) then
                     x(i,j,npz) = rfs(i,j,1)
                  else
                     ncoll = ncoll + 1
                  end if
               end if
               if (rfs(i,j,3) .ne. 0) call hit7(x(i,j,npz),y(i,j,npz))
               x(i,j,npz+1) = rfs(i,j,2)
            end do
         end do
      end if
      return
      end
c
      subroutine hit7(xs,ys)
      implicit none
      integer xs,ys,ncoll7
      common /p1coll/ ncoll7
      if (xs.ne.0 .and. xs.ne.9999) xs = 70000000 + ncoll7*10000 +
     >     mod(xs,10000)
      if (ys.ne.0 .and. ys.ne.9999) ys = 70000000 + ncoll7*10000 +
     >     mod(ys,10000)
      return
      end
c
c     Exchange of the face layers: x(.,.,0) and x(.,.,npz+1) receive the
c     current faces of the predecessor and the successor (walls, 9999,
c     stay at the two ends of the global array).
c
      subroutine faceex(x,npx,npy,npz)
      implicit none
      include 'mpif.h'
      integer npx,npy,npz
      integer x(npx,npy,0:npz+1)
      integer, allocatable, save :: fup(:,:),fdn(:,:),gp(:,:),gs(:,:)
      integer i,j,n,ierr,req(4),sts(MPI_STATUS_SIZE,4)
      integer myid,nprocs,root,mypred,mysucc
      common /mpistuff/ myid,nprocs,root,mypred,mysucc
      if (.not. allocated(fup)) then
         allocate(fup(npx,npy),fdn(npx,npy),gp(npx,npy),gs(npx,npy))
      end if
      n = npx*npy
      do j=1,npy
         do i=1,npx
            fup(i,j) = x(i,j,npz)
            fdn(i,j) = x(i,j,1)
         end do
      end do
      call MPI_IRECV(gp,n,MPI_INTEGER,mypred,23,MPI_COMM_WORLD,
     >     req(1),ierr)
      call MPI_IRECV(gs,n,MPI_INTEGER,mysucc,24,MPI_COMM_WORLD,
     >     req(2),ierr)
      call MPI_ISEND(fup,n,MPI_INTEGER,mysucc,23,MPI_COMM_WORLD,
     >     req(3),ierr)
      call MPI_ISEND(fdn,n,MPI_INTEGER,mypred,24,MPI_COMM_WORLD,
     >     req(4),ierr)
      call MPI_WAITALL(4,req,sts,ierr)
      if (mypred .ne. MPI_PROC_NULL) then
         do j=1,npy
            do i=1,npx
               x(i,j,0) = gp(i,j)
            end do
         end do
      end if
      if (mysucc .ne. MPI_PROC_NULL) then
         do j=1,npy
            do i=1,npx
               x(i,j,npz+1) = gs(i,j)
            end do
         end do
      end if
      return
      end
c
c     Split exchange (Paper 4, November 2026). The alternating protocol
c     above makes every rank idle while its neighbours compute. With the
c     split protocol a rank updates the planes next to its faces (1, 2,
c     npz-1, npz) and its middle planes (3..npz-2) separately: cells of the
c     middle planes cannot reach a face plane, so they can be updated
c     while the neighbours' crossers are still on their way.
c       first role:  post receives; faces part; start sends;
c                    middle part; finish receives (insert); finish sends
c       second role: post receives; middle part; finish receives
c                    (insert); faces part; start sends; finish sends
c     A crossing cell still always finds its target site empty, because
c     the face planes of the first role do not change after its sends
c     start and those of the second role are updated only after its
c     receives are complete. Needs npz >= 5 (at least one middle plane).
c
c     xs: 1 post receives, 2 pack and start sends, 3 finish receives and
c     insert, 4 finish sends
c
      subroutine xsplit(x,y,s5,s6,h5,h6,npx,npy,npz,xs)
      implicit none
      include 'mpif.h'
      integer npx,npy,npz,xs
      integer x(npx,npy,0:npz+1),y(npx,npy,0:npz+1)
      integer s5(npx,npy),s6(npx,npy),h5(npx,npy),h6(npx,npy)
      integer, allocatable, save :: bup(:,:,:),bdn(:,:,:),
     >     rfp(:,:,:),rfs(:,:,:)
      integer, save :: rreq(2),sreq(2)
      integer i,j,n,ierr
      integer sts(MPI_STATUS_SIZE,2)
      integer myid,nprocs,root,mypred,mysucc
      integer ncoll
      common /mpistuff/ myid,nprocs,root,mypred,mysucc
      common /xcoll/ ncoll
      if (.not. allocated(bup)) then
         allocate(bup(npx,npy,3),bdn(npx,npy,3),rfp(npx,npy,3),
     >        rfs(npx,npy,3))
      end if
      n = 3*npx*npy
      if (xs .eq. 1) then
         call MPI_IRECV(rfp,n,MPI_INTEGER,mypred,31,MPI_COMM_WORLD,
     >        rreq(1),ierr)
         call MPI_IRECV(rfs,n,MPI_INTEGER,mysucc,32,MPI_COMM_WORLD,
     >        rreq(2),ierr)
      else if (xs .eq. 2) then
         do j=1,npy
            do i=1,npx
               bup(i,j,1) = s5(i,j)
               bup(i,j,2) = x(i,j,npz)
               bup(i,j,3) = h5(i,j)
               bdn(i,j,1) = s6(i,j)
               bdn(i,j,2) = x(i,j,1)
               bdn(i,j,3) = h6(i,j)
            end do
         end do
         call MPI_ISEND(bup,n,MPI_INTEGER,mysucc,31,MPI_COMM_WORLD,
     >        sreq(1),ierr)
         call MPI_ISEND(bdn,n,MPI_INTEGER,mypred,32,MPI_COMM_WORLD,
     >        sreq(2),ierr)
      else if (xs .eq. 3) then
         call MPI_WAITALL(2,rreq,sts,ierr)
         if (mypred .ne. MPI_PROC_NULL) then
            do j=1,npy
               do i=1,npx
                  if (rfp(i,j,1) .ne. 0) then
                     if (x(i,j,1) .eq. 0) then
                        x(i,j,1) = rfp(i,j,1)
                     else
                        ncoll = ncoll + 1
                     end if
                  end if
                  if (rfp(i,j,3) .ne. 0) call hit7(x(i,j,1),y(i,j,1))
                  x(i,j,0) = rfp(i,j,2)
               end do
            end do
         end if
         if (mysucc .ne. MPI_PROC_NULL) then
            do j=1,npy
               do i=1,npx
                  if (rfs(i,j,1) .ne. 0) then
                     if (x(i,j,npz) .eq. 0) then
                        x(i,j,npz) = rfs(i,j,1)
                     else
                        ncoll = ncoll + 1
                     end if
                  end if
                  if (rfs(i,j,3) .ne. 0)
     >                 call hit7(x(i,j,npz),y(i,j,npz))
                  x(i,j,npz+1) = rfs(i,j,2)
               end do
            end do
         end if
      else
         call MPI_WAITALL(2,sreq,sts,ierr)
      end if
      return
      end
