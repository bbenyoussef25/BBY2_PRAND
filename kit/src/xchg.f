c
c     Boundary protocol of the slab decomposition (after ref. 13).
c
c     In every step the ranks take two roles that alternate with the
c     step number, role = mod(myid+iter,2), so that neighbouring slabs
c     always have opposite roles:
c       role 0 ("first"):  computes its moves (or divisions) at once,
c                          sends the cells that cross a slab face, with
c                          its updated face layers, to both neighbours,
c                          then receives and inserts their crossers;
c       role 1 ("second"): first receives and inserts the crossers of
c                          its neighbours and their updated faces, then
c                          computes its own moves and sends its crossers.
c     A first-role rank targets only sites that are empty in its
c     ghost copy of the neighbour's face, and that face is unchanged
c     until the crossers are inserted; a second-role rank sees the
c     neighbour's updated face.  A crossing cell therefore always finds
c     its target site empty: no cell is lost, duplicated or displaced,
c     and no extra random numbers are drawn.  Swapping the roles every
c     step removes the bias that a fixed order would give.  ncoll
c     counts insertions into occupied sites (always 0; kept as a check).
c
c     mode 0: send then receive (first role)
c     mode 1: receive only      (second role, before computing)
c     mode 2: send only         (second role, after computing)
c
      subroutine xchg(x,s5,s6,npx,npy,npz,mode)
      implicit none
      include 'mpif.h'
      integer npx,npy,npz,mode
      integer x(npx,npy,0:npz+1),s5(npx,npy),s6(npx,npy)
      integer bup(npx,npy,2),bdn(npx,npy,2)
      integer rfp(npx,npy,2),rfs(npx,npy,2)
      integer i,j,n,ierr,nr
      integer req(4),sts(MPI_STATUS_SIZE,4)
      integer myid,nprocs,root,mypred,mysucc
      integer ncoll
      common /mpistuff/ myid,nprocs,root,mypred,mysucc
      common /xcoll/ ncoll
c
      n = 2*npx*npy
      nr = 0
      if (mode .le. 1) then
c        rfp: message from the predecessor (travelling up, tag 21)
c        rfs: message from the successor (travelling down, tag 22)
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
               bdn(i,j,1) = s6(i,j)
               bdn(i,j,2) = x(i,j,1)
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
c     Insert the crossers and refresh the ghost layers:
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
               x(i,j,npz+1) = rfs(i,j,2)
            end do
         end do
      end if
      return
      end
c
c     Exchange of the face layers: x(.,.,0) and x(.,.,npz+1) receive the
c     current faces of the predecessor and the successor.
c
      subroutine faceex(x,npx,npy,npz)
      implicit none
      include 'mpif.h'
      integer npx,npy,npz
      integer x(npx,npy,0:npz+1)
      integer fup(npx,npy),fdn(npx,npy),gp(npx,npy),gs(npx,npy)
      integer i,j,n,ierr,req(4),sts(MPI_STATUS_SIZE,4)
      integer myid,nprocs,root,mypred,mysucc
      common /mpistuff/ myid,nprocs,root,mypred,mysucc
c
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
