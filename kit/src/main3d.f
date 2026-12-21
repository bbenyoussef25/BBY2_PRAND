c     
c     This is the main program that simulates mammalian cell proliferation 
c     and migration in parallel using a 3-dimensional model of cellular 
c     automata: each cell occupies one cubic site. This is the parallel 
c     code using Fortran77 and the Message Passing Interface (MPI) based 
c     on a SLAB decomposition technique where the initial seeding 
c     distribution can be:
c                         1) Random and uniform.
c                         2) Cylindrical (full cylinder).
c                         3) Cylindrical (empty cylinder surrounded by 
c                                         cells).
c
c     This parallel program runs on the IBM SP2.
c
c     2026 revision: cell states use the 7-digit encoding of the serial
c     code (dir*10**6 + persistence*10**4 + phase), and cells that cross
c     a slab face are exchanged with the alternating even/odd protocol
c     of xchg.f, which replaces the collision routines lresmocol,
c     lresmocol2, grorescol and grorescol2 (see README.md).
c     ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
c
      program main3d
c
      implicit  none
      include 'mpif.h'
      integer   part,istart,iend,nstep
      integer   npx,npy,npz,np3,npxy,ntot
      real      dt
c
*     Input Parameters (see also file: cell3d.data)
c
      parameter (dt=0.2,istart=12,iend=30)
      parameter (part=int(iend/dt-istart/dt))
c
c     Thus, part = int(150.0-60.0) = 90 (dt = 0.2 h). If part is changed,
c     incr(90+1) must be changed in crl3d, ecl3d, spr3d and growft3d
c     as well.
c
*     The values of the three dimensions of the cellular array:
c
      include 'size.inc'
*     The total number of computational sites:
      parameter (ntot=npx*npy*npz)
*     The maximum number of simulation steps:
      parameter (nstep=3000)

*     Other Variables:

      integer   iflag,cell_count
      integer   cx,cy,rad,st_height,end_height
      integer   nwait0,nwait
c
      integer   x(npx,npy,0:npz+1),y(npx,npy,0:npz+1)
      integer   x5(npx,npy), x6(npx,npy)
      integer   y5(npx,npy), y6(npx,npy)
      integer   sending5(npx, npy),sending6(npx, npy)
      integer   receiving5(npx, npy),receiving6(npx, npy)
      integer   gmdir(npx,npy,0:npz+1),ipick
      integer   sncount5,sncount6,mlcount5,mlcount6
      integer   rncount5,rncount6,glcount5,glcount6
c
      integer   i,j,xx(ntot),yy(ntot),zz(ntot)
      integer   k,l,mostep,fac,iter,final
      integer   pt_mark(npx),rowmat(npy),colmat(npx),xymat(npz)
      integer   cir,height,nph
      integer   num,ncells,count,mntot,sum_num
      integer   ntotseed
      integer   irole,ncoll,ncollt
      common /xcoll/ ncoll
      integer*8 iseed, icrng, a, m, a_to_p, power_mod
      parameter (a = 62089911, m = 2147483647)
c
      integer   myid, nprocs, ierr, stat(MPI_STATUS_SIZE)
      integer   root, mypred, mysucc, req(4)
      integer   ztype, statuses(MPI_STATUS_SIZE,4)
      integer   disp(npy), blocklen(npy)
c
      real      his1,his2,his3,conf,d_ay
c
      real      incr(part+1),cover,wgro(part),tot_cover
      real      aw7,awg(6),awg7,pix,sum_pix,avgpix
      real*8    randmlc
      integer   maxiter
      character*16 envmax
c
      double precision exe_time1, exe_time2
      double precision comm_time, comm_time1, comm_time2, wait_time
c
      logical   motion,mask,full
      character*1 onedim,TAB
      character*2 twodim
      character*4 surface
      character*6 shape
c
*     COMMON Data Blocks:
c
      common /groparams/ count
      common /divparams/ incr
      common /spdparams1/ num
      common /spdparams2/ pix
c
      common /list1/ ncells,nwait0,nwait
      common /list2/ motion,mask
      common /list3/ shape,surface
      common /list4/ cir
      common /list5/ height
      common /list7/ his1,his2,his3,conf
      common /list8/ fac
      common /list9/ icrng
      common /list10/ aw7
      common /list11/ awg7
      common /list12/ st_height,end_height
      common /list13/ iseed
      common /list14/ onedim,twodim
      common /list15/ awg
      common /list16/ a_to_p
c
      common /mpistuff/ myid,nprocs,root,mypred,mysucc
c
      call MPI_INIT(ierr)
      call MPI_COMM_SIZE(MPI_COMM_WORLD, nprocs, ierr)
      call MPI_COMM_RANK(MPI_COMM_WORLD, myid, ierr)
c
c     node zero is the root node (needed for collective comm. and
c     reduction operations).
c
      root = 0
c     The face protocol (xchg.f) needs two distinct faces per slab:
      if (nprocs .gt. 1 .and. npz .lt. 2) then
         if (myid .eq. 0) write(6,*) 'NPZ must be at least 2 when P > 1'
         call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
      end if
      np3 = npz * nprocs
      npxy = npx * npy
      comm_time = 0.0d0
c     2026 (Paper 4): CA_MAXSTEPS caps the number of steps (benchmarks)
      maxiter = 50000
      call get_environment_variable('CA_MAXSTEPS', envmax)
      if (len_trim(envmax) .gt. 0) read(envmax,*) maxiter
      wait_time = 0.0d0
c
      if (myid .eq. 0) then
         write(6,804) npx,npy,np3,nprocs
 804     FORMAT(' ','This is the parallel simulation with a ',/,I4,
     1        ' by',I4,' by',I4,' 3D global cellular array on ',I3,/,
     1        ' processors using the SLAB decomposition:',/)
      end if
c
c     Read program parameters from file "cell3d.data".
c
      open(unit=15,FILE='cell3d.data',STATUS='OLD')
      read(15,*) conf
      read(15,*) mask
      read(15,806) shape
 806  format(A6)
      read(15,*) cir
      read(15,*) st_height
      read(15,*) end_height
      read(15,*) ncells
c
c     Balanced seeding: ncells in cell3d.data is the TOTAL number of
c     seed cells (as in the serial code).  Rank r (0..nprocs-1) seeds
c     ntotseed/nprocs cells in its own slab, and the last
c     mod(ntotseed,nprocs) ranks one more (e.g. 210 cells on 16 ranks:
c     ranks 0-13 seed 13 cells, ranks 14-15 seed 14 cells).
c
      ntotseed = ncells
      ncells = ntotseed/nprocs
      if (myid .ge. nprocs-mod(ntotseed,nprocs)) ncells = ncells+1
      read(15,*) nwait
      read(15,*) nwait0
      read(15,*) fac
      read(15,*) his1
      read(15,*) his2
      read(15,*) his3
      read(15,*) awg7
      read(15,*) aw7
      read(15,*) awg(1)
      read(15,*) awg(2)
      read(15,*) awg(3)
      read(15,*) awg(4)
      read(15,*) awg(5)
      read(15,*) awg(6)
      read(15,*) motion
      read(15,807) surface
 807  format(A4)
      read(15,808) onedim
 808  format(A1)
      read(15,809) twodim
 809  format(A2)
      rewind 15
c
c     Initialize the 2 copies of the cellular array to zero (empty):
c     x(,,) is used as a scratch array, y(,,) is obtained from previous 
c     simulation step.
c
      do 15 k=1,npz
         do 10 j=1,npy
            do 5 i=1,npx
               x(i,j,k)=0
               y(i,j,k)=0
 5          continue
 10      continue
 15   continue
c
c     If part of the cellular domain is masked (eg: in case of growth and 
c     motion within a cylinder.), then perform the neccessary masking
c     of the sites of the array.
c
      if (mask) then
         cx=(npx+1)/2
         cy=(npy+1)/2
         rad=(npy-1)/2
         do 8 k=1,npz
            do 7 j=1,npy
               do 6 i=1,npx
                  if (((i-cx)**2+(j-cy)**2).ge.rad**2) then
                     x(i,j,k)=9999
                     y(i,j,k)=9999
                  end if
 6             continue
 7          continue
 8       continue
      end if
c     
c     Distribute the division times of endothelial cells over
c     the array: wgro.
c
      nph=part/3
      do 12 i=1,nph
         wgro(i)=his1/nph
 12   continue
      do 14 i=nph+1,2*nph
         wgro(i)=his2/nph
 14   continue
      do 16 i=(2*nph)+1,part
         wgro(i)=his3/nph
 16   continue
c
c     Then, obtain and implement a discrete probability distribution
c     function of the above division times, that is given by:
c     incr(1:part+1).
c
      incr(1)=0.0
      do 18 i=2,part
         incr(i)=incr(i-1)+wgro(i-1)
 18   continue
      incr(part+1)=1.0
c
c     Start the timing of this program by calling the following function: 
c
      exe_time1 = MPI_WTIME()
c
c     Compute A^(NPROCS) mod (M), then start the parallel pseudorandom 
c     number generator.
c
      a_to_p = power_mod(a, nprocs, m)
      call randmze(iseed)

c     Depending on the shape of initial seeding density of cells, call
c     the corresponding subroutine to implement this initial seeding.
c     (note: 'cylder' mean cylindrical seeding, 'sparse' means random
c     uniform seeding, and the last is an empty cylinder surrounded by 
c     cells.)
c
      if (shape.eq.'cylder') then  
         call crl3d(x,y,npx,npy,npz,part,dt,istart)    
      else if (shape.eq.'sparse') then
         call spr3d(x,y,npx,npy,npz,part,dt,istart)
      else
         call ecl3d(x,y,npx,npy,npz,part,dt,istart)
      end if                                                             
c
c     In case of masking or not masking, we need to compute the total 
c     number of sites in the cellular array that are not masked (ie,
c     total number of available computational sites).  This is
c     for the purpose of being able to compute the coverage percentage,
c     and other simulation parameters.
c
      if (mask) then
         mntot=0
         do 37 k=1,npz
            do 35 j=1,npy
               do 33 i=1,npx
                  if (x(i,j,k).ne.9999) mntot=mntot+1
 33            continue
 35         continue
 37      continue
      else
         mntot=ntot
      end if
c
c     Compute, then return the value of total coverage to every node
c     and add to total communication time.
c
      comm_time1 = MPI_WTIME()
      CALL MPI_ALLREDUCE(ncells, cell_count, 1, MPI_INTEGER, 
     >        MPI_SUM, MPI_COMM_WORLD, ierr)
      comm_time2 = MPI_WTIME()
      comm_time = comm_time + (comm_time2 - comm_time1)
c
      if (mask) then
         tot_cover = float(cell_count)/float(mntot*nprocs)
      else
         tot_cover = float(cell_count)/float(ntot*nprocs)
      end if
c
*     Before simulation starts, we have:
c
      iter = 0
      d_ay = 0.0
      full = .false.
c     
c     We then map the slabs to nodes using the natural ordering:
c     we assume a virtual node topology of a linear array along the
c     z-axis. Thus, we get the predecessor (neighbor below) and successor 
c     (neighbor above) of this node.
c
      if (myid .eq. 0) then
         mypred = MPI_PROC_NULL
      else
         mypred = mod(myid+nprocs-1, nprocs)
      end if
c     
      if (myid .eq. nprocs-1) then
         mysucc = MPI_PROC_NULL
      else
         mysucc = mod(myid+1, nprocs)
      end if
c
c     To be able to communicate an entire 2D array at once, we need to
c     create a new data type. To do so, we compute the start and size 
c     of each row (keeping in mind that mapping in memory is done in
c     a column-major ordering):
c
      do i=1, npy
         disp(i) = npx * (i-1)
         blocklen(i) = npx
      end do
c
c     Create a new type to enable coalescing of data to be communicated:
c
      CALL MPI_TYPE_INDEXED(npy, blocklen, disp, MPI_INTEGER,
     >     ztype, ierr)
      CALL MPI_TYPE_COMMIT(ztype, ierr)
c
c     This Is The MAIN Do-While Loop For The PARALLEL Simulation Of Cell 
c     ------------------------------------------------------------------
c     Growth And Motion: Let The Simulation Run!
c     ------------------------------------------
c
      avgpix = 0.0
      if (myid .eq. 0) then
         open(unit=21,file='growth.dat',status='unknown')
         write(21,'(a)') '# iter days cells confluence avgspeed'
         write(21,'(i7,1x,f10.4,1x,i10,1x,f10.7,1x,es12.5)') 0, 0.0,
     >        cell_count, tot_cover, avgpix
      end if
c
      ncoll = 0
      do while (.not. full)
c      
*     Increment the iteration count; mostep is used to determine whether
*     the current iteration is a motion step, then compute the corresponding
*     number of days since the simulation started.
c
         iter = iter+1
         mostep = mod(iter,fac)
         d_ay = iter/120.0
c
c     Role of this rank in the step (see xchg.f): neighbouring slabs
c     have opposite roles, and the roles are swapped every step.
c
         irole = mod(myid+iter,2)
c
c     Ghost layers = current faces of the neighbouring slabs:
c
         comm_time1 = MPI_WTIME()
         call faceex(x,npx,npy,npz)
         comm_time2 = MPI_WTIME()
         comm_time  = comm_time + (comm_time2 - comm_time1)
c
c     The rows, columns, & (x,y) surfaces are randomly ordered:
c
         call scramble3d(pt_mark,rowmat,colmat,xymat,npx,npy,npz)
c
         if (motion .and. mostep .eq. 0) then
c
c     Motion: a second-role rank first takes in the cells that cross
c     into its slab, then moves its own cells; a first-role rank moves
c     its cells first and takes in the crossers afterwards.
c
            if (surface .ne. 'flat') then
               write(6,*) 'surface must have fixed boundaries'
            end if
            comm_time1 = MPI_WTIME()
            if (irole .eq. 1) call xchg(x,sending5,sending6,npx,npy,
     >           npz,1)
            comm_time2 = MPI_WTIME()
            comm_time  = comm_time + (comm_time2 - comm_time1)
            call moveft3d(x,y,xx,yy,zz,npx,npy,npz,ntot,rowmat,
     1           colmat,xymat,sending5,sending6,gmdir)
            comm_time1 = MPI_WTIME()
            if (irole .eq. 0) then
               call xchg(x,sending5,sending6,npx,npy,npz,0)
            else
               call xchg(x,sending5,sending6,npx,npy,npz,2)
            end if
            comm_time2 = MPI_WTIME()
            comm_time  = comm_time + (comm_time2 - comm_time1)
c
c     Average speed of the cell population (cells counted after motion):
c
            cell_count = 0
            do k=1, npz
               do j=1, npy
                  do i=1, npx
                     if (x(i,j,k) .ne. 0 .and. x(i,j,k) .ne. 9999) 
     1                    cell_count = cell_count + 1
                  end do
               end do
            end do
            num = cell_count
            comm_time1 = MPI_WTIME()
            CALL MPI_REDUCE(pix, sum_pix, 1, MPI_REAL, MPI_SUM, 
     >           root, MPI_COMM_WORLD, ierr)
            CALL MPI_REDUCE(num, sum_num, 1, MPI_INTEGER, MPI_SUM, 
     >           root, MPI_COMM_WORLD, ierr)
            if (myid .eq. 0) avgpix = sum_pix/sum_num
c
c     Ghost layers after motion, before division:
c
            call faceex(x,npx,npy,npz)
            comm_time2 = MPI_WTIME()
            comm_time  = comm_time + (comm_time2 - comm_time1)
         else
c
c     No motion in this step: update the cells that stay in place.
c
            call stay3d(x,y,colmat,rowmat,xymat,npx,npy,npz,xx,yy,
     1           zz,ntot)
         end if
c
c     Division, with the same ordering of the two roles:
c
         comm_time1 = MPI_WTIME()
         if (irole .eq. 1) call xchg(x,sending5,sending6,npx,npy,
     >        npz,1)
         comm_time2 = MPI_WTIME()
         comm_time  = comm_time + (comm_time2 - comm_time1)
         call growft3d(x,xx,yy,zz,npx,npy,npz,part,dt,
     1        istart,ntot,sending5,sending6,gmdir)
         comm_time1 = MPI_WTIME()
         if (irole .eq. 0) then
            call xchg(x,sending5,sending6,npx,npy,npz,0)
         else
            call xchg(x,sending5,sending6,npx,npy,npz,2)
         end if
         comm_time2 = MPI_WTIME()
         comm_time  = comm_time + (comm_time2 - comm_time1)
c
c
c     Synchronize with the rest of the nodes to make sure that 
c     they all have reached this point:
c
         comm_time1 = MPI_WTIME()
         CALL MPI_BARRIER(MPI_COMM_WORLD, ierr)
         comm_time2 = MPI_WTIME()
         wait_time = wait_time + (comm_time2 - comm_time1)
c
c     Save the newly obtained cellular array after simulating one step
c     of cell growth and/or motion, and count the total number of cells:
c
         cell_count = 0
         do l=1,npz
            do k=1,npy
               do j=1,npx
                  if (x(j,k,l) .ne. 0 .and. x(j,k,l) .ne. 9999) then
                     cell_count = cell_count + 1
                  end if
                  y(j,k,l)=0
                  y(j,k,l)=x(j,k,l)
               end do
            end do
         end do
         ncells = cell_count
c     
c     Compute, then return the value of the total number of cells in the 
c     global cellular array to every node so each can compute the total 
c     coverage (both when there is masking of sites or no masking at all): 
c
         comm_time1 = MPI_WTIME()
         CALL MPI_ALLREDUCE(ncells, cell_count, 1, MPI_INTEGER, 
     >        MPI_SUM, MPI_COMM_WORLD, ierr)
         comm_time2 = MPI_WTIME()
         comm_time = comm_time + (comm_time2 - comm_time1)
c
         if (mask) then
            tot_cover = float(cell_count)/float(mntot*nprocs)
         else
            tot_cover = float(cell_count)/float(ntot*nprocs)
         end if
c     
c     If 99% < confluence >= 1.0 is reached, then stop the simulation 
c     and exit the main while loop.
c
         if ((tot_cover .gt. conf).and.(tot_cover .le. 1.0)) then
            full = .true.
         end if    
c
c     Time series of the global population (rank 0 only):
c
         if (myid .eq. 0) then
            write(21,'(i7,1x,f10.4,1x,i10,1x,f10.7,1x,es12.5)') iter, 
     >           d_ay, cell_count, tot_cover, avgpix
         end if
c
c     Safety stop (should never be reached in a normal run):
c
         if (iter .ge. maxiter) then
            if (myid .eq. 0) write(6,*) 'Stopped at maxiter = ', maxiter
            full = .true.
         end if
c
      end do
      if (myid .eq. 0) close(21)
c
c     Obtain the CPU time and the communication time of the program
c     (in seconds):
c
      exe_time2 = MPI_WTIME()
      write(6,*)
      write(6,*) 'For Node ',myid,' We Got These Times in Seconds:'
      write(6,*) '1) The CPU Time is: ',exe_time2 - exe_time1
      write(6,*)
      write(6,*) '2) The Communication Time is: ', comm_time 
      write(6,*)
c      
c     Echo check output:
c
      If (myid .eq. 0) then
         write(6,*) 'Parallel simulation ended with the following:'
         write(6,*) '1) Number of Iterations = ',iter
         write(6,*) '2) Number of Days = ', d_ay
         write(6,*) '3) Total Confluence (in %) = ', tot_cover
         write(6,*) '4) Population Average Speed = ', avgpix
      end if
c
c     Before finishing this simulation, make sure all programs have 
c     reached this point:
c
      CALL MPI_BARRIER(MPI_COMM_WORLD, ierr)
c
c     Deallocate the new data type:
c
      CALL MPI_REDUCE(ncoll, ncollt, 1, MPI_INTEGER, MPI_SUM, 
     >     root, MPI_COMM_WORLD, ierr)
      if (myid .eq. 0) write(6,*) 'Crossers into occupied sites = ',
     >     ncollt, '   final cells = ', cell_count
      call rng_summary(iter, d_ay, tot_cover, avgpix, npx, npy, np3,
     >     exe_time2 - exe_time1, comm_time, wait_time)
c
      CALL MPI_TYPE_FREE(ztype, ierr)
c
c     THE END of the program!
c     
      CALL MPI_FINALIZE(ierr)
c
      stop
      end




