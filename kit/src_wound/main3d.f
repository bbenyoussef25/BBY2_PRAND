c
c     MPI wound code (Paper 4, November 2026): the wound model of the
c     serial Paper 1 code (p1-sweep-v1.3: wound seeding, random initial
c     cycle ages, corrected counters, normal division times, collision
c     state 7, cell-cell adhesion, front output) on the slab decomposition
c     of the MPI growth code (alternating exchange, exact conservation).
c
c     Global array NPX x NPY x (NPZ*P), split into P slabs of NPZ planes
c     along z (NPX, NPY, NPZ and DTINV are compile-time, see Makefile).
c     Model settings: cell3d.data and the CA_* environment variables of
c     the serial code (README.md). New: CA_WAXIS = z (default) | x, the
c     direction of the wound axis; CA_MAXSTEPS caps the number of steps.
c     With P = 1 the code draws the same random numbers as the serial
c     code and writes the same front.dat (columns 1-11).
c
      program main3d
      implicit  none
      include 'mpif.h'
      integer*4 part,istart,iend
      integer*4 npx,npy,npz,ntot
      integer*4 cell_size
      real*4    dt, day_fac
      include 'dtinv.inc'
      parameter (dt=1.0/ndtinv,istart=12,iend=30)
      parameter (part=(iend-istart)*ndtinv)
      include 'size.inc'
      parameter (ntot=npx*npy*npz)
      parameter (cell_size = 10)
c
      integer*4 nwait0,nwait,st_height,end_height
      integer*4 x(npx,npy,0:npz+1),y(npx,npy,0:npz+1)
      integer*4 s5(npx,npy),s6(npx,npy),h5(npx,npy),h6(npx,npy)
      integer*4 xx(ntot),yy(ntot),zz(ntot)
      integer*4 i,j,k,l,mostep,fac,iter,count,num,ncells,cir,nph
      integer*4 pt_mark(npx+npy+npz),rowmat(npy),colmat(npx),xymat(npz)
      integer*4 num_coll
      integer*8 iseed,icrng
      real*4    his1,his2,his3,conf,d_ay
      real*8    incr(part+1),wgro(part)
      real*8    aw7,awg(6),awg7,pix
      logical   motion,mask,movie,full
      character*1 onedim
      character*2 twodim
      character*4 surface
      character*6 shape
      character*10 filcov,avgspd,frame
      character*7 RUNID
      logical nodiv
      common /woundf/ nodiv
      character*16 envv
      real*4    maxdays,sreq,treq
      real*8    adhq,adhq0
      integer*4 adhmode,ios
      logical   randage,wslab,adhesive
      common /p1opt/ adhq,adhmode,randage,wslab
      character*8 adhrule
      integer*8 num_held
      common /p1held/ num_held
      integer*4 rngmode,istream,itpm,ifc,divmode,ncoll7,itcount
      common /p1coll/ ncoll7
      common /p1count/ itcount
      integer*8 iseed8
      real*8    tminh,tdmh,tdsdh,stopfill
c     wound geometry (wgeom.f)
      integer*4 iaxis,nu,nv,nw,cu,cv,iwdep
      logical   wslabg,weven
      common /wgeo/ iaxis,nu,nv,nw,cu,cv,iwdep,wslabg,weven
      integer*4 ir,maxr,kofs,nnb,nem,ilev,maxsteps
      logical   xsplitm
      logical   inwnd,indep
      integer*8, allocatable :: loc(:),glo(:)
      integer*8 nwnd,nwl,ncellg,nin,nefsum,niso,gtot
      real*8    occ0,occ1,rlev(3),xlev(3),req,fillf,dd,cover
      real*8    disp,fiso,fillprev,dprev,dspprev,isoprev,wgt,t50h,
     >          dsp50,iso50
      logical   half
      data xlev /0.1d0,0.5d0,0.9d0/
c     MPI
      integer   myid,nprocs,root,mypred,mysucc,ierr,irole,ncoll,ncollt
      common /mpistuff/ myid,nprocs,root,mypred,mysucc
      common /xcoll/ ncoll
      double precision t0,t1,tc0,tcomm,twait
      integer*8 ndivs,nseeds,cons(2),consg(2)
      common /p4cons/ ndivs,nseeds
c
      common /list1/ ncells,nwait0,nwait
      common /list2/ motion,mask,movie
      common /list3/ shape,surface,filcov,avgspd,frame
      common /list4/ cir
      common /list7/ his1,his2,his3,conf
      common /list8/ fac
      common /list9/ icrng
      common /list10/ aw7
      common /list11/ awg7
      common /list12/ st_height,end_height
      common /list13/ iseed
      common /list14/ onedim,twodim
      common /list15/ awg
      common /list16/ num_coll
c
      call MPI_INIT(ierr)
      call MPI_COMM_SIZE(MPI_COMM_WORLD, nprocs, ierr)
      call MPI_COMM_RANK(MPI_COMM_WORLD, myid, ierr)
      root = 0
      if (nprocs .gt. 1 .and. npz .lt. 2) then
         if (myid .eq. 0) write(6,*) 'NPZ must be at least 2 when P > 1'
         call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
      end if
      mypred = MPI_PROC_NULL
      mysucc = MPI_PROC_NULL
      if (myid .gt. 0) mypred = myid - 1
      if (myid .lt. nprocs-1) mysucc = myid + 1
      kofs = myid*npz
      t0 = MPI_WTIME()
      tcomm = 0.0d0
      twait = 0.0d0
      day_fac = 24/dt
      if (myid.eq.0) write(6,'(a,i5,a,i5,a,i6,a,i5,a)')
     >     ' MPI wound code: global ',npx,' x',npy,' x',npz*nprocs,
     >     ' sites on ',nprocs,' ranks (slabs along z)'
c
c     parameters (cell3d.data, as in the serial code)
c
      open(unit=15,FILE='cell3d.data',STATUS='OLD')
      read(15,'(A7)') RUNID
      read(15,*) conf
      read(15,*) mask
      read(15,'(A6)') shape
      read(15,*) cir
      read(15,*) st_height
      read(15,*) end_height
      read(15,*) ncells
      read(15,*) nwait
      read(15,*) nwait0
      read(15,*) fac
      call get_environment_variable('CA_SPEED', envv)
      if (len_trim(envv) .gt. 0) then
         read(envv,*) sreq
         fac = max(1, nint(real(cell_size)*ndtinv/sreq))
      end if
      itpm = 0
      call get_environment_variable('CA_TPMAP', envv)
      if (envv(1:3) .eq. 'run') itpm = 1
      itcount = 0
      call get_environment_variable('CA_COUNT', envv)
      if (envv(1:4) .eq. 'time') itcount = 1
      ifc = fac
      if (itcount .eq. 1) ifc = 1
      call get_environment_variable('CA_TP_H', envv)
      if (len_trim(envv) .gt. 0) then
         read(envv,*) treq
         nwait = max(1-itpm, nint(treq*ndtinv/ifc)-itpm)
      end if
      call get_environment_variable('CA_PAUSE_H', envv)
      if (len_trim(envv) .gt. 0) then
         read(envv,*) treq
         nwait0 = max(1-itpm, nint(treq*ndtinv/ifc)-itpm)
      end if
      ncoll7 = 0
      call get_environment_variable('CA_COLL_H', envv)
      if (len_trim(envv) .gt. 0) then
         read(envv,*) treq
         if (treq .gt. 0.0) ncoll7 = max(1, nint(treq*ndtinv/ifc))
      end if
      if (ncoll7 .gt. 999) stop 'CA_COLL_H: at most 999 steps'
      if (myid.eq.0) write(6,'(a,i4,a,f9.3,a,f8.3,a,f8.3,a,f8.3,a)')
     >     ' steps per hour ',
     >     ndtinv, '  speed ', real(cell_size)*ndtinv/fac,
     >     ' um/h  persistence ', real((nwait+itpm)*ifc)/ndtinv,
     >     ' h  E(T0) ', real((nwait0+itpm)*ifc)/ndtinv,
     >     ' h  E(T7) ', real(ncoll7*ifc)/ndtinv, ' h'
      read(15,*) his1
      read(15,*) his2
      read(15,*) his3
      read(15,*) awg7
      read(15,*) aw7
      do i=1,6
         read(15,*) awg(i)
      end do
      read(15,*) motion
      read(15,*) movie
      read(15,'(A4)') surface
      read(15,'(A1)') onedim
      read(15,'(A2)') twodim
      adhesive = .false.
      adhq0 = 0.0d0
      adhrule = 'move'
      read(15,*,iostat=ios) adhesive
      if (ios .ne. 0) adhesive = .false.
      if (ios .eq. 0) read(15,*,iostat=ios) adhq0
      if (ios .eq. 0) read(15,*,iostat=ios) adhrule
      close(15)
      if (surface.ne.'flat' .or. shape.ne.'empcyl' .or. mask)
     >     stop 'MPI wound code: flat, empcyl, no mask only'
      if (nwait.gt.999 .or. nwait0.gt.999)
     >     stop 'nwait and nwait0 must be at most 999 steps'
c
c     arrays: empty; ghost layers are walls until faceex fills them
c
      do k=0,npz+1
         do j=1,npy
            do i=1,npx
               x(i,j,k)=0
               y(i,j,k)=0
               if (k.eq.0 .or. k.eq.npz+1) then
                  x(i,j,k)=9999
                  y(i,j,k)=9999
               end if
            end do
         end do
      end do
      s5 = 0
      s6 = 0
      h5 = 0
      h6 = 0
c     division-time histogram (used with CA_DIVDIST=hist)
      nph=part/3
      do i=1,nph
         wgro(i)=his1/nph
      end do
      do i=nph+1,2*nph
         wgro(i)=his2/nph
      end do
      do i=(2*nph)+1,part
         wgro(i)=his3/nph
      end do
      incr(1)=0.0
      do i=2,part
         incr(i)=incr(i-1)+wgro(i-1)
      end do
      incr(part+1)=1.0
c
c     options (as in the serial code)
c
      nodiv = .false.
      call get_environment_variable('CA_NODIV', envv)
      if (envv(1:1) .eq. '1') nodiv = .true.
      maxdays = 1.0e9
      call get_environment_variable('CA_SEED', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) iseed
      call get_environment_variable('CA_MAXDAYS', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) maxdays
      xsplitm = .true.
      call get_environment_variable('CA_XMODE', envv)
      if (envv(1:3) .eq. 'alt') xsplitm = .false.
      if (nprocs .eq. 1) xsplitm = .false.
      if (xsplitm .and. npz .lt. 5) then
         if (myid .eq. 0) write(6,*) 'split exchange needs NPZ >= 5 ',
     >        '(at least one middle plane per slab); use fewer ranks ',
     >        'or CA_XMODE=alt'
         call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
      end if
      maxsteps = 2000000000
      call get_environment_variable('CA_MAXSTEPS', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) maxsteps
      rngmode = 0
      istream = 0
      call get_environment_variable('CA_RNG', envv)
      if (envv(1:3) .eq. 'mrg') rngmode = 1
      if (envv(1:6) .eq. 'philox') rngmode = 2
      call get_environment_variable('CA_STREAM', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) istream
      randage = .true.
      call get_environment_variable('CA_RANDAGE', envv)
      if (envv(1:1) .eq. '0') randage = .false.
      divmode = 0
      tminh = 12.0d0
      tdmh = 17.3d0
      call get_environment_variable('CA_DIVDIST', envv)
      if (envv(1:9) .eq. 'shift_exp') then
         divmode = 1
      else if (envv(1:6) .eq. 'normal') then
         divmode = 2
      end if
      tdsdh = sqrt(2.0d0)
      call get_environment_variable('CA_TDSD', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) tdsdh
      call get_environment_variable('CA_TMIN', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) tminh
      call get_environment_variable('CA_TDMEAN', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) tdmh
      wslab = .false.
      call get_environment_variable('CA_WOUND', envv)
      if (envv(1:4) .eq. 'slab') wslab = .true.
      weven = .false.
      call get_environment_variable('CA_WEVEN', envv)
      if (envv(1:1) .eq. '1') weven = .true.
      adhmode = 0
      adhq = 0.0d0
      if (adhesive) then
         adhq = adhq0
         adhmode = 3
         if (adhrule(1:4) .eq. 'stat') adhmode = 2
         if (adhrule(1:5) .eq. 'entry') adhmode = 1
      end if
      call get_environment_variable('CA_ADH', envv)
      if (len_trim(envv) .gt. 0) then
         if (envv(1:4).eq.'none') then
            adhmode = 0
         else if (envv(1:4).eq.'move') then
            adhmode = 3
         else if (envv(1:4).eq.'stat') then
            adhmode = 2
         else if (envv(1:5).eq.'entry') then
            adhmode = 1
         else
            stop 'CA_ADH must be none, move, stat or entry'
         end if
      end if
      call get_environment_variable('CA_ADHQ', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) adhq
      if (adhmode .eq. 0) adhq = 0.0d0
      if (adhq .lt. 0.0d0 .or. adhq .ge. 1.0d0) stop 'CA_ADHQ: 0<=q<1'
      stopfill = 2.0d0
      call get_environment_variable('CA_STOPFILL', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) stopfill
c     geometry: (u,v,w) = (x,y,z) for CA_WAXIS=z, (y,z,x) for x
      iaxis = 0
      call get_environment_variable('CA_WAXIS', envv)
      if (envv(1:1) .eq. 'x') iaxis = 1
      if (iaxis .eq. 0) then
         nu = npx
         nv = npy
         nw = npz*nprocs
      else
         nu = npy
         nv = npz*nprocs
         nw = npx
      end if
      cu = (nu+1)/2
      cv = (nv+1)/2
      wslabg = wslab
      iwdep = nw
      call get_environment_variable('CA_WDEPTH', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) iwdep
      if (iwdep .lt. 1 .or. iwdep .gt. nw) stop 'CA_WDEPTH: 1..depth'
      maxr = int(sqrt(real(cu**2+cv**2)))+1
      if (wslab) maxr = max(cu,nu-cu)+1
      allocate(loc(4+2*(maxr+1)),glo(4+2*(maxr+1)))
c
      num_held = 0
      ncoll = 0
      half = .false.
      fillprev = 0.0d0
      dprev = 0.0d0
      dspprev = 0.0d0
      isoprev = 0.0d0
      iseed8 = iseed
      call rng_mpi_setup(rngmode, iseed8, istream, myid, nprocs)
      call divdist_setup(divmode, tminh, tdmh, dt, istart, incr, part,
     >     tdsdh)
      if (myid.eq.0) then
         write(6,'(a,a)') ' exchange: ', merge('split      ',
     >        'alternating', xsplitm)
         write(6,'(a,i6,a,i6,a,a1)') ' wound depth ',iwdep,' of ',nw,
     >        ', axis ', merge('z','x',iaxis.eq.0)
         write(6,'(a,i2,a,i8,a,l2,a,l2,a,i2,a,f7.4)') ' rng ',rngmode,
     >        ' stream ',istream,' randage',randage,' slab',wslab,
     >        ' adh ',adhmode,' q ',adhq
      end if
c
c     seeding, ghost layers, sites of the original wound
c
      ndivs = 0
      nseeds = 0
      call ecl3d(x,y,incr,npx,npy,npz,part,kofs)
      call faceex(x,npx,npy,npz)
      nwl = 0
      do l=1,npz
         do k=1,npy
            do j=1,npx
               call wsite(j,k,l+kofs,ir,inwnd,indep)
               if (inwnd) nwl = nwl + 1
            end do
         end do
      end do
      call MPI_ALLREDUCE(nwl,nwnd,1,MPI_INTEGER8,MPI_SUM,
     >     MPI_COMM_WORLD,ierr)
      if (nwnd .eq. 0) nwnd = 1
      gtot = int(npx,8)*npy*npz*nprocs
      if (myid.eq.0) then
         open(unit=44,file='front.dat',status='unknown')
         write(44,'(a)') '# step days cells in_wound filled_frac '//
     >        'R_eq r10 r50 r90 (sites from wound axis/plane) '//
     >        'empty_nb_per_wound_cell isolated_frac new_cell_frac '//
     >        'new_tissue_frac (last two: 0, not tracked in MPI code)'
      end if
c
c     main loop
c
      iter = 0
      full = .false.
      do while (.not. full)
         iter = iter+1
         mostep = mod(iter,fac)
         d_ay = iter/day_fac
         irole = mod(myid+iter,2)
         call scramble3d(pt_mark,rowmat,colmat,xymat,npx,npy,npz)
         if (motion .and. mostep.eq.0) then
            s5 = 0
            s6 = 0
            h5 = 0
            h6 = 0
            if (.not. xsplitm) then
               tc0 = MPI_WTIME()
               if (irole.eq.1) call xchg(x,y,s5,s6,h5,h6,npx,npy,npz,1)
               tcomm = tcomm + MPI_WTIME() - tc0
               call moveft3d(x,y,count,xx,yy,zz,npx,npy,npz,ntot,
     1              rowmat,colmat,xymat,pix,num,s5,s6,h5,h6,0,1)
               tc0 = MPI_WTIME()
               if (irole.eq.0) then
                  call xchg(x,y,s5,s6,h5,h6,npx,npy,npz,0)
               else
                  call xchg(x,y,s5,s6,h5,h6,npx,npy,npz,2)
               end if
               tcomm = tcomm + MPI_WTIME() - tc0
            else
               call xsplit(x,y,s5,s6,h5,h6,npx,npy,npz,1)
               if (irole.eq.0) then
                  call moveft3d(x,y,count,xx,yy,zz,npx,npy,npz,ntot,
     1                 rowmat,colmat,xymat,pix,num,s5,s6,h5,h6,2,1)
                  call xsplit(x,y,s5,s6,h5,h6,npx,npy,npz,2)
                  call moveft3d(x,y,count,xx,yy,zz,npx,npy,npz,ntot,
     1                 rowmat,colmat,xymat,pix,num,s5,s6,h5,h6,1,0)
                  tc0 = MPI_WTIME()
                  call xsplit(x,y,s5,s6,h5,h6,npx,npy,npz,3)
                  call xsplit(x,y,s5,s6,h5,h6,npx,npy,npz,4)
                  tcomm = tcomm + MPI_WTIME() - tc0
               else
                  call moveft3d(x,y,count,xx,yy,zz,npx,npy,npz,ntot,
     1                 rowmat,colmat,xymat,pix,num,s5,s6,h5,h6,1,1)
                  tc0 = MPI_WTIME()
                  call xsplit(x,y,s5,s6,h5,h6,npx,npy,npz,3)
                  tcomm = tcomm + MPI_WTIME() - tc0
                  call moveft3d(x,y,count,xx,yy,zz,npx,npy,npz,ntot,
     1                 rowmat,colmat,xymat,pix,num,s5,s6,h5,h6,2,0)
                  tc0 = MPI_WTIME()
                  call xsplit(x,y,s5,s6,h5,h6,npx,npy,npz,2)
                  call xsplit(x,y,s5,s6,h5,h6,npx,npy,npz,4)
                  tcomm = tcomm + MPI_WTIME() - tc0
               end if
            end if
            tc0 = MPI_WTIME()
            call faceex(x,npx,npy,npz)
            tcomm = tcomm + MPI_WTIME() - tc0
         else
            call stay3d(x,y,colmat,rowmat,xymat,npx,npy,npz,xx,yy,
     1           zz,ntot,count)
         end if
c     division, with the same ordering of the two roles
         s5 = 0
         s6 = 0
         h5 = 0
         h6 = 0
         if (.not. xsplitm) then
            tc0 = MPI_WTIME()
            if (irole.eq.1) call xchg(x,y,s5,s6,h5,h6,npx,npy,npz,1)
            tcomm = tcomm + MPI_WTIME() - tc0
            do j=1,count
               call growft3d(x,xx(j),yy(j),zz(j),incr,npx,npy,npz,part,
     >              s5,s6)
            end do
            tc0 = MPI_WTIME()
            if (irole.eq.0) then
               call xchg(x,y,s5,s6,h5,h6,npx,npy,npz,0)
            else
               call xchg(x,y,s5,s6,h5,h6,npx,npy,npz,2)
            end if
            tcomm = tcomm + MPI_WTIME() - tc0
         else
            call xsplit(x,y,s5,s6,h5,h6,npx,npy,npz,1)
            if (irole.eq.0) then
               call growlist(x,xx,yy,zz,count,incr,npx,npy,npz,part,
     >              s5,s6,2)
               call xsplit(x,y,s5,s6,h5,h6,npx,npy,npz,2)
               call growlist(x,xx,yy,zz,count,incr,npx,npy,npz,part,
     >              s5,s6,1)
               tc0 = MPI_WTIME()
               call xsplit(x,y,s5,s6,h5,h6,npx,npy,npz,3)
               call xsplit(x,y,s5,s6,h5,h6,npx,npy,npz,4)
               tcomm = tcomm + MPI_WTIME() - tc0
            else
               call growlist(x,xx,yy,zz,count,incr,npx,npy,npz,part,
     >              s5,s6,1)
               tc0 = MPI_WTIME()
               call xsplit(x,y,s5,s6,h5,h6,npx,npy,npz,3)
               tcomm = tcomm + MPI_WTIME() - tc0
               call growlist(x,xx,yy,zz,count,incr,npx,npy,npz,part,
     >              s5,s6,2)
               tc0 = MPI_WTIME()
               call xsplit(x,y,s5,s6,h5,h6,npx,npy,npz,2)
               call xsplit(x,y,s5,s6,h5,h6,npx,npy,npz,4)
               tcomm = tcomm + MPI_WTIME() - tc0
            end if
         end if
         tc0 = MPI_WTIME()
         call MPI_BARRIER(MPI_COMM_WORLD, ierr)
         twait = twait + MPI_WTIME() - tc0
         tc0 = MPI_WTIME()
         call faceex(x,npx,npy,npz)
         tcomm = tcomm + MPI_WTIME() - tc0
c
c     new state, cell count and wound statistics of the local slab
c     loc = [cells, in wound, empty neighbours, isolated, ibin, obin]
c
         loc = 0
         do l=1,npz
            do k=1,npy
               do j=1,npx
                  y(j,k,l)=x(j,k,l)
                  call wsite(j,k,l+kofs,ir,inwnd,indep)
                  if (indep) loc(5+ir) = loc(5+ir) + 1
                  if (x(j,k,l).ne.0 .and. x(j,k,l).ne.9999) then
                     loc(1) = loc(1) + 1
                     if (indep) loc(6+maxr+ir) = loc(6+maxr+ir) + 1
                     if (inwnd) then
                        loc(2) = loc(2) + 1
                        call nbcount(x,npx,npy,npz,j,k,l,nnb)
                        call emcount(x,npx,npy,npz,j,k,l,nem)
                        loc(3) = loc(3) + nem
                        if (nnb .eq. 0) loc(4) = loc(4) + 1
                     end if
                  end if
               end do
            end do
         end do
         ncells = int(loc(1))
         tc0 = MPI_WTIME()
         call MPI_REDUCE(loc,glo,size(loc),MPI_INTEGER8,MPI_SUM,root,
     >        MPI_COMM_WORLD,ierr)
         tcomm = tcomm + MPI_WTIME() - tc0
         if (myid .eq. 0) then
            ncellg = glo(1)
            nin = glo(2)
            nefsum = glo(3)
            niso = glo(4)
c     front position: first distance at which the occupancy reaches
c     0.1, 0.5, 0.9 (linear interpolation), as in the serial code
            do ilev=1,3
               rlev(ilev) = dble(maxr)
               do ir=0,maxr
                  occ1 = 0.0d0
                  if (glo(5+ir).gt.0) occ1 = dble(glo(6+maxr+ir))/
     >                 dble(glo(5+ir))
                  if (occ1 .ge. xlev(ilev)) then
                     if (ir .eq. 0) then
                        rlev(ilev) = 0.0d0
                     else
                        occ0 = 0.0d0
                        if (glo(4+ir).gt.0) occ0=dble(glo(5+maxr+ir))/
     >                       dble(glo(4+ir))
                        dd = occ1 - occ0
                        if (dd .le. 0.0d0) dd = 1.0d0
                        rlev(ilev) = dble(ir-1) + (xlev(ilev)-occ0)/dd
                     end if
                     goto 611
                  end if
               end do
 611           continue
            end do
            fillf = dble(nin)/dble(nwnd)
            if (wslab) then
               req = dble(cir)*(1.0d0-fillf)
            else
               req = dble(cir)*sqrt(max(0.0d0,1.0d0-fillf))
            end if
            disp = 0.0d0
            fiso = 0.0d0
            if (nin .gt. 0) then
               disp = dble(nefsum)/dble(nin)
               fiso = dble(niso)/dble(nin)
            end if
            if (.not.half .and. fillf.ge.0.5d0) then
               if (fillprev .lt. 0.5d0 .and. fillf .gt. fillprev) then
                  wgt = (0.5d0-fillprev)/(fillf-fillprev)
               else
                  wgt = 1.0d0
               end if
               t50h  = dprev + wgt*(d_ay-dprev)
               dsp50 = dspprev + wgt*(disp-dspprev)
               iso50 = isoprev + wgt*(fiso-isoprev)
               half = .true.
            end if
            fillprev = fillf
            dprev = d_ay
            dspprev = disp
            isoprev = fiso
            write(44,'(i7,f10.4,2i10,f9.5,4f9.3,4f9.4)') iter, d_ay,
     >           ncellg, nin, fillf, req, rlev(1), rlev(2), rlev(3),
     >           disp, fiso, 0.0d0, 0.0d0
            cover = dble(ncellg)/dble(gtot)
            if (fillf .ge. stopfill) full = .true.
            if (d_ay .ge. maxdays) full = .true.
            if ((cover .gt. conf) .and. (cover .le. 1.0)) full = .true.
            if (iter .ge. maxsteps) full = .true.
         end if
         call MPI_BCAST(full,1,MPI_LOGICAL,root,MPI_COMM_WORLD,ierr)
      end do
c
      t1 = MPI_WTIME()
      call MPI_REDUCE(ncoll,ncollt,1,MPI_INTEGER,MPI_SUM,root,
     >     MPI_COMM_WORLD,ierr)
      call MPI_REDUCE(num_held,nwl,1,MPI_INTEGER8,MPI_SUM,root,
     >     MPI_COMM_WORLD,ierr)
      cons(1) = nseeds
      cons(2) = ndivs
      call MPI_REDUCE(cons,consg,2,MPI_INTEGER8,MPI_SUM,root,
     >     MPI_COMM_WORLD,ierr)
      if (myid .eq. 0) then
         close(44)
         write(6,*) 'Crossers into occupied sites = ', ncollt,
     >        '   final cells = ', ncellg
         write(6,*) 'Seeded cells + divisions = ', consg(1)+consg(2),
     >        merge('  (conserved)    ','  (NOT CONSERVED)',
     >        consg(1)+consg(2).eq.ncellg)
         write(6,*) 'Moves held back by adhesion (rule move): ', nwl
         if (half) then
            write(6,'(a,f9.4,a,f7.4,a,f7.4)')
     >           ' At half filling: day ', t50h,
     >           '  empty neighbours per wound cell ', dsp50,
     >           '  isolated fraction ', iso50
         else
            write(6,'(a)') ' At half filling: not reached'
         end if
         write(6,*) 'Time steps: ', iter, '   days: ', d_ay
      end if
      call rng_summary(iter, d_ay, npx, npy, npz*nprocs, t1-t0,
     >     tcomm, twait)
      call MPI_FINALIZE(ierr)
      end
