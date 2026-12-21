c     
c     This is the main program that simulates cell proliferation and 
c     migration using a 3-dimensional model of cellular automata: each
c     cell occupies one cubic site. This is the serial code in Fortran77.
c     (It accommodates a 7-digit state):
c
      program main3d
c
      implicit  none
      integer*4 part,istart,iend,nstep
      integer*4 npx,npy,npz,ntot
      integer*4 cell_size
      real*4    dt, day_fac, dt_min

*     Input Parameters:

c     2026: the time step is a build option, dt = 1/ndtinv h, ndtinv from
c     dtinv.inc (make DTINV=..., default 5, i.e. dt = 0.2 h as before)
      include 'dtinv.inc'
      parameter (dt=1.0/ndtinv,istart=12,iend=30)
c      parameter (part=Int(iend/dt-istart/dt))
      parameter (part=(iend-istart)*ndtinv)
c
c     part will change if any or all of: dt, istart, & iend were
c     modified.
*     The values of the three dimensions of the cellular array:
c
c     2026: array size from size.inc (make NPX=.. NPY=.. NPZ=..)
      include 'size.inc'
*     The total number of computational sites:
      parameter (ntot=npx*npy*npz)
*     The maximum number of simulation steps & cell size (in microns):
      parameter (nstep=3, cell_size = 10)

*     Other Variables:

      integer*2 i_flag
      integer*4 cx,cy,rad,st_height,end_height
      integer*4 nwait0,nwait
      integer*4 x(npx,npy,npz),y(npx,npy,npz)
      integer*1 out(npx,npy,npz),out2(npx,npy)
      integer*4 i,j,xx(ntot),yy(ntot),zz(ntot)
      integer*4 k,l,mostep,fac,iter,final
      integer*4 pt_mark(npx+npy+npz),rowmat(npy),colmat(npx),xymat(npz)
      integer*4 cir,height,ranged,nph
      integer*4 num,ncells,count,mntot
      integer*4 num_coll
      integer*4 start(8),ctime(8),cell_count
      integer*8 iseed,elapsed,icrng
c
      real*4    his1,his2,his3,conf,d_ay
      real*4    max_speed, avgcoll
      real*4    prog_start, prog_finish, tarray(2), etime
c
      real*8    incr(part+1),cover,wgro(part)
      real*8    aw7,awg(6),awg7,pix,avgpix
      logical   motion,mask,movie,full
      character*1 onedim,TAB
      character*2 twodim
      character*4 datfile,surface
      character*6 shape
      logical nodiv
      common /woundf/ nodiv
      character*16 envv
      integer*4 nin,nwr,cxw,cyw,ir,maxr,ibin(0:4000),obin(0:4000)
      real*4    maxdays
c     2026 (Paper 1): run options, see README
      real*8    adhq
      integer*4 adhmode
      logical   randage,wslab
      common /p1opt/ adhq,adhmode,randage,wslab
      integer*4 iwdep
      common /p1dep/ iwdep
      logical   weven
      common /p1wev/ weven
      integer*4 rngmode,istream,nwnd,ilev,iouts
      integer*8 iseed8
      real*8    occ(0:4000),rlev(3),xlev(3),req,fillf,stopfill,dd
      logical   inwnd,fullout
      integer*4 itpm,itrk,idump,divmode,ios,nnb,nem,org_get
      integer*8 nefsum,niso,nnew,nnst
      real*8    fnew,newprev,new50,fnst,nstprev,nst50
      real*8    disp,fiso,fillprev,dprev,dspprev,isoprev,wgt,t50h,
     >          dsp50,iso50
      logical   half
      logical   adhesive
      real*8    adhq0
      character*8 adhrule
      integer*8 num_held
      common /p1held/ num_held
      real*8    tminh,tdmh,tdsdh
      real*4    sreq,treq
      integer*4 ncoll7,itcount,ifc
      common /p1coll/ ncoll7
      common /p1count/ itcount
      integer*1 ob
      character*20 dname
c     2026 v1.1: checkpoint / restart (CA_CKPT = steps, CA_RESTART=1)
      integer*4 nckpt,irst,iu,ius(7),iost
      integer*8 ihdr(6),fsz(7)
      logical   uop
      character*16 fnm(7)
      data xlev /0.1d0,0.5d0,0.9d0/
      character*7 RUNID
      character*10 filcov,avgspd,frame,prolif,collavg
      character*11 HISTORY,OUTFILE
c
*     COMMON Data Blocks:
c
      common /list1/ ncells,nwait0,nwait
      common /list2/ motion,mask,movie
      common /list3/ shape,surface,filcov,avgspd,frame
      common /list4/ cir
      common /list5/ height
      common /list6/ ranged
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
c     Do some initializations:
c
c      call date_and_time(values=start)
      prog_start = etime(tarray)

      write(6,*) 'part is ', part

c
      day_fac = 24/dt
      dt_min = dt * 60.0
      TAB=' '
      collavg = 'ycollide'
      prolif='proliferec'
      write(6,804) npx,npy,npz
 804  FORMAT(' ','Starting the sequential simulation with a ',I4,' by',
     1     I4,' by',I4,' 3D cellular array.',/)
c
c     Read program parameters from file "cell3d.data".
c
      open(unit=15,FILE='cell3d.data',STATUS='OLD')
      read(15,805) RUNID
 805  format(A7)
      read(15,*) conf
      read(15,*) mask
      read(15,806) shape
 806  format(A6)
      read(15,*) cir
      read(15,*) st_height
      read(15,*) end_height
      read(15,*) ncells
      read(15,*) nwait
      read(15,*) nwait0
      read(15,*) fac
c     2026: optional overrides in physical units (for cell lines):
c       CA_SPEED  = migration speed S (um/h): fac = nint(cell_size/(dt S))
c       CA_TP_H   = persistence time (h):  nwait  = nint(tp/(fac dt))
c       CA_PAUSE_H = stationary pause E(T0) (h): nwait0 = nint(E(T0)/(fac dt))
c     (counters count motion steps; at least 1)
      call get_environment_variable('CA_SPEED', envv)
      if (len_trim(envv) .gt. 0) then
         read(envv,*) sreq
         fac = max(1, nint(real(cell_size)*ndtinv/sreq))
         if (abs(real(cell_size)*ndtinv/fac - sreq) .gt. 0.01*sreq)
     >        write(6,'(a,f9.3,a,f9.3,a)') ' WARNING: speed ', sreq,
     >        ' um/h not available with this dt; using ',
     >        real(cell_size)*ndtinv/fac, ' um/h'
      end if
c     CA_COUNT = motion (default: the persistence / pause counters run
c     down on motion steps only, so times scale with fac) or time (Cheng
c     et al. 2006: they run down every time step, t = counter x dt)
c     2026: CA_TPMAP = steps (default, as in the validation runs) or run.
c     A counter of n steps gives a run (pause) of n+1 steps, because the
c     cell turns on the step after the counter reaches zero ("number of
c     time steps before cell changes direction"). With CA_TPMAP=run the
c     persistence and stationary-pause counters are set to round(t/dt)-1,
c     so that the realised run and stationary pause equal the requested
c     times; the collision counter keeps round(t/dt) (the cell that is hit
c     loses one step when it is processed after the collision, so its
c     pause is one step shorter than the colliding cell's).
      itpm = 0
      call get_environment_variable('CA_TPMAP', envv)
      if (envv(1:3) .eq. 'run') itpm = 1
      if (len_trim(envv).gt.0 .and. envv(1:3).ne.'run' .and.
     >     envv(1:5).ne.'steps') stop 'CA_TPMAP must be steps or run'
      itcount = 0
      call get_environment_variable('CA_COUNT', envv)
      if (envv(1:4) .eq. 'time') itcount = 1
      if (len_trim(envv).gt.0 .and. envv(1:4).ne.'time' .and.
     >     envv(1:6).ne.'motion') stop 'CA_COUNT must be motion or time'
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
c     CA_COLL_H = E(T7) (h): collision state 7 (0 = off, the default)
      ncoll7 = 0
      call get_environment_variable('CA_COLL_H', envv)
      if (len_trim(envv) .gt. 0) then
         read(envv,*) treq
         if (treq .gt. 0.0) ncoll7 = max(1, nint(treq*ndtinv/ifc))
      end if
      if (ncoll7 .gt. 999) stop 'CA_COLL_H: at most 999 steps'
      write(6,'(a,i4,a,f9.3,a,f8.3,a,f8.3,a,f8.3,a)')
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
      read(15,*) awg(1)
      read(15,*) awg(2)
      read(15,*) awg(3)
      read(15,*) awg(4)
      read(15,*) awg(5)
      read(15,*) awg(6)
      read(15,*) motion
      read(15,*) movie
      read(15,807) surface
 807  format(A4)
      read(15,808) onedim
 808  format(A1)
      read(15,809) twodim
 809  format(A2)
c     2026: cell-line properties (optional last lines of cell3d.data):
c       adhesive  logical, does the cell line adhere to its neighbours?
c       adhq      adhesion strength q, 0 <= q < 1
c       adhrule   move (default), stat or entry
c     files without these lines give a non-adhesive cell line
      adhesive = .false.
      adhq0 = 0.0d0
      adhrule = 'move'
      read(15,*,iostat=ios) adhesive
      if (ios .ne. 0) adhesive = .false.
      if (ios .eq. 0) read(15,*,iostat=ios) adhq0
      if (ios .eq. 0) read(15,*,iostat=ios) adhrule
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
c     If movie is true, initialize the array out & out2 to zero, also.
c
      if (movie) then
         do k=1,npz
            do j=1,npy
               do i=1,npx
                  out(i,j,k)=0
               end do
            end do
         end do
         do j=1,npy
            do i=1,npx
               out2(i,j)=0
            end do
         end do
      end if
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
      if(motion) then
         max_speed = ((1.0/dt) * real(cell_size))/real(fac)
      else
         max_speed = 0.0
      endif

c      max_speed = ((1.0/dt) * real(cell_size))/real(fac)
c     
c     Distribute the division times of mammalian (endothelial) cells over
c     the array: wgro.
c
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
c
c     Then, obtain and implement a discrete probability distribution
c     function of the above division times, that is given by:
c     incr(1:part+1).
c
      incr(1)=0.0
      do i=2,part
         incr(i)=incr(i-1)+wgro(i-1)
      end do
      incr(part+1)=1.0
c
c     Start the timing of this program by calling the following procedure: 
c
c      call date_and_time(values=start)
c
c     Start the pseudorandom number generator.
c
      nodiv = .false.
      call get_environment_variable('CA_NODIV', envv)
      if (envv(1:1) .eq. '1') nodiv = .true.
      maxdays = 1.0e9
      call get_environment_variable('CA_SEED', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) iseed
      call get_environment_variable('CA_MAXDAYS', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) maxdays
c     2026 (Paper 1) options:
c       CA_RNG=mrg      MRG32k3a stream CA_STREAM (default: MLCG, CA_SEED)
c       CA_RANDAGE=1    random initial cycle ages of the seeded cells
c       CA_WOUND=slab   planar wound |x - cx| <= cir (default: cylinder)
c       CA_WEVEN=1      cylinder of even diameter 2*cir, centred between sites
c       CA_ADH=b|a|none adhesion rule, CA_ADHQ = q (default none, 0)
c       CA_STOPFILL=f   stop when a fraction f of the wound is filled
c       CA_OUT=0        no profile.dat / slices.dat (front.dat is kept)
      rngmode = 0
      istream = 0
      call get_environment_variable('CA_RNG', envv)
      if (envv(1:3) .eq. 'mrg') rngmode = 1
      if (envv(1:6) .eq. 'philox') rngmode = 2
      call get_environment_variable('CA_STREAM', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) istream
c     random initial cycle ages are the default; CA_RANDAGE=0 gives the
c     synchronised start (every seeded cell at the start of its cycle)
      randage = .true.
      call get_environment_variable('CA_RANDAGE', envv)
      if (envv(1:1) .eq. '0') randage = .false.
c     division-time distribution: CA_DIVDIST=hist (default) or shift_exp
      divmode = 0
      tminh = 12.0d0
      tdmh = 17.3d0
      call get_environment_variable('CA_DIVDIST', envv)
      if (envv(1:9) .eq. 'shift_exp') then
         divmode = 1
      else if (envv(1:6) .eq. 'normal') then
         divmode = 2
      else if (len_trim(envv).gt.0 .and. envv(1:4).ne.'hist') then
         stop 'CA_DIVDIST must be hist, shift_exp or normal'
      end if
      tdsdh = sqrt(2.0d0)
      call get_environment_variable('CA_TDSD', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) tdsdh
      call get_environment_variable('CA_TMIN', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) tminh
      call get_environment_variable('CA_TDMEAN', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) tdmh
      if (divmode.ge.1 .and. (surface.ne.'flat' .or.
     >     shape.ne.'empcyl'))
     >     stop 'CA_DIVDIST shift_exp/normal: flat, empcyl only'
      wslab = .false.
      call get_environment_variable('CA_WOUND', envv)
      if (envv(1:4) .eq. 'slab') wslab = .true.
c     2026: CA_WEVEN=1: cylindrical wound of even diameter 2*cir sites,
c     centred between sites (Cheng et al. 2006: diameter 100 pixels);
c     default: centred on a site, diameter 2*cir+1
      weven = .false.
      call get_environment_variable('CA_WEVEN', envv)
      if (envv(1:1) .eq. '1') weven = .true.
c     adhesion: from the cell-line lines of cell3d.data, overridden by
c     CA_ADH = none | move | stat | entry (legacy: b = stat, a = entry)
c     and CA_ADHQ = q. Codes: 0 none, 1 entry, 2 stat, 3 move.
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
         else if (envv(1:4).eq.'stat' .or. envv(1:2).eq.'b ') then
            adhmode = 2
         else if (envv(1:5).eq.'entry' .or. envv(1:2).eq.'a ') then
            adhmode = 1
         else
            stop 'CA_ADH must be none, move, stat or entry'
         end if
      end if
      call get_environment_variable('CA_ADHQ', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) adhq
      if (adhmode .eq. 0) adhq = 0.0d0
      if (adhq .lt. 0.0d0 .or. adhq .ge. 1.0d0) stop 'CA_ADHQ: 0<=q<1'
      if (adhmode.gt.0 .and. surface.ne.'flat')
     >     stop 'adhesion is implemented for flat boundaries only'
      stopfill = 2.0d0
      call get_environment_variable('CA_STOPFILL', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) stopfill
      fullout = .true.
      call get_environment_variable('CA_OUT', envv)
      if (envv(1:1) .eq. '0') fullout = .false.
c     CA_WDEPTH=h: the wound is cut only into the top h layers (open at
c     the top face z = npz, with a floor of tissue below); default npz
c     (through the whole depth, as before)
      iwdep = npz
      call get_environment_variable('CA_WDEPTH', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) iwdep
      if (iwdep .lt. 1 .or. iwdep .gt. npz) stop 'CA_WDEPTH: 1..npz'
      itrk = 0
      call get_environment_variable('CA_TRACK', envv)
      if (envv(1:1) .eq. '1') itrk = 1
      if (itrk .eq. 1) open(unit=46,file='track.dat',status='replace')
      idump = 0
      call get_environment_variable('CA_DUMP', envv)
      if (envv(1:1) .eq. '1') idump = 1
c     2026 v1.1: CA_CKPT = n writes the complete state to ckpt.bin
c     every n steps; CA_RESTART=1 continues a run from ckpt.bin. The
c     output files must first be cut back to the sizes stored in the
c     header of ckpt.bin and renamed to <name>.keep (see ckpt_run.py).
      nckpt = 0
      call get_environment_variable('CA_CKPT', envv)
      if (len_trim(envv) .gt. 0) read(envv,*) nckpt
      irst = 0
      call get_environment_variable('CA_RESTART', envv)
      if (envv(1:1) .eq. '1') irst = 1
c     2026: cell state = direction*10**7 + counter*10**4 + phase, with a
c     three-digit persistence / pause counter (at most 999 steps); the
c     new encoding is implemented for flat boundaries and the empcyl and
c     sparse seeding modes only
      if (nwait.gt.999 .or. nwait0.gt.999)
     >     stop 'nwait and nwait0 must be at most 999 steps'
      if (surface.ne.'flat' .or. (shape.ne.'empcyl' .and.
     >     shape.ne.'sparse'))
     >     stop 'this version: flat boundaries, empcyl or sparse only'
      num_held = 0
      half = .false.
      fillprev = 0.0d0
      dprev = 0.0d0
      dspprev = 0.0d0
      isoprev = 0.0d0
      newprev = 0.0d0
      nstprev = 0.0d0
      iseed8 = iseed
      call rng_setup(rngmode, iseed8, istream)
      call divdist_setup(divmode, tminh, tdmh, dt, istart, incr, part,
     >     tdsdh)
      write(6,'(a,i4,a,i4)') ' wound depth ',iwdep,' of ',npz
      if (weven) write(6,'(a,i4,a)') ' even wound diameter ',2*cir,
     >     ' sites (centred between sites)'
      write(6,'(a,i2,a,i8,a,l2,a,l2,a,i2,a,f7.4)') ' rng ',rngmode,
     >     ' stream ',istream,' randage',randage,' slab',wslab,
     >     ' adh ',adhmode,' q ',adhq
      open(unit=41,file='wound.dat',status='unknown')
      if (fullout) then
         open(unit=42,file='profile.dat',status='unknown')
         open(unit=43,file='slices.dat',status='unknown')
      end if
      open(unit=44,file='front.dat',status='unknown')
      write(44,'(a)') '# step days cells in_wound filled_frac '//
     >     'R_eq r10 r50 r90 (sites from wound axis/plane) '//
     >     'empty_nb_per_wound_cell isolated_frac new_cell_frac '//
     >     'new_tissue_frac'
      cxw=(npx+1)/2
      cyw=(npy+1)/2
      maxr=int(sqrt(real(cxw**2+cyw**2)))+1
      if (wslab) maxr=max(cxw,npx-cxw)+1
      call randmze(iseed)

c     Depending on the shape of initial seeding density of cells, call
c     the corresponding subroutine to implement this initial seeding.
c     (note: 'cylder' mean cylindrical seeding, 'sparse' means random
c     uniform seeding, 'stripe' means a substrate seeding, 'single': a
c     single cell, and the last is an empty cylinder surrounded by cells.)
c
      if (shape.eq.'cylder') then  
         call crl3d(x,y,out,incr,npx,npy,npz,part,dt,istart)    
      else if (shape.eq.'sparse') then
         call spr3d(x,y,out,incr,npx,npy,npz,part,dt,istart)
      else if (shape.eq.'stripe') then
         call stp3d(x,y,out,incr,npx,npy,npz,part,dt,istart)
      else if (shape.eq.'single') then
         call sgl3d(x,y,out,incr,npx,npy,npz,part,dt,istart)
      else if (shape .eq. 'empcyl') then
         call ecl3d(x,y,out,incr,npx,npy,npz,part,dt,istart)
      end if
c     2026: origin flags (all seeded cells are 'original')
      call org_init(npx,npy,npz)                                                                
c
c     If movie is true, then output file names in file "frame". These
c     names are then read later and used to identify files holding output
c     data (a 2D slice of the 3D cellular array) after each simulation 
c     step.
c
      if (movie) then
         open(unit=2,file=frame,status='NEW')
         do 190 i=1,(nstep*npz)+1
            i_flag=int(alog10(float(i))+1)
            goto (191,193,195,197),i_flag
 191        write(2,192) i
 192        format('000',i1)
            goto 190
 193        write(2,194) i
 194        format('00',i2)
            goto 190
 195        write(2,196) i
 196        format('0',i3)
            goto 190
 197        write(2,198) i
 198        format(i4)
 190     continue
         endfile 2
         rewind 2
c
c     Output the initial state of the cellular array, slice by slice, 
c     and its dimensions (if needed).
c
         do k=1,npz
            read(2,160) datfile
 160        format(a4)
            open(unit=7,file=datfile,status='new')
            do j=1,npy
               do i=1,npx
                  out2(i,j)=out(i,j,k)
c                 write(7,*) i,j,k,out(i,j,k)
               end do
            end do
            do i=1,npx
               write(7,28) (out2(i,j),j=1,npy)
 28            format(256I4)
            end do
            close(unit=7)
         end do
      end if

c      goto 8888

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
         cover=float(ncells)/float(mntot)
      else
         mntot=ntot
         cover=float(ncells)/float(ntot)
      end if
c
*     Before simulation starts, we have:
c
      iter=0
      full=.false.
c     2026: number of sites of the original wound
      nwnd = 0
      do l=st_height,min(end_height,npz)
         do k=1,npy
            do j=1,npx
               if (wslab) then
                  inwnd = abs(j-cxw) .le. cir
               else if (weven) then
                  inwnd = (2*(j-cxw)-1)**2+(2*(k-cyw)-1)**2 .le.
     >                 4*cir**2
               else
                  inwnd = (j-cxw)**2+(k-cyw)**2 .le. cir**2+1
               end if
               if (l .le. npz-iwdep) inwnd = .false.
               if (inwnd) nwnd = nwnd + 1
            end do
         end do
      end do
      if (nwnd .eq. 0) nwnd = 1
c
*     We open the file containing the coverage percentages, and output the
*     initial coverage value (yc03slow):
c
      open(unit=16,file=filcov,status='new')
      write(16,100) 0.0, cover
c
c     The following file contains the number of cells at each 
c     iteration (proliferec)= proliferation record:
c
      open(unit=11,file=prolif,status='new')
      write(11,130) 0.0, ncells
c
c     Output some info. about this simulation run by forming the names 
c     of two output files: 'RUNID.hst' which stores the values
c     of all input parameters; & 'RUNID.out' that stores all outputs 
c     (iteration, number of cells, surface coverage, and average speed) 
c     in one file.
c
      HISTORY = RUNID//'.hst'
      OUTFILE = RUNID//'.out'
*
      open(unit=17,file=HISTORY,status='new')
      open(unit=27,file=OUTFILE,status='new')
c
c     Now, write the input data into the history file.
c
      write(17,901) RUNID(1:7),npx,npy,npz,conf,mask,shape,ncells,
     1 nwait,nwait0,fac,his1,his2,his3,awg7,aw7,awg(1),awg(2),awg(3),
     2 awg(4),awg(5),awg(6),motion,movie,surface,onedim,twodim,mntot

 901  format(//' *** Sequential Simulation of the 3D Proliferation and', 
     1     1X,'and Migration of Mammalian Cells ***',//,
     1 ' *** RUNID : ',A7,'  ***',//,
     1 'X Dimension                                = ',I5,/,
     1 'Y Dimension                                = ',I5,/,
     2 'Z dimension                                = ',I5,/,
     2 'Percent required to reach confluence       = ',G12.6,/,
     2 'Mask (true/false)                          = ',L5,/,
     2 'Shape of initial seed distribution         = ',A6,/,
     3 'Number of cells                            = ',I9,/,
     3 'Nwait                                      = ',I5,/,
     3 'Nwait0                                     = ',I5,/,
     3 'Speed factor                               = ',I5,/,
     4 '% of cells having division b/w 12 & 18 hrs = ',G12.6,/,
     4 '% of cells having division b/w 18 & 24 hrs = ',G12.6,/,
     4 '% of cells having division b/w 24 & 30 hrs = ',G12.6,/,
     4 'Average weight factor (growth)             = ',G12.6,/,
     5 'Average weight factor (motion)             = ',G12.6,/,
     5 'Growth probability to a free eastern site  = ',G12.6,/,
     5 'Growth probability to a free northern site = ',G12.6,/,
     5 'Growth probability to a free western site  = ',G12.6,/,
     6 'Growth probability to a free southern site = ',G12.6,/,
     6 'Growth probability to a free site above    = ',G12.6,/,
     6 'Growth probability to a free site below    = ',G12.6,/,
     6 'Motion (true/false)                        = ',L5,/,
     7 'Movie (true/false)                         = ',L5,/,
     7 'Surface of simulation                      = ',A4,/,
     7 'Which 1 dimension has periodic connections = ',A1,/,
     7 'Which 2 dims. have periodic boundaries     = ',A2,/,
     8 'Total number of computational sites        = ',I10)
c
c     If motion of cells is simulated, we compute the average speed of 
c     locomotion at the end of each step and is then written in file 
c     "avgspd" (ys03slow). Likewise for average number of collisions
c     (ycollide):
c 
      if (motion) open(unit=10,file=avgspd,status='new')
      if (motion) open(unit=12,file=collavg,status='new')
c
c     Output data in one file, OUTFILE, formatted for KaleidaGraph or
c     any other graphing/plotting software:
c     
      write(27,943) TAB,TAB,RUNID,TAB,RUNID,TAB,RUNID
 943  format('Iteration',A1,'Days',A1,'Cells--',A7,A1,'Confl--',A7,A1,
     1     'Speed--',A7)
c
c     ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
c     This Is The MAIN Do-While Loop For The Simulation Of Cell Growth 
c     And Motion: Let The Simulation Run!
c     ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
c
c     2026 v1.1: restart from a checkpoint. The set-up above has run as
c     for a new run (same random numbers); its state is now replaced by
c     the saved one, and the output files are reattached.
      ius(1)=10
      ius(2)=11
      ius(3)=12
      ius(4)=16
      ius(5)=27
      ius(6)=41
      ius(7)=44
      fnm(1)=avgspd
      fnm(2)=prolif
      fnm(3)=collavg
      fnm(4)=filcov
      fnm(5)=OUTFILE
      fnm(6)='wound.dat'
      fnm(7)='front.dat'
      if ((nckpt.gt.0 .or. irst.eq.1) .and. (movie .or. fullout .or.
     >     itrk.eq.1 .or. idump.eq.1))
     >     stop 'checkpoint: not with movie, CA_OUT=1, TRACK, DUMP'
      if (irst .eq. 1) then
         open(unit=47,file='ckpt.bin',access='stream',
     >        form='unformatted',status='old',iostat=iost)
         if (iost .ne. 0) stop 'CA_RESTART=1 but no ckpt.bin'
         read(47) ihdr, fsz
         if (ihdr(1).ne.20261114 .or. ihdr(3).ne.npx .or.
     >        ihdr(4).ne.npy .or. ihdr(5).ne.npz)
     >        stop 'ckpt.bin does not match this build'
         iter = int(ihdr(6))
         read(47) x
         call org_load(47)
         call rng_load(47)
         read(47) icrng, num_held, num_coll, ncells, num, cover, pix,
     >        avgpix, avgcoll
         read(47) half, t50h, dsp50, iso50, new50, nst50, fillprev,
     >        dprev, dspprev, isoprev, newprev, nstprev
         close(47)
         y = x
         do iu=1,7
            inquire(unit=ius(iu), opened=uop)
            if (uop) then
               close(ius(iu), status='delete')
               call rename(trim(fnm(iu))//'.keep', trim(fnm(iu)), iost)
               if (iost .ne. 0) stop 'restart: <file>.keep missing'
               open(unit=ius(iu), file=trim(fnm(iu)), status='old',
     >              position='append')
            end if
         end do
         write(6,*) 'restarted from ckpt.bin after step ', iter
      end if
c
      do while (.not. full)
c      
*     Increment the iteration count; mostep is used to determine whether
*     the current iteration is a motion step, then compute the corresponding
*     number of days since the simulation started.
c
         iter=iter+1
         mostep=mod(iter,fac)
         d_ay=iter/day_fac

c         write(6,*) mostep
c         goto 9999
c
c     At the beginning of each simulation step, out( , , ) array is set 
c     to zero, if movie is true.
c
         if (movie) then
            do 47 l=1,npz
               do 45 k=1,npy
                  do 43 j=1,npx
                     out(j,k,l)=0
 43               continue
 45            continue
 47         continue
         end if
c
c     The rows, columns, & (x,y) surfaces are randomly ordered 
c     (or scrambled!).
c
         call scramble3d(pt_mark,rowmat,colmat,xymat,npx,npy,npz)
c
c     If motion is also simulated, then see if cells can move in this step
c     (this depends on the speed factor used = fac, and thus the value of 
c     mostep). If they cannot move, then call stay3d to update their state.
c     From their state and depending on the simulated surface, call the 
c     appropriate growth routine (when count > 0).
c
         if (motion) then
            if (mostep.ne.0) then
               call stay3d(x,y,colmat,rowmat,xymat,npx,npy,npz,xx,yy,         
     1              zz,ntot,count)
               if (surface.eq.'flat') then
                  do 69 j=1,count
                     call growft3d(x,xx(j),yy(j),zz(j),incr,npx,npy,       
     1                    npz,part,dt,istart)
 69               continue
               else if (surface.eq.'tori') then
                  do 60 j=1,count
                     call growtr3d(x,xx(j),yy(j),zz(j),incr,npx,npy,
     1                    npz,part,dt,istart)
 60               continue
               else if (surface.eq.'p_2D') then
                  do 57 j=1,count
                     call growtd3d(x,xx(j),yy(j),zz(j),incr,npx,npy,
     1                    npz,part,dt,istart)
 57               continue
               else
                  do 55 j=1,count
                     call growtu3d(x,xx(j),yy(j),zz(j),incr,npx,npy,
     1                    npz,part,dt,istart)
 55               continue
               end if
c             
            else
c
c     If cells can move during this step, then depending on the simulated 
c     surface, we call first the appropriate motion routine, then 
c     the corresponding growth routine, and in between compute the average 
c     speed of locomotion of all cells during this step.
c
               if (surface.eq.'flat') then
                  call moveft3d(x,y,count,xx,yy,zz,npx,npy,npz,ntot,   
     1                 rowmat,colmat,xymat,pix,num)
               else if (surface.eq.'tori') then
                  call movetr3d(x,y,count,xx,yy,zz,npx,npy,npz,ntot,
     1                 rowmat,colmat,xymat,pix,num)
               else if (surface.eq.'p_2D') then
                  call movetd3d(x,y,count,xx,yy,zz,npx,npy,npz,ntot,
     1                 rowmat,colmat,xymat,pix,num)
               else
                  call movetu3d(x,y,count,xx,yy,zz,npx,npy,npz,ntot,
     1                 rowmat,colmat,xymat,pix,num)
               end if
c
               cell_count = 0
               do l=1,npz
                  do k=1,npy
                     do j=1,npx
                        if (x(j,k,l) .ne. 0 .and. x(j,k,l) .ne. 9999) 
     1                       then
                           cell_count = cell_count + 1
                        end if
                     end do
                  end do
               end do
               num = cell_count
c
               avgpix=pix/num
               avgcoll = (num_coll * 60.0)/(real(num) * dt_min)
c
               write(10,88) d_ay, avgpix * max_speed
c               write(10,88) d_ay,avgpix 
               write(12,88) d_ay, avgcoll
 88            format(F10.6,4X,F11.6)
c               write(10,100) iter,d_ay,avgpix
               if (surface.eq.'flat') then
                  do 70 j=1,count
                     call growft3d(x,xx(j),yy(j),zz(j),incr,npx,npy,
     1                    npz,part,dt,istart)
 70               continue
               else if (surface.eq.'tori') then
                  do 72 j=1,count
                     call growtr3d(x,xx(j),yy(j),zz(j),incr,npx,npy,
     1                    npz,part,dt,istart)
 72               continue
               else if (surface.eq.'p_2D') then
                  do 71 j=1,count
                     call growtd3d(x,xx(j),yy(j),zz(j),incr,npx,npy,
     1                    npz,part,dt,istart)
 71               continue
               else
                  do 74 j=1,count
                     call growtu3d(x,xx(j),yy(j),zz(j),incr,npx,npy,
     1                    npz,part,dt,istart)
 74               continue
               end if
            end if
c
c     If motion of cells is not simulated, call stay3d to update the state 
c     of every cell that is not ready for division (ie, growth). Then, 
c     depending on the simulated surface, call the appropriate growth 
c     routine (when count > 0).
c     
         else
            call stay3d(x,y,colmat,rowmat,xymat,npx,npy,npz,xx,yy,
     1           zz,ntot,count)
            if (surface.eq.'flat') then
               do 300 j=1,count
                  call growft3d(x,xx(j),yy(j),zz(j),incr,npx,npy,
     1                 npz,part,dt,istart)
 300           continue
            else if (surface.eq.'tori') then
               do 310 j=1,count
                  call growtr3d(x,xx(j),yy(j),zz(j),incr,npx,npy,
     1                 npz,part,dt,istart)
 310           continue
            else if (surface.eq.'p_2D') then
               do 315 j=1,count
                  call growtd3d(x,xx(j),yy(j),zz(j),incr,npx,npy,
     1                 npz,part,dt,istart)
 315           continue
            else
               do 320 j=1,count
                  call growtu3d(x,xx(j),yy(j),zz(j),incr,npx,npy,
     1                 npz,part,dt,istart)
 320           continue
             end if
c
         end if
c
c     Save the newly obtained cellular array after simulating one step
c     of cell growth and/or motion.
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
c     wound test: cells inside the original wound (r**2 <= cir**2+1)
c     and, every 0.5 day, the radial occupancy profile
c
         nin = 0
         nefsum = 0
         niso = 0
         nnew = 0
         nnst = 0
         do ir=0,maxr
            ibin(ir)=0
            obin(ir)=0
         end do
         do l=1,npz
            do k=1,npy
               do j=1,npx
                  if (wslab) then
                     ir = abs(j-cxw)
                     inwnd = ir .le. cir
                  else if (weven) then
                     ir = int(sqrt(real((j-cxw)-0.5)**2+
     >                    real((k-cyw)-0.5)**2))
                     inwnd = (2*(j-cxw)-1)**2+(2*(k-cyw)-1)**2 .le.
     >                    4*cir**2
                  else
                     ir = int(sqrt(real((j-cxw)**2+(k-cyw)**2)))
                     inwnd = (j-cxw)**2+(k-cyw)**2 .le. cir**2+1
                  end if
c     2026: the occupancy profile uses only the layers of the wound depth
                  if (l .gt. npz-iwdep) ibin(ir) = ibin(ir) + 1
                  if (x(j,k,l).ne.0 .and. x(j,k,l).ne.9999) then
                     if (l .gt. npz-iwdep) obin(ir) = obin(ir) + 1
                     if (inwnd .and. l.ge.st_height .and.
     >                    l.le.end_height .and. l.gt.npz-iwdep) then
                        nin = nin + 1
c     2026: dispersion of the cells in the wound: empty neighbour
c     sites (of 6; walls and masked sites are not empty) and isolated
c     cells (no occupied neighbour site)
                        call nbcount(x,npx,npy,npz,j,k,l,nnb)
                        call emcount(x,npx,npy,npz,j,k,l,nem)
                        nefsum = nefsum + nem
                        if (nnb .eq. 0) niso = niso + 1
c     2026: cells born after seeding (orgtrack) among the wound cells
                        if (org_get(j,k,l) .eq. 1) then
                           nnew = nnew + 1
c     new tissue: a stationary cell born after seeding
c     (state 0 only: the collision state 7 is a short pause of a
c     migrating cell, not tissue)
                           if (x(j,k,l)/10000000 .eq. 0)
     >                          nnst = nnst + 1
                        end if
                     end if
                  end if
               end do
            end do
         end do
         write(41,'(i7,f10.4,2i10)') iter, d_ay, ncells, nin
c     2026: front position: first distance from the axis (plane) at
c     which the occupancy reaches 0.1, 0.5, 0.9 (linear interpolation)
         do ir=0,maxr
            occ(ir) = 0.0d0
            if (ibin(ir).gt.0) occ(ir)=dble(obin(ir))/dble(ibin(ir))
         end do
         do ilev=1,3
            rlev(ilev) = dble(maxr)
            do ir=0,maxr
               if (occ(ir) .ge. xlev(ilev)) then
                  if (ir .eq. 0) then
                     rlev(ilev) = 0.0d0
                  else
                     dd = occ(ir) - occ(ir-1)
                     if (dd .le. 0.0d0) dd = 1.0d0
                     rlev(ilev) = dble(ir-1) +
     >                    (xlev(ilev)-occ(ir-1))/dd
                  end if
                  goto 611
               end if
            end do
 611        continue
         end do
         fillf = dble(nin)/dble(nwnd)
         if (wslab) then
            req = dble(cir)*(1.0d0-fillf)
         else
            req = dble(cir)*sqrt(max(0.0d0,1.0d0-fillf))
         end if
         disp = 0.0d0
         fiso = 0.0d0
         fnew = 0.0d0
         fnst = 0.0d0
         if (nin .gt. 0) then
            disp = dble(nefsum)/dble(nin)
            fiso = dble(niso)/dble(nin)
            fnew = dble(nnew)/dble(nin)
            fnst = dble(nnst)/dble(nin)
         end if
c     values at exactly half filling, interpolated between the two steps
c     that bracket fillf = 0.5
         if (.not.half .and. fillf.ge.0.5d0) then
            if (fillprev .lt. 0.5d0 .and. fillf .gt. fillprev) then
               wgt = (0.5d0-fillprev)/(fillf-fillprev)
            else
               wgt = 1.0d0
            end if
            t50h  = dprev + wgt*(d_ay-dprev)
            dsp50 = dspprev + wgt*(disp-dspprev)
            iso50 = isoprev + wgt*(fiso-isoprev)
            new50 = newprev + wgt*(fnew-newprev)
            nst50 = nstprev + wgt*(fnst-nstprev)
            half = .true.
         end if
         fillprev = fillf
         dprev = d_ay
         dspprev = disp
         isoprev = fiso
         newprev = fnew
         nstprev = fnst
         write(44,'(i7,f10.4,2i10,f9.5,4f9.3,4f9.4)') iter, d_ay,
     >        ncells, nin, fillf, req, rlev(1), rlev(2), rlev(3),
     >        disp, fiso, fnew, fnst
         if (fillf .ge. stopfill) full = .true.
c     test only: CA_TRACK=1 writes every occupied site at every step
         if (itrk .eq. 1) then
            do l=1,npz
               do k=1,npy
                  do j=1,npx
                     if (x(j,k,l).ne.0 .and. x(j,k,l).ne.9999)
     >                    write(46,'(i7,3i5,i10)') iter,j,k,l,x(j,k,l)
                  end do
               end do
            end do
         end if
         if (fullout .and. mod(iter,12*ndtinv) .eq. 0) then
            do ir=0,maxr
               if (ibin(ir).gt.0) write(42,'(f8.3,i5,f9.5)') d_ay, ir,
     >              real(obin(ir))/real(ibin(ir))
            end do
         end if
c     2026: CA_DUMP=1 writes the whole array every 0.5 day (and at the
c     first step) to occ_<step>.bin, one byte per site, x fastest:
c     0 empty, 1 moving cell, 2 stationary cell, 3 masked; 4 is added
c     for a cell born after seeding (5 moving, 6 stationary)
         if (idump.eq.1 .and. (mod(iter,12*ndtinv).eq.0 .or.
     >        iter.eq.1)) then
            write(dname,'(a,i6.6,a)') 'occ_',iter,'.bin'
            open(unit=45,file=dname,access='stream',
     >           form='unformatted',status='replace')
            do l=1,npz
               do k=1,npy
                  do j=1,npx
                     if (x(j,k,l).eq.0) then
                        ob = 0
                     else if (x(j,k,l).eq.9999) then
                        ob = 3
c     (a cell in the collision state 7 is a migrating cell in a short
c     pause and is shown as moving)
                     else if (x(j,k,l)/10000000 .eq. 0) then
                        ob = 2
                     else
                        ob = 1
                     end if
                     if (ob.eq.1 .or. ob.eq.2)
     >                    ob = ob + 4*org_get(j,k,l)
                     write(45) ob
                  end do
               end do
            end do
            close(45)
         end if
         if (fullout .and. (mod(iter,6*ndtinv).eq.0 .or. iter.eq.1))
     >        then
            write(43,'(f8.3)') d_ay
            do k=1,npy
               write(43,'(400i1)') (min(1,x(j,k,npz/2)),j=1,npx)
            end do
         end if
         if (d_ay .ge. maxdays) full = .true.
c   
c     Compute the coverage percentage at the end of this simulation step 
c     both when the mask is true and false.
c
         if (mask) then
            cover=float(ncells)/float(mntot)
         else  
            cover=float(ncells)/float(ntot)
         end if
c 
*     Then, output the above coverage percentage:
c
c     write(16,100) cover, avgpix, avgcoll
         write(16,100) d_ay, cover
 100     FORMAT(F10.6,4X,F9.6)
c
         if (mostep .eq. 0) then
            write(6,*) iter, d_ay, cover, avgpix, avgcoll
c     write(6,*) d_ay, ncells, avgpix*max_speed, avgcoll
         end if
c  
c     If movie is true, then set each occupied site to 1 (for display
c     and visualization purposes):
c
         if (movie) then
            do 450 l=1,npz
               do 470 k=1,npy
                  do 490 j=1,npx
                     if (x(j,k,l).ne.0.and.x(j,k,l).ne.9999) then
                        out(j,k,l)=1
                     end if
 490              continue
 470           continue
 450        continue
c     
c     When motion/proliferation are (is) simulated and movie is true, 
c     then output the current 3D cellular array in a format convenient
c     for use by the 3D visualization software (each 2D slice is 
c     written into a separate file):
c
            if (d_ay .ge. 6.0) then
               do l=1,npz
                  read(2,160) datfile
                  open(unit=8,file=datfile,status='new')
                  do j=1,npy
                     do k=1,npx
                        out2(k,j)=out(k,j,l)
c     write(8,*) k,j,l,out(k,j,l)
                     end do
                  end do
                  do k=1,npx
                     write(8,28) (out2(k,j),j=1,npy)
                  end do
                  close(unit=8)
               end do
               goto 8888
            end if
         end if
c     
c     
c     Output data in OUTFILE and prolif for plotting purposes 
c     (KaleidaGraph):
c
         if (mostep .eq. 0) then
            write(27,944) iter,TAB,TAB,TAB,d_ay,TAB,ncells,TAB,
     1           TAB,TAB,TAB,cover,TAB,TAB,TAB,TAB,TAB,avgpix
         else
            write(27,944) iter,TAB,TAB,TAB,d_ay,TAB,ncells,TAB,
     1           TAB,TAB,TAB,cover,TAB,TAB,TAB,TAB,TAB,0.0
         endif
 944     FORMAT(I5,3(A1),F7.4,A1,I9,4(A1),F9.6,5(A1),F9.6)
c
         write(11,130) d_ay, ncells
c     write(11,100) cover, avgcoll
 130     format(F9.6,4X,I12)
c 
c     If 99% < confluence >= 1.0 is reached, then stop the simulation 
c     and exit the main while loop.
c
         if ((cover .gt. conf) .and. (cover .le. 1.0)) then
            full = .true.
         end if
c     2026 v1.1: checkpoint after a complete step (written to ckpt.tmp,
c     then renamed, so ckpt.bin is always a complete checkpoint)
         if (nckpt .gt. 0 .and. .not. full) then
            if (mod(iter,nckpt) .eq. 0) then
               do iu=1,7
                  fsz(iu) = -1
                  inquire(unit=ius(iu), opened=uop)
                  if (uop) then
                     flush(ius(iu))
                     inquire(unit=ius(iu), size=fsz(iu))
                  end if
               end do
               ihdr(1) = 20261114
               ihdr(2) = 1
               ihdr(3) = npx
               ihdr(4) = npy
               ihdr(5) = npz
               ihdr(6) = iter
               open(unit=47,file='ckpt.tmp',access='stream',
     >              form='unformatted',status='replace')
               write(47) ihdr, fsz
               write(47) x
               call org_save(47)
               call rng_save(47)
               write(47) icrng, num_held, num_coll, ncells, num, cover,
     >              pix, avgpix, avgcoll
               write(47) half, t50h, dsp50, iso50, new50, nst50,
     >              fillprev, dprev, dspprev, isoprev, newprev, nstprev
               close(47)
               call rename('ckpt.tmp', 'ckpt.bin', iost)
            end if
         end if
c
c     
c 9999 continue
c
      end do
*
c      
c     In case of motion, close unit 10 containing average speed of cells
c     and unit 12 containing average number of collisions.
*
      if (motion) close(unit=10)
      if (motion) close(unit=12)
c
c     Even if motion was not simulated during the final step & movie still 
c     true, output the contents of the cellular array at the end of 
c     the simulation:
c
      if (movie) then
         final=mod(iter,fac)
         if (fac .ne. 1 .and. final .ne. 0) then
            do k=1,npz
               read(2,160) datfile
               open(unit=9,file=datfile,status='new')
               do j=1,npy
                  do i=1,npx
                     out2(i,j)=out(i,j,k)
c     write(9,*) i,j,k,out(i,j,k)
                  end do
               end do
               do i=1,npx
                  write(9,28) (out2(i,j),j=1,npy)
               end do
               close(unit=9)
            end do
         end if
      end if
c
c     Close the remaining opened files:
c
      close(unit=11)
      close(unit=16)
      close(unit=17)
      close(unit=27)
c
c     Output the total number of random numbers used:
c
c     2026: report the number of draws and R = draws per site
      write(6,*)
      write(6,*) 'Total number of random numbers generated is: ', icrng
      write(6,*) 'Moves held back by adhesion (rule move): ', num_held
      if (half) then
         write(6,'(a,f9.4,a,f7.4,a,f7.4,a,f7.4)')
     >        ' At half filling: day ', t50h,
     >        '  empty neighbours per wound cell ', dsp50,
     >        '  isolated fraction ', iso50,
     >        '  new-cell fraction ', new50
         write(6,'(a,f7.4)') ' At half filling: new-tissue fraction '//
     >        '(stationary cells born after seeding) ', nst50
      else
         write(6,'(a)') ' At half filling: not reached'
      end if
      write(6,'(a,f10.4)') ' R = draws / sites = ', dble(icrng)/
     >     dble(npx*npy*npz)
      write(6,*) 'Time steps: ', iter, '   days: ', d_ay
c
c     Obtain the CPU time of the program (in milliseconds):
c
c     call date_and_time(values=ctime)
      prog_finish = etime(tarray)
      write(6,*)
      write(6,*)'CPU Time--in seconds--is: ',prog_finish - prog_start
c
c     THE END of the program!
c
 8888 stop
      end
















