      block data
c
      implicit    none
c
      integer     nwait0,nwait,cir,height
      integer     fac,st_height,end_height
      integer     ncells
      integer*8   iseed,icrng
      real        his1,his2,his3,conf
      real        aw7,awg7,awg(6)
      logical     motion,mask
      character*1 onedim
      character*2 twodim
      character*4 surface
      character*6 shape
c
*     COMMON data blocks:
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
c
c     Variable Initialization:
c     ------------------------
c
      data iseed /123/
      data ncells /20/
      data nwait0,nwait /2,2/
      data cir /30/
      data height /1/
      data his1,his2,his3 /0.64,0.32,0.04/
      data fac /2/
      data conf /0.99993/
      data aw7,awg7 /0.0,0.0/
      data st_height,end_height /1,8/
      data motion /.true./
      data mask /.false./
      data shape /'cylder'/
      data surface /'flat'/
      data onedim,twodim /'x','yz'/
      data awg /4*1.0,2*1.0/
      data icrng /0/
c
c     Variable Description:
c     ------------------------
c     The initial seed for random number generation (iseed).
c     ncells : number of cells.
c     nwait: number of time steps before cell changes direction.
c     nwait0: # of time steps in stationary state before cell " " .
c
c     icrng: To count the total number of random numbers generated.
c
c     cir: Radius of disk (cylinder) used for uniform central seeding.
c
c     Height of the stripe used as an initial seed of cells.
c
c     Distribution of cell division times: his1, his2, and his3.
c
c     fac: is a speed factor; conf: is the max. percentage of surface coverage.
c     awg7: average weight factor for growth.
c      aw7: average weight factor for motion.
c
c     Starting and ending values of the height of disk used for uniform
c     central seeding. Remember that: length of cylinder=(end_height+1) - 
c     st_height = npz.
c
c     Is motion to be simulated? masking of sites true? 
c
c     shape: of initial seed distribution:cylder (for cylinder), sparse,
c     single, empcyl (for empty cylinder), stripe,...
c
c     typ of surface used: flat --> indicates fixed boundaries in all dims.;
c     tori --> periodic boundaries in all dims.; p_2D --> periodic 
c     boundaries in 2 of the 3 dimensions; and p_1D --> periodic boundary
c     in 1 of the 3 dims.
c      
c     onedim: specifies which one dimension (x,y, or z) of the cellular 
c     array has a periodic boundary connection; and twodim: which 2 of
c     the 3 (xy, xz, or yz).
c
c     awg(6): Growth probabilities of a cell to a free site that is to 
c     the east, north, west, south, above, and below an occupied one.
c
      end
