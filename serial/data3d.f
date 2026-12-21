      block data
c
      implicit    none
c
      integer*4   nwait0,nwait,cir,height,ranged
      integer*4   fac,st_height,end_height
      integer*4   ncells
      integer*8   iseed,icrng
      real*4      his1,his2,his3,conf
      real*8      aw7,awg7,awg(6)
      logical     motion,mask,movie
      character*1 onedim
      character*2 twodim
      character*4 surface
      character*6 shape
      character*10 filcov,avgspd,frame
c
*     COMMON data blocks:
*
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
c
*     Variable Initialization:
*
c     The initial seed for random number generation:
c
      data iseed /123/
      data ncells /13/
      data nwait0,nwait /1,1/
c
c     To count the total number of random numbers generated:
c
      data icrng /0/
c
c     Radius of disk (circle) used for uniform central seeding:
c
      data cir /60/
c
c     Height of the stripe used as an initial seed of cells.
c
      data height /1/
      data ranged /101/
c
c     Distribution of cell division times:
c 
      data his1,his2,his3 /0.64,0.32,0.04/
c
c     fac: is a speed factor; fac: is the max. percentage of surface coverage:
c
      data fac /1/
      data conf /0.9999/
      data aw7,awg7 /0.0,0.0/
c
c     Starting and ending values of the height of disk used for uniform
c     central seeding:
c
      data st_height,end_height /1,128/
c
c     Is motion to be simulated? masking of sites true? and movie to
c     be made?
c
      data motion /.true./
      data mask /.false./
      data movie /.false./
c
c     shape of initial seed distribution:cylder,sparse,single,empcyl,stripe,...
c
      data shape /'sparse'/
c
c     typ of surface used: flat --> indicates fixed boundaries in all dims.;
c     tori --> periodic boundaries in all dims.; p_2D --> periodic 
c     boundaries in 2 of the 3 dimensions; and p_1D --> periodic boundary
c     in 1 of the 3 dims.
c      
      data surface /'flat'/
c
c     onedim specifies which one dimension (x,y, or z) of the cellular 
c     array has a periodic boundary connection; and twodim which 2 of
c     the 3 (xy, xz, or yz):
c
      data onedim,twodim /'x','xy'/
c
c     Name of important output datafiles:(yc* = coverage data, ys* = average 
c     cell population speed, yf* = cellular array for visualization.)
c
      data filcov /'yc03slow'/
      data avgspd /'ys03slow'/
      data frame /'yf03slow'/
c
c     Growth probabilities of a cell to a free site that is to the east,
c     north, west, south, above, and below an occupied one:
c
      data awg /4*1.0,2*1.0/
c
      end
