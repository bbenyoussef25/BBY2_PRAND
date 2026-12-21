# Paper 1 wound code: serial 3D tissue-growth CA with wound seeding,
# MRG32k3a option, random initial cycle ages, planar wound, front output
# and cell-cell adhesion (2026).
#
#   make NPX=128 NPY=128 NPZ=128     # array size
#   make ... DTINV=6                 # time steps per hour (default 5: dt = 0.2 h)
#   ./product                        # reads cell3d.data
#
# After changing the size or DTINV: "make clean" first.
FC     = gfortran
FFLAGS = -O2 -mcmodel=medium -std=legacy -ffpe-summary=none
NPX ?= 128
NPY ?= 128
NPZ ?= 128
DTINV ?= 5

OBJS = philox_c.o ca_streams.o prng_streams.o divdist.o orgtrack.o adhere3d.o main3d.o data3d.o crl3d.o scramble3d.o stay3d.o moveft3d.o \
       rng_p1.o movdir3d.o growft3d.o movetr3d.o movetd3d.o growtr3d.o \
       growtd3d.o randmze.o sgl3d.o spr3d.o stp3d.o growtu3d.o \
       movetu3d.o ecl3d.o

product: $(OBJS)
	$(FC) -o $@ $(OBJS)

size.inc: Makefile
	printf '      parameter (npx=%d, npy=%d, npz=%d)\n' $(NPX) $(NPY) $(NPZ) > size.inc

dtinv.inc: Makefile
	printf '      integer*4 ndtinv\n      parameter (ndtinv=%d)\n' $(DTINV) > dtinv.inc

main3d.o: main3d.f size.inc dtinv.inc
	$(FC) $(FFLAGS) -c $<

%.o: %.f
	$(FC) $(FFLAGS) -c $<

prng_streams.o: prng_streams.f90
	$(FC) -O2 -ffpe-summary=none -c $<

philox_c.o: philox_c.c
	gcc -O2 -I. -c $<

ca_streams.o: ca_streams.f90
	$(FC) -O2 -ffpe-summary=none -c $<

rng_p1.o: rng_p1.f90 prng_streams.o ca_streams.o
	$(FC) -O2 -ffpe-summary=none -c $<

orgtrack.o: orgtrack.f90
	$(FC) -O2 -ffpe-summary=none -c $<

divdist.o: divdist.f90
	$(FC) -O2 -ffpe-summary=none -c $<

# remove the output files of a run
clean-run:
	rm -f 0* y* proliferec *.dat test0* growth.dat

clean:
	rm -f *.o *.mod product size.inc dtinv.inc

.PHONY: clean clean-run
