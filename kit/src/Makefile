# Parallel 3D tissue-growth CA (slab decomposition, MPI) with three
# random-number stream constructions (leap | block | mrg | philox; see rng_arms.f90).
#
#   make NPX=128 NPY=128 NPZ=8      # per-rank slab: 128 x 128 x 8
#                                    # global array = NPX x NPY x (NPZ*P)
#   mpirun -np 16 ./product          # P = 16 ranks
#
# Changing the size: "make clean" first (size.inc is regenerated).
FC      = mpif90
FFLAGS  = -O2 -std=legacy -fallow-argument-mismatch -ffixed-line-length-132 -mcmodel=medium
F90FLAGS= -O2 -mcmodel=medium
NPX ?= 16
NPY ?= 16
NPZ ?= 8

OBJS = philox_c.o ca_streams.o prng_streams.o rng_arms.o main3d.o data3d.o crl3d.o scramble3d.o \
       stay3d.o moveft3d.o movdir3d.o growft3d.o spr3d.o ecl3d.o \
       power_mod.o xchg.o

product: $(OBJS)
	$(FC) -mcmodel=medium -o $@ $(OBJS)

size.inc: Makefile
	printf '      parameter (npx=%d, npy=%d, npz=%d)\n' $(NPX) $(NPY) $(NPZ) > size.inc

main3d.o: main3d.f size.inc
	$(FC) $(FFLAGS) -c $<

%.o: %.f
	$(FC) $(FFLAGS) -c $<

prng_streams.o: prng_streams.f90
	$(FC) $(F90FLAGS) -c $<

philox_c.o: philox_c.c
	mpicc -O2 -I. -c $<

ca_streams.o: ca_streams.f90
	$(FC) $(F90FLAGS) -c $<

rng_arms.o: rng_arms.f90 prng_streams.o ca_streams.o
	$(FC) $(F90FLAGS) -c $<

clean:
	rm -f *.o *.mod product size.inc

.PHONY: clean
