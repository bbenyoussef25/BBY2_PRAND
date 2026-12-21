# MPI wound code (Paper 4): the Paper 1 wound model on the slab decomposition.
#   make NPX=200 NPY=200 NPZ=25 DTINV=6     # slab per rank; global z = NPZ * P
#   mpirun -np 4 ./product                  # in a folder with cell3d.data
# After changing a size: "make clean" first.
FC      = mpif90
CC      = mpicc
FFLAGS  = -O2 -std=legacy -fallow-argument-mismatch -mcmodel=medium -ffpe-summary=none
F90FLAGS= -O2 -ffpe-summary=none
NPX ?= 64
NPY ?= 64
NPZ ?= 16
DTINV ?= 5

OBJS = philox_c.o ca_streams.o prng_streams.o rng_mpi.o divdist.o data3d.o \
       wgeom.o nbr3d.o ecl3d.o stay3d.o moveft3d.o movdir3d.o growft3d.o \
       scramble3d.o xchg.o main3d.o

product: $(OBJS)
	$(FC) -mcmodel=medium -o $@ $(OBJS)

size.inc: Makefile
	printf '      parameter (npx=%d, npy=%d, npz=%d)\n' $(NPX) $(NPY) $(NPZ) > size.inc
dtinv.inc: Makefile
	printf '      integer*4 ndtinv\n      parameter (ndtinv=%d)\n' $(DTINV) > dtinv.inc

main3d.o: main3d.f size.inc dtinv.inc
	$(FC) $(FFLAGS) -c $<
%.o: %.f
	$(FC) $(FFLAGS) -c $<
philox_c.o: philox_c.c
	$(CC) -O2 -I. -c $<
ca_streams.o: ca_streams.f90
	$(FC) $(F90FLAGS) -c $<
prng_streams.o: prng_streams.f90
	$(FC) $(F90FLAGS) -c $<
rng_mpi.o: rng_mpi.f90 ca_streams.o prng_streams.o
	$(FC) $(F90FLAGS) -c $<
divdist.o: divdist.f90
	$(FC) $(F90FLAGS) -c $<

clean:
	rm -f *.o *.mod product size.inc dtinv.inc
.PHONY: clean
