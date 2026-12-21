# Serial wound healing code with the stream layer

The serial code of the earlier study (version 1.3) with the stream layer. With `CA_RNG=mlcg` (default) and
`CA_RNG=mrg` it is identical bit for bit to the frozen version 1.3. `CA_RNG=philox` adds Philox4x32-10 with the key
(CA_STREAM, 0).

    make product        # reads cell3d.data and the CA_* environment variables (see main3d.f and ../kit/inputs/sweep.env)
    ./product

The lattice size is set in `Makefile`. `euler_lotka.py` computes the exponential growth rate of Table 1.
