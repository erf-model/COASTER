# WW3_ABL

ERF coupled to WaveWatch III (WW3), with no ocean model: a periodic, neutral
atmospheric boundary layer over water. WW3 is forced with ERF's 10 m wind and
returns the significant wave height and mean wavelength, from which ERF's
surface layer computes the sea-surface roughness
(`erf.most.roughness_type_sea = wave_coupled`).

## Build

COASTER with WW3:

    cmake -S . -B build -DCOASTER_ENABLE_WW3=ON
    cmake --build build -j

WW3, from the `erf-model/WW3` fork in `Submodules/WW3`, built with its MPI
switch (see the COASTER documentation, `CouplingToWW3.rst`).

## Run

WW3's regression-test script builds WW3 and runs it with `build/coaster` and
this deck (set `MPMD_EXE` and `MPMD_INPUTS` for others):

    cd Submodules/WW3/regtests
    ./bin/run_cmake_test -C MPMD -n 2 -p mpirun -f -s ST6_PR1_MPI -w work ../model ww3_ts3

or by hand, WW3 first and COASTER second, from a WW3 work directory holding
the `ww3_ts3` inputs:

    mpiexec -np 1 ww3_shel : -np 1 /path/to/coaster /path/to/inputs_ERF_WW3

ERF's grid is 41 x 41 cells of 25 km, centered on the sea points of the
`ww3_ts3` grid: 43 x 43 points 25 km apart, whose outermost ring is WW3's
boundary and is dropped by COASTER. WW3's grid must be ERF's level-0 grid
either cell for cell or with such a ring. COASTER exchanges every
`driver.exchange_interval` = 720 s, WW3's step, over the 5 h of `ww3_ts3`
(`max_step = 250` steps of 72 s), so both models are on the same clock and
make the same 26 exchanges: one at the start and one per 720 s. COASTER prints
the number it will make; with any other count in WW3's deck, the program that
wants one more exchange waits forever.
