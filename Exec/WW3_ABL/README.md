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

WW3's grid must be ERF's level-0 grid cell for cell (41 x 41 here), and WW3's
deck must make `max_step + 1` exchanges, the number COASTER makes.
