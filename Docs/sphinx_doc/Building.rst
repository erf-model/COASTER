.. _Building:

Building
========

COASTER is built with a single CMake superbuild. It compiles AMReX, ERF and
REMORA from the submodules under ``Submodules/`` as libraries and links them
into the ``coaster`` executable. CMake is the only supported build system:
unlike ERF and REMORA, COASTER has no GNU make build. For build options that belong to one solver,
see the `ERF documentation <https://erf.readthedocs.io/en/latest/>`_ and the
`REMORA documentation <https://remora-ocean.readthedocs.io/en/latest/>`_.

MPI-only build (default)
------------------------

From the repository root:

.. code-block:: bash

   cmake -S . -B build
   cmake --build build -j 8 --target coaster

MPI + OpenMP build
------------------

Use a separate build directory to keep the MPI-only build.
``COASTER_ENABLE_OPENMP=ON`` turns on the per-solver OpenMP flags, so those
do not need to be passed by hand:

.. code-block:: bash

   cmake -S . -B build_omp \
     -DCMAKE_C_COMPILER=mpicc \
     -DCMAKE_CXX_COMPILER=mpicxx \
     -DCMAKE_Fortran_COMPILER=mpif90 \
     -DCOASTER_ENABLE_OPENMP=ON
   cmake --build build_omp -j 8 --target coaster

.. _sec:CMakeOptions:

CMake options
-------------

These options belong to COASTER's top-level ``CMakeLists.txt``, not to ERF or
REMORA.

.. list-table::
   :header-rows: 1
   :widths: 35 15 50

   * - Option
     - Default
     - Meaning
   * - ``COASTER_ENABLE_MPI``
     - ``ON``
     - Build AMReX, ERF and REMORA with MPI.
   * - ``COASTER_ENABLE_OPENMP``
     - ``OFF``
     - Build with OpenMP.
   * - ``COASTER_ENABLE_TESTS``
     - ``OFF``
     - Register the CTest suite; see :ref:`Testing`.
   * - ``COASTER_ENABLE_FCOMPARE``
     - same as ``COASTER_ENABLE_TESTS``
     - Build AMReX's ``fcompare``, used by the regression tests.
   * - ``COASTER_PARALLEL_TEST_NRANKS``
     - ``2;4``
     - MPI rank counts swept by the parallel tests. ``2;4;6;8`` gives the full
       sweep.
   * - ``COASTER_ENABLE_WW3``
     - ``OFF``
     - Couple ERF to WaveWatch III. A build with it runs only as one program of
       an MPMD pair with WW3, never as ERF with REMORA alone, and needs
       ``COASTER_ENABLE_MPI``. See :ref:`CouplingToWW3`.
   * - ``COASTER_GPU_BACKEND``
     - ``NONE``
     - ``CUDA`` builds AMReX, ERF, REMORA and the driver for NVIDIA
       GPUs; choose the GPU with ``CMAKE_CUDA_ARCHITECTURES``. No other backend
       is wired up. See :ref:`sec:BuildingPerlmutterGPU`.

The superbuild also sets several solver options so that the coupled build
works without extra flags:

* ``ERF_ENABLE_MULTIBLOCK``, ``ERF_ENABLE_TINY_PROFILE`` and
  ``REMORA_ENABLE_TINY_PROFILE`` are forced on, and ``ERF_ENABLE_HDF5`` is
  forced off. With the TinyProfiler on, every run ends with a timing table.
* ``ERF_ENABLE_NETCDF``, ``ERF_ENABLE_PNETCDF`` and ``REMORA_ENABLE_PNETCDF``
  default to on.
* ``ERF_ENABLE_RRTMGP`` is forced off. RRTMGP radiation still works: ERF
  builds its AMReX port of RRTMGP whenever ``ERF_ENABLE_NETCDF`` is on.
  ``ERF_ENABLE_RRTMGP`` would add only the RRTMGP library's Kokkos backend, and
  with it Kokkos, which the coupled build does not use.
* ``ERF_ENABLE_CRAY_AUTO_FIXES`` defaults to on and detects a Cray environment
  itself.

Run-time data and tools
-----------------------

RRTMGP data files
^^^^^^^^^^^^^^^^^

ERF cases that turn on radiation (``erf.radiation_model = "RRTMGP"``) read the
RRTMGP coefficient netCDF files at run time from the directory named by
``erf.rrtmgp_file_path``. RRTMGP needs a build with ``ERF_ENABLE_NETCDF=ON``,
the default.

``fcompare``
^^^^^^^^^^^^

With ``COASTER_ENABLE_FCOMPARE=ON`` the superbuild builds ``fcompare`` and
sets ``FCOMPARE_EXE`` to it at configure time. To use a different binary in
manual workflows, set it in the environment:

.. code-block:: bash

   export FCOMPARE_EXE=/path/to/fcompare

If ``FCOMPARE_EXE`` is not set, the helper script falls back to
``command -v fcompare`` and fails if none is on ``PATH``.

.. _sec:SymbolIsolation:

Linking ERF and REMORA into one executable
------------------------------------------

Linking both solvers into one executable raises two kinds of hazard:

#. **Header collisions.** Both solvers' public headers declare globally named
   symbols with the same names, such as ``Problem``, ``ProblemBase`` and
   ``SolverChoice``.
#. **Link-time collisions.** Both define ``amrex_probinit`` and other global
   symbols.

The superbuild avoids them as follows:

* Every collision-prone symbol carries an explicit prefix on both sides:
  ``ERFProblem``, ``ERFProblemBase``, ``ERFSolverChoice`` and ``erf_probinit``
  for ERF, and ``REMORAProblem``, ``REMORAProblemBase``, ``REMORASolverChoice``
  and ``remora_probinit`` for REMORA.
* ERF-only and REMORA-only includes are kept in separate translation units.
* Exchange between the solvers goes only through the driver's pack and apply
  calls; see :ref:`CouplingOverview`.
* Remaining duplicate global symbols are made file-local (``static``) in the
  solver repositories.

In a static-library build, the weak ``amrex_probinit`` can be skipped during
archive extraction and resolve to a null call target. ERF guards against this
with a small link-anchor symbol, referenced from ``ERF.cpp``, that forces its
problem-initialization file to be extracted.

.. _sec:BuildingPerlmutter:

Perlmutter (NERSC)
------------------

This is the build used for the OCCAMS cases, which need NetCDF and PNetCDF for
the WRF input and the REMORA grid and forcing files.

Environment:

.. code-block:: bash

   source Submodules/ERF/Build/machines/perlmutter_erf.profile
   module load cray-parallel-netcdf

The profile loads ``cmake``, ``cray-hdf5-parallel``,
``cray-netcdf-hdf5parallel/4.9.2.3`` and ``cray-libsci`` on top of the default
modules, which supply the compiler, ``cray-mpich`` and, on a login node with
the default ``gpu`` module, ``cudatoolkit``. It keeps the default
``cudatoolkit`` and ``cray-mpich`` because MPI's GPU transport library has to
match the CUDA runtime that the build uses; the NetCDF version is the
first one built against the ``cray-mpich`` 9.1 library name. It leaves
``cray-parallel-netcdf`` out, which is why that module is loaded separately;
without it, REMORA's PNetCDF reads do not link.

Configure and build:

.. code-block:: bash

   cmake -S . -B build_cpu_noahmp \
     -DCMAKE_BUILD_TYPE=Release \
     -DCMAKE_C_COMPILER=cc \
     -DCMAKE_CXX_COMPILER=CC \
     -DCMAKE_Fortran_COMPILER=ftn \
     -DERF_ENABLE_NOAHMP=ON
   cmake --build build_cpu_noahmp -j16

Everything else the OCCAMS build needs is a default or is set by the
superbuild (see :ref:`sec:CMakeOptions`). Notes on this configuration:

* RRTMGP radiation comes with NetCDF. ``inputs_OCCAMS_maximal_1day`` uses it;
  the other OCCAMS decks run without radiation.
* ``ERF_ENABLE_NOAHMP`` pulls in the Noah-MP submodule, which is Fortran,
  hence ``-DCMAKE_Fortran_COMPILER=ftn``. It makes
  ``erf.land_surface_model = NOAHMP`` available at run time; the OCCAMS decks
  still run with the land model off.

.. warning::

   ``cmake --build`` leaves the previous executable in place when it fails, so
   a failed rebuild followed by a run silently runs the old binary. Check that
   the build succeeded before running, especially when looking for
   diagnostics that only the new code prints.

This recipe was last verified with ``cpe/26.03``, ``gcc-native/13.2``,
``cray-mpich/9.0.1``, ``cray-hdf5-parallel/1.14.3.9``,
``cray-netcdf-hdf5parallel/4.9.0.13`` and ``cray-parallel-netcdf/1.12.3.13``.
The profile loads the Cray defaults, so when NERSC changes them an existing
binary stops loading with an error such as
``error while loading shared libraries: libhdf5_hl_parallel_gnu_123.so.200``.
Reconfigure and rebuild into a new directory named for what it contains,
rather than reconfiguring the old one, which records what was run.

.. _sec:BuildingPerlmutterGPU:

GPU build
^^^^^^^^^

The GPU build uses the same environment and adds the CUDA backend. Build it
in its own directory, from a login node with the default ``gpu`` module
loaded (it provides ``cudatoolkit`` and the ``craype-accel-nvidia80`` target):

.. code-block:: bash

   source Submodules/ERF/Build/machines/perlmutter_erf.profile
   module load cray-parallel-netcdf

   cmake -S . -B build_gpu_a100 \
     -DCMAKE_BUILD_TYPE=Release \
     -DCMAKE_C_COMPILER=cc \
     -DCMAKE_CXX_COMPILER=CC \
     -DCMAKE_Fortran_COMPILER=ftn \
     -DERF_ENABLE_NOAHMP=ON \
     -DCOASTER_GPU_BACKEND=CUDA \
     -DCMAKE_CUDA_ARCHITECTURES=80
   cmake --build build_gpu_a100 -j16

* ``COASTER_GPU_BACKEND=CUDA`` switches AMReX, ERF, REMORA and the
  driver to CUDA together; ``80`` is the compute capability of Perlmutter's
  A100s.
* ``nvcc`` compiles every CUDA source and, unlike the ``CC`` wrapper, does not
  add the Cray PE include paths. The superbuild adds the output of
  ``CC --cray-print-opts=cflags`` to CUDA compiles, so configure in the shell
  where the profile and ``cray-parallel-netcdf`` are loaded. If a build stops
  on ``fatal error: mpi.h: No such file or directory``, that step did not run
  (the configure output says so): reconfigure with
  ``-DCMAKE_CUDA_FLAGS="$(CC --cray-print-opts=cflags)"``.
* Keep the CPU and GPU builds in separate directories, so each records which
  backend produced the runs made with it.

Converting REMORA input files
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

REMORA reads its NetCDF input through PNetCDF, which cannot open NetCDF-4
files. Convert them with ``nccopy -k cdf5 in.nc out.nc`` (the REMORA
documentation gives the NCO equivalent, ``ncks -5``). CDF-2 works for the
OCCAMS grid, initial and boundary files. The climatology must be CDF-5,
because its ``ocean_time`` axis is not a record dimension and each 3-D field
exceeds CDF-2's 4 GiB per-variable limit.

Running on Perlmutter
^^^^^^^^^^^^^^^^^^^^^

.. code-block:: bash

   salloc -N 1 --constraint cpu -A <account> -t 01:00:00 --qos interactive
   cd Exec/OCCAMS
   ./run_occams.sh smoke    # one ocean step: startup and one exchange
   ./run_occams.sh          # oneway, state and flux

See :ref:`ExampleProblems` for what each OCCAMS deck covers, and
``Exec/OCCAMS/run_occams.sh`` for per-case runs and rank overrides.

On GPU nodes, run one MPI rank per GPU, four per node. GPU jobs are charged
to the account's GPU allocation, whose name ends in ``_g``:

.. code-block:: bash

   salloc -N 4 --constraint gpu --gpus-per-node 4 -A <account>_g -t 01:00:00 --qos interactive
   cd Exec/OCCAMS
   srun -n 16 --ntasks-per-node 4 --gpus-per-task 1 --gpu-bind none \
     ../../build_gpu_a100/coaster inputs_OCCAMS_maximal_1day amrex.use_gpu_aware_mpi=1

``run_occams.sh`` passes only ``-N`` and ``-n`` to ``srun``, so call ``srun``
directly as above for GPU runs. Notes:

* ``amrex.use_gpu_aware_mpi=1`` sends halo exchanges straight from device
  memory; it needs ``MPICH_GPU_SUPPORT_ENABLED=1``, which the ``gpu`` module
  sets.
* If ranks hang at start-up on ``GTL cuIpcOpenMemHandle: invalid argument``,
  set ``export MPICH_GPU_IPC_ENABLED=0``. The CUDA build of the parallel tests
  needs it.
* Floating-point exceptions are not trapped on the GPU, so
  ``amrex.fpe_trap_*`` has no effect on device code there; see
  :ref:`Diagnostics` for the checks that run instead.
