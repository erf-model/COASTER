.. _CouplingToWW3:

Coupling ERF to WW3
===================

COASTER can couple ERF to the spectral wave model WaveWatch III (WW3) in place
of REMORA. WW3 is forced with ERF's near-surface wind and returns the
significant wave height :math:`H_s` and mean wavelength :math:`L`, from which
ERF's surface layer computes the sea-surface roughness
(``erf.most.roughness_type_sea = wave_coupled``):

.. math::

   z_0 = 1200\, H_s \left(\frac{H_s}{L}\right)^{4.5} + \frac{0.11\, \nu}{u_*}

This coupling used to live in ERF itself, behind ERF's
``USE_WW3_COUPLING`` build option. It now lives here, as a first step towards
coupling ERF, REMORA and WW3 together; ERF keeps only the surface-layer side,
the wave fields and the roughness that reads them.

Unlike REMORA, WW3 is not built into the ``coaster`` executable. The two run
as the two programs of an ``amrex::MPMD`` pair, which splits
``MPI_COMM_WORLD`` between them, and exchange through point-to-point MPI
messages between their rank 0s.

Building
--------

Configure COASTER with ``-DCOASTER_ENABLE_WW3=ON`` (and MPI, the default).
Such a build always starts as one program of an MPMD pair: splitting
``MPI_COMM_WORLD`` takes collectives that WW3 makes too, so whether WW3 is
there cannot be found out at run time without hanging a run where it is. A
WW3 build therefore cannot run ERF with REMORA alone; keep a second build
without the option for that.

WW3 comes from the ``erf-model/WW3`` fork in ``Submodules/WW3``, whose
``mpmd`` branch carries the exchange. ``COASTER_ENABLE_WW3`` does not build
WW3: ``ww3_shel`` is built separately, with WW3's own CMake, using an MPI
switch file as for its ``ww3_ts3`` regression test (``ST6_PR1_MPI``).
``run_cmake_test``, below, does that build before it launches the run.

Running
-------

The deck sets

.. code-block:: text

   driver.ocean_model = none
   driver.wave_model  = ww3

and the run is launched with WW3 as one program and COASTER as the other, in
either order:

.. code-block:: bash

   mpiexec -np 1 ww3_shel : -np 4 coaster inputs_ERF_WW3

``Exec/WW3_ABL/inputs_ERF_WW3`` is a periodic, neutral atmospheric boundary
layer over water, ported from the ERF deck the coupling was developed with.
WW3's regression-test script builds WW3 and makes this launch for its
``ww3_ts3`` case:

.. code-block:: bash

   cd Submodules/WW3/regtests
   ./bin/run_cmake_test -C MPMD -n 2 -p mpirun -f -s ST6_PR1_MPI -w work ../model ww3_ts3

It pairs ``ww3_shel`` with ``build/coaster`` and
``Exec/WW3_ABL/inputs_ERF_WW3``, giving each half of the ``-n`` ranks; set
``MPMD_EXE`` and ``MPMD_INPUTS`` for another executable or deck. The output is
in ``regtests/ww3_ts3/work``.

COASTER exchanges once after ERF's initialization and then at the start of
every ``driver.exchange_interval`` seconds of ERF time, which must be a whole
number of ``erf.fixed_dt`` steps (by default one: an exchange before every
step). It prints, before the run, how many exchanges it will make. WW3
exchanges once per call of its ``W3WAVE``, which ``ww3_shel`` makes at the start
and then once per interval of its output times, so its deck has to be set up
to make the same number; a mismatch leaves one program waiting for a message
the other never sends.

``ww3_ts3`` runs from 00:00 to 05:00 with an output every 720 s: 26 calls. So
``Exec/WW3_ABL/inputs_ERF_WW3`` sets ``driver.exchange_interval = 720`` and
``max_step = 250`` steps of 72 s, and the two models cover the same 5 h. WW3's
first call reports its initial state only. From the second on, each exchange at
the start of an interval sends ERF's wind there; WW3 advances through the
interval with it, and ERF then advances through the interval with the wave
fields WW3 reached at its end.

The exchanges are counted in ERF steps. If ERF takes a step other than
``erf.fixed_dt``, for example because the fixed step is over its CFL limit and
ERF lowers it, the run stops rather than let the exchanges drift off the
interval. Only the last step, cut short at ``stop_time``, may differ.

WW3 can run on any number of ranks: ``ww3_shel`` broadcasts the wind it
receives to all of them and gathers :math:`H_s` and :math:`L` from all of them
before sending.

The exchange
------------

COASTER sends WW3 the wind at the cell centers of the highest level-0 cell
whose center is at or below 10 m (the lowest cell when
:math:`\Delta z \ge 10` m):

.. math::

   U_{wind} = \sqrt{u^2 + v^2}, \qquad
   \theta = \arctan\frac{v}{u} \ (+\pi \text{ when } u < 0)

with :math:`u, v` along the grid axes and :math:`\theta` counterclockwise from
the grid :math:`x` axis, in :math:`(-\pi/2, 3\pi/2)`. WW3 uses this wind in
place of its own on every sea point, at every one of its time steps until the
next exchange; its own wind input (``wind.ww3`` for ``ww3_ts3``) is still read
but overwritten. WW3 sends back :math:`H_s` and :math:`L`, which ERF's surface
layer reads until the next exchange.

Every array is doubles with :math:`x` fastest: the wind on ERF's level-0 grid,
and :math:`H_s` and :math:`L` on WW3's ``nx * ny`` grid. WW3's grid must be
ERF's level-0 grid either cell for cell, or with a ring of one cell around it.
The ring is the regional WW3 grid's outermost points, which are its boundary
and not sea (WW3 sends them as ``UNDEF``); its sea points are then the interior,
where ERF's cells are centered, and COASTER drops the ring before handing the
fields to ERF and before comparing the land masks. The run stops at the first
exchange if WW3's ``nx`` and ``ny`` are neither ERF's nor ERF's plus two. The
messages, with the tag used when COASTER is the first or the second program:

.. list-table::
   :header-rows: 1
   :widths: 22 34 14 30

   * - Direction
     - Content
     - Type
     - Tag (first / second)
   * - COASTER to WW3
     - number of wind points
     - ``MPI_INT``
     - 11 / 10
   * - COASTER to WW3
     - :math:`U_{wind}` [m s\ :sup:`-1`]
     - ``MPI_DOUBLE``
     - 13 / 12
   * - COASTER to WW3
     - :math:`\theta` [rad]
     - ``MPI_DOUBLE``
     - 15 / 14
   * - WW3 to COASTER
     - ``nx``
     - ``MPI_INT``
     - 1 / 0
   * - WW3 to COASTER
     - ``ny``
     - ``MPI_INT``
     - 7 / 6
   * - WW3 to COASTER
     - :math:`H_s` [m]
     - ``MPI_DOUBLE``
     - 3 / 2
   * - WW3 to COASTER
     - :math:`L` [m]
     - ``MPI_DOUBLE``
     - 5 / 4

These are the tags ERF's own MPMD exchange used, so the WW3 fork works with
either. Both programs end at a barrier on ``MPI_COMM_WORLD``.

.. _sec:WW3ERFInterface:

ERF's side
----------

ERF keeps the atmosphere side of the coupling: the wave fields on level 0 and
the surface layer that reads them. COASTER reaches it through four ``ERF``
member functions, which ``Source/RunERFStandalone.cpp`` wraps as
``ERFEnableWaveCoupling``, ``ERFGetWaveForcingWind``, ``ERFSetWaveFields``
and ``ERFGetWaveFields``:

- ``EnableDriverWaveCoupling()``, called before ``InitData()``, has ERF
  allocate the level-0 wave height and wavelength. They hold zero until the
  first ``SetWaveFields``.
- ``GetWaveForcingWind(speed, dir)`` defines ``speed`` and ``dir`` on ERF's
  level-0 2D layout and fills them with the wind of `The exchange`_:
  :math:`U_{wind}` and :math:`\theta` at the cell centers of the highest cell
  whose center is at or below 10 m. The grid must have a uniform
  :math:`\Delta z`.
- ``SetWaveFields(hs, lwave)`` copies the wave height and wavelength into
  level 0 from any 2D layout whose boxes cover the level-0 domain, a single
  box on one rank for instance.
- ``GetWaveFields(hs, lwave)`` returns the level-0 fields the surface layer
  reads.

ERF's surface layer computes the sea roughness from these fields when the
deck sets ``erf.most.roughness_type_sea = wave_coupled``. ERF does not change
its land mask from them (`The land mask`_). Refined levels get no wave fields,
so a run with ``wave_coupled`` stops at the first refined level that has a
surface layer, as does any run with ``wave_coupled`` and no wave model.

.. _sec:WW3LandMask:

The land mask
-------------

ERF's land mask is the one ERF built at initialization, from ``erf.is_land``
or the land mask of its input files, and the coupling never changes it. (The
old ERF build instead rewrote the mask from the wave height at every step.)

WW3 marks the points it does not compute, land among them, with its undefined
value, which is negative. At every exchange COASTER compares the cells where
WW3 sends :math:`H_s < 0` with ERF's land cells, and counts both kinds of
disagreement: land in ERF but water in WW3, and water in ERF but land in WW3.
``driver.wave_mask_check`` says what a disagreement does: ``abort`` (the
default) stops the run, ``warn`` reports it and goes on, ``off`` skips the
check. The report lists the first cells of each kind.

WW3 can leave points undefined for reasons other than land, depending on its
switches: points excluded from its grid, or ice-covered points. Those show up
as water in ERF and land in WW3. A case that has them needs
``driver.wave_mask_check = warn`` or ``off``; over such a cell ERF's sea
roughness would read a negative wave height.

Limitations
-----------

* WW3 and REMORA cannot yet both be coupled to ERF.
* Nothing checks that ``driver.exchange_interval`` is the interval of WW3's
  calls: the two decks must be set up to agree.
* WW3's grid must be ERF's level-0 grid, cell for cell or with a ring of one
  cell. The wave fields reach level 0 only, and a run with ``wave_coupled``
  roughness stops at a refined level that has a surface layer.
* The 10 m level is found from the uniform :math:`\Delta z`, so the grid must
  have no terrain and no stretching.
* The wind is along the grid axes, not turned to east and north.
* There is no restart: WW3 would have to restart in step, which nothing
  arranges yet.
