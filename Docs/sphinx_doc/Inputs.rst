.. _Inputs:

Inputs
======

A coupled run reads one inputs file, parsed by AMReX ``ParmParse``, that
supplies parameters to the driver and to both solvers at once. This page
describes how that file is organized, the solver parameters the driver
requires or sets, and every ``driver.*`` parameter. Parameters that belong to
ERF (``erf.*``) or REMORA (``remora.*``) are documented in the `ERF inputs
reference <https://erf.readthedocs.io/en/latest/Inputs.html>`_ and the `REMORA
inputs reference <https://remora-ocean.readthedocs.io/en/latest/Inputs.html>`_.

Structure of a coupled deck
---------------------------

Each case in ``Exec/`` is split into three files: a coupled deck and the two
solver decks it imports. Parameters are dispatched by prefix:

* ``driver.*`` is read by COASTER.
* ``erf.*`` is read by ERF, and ``remora.*`` by REMORA.
* Shared keys (``amr.*``, ``geometry.*``, ``max_step``, ``stop_time``) are read
  by the driver and by both solvers.

An example coupled deck:

.. code-block:: text

   # Import the two solver decks. FILE paths are relative to the directory the
   # driver runs in, not to this file.
   FILE = inputs_REMORA
   FILE = inputs_ERF

   # Driver control
   driver.coupling_direction = two_way
   driver.atm2ocn_mode       = state

   # Coupling cadence (see below)
   erf.fixed_dt    = 3.0
   remora.fixed_dt = 300.0

   max_step = 864

   # Domain size lives on the solvers, not the driver
   erf.n_cell    = 50 20 48
   remora.n_cell = 50 20 40

   # Optional driver controls
   driver.remap_frame        = auto     # auto | spherical | cartesian
   driver.remap_v            = 1        # remap geometry and coverage detail
   driver.v                  = 0        # driver lifecycle detail
   driver.plot_int_exchange  = -1       # exchange-field plotfiles, in ocean steps
   driver.couple_currents    = false    # two-way: send REMORA's surface current to ERF

Run it with:

.. code-block:: bash

   ./build/coaster /path/to/inputs

Solver parameters the driver requires or sets
---------------------------------------------

Required:

* ``erf.fixed_dt`` and ``remora.fixed_dt``. Both solvers run at fixed time
  steps. The exchange interval must be an integer multiple of each; see
  :ref:`TimeCoupling`.
* ``max_step`` or ``stop_time`` (or both, in which case the earlier wins).
  ``max_step`` counts ocean steps. The run must end on an exchange boundary:
  ``max_step`` must be a multiple of the ocean steps per exchange, and a
  ``stop_time`` that is not on a boundary is rounded down to one, with a
  warning.
* ``erf.prob_lo``, one of ``erf.prob_hi`` or ``erf.prob_extent``,
  ``erf.n_cell`` and ``erf.is_periodic``; and ``remora.prob_lo``,
  ``remora.prob_hi``, ``remora.n_cell`` and ``remora.is_periodic``. The
  horizontal periodicity of the two must match.
* For a restart, ``erf.restart`` and ``remora.restart`` together; see
  :ref:`CheckpointRestart`. ``amr.restart`` is rejected.

Set by the driver:

* ``erf.use_coupled_sst = 1`` in a two-way run, and
  ``erf.use_coupled_currents = 1`` with ``driver.couple_currents``. Setting
  ``erf.use_coupled_currents`` yourself without ``driver.couple_currents`` is
  an error.
* Defaults for the mesh layout, applied unless the deck sets them; see
  :ref:`ParallelLayout`.
* ``remora.max_step`` and ``remora.stop_time`` are removed: the driver decides
  when REMORA stops. With a nonzero ``driver.ocean_time_offset``, REMORA's
  stop time is set from ``stop_time`` on REMORA's clock, and a user-supplied
  ``remora.stop_time`` is discarded with a warning.
* ``amr.check_int``, ``amr.check_per``, ``amr.check_int_time``,
  ``amr.regrid_int``, ``amr.do_substep`` and ``amr.iterate_grids`` are removed
  after the solvers are initialized. Use each solver's own checkpoint
  controls (``erf.check_int``, ``remora.check_int``).

When the two grids differ in horizontal extent or their cell counts are not in
an integer ratio, the driver prints a ``coupled grids are non-conformal``
warning and continues; the remap handles such grids.

.. _sec:MeshRefinement:

Mesh refinement
---------------

Each solver may refine its grid. The driver reads the number of levels and
the refinement ratios for each solver and passes them to it:

.. list-table::
   :header-rows: 1
   :widths: 32 18 50

   * - Parameter
     - Default
     - Meaning
   * - ``erf.max_level``, ``remora.max_level``
     - ``amr.max_level``, else 0
     - Finest level allowed in that solver.
   * - ``erf.ref_ratio_vect``, ``remora.ref_ratio_vect``
     - ``amr.ref_ratio_vect``, else ``2 2 1``
     - Refinement ratio in x, y and z between each level and the next, three
       values per level. Levels past the last ratio given use that ratio.
       Each ratio must be at least 1, and REMORA's z ratio must be 1.
   * - ``erf.ref_ratio``, ``remora.ref_ratio``
     - ``amr.ref_ratio``
     - Refinement ratio in x and y between each level and the next, one value
       per level, with 1 in z. Levels past the last ratio given use that
       ratio. Give either this or ``ref_ratio_vect`` in one namespace, not
       both. A solver's own key, either form, wins over the ``amr.`` keys.

AMReX also reads ``amr.ref_ratio_vect`` for each solver and needs three values
for every level of it, so a shorter ``amr.ref_ratio_vect`` stops the run; give
a shorter list as ``erf.ref_ratio_vect`` or ``remora.ref_ratio_vect`` instead.

Where the finer levels go is set by each solver's own refinement controls
(``erf.refinement_indicators``, ``remora.refinement_indicators``). A solver
regrids every ``erf.regrid_int`` (ERF) or ``amr.regrid_int`` (REMORA) of its
steps. While a solver has more than one level and its regrid interval is not
given, the driver sets it to -1, so the grids made at initialization are kept
(REMORA would otherwise regrid every 2 steps). A level can also appear later in
the run, from a refinement box with a ``start_time`` or an ERF nest read from an
initialization file that starts after the run. After each regrid, each solver
fills its finer levels again from the fields of the last exchange on level 0, so
a level made or moved between exchanges uses the coupled fields from its first
step. Coupled to WW3, ERF runs on one level, and a positive ``erf.max_level``
stops the run.

``erf.fixed_dt`` and ``remora.fixed_dt`` are level 0's time steps, and the
driver steps each solver one level-0 step at a time. Within that step each
finer level takes as many steps as its time ratio: ``erf.dt_ref_ratio`` or
``remora.dt_ref_ratio``, by default the largest of the level's spatial
ratios. With
``remora.do_substep = 0``, REMORA's levels all take level 0's step together.
Either way every level ends each level-0 step at the same time, so the exchange
interval needs to be a multiple of level 0's step only.

A restart rebuilds each solver's levels from its checkpoint and continues as
the run would have. A checkpoint with more levels than the solver's
``max_level`` stops the run. One with fewer levels gets a warning and runs on
those, until the solver regrids. See :ref:`CheckpointRestart`.

``driver.exchange_resolution`` sets which levels exchange fields:

.. list-table::
   :header-rows: 1
   :widths: 32 18 50

   * - Parameter
     - Default
     - Meaning
   * - ``driver.exchange_resolution``
     - ``level0``
     - ``level0``: only level 0 of each solver exchanges fields. ``finest``:
       each level of one solver also receives from the same level of the
       other, as described below.

With ``level0``:

* Before sending, each solver averages its finer levels down onto level 0, so
  level 0 holds the mean of the finer level under it. In the flux contract
  ERF also averages its surface stress, heat fluxes and evaporation down.
  Its radiative fluxes are computed on level 0 only.
* After receiving, REMORA fills each field the driver supplied on its finer
  levels by interpolation from the level below, as it fills NetCDF surface
  forcing. In the flux contract the stress and tracer fluxes are then masked
  with each level's own land mask. ERF gives each cell of a finer level the
  SST, surface current and coverage of the level-0 cell it lies in.

With ``finest``, level 0 exchanges as above. Each finer level then receives
fields remapped from a level of the other solver, its source level, and puts
them over the ones it took from the level below. The source level is the other
solver's level of the same number. The two solvers may have different numbers
of levels:

* An ERF level finer than REMORA's finest takes REMORA's finest as its source.
* A REMORA level finer than ERF's finest has no source, and interpolates every
  field in space from the level below, as with ``level0``. ERF has no more
  detail to give it, and a remap would give all the cells under one ERF cell
  the same value, with jumps at the ERF cell edges.

Where a level has a source level:

* A cell that the source level's grids fully cover is replaced.
* A cell they do not reach keeps the value from the level below.
* A cell at the edge of the other solver's refined region is only partly
  covered. It takes the average of the two, weighted by the covered area. Land
  in the other solver's grid counts as covered.

The fields are then averaged down, from the finest level that received any to
level 0, as each solver averages its own solution. A coarse cell under finer
cells that are fully covered takes the mean of their remapped values in place of
its own. If they are only partly covered, its own remapped value counts for the
rest, so at the edge of the other solver's refined region the coarse value is
only close to the mean of the finer ones. The mean is over water cells. Land
cells, and ERF cells that take no ocean values, do not change.

The two solvers may refine different regions, and the two finer grids need not
line up. ``finest`` has these requirements:

* The grids must not change, since each level's weights are built once. A
  positive ``amr.regrid_int``, ``erf.regrid_int`` or ``remora.regrid_int``
  stops the run, and so does an ERF nest whose file starts after the run does.
* ERF's finer levels must reach the ground everywhere.
* The refinement boxes are given in each solver's own x and y. If the two grids
  use different map projections, the same numbers are different places, so
  compare the two regions in longitude and latitude.

REMORA does not refine land unless its refinement box sets ``tag_land = true``,
so its finer grids can end at the coast. ERF cells there are then partly
covered.

.. _sec:DriverParameters:

Driver parameters
-----------------

Coupling
^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 32 18 50

   * - Parameter
     - Default
     - Meaning
   * - ``driver.ocean_model``
     - ``remora``
     - ``remora`` or ``none``: whether ERF is coupled to REMORA. ``none``
       needs ``driver.wave_model = ww3``. See :ref:`CouplingToWW3`.
   * - ``driver.wave_model``
     - ``ww3`` in a build with ``COASTER_ENABLE_WW3``, else ``none``
     - ``ww3`` or ``none``: whether ERF is coupled to WW3. A build with
       ``COASTER_ENABLE_WW3`` accepts only ``ww3``, a build without it only
       ``none``, and ``ww3`` cannot yet be combined with REMORA.
   * - ``driver.exchange_interval``
     - ``erf.fixed_dt``
     - With WW3: seconds between exchanges after the first, an integer
       multiple of ``erf.fixed_dt``. WW3's deck must make an exchange at the
       same times. See :ref:`CouplingToWW3`.
   * - ``driver.wave_mask_check``
     - ``abort``
     - With WW3: ``abort``, ``warn`` or ``off``. At every exchange the cells
       where WW3 sends a negative wave height, its land points, are compared
       with ERF's land mask, and a mismatch stops the run, is reported, or is
       not looked for. See :ref:`sec:WW3LandMask`.
   * - ``driver.coupling_direction``
     - required with REMORA
     - ``ERFtoREMORA`` (one-way) or ``two_way``. Case-insensitive. See
       :ref:`CouplingOverview`.
   * - ``driver.atm2ocn_mode``
     - ``state``
     - ``state`` or ``flux``: which atmosphere-to-ocean lanes are exchanged.
       See :ref:`CouplingContract`.
   * - ``driver.couple_currents``
     - ``false``
     - Send REMORA's surface current to ERF, which then computes its surface
       stress from the wind relative to it. Two-way only. See
       :ref:`sec:SurfaceCurrents`.
   * - ``driver.atm2ocn_lane_source.<lane>``
     - ``auto``
     - ``erf``, ``remora`` or ``auto``: override which model supplies one
       atmosphere-to-ocean state lane. A misspelled lane name aborts. See
       :ref:`sec:LaneProvenance`.

Time
^^^^

.. list-table::
   :header-rows: 1
   :widths: 32 18 50

   * - Parameter
     - Default
     - Meaning
   * - ``driver.exchange_interval``
     - ``remora.fixed_dt``
     - Seconds between exchanges. Must be an integer multiple of both
       ``erf.fixed_dt`` and ``remora.fixed_dt``.
   * - ``driver.ocean_time_offset``
     - 0
     - Seconds added to REMORA's clock, so that REMORA's model time is this
       offset plus the elapsed coupled time. ERF's clock starts at 0. See
       :ref:`sec:OceanTimeOffset`.
   * - ``driver.time_average_atm2ocn_state``
     - 0
     - Pass the trapezoidal mean of the state-character lanes over each
       exchange interval instead of the interval-end value. Rejected with
       ``driver.atm2ocn_mode = flux``, which has no state-character lanes. See
       :ref:`sec:TimeAveraging`.
   * - ``driver.time_average_atm2ocn_flux``
     - 0
     - The same for the flux-character lanes.

Remapping
^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 32 18 50

   * - Parameter
     - Default
     - Meaning
   * - ``driver.remap_frame``
     - ``auto``
     - ``auto``, ``spherical`` or ``cartesian``: the coordinate system the
       remap weights are built in. See :ref:`Remapping`.
   * - ``driver.remap_min_coverage_frac``
     - 0.001
     - Smallest covered fraction of a destination cell that counts as covered.
   * - ``driver.remap_donor_fill``
     - ``withhold``
     - ``withhold`` or ``coawst``: what an uncovered wet ocean cell receives.
       Spherical frame only. See :ref:`sec:DonorFill`.
   * - ``driver.remap_donor_max_diagonals``
     - 3.0
     - ``coawst`` only: the farthest a donor may be, in multiples of its own
       cell diagonal. Must be at least 0.
   * - ``driver.remap_bin_cells``
     - 4
     - Target number of ERF cells per bin in the spatial search used to find
       overlapping cells. Affects how fast the weights are built, not which
       overlaps are found.
   * - ``driver.remap_extend_corner_ring``
     - ``false``
     - Extend ERF's corner mesh by one ring of cells, as SCRIP's
       ``create_extra_rho_grid`` does. Needed only when an ocean grid nested
       inside the atmosphere exchanges on its outer ring.

Output and diagnostics
^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 32 18 50

   * - Parameter
     - Default
     - Meaning
   * - ``driver.v``
     - 0
     - Driver verbosity. 1 adds lifecycle and layout detail and per-exchange
       field validation. See :ref:`Output`.
   * - ``driver.remap_v``
     - 0
     - Remap verbosity: 1 adds geometry and coverage detail; 2 adds one line
       per staged box.
   * - ``driver.plot_int_exchange``
     - -1
     - Write plotfiles of the exchanged fields every this many ocean steps;
       -1 writes none.
   * - ``driver.plot_file_exchange_a2o``
     - ``exchange_a2o``
     - Prefix for atmosphere-to-ocean exchange plotfiles.
   * - ``driver.plot_file_exchange_o2a``
     - ``exchange_o2a``
     - Prefix for ocean-to-atmosphere exchange plotfiles.
   * - ``driver.remap_dump_weights``
     - ``false``
     - Write every remap array to ``remap_weights/`` once after building
       them.
   * - ``driver.scrip_weights_file``
     - none
     - Compare the driver's weights with this SCRIP weights file once after
       building them. Reads the file on one rank.
   * - ``driver.scrip_a2o_group``
     - ``atm1_to_ocn1_weights.nc``
     - Group holding the atmosphere-to-ocean weights in a COAWST SCRIP file.
   * - ``driver.scrip_o2a_group``
     - ``ocn1_to_atm1_weights.nc``
     - Group holding the ocean-to-atmosphere weights.

Debugging
^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 32 18 50

   * - Parameter
     - Default
     - Meaning
   * - ``driver.debug_inject_nan_lane``
     - none
     - Write a NaN into one cell of this lane on every exchange, to test the
       non-finite guards. The run is expected to abort. See
       :ref:`Diagnostics`.
   * - ``driver.debug_inject_nan_after_guard``
     - ``false``
     - Inject the NaN after the post-pack check, so only the ``driver.v = 1``
       validation can catch it. Atmosphere-to-ocean lanes only.

Retired parameters
------------------

These keys appear in older decks and no longer exist:
``driver.synthetic_only``, ``driver.dt_atm``,
``driver.atm_substeps_per_ocean_step``, ``driver.ocean_steps``, and the
``driver.atm.*`` and ``driver.ocn.*`` topology keys. Domain size is read from
``erf.n_cell`` and ``remora.n_cell``.

.. warning::

   ``ParmParse`` ignores unknown keys silently, so an old deck runs and
   disregards them without saying so.

``driver.coupled_one_step``, ``driver.synthetic_only`` and
``driver.max_grid_size`` (with its ``_x``, ``_y`` and ``_z`` variants) are
still recognized: the driver ignores them and prints a warning. The exchange
uses the solvers' own grids, so set ``amr.max_grid_size`` instead (see
:ref:`ParallelLayout`).
