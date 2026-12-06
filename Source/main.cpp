#include "CoasterMBContainer.H"
#include "CoupledRestartUtils.H"
#include "CoupledCadence.H"
#include "ERFTopology.H"
#include "StandaloneSolverRuns.H"
#ifdef COASTER_USE_WW3
#include "RunAtmosphereWaves.H"
#endif

#include <AMReX.H>
#include <AMReX_Math.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_RealBox.H>

#ifdef ERF_USE_NETCDF
#include <netcdf.h>
#endif

#ifdef COASTER_USE_WW3
#include <AMReX_MPMD.H>
#include <mpi.h>
#endif

#include <algorithm>
#include <cctype>
#include <cfenv>
#include <cmath>
#include <cstring>
#include <string>
#include <utility>

std::string inputs_name;

namespace
{
#ifdef ERF_USE_NETCDF
// Start the NetCDF library, and with it HDF5, while floating-point traps are
// held. HDF5 otherwise starts on the first NetCDF open, after amrex::Initialize
// has enabled amrex.fpe_trap_*, and some HDF5 builds (cray-hdf5-parallel
// 1.14.3) raise the invalid-operation flag while probing the native float
// types. Both libraries start only once, so later opens do not repeat it.
// fesetenv restores the trap settings and drops any flags raised here.
// This must run after MPI is initialized so that parallel HDF5 shuts itself
// down at MPI_Finalize.
void
InitializeNetCDFWithTrapsHeld ()
{
    std::fenv_t saved_env;
    std::feholdexcept(&saved_env);
    const int status = nc_initialize();
    std::fesetenv(&saved_env);
    if (status != NC_NOERR) {
        amrex::Abort(std::string("nc_initialize failed: ") + nc_strerror(status));
    }
}
#endif


struct RestartState
{
    bool active = false;
    long long atm_tick = 0;
    int completed_ocean_steps = 0;
    amrex::Real restored_time = amrex::Real(0.0);
    int erf_finest_level = 0;
    int remora_finest_level = 0;
};

// A restart rebuilds the levels its checkpoint holds, and a coupled run makes no new ones
// after initialization (it does not regrid). So a checkpoint with more levels than the
// solver allows cannot be read, and one with fewer keeps the run at its own levels.
void
CheckRestartLevels (const std::string& solver, const std::string& checkpoint,
                    int checkpoint_finest_level, const coaster::SolverRefinement& refinement)
{
    const int max_level = refinement.max_level;
    if (checkpoint_finest_level > max_level) {
        const std::string key = refinement.max_level_key.empty()
                                    ? "amr.max_level" : refinement.max_level_key;
        amrex::Abort(checkpoint + " holds levels 0 to " + std::to_string(checkpoint_finest_level) +
                     ", but " + solver + "'s max_level is " + std::to_string(max_level) +
                     ". Set " + key + " to at least " +
                     std::to_string(checkpoint_finest_level) + ".");
    }
    if (checkpoint_finest_level < max_level) {
        amrex::Print() << "WARNING: " << checkpoint << " holds levels 0 to "
                       << checkpoint_finest_level << " and " << solver << "'s max_level is "
                       << max_level << ". A coupled restart makes no levels the checkpoint "
                       << "lacks, so " << solver << " keeps levels 0 to "
                       << checkpoint_finest_level << ".\n";
    }
}

bool
NearlyEqual (amrex::Real lhs, amrex::Real rhs,
             amrex::Real abs_tol = amrex::Real(1.0e-12),
             amrex::Real rel_tol = amrex::Real(1.0e-8))
{
    const amrex::Real err = amrex::Math::abs(lhs - rhs);
    const amrex::Real scale = amrex::max(amrex::Math::abs(lhs), amrex::Math::abs(rhs));
    return err <= amrex::max(abs_tol, rel_tol * scale);
}

void
WarnIfDtChanged (const char* solver_name,
                 amrex::Real checkpoint_dt,
                 amrex::Real configured_dt)
{
    if (!NearlyEqual(checkpoint_dt, configured_dt)) {
        amrex::Print() << "WARNING: " << solver_name
                        << " checkpoint dt=" << checkpoint_dt
                        << " differs from configured dt=" << configured_dt
                        << "; continuing because checkpoint time aligns with the configured coupled cadence.\n";
    }
}

long long
RequireIntegralTick (const char* label, amrex::Real time, amrex::Real dt)
{
    if (dt <= amrex::Real(0.0)) {
        amrex::Abort(std::string("Non-positive dt while restoring coupled restart state for ") + label);
    }

    const amrex::Real raw_tick = time / dt;
    const long long tick = static_cast<long long>(std::llround(raw_tick));
    if (!NearlyEqual(static_cast<amrex::Real>(tick) * dt, time)) {
        amrex::Abort(std::string("Restored ") + label +
                     " time does not align with the configured coupled cadence:"
                     " time=" + std::to_string(time) +
                     " dt=" + std::to_string(dt));
    }

    return tick;
}

void
RequireCheckpointSelfConsistency (const coaster::restart::CheckpointHeaderMetadata& meta,
                                  amrex::Real time_offset = amrex::Real(0.0))
{
    const amrex::Real reconstructed_time =
        time_offset + static_cast<amrex::Real>(meta.step) * meta.dt;
    if (!NearlyEqual(reconstructed_time, meta.time)) {
        amrex::Abort(std::string("Restart header for ") + coaster::restart::SolverKindName(meta.solver) +
                     " is internally inconsistent:"
                     " istep[0]=" + std::to_string(meta.step) +
                     " dt[0]=" + std::to_string(meta.dt) +
                     " t_new[0]=" + std::to_string(meta.time));
    }
}

RestartState
BuildRestartState (const coaster::restart::CheckpointHeaderMetadata& erf_meta,
                   const coaster::restart::CheckpointHeaderMetadata& rem_meta,
                   amrex::Real erf_dt,
                   amrex::Real ocean_macro_dt,
                   amrex::Real ocean_time_offset,
                   amrex::Real exchange_interval)
{
    RequireCheckpointSelfConsistency(erf_meta);
    RequireCheckpointSelfConsistency(rem_meta, ocean_time_offset);

    // REMORA checkpoint time includes driver.ocean_time_offset; ERF uses elapsed time.
    const amrex::Real rem_elapsed_time = rem_meta.time - ocean_time_offset;

    if (!NearlyEqual(erf_meta.time, rem_elapsed_time)) {
        amrex::Abort("ERF and REMORA restart checkpoints do not represent the same coupled time.");
    }

    const long long restored_atm_tick =
        RequireIntegralTick("ERF", erf_meta.time, erf_dt);
    const long long restored_ocean_tick =
        RequireIntegralTick("REMORA", rem_elapsed_time, ocean_macro_dt);

    coaster::CoupledCadence::integral_steps(
        erf_meta.time, exchange_interval, "Coupled restart exchange boundary");

    WarnIfDtChanged("ERF", erf_meta.dt, erf_dt);
    WarnIfDtChanged("REMORA", rem_meta.dt, ocean_macro_dt);

    RestartState state;
    state.active = true;
    state.atm_tick = restored_atm_tick;
    state.completed_ocean_steps = static_cast<int>(restored_ocean_tick);
    state.restored_time = erf_meta.time;
    state.erf_finest_level = erf_meta.finest_level;
    state.remora_finest_level = rem_meta.finest_level;
    return state;
}
}

namespace
{
// Shut down what main started, in reverse order
int
FinalizeCoaster ()
{
    amrex::Print() << "coaster run completed\n";

#ifdef COASTER_USE_WW3
    // WW3 waits at a barrier on MPI_COMM_WORLD before it finalizes (ww3_shel.F90)
    MPI_Barrier(MPI_COMM_WORLD);
#endif

    amrex::Finalize();

#ifdef COASTER_USE_WW3
    // MPMD::Initialize started MPI, so MPMD::Finalize ends it
    amrex::MPMD::Finalize();
#endif

    return 0;
}
} // namespace

int
main (int argc, char* argv[])
{
#ifdef COASTER_USE_WW3
    // Built with WW3, COASTER always runs as one program of an amrex::MPMD pair with
    // WW3 (mpiexec -np N ww3_shel : -np M coaster inputs): MPMD::Initialize splits
    // MPI_COMM_WORLD with collectives WW3 makes too, so whether WW3 is there cannot be
    // asked at run time without hanging a run where it is.
    MPI_Comm coaster_comm = amrex::MPMD::Initialize(argc, argv);
    amrex::Initialize(argc, argv, true, coaster_comm);
#else
    amrex::Initialize(argc, argv);
#endif

#ifdef ERF_USE_NETCDF
    InitializeNetCDFWithTrapsHeld();
#endif

    if (argc < 2) {
        amrex::Abort("No input file provided."
                     " Usage: coaster <inputs-file> [<key>=<value> ...]");
    }

    if (!strchr(argv[1], '=')) {
      inputs_name = argv[1];
    }

    try {
        amrex::ParmParse pp_amr("amr");
        if (!pp_amr.contains("refine_grid_layout_x")) {
            pp_amr.add("refine_grid_layout_x", 1);
        }
        if (!pp_amr.contains("refine_grid_layout_y")) {
            pp_amr.add("refine_grid_layout_y", 1);
        }
        if (!pp_amr.contains("refine_grid_layout_z")) {
            pp_amr.add("refine_grid_layout_z", 0);
        }

        // Match the standalone ERF/REMORA entry points: keep the default AMR
        // max-grid size large so any additional splitting for rank count happens
        // in x/y only, unless the user explicitly overrides AMR grid sizes.
        int default_max_grid_size = 2048;
        pp_amr.queryAdd("max_grid_size", default_max_grid_size);

        int default_blocking_factor = 1;
        pp_amr.queryAdd("blocking_factor", default_blocking_factor);

        int default_n_proper = 2;
        pp_amr.queryAdd("n_proper", default_n_proper);

        // ERF's add_par default: never split grids in z. ERF rejects implicit
        // substepping (its default) without it, and amrex's own default is -1.
        int default_no_box_split_dir = 2;
        pp_amr.queryAdd("no_box_split_dir", default_no_box_split_dir);

        // The driver owns the combined ParmParse environment, so drop
        // the prefixed alias; the canonical max_step/stop_time keys remain.
        // Capture remora.stop_time before removing it: under a nonzero
        // ocean_time_offset the driver later re-keys an ocean-frame value, and a
        // user who set this explicitly deserves to be told it was discarded.
        // Querying after the scrub would never see it.
        amrex::Real user_remora_stop_time = 0.0;
        const bool user_set_remora_stop_time =
            amrex::ParmParse().query("remora.stop_time", user_remora_stop_time);
        amrex::ParmParse().remove("remora.max_step");
        amrex::ParmParse().remove("remora.stop_time");

        amrex::ParmParse pp_driver("driver");

        // What ERF is coupled to: REMORA (driver.ocean_model = remora) or WW3
        // (driver.wave_model = ww3), not yet both
        std::string ocean_model = "remora";
        pp_driver.query("ocean_model", ocean_model);
#ifdef COASTER_USE_WW3
        std::string wave_model = "ww3";
#else
        std::string wave_model = "none";
#endif
        pp_driver.query("wave_model", wave_model);
        if (ocean_model != "remora" && ocean_model != "none") {
            amrex::Abort("Unknown driver.ocean_model = " + ocean_model + ". Valid values: remora, none.");
        }
        if (wave_model != "ww3" && wave_model != "none") {
            amrex::Abort("Unknown driver.wave_model = " + wave_model + ". Valid values: ww3, none.");
        }
#ifdef COASTER_USE_WW3
        if (wave_model != "ww3") {
            amrex::Abort("This COASTER is built with COASTER_ENABLE_WW3, so it runs only as one "
                         "program of an MPMD pair with WW3 (driver.wave_model = ww3). Build "
                         "without it to run ERF with REMORA alone.");
        }
#else
        if (wave_model == "ww3") {
            amrex::Abort("driver.wave_model = ww3 needs COASTER built with -DCOASTER_ENABLE_WW3=ON");
        }
#endif
        if (wave_model == "ww3" && ocean_model == "remora") {
            amrex::Abort("ERF coupled to both REMORA and WW3 is not supported yet; "
                         "set driver.ocean_model = none to couple ERF to WW3");
        }
        if (ocean_model == "none" && wave_model == "none") {
            amrex::Abort("driver.ocean_model = none leaves ERF with nothing to couple to");
        }
#ifdef COASTER_USE_WW3
        if (ocean_model == "none") {
            int wave_driver_verbose = 0;
            pp_driver.query("v", wave_driver_verbose);
            coaster::RunAtmosphereWaves(wave_driver_verbose);
            return FinalizeCoaster();
        }
#endif

        int ocean_steps = 2;
        std::string atm2ocn_mode = "state";
        std::string coupling_direction;

        pp_driver.query("atm2ocn_mode", atm2ocn_mode);
        pp_driver.get("coupling_direction", coupling_direction);

        amrex::ParmParse pp_erf("erf");
        amrex::ParmParse pp_rem("remora");
        int driver_verbose = 0;
        pp_driver.query("v", driver_verbose);

        amrex::Real ocean_time_offset = 0.0;
        pp_driver.query("ocean_time_offset", ocean_time_offset);

        amrex::Real erf_dt;
        amrex::Real ocean_macro_dt;
        pp_erf.get("fixed_dt", erf_dt);
        pp_rem.get("fixed_dt", ocean_macro_dt);

        amrex::Real exchange_interval = ocean_macro_dt;
        pp_driver.query("exchange_interval", exchange_interval);
        const auto cadence = coaster::CoupledCadence::make(
            erf_dt, ocean_macro_dt, exchange_interval);

        amrex::Real stop_time = -1.0;
        const bool has_stop_time = amrex::ParmParse().query("stop_time", stop_time);
        const int stop_time_macro_steps = has_stop_time ? cadence.ocean_steps_before(stop_time) : -1;
        // REMORA advances on the absolute ocean clock once driver.ocean_time_offset
        // is applied, but it reads the unprefixed stop_time, which the deck and the
        // macro-step plan above express as elapsed-from-zero. Compute the ocean-frame
        // value here, where the macro-step plan lives, and hand it to the container:
        // the re-key must happen between the ERF and REMORA constructions so ERF
        // still reads the elapsed value and keeps its own dt clamp.
        amrex::Real ocean_frame_stop_time = -1.0;
        if (has_stop_time && ocean_time_offset != amrex::Real(0.0)) {
            ocean_frame_stop_time =
                ocean_time_offset + ocean_macro_dt * static_cast<amrex::Real>(stop_time_macro_steps);
            if (user_set_remora_stop_time) {
                amrex::Print() << "WARNING: remora.stop_time=" << user_remora_stop_time
                               << " is discarded; the driver derives REMORA's ocean-frame stop time "
                               << ocean_frame_stop_time
                               << " from stop_time and driver.ocean_time_offset.\n";
            }
        }
        int top_level_max_step = -1;
        const bool has_top_level_max_step = amrex::ParmParse().query("max_step", top_level_max_step);

        // ERF consumes amr.restart inside InitializeSolvers(), before the scrub below.
        std::string amr_restart_path;
        if (pp_amr.query("restart", amr_restart_path)) {
            amrex::Abort("amr.restart is not supported by the coupled driver; "
                         "set erf.restart and remora.restart together instead.");
        }

        std::string erf_restart_path;
        std::string remora_restart_path;
        const bool has_erf_restart = pp_erf.query("restart", erf_restart_path);
        const bool has_remora_restart = pp_rem.query("restart", remora_restart_path);
        if (has_erf_restart != has_remora_restart) {
            amrex::Abort("Coupled restart requires both erf.restart and remora.restart to be set together.");
        }

        RestartState restart_state;
        if (has_erf_restart) {
            const auto erf_meta =
                coaster::restart::ReadCheckpointHeaderMetadata(
                    erf_restart_path, coaster::restart::SolverKind::ERF);
            const auto rem_meta =
                coaster::restart::ReadCheckpointHeaderMetadata(
                    remora_restart_path, coaster::restart::SolverKind::REMORA);
            restart_state = BuildRestartState(erf_meta, rem_meta, erf_dt,
                                              ocean_macro_dt, ocean_time_offset, exchange_interval);
        }

        if (pp_driver.contains("coupled_one_step")) {
            amrex::Print() << "WARNING: driver.coupled_one_step is deprecated and ignored; "
                           << "use deck naming plus driver.coupling_direction instead.\n";
        }
        if (pp_driver.contains("synthetic_only")) {
            amrex::Print() << "WARNING: driver.synthetic_only is retired and ignored; "
                           << "synthetic-only mode has been removed.\n";
        }
        for (const char* key : {"max_grid_size", "max_grid_size_x", "max_grid_size_y", "max_grid_size_z"}) {
            if (pp_driver.contains(key)) {
                amrex::Print() << "WARNING: driver." << key << " is retired and ignored; "
                               << "the exchange uses the solvers' own grids, so set amr.max_grid_size instead.\n";
            }
        }

        auto lowercase = [](std::string value) {
            std::transform(value.begin(), value.end(), value.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            return value;
        };

        if (has_stop_time) {
            amrex::Print() << "stop_time = " << stop_time << "s, corresponding to " << stop_time_macro_steps << " steps" << std::endl;
        }
        if (has_top_level_max_step) {
            amrex::Print() << "max_step = " << top_level_max_step << std::endl;
        }
        if (has_stop_time && has_top_level_max_step) {
            ocean_steps = std::min(stop_time_macro_steps, top_level_max_step);
            amrex::Print() << "Clipping to minimum of stop_time steps and max_step = " << ocean_steps << std::endl;
        } else if (has_stop_time && !has_top_level_max_step) {
            ocean_steps = stop_time_macro_steps;
        } else if (!has_stop_time && has_top_level_max_step) {
            ocean_steps = top_level_max_step;
        } else {
            amrex::Abort("Either stop_time or max_step must be specified");
        }

        if (has_stop_time) {
            const amrex::Real clipped_stop_time =
                ocean_macro_dt * static_cast<amrex::Real>(stop_time_macro_steps);
            if (stop_time_macro_steps >= 0 &&
                stop_time > clipped_stop_time) {
                amrex::Print() << "WARNING: coupled driver only stops on exchange boundaries;"
                               << " stop_time=" << stop_time
                               << " is being clipped to " << clipped_stop_time
                               << " for driver-side termination.\n";
            }
        }

        if (restart_state.active) {
            amrex::Print() << "Restored coupled restart state:"
                                << " time=" << restart_state.restored_time
                                << " atm_tick=" << restart_state.atm_tick
                                << " completed_ocean_steps=" << restart_state.completed_ocean_steps
                                << std::endl;
            const int requested_ocean_steps = ocean_steps;
            ocean_steps = requested_ocean_steps - restart_state.completed_ocean_steps;
            if (ocean_steps < 0) {
                amrex::Abort("Restarted coupled run has already advanced beyond the requested max_step/stop_time target.");
            }
        } else {
            // Cold-start path keeps the original max_step/stop_time logic above.
        }

        cadence.require_boundary(ocean_steps);

        const amrex::Real expected_run_time =
            ocean_macro_dt * static_cast<amrex::Real>(ocean_steps);
        amrex::Print() << "Coupled run plan:"
                       << " expected_run_time=" << expected_run_time
                       << " erf_dt=" << erf_dt
                       << " ocean_dt=" << ocean_macro_dt
                       << " exchange_interval=" << exchange_interval
                       << " atm_steps_per_exchange=" << cadence.atmosphere_steps
                       << " ocean_steps_per_exchange=" << cadence.ocean_steps
                       << " ocean_steps=" << ocean_steps;
        if (restart_state.active) {
            amrex::Print() << " restored_time=" << restart_state.restored_time
                           << " completed_ocean_steps=" << restart_state.completed_ocean_steps
                           << " final_target_ocean_steps="
                           << (ocean_steps + restart_state.completed_ocean_steps);
        }
        if (has_stop_time) {
            amrex::Print() << " stop_time=" << stop_time
                           << " (either stop_time or max_step may terminate the run first)";
        } else {
            amrex::Print() << " stop_time=<unset>";
        }
        amrex::Print() << "\n";

        coaster::coupling::AtmosToOceanContract atm2ocn_contract = coaster::coupling::AtmosToOceanContract::StatePassing;
        if (atm2ocn_mode == "state") {
            atm2ocn_contract = coaster::coupling::AtmosToOceanContract::StatePassing;
        } else if (atm2ocn_mode == "flux") {
            atm2ocn_contract = coaster::coupling::AtmosToOceanContract::FluxPassing;
        } else {
            amrex::Abort("Unknown driver.atm2ocn_mode. Valid values: state, flux.");
        }

        bool use_two_way_coupling = false;
        const std::string coupling_direction_lc = lowercase(coupling_direction);

        if (coupling_direction_lc == "two_way") {
            use_two_way_coupling = true;
            // Tell ERF to expect coupled SST. This used to inject
            // land_surface_model=OceanSurf, which consumed ERF's one land
            // surface model slot and so made a two-way run mutually exclusive
            // with Noah-MP. Coupled SST now arrives through the lower-boundary
            // path instead, leaving erf.land_surface_model free for whatever
            // land surface the deck actually wants.
            pp_erf.add("use_coupled_sst", 1);
        } else if (coupling_direction_lc == "erftoremora") {
            use_two_way_coupling = false;
        } else {
            amrex::Abort("Unknown driver.coupling_direction. Valid values: ERFtoREMORA, two_way.");
        }

        // The surface current, like the SST, is a two-way lane that ERF has to expect.
        // ERF's own switch follows the driver's, so that the two cannot disagree: ERF
        // waiting for a current the driver never sends would abort at the first exchange.
        {
            amrex::ParmParse pp_driver_cur("driver");
            bool couple_currents = false;
            pp_driver_cur.query("couple_currents", couple_currents);
            bool erf_coupled_currents = false;
            pp_erf.query("use_coupled_currents", erf_coupled_currents);
            if (erf_coupled_currents && !couple_currents) {
                amrex::Abort("erf.use_coupled_currents is set, but the driver sends no current. "
                             "Set driver.couple_currents = true instead.");
            }
            if (couple_currents && use_two_way_coupling) {
                pp_erf.add("use_coupled_currents", 1);
            }
        }

        const coaster::ERFTopology atm_topology = coaster::ReadERFTopology();
        const amrex::Vector<amrex::Real>& atm_lo = atm_topology.lo;
        const amrex::Vector<amrex::Real>& atm_hi = atm_topology.hi;
        const amrex::Vector<int>& n_cell_atm = atm_topology.n_cell;
        const amrex::Array<int,AMREX_SPACEDIM> atm_is_periodic = atm_topology.is_periodic;
        amrex::Vector<amrex::Real> ocn_lo;
        amrex::Vector<amrex::Real> ocn_hi;
        amrex::Vector<int> n_cell_ocn;
        amrex::Array<int,AMREX_SPACEDIM> ocn_is_periodic{1, 1, 0};
        if (!pp_rem.queryarr("prob_lo", ocn_lo, 0, AMREX_SPACEDIM)) {
            amrex::Abort("Missing required input: remora.prob_lo");
        }
        if (!pp_rem.queryarr("prob_hi", ocn_hi, 0, AMREX_SPACEDIM)) {
            amrex::Abort("Missing required input: remora.prob_hi");
        }
        if (!pp_rem.queryarr("n_cell", n_cell_ocn, 0, AMREX_SPACEDIM)) {
            amrex::Abort("Missing required input: remora.n_cell");
        }
        amrex::Vector<int> ocn_periodic_vec;
        if (!pp_rem.queryarr("is_periodic", ocn_periodic_vec, 0, AMREX_SPACEDIM)) {
            amrex::Abort("Missing required input: remora.is_periodic");
        }
        ocn_is_periodic = {ocn_periodic_vec[0], ocn_periodic_vec[1], ocn_periodic_vec[2]};

        amrex::RealBox atm_rb(atm_lo.data(), atm_hi.data());
        amrex::RealBox ocn_rb(ocn_lo.data(), ocn_hi.data());

        // The mapping branch supports non-conformal atmosphere/ocean layouts.
        // Keep these details visible in the logs, but do not abort when the
        // coupled grids have different horizontal extents or incompatible
        // integer ratios. The remap layer is responsible for handling those
        // cases.
        const bool matching_horizontal_bounds =
            atm_lo[0] == ocn_lo[0] && atm_lo[1] == ocn_lo[1] &&
            atm_hi[0] == ocn_hi[0] && atm_hi[1] == ocn_hi[1];
        const bool integer_ratio_horizontal_counts =
            (n_cell_ocn[0] != 0 && n_cell_ocn[1] != 0) &&
            (n_cell_atm[0] % n_cell_ocn[0] == 0) &&
            (n_cell_atm[1] % n_cell_ocn[1] == 0);
        if (amrex::ParallelDescriptor::IOProcessor() &&
            (!matching_horizontal_bounds || !integer_ratio_horizontal_counts))
        {
            amrex::Print()
                << "WARNING: coupled grids are non-conformal."
                << " atm_lo=(" << atm_lo[0] << "," << atm_lo[1] << ")"
                << " atm_hi=(" << atm_hi[0] << "," << atm_hi[1] << ")"
                << " atm_ncell=(" << n_cell_atm[0] << "," << n_cell_atm[1] << ")"
                << " ocn_lo=(" << ocn_lo[0] << "," << ocn_lo[1] << ")"
                << " ocn_hi=(" << ocn_hi[0] << "," << ocn_hi[1] << ")"
                << " ocn_ncell=(" << n_cell_ocn[0] << "," << n_cell_ocn[1] << ")"
                << ". Proceeding with mapping-branch remap support.\n";
        }

        const coaster::SolverRefinement atm_refinement = coaster::ReadSolverRefinement("erf");
        const coaster::SolverRefinement ocn_refinement = coaster::ReadSolverRefinement("remora");
        if (restart_state.active) {
            CheckRestartLevels("ERF", erf_restart_path, restart_state.erf_finest_level,
                               atm_refinement);
            CheckRestartLevels("REMORA", remora_restart_path, restart_state.remora_finest_level,
                               ocn_refinement);
        }
        for (const auto& [name, refinement] : {std::pair{"ERF", &atm_refinement},
                                               std::pair{"REMORA", &ocn_refinement}}) {
            amrex::Print() << "Coupled refinement: " << name << " max_level="
                           << refinement->max_level;
            for (int lev = 0; lev < refinement->max_level; ++lev) {
                amrex::Print() << " ref_ratio[" << lev << "]=" << refinement->ref_ratio[lev];
            }
            amrex::Print() << "\n";
        }
        int coord = 0;
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            atm_is_periodic[0] == ocn_is_periodic[0] &&
            atm_is_periodic[1] == ocn_is_periodic[1],
            "ERF and REMORA horizontal periodicity must match for coupling.");
        amrex::Array<int,AMREX_SPACEDIM> is_periodic = atm_is_periodic;

        amrex::Print() << "Running coupled ERF <-> REMORA\n";
        if (driver_verbose >= 2 && amrex::ParallelDescriptor::IOProcessor()) {
            amrex::Print()
                << "========================================================\n"
                << "[driver] Enter Coupled ERF <-> REMORA Execution\n"
                << "main.cpp is handing control to the coupled driver container.\n"
                << "========================================================\n";
        }
        coaster::CoasterMBContainer container(
            atm_rb, n_cell_atm, ocn_rb, n_cell_ocn,
            atm_refinement, ocn_refinement, coord, is_periodic,
            erf_dt, ocean_macro_dt,
            cadence.atmosphere_steps, cadence.ocean_steps,
            atm2ocn_contract, use_two_way_coupling);
        container.SetOceanFrameStopTime(ocean_frame_stop_time);
        container.InitializeSolvers();
        container.InitializeBlocks();
        if (restart_state.active) {
            container.SetAtmosphereTick(restart_state.atm_tick);
        }
        container.PrefillAtmosToOceanFallbacks();

        amrex::ParmParse().remove("amr.check_int");
        amrex::ParmParse().remove("amr.check_per");
        amrex::ParmParse().remove("amr.check_int_time");
        amrex::ParmParse().remove("amr.restart");
        amrex::ParmParse().remove("amr.regrid_int");
        amrex::ParmParse().remove("amr.do_substep");
        amrex::ParmParse().remove("amr.iterate_grids");

        container.AdvanceBlocks(ocean_steps);
    } catch (const std::exception& error) {
        amrex::Abort(error.what());
    }

    return FinalizeCoaster();
}
