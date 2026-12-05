#include "RunAtmosphereWaves.H"
#include "CoasterWaveCoupler.H"
#include "CoupledCadence.H"
#include "ERFTopology.H"
#include "SolverRefinement.H"
#include "StandaloneSolverRuns.H"

#include <AMReX_IntVect.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_RealBox.H>

#include <cmath>
#include <limits>
#include <string>

namespace coaster
{
void
RunAtmosphereWaves (int driver_verbose)
{
    amrex::ParmParse pp_top;
    amrex::ParmParse pp_erf("erf");
    amrex::ParmParse pp_driver("driver");

    // A restart would need WW3 restarted at the same time, which nothing arranges yet
    if (pp_erf.contains("restart") || amrex::ParmParse("amr").contains("restart")) {
        amrex::Abort("Restart is not supported for ERF coupled to WW3");
    }

    std::string mask_check_name = "abort";
    pp_driver.query("wave_mask_check", mask_check_name);
    const WaveMaskCheck mask_check = ParseWaveMaskCheck(mask_check_name);

    amrex::Real erf_dt = 0.0;
    pp_erf.get("fixed_dt", erf_dt);

    int max_step = -1;
    const bool has_max_step = pp_top.query("max_step", max_step);
    amrex::Real stop_time = std::numeric_limits<amrex::Real>::max();
    const bool has_stop_time = pp_top.query("stop_time", stop_time);
    if (!has_max_step && !has_stop_time) {
        amrex::Abort("Either stop_time or max_step must be specified");
    }
    if (!has_max_step) { max_step = std::numeric_limits<int>::max(); }

    // ERF steps between exchanges: driver.exchange_interval seconds, every step by default
    amrex::Real exchange_interval = erf_dt;
    const bool has_exchange_interval = pp_driver.query("exchange_interval", exchange_interval);
    const int steps_per_exchange = CoupledCadence::integral_steps(
        exchange_interval, erf_dt, "driver.exchange_interval / erf.fixed_dt");
    if (steps_per_exchange < 1) {
        amrex::Abort("driver.exchange_interval must hold at least one ERF step");
    }

    // The steps ERF will take, and so the exchanges WW3's deck has to make
    long n_steps = max_step;
    if (has_stop_time) {
        const auto steps_to_stop = static_cast<long>(std::ceil(stop_time / erf_dt - 1.e-8));
        n_steps = std::min(n_steps, std::max(steps_to_stop, 0L));
    }
    const long n_exchanges = 1 + (n_steps + steps_per_exchange - 1) / steps_per_exchange;

    const ERFTopology topo = ReadERFTopology();
    const amrex::RealBox atm_rb(topo.lo.data(), topo.hi.data());

    // The wave fields reach level 0 only, so ERF runs on one level
    const SolverRefinement erf_refinement = ReadSolverRefinement("erf");
    if (erf_refinement.max_level > 0) {
        amrex::Abort("The ERF-WW3 coupling runs ERF on one level, but erf.max_level (or "
                     "amr.max_level) is " + std::to_string(erf_refinement.max_level) +
                     ". Set erf.max_level = 0.");
    }
    const int max_level = 0;
    const int coord = 0;
    const amrex::Vector<amrex::IntVect> ref_ratio(1, amrex::IntVect(2));

    amrex::Print() << "Running coupled ERF <-> WW3: an exchange every " << exchange_interval
                   << " s (" << steps_per_exchange << " ERF steps); " << n_steps << " ERF steps make "
                   << n_exchanges << " exchanges, the number WW3's deck has to make\n";

    void* erf = CreateERFSolver(atm_rb, max_level, topo.n_cell, coord, ref_ratio, topo.is_periodic);
    ERFEnableWaveCoupling(erf);
    InitERFSolver(erf);

    CoasterWaveCoupler coupler(erf, mask_check, driver_verbose);

    // The wave fields are needed before the first step. WW3's first call only reports
    //    its initial state; from the second on, each exchange at the start of an interval
    //    sends ERF's wind there, WW3 advances the interval with it, and ERF advances the
    //    interval with the wave fields WW3 reached at its end.
    coupler.Exchange();

    amrex::Real time = 0.0;
    int step = 0;
    // A step shorter than this is the remainder ERF clips at stop_time
    const amrex::Real time_tol = amrex::Real(1.e-8) * erf_dt;
    while (step < max_step && time < stop_time - time_tol) {
        if (step % steps_per_exchange == 0) { coupler.Exchange(); }
        const amrex::Real dt_used = ERFEvolveOneStep(erf, time, erf_dt);
        if (dt_used == amrex::Real(0.0)) { break; }
        // The exchanges are counted in steps, so the steps must be erf.fixed_dt; only the
        //    last one may be cut short at stop_time
        if (has_exchange_interval && std::abs(dt_used - erf_dt) > time_tol &&
            time + dt_used < stop_time - time_tol) {
            amrex::Abort("ERF took a step of " + std::to_string(dt_used) + " s, not erf.fixed_dt = " +
                         std::to_string(erf_dt) + " s, so its exchanges with WW3 no longer fall every "
                         "driver.exchange_interval; choose an erf.fixed_dt that ERF keeps");
        }
        time += dt_used;
        ++step;
    }

    ERFWriteAtFinalTime(erf);

    amrex::Print() << "ERF <-> WW3 run took " << step << " ERF steps and "
                   << coupler.NumExchanges() << " exchanges, to time " << time << "\n";

    DestroyERFSolver(erf);
}
} // namespace coaster
