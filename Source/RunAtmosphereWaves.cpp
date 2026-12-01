#include "RunAtmosphereWaves.H"
#include "CoasterWaveCoupler.H"
#include "ERFTopology.H"
#include "StandaloneSolverRuns.H"

#include <AMReX_IntVect.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_RealBox.H>

#include <limits>
#include <string>

namespace erf_remora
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

    const ERFTopology topo = ReadERFTopology();
    const amrex::RealBox atm_rb(topo.lo.data(), topo.hi.data());

    // The wave fields reach level 0 only
    const int max_level = 0;
    const int coord = 0;
    const amrex::Vector<amrex::IntVect> ref_ratio(1, amrex::IntVect(2));

    amrex::Print() << "Running coupled ERF <-> WW3\n";

    void* erf = CreateERFSolver(atm_rb, max_level, topo.n_cell, coord, ref_ratio, topo.is_periodic);
    ERFEnableWaveCoupling(erf);
    InitERFSolver(erf);

    CoasterWaveCoupler coupler(erf, mask_check, driver_verbose);

    // The wave fields are needed before the first step
    coupler.Exchange();

    amrex::Real time = 0.0;
    int step = 0;
    // A step shorter than this is the remainder ERF clips at stop_time
    const amrex::Real time_tol = amrex::Real(1.e-8) * erf_dt;
    while (step < max_step && time < stop_time - time_tol) {
        coupler.Exchange();
        const amrex::Real dt_used = ERFEvolveOneStep(erf, time, erf_dt);
        if (dt_used == amrex::Real(0.0)) { break; }
        time += dt_used;
        ++step;
    }

    ERFWriteAtFinalTime(erf);

    amrex::Print() << "ERF <-> WW3 run took " << step << " ERF steps and "
                   << coupler.NumExchanges() << " exchanges, to time " << time << "\n";

    DestroyERFSolver(erf);
}
} // namespace erf_remora
