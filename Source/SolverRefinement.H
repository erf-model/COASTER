#ifndef COASTER_SOLVER_REFINEMENT_H_
#define COASTER_SOLVER_REFINEMENT_H_

#include <AMReX.H>
#include <AMReX_IntVect.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Vector.H>

#include <algorithm>
#include <string>

namespace coaster
{
// The mesh refinement of one solver in a coupled run: its finest allowed level and the
// refinement ratio between each level and the next
struct SolverRefinement {
    int max_level = 0;
    amrex::Vector<amrex::IntVect> ref_ratio;
};

// Reads <prefix>.max_level and <prefix>.ref_ratio_vect, falling back to amr.max_level and
// amr.ref_ratio_vect, so ERF and REMORA can refine differently. The default is a single
// level, and a ratio of 2 in x and y and 1 in z (REMORA cannot refine in z).
//
// The driver exchanges fields on level 0 only and hands them to the finer levels of the
// receiving solver, so the grids must stay fixed after initialization: regridding is
// refused while a solver has more than one level.
inline SolverRefinement
ReadSolverRefinement (const std::string& prefix)
{
    amrex::ParmParse pp(prefix);
    amrex::ParmParse pp_amr("amr");
    SolverRefinement r;
    if (!pp.query("max_level", r.max_level)) {
        pp_amr.query("max_level", r.max_level);
    }
    if (r.max_level < 0) {
        amrex::Abort(prefix + ".max_level must be 0 or more.");
    }
    if (r.max_level == 0) {
        r.ref_ratio.assign(1, amrex::IntVect(AMREX_D_DECL(2,2,1)));
        return r;
    }

    amrex::Vector<int> ratios;
    const std::string key = "ref_ratio_vect";
    const bool own = pp.countval(key.c_str()) > 0;
    if (own) {
        pp.getarr(key.c_str(), ratios);
    } else if (pp_amr.countval(key.c_str()) > 0) {
        pp_amr.getarr(key.c_str(), ratios);
    }
    if (ratios.empty()) {
        ratios = {AMREX_D_DECL(2,2,1)};
    }
    if (ratios.size() % AMREX_SPACEDIM != 0) {
        amrex::Abort(std::string(own ? prefix : "amr") + ".ref_ratio_vect needs " +
                     std::to_string(AMREX_SPACEDIM) + " values per level.");
    }
    const int nr = static_cast<int>(ratios.size()) / AMREX_SPACEDIM;
    r.ref_ratio.resize(r.max_level);
    for (int lev = 0; lev < r.max_level; ++lev) {
        // Levels past the last ratio given take that one, as AMReX does
        const int src = std::min(lev, nr - 1);
        r.ref_ratio[lev] = amrex::IntVect(AMREX_D_DECL(ratios[AMREX_SPACEDIM*src],
                                                       ratios[AMREX_SPACEDIM*src + 1],
                                                       ratios[AMREX_SPACEDIM*src + 2]));
    }

    // ERF reads erf.regrid_int and REMORA amr.regrid_int
    int regrid_int = -1;
    const std::string regrid_key = (prefix == "erf") ? "erf.regrid_int" : "amr.regrid_int";
    amrex::ParmParse((prefix == "erf") ? "erf" : "amr").query("regrid_int", regrid_int);
    if (regrid_int > 0) {
        amrex::Abort(prefix + ".max_level is " + std::to_string(r.max_level) + ", but " +
                     regrid_key + " is " + std::to_string(regrid_int) + ". A coupled run keeps "
                     "the grids made at initialization; remove " + regrid_key + ".");
    }
    return r;
}
} // namespace coaster

#endif
