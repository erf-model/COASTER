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
    // The key max_level came from, for messages: <prefix>.max_level, or amr.max_level
    std::string max_level_key;
};

// Reads the refinement ratios given in one namespace, as ref_ratio_vect (x, y and z for each
// level) or ref_ratio (one value for each level, used in x and y, with 1 in z). Levels past
// the last ratio given take that ratio. Returns false if neither key is given.
inline bool
ReadRefinementRatios (const std::string& ns, int max_level, amrex::Vector<amrex::IntVect>& ratio)
{
    amrex::ParmParse pp(ns);
    const int n_vect = pp.countval("ref_ratio_vect");
    const int n_int = pp.countval("ref_ratio");
    if (n_vect > 0 && n_int > 0) {
        amrex::Abort(ns + ".ref_ratio and " + ns + ".ref_ratio_vect are both given; give one.");
    }
    amrex::Vector<amrex::IntVect> given;
    if (n_vect > 0) {
        if (n_vect % AMREX_SPACEDIM != 0) {
            amrex::Abort(ns + ".ref_ratio_vect needs " + std::to_string(AMREX_SPACEDIM) +
                         " values per level.");
        }
        amrex::Vector<int> v;
        pp.getarr("ref_ratio_vect", v);
        for (int i = 0; i < n_vect; i += AMREX_SPACEDIM) {
            given.push_back(amrex::IntVect(AMREX_D_DECL(v[i], v[i+1], v[i+2])));
        }
    } else if (n_int > 0) {
        amrex::Vector<int> v;
        pp.getarr("ref_ratio", v);
        for (const int rr : v) {
            given.push_back(amrex::IntVect(AMREX_D_DECL(rr, rr, 1)));
        }
    } else {
        return false;
    }
    for (const auto& rr : given) {
        if (rr.min() < 1) {
            amrex::Abort(ns + (n_vect > 0 ? ".ref_ratio_vect" : ".ref_ratio") +
                         " has a ratio below 1.");
        }
    }
    ratio.resize(max_level);
    for (int lev = 0; lev < max_level; ++lev) {
        ratio[lev] = given[std::min(lev, static_cast<int>(given.size()) - 1)];
    }
    return true;
}

// Reads <prefix>.max_level and the refinement ratios of one solver, so ERF and REMORA can
// refine differently. Each falls back to the amr. key and then to a single level with a
// ratio of 2 in x and y and 1 in z (REMORA cannot refine in z).
//
// The driver exchanges fields on level 0 only and hands them to the finer levels of the
// receiving solver, so the grids must stay fixed after initialization: while a solver has
// more than one level, a positive regrid interval stops the run, and an unset one is set to
// -1 (REMORA otherwise regrids every 2 steps).
inline SolverRefinement
ReadSolverRefinement (const std::string& prefix)
{
    amrex::ParmParse pp(prefix);
    amrex::ParmParse pp_amr("amr");
    SolverRefinement r;
    std::string max_level_key = prefix + ".max_level";
    if (!pp.query("max_level", r.max_level) && pp_amr.query("max_level", r.max_level)) {
        max_level_key = "amr.max_level";
    }
    r.max_level_key = max_level_key;
    if (r.max_level < 0) {
        amrex::Abort(max_level_key + " must be 0 or more.");
    }

    // Both namespaces' ratios are read, and so checked, even when they are not used
    amrex::Vector<amrex::IntVect> amr_ratio;
    const bool amr_given = ReadRefinementRatios("amr", r.max_level, amr_ratio);
    const bool own_given = ReadRefinementRatios(prefix, r.max_level, r.ref_ratio);
    if (r.max_level == 0) {
        r.ref_ratio.assign(1, amrex::IntVect(AMREX_D_DECL(2,2,1)));
        return r;
    }
    if (!own_given) {
        if (amr_given) {
            r.ref_ratio = amr_ratio;
        } else {
            r.ref_ratio.assign(r.max_level, amrex::IntVect(AMREX_D_DECL(2,2,1)));
        }
    }

    // AMReX itself reads amr.ref_ratio_vect while making each solver's mesh, before the
    // driver's ratios replace it, and stops unless it has a value for every level
    const int n_amr_vect = pp_amr.countval("ref_ratio_vect");
    if (n_amr_vect > 0 && n_amr_vect < AMREX_SPACEDIM * r.max_level) {
        amrex::Abort("amr.ref_ratio_vect has " + std::to_string(n_amr_vect) + " values, but " +
                     max_level_key + " is " + std::to_string(r.max_level) + ", which needs " +
                     std::to_string(AMREX_SPACEDIM * r.max_level) + ". Give a ratio for "
                     "every level, or give the shorter list as " + prefix + ".ref_ratio_vect.");
    }

    // ERF reads erf.regrid_int and REMORA amr.regrid_int
    const std::string regrid_ns = (prefix == "erf") ? "erf" : "amr";
    const std::string regrid_key = regrid_ns + ".regrid_int";
    amrex::ParmParse pp_regrid(regrid_ns);
    int regrid_int = -1;
    if (!pp_regrid.query("regrid_int", regrid_int)) {
        pp_regrid.add("regrid_int", -1);
    } else if (regrid_int > 0) {
        amrex::Abort(max_level_key + " is " + std::to_string(r.max_level) + ", but " +
                     regrid_key + " is " + std::to_string(regrid_int) + ". A coupled run keeps "
                     "the grids made at initialization; remove " + regrid_key + ".");
    }
    return r;
}
} // namespace coaster

#endif
