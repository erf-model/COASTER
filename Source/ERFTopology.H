#ifndef COASTER_ERF_TOPOLOGY_H_
#define COASTER_ERF_TOPOLOGY_H_

#include <AMReX.H>
#include <AMReX_Array.H>
#include <AMReX_ParmParse.H>
#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

namespace erf_remora
{
// The atmosphere grid as the coupled deck gives it: erf.prob_lo, exactly one of
// erf.prob_hi and erf.prob_extent, erf.n_cell and erf.is_periodic
struct ERFTopology {
    amrex::Vector<amrex::Real> lo;
    amrex::Vector<amrex::Real> hi;
    amrex::Vector<int> n_cell;
    amrex::Array<int,AMREX_SPACEDIM> is_periodic{1, 1, 0};
};

inline ERFTopology
ReadERFTopology ()
{
    amrex::ParmParse pp_erf("erf");
    ERFTopology t;
    if (!pp_erf.queryarr("prob_lo", t.lo, 0, AMREX_SPACEDIM)) {
        amrex::Abort("Missing required input: erf.prob_lo");
    }
    const bool has_prob_hi = pp_erf.queryarr("prob_hi", t.hi, 0, AMREX_SPACEDIM);
    amrex::Vector<amrex::Real> extent;
    const bool has_prob_extent = pp_erf.queryarr("prob_extent", extent, 0, AMREX_SPACEDIM);
    if (has_prob_hi == has_prob_extent) {
        amrex::Abort("ERF topology requires exactly one of erf.prob_hi or erf.prob_extent.");
    }
    if (has_prob_extent) {
        t.hi.resize(AMREX_SPACEDIM);
        for (int i = 0; i < AMREX_SPACEDIM; ++i) {
            t.hi[i] = t.lo[i] + extent[i];
        }
    }
    if (!pp_erf.queryarr("n_cell", t.n_cell, 0, AMREX_SPACEDIM)) {
        amrex::Abort("Missing required input: erf.n_cell");
    }
    amrex::Vector<int> periodic;
    if (!pp_erf.queryarr("is_periodic", periodic, 0, AMREX_SPACEDIM)) {
        amrex::Abort("Missing required input: erf.is_periodic");
    }
    t.is_periodic = {periodic[0], periodic[1], periodic[2]};
    return t;
}
} // namespace erf_remora

#endif
