#ifndef COASTER_AVERAGE_DOWN_EXCHANGE_H_
#define COASTER_AVERAGE_DOWN_EXCHANGE_H_

#include <AMReX_MultiFab.H>
#include <AMReX_Vector.H>

#include <limits>

namespace coaster
{

// Averages the remapped fields of one level onto the level below, so that a coarse cell
// under finer cells holds the mean of what they receive.
//
// A finer cell receives cover * remapped + (1 - cover) * (value from the level below), and
// the mean is over the finer cells that take exchanged values (fine_mask nonzero). So with
// C the mean of cover over those cells and r their cover-weighted mean of remapped values,
// a coarse cell becomes C * r + (1 - C) * (its own value).
//
// If the coarse level is itself a finer level, its remapped values count only for its own
// covered fraction, crse_cover. The averaged values stand for the part C of that fraction,
// and crse_cover itself does not change. A cell with crse_cover = 0 has no remapped value
// and stays without one.
//
// Coarse cells with crse_mask = 0, or with no covered finer cell, are unchanged. A null mask
// takes every cell, a null crse_cover is 1, and null lanes are skipped. ratio is 1 in z.
inline void
AverageDownExchangedFields (const amrex::Vector<amrex::MultiFab*>& fine,
                            const amrex::MultiFab& fine_cover, const amrex::MultiFab* fine_mask,
                            const amrex::Vector<amrex::MultiFab*>& crse,
                            const amrex::MultiFab* crse_cover, const amrex::MultiFab* crse_mask,
                            const amrex::IntVect& ratio)
{
    using namespace amrex;
    AMREX_ALWAYS_ASSERT(fine.size() == crse.size());
    // Nonzero where a cell takes exchanged values, on the layout of the fields
    auto mask_on = [] (const BoxArray& ba, const DistributionMapping& dm, const MultiFab* mask) {
        MultiFab m(ba, dm, 1, 0);
        m.setVal(Real(1.0));
        if (mask != nullptr) { m.ParallelCopy(*mask, 0, 0, 1); }
        return m;
    };
    const BoxArray& fba = fine_cover.boxArray();
    const DistributionMapping& fdm = fine_cover.DistributionMap();
    const MultiFab fmask = mask_on(fba, fdm, fine_mask);
    const BoxArray cba = amrex::coarsen(fba, ratio);
    const int rx = ratio[0];
    const int ry = ratio[1];

    // Over the finer cells in each coarse cell: the number that take exchanged values and
    // the sum of their covered fractions
    MultiFab count(cba, fdm, 2, 0);
    for (MFIter mfi(count, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const& n = count.array(mfi);
        auto const& w = fmask.const_array(mfi);
        auto const& c = fine_cover.const_array(mfi);
        ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            n(i,j,k,0) = Real(0.0);
            n(i,j,k,1) = Real(0.0);
            for (int jj = j*ry; jj < (j+1)*ry; ++jj) {
                for (int ii = i*rx; ii < (i+1)*rx; ++ii) {
                    if (w(ii,jj,k) != Real(0.0)) {
                        n(i,j,k,0) += Real(1.0);
                        n(i,j,k,1) += amrex::min(Real(1.0), amrex::max(Real(0.0), c(ii,jj,k)));
                    }
                }
            }
        });
    }

    MultiFab count_c, sum_c, cmask, ccover;
    for (int lane = 0; lane < static_cast<int>(fine.size()); ++lane) {
        if (fine[lane] == nullptr || crse[lane] == nullptr) { continue; }
        AMREX_ALWAYS_ASSERT(fine[lane]->boxArray() == fba && fine[lane]->DistributionMap() == fdm);
        MultiFab sum(cba, fdm, 1, 0);
        for (MFIter mfi(sum, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const& s = sum.array(mfi);
            auto const& w = fmask.const_array(mfi);
            auto const& c = fine_cover.const_array(mfi);
            auto const& f = fine[lane]->const_array(mfi);
            ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                s(i,j,k) = Real(0.0);
                for (int jj = j*ry; jj < (j+1)*ry; ++jj) {
                    for (int ii = i*rx; ii < (i+1)*rx; ++ii) {
                        if (w(ii,jj,k) != Real(0.0)) {
                            s(i,j,k) += f(ii,jj,k)
                                * amrex::min(Real(1.0), amrex::max(Real(0.0), c(ii,jj,k)));
                        }
                    }
                }
            });
        }

        const BoxArray& ba = crse[lane]->boxArray();
        const DistributionMapping& dm = crse[lane]->DistributionMap();
        if (!count_c.ok()) {
            count_c.define(ba, dm, 2, 0);
            count_c.setVal(Real(0.0));
            count_c.ParallelCopy(count, 0, 0, 2);
            sum_c.define(ba, dm, 1, 0);
            cmask = mask_on(ba, dm, crse_mask);
            ccover = mask_on(ba, dm, crse_cover);
        }
        AMREX_ALWAYS_ASSERT(count_c.boxArray() == ba && count_c.DistributionMap() == dm);
        sum_c.setVal(Real(0.0));
        sum_c.ParallelCopy(sum, 0, 0, 1);
        for (MFIter mfi(*crse[lane], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const& v = crse[lane]->array(mfi);
            auto const& n = count_c.const_array(mfi);
            auto const& s = sum_c.const_array(mfi);
            auto const& w = cmask.const_array(mfi);
            auto const& c = ccover.const_array(mfi);
            ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                if (w(i,j,k) != Real(0.0) && n(i,j,k,1) > Real(0.0) && c(i,j,k) > Real(0.0)) {
                    // Of the coarse cell's covered fraction, the share the average stands for.
                    // The divisors are positive here, and are floored because a vectorized
                    // loop may also divide on the cells the condition skips.
                    const Real tiny = std::numeric_limits<Real>::min();
                    const Real mean = s(i,j,k) / amrex::max(n(i,j,k,1), tiny);
                    const Real share = amrex::min(Real(1.0),
                        n(i,j,k,1) / amrex::max(n(i,j,k,0) * c(i,j,k), tiny));
                    v(i,j,k) = share * mean + (Real(1.0) - share) * v(i,j,k);
                }
            });
        }
    }
}

}

#endif
