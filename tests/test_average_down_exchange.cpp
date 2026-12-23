// AverageDownExchangedFields on hand-computed cases, or a check of exchange plotfiles from a
// case without land:
//   test_average_down_exchange mean <plotfile> ...
//     level 0 is the mean of level 1 wherever level 1 is fully covered
//   test_average_down_exchange edge <plotfile> <level-0 plotfile> <tolerance>
//     where level 1 is partly covered, level 0 is C * (cover-weighted mean of level 1)
//     + (1 - C) * (the second plotfile, from a run that exchanges on level 0 only), with C
//     the mean cover
#include "AverageDownExchange.H"

#include <AMReX.H>
#include <AMReX_ParmParse.H>
#include <AMReX_PlotFileUtil.H>
#include <cmath>
#include <limits>
#include <string>

using namespace amrex;
using coaster::AverageDownExchangedFields;

namespace {

void
require (bool ok, const std::string& what)
{
    if (!ok) { Abort("test_average_down_exchange: " + what); }
}

// The value at one cell, on every rank
Real
at (const MultiFab& mf, int i, int j)
{
    Real v = 0;
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(IntVect(i,j,0))) { v = mf[mfi](IntVect(i,j,0)); }
    }
    ParallelDescriptor::ReduceRealSum(v);
    return v;
}

template <class F>
void
fill (MultiFab& mf, F f)
{
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        auto const& a = mf.array(mfi);
        LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) { a(i,j,k) = f(i,j); });
    }
}

void
require_value (const MultiFab& mf, int i, int j, Real expected, const std::string& what)
{
    const Real v = at(mf, i, j);
    require(std::abs(v - expected) < Real(1.e-12),
            what + ": " + std::to_string(v) + ", expected " + std::to_string(expected));
}

// An 8 x 8 coarse level split in x, and a finer patch over coarse cells 2 to 5 split in y,
// with refinement ratio 2 and the remapped value 10 I + J + (0, 1, 2, 3) over the four finer
// cells of coarse cell (I,J)
void
check_hand_cases ()
{
    BoxArray cba(Box(IntVect(0,0,0), IntVect(7,7,0)));
    cba.maxSize(IntVect(4,8,1));
    BoxArray fba(Box(IntVect(4,4,0), IntVect(11,11,0)));
    fba.maxSize(IntVect(8,4,1));
    const DistributionMapping cdm(cba), fdm(fba);
    const IntVect ratio(2,2,1);

    MultiFab crse(cba, cdm, 1, 0), crse_mask(cba, cdm, 1, 0), crse_cover(cba, cdm, 1, 0);
    MultiFab fine(fba, fdm, 1, 0), fine_mask(fba, fdm, 1, 0), fine_cover(fba, fdm, 1, 0);
    fill(fine, [] (int i, int j) { return Real(10*(i/2) + j/2 + i%2 + 2*(j%2)); });

    // Full cover and no masks, onto level 0
    crse.setVal(-1);
    crse_cover.setVal(1);
    fine_cover.setVal(1);
    AverageDownExchangedFields({&fine, nullptr}, fine_cover, nullptr, {&crse, nullptr},
                               crse_cover, nullptr, ratio, true);
    require_value(crse, 2, 2, Real(23.5), "a covered cell takes the mean");
    require_value(crse, 5, 5, Real(56.5), "a covered cell takes the mean");
    require_value(crse, 1, 2, -1, "a cell outside the patch is unchanged");

    // In every coarse cell, the finer cell with value + 0 has cover 0.5, the one with + 1 is
    // masked, and the one with + 2 has cover 0; coarse cell (4,4) is masked
    crse.setVal(-1);
    fill(fine_cover, [] (int i, int j) { return (j%2 == 0) ? Real(0.5) : Real(i%2); });
    fill(fine_mask, [] (int i, int j) { return (i%2 == 1 && j%2 == 0) ? Real(0) : Real(1); });
    fill(crse_mask, [] (int i, int j) { return (i == 4 && j == 4) ? Real(0) : Real(1); });
    AverageDownExchangedFields({&fine}, fine_cover, &fine_mask, {&crse}, crse_cover, &crse_mask,
                               ratio, true);
    // Finer cells receive 0.5*33 + 0.5*(-1) = 16, -1 and 36: mean 17
    require_value(crse, 3, 3, 17, "partial cover and a masked finer cell");
    require_value(crse, 4, 4, -1, "a masked coarse cell is unchanged");

    // As before, but level 0 has no remapped value in column 3 and holds a placeholder there,
    // which must not enter the mean: (0.5*33 + 1*36) / 1.5 over the finer cells
    crse.setVal(-1);
    fill(crse_cover, [] (int i, int) { return (i == 3) ? Real(0) : Real(1); });
    AverageDownExchangedFields({&fine}, fine_cover, &fine_mask, {&crse}, crse_cover, &crse_mask,
                               ratio, true);
    require_value(crse, 3, 3, 35, "a placeholder on level 0 is replaced");
    // Finer cells receive 0.5*23 + 0.5*(-1) = 11, -1 and 26: mean 12
    require_value(crse, 2, 3, 12, "the next cell, with a value, is averaged");

    // The coarse level is itself remapped with cover 0.5. The averaged values, which stand for
    // 0.25 of a coarse cell, take half of its share, and none where it has no share.
    crse.setVal(-1);
    fill(fine_cover, [] (int, int) { return Real(0.25); });
    fill(crse_cover, [] (int i, int) { return (i == 5) ? Real(0) : Real(0.5); });
    AverageDownExchangedFields({&fine}, fine_cover, nullptr, {&crse}, crse_cover, nullptr, ratio, false);
    require_value(crse, 3, 3, Real(0.5)*Real(34.5) - Real(0.5), "a partly covered coarse cell");
    require_value(crse, 5, 5, -1, "a coarse cell with no remapped value is unchanged");

    // No finer cell covered
    crse.setVal(-1);
    fine_cover.setVal(0);
    AverageDownExchangedFields({&fine}, fine_cover, nullptr, {&crse}, crse_cover, nullptr, ratio, true);
    require(crse.min(0) == -1 && crse.max(0) == -1, "no cover leaves the coarse level unchanged");
}

// Level 0 against the mean of level 1, computed here from the plotfile
void
check_plotfile (const std::string& name)
{
    PlotFileData pf(name);
    require(pf.finestLevel() >= 1, name + " has no level 1");
    const IntVect ratio(pf.refRatio(0), pf.refRatio(0), 1);
    const MultiFab cover = pf.get(1, "cover");
    const BoxArray cba = amrex::coarsen(cover.boxArray(), ratio);
    long checked = 0;
    for (const auto& var : pf.varNames()) {
        if (var == "cover") { continue; }
        const MultiFab fine = pf.get(1, var);
        const MultiFab crse0 = pf.get(0, var);
        MultiFab crse(cba, cover.DistributionMap(), 1, 0);
        crse.ParallelCopy(crse0, 0, 0, 1);
        const Real scale = std::max(crse0.norm0(), std::numeric_limits<Real>::min());
        Real worst = 0;
        for (MFIter mfi(crse); mfi.isValid(); ++mfi) {
            auto const& c = crse.const_array(mfi);
            auto const& f = fine.const_array(mfi);
            auto const& w = cover.const_array(mfi);
            LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) {
                Real sum = 0, least = 1;
                for (int jj = j*ratio[1]; jj < (j+1)*ratio[1]; ++jj) {
                    for (int ii = i*ratio[0]; ii < (i+1)*ratio[0]; ++ii) {
                        sum += f(ii,jj,k);
                        least = std::min(least, w(ii,jj,k));
                    }
                }
                if (least < Real(1) - Real(1.e-10)) { return; }
                ++checked;
                const Real mean = sum / Real(ratio[0]*ratio[1]);
                worst = std::max(worst, std::abs(c(i,j,k) - mean) / scale);
            });
        }
        ParallelDescriptor::ReduceRealMax(worst);
        Print() << name << " " << var << ": level 0 against the mean of level 1, "
                << worst << " relative\n";
        require(worst < Real(1.e-13), name + ": " + var + " on level 0 is not the mean of level 1");
    }
    ParallelDescriptor::ReduceLongSum(checked);
    require(checked > 0, name + " has no fully covered cells on level 1");
}

// Level 0 where level 1 is partly covered, against level 0's own remap in another plotfile
void
check_edges (const std::string& name, const std::string& level0_name, Real tolerance)
{
    PlotFileData pf(name), pf0(level0_name);
    require(pf.finestLevel() >= 1, name + " has no level 1");
    const IntVect ratio(pf.refRatio(0), pf.refRatio(0), 1);
    const MultiFab cover = pf.get(1, "cover");
    const BoxArray cba = amrex::coarsen(cover.boxArray(), ratio);
    long checked = 0;
    for (const auto& var : pf.varNames()) {
        if (var == "cover") { continue; }
        const MultiFab fine = pf.get(1, var);
        MultiFab crse(cba, cover.DistributionMap(), 1, 0), own(cba, cover.DistributionMap(), 1, 0);
        const MultiFab crse0 = pf.get(0, var);
        crse.ParallelCopy(crse0, 0, 0, 1);
        own.ParallelCopy(pf0.get(0, var), 0, 0, 1);
        const Real scale = std::max(crse0.norm0(), std::numeric_limits<Real>::min());
        Real worst = 0;
        for (MFIter mfi(crse); mfi.isValid(); ++mfi) {
            auto const& c = crse.const_array(mfi);
            auto const& o = own.const_array(mfi);
            auto const& f = fine.const_array(mfi);
            auto const& w = cover.const_array(mfi);
            LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) {
                Real sum = 0, covered = 0;
                for (int jj = j*ratio[1]; jj < (j+1)*ratio[1]; ++jj) {
                    for (int ii = i*ratio[0]; ii < (i+1)*ratio[0]; ++ii) {
                        sum += w(ii,jj,k) * f(ii,jj,k);
                        covered += w(ii,jj,k);
                    }
                }
                const Real C = covered / Real(ratio[0]*ratio[1]);
                if (C < Real(0.01) || C > Real(0.99)) { return; }
                ++checked;
                const Real expected = C * (sum / covered) + (Real(1) - C) * o(i,j,k);
                worst = std::max(worst, std::abs(c(i,j,k) - expected) / scale);
            });
        }
        ParallelDescriptor::ReduceRealMax(worst);
        Print() << name << " " << var << ": level 0 where level 1 is partly covered, "
                << worst << " relative\n";
        require(worst < tolerance, name + ": " + var + " on level 0 is wrong at the patch edge");
    }
    ParallelDescriptor::ReduceLongSum(checked);
    require(checked > 0, name + " has no partly covered cells under level 1");
}

}

int
main (int argc, char* argv[])
{
    // The checks read the data on the host
    Initialize(argc, argv, false, MPI_COMM_WORLD, [] {
        ParmParse pp("amrex");
        pp.add("the_arena_is_managed", 1);
    });
    const std::string mode = (argc > 1) ? argv[1] : "";
    if (mode.empty()) {
        check_hand_cases();
    } else if (mode == "mean" && argc > 2) {
        for (int n = 2; n < argc; ++n) { check_plotfile(argv[n]); }
    } else if (mode == "edge" && argc == 5) {
        check_edges(argv[2], argv[3], Real(std::stod(argv[4])));
    } else {
        Abort("test_average_down_exchange: unknown arguments");
    }
    Print() << "test_average_down_exchange PASS\n";
    Finalize();
}
