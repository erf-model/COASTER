#include "CoasterWaveCoupler.H"
#include "StandaloneSolverRuns.H"

#include <AMReX_Gpu.H>
#include <AMReX_MFIter.H>
#include <AMReX_MPMD.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>
#include <AMReX_iMultiFab.H>

#include <mpi.h>

#include <algorithm>
#include <cctype>
#include <limits>
#include <sstream>
#include <vector>

namespace erf_remora
{
namespace
{
// Tags of the wire protocol (CoasterWaveCoupler.H), as {COASTER first, COASTER second}
struct TagPair { int first; int second; };
constexpr TagPair tag_npts{11, 10};
constexpr TagPair tag_speed{13, 12};
constexpr TagPair tag_dir{15, 14};
constexpr TagPair tag_nx{1, 0};
constexpr TagPair tag_ny{7, 6};
constexpr TagPair tag_hs{3, 2};
constexpr TagPair tag_lw{5, 4};

// How many mismatched cells of each kind the report lists
constexpr int max_cells_reported = 10;
} // namespace

WaveMaskCheck
ParseWaveMaskCheck (const std::string& value)
{
    std::string v = value;
    std::transform(v.begin(), v.end(), v.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (v == "abort") { return WaveMaskCheck::Abort; }
    if (v == "warn")  { return WaveMaskCheck::Warn; }
    if (v == "off")   { return WaveMaskCheck::Off; }
    amrex::Abort("Unknown driver.wave_mask_check = " + value + ". Valid values: abort, warn, off.");
    return WaveMaskCheck::Abort;
}

CoasterWaveCoupler::CoasterWaveCoupler (void* erf_handle, WaveMaskCheck mask_check, int verbose)
    : m_erf(erf_handle), m_mask_check(mask_check), m_verbose(verbose)
{
    using namespace amrex;

    // ERF's level-0 2D layout covers the domain, so its minimal box is the domain
    MultiFab speed, dir;
    ERFGetWaveForcingWind(m_erf, speed, dir);
    m_domain2d = speed.boxArray().minimalBox();

    m_ba_one = BoxArray(m_domain2d);
    m_dm_one = DistributionMapping(Vector<int>{0});
    m_hs_one.define(m_ba_one, m_dm_one, 1, 0, MFInfo().SetArena(The_Pinned_Arena()));
    m_lw_one.define(m_ba_one, m_dm_one, 1, 0, MFInfo().SetArena(The_Pinned_Arena()));
    m_hs_one.setVal(0.);
    m_lw_one.setVal(0.);

    // The ranks of this program are a contiguous block of MPI_COMM_WORLD; the root of
    //    the other program is world rank 0 when this one is second, and the first rank
    //    past this program's block when this one is first
    const int rank_offset = MPMD::MyProc() - ParallelDescriptor::MyProc();
    m_first_program = (rank_offset == 0);
    m_other_root = m_first_program ? ParallelDescriptor::NProcs() : 0;
    m_is_root = (ParallelDescriptor::MyProc() == 0);

    if (m_verbose > 0) {
        Print() << "[wave] COASTER is the " << (m_first_program ? "first" : "second")
                << " MPMD program; WW3's root is world rank " << m_other_root
                << "; wave grid " << m_domain2d << "\n";
    }
}

void
CoasterWaveCoupler::Exchange ()
{
    SendWind();
    ReceiveWaves();
    CheckLandMask();
    ++m_num_exchanges;
}

void
CoasterWaveCoupler::SendWind ()
{
    using namespace amrex;

    MultiFab speed, dir;
    ERFGetWaveForcingWind(m_erf, speed, dir);

    MultiFab speed_one(m_ba_one, m_dm_one, 1, 0, MFInfo().SetArena(The_Pinned_Arena()));
    MultiFab dir_one  (m_ba_one, m_dm_one, 1, 0, MFInfo().SetArena(The_Pinned_Arena()));
    speed_one.ParallelCopy(speed);
    dir_one.ParallelCopy(dir);
    // The copies run on the device; the host reads them below
    Gpu::streamSynchronize();

    for (MFIter mfi(speed_one); mfi.isValid(); ++mfi) {
        const auto n = static_cast<int>(mfi.validbox().numPts());
        // The wire carries doubles whatever amrex::Real is
        std::vector<double> speed_send(speed_one[mfi].dataPtr(), speed_one[mfi].dataPtr() + n);
        std::vector<double> dir_send  (dir_one[mfi].dataPtr(),   dir_one[mfi].dataPtr()   + n);

        const bool f = m_first_program;
        int npts = n;
        MPI_Send(&npts, 1, MPI_INT, m_other_root,
                 f ? tag_npts.first : tag_npts.second, MPI_COMM_WORLD);
        MPI_Send(speed_send.data(), n, MPI_DOUBLE, m_other_root,
                 f ? tag_speed.first : tag_speed.second, MPI_COMM_WORLD);
        MPI_Send(dir_send.data(), n, MPI_DOUBLE, m_other_root,
                 f ? tag_dir.first : tag_dir.second, MPI_COMM_WORLD);
    }

    if (m_verbose > 1) {
        Print() << "[wave] exchange " << m_num_exchanges << ": sent wind speed in ["
                << speed.min(0) << ", " << speed.max(0) << "] m/s\n";
    }
}

void
CoasterWaveCoupler::ReceiveWaves ()
{
    using namespace amrex;

    const bool f = m_first_program;

    int dims[2] = {-1, -1};
    if (m_is_root) {
        MPI_Recv(&dims[0], 1, MPI_INT, m_other_root,
                 f ? tag_nx.first : tag_nx.second, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        MPI_Recv(&dims[1], 1, MPI_INT, m_other_root,
                 f ? tag_ny.first : tag_ny.second, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    }
    ParallelDescriptor::Bcast(dims, 2, 0);

    // WW3's grid is either ERF's level-0 grid cell for cell, or that grid with a ring of
    //    one cell around it: a regional WW3 grid keeps its outermost points for the
    //    boundary, so its sea points are the interior. The ring is dropped.
    const int nx_erf = m_domain2d.length(0);
    const int ny_erf = m_domain2d.length(1);
    int ring = -1;
    if (dims[0] == nx_erf && dims[1] == ny_erf) {
        ring = 0;
    } else if (dims[0] == nx_erf + 2 && dims[1] == ny_erf + 2) {
        ring = 1;
    }
    if (ring < 0) {
        Abort("WW3 sends a " + std::to_string(dims[0]) + " x " + std::to_string(dims[1]) +
              " wave grid, but ERF's level 0 is " + std::to_string(nx_erf) +
              " x " + std::to_string(ny_erf) +
              ": the two grids must be the same, cell for cell, or WW3's must be ERF's with a ring of one cell");
    }
    if (m_verbose > 0 && m_num_exchanges == 0) {
        Print() << "[wave] WW3's grid is " << dims[0] << " x " << dims[1]
                << (ring == 1 ? ": ERF's level 0 with a ring of one cell, which is dropped\n"
                              : ": ERF's level 0 cell for cell\n");
    }

    for (MFIter mfi(m_hs_one); mfi.isValid(); ++mfi) {
        const auto n = static_cast<int>(dims[0]) * static_cast<int>(dims[1]);
        std::vector<double> hs_recv(n), lw_recv(n);
        MPI_Recv(hs_recv.data(), n, MPI_DOUBLE, m_other_root,
                 f ? tag_hs.first : tag_hs.second, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        MPI_Recv(lw_recv.data(), n, MPI_DOUBLE, m_other_root,
                 f ? tag_lw.first : tag_lw.second, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        // Cell (i,j) of ERF's domain is point (i+ring, j+ring) of WW3's grid, x fastest
        const auto hs = m_hs_one[mfi].array();
        const auto lw = m_lw_one[mfi].array();
        const auto lo = amrex::lbound(m_domain2d);
        amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k)
        {
            const int p = (i - lo.x + ring) + (j - lo.y + ring) * dims[0];
            hs(i,j,k) = static_cast<Real>(hs_recv[p]);
            lw(i,j,k) = static_cast<Real>(lw_recv[p]);
        });
    }

    ERFSetWaveFields(m_erf, m_hs_one, m_lw_one);

    if (m_verbose > 1) {
        Print() << "[wave] exchange " << m_num_exchanges << ": received Hs in ["
                << m_hs_one.min(0) << ", " << m_hs_one.max(0) << "] m\n";
    }
}

void
CoasterWaveCoupler::CheckLandMask () const
{
    using namespace amrex;

    if (m_mask_check == WaveMaskCheck::Off) { return; }

    const iMultiFab* is_land = nullptr;
    ERFGetLandMask(m_erf, &is_land);
    if (is_land == nullptr) {
        Abort("driver.wave_mask_check: ERF has no land mask to compare WW3's land points with; "
              "set driver.wave_mask_check = off to run without the check");
    }

    // ERF's mask does not change during the run, but the check is cheap next to a step:
    //    gather it each time rather than keep a copy that a regrid could make stale
    iMultiFab land_one(m_ba_one, m_dm_one, 1, 0, MFInfo().SetArena(The_Pinned_Arena()));
    land_one.ParallelCopy(*is_land);
    Gpu::streamSynchronize();

    // Rank 0 holds both on the host: the counts and the report are made there
    long erf_land_ww3_water = 0;
    long erf_water_ww3_land = 0;
    std::ostringstream cells;
    for (MFIter mfi(land_one); mfi.isValid(); ++mfi) {
        const auto land = land_one[mfi].const_array();
        const auto hs   = m_hs_one[mfi].const_array();
        int listed_a = 0, listed_b = 0;
        amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k)
        {
            const bool erf_land = (land(i,j,k) == 1);
            const bool ww3_land = (hs(i,j,k) < 0);
            if (erf_land && !ww3_land) {
                if (listed_a++ < max_cells_reported) {
                    cells << "  (" << i << "," << j << ") land in ERF, water in WW3 (Hs = "
                          << hs(i,j,k) << ")\n";
                }
                ++erf_land_ww3_water;
            } else if (!erf_land && ww3_land) {
                if (listed_b++ < max_cells_reported) {
                    cells << "  (" << i << "," << j << ") water in ERF, land in WW3 (Hs = "
                          << hs(i,j,k) << ")\n";
                }
                ++erf_water_ww3_land;
            }
        });
    }

    if (m_is_root && (erf_land_ww3_water > 0 || erf_water_ww3_land > 0)) {
        std::ostringstream msg;
        msg << "The land masks of ERF and WW3 disagree at exchange " << m_num_exchanges << ": "
            << erf_land_ww3_water << " cells are land in ERF and water in WW3 (Hs >= 0), "
            << erf_water_ww3_land << " cells are water in ERF and land in WW3 (Hs < 0).\n"
            << "The first of each:\n" << cells.str();
        if (m_mask_check == WaveMaskCheck::Abort) {
            msg << "Set driver.wave_mask_check = warn to run on regardless.";
            Abort(msg.str());
        } else {
            AllPrint() << "WARNING: " << msg.str();
        }
    }
}
} // namespace erf_remora
