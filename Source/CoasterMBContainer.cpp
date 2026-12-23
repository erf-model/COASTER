#include "CoasterMBContainer.H"
#include "AverageDownExchange.H"
#include "StandaloneSolverRuns.H"

#include <AMReX.H>
#include <AMReX_BLProfiler.H>
#include <AMReX_Math.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_NonLocalBC.H>
#include <AMReX_ParmParse.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_Reduce.H>
#include <AMReX_String.H>

#ifdef ERF_USE_NETCDF
#include <netcdf.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <type_traits>

namespace coaster
{
namespace {

struct MaskedMinMaxResult
{
    amrex::Real min_value = 0.0;
    amrex::Real max_value = 0.0;
    amrex::Long included_cells = 0;
    amrex::Long nonfinite_cells = 0;

    // With no finite included cell the extrema are still the reduction
    // sentinels, and must not be reported as values.
    [[nodiscard]] bool has_finite () const { return included_cells > nonfinite_cells; }
};

// Returns extrema over water cells when a mask is supplied, or over every cell
// when it is not. The included-cell count makes an all-masked result explicit,
// so the reduction sentinels are never reported as physical values.
//
// Non-finite values are counted rather than folded into the extrema. Min/max
// cannot be trusted to carry a NaN: amrex::min(d, r) is (r < d) ? r : d, so a
// NaN survives only if it is visited first, which depends on rank count, box
// layout and GPU block layout. Keeping them out of the comparisons also keeps
// amrex.fpe_trap_invalid from firing here instead of the caller's own check.
// The extrema cover the finite included cells only; see has_finite().
// Collective; every caller must invoke this on every rank.
MaskedMinMaxResult
MaskedMinMax (const amrex::MultiFab& mf,
              const amrex::MultiFab* mask,
              bool mask_is_land)
{
    using namespace amrex;

    constexpr Real min_sentinel = std::numeric_limits<Real>::max();
    constexpr Real max_sentinel = -std::numeric_limits<Real>::max();

    ReduceOps<ReduceOpMin, ReduceOpMax, ReduceOpSum, ReduceOpSum> reduce_ops;
    ReduceData<Real, Real, Long, Long> reduce_data(reduce_ops);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    const bool use_mask = (mask != nullptr);
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        const auto field_arr = mf.const_array(mfi);
        const auto mask_arr = use_mask ? mask->const_array(mfi) : Array4<const Real>{};

        reduce_ops.eval(bx, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
            {
                const bool is_water = !use_mask ||
                    (mask_is_land ? mask_arr(i,j,k) == Real(0.0)
                                  : mask_arr(i,j,k) > Real(0.5));
                const Real value = field_arr(i,j,k);
                const bool is_finite = amrex::isfinite(value);
                const bool use_value = is_water && is_finite;
                return {use_value ? value : min_sentinel,
                        use_value ? value : max_sentinel,
                        is_water ? Long(1) : Long(0),
                        (is_water && !is_finite) ? Long(1) : Long(0)};
            });
    }

    const auto reduced = reduce_data.value(reduce_ops);
    MaskedMinMaxResult result;
    result.min_value = amrex::get<0>(reduced);
    result.max_value = amrex::get<1>(reduced);
    result.included_cells = amrex::get<2>(reduced);
    result.nonfinite_cells = amrex::get<3>(reduced);

    ParallelDescriptor::ReduceRealMin(result.min_value);
    ParallelDescriptor::ReduceRealMax(result.max_value);
    ParallelDescriptor::ReduceLongSum(result.included_cells);
    ParallelDescriptor::ReduceLongSum(result.nonfinite_cells);
    return result;
}

// True if any valid cell of any component holds a NaN or an infinity. Tests
// every value rather than inferring it from min/max, which can drop a NaN (see
// MaskedMinMax). Unmasked, so land cells count too. Collective.
bool
ContainsNonFinite (const amrex::MultiFab& mf)
{
    // One pass and one MPI reduction, where contains_nan || contains_inf
    // would take two of each.
    const auto ma = mf.const_arrays();
    bool r = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpLogicalOr>{},
                              amrex::TypeList<bool>{}, mf, amrex::IntVect(0), mf.nComp(),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
            -> amrex::GpuTuple<bool>
        {
            return !amrex::isfinite(ma[box_no](i,j,k,n));
        });
    amrex::ParallelDescriptor::ReduceBoolOr(r);
    return r;
}

// Overwrite component 0 of one cell with a quiet NaN, for exercising the
// non-finite guards. The cell is the center of the lane's index space at its
// lowest k. A single cell is the case the old min/max guards could miss.
//
// Aborts if the cell lies in no valid box, or, when a wet mask is given (laid
// out like mf; mskr convention, wet > 0.5), if it is not wet: either
// way the guard under test would have nothing to find, and the run would fail
// or pass for the wrong reason. Collective.
void
PoisonOneCellWithNaN (amrex::MultiFab& mf, const amrex::MultiFab* wet_mask)
{
    const amrex::Box domain = mf.boxArray().minimalBox();
    amrex::IntVect iv = (domain.smallEnd() + domain.bigEnd()) / 2;
    iv[2] = domain.smallEnd(2);
    const amrex::Box target(iv, iv, mf.ixType());
    const amrex::Real nan = std::numeric_limits<amrex::Real>::quiet_NaN();

    amrex::ReduceOps<amrex::ReduceOpSum, amrex::ReduceOpSum> reduce_ops;
    amrex::ReduceData<amrex::Long, amrex::Long> reduce_data(reduce_ops);
    using ReduceTuple = typename decltype(reduce_data)::Type;
    const bool use_mask = (wet_mask != nullptr);
    for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.validbox() & target;
        if (!bx.ok()) { continue; }
        const auto arr = mf.array(mfi);
        const auto mask_arr = use_mask ? wet_mask->const_array(mfi)
                                       : amrex::Array4<const amrex::Real>{};
        reduce_ops.eval(bx, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
            {
                return {amrex::Long(1),
                        (!use_mask || mask_arr(i,j,k) > amrex::Real(0.5)) ? amrex::Long(1)
                                                                          : amrex::Long(0)};
            });
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            arr(i,j,k,0) = nan;
        });
    }
    const auto reduced = reduce_data.value(reduce_ops);
    amrex::Long counts[2] = {amrex::get<0>(reduced), amrex::get<1>(reduced)};
    amrex::ParallelDescriptor::ReduceLongSum(counts, 2);

    std::ostringstream where;
    where << iv;
    if (counts[0] == 0) {
        amrex::Abort("driver.debug_inject_nan_lane: cell " + where.str() +
                     " is in no valid box of the lane; nothing was poisoned.");
    }
    if (counts[1] == 0) {
        amrex::Abort("driver.debug_inject_nan_lane: cell " + where.str() +
                     " is land; the wet-cell validation cannot see it.");
    }
    amrex::Print() << "driver.debug_inject_nan_lane: NaN written at " << where.str() << "\n";
}

// Gather a remap array onto a single box on the IO rank and write its data raw
// (<dir>/<name>.bin) with a text description (<dir>/<name>.txt), so two runs'
// arrays compare exactly with cmp. The bytes do not depend on rank count or
// DistributionMapping. Across different BoxArrays a cell's stencil can list the
// same overlaps in a different order, since each box builds its own. Collective.
template <class FAB>
void
DumpFabArrayRaw (const amrex::FabArray<FAB>& src, const std::string& dir, const std::string& name)
{
    using namespace amrex;
    using value_type = typename FAB::value_type;

    const int io_rank = ParallelDescriptor::IOProcessorNumber();
    const Box domain = src.boxArray().minimalBox();
    const int ncomp = src.nComp();

    // A face-staggered array's boxes overlap on the faces between them, and each
    // box builds its own stencil there. ParallelCopy would keep whichever copy
    // lands last. Give each such face to its lower box (the rule the coverage
    // counts in NormalizeWeightsAndCheckConservation use), zero it in the other,
    // and add: every point then comes from exactly one box, whatever the order.
    FabArray<FAB> owned(src.boxArray(), src.DistributionMap(), ncomp, 0, MFInfo().SetArena(The_Pinned_Arena()));
    amrex::Copy(owned, src, 0, 0, ncomp, 0);
    const IntVect stagger = src.ixType().toIntVect();
    Gpu::streamSynchronize();   // the Copy above may still be running; setVal below is on the host
    for (MFIter mfi(owned); mfi.isValid(); ++mfi) {
        const Box& vbx = mfi.validbox();
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            if (stagger[dir] == 1 && vbx.bigEnd(dir) < domain.bigEnd(dir)) {
                Box hi_face = vbx;
                hi_face.setSmall(dir, vbx.bigEnd(dir));
                owned[mfi].template setVal<RunOn::Host>(value_type(0), hi_face, 0, ncomp);
            }
        }
    }

    // Pinned so the IO rank can read the gathered data from the host on GPU builds.
    FabArray<FAB> gathered(BoxArray(domain), DistributionMapping(Vector<int>{io_rank}),
                           ncomp, 0, MFInfo().SetArena(The_Pinned_Arena()));
    gathered.setVal(value_type(0));
    gathered.ParallelAdd(owned, 0, 0, ncomp);
    Gpu::streamSynchronize();

    for (MFIter mfi(gathered); mfi.isValid(); ++mfi) {
        const FAB& fab = gathered[mfi];
        std::ofstream bin(dir + "/" + name + ".bin", std::ios::binary);
        bin.write(reinterpret_cast<const char*>(fab.dataPtr()),
                  static_cast<std::streamsize>(sizeof(value_type) * fab.box().numPts() * fab.nComp()));
        std::ofstream txt(dir + "/" + name + ".txt");
        txt << "box " << fab.box() << "\n"
            << "ncomp " << fab.nComp() << "\n"
            << "type " << (std::is_integral_v<value_type> ? "int" : "float") << sizeof(value_type) * 8 << "\n"
            << "order i fastest, then j, k, component\n";
        if (!bin || !txt) { amrex::Abort("driver.remap_dump_weights: failed to write " + dir + "/" + name); }
    }
}

// The remap weights are built in host loops over FabArray data (polygon
// clipping with dynamic overlap lists does not map onto ParallelFor), so every
// array those loops touch must be host accessible even when the default arena
// is device memory. Driver-owned setup arrays are allocated with HostArenaInfo();
// solver-owned inputs are read through HostView(); the weight, index and valid
// arrays the exchanges read are built on the pinned arena and moved to the
// default arena by MoveToDefaultArena() once the build is done. Pinned memory is
// also device accessible, so the ParallelCopy, FillBoundary and ParallelFor
// calls between the host loops work on it unchanged.
amrex::MFInfo
HostArenaInfo ()
{
    return amrex::MFInfo().SetArena(amrex::The_Pinned_Arena());
}

// Every host loop over remap arrays starts here. Aborts with a message instead
// of segfaulting when an array is in device memory, and waits for device work
// still writing the arrays: setVal, Copy, ParallelCopy and FillBoundary return
// before their kernels finish on GPU builds.
template <class... FAs>
void
RequireHostAccess (const char* where, const FAs&... fas)
{
    if (!(... && fas.arena()->isHostAccessible())) {
        amrex::Abort(std::string(where) + ": a remap array is in device memory, but this loop reads "
                     "it on the host. Allocate it with HostArenaInfo() or read it through HostView().");
    }
    amrex::Gpu::streamSynchronize();
}

// Same, for arrays that may be absent: null pointers are skipped.
template <class... FAs>
void
RequireHostAccessIfPresent (const char* where, const FAs*... fas)
{
    if (!(... && (fas == nullptr || fas->arena()->isHostAccessible()))) {
        amrex::Abort(std::string(where) + ": a remap array is in device memory, but this loop reads "
                     "it on the host. Allocate it with HostArenaInfo() or read it through HostView().");
    }
    amrex::Gpu::streamSynchronize();
}

// Host-readable view of a solver-owned array: src itself when its arena is host
// accessible (CPU builds, or amrex.the_arena_is_managed=1), otherwise a pinned
// copy in `copy`, ghost cells included, since the staging plans read REMORA's
// coordinates one cell past the valid box. Null in, null out.
template <class FA>
const FA*
HostView (const FA* src, FA& copy)
{
    if (src == nullptr || src->arena()->isHostAccessible()) { return src; }
    copy.define(src->boxArray(), src->DistributionMap(), src->nComp(), src->nGrowVect(), HostArenaInfo());
    amrex::Copy(copy, *src, 0, 0, src->nComp(), src->nGrowVect());
    amrex::Gpu::streamSynchronize();
    return &copy;
}

// Replace a remap array built on the pinned arena with a default-arena copy, so
// the per-exchange remap kernels read device (or managed) memory rather than
// host memory over the bus. On CPU builds both arenas are host memory and this
// does nothing. Null is left alone.
template <class FA>
void
MoveToDefaultArena (std::unique_ptr<FA>& fa)
{
#ifndef AMREX_USE_GPU
    amrex::ignore_unused(fa);
    return;
#endif
    if (!fa) { return; }
    auto moved = std::make_unique<FA>(fa->boxArray(), fa->DistributionMap(), fa->nComp(), fa->nGrowVect());
    amrex::Copy(*moved, *fa, 0, 0, fa->nComp(), fa->nGrowVect());
    amrex::Gpu::streamSynchronize();
    fa = std::move(moved);
}

// Which model owns an O2A destination cell, and whether ERF's land mask and
// REMORA's wet mask agree about it. Every ERF surface cell is exactly one of these.
enum class OwnerMatchStatus : int {
    Coupled = 0,        // ERF water, wet REMORA overlap >= threshold: takes the coupled SST
    WaterOutside,       // ERF water, ocean grid does not reach: keeps ERF's SST
    WaterOceanDry,      // ERF water, every overlapping REMORA cell dry: keeps ERF's SST
    WaterThin,          // ERF water, wet overlap below remap_min_coverage_frac
    LandOceanWet,       // ERF land, wet REMORA overlap >= threshold: SST dropped
    Land,               // ERF land, no or thin wet overlap: both models agree
    Degenerate,         // zero-area ERF cell in the corner mesh: skipped
    NumStatus
};

// Cell count for one OwnerMatchStatus (or one A2O verdict), one example cell and
// the i/j bounding box. The example is the smallest flat (i,j) index over the
// destination domain, so it names the same cell under any decomposition; the box
// tells a coastline sliver from a band of misalignment. reduce() is collective.
struct OwnerMatchTally
{
    amrex::Long count = 0;
    amrex::Long first = std::numeric_limits<amrex::Long>::max();
    int ilo = std::numeric_limits<int>::max();
    int jlo = std::numeric_limits<int>::max();
    int ihi = std::numeric_limits<int>::lowest();
    int jhi = std::numeric_limits<int>::lowest();

    void add (const amrex::Box& domain, int i, int j) {
        ++count;
        const amrex::Long flat =
            static_cast<amrex::Long>(j - domain.smallEnd(1)) * domain.length(0)
            + static_cast<amrex::Long>(i - domain.smallEnd(0));
        first = std::min(first, flat);
        ilo = std::min(ilo, i);  ihi = std::max(ihi, i);
        jlo = std::min(jlo, j);  jhi = std::max(jhi, j);
    }

    void reduce () {
        amrex::ParallelDescriptor::ReduceLongSum(count);
        amrex::ParallelDescriptor::ReduceLongMin(first);
        amrex::ParallelDescriptor::ReduceIntMin(ilo);
        amrex::ParallelDescriptor::ReduceIntMin(jlo);
        amrex::ParallelDescriptor::ReduceIntMax(ihi);
        amrex::ParallelDescriptor::ReduceIntMax(jhi);
    }

    // "i[a..b] j[c..d]"; only meaningful when count > 0.
    std::string extent () const {
        return "i[" + std::to_string(ilo) + ".." + std::to_string(ihi) + "] j["
             + std::to_string(jlo) + ".." + std::to_string(jhi) + "]";
    }

    amrex::IntVect example (const amrex::Box& domain) const {
        return amrex::IntVect(domain.smallEnd(0) + static_cast<int>(first % domain.length(0)),
                              domain.smallEnd(1) + static_cast<int>(first / domain.length(0)),
                              0);
    }
};

// Twice the signed shoelace area, CCW positive. Each term is taken relative to
// the first vertex: absolute lon/lat products are ~1e7 times the area of a
// small cell, so the result would carry only ~9 digits and would depend on
// compiler contraction choices (issue #34). The area is translation-invariant.
amrex::Real SignedArea2 (const amrex::Vector<Point2D>& poly) {
    amrex::Real area = 0.0;
    const int n = static_cast<int>(poly.size());
    const Point2D o = poly[0];
    for (int i = 1; i + 1 < n; ++i) {
        const amrex::Real xi = poly[i].x - o.x, yi = poly[i].y - o.y;
        const amrex::Real xj = poly[i+1].x - o.x, yj = poly[i+1].y - o.y;
        area += xi * yj - xj * yi;
    }
    return area;
}

// Compute 2D polygon area using Shoelace formula
amrex::Real PolygonArea (const amrex::Vector<Point2D>& poly) {
    if (poly.size() < 3) return 0.0;
    return 0.5 * std::abs(SignedArea2(poly));
}

// Ensure polygon vertices are ordered counter-clockwise (CCW)
void EnsureCounterClockwise (amrex::Vector<Point2D>& poly) {
    if (poly.size() < 3) return;
    if (SignedArea2(poly) < 0.0) {
        std::reverse(poly.begin(), poly.end());
    }
}

// Check if point p is on the inside (left) of directed edge A -> B
bool IsInsideEdge (const Point2D& p, const Point2D& A, const Point2D& B) {
    constexpr amrex::Real eps = 1.0e-12;
    return ((B.x - A.x) * (p.y - A.y) - (B.y - A.y) * (p.x - A.x)) >= -eps;
}

// Compute line segment intersection between p1-p2 and edge A-B
Point2D EdgeIntersection (const Point2D& p1, const Point2D& p2, const Point2D& A, const Point2D& B) {
    amrex::Real A1 = p2.y - p1.y;
    amrex::Real B1 = p1.x - p2.x;
    amrex::Real C1 = A1 * p1.x + B1 * p1.y;

    amrex::Real A2 = B.y - A.y;
    amrex::Real B2 = A.x - B.x;
    amrex::Real C2 = A2 * A.x + B2 * A.y;

    amrex::Real det = A1 * B2 - A2 * B1;
    if (std::abs(det) < 1.0e-14) {
        return p2;
    }
    return Point2D{ (B2 * C1 - B1 * C2) / det, (A1 * C2 - A2 * C1) / det };
}

// Sutherland-Hodgman convex polygon clipping algorithm
amrex::Vector<Point2D> ClipPolygon (amrex::Vector<Point2D> subjectPoly, amrex::Vector<Point2D> clipPoly) {
    if (subjectPoly.empty() || clipPoly.empty()) return {};

    EnsureCounterClockwise(subjectPoly);
    EnsureCounterClockwise(clipPoly);

    amrex::Vector<Point2D> outputPoly = subjectPoly;
    int numClipEdges = static_cast<int>(clipPoly.size());

    for (int i = 0; i < numClipEdges; ++i) {
        Point2D A = clipPoly[i];
        Point2D B = clipPoly[(i + 1) % numClipEdges];

        amrex::Vector<Point2D> inputPoly = outputPoly;
        outputPoly.clear();
        if (inputPoly.empty()) break;

        Point2D S = inputPoly.back();
        for (const auto& E : inputPoly) {
            if (IsInsideEdge(E, A, B)) {
                if (IsInsideEdge(S, A, B)) {
                    outputPoly.push_back(E);
                } else {
                    outputPoly.push_back(EdgeIntersection(S, E, A, B));
                    outputPoly.push_back(E);
                }
            } else if (IsInsideEdge(S, A, B)) {
                outputPoly.push_back(EdgeIntersection(S, E, A, B));
            }
            S = E;
        }
    }
    return outputPoly;
}

// Area of subjectPoly clipped by clipPoly. Both polygons are first shifted so
// subjectPoly's first vertex is the origin; otherwise EdgeIntersection's
// line constants are built from absolute coordinates and the clipped vertices
// lose the same ~7 digits as an absolute shoelace sum (issue #34). Neighboring
// coordinates are within a factor of two of each other, so the shift itself is
// exact (Sterbenz) away from lon/lat = 0.
amrex::Real ClippedArea (amrex::Vector<Point2D> subjectPoly, amrex::Vector<Point2D> clipPoly) {
    if (subjectPoly.empty() || clipPoly.empty()) return 0.0;
    const Point2D o = subjectPoly[0];
    for (auto& p : subjectPoly) { p.x -= o.x; p.y -= o.y; }
    for (auto& p : clipPoly)    { p.x -= o.x; p.y -= o.y; }
    return PolygonArea(ClipPolygon(std::move(subjectPoly), std::move(clipPoly)));
}

// Extract 4-corner physical quad for cell (i, j) from 2D coordinate MultiFabs
amrex::Vector<Point2D> ExtractCellQuadFromCoords (int i, int j, const amrex::Array4<const amrex::Real>& x_arr,
                                                 const amrex::Array4<const amrex::Real>& y_arr) {
    amrex::Vector<Point2D> quad = {
        { x_arr(i,   j,   0), y_arr(i,   j,   0) },
        { x_arr(i+1, j,   0), y_arr(i+1, j,   0) },
        { x_arr(i+1, j+1, 0), y_arr(i+1, j+1, 0) },
        { x_arr(i,   j+1, 0), y_arr(i,   j+1, 0) }
    };
    EnsureCounterClockwise(quad);
    return quad;
}

void
DriverPrintHeader (int driver_verbose,
                   const char* title,
                   const char* detail = nullptr)
{
    if (driver_verbose < 2 || !amrex::ParallelDescriptor::IOProcessor()) { return; }
    amrex::Print() << "========================================================\n"
                   << "[driver] " << title << "\n";
    if (detail != nullptr && detail[0] != '\0') {
        amrex::Print() << detail << "\n";
    }
    amrex::Print() << "========================================================\n";
}

void
DriverPrintLine (int driver_verbose, const std::string& line)
{
    if (driver_verbose < 2 || !amrex::ParallelDescriptor::IOProcessor()) { return; }
    amrex::Print() << "[driver] " << line << "\n";
}

void
ValidateFluxActiveViewOrAbort (const amrex::Vector<amrex::MultiFab*>& active_view,
                               const amrex::Vector<std::string>& active_names)
{
    static const amrex::Vector<std::string> expected_names {
        "tau_x", "tau_y", "SHflux", "LHflux", "SWrad", "LWrad", "rain", "evap"
    };

    if (active_view.size() != expected_names.size()) {
        amrex::Abort("Flux contract active-view size mismatch: expected 8 active lanes.");
    }
    if (active_names.size() != expected_names.size()) {
        amrex::Abort("Flux contract active-name count mismatch: expected 8 names.");
    }

    for (int idx = 0; idx < static_cast<int>(expected_names.size()); ++idx) {
        if (active_view[idx] == nullptr) {
            amrex::Abort("Flux contract active-view contains a null lane pointer.");
        }
        if (active_names[idx] != expected_names[idx]) {
            amrex::Abort("Flux contract active-name order mismatch.");
        }
        if (active_view[idx]->boxArray().ixType().toIntVect() != amrex::IntVect::TheCellVector()) {
            amrex::Abort("Flux contract lanes, tau_x/tau_y included, must be cell-centered.");
        }
    }
}

std::string
JoinLaneNames (const amrex::Vector<std::string>& names)
{
    std::string joined;
    for (int idx = 0; idx < static_cast<int>(names.size()); ++idx) {
        if (idx != 0) {
            joined += ", ";
        }
        joined += names[idx];
    }
    return joined;
}

bool
PrintCouplingLayouts ()
{
    static bool initialized = false;
    static bool enabled = false;
    if (!initialized) {
        int flag = 0;
        amrex::ParmParse("driver").query("print_coupling_layouts", flag);
        enabled = (flag != 0);
        initialized = true;
    }
    return enabled;
}

void
PrintDistributionMap (const amrex::DistributionMapping& dm)
{
    const auto& pmap = dm.ProcessorMap();
    amrex::Print() << " pmap=[";
    for (int i = 0; i < static_cast<int>(pmap.size()); ++i) {
        amrex::Print() << (i == 0 ? "" : ",") << pmap[i];
    }
    amrex::Print() << "]";
}

void
PrintBoxArrayLayout (const char* label,
                     const amrex::BoxArray& ba,
                     const amrex::DistributionMapping& dm)
{
    if (!PrintCouplingLayouts()) { return; }
    amrex::Print() << "[coupling-layout] " << label
                   << " boxes=" << ba.size()
                   << " domain=" << ba.minimalBox();
    PrintDistributionMap(dm);
    amrex::Print() << "\n" << ba << "\n";
}

void
PrintMultiFabLayout (const char* label, const amrex::MultiFab& mf)
{
    if (!PrintCouplingLayouts()) { return; }
    amrex::Print() << "[coupling-layout] " << label
                   << " ncomp=" << mf.nComp()
                   << " ngrow=" << mf.nGrowVect();
    PrintDistributionMap(mf.DistributionMap());
    for (int comp = 0; comp < mf.nComp(); ++comp) {
        amrex::Print() << " c" << comp
                       << "_min=" << mf.min(comp)
                       << " c" << comp
                       << "_max=" << mf.max(comp);
    }
    amrex::Print() << "\n";
    PrintBoxArrayLayout(label, mf.boxArray(), mf.DistributionMap());
}

amrex::IntVect
AtmosToOceanNGrow (int idx)
{
    // Flux ingestion in REMORA reads grown tiles around the valid region, so the
    // direct-flux lanes need ghost cells that match REMORA's current 2D stencil width.
    static constexpr amrex::IntVect flux_ngrow(2, 2, 0);
    if (idx >= coupling::TauX) {
        return flux_ngrow;
    }
    return amrex::IntVect(0, 0, 0);
}
}

// Staging plan for ERF-to-REMORA data routing. Each REMORA box gets the ERF
// index region its geographic footprint needs, and one cached amrex::NonLocalBC
// comm plan moves the data there. Caching matters because the per-step remap
// apply restages every ocean step; MultiBlockCommMetaData construction is
// O(n_remora_boxes * n_erf_boxes) and AMReX's own guidance is to cache it. ERF's
// MultiBlockContainer (ERF<->AMR-Wind) uses the same machinery.
//
// Defined here, ahead of the container destructor, so destroying the owning
// unique_ptr sees a complete type.
struct RemapStagingPlan
{
    // ERF regions per REMORA box, in ERF index space.
    amrex::BoxArray node_ba;   // nodal: corner coordinates
    amrex::BoxArray cell_ba;   // cell-centered: land mask and remapped fields

    // Staged copies, living on the REMORA DistributionMapping.
    std::unique_ptr<amrex::MultiFab> node_mf;
    std::unique_ptr<amrex::MultiFab> land_mf;
    // On a finer level, 1 on the staged cells that are ERF cells of that level and 0 on
    // those its boxes do not cover; null on level 0, whose boxes cover the domain
    std::unique_ptr<amrex::MultiFab> covered_mf;

    std::unique_ptr<amrex::NonLocalBC::MultiBlockCommMetaData> node_cmd;
    std::unique_ptr<amrex::NonLocalBC::MultiBlockCommMetaData> cell_cmd;

    amrex::Box erf_node_domain;
    amrex::Box erf_cell_domain;

    // Diagnostics
    long long staged_cells = 0;
    long long erf_domain_cells = 0;
    int max_box_cells = 0;
    int empty_boxes = 0;
};

// Staging plan for REMORA-to-ERF SST data routing. Each ERF box gets the
// REMORA rho index region its geographic footprint needs, and the REMORA
// psi-point lon/lat corners plus rho wet mask are cached on the ERF layout.
//
// This is deliberately separate from RemapStagingPlan so the existing A2O
// staging contract keeps its ERF-source assumptions unchanged.
struct REMORAStagingPlan
{
    // REMORA regions per ERF box, in REMORA index space.
    amrex::BoxArray node_ba;   // nodal: psi-point corner coordinates
    amrex::BoxArray cell_ba;   // cell-centered: rho wet mask and SST source

    // Staged copies, living on the ERF DistributionMapping.
    std::unique_ptr<amrex::MultiFab> node_mf;
    std::unique_ptr<amrex::MultiFab> wet_mf;
    // As RemapStagingPlan::covered_mf, for REMORA's cells
    std::unique_ptr<amrex::MultiFab> covered_mf;

    std::unique_ptr<amrex::NonLocalBC::MultiBlockCommMetaData> node_cmd;
    std::unique_ptr<amrex::NonLocalBC::MultiBlockCommMetaData> cell_cmd;

    amrex::Box remora_node_domain;
    amrex::Box remora_cell_domain;

    // Diagnostics
    long long staged_cells = 0;
    long long remora_domain_cells = 0;
    int max_box_cells = 0;
    int empty_boxes = 0;
};

CoasterMBContainer::~CoasterMBContainer ()
{
    if (m_erf != nullptr) {
        DestroyERFSolver(m_erf);
        m_erf = nullptr;
    }
    if (m_remora != nullptr) {
        DestroyREMORASolver(m_remora);
        m_remora = nullptr;
    }
}

CoasterMBContainer::CoasterMBContainer (
    const amrex::RealBox& atm_rb,
    const amrex::Vector<int>& n_cell_atm,
    const amrex::RealBox& ocn_rb,
    const amrex::Vector<int>& n_cell_ocn,
    const SolverRefinement& atm_refinement,
    const SolverRefinement& ocn_refinement,
    int coord,
    const amrex::Array<int,AMREX_SPACEDIM>& is_periodic,
    amrex::Real erf_dt,
    amrex::Real ocean_dt,
    int atm_steps_per_exchange,
    int ocean_steps_per_exchange,
    coupling::AtmosToOceanContract atm2ocn_contract,
    bool use_two_way_coupling)
    : m_atm_rb(atm_rb), m_atm_n_cell(n_cell_atm),
      m_ocn_rb(ocn_rb), m_ocn_n_cell(n_cell_ocn),
      m_atm_refinement(atm_refinement), m_ocn_refinement(ocn_refinement),
      m_coord(coord), m_is_periodic(is_periodic),
      m_erf_dt(erf_dt),
      m_ocean_dt(ocean_dt),
      m_atm_steps_per_exchange(atm_steps_per_exchange),
      m_ocean_steps_per_exchange(ocean_steps_per_exchange),
      m_atmos_to_ocean_contract(atm2ocn_contract),
      m_use_two_way_coupling(use_two_way_coupling)
{
    // Interface slab: horizontal extent of the atmosphere at z = 0. Only its extent
    // is used until AllocateCachesFromSolverLayouts replaces it with ERF's layout
    // in a two-way run, so it is not chopped.
    amrex::Box domain(amrex::IntVect(0, 0, 0),
                      amrex::IntVect(n_cell_atm[0]-1, n_cell_atm[1]-1, 0));
    m_ba.define(domain);
    m_dm.define(m_ba);
    PrintBoxArrayLayout("Driver constructor ocean->atmos slab", m_ba, m_dm);

    // Default initialization for m_ba_ocn and m_dm_ocn.
    m_ba_ocn = m_ba;
    m_dm_ocn.define(m_ba_ocn);
    PrintBoxArrayLayout("Driver constructor atmos->ocean slab", m_ba_ocn, m_dm_ocn);

    amrex::Real dz_atm = (atm_rb.hi(2) - atm_rb.lo(2)) / n_cell_atm[2];
    amrex::RealBox slab_rb({atm_rb.lo(0), atm_rb.lo(1), 0.0},
                            {atm_rb.hi(0), atm_rb.hi(1), dz_atm});
    m_geom.define(domain, &slab_rb, amrex::CoordSys::cartesian, is_periodic.data());

    amrex::Real dz_ocn = (ocn_rb.hi(2) - ocn_rb.lo(2)) / n_cell_ocn[2];
    amrex::RealBox ocn_slab_rb({ocn_rb.lo(0), ocn_rb.lo(1), 0.0},
                                {ocn_rb.hi(0), ocn_rb.hi(1), dz_ocn});
    m_geom_ocn.define(m_ba_ocn.minimalBox(), &ocn_slab_rb, amrex::CoordSys::cartesian, is_periodic.data());

    m_atmos_to_ocean_state_active_indices =
        coupling::AtmosToOceanActiveIndices(coupling::AtmosToOceanContract::StatePassing);
    m_atmos_to_ocean_state_active_names =
        coupling::AtmosToOceanNames(coupling::AtmosToOceanContract::StatePassing);
    m_atmos_to_ocean_flux_active_indices =
        coupling::AtmosToOceanActiveIndices(coupling::AtmosToOceanContract::FluxPassing);
    m_atmos_to_ocean_flux_active_names =
        coupling::AtmosToOceanNames(coupling::AtmosToOceanContract::FluxPassing);

    amrex::ParmParse pp_driver("driver");
    pp_driver.query("v", m_driver_verbose);
    pp_driver.query("couple_currents", m_couple_currents);
    if (m_couple_currents && !m_use_two_way_coupling) {
        amrex::Abort("driver.couple_currents sends the ocean's surface current to the atmosphere, "
                     "which needs driver.coupling_direction = two_way.");
    }
    pp_driver.query("plot_int_exchange", m_plot_int_exchange);
    pp_driver.query("ocean_time_offset", m_ocean_time_offset);
    pp_driver.query("plot_file_exchange_o2a", m_plot_file_exchange_o2a);
    pp_driver.query("plot_file_exchange_a2o", m_plot_file_exchange_a2o);
    pp_driver.query("scrip_weights_file", m_scrip_weights_file);
    pp_driver.query("scrip_a2o_group", m_scrip_a2o_group);
    pp_driver.query("scrip_o2a_group", m_scrip_o2a_group);
    pp_driver.query("remap_v", m_remap_verbose);
    pp_driver.query("remap_frame", m_remap_frame_request);
    pp_driver.query("remap_extend_corner_ring", m_remap_extend_corner_ring);
    pp_driver.query("remap_bin_cells", m_remap_bin_cells);
    pp_driver.query("remap_min_coverage_frac", m_remap_min_coverage_frac);
    pp_driver.query("remap_donor_fill", m_remap_donor_fill_request);
    pp_driver.query("remap_donor_max_diagonals", m_remap_donor_max_diagonals);
    pp_driver.query("remap_dump_weights", m_remap_dump_weights);
    {
        std::string exchange_resolution = "level0";
        pp_driver.query("exchange_resolution", exchange_resolution);
        if (exchange_resolution == "finest") {
            m_exchange_on_fine_levels = true;
        } else if (exchange_resolution != "level0") {
            amrex::Abort("driver.exchange_resolution must be level0 or finest, not " +
                         exchange_resolution);
        }
    }
    pp_driver.query("debug_inject_nan_lane", m_debug_inject_nan_lane);
    pp_driver.query("debug_inject_nan_after_guard", m_debug_inject_nan_after_guard);
    // contains() rather than the query() return, so "set explicitly to the
    // default" is distinguishable from "not set" when reporting it as inert.
    m_remap_donor_max_diagonals_set = pp_driver.contains("remap_donor_max_diagonals");
    pp_driver.query("time_average_atm2ocn_state", m_time_average_atm2ocn_state);
    pp_driver.query("time_average_atm2ocn_flux", m_time_average_atm2ocn_flux);

    DriverPrintHeader(
        m_driver_verbose,
        "Construct CoasterMBContainer",
        "Driver topology parsed; base slab geometry and contract metadata are being recorded.");
    DriverPrintLine(
        m_driver_verbose,
        std::string("configured_atm2ocn_mode=") +
            coupling::AtmosToOceanContractName(m_atmos_to_ocean_contract) +
            " two_way=" + (m_use_two_way_coupling ? "1" : "0"));
    DriverPrintLine(
        m_driver_verbose,
        std::string("ocean_time_offset=") + std::to_string(m_ocean_time_offset));
}

void
CoasterMBContainer::InitializeSolvers ()
{
    DriverPrintHeader(
        m_driver_verbose,
        "Initialize Solvers",
        "Phase 1: construct ERF and REMORA objects. Phase 2: inject driver atm2ocn metadata before InitData. Phase 3: call InitData on both solvers.");

    if (m_erf != nullptr) {
        DriverPrintLine(m_driver_verbose, "destroying previous ERF solver handle");
        DestroyERFSolver(m_erf);
        m_erf = nullptr;
    }
    if (m_remora != nullptr) {
        DriverPrintLine(m_driver_verbose, "destroying previous REMORA solver handle");
        DestroyREMORASolver(m_remora);
        m_remora = nullptr;
    }

    DriverPrintLine(m_driver_verbose, "constructing ERF solver from driver-owned atmosphere topology");
    m_erf = CreateERFSolver(*this);
    DriverPrintLine(m_driver_verbose, "ERF constructor complete");

    // Re-key stop_time for REMORA, after ERF has read it and before REMORA is built.
    //
    // ERF and REMORA both read the unprefixed stop_time, and the deck expresses it as
    // elapsed-from-zero. REMORA, however, runs on the absolute ocean clock once
    // driver.ocean_time_offset is applied, so an elapsed value makes
    // REMORA::EvolveOneStep return dt=0 on the first macro step.
    //
    // The placement matters. ERF captured stop_time into its own state during
    // CreateERFSolver above, so removing the key now cannot un-read it and ERF keeps
    // the dt clamp that makes its last step land on stop_time. Removing it earlier --
    // in main.cpp, before either solver exists -- silently changed ERF's dt and its
    // checkpoint metadata under offset decks.
    //
    // REMORA aborts if both stop_time and remora.stop_time are set
    // (REMORA::ReadParameters), so the unprefixed key must go, not merely be shadowed.
    if (m_ocean_frame_stop_time >= amrex::Real(0.0)) {
        // No warning about a user-supplied remora.stop_time here: main.cpp scrubs that
        // key long before this point, so querying it now would always miss. The warning
        // lives at the scrub site, which is the only place it can still be observed.
        amrex::ParmParse pp_top;
        pp_top.remove("stop_time");
        pp_top.remove("remora.stop_time");
        pp_top.add("remora.stop_time", m_ocean_frame_stop_time);
        DriverPrintLine(m_driver_verbose,
                        std::string("re-keyed REMORA stop_time to ocean frame: ") +
                            std::to_string(m_ocean_frame_stop_time));
    }

    DriverPrintLine(m_driver_verbose, "constructing REMORA solver from driver-owned ocean topology");
    m_remora = CreateREMORASolver(*this);
    DriverPrintLine(m_driver_verbose, "REMORA constructor complete");

    const bool use_state_contract =
        (m_atmos_to_ocean_contract == coupling::AtmosToOceanContract::StatePassing);
    DriverPrintLine(
        m_driver_verbose,
        std::string("injecting pre-InitData atm2ocn metadata: configured_contract=") +
            (use_state_contract ? "state" : "flux") +
            " two_way=" + (m_use_two_way_coupling ? "1" : "0"));
    ConfigureERFDriverAtmosToOceanCoupling(
        m_erf, true, m_use_two_way_coupling, use_state_contract);
    ConfigureREMORADriverAtmosToOceanCoupling(
        m_remora, true, m_use_two_way_coupling, use_state_contract);
    SetREMORAStartTime(m_remora, m_ocean_time_offset);

    DriverPrintLine(m_driver_verbose, "calling ERF InitData (enters ERF InitData_pre -> ERF InitData_post)");
    InitERFSolver(m_erf);
    DriverPrintLine(m_driver_verbose, "ERF InitData complete");

    // Between the two InitData calls on purpose, and the only window that works:
    // the ERF capability query reads fields ERF allocates above, and the REMORA
    // longwave reconfiguration this may perform has to land before REMORA
    // InitData opens NetCDF forcing handles off the same selector.
    DriverPrintLine(m_driver_verbose, "resolving atm2ocn lane ownership from ERF capability and REMORA deck");
    ResolveAtmosToOceanLaneSources();

    DriverPrintLine(m_driver_verbose, "calling REMORA InitData");
    InitREMORASolver(m_remora);
    DriverPrintLine(m_driver_verbose, "REMORA InitData complete");
}

void
CoasterMBContainer::SetLandMaskFromDomainOverlap (const amrex::iMultiFab* erf_is_land)
{
    if (erf_is_land == nullptr) {
        if (m_driver_verbose > 0) {
            DriverPrintLine(m_driver_verbose,
                "ERF land mask not available; skipping domain overlap adjustment");
        }
        return;
    }

    DriverPrintLine(m_driver_verbose, "adjusting land mask for atmosphere cells outside ocean domain");

    // Cast away const for modification (same pattern as buildings update in ERF_MakeNewArrays.cpp:882)
    auto* lmask = const_cast<amrex::iMultiFab*>(erf_is_land);

    // Get ocean domain bounds
    const amrex::Real ocn_xlo = m_ocn_rb.lo(0);
    const amrex::Real ocn_xhi = m_ocn_rb.hi(0);
    const amrex::Real ocn_ylo = m_ocn_rb.lo(1);
    const amrex::Real ocn_yhi = m_ocn_rb.hi(1);

    // By value: ProbLo()/CellSize() point into the host-side Geometry, which a
    // device lambda cannot dereference.
    const auto plo = m_geom.ProbLoArray();
    const auto dx  = m_geom.CellSizeArray();

    // Iterate over land mask and mark cells outside ocean domain as land
    for (amrex::MFIter mfi(*lmask); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.validbox();
        auto lmask_arr = lmask->array(mfi);

        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            // Only modify cells currently marked as water (lmask = 0)
            // Preserve land (lmask = 1) and buildings (lmask = 2)
            if (lmask_arr(i, j, k) != 0) {
                return;
            }

            // Compute cell center physical position
            const amrex::Real x_center = plo[0] + (static_cast<amrex::Real>(i) + 0.5) * dx[0];
            const amrex::Real y_center = plo[1] + (static_cast<amrex::Real>(j) + 0.5) * dx[1];

            // Check if cell center lies outside REMORA domain
            const bool outside_ocean = (x_center < ocn_xlo || x_center > ocn_xhi ||
                                        y_center < ocn_ylo || y_center > ocn_yhi);

            if (outside_ocean) {
                lmask_arr(i, j, k) = 1;  // Mark as land
            }
        });
    }

    DriverPrintLine(m_driver_verbose, "land mask adjustment complete");
}

void
CoasterMBContainer::PrefillAtmosToOceanFallbacks ()
{
    // Only the flux lanes need seeding, and only with zero.
    //
    // The state lanes used to be prefilled with REMORA's own constants read back
    // out of ParmParse. That was redundant - a lane the driver does not own is
    // withheld and never read, so REMORA keeps its value directly - and fragile,
    // since it depended on REMORA's queryAdd having already written its defaults
    // into the table. Resolving lane ownership up front removes the need for the
    // driver to guess at REMORA's defaults at all.
    for (int global_idx = 0; global_idx < static_cast<int>(m_atmos_to_ocean.size()); ++global_idx) {
        auto* mf = m_atmos_to_ocean[global_idx];
        if (mf == nullptr) {
            continue;
        }

        switch (global_idx) {
        case coupling::TauX:
            mf->setVal(0.0);       // surface stress [Pa]: reset each macro-step
            break;
        case coupling::TauY:
            mf->setVal(0.0);       // surface stress [Pa]: reset each macro-step
            break;
        case coupling::SHflux:
            mf->setVal(0.0);       // sensible heat flux [W m-2]
            break;
        case coupling::LHflux:
            mf->setVal(0.0);       // latent heat flux [W m-2]
            break;
        case coupling::Evap:
            mf->setVal(0.0);       // evaporation rate [kg m-2 s-1]
            break;
        default:
            break;
        }
    }
}

void
CoasterMBContainer::SetOceanFrameStopTime (amrex::Real ocean_frame_stop_time)
{
    m_ocean_frame_stop_time = ocean_frame_stop_time;
}

void
CoasterMBContainer::SetAtmosphereTick (long long atm_tick)
{
    if (atm_tick < 0) {
        amrex::Abort("Cannot restore a negative atmosphere tick in the coupled driver.");
    }
    m_atm_tick = atm_tick;
}

void
CoasterMBContainer::InitializeBlocks ()
{
    DriverPrintHeader(
        m_driver_verbose,
        "Initialize Coupling Caches",
        "Phase 4: query finalized post-InitData solver layouts. Phase 5: allocate driver-owned caches from solver layouts. Phase 6: seed bootstrap state and build remap weights and select active atm2ocn view.");
    // Enforce the lifecycle invariant rather than assuming it. Every path below
    // dereferences both solver handles, and the synthetic fallback that used to
    // cover the null case has been removed as unreachable. Assert so a caller who
    // skips InitializeSolvers() gets a clear abort instead of silent bad state.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        m_erf != nullptr && m_remora != nullptr,
        "InitializeBlocks requires InitializeSolvers to have constructed both solvers");
    m_atm_tick = 0;
    DriverPrintLine(m_driver_verbose, "resetting driver atmosphere tick to 0");
    AllocateCaches();

    if (m_atm_extends_beyond_ocn) {
        const amrex::iMultiFab* erf_is_land = nullptr;
        ERFGetLandMask(m_erf, &erf_is_land);
        SetLandMaskFromDomainOverlap(erf_is_land);
    }

    BuildRemapWeights();
    DriverPrintLine(m_driver_verbose, "selecting configured active atm2ocn cache view");
    SelectAtmosToOceanActiveView();
    if (m_use_two_way_coupling && !m_ocean_to_atmos.empty()) {
        DriverPrintLine(m_driver_verbose, "packing REMORA surface state into ocean->atmos bootstrap cache");
        PackOceanToAtmos(m_ocean_to_atmos, amrex::Real(0.0));
        AbortOnNonFinite("PackSurfaceState (bootstrap)",
                         m_ocean_to_atmos, m_ocean_to_atmos_names);
        FillOceanToAtmosGhosts();
    }
    CheckDebugInjectNaNLane();

    if (m_atmos_to_ocean_contract == coupling::AtmosToOceanContract::FluxPassing) {
        DriverPrintLine(m_driver_verbose, "validating flux active view shape and centering");
        ValidateFluxActiveViewOrAbort(m_atmos_to_ocean_flux_active, m_atmos_to_ocean_flux_active_names);
    }

    amrex::Print() << "Atmos->ocean contract mode: "
                       << coupling::AtmosToOceanContractName(m_atmos_to_ocean_contract)
                       << " (" << coupling::NumAtmosToOceanActiveLayers(m_atmos_to_ocean_contract)
                       << " active layers)\n";
    amrex::Print() << "Atmos->ocean active lanes: "
                   << JoinLaneNames(m_atmos_to_ocean_active_names) << "\n";

    // Every active lane in the flux contract is flux-character (tau_x, tau_y, SHflux,
    // LHflux, SWrad, LWrad, rain, evap), so driver.time_average_atm2ocn_state selects
    // no lane at all there. It cannot average anything, yet it is enough to make the
    // report below say ENABLED and to suppress the instantaneous-forcing warning.
    // Reject the combination rather than announce averaging that does not happen.
    if (m_atmos_to_ocean_contract == coupling::AtmosToOceanContract::FluxPassing &&
        m_time_average_atm2ocn_state) {
        amrex::Abort("driver.time_average_atm2ocn_state=1 has no effect when "
                     "driver.atm2ocn_mode=flux: every lane in the flux contract is "
                     "flux-character. Set driver.time_average_atm2ocn_flux=1 to average "
                     "the flux lanes, or drop the state flag.");
    }

    amrex::Print() << "[driver] Atmos->ocean time averaging for state-character lanes is "
                   << (m_time_average_atm2ocn_state ? "ENABLED" : "disabled")
                   << " (driver.time_average_atm2ocn_state).\n"
                   << "[driver] Atmos->ocean time averaging for flux-character lanes is "
                   << (m_time_average_atm2ocn_flux ? "ENABLED" : "disabled")
                   << " (driver.time_average_atm2ocn_flux).\n";
    // Key the warning on whether any lane in the ACTIVE VIEW is actually averaged, not
    // on the flags. A flag set for a lane character absent from the view averages
    // nothing, and inspecting the flags alone let exactly that case suppress this
    // warning while reporting ENABLED.
    if (m_atm_steps_per_exchange > 1 && !AtmosToOceanAveragingActive()) {
        amrex::Print()
            << "[driver] WARNING: atmosphere->ocean forcing uses the instantaneous "
               "interval-end sample. Enable driver.time_average_atm2ocn_state=1 and/or "
               "driver.time_average_atm2ocn_flux=1 to force REMORA with the atmosphere "
               "mean over each ocean interval.\n";
    }
    PrintAtmosToOceanLaneProvenance();

    // TODO(initial-step-testing): implement a soft-start / ramp-in protocol for coupled forcing.
    // COAWST-style coupled systems can exhibit an initialization shock at t=0 when
    // atmosphere/ocean timescales are strongly separated. We should gradually ramp
    // exchanged tendencies across the first few ocean macro-steps.
}

void
CoasterMBContainer::AllocateCaches ()
{
    // Only reachable from InitializeBlocks(), which asserts both solvers exist.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        m_erf != nullptr && m_remora != nullptr,
        "AllocateCaches requires InitializeSolvers to have constructed both solvers");
    DriverPrintLine(m_driver_verbose, "allocating caches from solver-reported post-InitData layouts");
    AllocateCachesFromSolverLayouts();
}

void
CoasterMBContainer::AllocateCachesFromSolverLayouts ()
{
    // Every atmos->ocean lane, TauX/TauY included, lives on the REMORA rho
    // layout: vectors cross as eastward/northward components at rho points and
    // REMORA moves the stresses to its u/v faces itself.
    DriverPrintLine(m_driver_verbose, "querying REMORA rho atm2ocn interface layout");
    amrex::BoxArray remora_rho_ba;
    amrex::DistributionMapping remora_rho_dm;

    REMORAGetAtmosToOceanRhoLayout(m_remora, remora_rho_ba, remora_rho_dm);

    if (m_use_two_way_coupling) {
        DriverPrintLine(m_driver_verbose, "querying ERF ocean-surface layout for ocean->atmos cache allocation");
        ERFGetOceanToAtmosSurfaceLayout(m_erf, m_ba, m_dm);
    }

    m_ba_ocn = remora_rho_ba;
    m_dm_ocn = remora_rho_dm;

    const amrex::Real dz_atm = (m_atm_rb.hi(2) - m_atm_rb.lo(2)) / m_atm_n_cell[2];
    const amrex::RealBox atm_slab_rb({m_atm_rb.lo(0), m_atm_rb.lo(1), 0.0},
                                     {m_atm_rb.hi(0), m_atm_rb.hi(1), dz_atm});
    m_geom.define(m_ba.minimalBox(), &atm_slab_rb, amrex::CoordSys::cartesian, m_is_periodic.data());

    const amrex::Real dz_ocn = (m_ocn_rb.hi(2) - m_ocn_rb.lo(2)) / m_ocn_n_cell[2];
    const amrex::RealBox ocn_slab_rb({m_ocn_rb.lo(0), m_ocn_rb.lo(1), 0.0},
                                     {m_ocn_rb.hi(0), m_ocn_rb.hi(1), dz_ocn});
    m_geom_ocn.define(m_ba_ocn.minimalBox(), &ocn_slab_rb, amrex::CoordSys::cartesian, m_is_periodic.data());

    // Compute domain extent comparison once for reuse
    constexpr amrex::Real eps = 1.0e-6;
    m_atm_extends_beyond_ocn = (m_atm_rb.lo(0) < m_ocn_rb.lo(0) - eps) ||
                               (m_atm_rb.hi(0) > m_ocn_rb.hi(0) + eps) ||
                               (m_atm_rb.lo(1) < m_ocn_rb.lo(1) - eps) ||
                               (m_atm_rb.hi(1) > m_ocn_rb.hi(1) + eps);

    DriverPrintLine(m_driver_verbose, "validating solver-reported coupling layouts against driver assumptions");
    ValidateCouplingLayoutsFromSolvers();

    m_atmos_to_ocean_storage.resize(coupling::NumAtmosToOceanLayers);
    for (int idx = 0; idx < static_cast<int>(m_atmos_to_ocean_storage.size()); ++idx) {
        auto& mf_ptr = m_atmos_to_ocean_storage[idx];
        mf_ptr = std::make_unique<amrex::MultiFab>(remora_rho_ba, remora_rho_dm, 1, AtmosToOceanNGrow(idx));
        mf_ptr->setVal(0.0);
        const std::string label = "Driver AllocateCachesFromSolverLayouts atmos->ocean[" + std::to_string(idx) + "]";
        PrintMultiFabLayout(label.c_str(), *mf_ptr);
    }
    m_atmos_to_ocean = amrex::GetVecOfPtrs(m_atmos_to_ocean_storage);

    if (m_time_average_atm2ocn_state || m_time_average_atm2ocn_flux) {
        m_atmos_to_ocean_accumulator_storage.resize(coupling::NumAtmosToOceanLayers);
        for (int idx = 0;
             idx < static_cast<int>(m_atmos_to_ocean_accumulator_storage.size()); ++idx) {
            // Rain is summed whenever any lane is averaged, not only under the flux
            // flag: the pack then runs after every ERF step, so the last sample
            // alone would be the last step's rate rather than the interval's.
            if (!TimeAverageAtmosToOceanLane(idx) && !coupling::IsAccumulationRateLane(idx)) { continue; }
            const amrex::MultiFab& lane = *m_atmos_to_ocean[idx];
            auto& accumulator = m_atmos_to_ocean_accumulator_storage[idx];
            accumulator = std::make_unique<amrex::MultiFab>(
                lane.boxArray(), lane.DistributionMap(), 1, 0);
            accumulator->setVal(0.0);
        }
    }

    // Atmosphere -> Ocean (A2O) stencils: one cell -> rho set for every lane.
    // Built on the host; BuildRemapWeights moves them to the default arena.
    m_weight_a2o_mf = std::make_unique<amrex::MultiFab>(
        remora_rho_ba, remora_rho_dm, MAX_STENCIL_SIZE, 0, HostArenaInfo());
    m_index_a2o_mf = std::make_unique<amrex::iMultiFab>(
        remora_rho_ba, remora_rho_dm, 3 * MAX_STENCIL_SIZE, 0, HostArenaInfo());
    // The donor-fill flag array is NOT allocated here. It is only ever written
    // by the coawst donor search, which runs solely in the spherical frame, and
    // neither the mode nor the frame is resolved yet: this function is reached
    // from AllocateCaches() one line before BuildRemapWeights(), which is what
    // calls ResolveRemapFrame() and ResolveDonorFillMode(). It is allocated
    // lazily in BuildAtmosToOceanWeights instead, where both are known.

    // Ocean -> Atmosphere (O2A) stencils (lives on ERF layout). Built on the host
    // like the A2O ones above.
    if (m_use_two_way_coupling) {
        m_weight_o2a_mf = std::make_unique<amrex::MultiFab>(m_ba, m_dm, MAX_STENCIL_SIZE, 0, HostArenaInfo());
        m_index_o2a_mf = std::make_unique<amrex::iMultiFab>(m_ba, m_dm, 3 * MAX_STENCIL_SIZE, 0, HostArenaInfo());
        m_valid_o2a_mf = std::make_unique<amrex::iMultiFab>(m_ba, m_dm, 1, 0, HostArenaInfo());
        m_valid_o2a_mf->setVal(0);
    }

    m_atmos_to_ocean_state_active.resize(m_atmos_to_ocean_state_active_indices.size());
    for (int local_idx = 0; local_idx < static_cast<int>(m_atmos_to_ocean_state_active_indices.size()); ++local_idx) {
        const int global_idx = m_atmos_to_ocean_state_active_indices[local_idx];
        m_atmos_to_ocean_state_active[local_idx] = m_atmos_to_ocean[global_idx];
    }
    m_atmos_to_ocean_flux_active.resize(m_atmos_to_ocean_flux_active_indices.size());
    for (int local_idx = 0; local_idx < static_cast<int>(m_atmos_to_ocean_flux_active_indices.size()); ++local_idx) {
        const int global_idx = m_atmos_to_ocean_flux_active_indices[local_idx];
        m_atmos_to_ocean_flux_active[local_idx] = m_atmos_to_ocean[global_idx];
    }

    if (m_use_two_way_coupling) {
        // The current lanes only when they are coupled, so a run without them
        // carries, checks and plots the SST alone
        const int n_o2a = m_couple_currents ? int(coupling::NumOceanToAtmosStates)
                                            : int(coupling::SST) + 1;
        m_ocean_to_atmos_names.assign(coupling::OceanToAtmosNames().begin(),
                                      coupling::OceanToAtmosNames().begin() + n_o2a);
        m_ocean_to_atmos_storage.resize(n_o2a);
        const amrex::IntVect ocean_to_atmos_ng(1, 1, 0);
        for (int idx = 0; idx < static_cast<int>(m_ocean_to_atmos_storage.size()); ++idx) {
            auto& mf_ptr = m_ocean_to_atmos_storage[idx];
            mf_ptr = std::make_unique<amrex::MultiFab>(m_ba, m_dm, 1, ocean_to_atmos_ng);
            mf_ptr->setVal(0.0);
            const std::string label = "Driver AllocateCachesFromSolverLayouts ocean->atmos[" + std::to_string(idx) + "]";
            PrintMultiFabLayout(label.c_str(), *mf_ptr);
        }
    } else {
        m_ocean_to_atmos_storage.clear();
    }
    m_ocean_to_atmos = amrex::GetVecOfPtrs(m_ocean_to_atmos_storage);

    AllocateFineExchangeLevels();
}

void
CoasterMBContainer::AllocateFineExchangeLevels ()
{
    using namespace amrex;
    m_fine.clear();
    m_fine_finest_a2o = 0;
    if (!m_exchange_on_fine_levels) { return; }

    const int finest_atm = ERFFinestLevel(m_erf);
    const int finest_ocn = REMORAFinestLevel(m_remora);
    // The fine-level weights are built once, for the grids at startup. Solvers allowed only
    // level 0 have no grids to change.
    if (m_atm_refinement.max_level > 0 || m_ocn_refinement.max_level > 0) {
        for (const char* key : {"amr.regrid_int", "erf.regrid_int", "remora.regrid_int"}) {
            const std::string k(key);
            ParmParse pp(k.substr(0, k.find('.')));
            int regrid_int = -1;
            if (pp.query(k.substr(k.find('.') + 1).c_str(), regrid_int) && regrid_int > 0) {
                Abort("driver.exchange_resolution = finest builds the finer levels' weights once, "
                      "so the grids must not change: " + k + " = " + std::to_string(regrid_int) +
                      " regrids them.");
            }
        }
        const std::string delayed = ERFDelayedNestFile(m_erf);
        if (!delayed.empty()) {
            Abort("driver.exchange_resolution = finest builds the finer levels' weights once, "
                  "so the grids must not change: an ERF nest starts during the run, " +
                  delayed + ".");
        }
    }
    if (finest_ocn > finest_atm) {
        Print() << "[driver] ERF's finest level is " << finest_atm << ", so REMORA fills levels "
                << finest_atm + 1 << " to " << finest_ocn << " from the level below.\n";
    }
    if (finest_atm == 0) {
        Print() << "[driver] driver.exchange_resolution = finest with one ERF level: "
                   "the exchange is on level 0 only.\n";
        return;
    }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        static_cast<int>(m_atm_refinement.ref_ratio.size()) >= finest_atm &&
        static_cast<int>(m_ocn_refinement.ref_ratio.size()) >= finest_ocn,
        "driver.exchange_resolution = finest: a refinement ratio is missing for a level.");
    m_fine_finest_a2o = std::min(finest_atm, finest_ocn);

    const int n_o2a = static_cast<int>(m_ocean_to_atmos_storage.size());
    m_fine.resize(finest_atm + 1);
    Box dom_atm = m_geom.Domain();
    Box dom_ocn = m_geom_ocn.Domain();
    for (int lev = 1; lev <= finest_atm; ++lev) {
        auto& F = m_fine[lev];
        F.has_ocn = (lev <= finest_ocn);
        F.src_ocn = std::min(lev, finest_ocn);

        const IntVect& ra = m_atm_refinement.ref_ratio[lev-1];
        dom_atm.refine(IntVect(ra[0], ra[1], 1));
        F.geom_atm.define(dom_atm, &m_geom.ProbDomain(), CoordSys::cartesian, m_is_periodic.data());
        ERFGetOceanToAtmosSurfaceLayout(m_erf, F.ba_atm, F.dm_atm, lev);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dom_atm.contains(F.ba_atm.minimalBox()),
            "driver.exchange_resolution = finest: an ERF level's boxes lie outside its refined domain.");
        if (F.has_ocn) {
            const IntVect& ro = m_ocn_refinement.ref_ratio[lev-1];
            dom_ocn.refine(IntVect(ro[0], ro[1], 1));
            F.geom_ocn.define(dom_ocn, &m_geom_ocn.ProbDomain(), CoordSys::cartesian, m_is_periodic.data());
            REMORAGetAtmosToOceanRhoLayout(m_remora, F.ba_ocn, F.dm_ocn, lev);
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dom_ocn.contains(F.ba_ocn.minimalBox()),
                "driver.exchange_resolution = finest: a REMORA level's boxes lie outside its refined domain.");

            // The lanes need no ghost cells: the receiving solver fills a level's ghost cells
            // from the level below and then puts the remapped values over its valid cells.
            F.a2o_storage.resize(coupling::NumAtmosToOceanLayers);
            F.a2o_accum.resize(coupling::NumAtmosToOceanLayers);
            for (int idx = 0; idx < coupling::NumAtmosToOceanLayers; ++idx) {
                F.a2o_storage[idx] = std::make_unique<MultiFab>(F.ba_ocn, F.dm_ocn, 1, 0);
                F.a2o_storage[idx]->setVal(0.0);
                if (idx < static_cast<int>(m_atmos_to_ocean_accumulator_storage.size()) &&
                    m_atmos_to_ocean_accumulator_storage[idx] != nullptr) {
                    F.a2o_accum[idx] = std::make_unique<MultiFab>(F.ba_ocn, F.dm_ocn, 1, 0);
                    F.a2o_accum[idx]->setVal(0.0);
                }
            }
            F.weight_a2o = std::make_unique<MultiFab>(F.ba_ocn, F.dm_ocn, MAX_STENCIL_SIZE, 0, HostArenaInfo());
            F.index_a2o = std::make_unique<iMultiFab>(F.ba_ocn, F.dm_ocn, 3 * MAX_STENCIL_SIZE, 0, HostArenaInfo());
            F.cover_a2o = std::make_unique<MultiFab>(F.ba_ocn, F.dm_ocn, 1, 0, HostArenaInfo());
            F.cover_a2o->setVal(0.0);
        }
        if (m_use_two_way_coupling) {
            F.weight_o2a = std::make_unique<MultiFab>(F.ba_atm, F.dm_atm, MAX_STENCIL_SIZE, 0, HostArenaInfo());
            F.index_o2a = std::make_unique<iMultiFab>(F.ba_atm, F.dm_atm, 3 * MAX_STENCIL_SIZE, 0, HostArenaInfo());
            F.valid_o2a = std::make_unique<iMultiFab>(F.ba_atm, F.dm_atm, 1, 0, HostArenaInfo());
            F.valid_o2a->setVal(0);
            F.cover_o2a = std::make_unique<MultiFab>(F.ba_atm, F.dm_atm, 1, 0, HostArenaInfo());
            F.cover_o2a->setVal(0.0);
            F.o2a_storage.resize(n_o2a);
            for (auto& mf : F.o2a_storage) {
                mf = std::make_unique<MultiFab>(F.ba_atm, F.dm_atm, 1, 0);
                mf->setVal(0.0);
            }
            F.o2a = GetVecOfPtrs(F.o2a_storage);
        }
        Print() << "[driver] exchange on level " << lev << ": ERF " << F.ba_atm.size()
                << " boxes covering " << F.ba_atm.numPts() << " of " << dom_atm.numPts() << " cells"
                << (m_use_two_way_coupling ? ", from REMORA level " + std::to_string(F.src_ocn)
                                           : std::string{});
        if (F.has_ocn) {
            Print() << "; REMORA " << F.ba_ocn.size() << " boxes covering " << F.ba_ocn.numPts()
                    << " of " << dom_ocn.numPts() << " cells, from ERF level " << lev;
        }
        Print() << "\n";
    }
}

namespace {
// 1 where a cell has a source cell in its remap stencil, else 0
amrex::MultiFab
LevelZeroAtmosToOceanHasValue (const amrex::iMultiFab& index)
{
    using namespace amrex;
    MultiFab has_value(index.boxArray(), index.DistributionMap(), 1, 0);
    for (MFIter mfi(has_value, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const& h = has_value.array(mfi);
        auto const& idx = index.const_array(mfi);
        ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            h(i,j,k) = (idx(i,j,k,0) >= 0) ? Real(1.0) : Real(0.0);
        });
    }
    return has_value;
}
}

CoasterMBContainer::RemapLevel
CoasterMBContainer::FineRemapAtmosToOcean (int lev)
{
    auto& F = m_fine[lev];
    AMREX_ALWAYS_ASSERT(F.has_ocn);
    RemapLevel L = FineRemapInputs(lev, lev);
    L.weight_a2o = F.weight_a2o.get();
    L.index_a2o = F.index_a2o.get();
    L.cover_a2o = F.cover_a2o.get();
    return L;
}

CoasterMBContainer::RemapLevel
CoasterMBContainer::FineRemapOceanToAtmos (int lev)
{
    auto& F = m_fine[lev];
    RemapLevel L = FineRemapInputs(lev, F.src_ocn);
    L.weight_o2a = F.weight_o2a.get();
    L.index_o2a = F.index_o2a.get();
    L.valid_o2a = F.valid_o2a.get();
    L.cover_o2a = F.cover_o2a.get();
    return L;
}

// The geometry, cells and masks of ERF level lev_atm and REMORA level lev_ocn. Level 0's
// cells are the whole domain, so they are left empty.
CoasterMBContainer::RemapLevel
CoasterMBContainer::FineRemapInputs (int lev_atm, int lev_ocn)
{
    RemapLevel L;
    L.lev_atm = lev_atm;
    L.lev_ocn = lev_ocn;
    L.atm_rb = m_atm_rb;
    L.ocn_rb = m_ocn_rb;
    if (lev_atm == 0) {
        L.geom_atm = m_geom;
        L.atm_n_cell = m_atm_n_cell;
    } else {
        const auto& F = m_fine[lev_atm];
        L.geom_atm = F.geom_atm;
        L.atm_n_cell = {F.geom_atm.Domain().length(0), F.geom_atm.Domain().length(1), m_atm_n_cell[2]};
        L.atm_cells = F.ba_atm;
    }
    if (lev_ocn == 0) {
        L.geom_ocn = m_geom_ocn;
        L.ocn_n_cell = m_ocn_n_cell;
    } else {
        const auto& F = m_fine[lev_ocn];
        L.geom_ocn = F.geom_ocn;
        L.ocn_n_cell = {F.geom_ocn.Domain().length(0), F.geom_ocn.Domain().length(1), m_ocn_n_cell[2]};
        L.ocn_cells = F.ba_ocn;
    }
    REMORAGetMasks(m_remora, &L.remora_mskr, nullptr, nullptr, lev_ocn);
    ERFGetLandMask(m_erf, &L.erf_land, lev_atm);
    return L;
}

void
CoasterMBContainer::SelectFineAtmosToOceanActiveViews ()
{
    for (int lev = 1; lev <= FineAtmosToOceanFinestLevel(); ++lev) {
        auto& F = m_fine[lev];
        F.a2o_active.resize(m_atmos_to_ocean_active_indices.size());
        for (int local_idx = 0; local_idx < static_cast<int>(F.a2o_active.size()); ++local_idx) {
            F.a2o_active[local_idx] = F.a2o_storage[m_atmos_to_ocean_active_indices[local_idx]].get();
        }
    }
}

void
CoasterMBContainer::PackOceanToAtmosOnFineLevels (amrex::Real time)
{
    // Onto ERF level lev, from REMORA level src_ocn
    for (int lev = 1; lev <= FineOceanToAtmosFinestLevel(); ++lev) {
        auto& F = m_fine[lev];
        const amrex::iMultiFab* erf_is_land = nullptr;
        ERFGetLandMask(m_erf, &erf_is_land, lev);
        REMORAPackSurfaceState(m_remora, F.o2a, time, F.weight_o2a.get(), F.index_o2a.get(),
                               MAX_STENCIL_SIZE, erf_is_land, F.src_ocn);
        if (m_couple_currents) {
            REMORAPackSurfaceCurrents(m_remora, *F.o2a[coupling::Uoce], *F.o2a[coupling::Voce],
                                      F.weight_o2a.get(), F.index_o2a.get(), MAX_STENCIL_SIZE,
                                      erf_is_land, F.src_ocn);
        }
        AbortOnNonFinite("PackSurfaceState (finer level)", F.o2a, m_ocean_to_atmos_names);
    }
}

void
CoasterMBContainer::AverageDownOceanToAtmos (const amrex::Vector<amrex::MultiFab*>& state)
{
    BL_PROFILE("Driver::AverageDownOceanToAtmos");
    using namespace amrex;
    for (int lev = FineOceanToAtmosFinestLevel(); lev > 0; --lev) {
        const auto& F = m_fine[lev];
        const auto& B = m_fine[lev-1];
        // Only coarse cells that take the ocean's values are changed. Every finer water cell
        // in one takes them too: its own, or the coarse cell's where it has none.
        const iMultiFab& valid = lev > 1 ? *B.valid_o2a : *m_valid_o2a_mf;
        const MultiFab crse_valid = amrex::ToMultiFab(valid);
        MultiFab fine_water(F.ba_atm, F.dm_atm, 1, 0);
        fine_water.setVal(Real(1.0));
        const iMultiFab* erf_is_land = nullptr;
        ERFGetLandMask(m_erf, &erf_is_land, lev);
        if (erf_is_land != nullptr) {
            const MultiFab land = amrex::ToMultiFab(*erf_is_land);
            fine_water.setVal(Real(0.0));
            fine_water.ParallelCopy(land, 0, 0, 1);
            fine_water.mult(Real(-1.0), 0);
            fine_water.plus(Real(1.0), 0);
        }
        // The covered fraction is also set where the ocean's cells are dry or too thin a
        // part of the ERF cell to be used
        MultiFab fine_cover = amrex::ToMultiFab(*F.valid_o2a);
        MultiFab::Multiply(fine_cover, *F.cover_o2a, 0, 0, 1, 0);
        const IntVect& r = m_atm_refinement.ref_ratio[lev-1];
        AverageDownExchangedFields(F.o2a, fine_cover, &fine_water, lev > 1 ? B.o2a : state,
                                   lev > 1 ? *B.cover_o2a : crse_valid, &crse_valid,
                                   IntVect(r[0], r[1], 1), lev == 1);
    }
}

void
CoasterMBContainer::AverageDownAtmosToOcean (const amrex::Vector<amrex::MultiFab*>& states)
{
    BL_PROFILE("Driver::AverageDownAtmosToOcean");
    using namespace amrex;
    const int finest = FineAtmosToOceanFinestLevel();
    if (finest == 0) { return; }
    // 1 where level 0 has a remapped value. Elsewhere it holds a placeholder, such as the
    // negative humidity that REMORA replaces with its own constant, which must not be averaged.
    const MultiFab level0_has_value = LevelZeroAtmosToOceanHasValue(*m_index_a2o_mf);
    for (int lev = finest; lev > 0; --lev) {
        const auto& F = m_fine[lev];
        const auto& B = m_fine[lev-1];
        // Only wet REMORA cells are averaged, and only wet cells are changed
        const MultiFab* fine_mskr = nullptr;
        const MultiFab* crse_mskr = nullptr;
        REMORAGetMasks(m_remora, &fine_mskr, nullptr, nullptr, lev);
        REMORAGetMasks(m_remora, &crse_mskr, nullptr, nullptr, lev-1);
        const IntVect& r = m_ocn_refinement.ref_ratio[lev-1];
        AverageDownExchangedFields(F.a2o_active, *F.cover_a2o, fine_mskr,
                                   lev > 1 ? B.a2o_active : states,
                                   lev > 1 ? *B.cover_a2o : level0_has_value, crse_mskr,
                                   IntVect(r[0], r[1], 1), lev == 1);
    }
}

void
CoasterMBContainer::ApplyOceanToAtmosOnLevels (const amrex::Vector<amrex::MultiFab*>& state,
                                               amrex::Real time)
{
    const int nlev = FineOceanToAtmosFinestLevel() + 1;
    amrex::Vector<amrex::Vector<amrex::MultiFab*>> by_lev(nlev);
    amrex::Vector<const amrex::iMultiFab*> valid(nlev, nullptr);
    amrex::Vector<const amrex::MultiFab*> cover(nlev, nullptr);
    by_lev[0] = state;
    valid[0] = m_valid_o2a_mf.get();
    for (int lev = 1; lev < nlev; ++lev) {
        by_lev[lev] = m_fine[lev].o2a;
        valid[lev] = m_fine[lev].valid_o2a.get();
        cover[lev] = m_fine[lev].cover_o2a.get();
    }
    ERFApplyOceanSurfaceStateOnLevels(m_erf, by_lev, valid, cover, time);
}

void
CoasterMBContainer::PackAtmosToOceanOnFineLevels (amrex::Real time)
{
    // Onto REMORA level lev, from ERF level lev
    for (int lev = 1; lev <= FineAtmosToOceanFinestLevel(); ++lev) {
        auto& F = m_fine[lev];
        const amrex::MultiFab* mskr = nullptr;
        REMORAGetMasks(m_remora, &mskr, nullptr, nullptr, lev);
        ERFPackAtmosphericStates(m_erf, F.a2o_active, time, *F.weight_a2o, *F.index_a2o,
                                 MAX_STENCIL_SIZE, mskr, lev);
        AbortOnNonFinite("PackAtmosphericStates (finer level)", F.a2o_active,
                         m_atmos_to_ocean_active_names);
    }
}

void
CoasterMBContainer::ApplyAtmosToOceanOnLevels (const amrex::Vector<amrex::MultiFab*>& states,
                                               amrex::Real time)
{
    const int nlev = FineAtmosToOceanFinestLevel() + 1;
    amrex::Vector<amrex::Vector<amrex::MultiFab*>> by_lev(nlev);
    amrex::Vector<const amrex::MultiFab*> cover(nlev, nullptr);
    by_lev[0] = states;
    for (int lev = 1; lev < nlev; ++lev) {
        // The lanes level 0 withholds are withheld on every level
        by_lev[lev] = m_fine[lev].a2o_active;
        for (int local_idx = 0; local_idx < static_cast<int>(states.size()); ++local_idx) {
            if (states[local_idx] == nullptr) { by_lev[lev][local_idx] = nullptr; }
        }
        cover[lev] = m_fine[lev].cover_a2o.get();
    }
    if (ActiveAtmosToOceanContract() == coupling::AtmosToOceanContract::FluxPassing) {
        REMORAApplyAtmosphericFluxesOnLevels(m_remora, by_lev, cover, time);
    } else {
        REMORAApplyAtmosphericStatesOnLevels(m_remora, by_lev, cover, time);
    }
}

bool
CoasterMBContainer::TimeAverageAtmosToOceanLane (int global_idx) const
{
    const bool flux_character =
        global_idx == coupling::Rain || global_idx == coupling::SWrad ||
        global_idx == coupling::LWrad || global_idx == coupling::TauX ||
        global_idx == coupling::TauY || global_idx == coupling::SHflux ||
        global_idx == coupling::LHflux || global_idx == coupling::Evap;
    return flux_character ? m_time_average_atm2ocn_flux : m_time_average_atm2ocn_state;
}

bool
CoasterMBContainer::AtmosToOceanAveragingActive () const
{
    for (int global_idx : m_atmos_to_ocean_active_indices) {
        if (TimeAverageAtmosToOceanLane(global_idx)) {
            return true;
        }
    }
    return false;
}

void
CoasterMBContainer::ResetAtmosToOceanAccumulators ()
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        !m_atmos_to_ocean_accumulator_storage.empty(),
        "Atmos->ocean averaging requested without allocated accumulators");
    for (auto& accumulator : m_atmos_to_ocean_accumulator_storage) {
        if (accumulator) { accumulator->setVal(0.0); }
    }
    for (int lev = 1; lev <= FineAtmosToOceanFinestLevel(); ++lev) {
        for (auto& accumulator : m_fine[lev].a2o_accum) {
            if (accumulator) { accumulator->setVal(0.0); }
        }
    }
    m_a2o_accum_weight = amrex::Real(0.0);
    m_a2o_rate_accum_weight = amrex::Real(0.0);
}

void
CoasterMBContainer::AccumulateAtmosToOcean (amrex::Real weight,
                                                     amrex::Real steps_since_last_sample)
{
    // weight is the sample's trapezoid weight. An accumulation-rate lane (rain)
    // already holds the mean over the steps since the previous sample, so it is
    // weighted by that span instead: zero for the sample at the interval start,
    // which only repeats the previous interval's last rate, and one per ERF step
    // after that. Its mean is then the interval's accumulation over its length.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        weight >= amrex::Real(0.0) && steps_since_last_sample >= amrex::Real(0.0),
        "Atmos->ocean averaging sample weights must not be negative");
    for (int local_idx = 0;
         local_idx < static_cast<int>(m_atmos_to_ocean_active_indices.size()); ++local_idx) {
        const int global_idx = m_atmos_to_ocean_active_indices[local_idx];
        auto* accumulator = m_atmos_to_ocean_accumulator_storage[global_idx].get();
        if (accumulator != nullptr) {
            const amrex::Real w = coupling::IsAccumulationRateLane(global_idx)
                                      ? steps_since_last_sample : weight;
            if (w == amrex::Real(0.0)) { continue; }
            amrex::MultiFab::Saxpy(*accumulator,
                                   w, *m_atmos_to_ocean_active[local_idx],
                                   0, 0, 1, 0);
            for (int lev = 1; lev <= FineAtmosToOceanFinestLevel(); ++lev) {
                amrex::MultiFab::Saxpy(*m_fine[lev].a2o_accum[global_idx],
                                       w, *m_fine[lev].a2o_active[local_idx], 0, 0, 1, 0);
            }
        }
    }
    m_a2o_accum_weight += weight;
    m_a2o_rate_accum_weight += steps_since_last_sample;
}

void
CoasterMBContainer::DrainAtmosToOceanAccumulators ()
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        m_a2o_accum_weight > amrex::Real(0.0),
        "Atmos->ocean averaging drained an empty accumulator");
    const amrex::Real inverse_weight = amrex::Real(1.0) / m_a2o_accum_weight;
    for (int local_idx = 0;
         local_idx < static_cast<int>(m_atmos_to_ocean_active_indices.size()); ++local_idx) {
        const int global_idx = m_atmos_to_ocean_active_indices[local_idx];
        const auto* accumulator = m_atmos_to_ocean_accumulator_storage[global_idx].get();
        if (accumulator != nullptr) {
            amrex::Real inv = inverse_weight;
            if (coupling::IsAccumulationRateLane(global_idx)) {
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                    m_a2o_rate_accum_weight > amrex::Real(0.0),
                    "Atmos->ocean averaging drained a rain sum that no ERF step contributed to");
                inv = amrex::Real(1.0) / m_a2o_rate_accum_weight;
            }
            amrex::MultiFab::Copy(*m_atmos_to_ocean_active[local_idx],
                                  *accumulator,
                                  0, 0, 1, 0);
            m_atmos_to_ocean_active[local_idx]->mult(inv, 0);
            for (int lev = 1; lev <= FineAtmosToOceanFinestLevel(); ++lev) {
                amrex::MultiFab::Copy(*m_fine[lev].a2o_active[local_idx],
                                      *m_fine[lev].a2o_accum[global_idx], 0, 0, 1, 0);
                m_fine[lev].a2o_active[local_idx]->mult(inv, 0);
            }
        }
    }
    m_a2o_accum_weight = amrex::Real(0.0);
    m_a2o_rate_accum_weight = amrex::Real(0.0);
}

void
CoasterMBContainer::ValidateCouplingLayoutsFromSolvers () const
{
    // All integer-ratio assertions and layout validations have been removed
    // to support general non-conformal curvilinear grid coupling.
}

// Normalize each destination cell's stencil by its own covered fraction. Before
// normalization the weight sum is the fraction of the destination cell covered by
// source cells, which is SCRIP's grid2_frac; dividing by it is SCRIP's
// norm_opt_frcarea, the option COAWST uses (COAWST
// Lib/SCRIP_COAWST/remap_conserv.f: "norm_factor = one/grid2_frac ... we use
// this one"). Uncovered cells keep zero weights, so the coverage statistics below
// are the check that the frame and corner meshes actually overlap: an all-zero
// weight set normalizes silently and would otherwise look like a clean run with
// no forcing.
void
CoasterMBContainer::NormalizeWeightsAndCheckConservation (amrex::MultiFab& weight_mf,
                                                                   const amrex::iMultiFab& index_mf,
                                                                   const amrex::MultiFab* wet_mask,
                                                                   const amrex::iMultiFab* donor_fill,
                                                                   const char* label,
                                                                   bool finer_level)
{
    using namespace amrex;
    amrex::Real max_cover_err = 0.0;
    amrex::Real frac_min = std::numeric_limits<amrex::Real>::max();
    amrex::Real frac_max = 0.0;
    amrex::Real frac_sum = 0.0;
    amrex::Long n_cells = 0;
    amrex::Long n_uncovered = 0;
    amrex::Long n_no_stencil = 0;
    // Same counts restricted to REMORA's wet cells. Coverage over dry cells is
    // uninteresting - a land cell has nothing to force - so this is the count that
    // says whether the remap is actually usable.
    amrex::Long n_wet = 0;
    amrex::Long n_wet_uncovered = 0;
    amrex::Real wet_frac_min = std::numeric_limits<amrex::Real>::max();
    // Cells whose stencil is a donor graft rather than a real overlap. These have
    // sum_w > 0, so every count above already treats them as covered; without a
    // separate tally the verdict below would report a clean sheet for a run in
    // which some cells took a neighbor's atmospheric state instead of their own.
    // The donor search only fires for cells that are wet under this same mask, so
    // this is a wet-cell count whenever it is nonzero.
    amrex::Long n_donor_filled = 0;
    // Example cells for the two wet-cell verdicts, in the destination index
    // space.
    OwnerMatchTally donor_example;
    OwnerMatchTally wet_uncovered_example;

    // Only matters for a face-staggered destination; every remap set is
    // cell-centered today. Faces on a box seam belong to both adjacent boxes,
    // so summing validbox over boxes would count them twice. Give each face to
    // the lower box and let the last box in each direction keep its
    // domain-boundary face, which tiles the staggered index space exactly once.
    // Weights are still computed on every face including shared ones; this
    // only makes the counts truthful.
    const Box stagger_domain = weight_mf.boxArray().minimalBox();
    const IntVect stagger = weight_mf.boxArray().ixType().toIntVect();

    RequireHostAccess("NormalizeWeightsAndCheckConservation", weight_mf, index_mf);
    RequireHostAccessIfPresent("NormalizeWeightsAndCheckConservation", wet_mask, donor_fill);

    for (MFIter mfi(weight_mf); mfi.isValid(); ++mfi) {
        Box bx = mfi.validbox();
        auto w_arr = weight_mf.array(mfi);
        auto const& idx_arr = index_mf.const_array(mfi);
        const bool has_mask = (wet_mask != nullptr);
        auto const& wet_arr = has_mask ? wet_mask->const_array(mfi) : Array4<const Real>{};
        const bool has_donor_flag = (donor_fill != nullptr);
        auto const& donor_arr = has_donor_flag ? donor_fill->const_array(mfi)
                                               : Array4<const int>{};

        Box count_bx = bx;
        for (int dir = 0; dir < 2; ++dir) {
            if (stagger[dir] == 1 && bx.bigEnd(dir) < stagger_domain.bigEnd(dir)) {
                count_bx.growHi(dir, -1);
            }
        }

        for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
            for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                amrex::Real sum_w = 0.0;
                for (int m = 0; m < MAX_STENCIL_SIZE; ++m) {
                    sum_w += w_arr(i, j, 0, m);
                }

                const bool counted = count_bx.contains(IntVect(i,j,0));
                const bool is_wet = has_mask ? (wet_arr(i,j,0) > Real(0.5)) : false;
                const bool is_donor_filled = has_donor_flag && (donor_arr(i,j,0) != 0);
                if (counted) {
                    ++n_cells;
                    if (idx_arr(i, j, 0, 0) < 0) { ++n_no_stencil; }
                    if (has_mask && is_wet) { ++n_wet; }
                    if (is_donor_filled) {
                        ++n_donor_filled;
                        donor_example.add(stagger_domain, i, j);
                    }
                }

                if (sum_w > 0.0) {
                    if (counted) {
                        frac_min = std::min(frac_min, sum_w);
                        frac_max = std::max(frac_max, sum_w);
                        frac_sum += sum_w;
                        max_cover_err = std::max(max_cover_err, std::abs(sum_w - 1.0));
                        // A donor graft is a single full-area overlap, so its
                        // sum_w is exactly the destination area and normalizes to
                        // a flawless 1.0. Letting that into wet_frac_min would
                        // report the worst real coverage as better than it is, so
                        // the statistic is taken over genuinely covered wet cells.
                        if (has_mask && is_wet && !is_donor_filled) {
                            wet_frac_min = std::min(wet_frac_min, sum_w);
                        }
                    }
                    for (int m = 0; m < MAX_STENCIL_SIZE; ++m) {
                        w_arr(i, j, 0, m) /= sum_w;
                    }
                } else if (counted) {
                    ++n_uncovered;
                    if (has_mask && is_wet) {
                        ++n_wet_uncovered;
                        wet_uncovered_example.add(stagger_domain, i, j);
                    }
                }
            }
        }
    }

    ParallelDescriptor::ReduceRealMax(max_cover_err);
    ParallelDescriptor::ReduceRealMin(frac_min);
    ParallelDescriptor::ReduceRealMax(frac_max);
    ParallelDescriptor::ReduceRealSum(frac_sum);
    ParallelDescriptor::ReduceRealMin(wet_frac_min);
    ParallelDescriptor::ReduceLongSum(n_cells);
    ParallelDescriptor::ReduceLongSum(n_uncovered);
    ParallelDescriptor::ReduceLongSum(n_no_stencil);
    ParallelDescriptor::ReduceLongSum(n_wet);
    ParallelDescriptor::ReduceLongSum(n_wet_uncovered);
    ParallelDescriptor::ReduceLongSum(n_donor_filled);
    donor_example.reduce();
    wet_uncovered_example.reduce();

    // The fallback in ERF_to_REMORA.cpp:174 branches on the index sentinel;
    // n_wet_uncovered above is a weight test. They agree today only because the
    // weight builder never stores an index with zero weight. Assert it, so a
    // future change that breaks the equivalence surfaces here instead of as
    // 0 Pa / 0 K arriving in REMORA's bulk-flux chain.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        n_uncovered == n_no_stencil,
        "NormalizeWeightsAndCheckConservation: a destination cell has a stored "
        "source index but zero total weight. The ERF-side fallback keys on the "
        "index sentinel, so that cell will receive 0 rather than its lane fallback.");

    const amrex::Long n_covered = n_cells - n_uncovered;
    if (n_covered == 0 && finer_level) {
        amrex::Print() << "[driver] remap (" << label << "): no destination cell overlaps a source "
                       << "cell on this level, so every cell keeps the value from the level below. "
                       << "Expect this where the two solvers' refined regions are apart.\n";
        return;
    }
    if (n_covered == 0) {
        amrex::Print() << "[driver] WARNING remap (" << label << "): no destination cell overlaps any "
                       << "source cell. Every weight is zero, so this coupling direction carries no "
                       << "forcing. Check driver.remap_frame and the two coordinate ranges reported "
                       << "above.\n";
        return;
    }

    if (ParallelDescriptor::IOProcessor() &&
        (m_remap_verbose >= 1 || m_driver_verbose >= 1 || n_uncovered > 0)) {
        // max|frac-1| is the coverage error, not a conservation error: before
        // normalization the weight sum *is* the covered fraction. A frac_max
        // slightly above 1 is polygon-clipping round-off and is the useful signal
        // hiding in it.
        amrex::Print() << "[driver] remap coverage (" << label << "): cells=" << n_cells
                       << " uncovered=" << n_uncovered
                       << " no_stencil=" << n_no_stencil;
        // Only for directions that can donor-fill at all, so the O2A line keeps
        // its existing shape rather than carrying a field that is structurally
        // zero there.
        if (donor_fill != nullptr) {
            if (wet_mask != nullptr) {
                amrex::Print() << " donor_filled=" << n_donor_filled;
            } else {
                amrex::Print() << " donor_filled=n/a (no wet mask)";
            }
        }
        amrex::Print() << " frac min/mean/max=" << frac_min << "/"
                       << (frac_sum / static_cast<amrex::Real>(n_covered)) << "/" << frac_max
                       << " max|frac-1|=" << max_cover_err << "\n";
    }

    // The verdict: an uncovered wet cell is a real hole in the forcing, whereas an
    // uncovered dry cell is expected wherever the atmosphere grid is land.
    if (wet_mask != nullptr) {
        // Reported before, and independently of, the uncovered warning. A
        // donor-filled cell is not uncovered -- it has a stencil and sum_w > 0, so
        // n_uncovered and n_wet_uncovered deliberately exclude it, and those two
        // counters keep exactly the meaning they had before this category existed.
        // But it is not covered either, in the sense the coverage numbers are read
        // for: no source cell of its own overlaps it. Without this line a run in
        // which every uncovered cell was donor-filled prints the clean-sheet
        // verdict below, and a reader cannot tell a genuinely covered cell from
        // one holding a neighbor's value.
        if (n_donor_filled > 0) {
            const IntVect ex = donor_example.example(stagger_domain);
            amrex::Print() << "[driver] WARNING remap (" << label << "): " << n_donor_filled
                           << " of " << n_wet << " REMORA wet cells (e.g. REMORA (" << ex[0]
                           << "," << ex[1] << "); " << donor_example.extent()
                           << ") have no ERF source cell of "
                           << "their own and were donor-filled from the nearest non-land ERF "
                           << "cell (driver.remap_donor_fill=coawst). Each carries a "
                           << "neighbor's atmospheric state, not its own, and the full-weight "
                           << "graft makes this atmosphere->ocean operator non-conservative. "
                           << "They are excluded from the min wet frac below and are NOT part "
                           << "of the uncovered counts. Under the default "
                           << "driver.remap_donor_fill=withhold these cells would instead be "
                           << "reported uncovered and take the per-lane ApplyConservativeRemap "
                           << "fallbacks.\n";
        }
        if (n_wet_uncovered > 0 && finer_level) {
            // A finer level: an uncovered cell keeps the level below's value
            const IntVect ex = wet_uncovered_example.example(stagger_domain);
            amrex::Print() << "[driver] remap (" << label << "): " << n_wet_uncovered
                           << " of " << n_wet << " REMORA wet cells (e.g. REMORA (" << ex[0]
                           << "," << ex[1] << "); " << wet_uncovered_example.extent()
                           << ") have no ERF water source overlap on this level. Their covered "
                           << "fraction is 0, so they keep the values filled from the level "
                           << "below. Expect these where REMORA's refined region reaches past "
                           << "ERF's, or along coastlines where the land masks disagree.\n";
        } else if (n_wet_uncovered > 0) {
            const IntVect ex = wet_uncovered_example.example(stagger_domain);
            amrex::Print() << "[driver] WARNING remap (" << label << "): " << n_wet_uncovered
                           << " of " << n_wet << " REMORA wet cells (e.g. REMORA (" << ex[0]
                           << "," << ex[1] << "); " << wet_uncovered_example.extent()
                           << ") have no ERF water source overlap. "
                           << "ApplyConservativeRemap in Submodules/ERF/Source/Coupling/"
                           << "ERF_to_REMORA.cpp branches on the -1 index sentinel and assigns a "
                           << "per-lane fallback: Patm=101325 Pa and Tair=288.15 K are the "
                           << "standard-atmosphere values; Qair=-1 marks no value, and REMORA uses "
                           << "its own remora.air_humidity there; Uwind/Vwind=0 m/s; Cloud, SWrad, LWrad, "
                           << "Rain, and all eight flux lanes=0.0. Thus uncovered Patm/Qair/Tair cells "
                           << "are forced but not coupled; for wind and flux lanes they are neither "
                           << "forced nor coupled. Expect these along coastlines where the two land "
                           << "masks disagree, or where the ocean grid reaches past the atmosphere.\n";
        } else if (n_donor_filled == 0 &&
                   ParallelDescriptor::IOProcessor() && m_remap_verbose >= 1) {
            // The clean sheet, and it says donor_filled=0 out loud so the reader
            // does not have to infer it from the line's absence. When any cell was
            // donor-filled this message is suppressed and the warning above stands
            // as the verdict instead.
            amrex::Print() << "[driver] remap coverage (" << label << "): all " << n_wet
                           << " wet cells covered by real source overlap (donor_filled=0)"
                           << ", min wet frac=" << wet_frac_min << "\n";
        }
    } else if (donor_fill != nullptr && ParallelDescriptor::IOProcessor()) {
        amrex::Print() << "[driver] WARNING remap (" << label
                       << "): wet-cell verdict skipped because no wet mask was available; "
                       << "uncovered= counts all cells rather than wet cells.\n";
    }
}

namespace
{
// AMReX's Geometry::CellBounds() is not available on this AMReX version;
// ProbLo()/CellSize() are the public accessors for uniform Cartesian geometry.
amrex::RealBox
CellBoundsFromGeom (const amrex::Geometry& g, int i, int j)
{
    const amrex::Real* plo = g.ProbLo();
    const amrex::Real* dx  = g.CellSize();

    const amrex::Real xlo = plo[0] + static_cast<amrex::Real>(i    ) * dx[0];
    const amrex::Real xhi = plo[0] + static_cast<amrex::Real>(i + 1) * dx[0];
    const amrex::Real ylo = plo[1] + static_cast<amrex::Real>(j    ) * dx[1];
    const amrex::Real yhi = plo[1] + static_cast<amrex::Real>(j + 1) * dx[1];

    return amrex::RealBox({xlo, ylo, 0.0}, {xhi, yhi, 0.0});
}

amrex::Long
FlatIndexInBox (const amrex::Box& domain, int i, int j, int k)
{
    const amrex::Long nx = domain.length(0);
    const amrex::Long ny = domain.length(1);
    return ((static_cast<amrex::Long>(k - domain.smallEnd(2)) * ny
             + static_cast<amrex::Long>(j - domain.smallEnd(1))) * nx
            + static_cast<amrex::Long>(i - domain.smallEnd(0)));
}

amrex::Vector<amrex::Real>
BuildReplicatedMaskLookup (const amrex::MultiFab& mask_mf, const amrex::Box& domain)
{
    using namespace amrex;

    RequireHostAccess("BuildReplicatedMaskLookup", mask_mf);
    Vector<Real> mask_values(domain.numPts(), Real(0.0));
    for (MFIter mfi(mask_mf); mfi.isValid(); ++mfi) {
        const Box bx = mfi.validbox() & domain;
        if (!bx.ok()) { continue; }
        auto const& mask_arr = mask_mf.const_array(mfi);

        for (int k = bx.smallEnd(2); k <= bx.bigEnd(2); ++k) {
            for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
                for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                    mask_values[FlatIndexInBox(domain, i, j, k)] = mask_arr(i, j, k);
                }
            }
        }
    }
    ParallelDescriptor::ReduceRealSum(mask_values.dataPtr(), mask_values.size());
    return mask_values;
}

// Axis-aligned bounds of a polygon, used both to reject candidate pairs cheaply
// and to size the search structure.
struct PlanarBBox
{
    amrex::Real xlo{ std::numeric_limits<amrex::Real>::max()};
    amrex::Real xhi{-std::numeric_limits<amrex::Real>::max()};
    amrex::Real ylo{ std::numeric_limits<amrex::Real>::max()};
    amrex::Real yhi{-std::numeric_limits<amrex::Real>::max()};

    void include (amrex::Real x, amrex::Real y) {
        xlo = std::min(xlo, x); xhi = std::max(xhi, x);
        ylo = std::min(ylo, y); yhi = std::max(yhi, y);
    }
    void include (const amrex::Vector<Point2D>& poly) {
        for (const auto& p : poly) { include(p.x, p.y); }
    }
    [[nodiscard]] bool ok () const { return xhi >= xlo && yhi >= ylo; }
    [[nodiscard]] bool intersects (const PlanarBBox& o) const {
        return !(o.xlo > xhi || o.xhi < xlo || o.ylo > yhi || o.yhi < ylo);
    }
};

PlanarBBox
BBoxOfPolygon (const amrex::Vector<Point2D>& poly)
{
    PlanarBBox bb;
    bb.include(poly);
    return bb;
}

// Uniform bin index over the source cells of one staged region, used to restrict
// candidate source cells per destination cell. This is SCRIP's search-bin idea
// (COAWST Lib/SCRIP_COAWST/grids.f builds bin_addr from per-cell bounding
// boxes); amrex::DenseBins is the natural utility for binning but assigns each
// item to exactly one bin, which cannot express a source cell whose bounding box
// straddles bins, so this is a small two-pass CSR with multi-bin membership.
class SourceSearchGrid
{
public:
    // keep, when given, is a cell array: the cells where it is not above 0.5 are left out,
    // so no query returns them and their corners do not widen the extent
    void define (const amrex::Box& src_box,
                 const amrex::Array4<const amrex::Real>& xn,
                 const amrex::Array4<const amrex::Real>& yn,
                 int cells_per_bin,
                 const amrex::Array4<const amrex::Real>& keep = {})
    {
        using namespace amrex;

        m_src_box = src_box;
        const int nx_cells = std::max(1, src_box.length(0));
        const int ny_cells = std::max(1, src_box.length(1));
        m_bbox.resize(static_cast<Long>(nx_cells) * static_cast<Long>(ny_cells));

        // Pass 0: per-cell bounds (SCRIP grid1_bound_box) and the global extent.
        int item = 0;
        for (int j = src_box.smallEnd(1); j <= src_box.bigEnd(1); ++j) {
            for (int i = src_box.smallEnd(0); i <= src_box.bigEnd(0); ++i, ++item) {
                if (keep.p != nullptr && keep(i, j, 0) <= Real(0.5)) {
                    m_bbox[item] = PlanarBBox{};
                    continue;
                }
                PlanarBBox bb;
                bb.include(xn(i  , j  , 0), yn(i  , j  , 0));
                bb.include(xn(i+1, j  , 0), yn(i+1, j  , 0));
                bb.include(xn(i+1, j+1, 0), yn(i+1, j+1, 0));
                bb.include(xn(i  , j+1, 0), yn(i  , j+1, 0));
                m_bbox[item] = bb;
                m_extent.include(bb.xlo, bb.ylo);
                m_extent.include(bb.xhi, bb.yhi);
            }
        }

        const int per_bin = std::max(1, cells_per_bin);
        m_nx = std::max(1, nx_cells / per_bin);
        m_ny = std::max(1, ny_cells / per_bin);

        // Guard against a degenerate extent (single cell, or all-equal coords).
        const Real wx = std::max(m_extent.xhi - m_extent.xlo, Real(1.0e-30));
        const Real wy = std::max(m_extent.yhi - m_extent.ylo, Real(1.0e-30));
        m_inv_dx = static_cast<Real>(m_nx) / wx;
        m_inv_dy = static_cast<Real>(m_ny) / wy;

        // Pass 1: count per bin. Pass 2: prefix sum and scatter.
        const int nbins = m_nx * m_ny;
        m_offsets.assign(nbins + 1, 0);
        for (int n = 0; n < static_cast<int>(m_bbox.size()); ++n) {
            if (!m_bbox[n].ok()) { continue; }
            int ilo, ihi, jlo, jhi;
            binRange(m_bbox[n], ilo, ihi, jlo, jhi);
            for (int bj = jlo; bj <= jhi; ++bj) {
                for (int bi = ilo; bi <= ihi; ++bi) { ++m_offsets[bj * m_nx + bi + 1]; }
            }
        }
        for (int b = 0; b < nbins; ++b) { m_offsets[b+1] += m_offsets[b]; }
        m_items.resize(m_offsets[nbins]);
        Vector<int> cursor(m_offsets.begin(), m_offsets.end() - 1);
        for (int n = 0; n < static_cast<int>(m_bbox.size()); ++n) {
            if (!m_bbox[n].ok()) { continue; }
            int ilo, ihi, jlo, jhi;
            binRange(m_bbox[n], ilo, ihi, jlo, jhi);
            for (int bj = jlo; bj <= jhi; ++bj) {
                for (int bi = ilo; bi <= ihi; ++bi) { m_items[cursor[bj * m_nx + bi]++] = n; }
            }
        }

        m_stamp.assign(m_bbox.size(), 0);
        m_query = 0;
    }

    // Collect the source cells whose bounds overlap `target`. Multi-bin
    // membership means an item can be reached from several bins, so a query
    // stamp keeps each candidate exactly once: a duplicate would double-count
    // its overlap area into the destination weight sum.
    void query (const PlanarBBox& target, amrex::Vector<int>& out)
    {
        out.clear();
        if (m_bbox.empty() || !m_extent.ok()) { return; }
        ++m_query;
        int ilo, ihi, jlo, jhi;
        binRange(target, ilo, ihi, jlo, jhi);
        for (int bj = jlo; bj <= jhi; ++bj) {
            for (int bi = ilo; bi <= ihi; ++bi) {
                const int b = bj * m_nx + bi;
                for (int k = m_offsets[b]; k < m_offsets[b+1]; ++k) {
                    const int n = m_items[k];
                    if (m_stamp[n] == m_query) { continue; }
                    m_stamp[n] = m_query;
                    if (m_bbox[n].intersects(target)) { out.push_back(n); }
                }
            }
        }
    }

    [[nodiscard]] const PlanarBBox& itemBBox (int item) const { return m_bbox[item]; }
    [[nodiscard]] amrex::IntVect itemIndex (int item) const {
        const int nx_cells = std::max(1, m_src_box.length(0));
        return amrex::IntVect(m_src_box.smallEnd(0) + item % nx_cells,
                              m_src_box.smallEnd(1) + item / nx_cells,
                              0);
    }
    [[nodiscard]] int numBins () const { return m_nx * m_ny; }

private:
    void binRange (const PlanarBBox& bb, int& ilo, int& ihi, int& jlo, int& jhi) const
    {
        ilo = std::clamp(static_cast<int>((bb.xlo - m_extent.xlo) * m_inv_dx), 0, m_nx - 1);
        ihi = std::clamp(static_cast<int>((bb.xhi - m_extent.xlo) * m_inv_dx), 0, m_nx - 1);
        jlo = std::clamp(static_cast<int>((bb.ylo - m_extent.ylo) * m_inv_dy), 0, m_ny - 1);
        jhi = std::clamp(static_cast<int>((bb.yhi - m_extent.ylo) * m_inv_dy), 0, m_ny - 1);
    }

    amrex::Box m_src_box;
    int m_nx = 0, m_ny = 0;
    amrex::Real m_inv_dx = 0.0, m_inv_dy = 0.0;
    PlanarBBox m_extent;
    amrex::Vector<PlanarBBox> m_bbox;
    amrex::Vector<int> m_offsets;
    amrex::Vector<int> m_items;
    amrex::Vector<int> m_stamp;
    int m_query = 0;
};

// Extend a nodal corner mesh outward by one ring, so cells on the outer ring of
// the owning grid still have corners. Direct port of SCRIP's
// create_extra_rho_grid (COAWST Lib/SCRIP_COAWST/create_fullgrid.f): linear
// extrapolation along the four edges, then the four corners from the
// already-extended edges. Currently only needed when the exchange region
// includes a grid's outer ring (e.g. an ocean nested inside the atmosphere).
void
ExtendCornerMeshOneRing (amrex::MultiFab& node_mf, const amrex::Box& node_domain)
{
    using namespace amrex;

    RequireHostAccess("ExtendCornerMeshOneRing", node_mf);
    for (MFIter mfi(node_mf); mfi.isValid(); ++mfi) {
        const Box gbx = mfi.growntilebox();
        auto arr = node_mf.array(mfi);

        const int ilo = node_domain.smallEnd(0), ihi = node_domain.bigEnd(0);
        const int jlo = node_domain.smallEnd(1), jhi = node_domain.bigEnd(1);

        for (int c = 0; c < node_mf.nComp(); ++c) {
            // Edges
            for (int j = std::max(gbx.smallEnd(1), jlo); j <= std::min(gbx.bigEnd(1), jhi); ++j) {
                if (gbx.contains(IntVect(ilo-1, j, 0))) {
                    arr(ilo-1, j, 0, c) = arr(ilo, j, 0, c) - (arr(ilo+1, j, 0, c) - arr(ilo, j, 0, c));
                }
                if (gbx.contains(IntVect(ihi+1, j, 0))) {
                    arr(ihi+1, j, 0, c) = arr(ihi, j, 0, c) + (arr(ihi, j, 0, c) - arr(ihi-1, j, 0, c));
                }
            }
            for (int i = std::max(gbx.smallEnd(0), ilo); i <= std::min(gbx.bigEnd(0), ihi); ++i) {
                if (gbx.contains(IntVect(i, jlo-1, 0))) {
                    arr(i, jlo-1, 0, c) = arr(i, jlo, 0, c) - (arr(i, jlo+1, 0, c) - arr(i, jlo, 0, c));
                }
                if (gbx.contains(IntVect(i, jhi+1, 0))) {
                    arr(i, jhi+1, 0, c) = arr(i, jhi, 0, c) + (arr(i, jhi, 0, c) - arr(i, jhi-1, 0, c));
                }
            }
            // Corners, from the edges filled just above
            auto fill_corner = [&] (int ic, int jc, int jn, int jn2) {
                if (gbx.contains(IntVect(ic, jc, 0)) && gbx.contains(IntVect(ic, jn2, 0))) {
                    arr(ic, jc, 0, c) = arr(ic, jn, 0, c) + (arr(ic, jn, 0, c) - arr(ic, jn2, 0, c));
                }
            };
            fill_corner(ilo-1, jlo-1, jlo,   jlo+1);
            fill_corner(ilo-1, jhi+1, jhi,   jhi-1);
            fill_corner(ihi+1, jlo-1, jlo,   jlo+1);
            fill_corner(ihi+1, jhi+1, jhi,   jhi-1);
        }
    }
}

// Spreads out the cell centers at the domain edge of a finer level, where they coincide.
// ERF interpolates a finer level's coordinates from the level below, whose ghost cells
// repeat the edge cell, so the slope across the edge cell is zero and the finer cells inside
// it all take its center. They are extrapolated from the cells next to them instead. A level
// whose centers are distinct there, such as one read from its own file, is unchanged.
//
// centers needs three ghost cells, filled from the level's other boxes; ba is the level's
// cells and ratio its refinement ratio.
void
SeparateCentersAtDomainEdge (amrex::MultiFab& centers, const amrex::BoxArray& ba,
                             const amrex::Box& cell_domain, const amrex::IntVect& ratio)
{
    using namespace amrex;

    for (int dir = 0; dir < 2; ++dir) {
        const int r = ratio[dir];
        if (r < 2) { continue; }
        RequireHostAccess("SeparateCentersAtDomainEdge", centers);
        for (MFIter mfi(centers); mfi.isValid(); ++mfi) {
            const Box vbx = mfi.validbox();
            const Box gbx = mfi.fabbox();
            auto arr = centers.array(mfi);
            for (int side = 0; side < 2; ++side) {
                const int edge = (side == 0) ? cell_domain.smallEnd(dir) : cell_domain.bigEnd(dir);
                if (edge < vbx.smallEnd(dir) || edge > vbx.bigEnd(dir)) { continue; }
                // One cell into the domain
                const int di = (dir == 0) ? ((side == 0) ? 1 : -1) : 0;
                const int dj = (dir == 1) ? ((side == 0) ? 1 : -1) : 0;
                Box edge_cells = vbx;
                edge_cells.setSmall(dir, edge);
                edge_cells.setBig(dir, edge);
                for (int j = edge_cells.smallEnd(1); j <= edge_cells.bigEnd(1); ++j) {
                    for (int i = edge_cells.smallEnd(0); i <= edge_cells.bigEnd(0); ++i) {
                        // The first two cells past the edge cell of the level below
                        const IntVect p1(i + r*di, j + r*dj, 0);
                        const IntVect p2(i + (r+1)*di, j + (r+1)*dj, 0);
                        if (!gbx.contains(p2) || !ba.contains(p1) || !ba.contains(p2)) { continue; }
                        const Real at_edge = std::abs(arr(i+di,j+dj,0,0) - arr(i,j,0,0)) +
                                             std::abs(arr(i+di,j+dj,0,1) - arr(i,j,0,1));
                        const Real inside = std::abs(arr(p2[0],p2[1],0,0) - arr(p1[0],p1[1],0,0)) +
                                            std::abs(arr(p2[0],p2[1],0,1) - arr(p1[0],p1[1],0,1));
                        if (at_edge > Real(0.01) * inside) { continue; }
                        for (int d = r-1; d >= 0; --d) {
                            const int ic = i + d*di, jc = j + d*dj;
                            for (int n = 0; n < 2; ++n) {
                                arr(ic,jc,0,n) = Real(2.0) * arr(ic+di,jc+dj,0,n)
                                               - arr(ic+2*di,jc+2*dj,0,n);
                            }
                        }
                    }
                }
            }
        }
        centers.FillBoundary();
    }
}

// Fills the ring of ghost cells around a finer level's boxes by linear extrapolation from the
// level's own cells. ERF's ghost cells are not used: for a nest read from its own file they
// repeat the edge cell, which would put the nest's edge half a cell too far in. Only the
// level's cells, not its boxes, decide the direction, so boxes that share a corner agree.
//
// centers needs three ghost cells, filled from the level's other boxes.
void
ExtrapolateCentersPastPatch (amrex::MultiFab& centers, const amrex::BoxArray& ba)
{
    using namespace amrex;

    // Toward the cells extrapolated from: across an edge first, then a corner
    constexpr int dirs[8][2] = {{1,0}, {-1,0}, {0,1}, {0,-1}, {1,1}, {-1,1}, {1,-1}, {-1,-1}};

    RequireHostAccess("ExtrapolateCentersPastPatch", centers);
    for (MFIter mfi(centers); mfi.isValid(); ++mfi) {
        const Box gbx = mfi.fabbox();
        const Box ring = grow(mfi.validbox(), IntVect(1,1,0));
        auto arr = centers.array(mfi);
        for (int j = ring.smallEnd(1); j <= ring.bigEnd(1); ++j) {
            for (int i = ring.smallEnd(0); i <= ring.bigEnd(0); ++i) {
                if (ba.contains(IntVect(i,j,0))) { continue; }
                bool found = false;
                for (const auto& d : dirs) {
                    const IntVect p1(i + d[0], j + d[1], 0);
                    const IntVect p2(i + 2*d[0], j + 2*d[1], 0);
                    if (!gbx.contains(p2) || !ba.contains(p1) || !ba.contains(p2)) { continue; }
                    for (int n = 0; n < 2; ++n) {
                        arr(i,j,0,n) = Real(2.0) * arr(p1[0],p1[1],0,n) - arr(p2[0],p2[1],0,n);
                    }
                    found = true;
                    break;
                }
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(found,
                    "The spherical remap needs ERF refined patches at least two cells wide.");
            }
        }
    }
}

// One wet destination cell that needs a coawst donor. The caller fills the
// location and the search point; FindNearestWetSources fills the result.
struct DonorQuery
{
    // Where the stencil goes: the MFIter index of the destination box and the
    // cell within it.
    int box = -1;
    int i = 0;
    int j = 0;
    // Destination centroid and the cos(latitude) that scales longitude
    // differences in the search metric.
    amrex::Real x = 0.0;
    amrex::Real y = 0.0;
    amrex::Real cos_lat = 1.0;
    // Result: the donor's global ID over the source domain (-1 when the source
    // has no non-land cell at all), its squared distance, and the squared
    // diagonal of its control volume in the same metric.
    amrex::Long gid = -1;
    amrex::Real d2 = 0.0;
    amrex::Real diag2 = 0.0;
};

// Nearest non-land source cell for every query, searched over the whole source
// domain, as COAWST's check_weights (Lib/SCRIP_COAWST/scrip.f:343) scans its
// whole source grid. The answer depends on neither solver's box layout.
// Collective: every rank must call it, with or without queries.
//
// Every rank gets every query, scans the non-land cells of its own source boxes,
// and the per-query minimum is then reduced. The order is lexicographic on
// (distance^2, global ID), not on distance alone. Exact ties are common on a
// structured grid -- a destination centroid midway between two source centroids
// gives bitwise-equal d2 -- and ESMF and YAC both break nearest-neighbor ties by
// smallest global ID for this reason ("if two points are equally close, then the
// point with the smallest sequence index is arbitrarily used"). The comparison is
// exact on purpose: d2 for a given source cell is computed from the same node
// values by the same expression on whichever rank owns it.
//
// The scan is a brute-force pass over the local source cells for each query.
// It runs once per weight build, and only for wet destination cells that
// overlap source land alone.
void
FindNearestWetSources (amrex::Vector<DonorQuery>& queries,
                       const amrex::MultiFab& src_node,
                       const amrex::MultiFab& src_land,
                       const amrex::Box& src_domain)
{
    using namespace amrex;

    const int nprocs = ParallelDescriptor::NProcs();
    const int me = ParallelDescriptor::MyProc();

    // Every rank's query count, then the queries themselves. A sum over arrays
    // that are zero outside each rank's own slice is an exact all-gather.
    Vector<Long> counts(nprocs, 0);
    counts[me] = static_cast<Long>(queries.size());
    ParallelDescriptor::ReduceLongSum(counts.dataPtr(), nprocs);
    Long offset = 0;
    for (int p = 0; p < me; ++p) { offset += counts[p]; }
    Long total = 0;
    for (int p = 0; p < nprocs; ++p) { total += counts[p]; }
    if (total == 0) { return; }

    constexpr int nq = 3;   // x, y, cos_lat
    Vector<Real> all_q(nq * total, Real(0.0));
    for (int k = 0; k < static_cast<int>(queries.size()); ++k) {
        all_q[nq*(offset+k)    ] = queries[k].x;
        all_q[nq*(offset+k) + 1] = queries[k].y;
        all_q[nq*(offset+k) + 2] = queries[k].cos_lat;
    }
    ParallelDescriptor::ReduceRealSum(all_q.dataPtr(), static_cast<int>(all_q.size()));

    // This rank's non-land source cells: centroid, global ID and the width and
    // height of the control volume's bounding box.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        src_node.boxArray() == convert(src_land.boxArray(), IntVect(1,1,0)) &&
        src_node.DistributionMap() == src_land.DistributionMap(),
        "FindNearestWetSources: source corner mesh and land mask must share a layout.");
    RequireHostAccess("FindNearestWetSources", src_node, src_land);
    Vector<Real> sx, sy, sw, sh;
    Vector<Long> sgid;
    for (MFIter mfi(src_land); mfi.isValid(); ++mfi) {
        const Box bx = mfi.validbox();
        auto const& land = src_land.const_array(mfi);
        auto const& node = src_node.const_array(mfi);
        for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
            for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                if (land(i,j,0) >= Real(0.5)) { continue; }
                const Vector<Point2D> poly =
                    ExtractCellQuadFromCoords(i, j, Array4<const Real>(node, 0),
                                              Array4<const Real>(node, 1));
                Real cx = 0.0, cy = 0.0;
                for (const auto& p : poly) { cx += p.x; cy += p.y; }
                cx /= static_cast<Real>(poly.size());
                cy /= static_cast<Real>(poly.size());
                const PlanarBBox bb = BBoxOfPolygon(poly);
                sx.push_back(cx);
                sy.push_back(cy);
                sw.push_back(bb.xhi - bb.xlo);
                sh.push_back(bb.yhi - bb.ylo);
                sgid.push_back(FlatIndexInBox(src_domain, i, j, src_domain.smallEnd(2)));
            }
        }
    }

    constexpr Long no_gid = std::numeric_limits<Long>::max();
    Vector<Real> best_d2(total, std::numeric_limits<Real>::max());
    Vector<Long> best_gid(total, no_gid);
    Vector<int>  best_c(total, -1);
    const int ncells = static_cast<int>(sgid.size());
    for (Long q = 0; q < total; ++q) {
        const Real qx = all_q[nq*q], qy = all_q[nq*q + 1], cos_lat = all_q[nq*q + 2];
        for (int c = 0; c < ncells; ++c) {
            const Real dx = (sx[c] - qx) * cos_lat;
            const Real dy = (sy[c] - qy);
            const Real d2 = dx*dx + dy*dy;
            if (d2 < best_d2[q] || (d2 == best_d2[q] && sgid[c] < best_gid[q])) {
                best_d2[q] = d2;
                best_gid[q] = sgid[c];
                best_c[q] = c;
            }
        }
    }

    // Lexicographic minimum across ranks: the smallest d2 first, then the
    // smallest ID among the ranks that reached it.
    Vector<Real> min_d2 = best_d2;
    ParallelDescriptor::ReduceRealMin(min_d2.dataPtr(), static_cast<int>(total));
    Vector<Long> min_gid(total);
    for (Long q = 0; q < total; ++q) {
        min_gid[q] = (best_d2[q] == min_d2[q]) ? best_gid[q] : no_gid;
    }
    ParallelDescriptor::ReduceLongMin(min_gid.dataPtr(), static_cast<int>(total));

    // The winner's diagonal, from the one rank that owns the winning cell.
    Vector<Real> diag2(total, Real(-1.0));
    for (Long q = 0; q < total; ++q) {
        if (min_gid[q] != no_gid && best_gid[q] == min_gid[q]) {
            const int c = best_c[q];
            const Real w = sw[c] * all_q[nq*q + 2];
            diag2[q] = w*w + sh[c]*sh[c];
        }
    }
    ParallelDescriptor::ReduceRealMax(diag2.dataPtr(), static_cast<int>(total));

    for (int k = 0; k < static_cast<int>(queries.size()); ++k) {
        const Long q = offset + k;
        queries[k].gid   = (min_gid[q] == no_gid) ? Long(-1) : min_gid[q];
        queries[k].d2    = min_d2[q];
        queries[k].diag2 = diag2[q];
    }
}
}

void
CoasterMBContainer::BuildRemapWeights ()
{
    ResolveRemapFrame();
    ResolveDonorFillMode();

    const RemapLevel level0 = Level0Remap();
    if (m_remap_spherical) {
        BuildERFCornerMesh();
        BuildERFStagingPlan(level0);
        if (m_use_two_way_coupling) {
            BuildREMORAStagingPlan(level0);
        }
    }

    BuildAtmosToOceanWeights(level0);
    BuildOceanToAtmosWeights(level0);
    CompareWeightsWithSCRIP();

    // Built on the pinned arena for the host loops above; the per-exchange remap
    // kernels read these, so move them to device memory. Must finish before
    // InitializeBlocks packs the bootstrap ocean->atmos state with the O2A set.
    MoveToDefaultArena(m_weight_a2o_mf);
    MoveToDefaultArena(m_index_a2o_mf);
    MoveToDefaultArena(m_weight_o2a_mf);
    MoveToDefaultArena(m_index_o2a_mf);
    MoveToDefaultArena(m_valid_o2a_mf);

    if (m_remap_dump_weights) {
        DumpRemapWeights();
    }

    FreeSphericalRemapInputs();

    // Each finer level goes through the same steps with its own inputs. The exchange
    // diagnostics read level 0's ERF land mask, which the corner mesh of a finer level
    // replaces, so it is put back after them.
    std::unique_ptr<amrex::MultiFab> erf_land_mask_level0 = std::move(m_erf_land_mask);
    for (int lev = 1; lev <= FineExchangeFinestLevel(); ++lev) {
        auto& F = m_fine[lev];
        if (F.has_ocn) {
            amrex::Print() << "[driver] remap weights onto REMORA level " << lev
                           << " from ERF level " << lev << "\n";
            const RemapLevel fine = FineRemapAtmosToOcean(lev);
            if (m_remap_spherical) {
                BuildERFCornerMesh(lev);
                BuildERFStagingPlan(fine);
            }
            BuildAtmosToOceanWeights(fine);
            MoveToDefaultArena(F.weight_a2o);
            MoveToDefaultArena(F.index_a2o);
            MoveToDefaultArena(F.cover_a2o);
            FreeSphericalRemapInputs();
        }
        if (m_use_two_way_coupling) {
            amrex::Print() << "[driver] remap weights onto ERF level " << lev
                           << " from REMORA level " << F.src_ocn << "\n";
            const RemapLevel fine = FineRemapOceanToAtmos(lev);
            if (m_remap_spherical) {
                BuildERFCornerMesh(lev);
                BuildREMORAStagingPlan(fine);
            }
            BuildOceanToAtmosWeights(fine);
            MoveToDefaultArena(F.weight_o2a);
            MoveToDefaultArena(F.index_o2a);
            MoveToDefaultArena(F.valid_o2a);
            MoveToDefaultArena(F.cover_o2a);
            FreeSphericalRemapInputs();
        }
    }
    m_erf_land_mask = std::move(erf_land_mask_level0);
}

// The corner mesh, the staged coordinates and masks, and the donor flags are read only by
// the weight build. They live on the pinned arena, so they are freed rather than holding
// page-locked host memory for the rest of the run. The staging plans keep their layouts
// and comm metadata.
void
CoasterMBContainer::FreeSphericalRemapInputs ()
{
    m_erf_node_coords.reset();
    if (m_staging_plan) {
        m_staging_plan->node_mf.reset();
        m_staging_plan->land_mf.reset();
        m_staging_plan->covered_mf.reset();
    }
    if (m_remora_staging_plan) {
        m_remora_staging_plan->node_mf.reset();
        m_remora_staging_plan->wet_mf.reset();
        m_remora_staging_plan->covered_mf.reset();
    }
    m_donor_fill_a2o_mf.reset();
}

// Write every remap array the exchanges read, for exact comparison of two runs
// (driver.remap_dump_weights; see DumpFabArrayRaw). Collective.
void
CoasterMBContainer::DumpRemapWeights () const
{
    using namespace amrex;

    const std::string dir = "remap_weights";
    UtilCreateCleanDirectory(dir, true);

    DumpFabArrayRaw(*m_weight_a2o_mf, dir, "a2o_weight");
    DumpFabArrayRaw(*m_index_a2o_mf, dir, "a2o_index");
    if (m_donor_fill_a2o_mf) {
        DumpFabArrayRaw(*m_donor_fill_a2o_mf, dir, "a2o_donor_fill");
    }
    if (m_weight_o2a_mf) {
        DumpFabArrayRaw(*m_weight_o2a_mf, dir, "o2a_weight");
        DumpFabArrayRaw(*m_index_o2a_mf, dir, "o2a_index");
        DumpFabArrayRaw(*m_valid_o2a_mf, dir, "o2a_valid");
    }
    if (m_o2a_uncoupled_mask) {
        DumpFabArrayRaw(*m_o2a_uncoupled_mask, dir, "o2a_uncoupled_mask");
    }
    amrex::Print() << "[driver] remap weights written to " << dir << "/\n";
}

// Compare our weights with an external SCRIP file (driver.scrip_weights_file,
// e.g. the scrip_coawst.nc a COAWST run used), once, after they are built. Per
// direction: which destination cells each side covers, and where both do, the L1
// difference of the first-order weights. Both are normalized per destination cell
// (SCRIP fracarea), so L1 runs 0..2; it is only meaningful when the SCRIP map is
// also conservative, and map_method is printed so the reader can tell. SCRIP
// addresses are 1-based, i fastest; the grids may carry a boundary ring (ROMS rho
// points), so the index offset is half the dims difference. Collective.
void
CoasterMBContainer::CompareWeightsWithSCRIP ()
{
    using namespace amrex;
    if (m_scrip_weights_file.empty()) { return; }
#ifndef ERF_USE_NETCDF
    amrex::Print() << "[driver] driver.scrip_weights_file needs a NetCDF build; SCRIP check skipped.\n";
#else

    auto compare = [&] (const std::string& group, const MultiFab& weight_mf,
                        const iMultiFab& index_mf, const Box& src_domain,
                        const char* label, const char* dst_name)
    {
        // Read on the IO rank and broadcast: dims, addresses, first weight.
        int dims[4] = {0, 0, 0, 0};   // src nx, ny, dst nx, ny
        Long nlinks = 0;
        Vector<int> src_addr, dst_addr;
        Vector<Real> w;
        std::string method;
        const int io = ParallelDescriptor::IOProcessorNumber();
        if (ParallelDescriptor::IOProcessor()) {
            auto ok = [&] (int status, const char* what) {
                if (status != NC_NOERR) {
                    amrex::Abort("driver.scrip_weights_file " + m_scrip_weights_file + ": " +
                                 what + ": " + nc_strerror(status));
                }
            };
            int file = 0, grp = 0, id = 0, nw_dim = 0;
            size_t len = 0, nw = 1;
            ok(nc_open(m_scrip_weights_file.c_str(), NC_NOWRITE, &file), "open");
            // COAWST files hold one group per direction; a plain SCRIP file has none.
            if (nc_inq_grp_ncid(file, group.c_str(), &grp) != NC_NOERR) { grp = file; }
            // Only a 2-D logically rectangular grid has (nx, ny); any other rank
            // leaves zeros, which the size check below reports as skipped.
            auto get_dims = [&] (const char* name, int* out) {
                int dimid = 0;
                size_t rank = 0;
                ok(nc_inq_varid(grp, name, &id), name);
                ok(nc_inq_vardimid(grp, id, &dimid), name);
                ok(nc_inq_dimlen(grp, dimid, &rank), name);
                if (rank == 2) { ok(nc_get_var_int(grp, id, out), name); }
            };
            get_dims("src_grid_dims", dims);
            get_dims("dst_grid_dims", dims + 2);
            ok(nc_inq_dimid(grp, "num_links", &id), "num_links");
            ok(nc_inq_dimlen(grp, id, &len), "num_links");
            if (nc_inq_dimid(grp, "num_wgts", &nw_dim) == NC_NOERR) { nc_inq_dimlen(grp, nw_dim, &nw); }
            nlinks = static_cast<Long>(len);
            src_addr.resize(len);  dst_addr.resize(len);  w.resize(len);
            Vector<double> all(len * nw);
            ok(nc_inq_varid(grp, "src_address", &id), "src_address");
            ok(nc_get_var_int(grp, id, src_addr.data()), "src_address");
            ok(nc_inq_varid(grp, "dst_address", &id), "dst_address");
            ok(nc_get_var_int(grp, id, dst_addr.data()), "dst_address");
            ok(nc_inq_varid(grp, "remap_matrix", &id), "remap_matrix");
            ok(nc_get_var_double(grp, id, all.data()), "remap_matrix");
            for (size_t l = 0; l < len; ++l) { w[l] = all[l * nw]; }   // first-order weight
            size_t alen = 0;
            if (nc_inq_attlen(grp, NC_GLOBAL, "map_method", &alen) == NC_NOERR) {
                method.resize(alen);
                nc_get_att_text(grp, NC_GLOBAL, "map_method", method.data());
            }
            nc_close(file);
        }
        ParallelDescriptor::Bcast(dims, 4, io);
        ParallelDescriptor::Bcast(&nlinks, 1, io);
        src_addr.resize(nlinks);  dst_addr.resize(nlinks);  w.resize(nlinks);
        ParallelDescriptor::Bcast(src_addr.data(), nlinks, io);
        ParallelDescriptor::Bcast(dst_addr.data(), nlinks, io);
        ParallelDescriptor::Bcast(w.data(), nlinks, io);

        const Box dst_domain = weight_mf.boxArray().minimalBox();
        const int off[4] = {(dims[0] - src_domain.length(0)) / 2, (dims[1] - src_domain.length(1)) / 2,
                            (dims[2] - dst_domain.length(0)) / 2, (dims[3] - dst_domain.length(1)) / 2};
        if (*std::min_element(off, off + 4) < 0) {
            amrex::Print() << "[driver] SCRIP check " << label << ": skipped, " << group
                           << " grids (" << dims[0] << "x" << dims[1] << " -> " << dims[2] << "x"
                           << dims[3] << ") are smaller than ours.\n";
            return;
        }

        // Links grouped by destination: links of 0-based dst address a are
        // [start[a], start[a+1]). Weights > 0 only.
        const Long ndst = Long(dims[2]) * dims[3];
        const Long nsrc = Long(dims[0]) * dims[1];
        for (Long l = 0; l < nlinks; ++l) {
            if (src_addr[l] < 1 || src_addr[l] > nsrc || dst_addr[l] < 1 || dst_addr[l] > ndst) {
                amrex::Abort("driver.scrip_weights_file " + m_scrip_weights_file + ": " + group +
                             " link " + std::to_string(l) + " addresses a cell outside its grid_dims.");
            }
        }
        Vector<Long> start(ndst + 1, 0);
        for (Long l = 0; l < nlinks; ++l) { if (w[l] > 0) { ++start[dst_addr[l]]; } }   // 1-based
        for (Long a = 0; a < ndst; ++a) { start[a + 1] += start[a]; }
        Vector<Long> cursor(start.begin(), start.end() - 1);
        Vector<int> link_src(start[ndst]);
        Vector<Real> link_w(start[ndst]);
        for (Long l = 0; l < nlinks; ++l) {
            if (w[l] > 0) {
                const Long k = cursor[dst_addr[l] - 1]++;
                link_src[k] = src_addr[l] - 1;
                link_w[k] = w[l];
            }
        }

        OwnerMatchTally both, ours_only, scrip_only;
        Real l1_sum = 0, l1_max = -1;
        Long l1_first = std::numeric_limits<Long>::max();
        RequireHostAccess("CompareWeightsWithSCRIP", weight_mf, index_mf);
        for (MFIter mfi(weight_mf); mfi.isValid(); ++mfi) {
            auto const& wa = weight_mf.const_array(mfi);
            auto const& ia = index_mf.const_array(mfi);
            const Box& bx = mfi.validbox();
            for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
                for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                    const Long a = Long(j - dst_domain.smallEnd(1) + off[3]) * dims[2]
                                 + (i - dst_domain.smallEnd(0) + off[2]);
                    const bool scrip_has = start[a + 1] > start[a];
                    const bool ours_has = ia(i,j,0,0) >= 0;
                    if (!ours_has && !scrip_has) { continue; }
                    if (!scrip_has) { ours_only.add(dst_domain, i, j);  continue; }
                    if (!ours_has)  { scrip_only.add(dst_domain, i, j); continue; }
                    both.add(dst_domain, i, j);
                    // L1 over the union of the two stencils.
                    Real l1 = 0, matched = 0;
                    for (int m = 0; m < MAX_STENCIL_SIZE && ia(i,j,0,3*m) >= 0; ++m) {
                        const int s = (ia(i,j,0,3*m+1) - src_domain.smallEnd(1) + off[1]) * dims[0]
                                    + (ia(i,j,0,3*m) - src_domain.smallEnd(0) + off[0]);
                        Real ws = 0;
                        for (Long k = start[a]; k < start[a + 1]; ++k) { if (link_src[k] == s) { ws += link_w[k]; } }
                        l1 += std::abs(wa(i,j,0,m) - ws);
                        matched += ws;
                    }
                    for (Long k = start[a]; k < start[a + 1]; ++k) { l1 += link_w[k]; }
                    l1 -= matched;   // SCRIP weights on sources we do not use
                    l1_sum += l1;
                    const Long flat = Long(j - dst_domain.smallEnd(1)) * dst_domain.length(0)
                                    + (i - dst_domain.smallEnd(0));
                    if (l1 > l1_max || (l1 == l1_max && flat < l1_first)) { l1_max = l1; l1_first = flat; }
                }
            }
        }
        both.reduce();  ours_only.reduce();  scrip_only.reduce();
        ParallelDescriptor::ReduceRealSum(l1_sum);
        Real global_max = l1_max;
        ParallelDescriptor::ReduceRealMax(global_max);
        if (l1_max != global_max) { l1_first = std::numeric_limits<Long>::max(); }
        ParallelDescriptor::ReduceLongMin(l1_first);

        auto where = [&] (const OwnerMatchTally& t) {
            if (t.count == 0) { return std::string{}; }
            const IntVect e = t.example(dst_domain);
            return " (e.g. " + std::string(dst_name) + " (" + std::to_string(e[0]) + "," +
                   std::to_string(e[1]) + "); " + t.extent() + ")";
        };
        amrex::Print() << "[driver] SCRIP check " << label << " vs " << group << " ("
                       << (method.empty() ? "map_method unknown" : method) << "): "
                       << both.count << " cells covered by both, " << ours_only.count
                       << " only by ours" << where(ours_only) << ", " << scrip_only.count
                       << " only by SCRIP" << where(scrip_only) << ".\n";
        if (both.count > 0) {
            const Long nx = dst_domain.length(0);
            amrex::Print() << "[driver] SCRIP check " << label << ": weight L1 over cells covered by both"
                           << " mean " << l1_sum / Real(both.count) << " max " << global_max
                           << " at " << dst_name << " (" << dst_domain.smallEnd(0) + l1_first % nx
                           << "," << dst_domain.smallEnd(1) + l1_first / nx << ")"
                           << " (0 = identical, 2 = disjoint stencils).\n";
        }
    };

    compare(m_scrip_a2o_group, *m_weight_a2o_mf, *m_index_a2o_mf,
            m_geom.Domain(), "A2O rho", "REMORA");
    if (m_use_two_way_coupling && m_weight_o2a_mf) {
        compare(m_scrip_o2a_group, *m_weight_o2a_mf, *m_index_o2a_mf,
                m_geom_ocn.Domain(), "O2A SST", "ERF");
    }
#endif
}

// Decide the frame, and refuse to guess. ERF reports lon/lat degrees
// (XLONG/XLAT) while REMORA's x_psi/y_psi are meters in a projection the
// grid file does not record, so a half-available pair cannot be reconciled:
// clipping degrees against meters yields zero overlap for every destination
// cell, which normalizes to all-zero weights and a silently unforced ocean.
// SCRIP makes the same either/or choice from the grid file's `spherical` switch
// (COAWST Lib/SCRIP_COAWST/read_roms.f).
void
CoasterMBContainer::ResolveRemapFrame ()
{
    using namespace amrex;

    const MultiFab* remora_lon = nullptr;
    const MultiFab* remora_lat = nullptr;
    const MultiFab* erf_lon = nullptr;
    const MultiFab* erf_lat = nullptr;
    if (m_remora != nullptr) {
        REMORAGetAtmosToOceanPsiLonLat(m_remora, &remora_lon, &remora_lat);
    }
    if (m_erf != nullptr) {
        ERFGetOceanToAtmosCellCenterLonLat(m_erf, &erf_lon, &erf_lat);
    }

    const bool remora_has_lonlat = (remora_lon != nullptr && remora_lat != nullptr);
    const bool erf_has_lonlat    = (erf_lon != nullptr && erf_lat != nullptr);

    auto describe = [] (const char* side, const MultiFab* x, const MultiFab* y) {
        std::string s(side);
        if (x == nullptr || y == nullptr) { return s + "=<none>"; }
        return s + "=[" + std::to_string(x->min(0)) + "," + std::to_string(x->max(0)) + "]x[" +
               std::to_string(y->min(0)) + "," + std::to_string(y->max(0)) + "]";
    };

    if (m_remap_frame_request == "cartesian") {
        m_remap_spherical = false;
    } else if (m_remap_frame_request == "spherical") {
        if (!remora_has_lonlat || !erf_has_lonlat) {
            amrex::Abort("driver.remap_frame=spherical requires lon/lat corner coordinates from both "
                         "solvers, but " + describe("remora", remora_lon, remora_lat) + " " +
                         describe("erf", erf_lon, erf_lat) +
                         ". Provide lon_psi/lat_psi in the REMORA grid file and a lat/lon-aware ERF "
                         "initialization, or set driver.remap_frame=cartesian.");
        }
        m_remap_spherical = true;
    } else if (m_remap_frame_request == "auto") {
        if (remora_has_lonlat && erf_has_lonlat) {
            m_remap_spherical = true;
        } else if (!remora_has_lonlat && !erf_has_lonlat) {
            m_remap_spherical = false;
        } else {
            amrex::Abort("driver.remap_frame=auto found lon/lat on only one side of the coupling: " +
                         describe("remora", remora_lon, remora_lat) + " " +
                         describe("erf", erf_lon, erf_lat) +
                         ". These frames cannot be mixed (degrees vs projected meters would produce "
                         "zero overlap everywhere). Set driver.remap_frame=cartesian to remap in the "
                         "shared driver RealBox frame, or supply lon/lat on both sides.");
        }
    } else {
        amrex::Abort("driver.remap_frame must be auto, spherical or cartesian; got '" +
                     m_remap_frame_request + "'");
    }

    amrex::Print() << "[driver] BuildRemapWeights: remap frame = "
                   << (m_remap_spherical ? "spherical" : "cartesian")
                   << " (requested " << m_remap_frame_request << ")\n";
    if (m_remap_verbose >= 1) {
        if (m_remap_spherical) {
            // ERF reports cell centers; its corner mesh, built from them, reaches
            // half a cell further on each side.
            amrex::Print() << "[driver] remap lon/lat ranges: "
                           << describe("remora corners(lon,lat)", remora_lon, remora_lat) << " "
                           << describe("erf centers(lon,lat)", erf_lon, erf_lat) << "\n";
        } else {
            amrex::Print() << "[driver] remap Cartesian extents: remora=["
                           << m_ocn_rb.lo(0) << "," << m_ocn_rb.hi(0) << "]x["
                           << m_ocn_rb.lo(1) << "," << m_ocn_rb.hi(1) << "] erf=["
                           << m_atm_rb.lo(0) << "," << m_atm_rb.hi(0) << "]x["
                           << m_atm_rb.lo(1) << "," << m_atm_rb.hi(1) << "]\n";
        }
    }
}

// Decide what an uncovered wet destination cell receives, and refuse to guess:
// like driver.remap_frame, an unrecognized request aborts with the valid values
// rather than silently selecting one of them.
//
// The default is withhold, not COAWST fidelity. A source-level survey of
// production couplers found none that donor-fills an unmapped destination cell:
// ESMF's unmappedaction defaults to ERROR, CMEPS pre-fills the destination and
// then maps with zeroregion=REGION_SELECT so unmapped cells keep the pre-fill,
// YAC does not interpolate unmapped points, and CDO writes a missing value.
// SCRIP and OASIS are the two that fill, and both fill with zero -- OASIS
// documents that as a deficiency, not a feature. ESMF goes further and refuses
// to combine extrapolation with conservative regridding at all, because "doing
// so would result in non-conservative weights". That objection applies exactly
// here: the donor fill grafts a full-weight nearest-neighbor row into a
// fracarea-normalized conservative matrix. So COAWST's check_weights behavior
// is opt-in and says so loudly, and the shipped default is the one the
// literature supports.
void
CoasterMBContainer::ResolveDonorFillMode ()
{
    if (m_remap_donor_fill_request == "withhold") {
        m_remap_donor_fill_mode = DonorFillMode::Withhold;
    } else if (m_remap_donor_fill_request == "coawst") {
        m_remap_donor_fill_mode = DonorFillMode::Coawst;
    } else {
        amrex::Abort("driver.remap_donor_fill must be withhold or coawst; got '" +
                     m_remap_donor_fill_request + "'");
    }

    if (m_remap_donor_max_diagonals < amrex::Real(0.0)) {
        amrex::Abort("driver.remap_donor_max_diagonals must be >= 0; got " +
                     std::to_string(m_remap_donor_max_diagonals));
    }

    if (m_remap_verbose >= 1) {
        amrex::Print() << "[driver] BuildRemapWeights: donor fill = "
                       << m_remap_donor_fill_request
                       << (m_remap_spherical ? "" : " (inert in the cartesian frame)") << "\n";
    }

    if (m_remap_donor_fill_mode != DonorFillMode::Coawst) {
        if (m_remap_donor_max_diagonals_set) {
            amrex::Print() << "[driver] remap: driver.remap_donor_max_diagonals is inert under "
                           << "driver.remap_donor_fill=withhold; it bounds the coawst donor "
                           << "search, and no donor search runs in withhold mode.\n";
        }
        return;
    }

    // Not verbosity-gated. Opting out of the literature-supported default must
    // never be silent, and the operator needs the word "coawst" in the log to
    // connect a non-conservative A2O operator back to the flag that caused it.
    amrex::Print()
        << "[driver] WARNING remap: driver.remap_donor_fill=coawst grafts a full-weight "
        << "nearest-neighbor stencil into the fracarea-normalized conservative matrix for "
        << "every wet destination cell with no source overlap. This reproduces COAWST's "
        << "check_weights (Lib/SCRIP_COAWST/scrip.f:343), but no production coupler does it: "
        << "ESMF defaults unmappedaction=ERROR and refuses to combine extrapolation with "
        << "conservative regridding because \"doing so would result in non-conservative "
        << "weights\"; CMEPS pre-fills and maps with zeroregion=REGION_SELECT; YAC does not "
        << "interpolate unmapped points; CDO writes a missing value. The resulting "
        << "atmosphere->ocean operator is NOT conservative. The default, "
        << "driver.remap_donor_fill=withhold, instead leaves these cells to the per-lane "
        << "fallbacks in ApplyConservativeRemap and reports them uncovered.\n";

    // Say plainly which cells are filled and how far a donor may be.
    amrex::Print()
        << "[driver] remap: coawst donors are searched for only for wet cells that overlap "
        << "ERF land alone; wet cells beyond the ERF footprint keep the fallback. The donor is "
        << "the nearest non-land ERF cell in the whole ERF domain, so the choice does not "
        << "depend on either solver's box layout, and it is accepted only within "
        << "driver.remap_donor_max_diagonals=" << m_remap_donor_max_diagonals
        << " donor diagonals of the destination centroid. That acceptance radius has no "
        << "precedent in any production coupler -- ESMF's nearest-source search is explicitly "
        << "unbounded -- and is a deliberate departure.\n";

    if (!m_remap_spherical) {
        amrex::Print() << "[driver] remap: driver.remap_donor_fill=coawst has no effect in the "
                       << "cartesian frame; the donor search only runs when the frame is "
                       << "spherical.\n";
    }
}

// ERF-side geometry, built entirely on the ERF layout.
//
// ERF reports lon/lat at cell centers (WRF's XLONG/XLAT or metgrid's
// XLONG_M/XLAT_M), so every corner has to be derived. Each node is the average
// of the four cells around it, computed once and shared by all four, so the mesh
// tiles exactly as a conservative remap assumes. This is SCRIP's create_psimesh
// (COAWST Lib/SCRIP_COAWST/read_wrf.f). ERF's ghost cells at the domain boundary
// are clamped copies of the edge cell, and averaging with those would put the
// outer ring of nodes on the edge-cell centers, half a cell inward. So the
// centers are first extended one ring by linear extrapolation, which is SCRIP's
// create_extra_rho_grid, before averaging.
//
// Not handled, as before: a grid whose cells straddle a longitude wrap. The
// average would be wrong there, and so would the clipping downstream.
void
CoasterMBContainer::BuildERFCornerMesh (int lev)
{
    using namespace amrex;

    const MultiFab* erf_lon = nullptr;
    const MultiFab* erf_lat = nullptr;
    ERFGetOceanToAtmosCellCenterLonLat(m_erf, &erf_lon, &erf_lat, lev);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(erf_lon != nullptr && erf_lat != nullptr,
        "The spherical remap needs ERF's latitude and longitude on every level it exchanges on.");

    const iMultiFab* erf_is_land = nullptr;
    ERFGetLandMask(m_erf, &erf_is_land, lev);

    // Reconcile longitude conventions. ERF carries WRF's XLONG, which is
    // signed (-180..180); a ROMS grid file may store lon_psi either signed or as
    // 0..360, and the two never overlap when they disagree - every weight would
    // come out zero. Pick the single 360-degree shift for the ERF longitudes that
    // maximizes overlap with REMORA's range. Choosing from a fixed set of three
    // and scoring by overlap means this is a no-op when the conventions already
    // agree, and it cannot scramble a grid that legitimately straddles the
    // dateline: it either improves the overlap or does nothing. A finer level takes level
    // 0's shift, so that its corners agree with level 0's.
    amrex::Real lon_shift = m_remap_lon_shift;
    if (lev == 0) {
        const MultiFab* remora_lon = nullptr;
        const MultiFab* remora_lat = nullptr;
        REMORAGetAtmosToOceanPsiLonLat(m_remora, &remora_lon, &remora_lat);
        AMREX_ALWAYS_ASSERT(remora_lon != nullptr);

        const Real erf_lo = erf_lon->min(0), erf_hi = erf_lon->max(0);
        const Real rem_lo = remora_lon->min(0), rem_hi = remora_lon->max(0);

        Real best_overlap = -1.0;
        for (const Real trial : {Real(-360.0), Real(0.0), Real(360.0)}) {
            const Real overlap = std::min(erf_hi + trial, rem_hi) - std::max(erf_lo + trial, rem_lo);
            if (overlap > best_overlap) { best_overlap = overlap; lon_shift = trial; }
        }

        if (lon_shift != 0.0) {
            amrex::Print() << "[driver] remap: shifting ERF longitudes by " << lon_shift
                           << " deg to match the REMORA convention (erf=[" << erf_lo << "," << erf_hi
                           << "] remora=[" << rem_lo << "," << rem_hi << "])\n";
        } else if (best_overlap <= 0.0) {
            amrex::Print() << "[driver] WARNING remap: ERF longitudes [" << erf_lo << "," << erf_hi
                           << "] and REMORA longitudes [" << rem_lo << "," << rem_hi
                           << "] do not overlap under any 360-degree shift. The two grids do not "
                           << "cover a common region; expect zero coverage below.\n";
        }
        m_remap_lon_shift = lon_shift;
    }

    const BoxArray& erf_cell_ba = erf_lon->boxArray();
    const DistributionMapping& erf_dm = erf_lon->DistributionMap();
    const BoxArray erf_node_ba = convert(erf_cell_ba, IntVect(1,1,0));

    // One ghost node so the ring extension (when enabled) has somewhere to write.
    // Setup only: the staging plans and the O2A weight build read it on the host.
    m_erf_node_coords = std::make_unique<MultiFab>(erf_node_ba, erf_dm, 2, IntVect(1,1,0), HostArenaInfo());
    m_erf_node_coords->setVal(0.0);

    // The level's domain: on a finer level the refined domain, which its boxes need not fill
    const Box cell_domain = (lev == 0) ? erf_cell_ba.minimalBox() : m_fine[lev].geom_atm.Domain();
    const Box node_domain = (lev == 0) ? erf_node_ba.minimalBox()
                                       : convert(cell_domain, IntVect(1,1,0));

    // Cell centers with one ghost ring: interior ghosts from neighbors, domain
    // ghosts extrapolated (ExtendCornerMeshOneRing is index-generic). On a finer level
    // the ghosts past the edge of its boxes are extrapolated too, which reads cells up to
    // three away.
    const IntVect ng = (lev == 0) ? IntVect(1,1,0) : IntVect(3,3,0);
    MultiFab centers(erf_cell_ba, erf_dm, 2, ng, HostArenaInfo());
    MultiFab::Copy(centers, *erf_lon, 0, 0, 1, 0);
    MultiFab::Copy(centers, *erf_lat, 0, 1, 1, 0);
    centers.FillBoundary();
    if (lev == 0) {
        ExtendCornerMeshOneRing(centers, cell_domain);
    } else {
        SeparateCentersAtDomainEdge(centers, erf_cell_ba, cell_domain,
                                    m_atm_refinement.ref_ratio[lev-1]);
        ExtrapolateCentersPastPatch(centers, erf_cell_ba);
    }

    RequireHostAccess("BuildERFCornerMesh", *m_erf_node_coords, centers);
    for (MFIter mfi(*m_erf_node_coords); mfi.isValid(); ++mfi) {
        const Box nbx = mfi.validbox();
        auto node = m_erf_node_coords->array(mfi);
        auto const& cc = centers.const_array(mfi);

        for (int j = nbx.smallEnd(1); j <= nbx.bigEnd(1); ++j) {
            for (int i = nbx.smallEnd(0); i <= nbx.bigEnd(0); ++i) {
                for (int c = 0; c < 2; ++c) {
                    node(i,j,0,c) = Real(0.25) * (cc(i-1,j-1,0,c) + cc(i,j-1,0,c) +
                                                  cc(i-1,j  ,0,c) + cc(i,j  ,0,c));
                }
                node(i,j,0,0) += lon_shift;
            }
        }
    }
    // Interior ghosts only: every valid node above is already correct, and the
    // ring extension needs somewhere outside the domain to write. Deliberately
    // not periodicity-aware, so this cannot depend on the driver slab geometry
    // agreeing with ERF's 2D BoxArray.
    m_erf_node_coords->FillBoundary();

    if (m_remap_extend_corner_ring) {
        ExtendCornerMeshOneRing(*m_erf_node_coords, node_domain);
    }

    // Land mask as Real so it rides the same staging machinery as the coords.
    // Default arena: the per-exchange diagnostics read it on the device, and
    // nothing reads it on the host (the staging plan copies it).
    m_erf_land_mask = std::make_unique<MultiFab>(erf_cell_ba, erf_dm, 1, 0);
    if (erf_is_land != nullptr) {
        amrex::Copy(*m_erf_land_mask, *erf_is_land, 0, 0, 1, 0);
    } else {
        m_erf_land_mask->setVal(0.0);   // no mask reported: treat everything as water
    }

    if (m_remap_verbose >= 1) {
        // The mesh is watertight by construction, so measure whether it sits
        // where the cells are: how far each cell's corner mean lies from the
        // cell center ERF reported. On a smooth grid that is a small curvature
        // term; a mesh misplaced by a staggering mistake shows up here as a
        // sizable fraction of a cell.
        Real max_offset = 0.0;
        MultiFab lon_copy, lat_copy;
        const MultiFab* erf_lon_host = HostView(erf_lon, lon_copy);
        const MultiFab* erf_lat_host = HostView(erf_lat, lat_copy);
        RequireHostAccess("BuildERFCornerMesh", *m_erf_node_coords, *erf_lon_host, *erf_lat_host);
        for (MFIter mfi(*m_erf_node_coords); mfi.isValid(); ++mfi) {
            // The node MultiFab's validbox is nodal; iterate its cells.
            const Box bx = amrex::enclosedCells(mfi.validbox()) & cell_domain;
            auto const& node = m_erf_node_coords->const_array(mfi);
            auto const& lon  = erf_lon_host->const_array(mfi);
            auto const& lat  = erf_lat_host->const_array(mfi);
            for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
                for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                    Real mean[2];
                    for (int c = 0; c < 2; ++c) {
                        mean[c] = Real(0.25) * (node(i,j,0,c) + node(i+1,j,0,c) +
                                                node(i,j+1,0,c) + node(i+1,j+1,0,c));
                    }
                    // Undo lon_shift so this measures placement, not the
                    // convention change.
                    const Real dx = (mean[0] - lon_shift) - lon(i,j,0);
                    const Real dy = mean[1] - lat(i,j,0);
                    max_offset = std::max(max_offset, std::sqrt(dx*dx + dy*dy));
                }
            }
        }
        ParallelDescriptor::ReduceRealMax(max_offset);
        amrex::Print() << "[driver] remap ERF corner mesh: nodes=" << node_domain
                       << " max corner-mean offset from cell centers=" << max_offset << " deg"
                       << " ring_extension=" << (m_remap_extend_corner_ring ? "on" : "off") << "\n";
    }
}

// Route the ERF corner mesh and land mask onto the REMORA layout.
//
// A shared MFIter is impossible here: mfi.index() is a global box index, so
// reading an ERF-layout MultiFab under a REMORA-layout MFIter requires identical
// BoxArray length and DistributionMapping, which two independently decomposed
// grids never have. So each REMORA box gets told which ERF index region its
// geographic footprint needs, and amrex::NonLocalBC moves exactly that.
//
// The per-box ERF region is derived from bounding boxes only, which is why this
// needs no coordinate data outside its own layout: each rank computes its own
// boxes' geographic bounds, those bounds are reduced to every rank (a few reals
// per box), and then every rank derives the same staging BoxArray. A BoxArray
// must be globally consistent, hence the reduction rather than a local
// computation.
void
CoasterMBContainer::BuildERFStagingPlan (const RemapLevel& level)
{
    using namespace amrex;

    m_staging_plan = std::make_unique<RemapStagingPlan>();
    RemapStagingPlan& plan = *m_staging_plan;

    const MultiFab& erf_node = *m_erf_node_coords;
    const BoxArray& erf_cell_ba = m_erf_land_mask->boxArray();
    plan.erf_cell_domain = erf_cell_ba.minimalBox();
    plan.erf_node_domain = erf_node.boxArray().minimalBox();
    plan.erf_domain_cells = static_cast<long long>(plan.erf_cell_domain.numPts());

    // ERF box bounds in the shared frame, reduced so every rank sees all boxes.
    const int n_erf_boxes = static_cast<int>(erf_cell_ba.size());
    Vector<Real> erf_lo(2 * n_erf_boxes,  std::numeric_limits<Real>::max());
    Vector<Real> erf_hi(2 * n_erf_boxes, -std::numeric_limits<Real>::max());
    RequireHostAccess("BuildERFStagingPlan", erf_node);
    for (MFIter mfi(erf_node); mfi.isValid(); ++mfi) {
        const int b = mfi.index();
        const Box nbx = mfi.validbox();
        auto const& node = erf_node.const_array(mfi);
        PlanarBBox bb;
        for (int j = nbx.smallEnd(1); j <= nbx.bigEnd(1); ++j) {
            for (int i = nbx.smallEnd(0); i <= nbx.bigEnd(0); ++i) {
                bb.include(node(i,j,0,0), node(i,j,0,1));
            }
        }
        erf_lo[2*b  ] = bb.xlo; erf_hi[2*b  ] = bb.xhi;
        erf_lo[2*b+1] = bb.ylo; erf_hi[2*b+1] = bb.yhi;
    }
    ParallelDescriptor::ReduceRealMin(erf_lo.dataPtr(), erf_lo.size());
    ParallelDescriptor::ReduceRealMax(erf_hi.dataPtr(), erf_hi.size());

    // REMORA box bounds, same treatment, on the rho layout every A2O lane uses.
    const MultiFab* remora_lon_dev = nullptr;
    const MultiFab* remora_lat_dev = nullptr;
    REMORAGetAtmosToOceanPsiLonLat(m_remora, &remora_lon_dev, &remora_lat_dev, level.lev_ocn);
    AMREX_ALWAYS_ASSERT(remora_lon_dev != nullptr && remora_lat_dev != nullptr);
    MultiFab lon_copy, lat_copy;
    const MultiFab* remora_lon = HostView(remora_lon_dev, lon_copy);
    const MultiFab* remora_lat = HostView(remora_lat_dev, lat_copy);

    AMREX_ALWAYS_ASSERT(level.weight_a2o != nullptr);
    const DistributionMapping& remora_dm = level.weight_a2o->DistributionMap();
    const int n_remora_boxes = static_cast<int>(level.weight_a2o->boxArray().size());
    Vector<Real> remora_lo(2 * n_remora_boxes,  std::numeric_limits<Real>::max());
    Vector<Real> remora_hi(2 * n_remora_boxes, -std::numeric_limits<Real>::max());
    RequireHostAccess("BuildERFStagingPlan", *remora_lon, *remora_lat);
    for (MFIter mfi(*remora_lon); mfi.isValid(); ++mfi) {
        const int b = mfi.index();
        // One extra node ring of margin around the box's rho cells. A finer level's boxes
        // take their own nodes only, as the ring past them need not be filled.
        const Box nbx = (level.lev_ocn == 0)
            ? grow(mfi.validbox(), IntVect(1,1,0)) & remora_lon->boxArray().minimalBox()
            : mfi.validbox();
        auto const& lon = remora_lon->const_array(mfi);
        auto const& lat = remora_lat->const_array(mfi);
        PlanarBBox bb;
        for (int j = nbx.smallEnd(1); j <= nbx.bigEnd(1); ++j) {
            for (int i = nbx.smallEnd(0); i <= nbx.bigEnd(0); ++i) {
                bb.include(lon(i,j,0), lat(i,j,0));
            }
        }
        remora_lo[2*b  ] = bb.xlo; remora_hi[2*b  ] = bb.xhi;
        remora_lo[2*b+1] = bb.ylo; remora_hi[2*b+1] = bb.yhi;
    }
    ParallelDescriptor::ReduceRealMin(remora_lo.dataPtr(), remora_lo.size());
    ParallelDescriptor::ReduceRealMax(remora_hi.dataPtr(), remora_hi.size());

    // Every rank now derives the same staging BoxArray.
    BoxList cell_bl, node_bl;
    for (int d = 0; d < n_remora_boxes; ++d) {
        PlanarBBox remora_bb;
        remora_bb.xlo = remora_lo[2*d  ]; remora_bb.xhi = remora_hi[2*d  ];
        remora_bb.ylo = remora_lo[2*d+1]; remora_bb.yhi = remora_hi[2*d+1];

        Box need;
        for (int s = 0; s < n_erf_boxes; ++s) {
            PlanarBBox erf_bb;
            erf_bb.xlo = erf_lo[2*s  ]; erf_bb.xhi = erf_hi[2*s  ];
            erf_bb.ylo = erf_lo[2*s+1]; erf_bb.yhi = erf_hi[2*s+1];
            if (!remora_bb.ok() || !erf_bb.ok() || !remora_bb.intersects(erf_bb)) { continue; }
            need = need.ok() ? minBox(need, erf_cell_ba[s]) : erf_cell_ba[s];
        }

        if (!need.ok()) {
            // No geographic overlap for this REMORA box. A BoxArray cannot hold
            // an empty box, so park a 1-cell placeholder inside the ERF domain;
            // its weights stay zero and the coverage diagnostic counts it.
            ++plan.empty_boxes;
            need = Box(plan.erf_cell_domain.smallEnd(), plan.erf_cell_domain.smallEnd());
        } else {
            need &= plan.erf_cell_domain;
        }

        plan.staged_cells += static_cast<long long>(need.numPts());
        plan.max_box_cells = std::max(plan.max_box_cells, static_cast<int>(need.numPts()));
        cell_bl.push_back(need);
        node_bl.push_back(convert(need, IntVect(1,1,0)));
    }

    plan.cell_ba = BoxArray(std::move(cell_bl));
    plan.node_ba = BoxArray(std::move(node_bl));

    // Staged copies live on the REMORA DistributionMapping, so box index d is
    // owned by the same rank that owns REMORA box d. The staging boxes overlap
    // where neighboring REMORA boxes need overlapping ERF regions; that is fine
    // for a copy, since MultiBlockCommMetaData::define builds tags per
    // destination box independently.
    // Read by the A2O weight build's host loops.
    plan.node_mf = std::make_unique<MultiFab>(plan.node_ba, remora_dm, 2, 0, HostArenaInfo());
    plan.land_mf = std::make_unique<MultiFab>(plan.cell_ba, remora_dm, 1, 0, HostArenaInfo());
    plan.node_mf->setVal(0.0);
    // A staged cell no ERF box of a finer level covers counts as land, so that neither
    // the overlap loop nor the donor search takes it
    plan.land_mf->setVal((level.lev_atm == 0) ? 0.0 : 1.0);

    // Identity index mapping: the staging BoxArrays are already expressed in ERF
    // index space, so no shift or permutation is needed.
    NonLocalBC::MultiBlockIndexMapping dtos;
    dtos.permutation = IntVect(AMREX_D_DECL(0,1,2));
    dtos.sign        = IntVect(AMREX_D_DECL(1,1,1));
    dtos.offset      = IntVect(AMREX_D_DECL(0,0,0));

    plan.node_cmd = std::make_unique<NonLocalBC::MultiBlockCommMetaData>(
        plan.node_ba, remora_dm, plan.erf_node_domain,
        erf_node.boxArray(), erf_node.DistributionMap(), IntVect(0), dtos);
    plan.cell_cmd = std::make_unique<NonLocalBC::MultiBlockCommMetaData>(
        plan.cell_ba, remora_dm, plan.erf_cell_domain,
        erf_cell_ba, m_erf_land_mask->DistributionMap(), IntVect(0), dtos);

    NonLocalBC::ParallelCopy(*plan.node_mf, erf_node, *plan.node_cmd, 0, 0, 2, dtos);
    NonLocalBC::ParallelCopy(*plan.land_mf, *m_erf_land_mask, *plan.cell_cmd, 0, 0, 1, dtos);
    if (level.lev_atm > 0) {
        MultiFab ones(erf_cell_ba, m_erf_land_mask->DistributionMap(), 1, 0);
        ones.setVal(1.0);
        plan.covered_mf = std::make_unique<MultiFab>(plan.cell_ba, remora_dm, 1, 0, HostArenaInfo());
        plan.covered_mf->setVal(0.0);
        NonLocalBC::ParallelCopy(*plan.covered_mf, ones, *plan.cell_cmd, 0, 0, 1, dtos);
    }

    if (m_remap_verbose >= 1) {
        amrex::Print() << "[driver] remap staging plan: remora_boxes=" << n_remora_boxes
                       << " erf_boxes=" << n_erf_boxes
                       << " staged_cells=" << plan.staged_cells
                       << " (erf domain " << plan.erf_domain_cells << ")"
                       << " max_box_cells=" << plan.max_box_cells
                       << " remora_boxes_without_overlap=" << plan.empty_boxes << "\n";
    }
    if (m_remap_verbose >= 2) {
        for (int d = 0; d < n_remora_boxes; ++d) {
            amrex::Print() << "[driver] remap staging box " << d
                           << " bbox=[(" << remora_lo[2*d] << ", "
                           << remora_lo[2*d+1] << "), ("
                           << remora_hi[2*d] << ", "
                           << remora_hi[2*d+1] << ")]\n";
        }
    }
}

// Route the REMORA psi corner mesh and rho wet mask onto the ERF layout.
//
// This mirrors BuildERFStagingPlan() with the source and destination reversed:
// each ERF box gets told which REMORA rho-cell index region its geographic
// footprint needs, and amrex::NonLocalBC moves that region onto the ERF
// DistributionMapping. Only the rho mask is staged.
void
CoasterMBContainer::BuildREMORAStagingPlan (const RemapLevel& level)
{
    using namespace amrex;

    m_remora_staging_plan = std::make_unique<REMORAStagingPlan>();
    REMORAStagingPlan& plan = *m_remora_staging_plan;

    const MultiFab* remora_lon = nullptr;
    const MultiFab* remora_lat = nullptr;
    REMORAGetAtmosToOceanPsiLonLat(m_remora, &remora_lon, &remora_lat, level.lev_ocn);
    AMREX_ALWAYS_ASSERT(remora_lon != nullptr && remora_lat != nullptr);

    const MultiFab* remora_mskr = level.remora_mskr;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        remora_mskr != nullptr,
        "BuildREMORAStagingPlan requires REMORA's rho wet mask for spherical O2A SST remap.");

    const BoxArray& remora_cell_ba = remora_mskr->boxArray();
    const BoxArray remora_node_ba = convert(remora_cell_ba, IntVect(1,1,0));
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        remora_lon->boxArray() == remora_node_ba,
        "BuildREMORAStagingPlan requires REMORA psi coordinates to be nodal rho boxes.");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        remora_lat->boxArray() == remora_lon->boxArray(),
        "BuildREMORAStagingPlan requires REMORA lon_psi and lat_psi to share box indexing.");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        remora_lat->DistributionMap().ProcessorMap() == remora_lon->DistributionMap().ProcessorMap(),
        "BuildREMORAStagingPlan requires REMORA lon_psi and lat_psi to share a DistributionMapping.");

    const MultiFab& erf_node = *m_erf_node_coords;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        level.weight_o2a != nullptr,
        "BuildREMORAStagingPlan requires the ERF-layout O2A SST weights to be allocated.");
    const BoxArray& erf_cell_ba = level.weight_o2a->boxArray();
    const DistributionMapping& erf_dm = level.weight_o2a->DistributionMap();
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        erf_node.boxArray() == convert(erf_cell_ba, IntVect(1,1,0)),
        "BuildREMORAStagingPlan requires ERF corner coordinates to be nodal O2A weight boxes.");

    plan.remora_cell_domain = remora_cell_ba.minimalBox();
    plan.remora_node_domain = remora_lon->boxArray().minimalBox();
    plan.remora_domain_cells = static_cast<long long>(plan.remora_cell_domain.numPts());

    // REMORA box bounds in the shared frame, reduced so every rank sees all
    // source boxes. REMORA lon_psi/lat_psi are already psi-point cell corners,
    // so unlike the ERF mesh construction there is no averaging step here.
    const int n_remora_boxes = static_cast<int>(remora_cell_ba.size());
    Vector<Real> remora_lo(2 * n_remora_boxes,  std::numeric_limits<Real>::max());
    Vector<Real> remora_hi(2 * n_remora_boxes, -std::numeric_limits<Real>::max());
    MultiFab lon_copy, lat_copy;
    const MultiFab* remora_lon_host = HostView(remora_lon, lon_copy);
    const MultiFab* remora_lat_host = HostView(remora_lat, lat_copy);
    RequireHostAccess("BuildREMORAStagingPlan", *remora_lon_host, *remora_lat_host);
    for (MFIter mfi(*remora_lon_host); mfi.isValid(); ++mfi) {
        const int b = mfi.index();
        const Box nbx = mfi.validbox();
        auto const& lon = remora_lon_host->const_array(mfi);
        auto const& lat = remora_lat_host->const_array(mfi);
        PlanarBBox bb;
        for (int j = nbx.smallEnd(1); j <= nbx.bigEnd(1); ++j) {
            for (int i = nbx.smallEnd(0); i <= nbx.bigEnd(0); ++i) {
                bb.include(lon(i,j,0), lat(i,j,0));
            }
        }
        remora_lo[2*b  ] = bb.xlo; remora_hi[2*b  ] = bb.xhi;
        remora_lo[2*b+1] = bb.ylo; remora_hi[2*b+1] = bb.yhi;
    }
    ParallelDescriptor::ReduceRealMin(remora_lo.dataPtr(), remora_lo.size());
    ParallelDescriptor::ReduceRealMax(remora_hi.dataPtr(), remora_hi.size());

    // ERF box bounds, same treatment. The destination is SST on ERF cells, so
    // the cell footprint from the nodal corner mesh is sufficient.
    const int n_erf_boxes = static_cast<int>(erf_cell_ba.size());
    Vector<Real> erf_lo(2 * n_erf_boxes,  std::numeric_limits<Real>::max());
    Vector<Real> erf_hi(2 * n_erf_boxes, -std::numeric_limits<Real>::max());
    RequireHostAccess("BuildREMORAStagingPlan", erf_node);
    for (MFIter mfi(erf_node); mfi.isValid(); ++mfi) {
        const int b = mfi.index();
        const Box nbx = mfi.validbox();
        auto const& node = erf_node.const_array(mfi);
        PlanarBBox bb;
        for (int j = nbx.smallEnd(1); j <= nbx.bigEnd(1); ++j) {
            for (int i = nbx.smallEnd(0); i <= nbx.bigEnd(0); ++i) {
                bb.include(node(i,j,0,0), node(i,j,0,1));
            }
        }
        erf_lo[2*b  ] = bb.xlo; erf_hi[2*b  ] = bb.xhi;
        erf_lo[2*b+1] = bb.ylo; erf_hi[2*b+1] = bb.yhi;
    }
    ParallelDescriptor::ReduceRealMin(erf_lo.dataPtr(), erf_lo.size());
    ParallelDescriptor::ReduceRealMax(erf_hi.dataPtr(), erf_hi.size());

    // Every rank now derives the same staging BoxArray.
    BoxList cell_bl, node_bl;
    for (int d = 0; d < n_erf_boxes; ++d) {
        PlanarBBox erf_bb;
        erf_bb.xlo = erf_lo[2*d  ]; erf_bb.xhi = erf_hi[2*d  ];
        erf_bb.ylo = erf_lo[2*d+1]; erf_bb.yhi = erf_hi[2*d+1];

        Box need;
        for (int s = 0; s < n_remora_boxes; ++s) {
            PlanarBBox remora_bb;
            remora_bb.xlo = remora_lo[2*s  ]; remora_bb.xhi = remora_hi[2*s  ];
            remora_bb.ylo = remora_lo[2*s+1]; remora_bb.yhi = remora_hi[2*s+1];
            if (!erf_bb.ok() || !remora_bb.ok() || !erf_bb.intersects(remora_bb)) { continue; }
            need = need.ok() ? minBox(need, remora_cell_ba[s]) : remora_cell_ba[s];
        }

        if (!need.ok()) {
            // No geographic overlap for this ERF box. A BoxArray cannot hold an
            // empty box, so park a 1-cell placeholder inside the REMORA domain;
            // the later O2A weight loop will leave coverage empty for it.
            ++plan.empty_boxes;
            need = Box(plan.remora_cell_domain.smallEnd(), plan.remora_cell_domain.smallEnd());
        } else {
            need &= plan.remora_cell_domain;
        }

        plan.staged_cells += static_cast<long long>(need.numPts());
        plan.max_box_cells = std::max(plan.max_box_cells, static_cast<int>(need.numPts()));
        cell_bl.push_back(need);
        node_bl.push_back(convert(need, IntVect(1,1,0)));
    }

    plan.cell_ba = BoxArray(std::move(cell_bl));
    plan.node_ba = BoxArray(std::move(node_bl));

    // Staged copies live on the ERF DistributionMapping, so box index d is
    // owned by the same rank that owns ERF/O2A box d. The staging boxes overlap
    // where neighboring ERF boxes need overlapping REMORA regions; that is fine
    // for a copy, since MultiBlockCommMetaData::define builds tags per
    // destination box independently.
    // Read by the O2A weight build's host loops.
    plan.node_mf = std::make_unique<MultiFab>(plan.node_ba, erf_dm, 2, 0, HostArenaInfo());
    plan.wet_mf = std::make_unique<MultiFab>(plan.cell_ba, erf_dm, 1, 0, HostArenaInfo());
    plan.node_mf->setVal(0.0);
    plan.wet_mf->setVal(0.0);

    // Identity index mapping: the staging BoxArrays are already expressed in
    // REMORA index space, so no shift or permutation is needed.
    NonLocalBC::MultiBlockIndexMapping dtos;
    dtos.permutation = IntVect(AMREX_D_DECL(0,1,2));
    dtos.sign        = IntVect(AMREX_D_DECL(1,1,1));
    dtos.offset      = IntVect(AMREX_D_DECL(0,0,0));

    plan.node_cmd = std::make_unique<NonLocalBC::MultiBlockCommMetaData>(
        plan.node_ba, erf_dm, plan.remora_node_domain,
        remora_lon->boxArray(), remora_lon->DistributionMap(), IntVect(0), dtos);
    plan.cell_cmd = std::make_unique<NonLocalBC::MultiBlockCommMetaData>(
        plan.cell_ba, erf_dm, plan.remora_cell_domain,
        remora_cell_ba, remora_mskr->DistributionMap(), IntVect(0), dtos);

    NonLocalBC::ParallelCopy(*plan.node_mf, *remora_lon, *plan.node_cmd, 0, 0, 1, dtos);
    NonLocalBC::ParallelCopy(*plan.node_mf, *remora_lat, *plan.node_cmd, 0, 1, 1, dtos);
    NonLocalBC::ParallelCopy(*plan.wet_mf, *remora_mskr, *plan.cell_cmd, 0, 0, 1, dtos);
    if (level.lev_ocn > 0) {
        MultiFab ones(remora_cell_ba, remora_mskr->DistributionMap(), 1, 0);
        ones.setVal(1.0);
        plan.covered_mf = std::make_unique<MultiFab>(plan.cell_ba, erf_dm, 1, 0, HostArenaInfo());
        plan.covered_mf->setVal(0.0);
        NonLocalBC::ParallelCopy(*plan.covered_mf, ones, *plan.cell_cmd, 0, 0, 1, dtos);
    }

    if (m_remap_verbose >= 1) {
        amrex::Print() << "[driver] O2A remap staging plan: erf_boxes=" << n_erf_boxes
                       << " remora_boxes=" << n_remora_boxes
                       << " staged_cells=" << plan.staged_cells
                       << " (remora domain " << plan.remora_domain_cells << ")"
                       << " max_box_cells=" << plan.max_box_cells
                       << " erf_boxes_without_overlap=" << plan.empty_boxes << "\n";
    }
}

CoasterMBContainer::RemapLevel
CoasterMBContainer::Level0Remap () const
{
    RemapLevel L;
    L.geom_atm = m_geom;
    L.geom_ocn = m_geom_ocn;
    L.atm_rb = m_atm_rb;
    L.ocn_rb = m_ocn_rb;
    L.atm_n_cell = m_atm_n_cell;
    L.ocn_n_cell = m_ocn_n_cell;
    L.weight_a2o = m_weight_a2o_mf.get();
    L.index_a2o = m_index_a2o_mf.get();
    L.weight_o2a = m_weight_o2a_mf.get();
    L.index_o2a = m_index_o2a_mf.get();
    L.valid_o2a = m_valid_o2a_mf.get();
    if (m_remora != nullptr) { REMORAGetMasks(m_remora, &L.remora_mskr, nullptr, nullptr); }
    if (m_erf != nullptr) { ERFGetLandMask(m_erf, &L.erf_land); }
    return L;
}

void
CoasterMBContainer::BuildAtmosToOceanWeights (const RemapLevel& level)
{
    using namespace amrex;

    // Everything read from REMORA below goes through a host view: the loops that
    // read it run on the host.
    const MultiFab* remora_lon_dev = nullptr;
    const MultiFab* remora_lat_dev = nullptr;
    if (m_remap_spherical) {
        REMORAGetAtmosToOceanPsiLonLat(m_remora, &remora_lon_dev, &remora_lat_dev, level.lev_ocn);
    }
    MultiFab lon_copy, lat_copy;
    const MultiFab* remora_lon = HostView(remora_lon_dev, lon_copy);
    const MultiFab* remora_lat = HostView(remora_lat_dev, lat_copy);

    // REMORA wet/dry masks, so coverage can be reported over the cells that carry
    // ocean rather than over land the atmosphere grid was never going to force.
    const MultiFab* remora_mskr_dev = level.remora_mskr;
    MultiFab mskr_copy;
    const MultiFab* remora_mskr = HostView(remora_mskr_dev, mskr_copy);

    // One set of cell -> rho weights serves every A2O lane: vectors cross as
    // eastward/northward components at cell centers, like the scalars.
    const char* const label = "A2O rho";

    // Stencil-capacity accounting: a destination cell that overlaps more than
    // MAX_STENCIL_SIZE source cells keeps the largest-area overlaps and reports
    // the shortfall. Aborting here would kill a run mid-init over a geometry
    // detail; SCRIP itself has no fixed per-cell cap.
    int max_stencil_used = 0;
    amrex::Long dropped_overlaps = 0;
    amrex::Long donor_filled = 0;
    Vector<int> candidates;
    Vector<std::pair<Real,IntVect>> overlaps;
    // Wet cells that need a coawst donor, filled by the main loop and resolved
    // after it.
    Vector<DonorQuery> donor_queries;

    MultiFab* weight_mf = level.weight_a2o;
    iMultiFab* index_mf = level.index_a2o;
    if (!weight_mf || !index_mf) { return; }

    // Allocate the donor-fill flag array only when the donor search can
    // actually run. Under the default driver.remap_donor_fill=withhold, or in
    // the cartesian frame, nothing ever writes it. A null array here is
    // therefore normal, not a failure, and must NOT skip the build the way
    // a missing weight or index array would -- the remap itself is unaffected.
    // NormalizeWeightsAndCheckConservation already treats a null donor_fill as
    // "this direction cannot donor-fill" and omits the donor_filled= field,
    // which is exactly right here; ResolveDonorFillMode has already reported
    // the mode, so the reader is not left guessing why it is absent.
    //
    // Level 0 only: on a finer level a cell over ERF land alone keeps the value filled
    // from the level below, which level 0's donors already reached.
    const bool donor_fill_can_run =
        (m_remap_donor_fill_mode == DonorFillMode::Coawst) && m_remap_spherical &&
        level.lev_ocn == 0;
    if (donor_fill_can_run && !m_donor_fill_a2o_mf) {
        m_donor_fill_a2o_mf = std::make_unique<iMultiFab>(
            weight_mf->boxArray(), weight_mf->DistributionMap(), 1, 0, HostArenaInfo());
    }
    iMultiFab* donor_fill_mf = donor_fill_can_run ? m_donor_fill_a2o_mf.get() : nullptr;

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        weight_mf->boxArray().ixType().cellCentered(),
        "BuildRemapWeights: A2O weight MultiFab must be cell-centered (REMORA rho points).");

    weight_mf->setVal(0.0);
    index_mf->setVal(-1);
    if (donor_fill_mf) { donor_fill_mf->setVal(0); }

    // Index space the source cells live in: the ERF level-0 domain. The donor
    // search keys its tie-break on global IDs over it and decodes the winning
    // ID back to (i,j). Empty in the cartesian frame, where there is no
    // staging plan and no donor search.
    const Box donor_src_domain =
        m_remap_spherical ? m_staging_plan->erf_cell_domain : Box();
    // The wet mask must sit on the destination stagger (rho), or
    // const_array() would be reading a differently shaped array.
    const MultiFab* dst_mask = remora_mskr;
    if (dst_mask == nullptr) {
        if (donor_fill_can_run && ParallelDescriptor::IOProcessor()) {
            amrex::Print() << "[driver] WARNING remap (" << label
                           << "): REMORA supplied no mskr wet mask. Donor fill is inactive; wet cells "
                           << "without usable source overlap will take the same per-lane "
                           << "fallback they would under driver.remap_donor_fill=withhold.\n";
        }
    } else if (dst_mask->boxArray().ixType() != weight_mf->boxArray().ixType()) {
        if (donor_fill_can_run && ParallelDescriptor::IOProcessor()) {
            amrex::Print() << "[driver] WARNING remap (" << label << "): REMORA mskr wet mask ixType="
                           << dst_mask->boxArray().ixType().toIntVect()
                           << " does not match expected ixType="
                           << weight_mf->boxArray().ixType().toIntVect()
                           << ". Donor fill is inactive; wet cells without "
                           << "usable source overlap will take the same per-lane fallback "
                           << "they would under driver.remap_donor_fill=withhold.\n";
        }
        dst_mask = nullptr;   // stagger mismatch: report unmasked rather than lie
    }

    MultiFab* cover_mf = level.cover_a2o;
    if (cover_mf) { cover_mf->setVal(0.0); }

    RequireHostAccess("BuildAtmosToOceanWeights", *weight_mf, *index_mf);
    RequireHostAccessIfPresent("BuildAtmosToOceanWeights", cover_mf);
    RequireHostAccessIfPresent("BuildAtmosToOceanWeights", donor_fill_mf, dst_mask);
    if (m_remap_spherical) {
        RequireHostAccess("BuildAtmosToOceanWeights", *remora_lon, *remora_lat,
                          *m_staging_plan->node_mf, *m_staging_plan->land_mf);
    }
    for (MFIter mfi(*weight_mf); mfi.isValid(); ++mfi) {
        Box bx = mfi.validbox();
        auto weight_arr = weight_mf->array(mfi);
        auto index_arr = index_mf->array(mfi);
        auto cover_arr = cover_mf ? cover_mf->array(mfi) : Array4<Real>{};
        // Null under withhold / cartesian; the donor search that writes it is
        // gated on exactly the condition that allocated it, so an empty Array4
        // here is never dereferenced.
        auto donor_fill_arr = donor_fill_mf ? donor_fill_mf->array(mfi)
                                            : amrex::Array4<int>{};

        // Spherical frame: REMORA corners from its psi lon/lat, and ERF
        // corners from the staged mesh. All of these arrays are on the REMORA
        // DistributionMapping, so one MFIter index is valid for all of them.
        SourceSearchGrid search;
        Array4<const Real> erf_node{};
        Array4<const Real> erf_land{};
        if (m_remap_spherical) {
            erf_node = m_staging_plan->node_mf->const_array(mfi);
            erf_land = m_staging_plan->land_mf->const_array(mfi);
            const Box erf_staged_box = m_staging_plan->land_mf->boxArray()[mfi.index()];
            const MultiFab* covered = m_staging_plan->covered_mf.get();
            search.define(erf_staged_box, Array4<const Real>(erf_node, 0),
                          Array4<const Real>(erf_node, 1), m_remap_bin_cells,
                          covered ? covered->const_array(mfi) : Array4<const Real>{});
        }
        // REMORA rho wet/dry mask, used to decide which empty destination
        // cells deserve a donor search.
        const Array4<const Real> wet_arr =
            (dst_mask != nullptr) ? dst_mask->const_array(mfi) : Array4<const Real>{};
        const Array4<const Real> remora_lon_arr =
            m_remap_spherical ? remora_lon->const_array(mfi) : Array4<const Real>{};
        const Array4<const Real> remora_lat_arr =
            m_remap_spherical ? remora_lat->const_array(mfi) : Array4<const Real>{};

        for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
            for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                Vector<Point2D> remora_poly;

                if (m_remap_spherical) {
                    remora_poly = ExtractCellQuadFromCoords(i, j, remora_lon_arr, remora_lat_arr);
                } else {
                    RealBox bounds = CellBoundsFromGeom(level.geom_ocn, i, j);
                    remora_poly = {
                        {bounds.lo(0), bounds.lo(1)},
                        {bounds.hi(0), bounds.lo(1)},
                        {bounds.hi(0), bounds.hi(1)},
                        {bounds.lo(0), bounds.hi(1)}
                    };
                }

                // Areas are planar in whatever frame is active. In the
                // spherical frame that means degrees squared, not true
                // spherical area as SCRIP computes: the cos(latitude) factor
                // cancels to first order because only the ratio
                // intersect/destination is used, and the residual bias across
                // one ~2 km cell is far below the interpolation error. Revisit
                // if this is ever used at basin-scale cell sizes.
                Real remora_area = PolygonArea(remora_poly);
                if (remora_area <= 0.0) continue;

                const PlanarBBox remora_bbox = BBoxOfPolygon(remora_poly);

                overlaps.clear();
                // Area under ERF cells of the level, land included. Land is clipped only
                // where the covered fraction is wanted.
                Real geometric_area = 0.0;
                if (m_remap_spherical) {
                    search.query(remora_bbox, candidates);
                    for (const int item : candidates) {
                        const IntVect erf_ij = search.itemIndex(item);
                        const int erf_i = erf_ij[0], erf_j = erf_ij[1];
                        // Skip land ERF cells so atmospheric land fluxes
                        // cannot bleed into coastal ocean cells via the
                        // remap stencil.
                        const bool is_land = (erf_land(erf_i, erf_j, 0) >= Real(0.5));
                        if (is_land && !cover_mf) { continue; }

                        const Vector<Point2D> erf_poly =
                            ExtractCellQuadFromCoords(erf_i, erf_j,
                                                      Array4<const Real>(erf_node, 0),
                                                      Array4<const Real>(erf_node, 1));
                        const Real area = ClippedArea(remora_poly, erf_poly);
                        if (area <= 0.0) { continue; }
                        geometric_area += area;
                        if (!is_land) { overlaps.emplace_back(area, erf_ij); }
                    }
                } else {
                    // Cartesian frame: both sides are uniform in the shared
                    // driver RealBox, so the candidate window comes straight
                    // from an affine index estimate plus a distortion pad.
                    const RealBox& atm_rb = level.atm_rb;
                    const Vector<int>& atm_n_cell = level.atm_n_cell;
                    Box erf_candidate_box = level.geom_atm.Domain();
                    int erf_i_lo = std::floor((remora_bbox.xlo - atm_rb.lo(0)) / (atm_rb.hi(0) - atm_rb.lo(0)) * atm_n_cell[0]);
                    int erf_i_hi = std::ceil((remora_bbox.xhi - atm_rb.lo(0)) / (atm_rb.hi(0) - atm_rb.lo(0)) * atm_n_cell[0]);
                    int erf_j_lo = std::floor((remora_bbox.ylo - atm_rb.lo(1)) / (atm_rb.hi(1) - atm_rb.lo(1)) * atm_n_cell[1]);
                    int erf_j_hi = std::ceil((remora_bbox.yhi - atm_rb.lo(1)) / (atm_rb.hi(1) - atm_rb.lo(1)) * atm_n_cell[1]);

                    erf_i_lo = std::max(erf_candidate_box.smallEnd(0), erf_i_lo - 2);
                    erf_i_hi = std::min(erf_candidate_box.bigEnd(0), erf_i_hi + 2);
                    erf_j_lo = std::max(erf_candidate_box.smallEnd(1), erf_j_lo - 2);
                    erf_j_hi = std::min(erf_candidate_box.bigEnd(1), erf_j_hi + 2);

                    for (int erf_j = erf_j_lo; erf_j <= erf_j_hi; ++erf_j) {
                        for (int erf_i = erf_i_lo; erf_i <= erf_i_hi; ++erf_i) {
                            // On a finer level, only ERF's own cells there
                            if (!level.atm_cells.empty() &&
                                !level.atm_cells.contains(IntVect(erf_i, erf_j, 0))) { continue; }
                            RealBox erf_bounds = CellBoundsFromGeom(level.geom_atm, erf_i, erf_j);
                            const Vector<Point2D> erf_poly = {
                                {erf_bounds.lo(0), erf_bounds.lo(1)},
                                {erf_bounds.hi(0), erf_bounds.lo(1)},
                                {erf_bounds.hi(0), erf_bounds.hi(1)},
                                {erf_bounds.lo(0), erf_bounds.hi(1)}
                            };
                            const Real area = ClippedArea(remora_poly, erf_poly);
                            if (area > 0.0) {
                                geometric_area += area;
                                overlaps.emplace_back(area, IntVect(erf_i, erf_j, 0));
                            }
                        }
                    }
                }

                // Land counts as covered, so only cells at the edge of ERF's patch are
                // partly covered. A cell over land alone has no remapped value and stays at 0.
                if (cover_mf && !overlaps.empty()) {
                    cover_arr(i, j, 0) = std::min(geometric_area / remora_area, Real(1.0));
                }

                // Nearest-valid-donor fill, ported from COAWST's check_weights
                // (Lib/SCRIP_COAWST/scrip.f:343). A wet destination cell that
                // overlaps the source grid, but only where the source is land,
                // gets no stencil from the clip above. COAWST detects exactly
                // this case as (dst_mask_unlim - dst_mask) == 1 and hands the
                // cell the nearest valid donor rather than leaving it empty.
                // A wet cell that overlaps no source cell at all lies beyond
                // the atmosphere's footprint and is not a donor case: it keeps
                // the per-lane fallback, as under withhold.
                //
                // Only wet holes are searched. Dry holes are both uninteresting
                // and numerous (they are the land-shadowed majority), and
                // scanning for them would cost orders of magnitude more.
                //
                // Off by default (driver.remap_donor_fill=withhold), because no
                // production coupler donor-fills an unmapped cell and because the
                // graft is not conservative -- ESMF refuses to combine
                // extrapolation with conservative regridding for exactly this
                // reason. See ResolveDonorFillMode() for the full argument and
                // for the warning the coawst mode prints. Under withhold this
                // block is simply not entered: `overlaps` stays empty, the
                // `continue` below leaves the -1 index sentinel and zero weights
                // in place, NormalizeWeightsAndCheckConservation counts the cell
                // uncovered, and ApplyConservativeRemap assigns that lane's
                // fallback. Nothing else is bypassed.
                //
                // Here the cell is only recorded. The donor itself is found
                // after this loop by a search over the whole ERF domain, which
                // needs every rank's queries at once.
                if (donor_fill_can_run && overlaps.empty() && wet_arr &&
                    wet_arr(i,j,0) > Real(0.5)) {
                    // The staged region holds every ERF cell that overlaps this
                    // destination cell, under any decomposition: the cell lies
                    // inside its box's grown footprint, and the staging plan
                    // stages every ERF box whose bounds meet that footprint. So
                    // the answer below is the same for every layout. Water
                    // candidates were already clipped above and gave no area.
                    bool overlaps_source_land = false;
                    for (const int item : candidates) {
                        const IntVect erf_ij = search.itemIndex(item);
                        if (erf_land(erf_ij[0], erf_ij[1], 0) < Real(0.5)) { continue; }
                        const Vector<Point2D> erf_poly =
                            ExtractCellQuadFromCoords(erf_ij[0], erf_ij[1],
                                                      Array4<const Real>(erf_node, 0),
                                                      Array4<const Real>(erf_node, 1));
                        if (ClippedArea(remora_poly, erf_poly) > 0.0) {
                            overlaps_source_land = true;
                            break;
                        }
                    }
                    if (overlaps_source_land) {
                        DonorQuery query;
                        query.box = mfi.index();
                        query.i = i;
                        query.j = j;
                        for (const auto& p : remora_poly) { query.x += p.x; query.y += p.y; }
                        query.x /= static_cast<Real>(remora_poly.size());
                        query.y /= static_cast<Real>(remora_poly.size());
                        // Longitude degrees are shorter than latitude degrees
                        // away from the equator; without this the nearest donor
                        // would be biased along the meridian.
                        query.cos_lat = std::max(std::cos(query.y * Real(M_PI) / Real(180.0)),
                                                 Real(1.0e-6));
                        donor_queries.push_back(query);
                    }
                }

                if (overlaps.empty()) { continue; }

                max_stencil_used = std::max(max_stencil_used, static_cast<int>(overlaps.size()));
                if (static_cast<int>(overlaps.size()) > MAX_STENCIL_SIZE) {
                    dropped_overlaps += static_cast<amrex::Long>(overlaps.size()) - MAX_STENCIL_SIZE;
                    std::partial_sort(overlaps.begin(), overlaps.begin() + MAX_STENCIL_SIZE,
                                      overlaps.end(),
                                      [] (const std::pair<Real,IntVect>& a,
                                          const std::pair<Real,IntVect>& b) {
                                          return a.first > b.first;
                                      });
                    overlaps.resize(MAX_STENCIL_SIZE);
                }

                for (int m = 0; m < static_cast<int>(overlaps.size()); ++m) {
                    weight_arr(i, j, 0, m) = overlaps[m].first / remora_area;
                    index_arr(i, j, 0, m * 3    ) = overlaps[m].second[0];
                    index_arr(i, j, 0, m * 3 + 1) = overlaps[m].second[1];
                    index_arr(i, j, 0, m * 3 + 2) = 0;
                }
            }
        }
    }

    if (donor_fill_can_run) {
        // Collective, so every rank calls it whether or not it has queries.
        MultiFab land_copy;
        const MultiFab* erf_land_host = HostView(m_erf_land_mask.get(), land_copy);
        FindNearestWetSources(donor_queries, *m_erf_node_coords, *erf_land_host,
                              donor_src_domain);

        // Queries were recorded in MFIter order, so they come back grouped by
        // box in the same order this loop visits the boxes.
        std::size_t q = 0;
        for (MFIter mfi(*weight_mf); mfi.isValid(); ++mfi) {
            auto weight_arr = weight_mf->array(mfi);
            auto index_arr = index_mf->array(mfi);
            auto donor_fill_arr = donor_fill_mf->array(mfi);
            for (; q < donor_queries.size() && donor_queries[q].box == mfi.index(); ++q) {
                const DonorQuery& query = donor_queries[q];
                if (query.gid < 0) { continue; }   // no non-land ERF cell at all

                // Acceptance radius, measured against the diagonal of the
                // donor's own control volume in the same
                // cos(latitude)-corrected metric the search used.
                //
                // This is a heuristic and a deliberate departure from
                // precedent: no production coupler bounds a nearest-source fill
                // by distance. ESMF's NEAREST_STOD is explicitly unbounded, and
                // creep fill bounds by iteration count instead. The default of
                // 3 diagonals is uncalibrated. A rejected cell takes the same
                // per-lane ERF-side fallback it would under withhold; there is
                // no third outcome.
                const Real r = m_remap_donor_max_diagonals;
                if (query.d2 > r * r * query.diag2) { continue; }

                const int len0 = donor_src_domain.length(0);
                const int si = donor_src_domain.smallEnd(0) + static_cast<int>(query.gid % len0);
                const int sj = donor_src_domain.smallEnd(1) + static_cast<int>(query.gid / len0);

                // Full weight to the donor: the cell takes the donor's value
                // exactly.
                weight_arr(query.i, query.j, 0, 0) = Real(1.0);
                index_arr(query.i, query.j, 0, 0) = si;
                index_arr(query.i, query.j, 0, 1) = sj;
                index_arr(query.i, query.j, 0, 2) = 0;
                max_stencil_used = std::max(max_stencil_used, 1);
                ++donor_filled;
                // Mark the cell so the coverage report can separate it from a
                // genuinely covered one. donor_filled counts the same event as
                // a raw per-box tally for the one-line summary; the flag is
                // de-duplicated across box seams downstream.
                donor_fill_arr(query.i, query.j, 0) = 1;
            }
        }
        AMREX_ALWAYS_ASSERT(q == donor_queries.size());
    }

    NormalizeWeightsAndCheckConservation(*weight_mf, *index_mf, dst_mask,
                                         donor_fill_mf, label, cover_mf != nullptr);

    ParallelDescriptor::ReduceIntMax(max_stencil_used);
    ParallelDescriptor::ReduceLongSum(dropped_overlaps);
    ParallelDescriptor::ReduceLongSum(donor_filled);
    if (donor_filled > 0) {
        amrex::Print() << "[driver] remap: " << donor_filled
                       << " wet destination cells had no valid source overlap and were filled from "
                       << "their nearest non-land source cell (COAWST check_weights behavior). "
                       << "These carry a neighbor's atmospheric state rather than their own.\n";
    }
    if (dropped_overlaps > 0) {
        amrex::Print() << "[driver] WARNING BuildRemapWeights: " << dropped_overlaps
                       << " source overlaps dropped because a destination cell exceeded "
                       << "MAX_STENCIL_SIZE=" << MAX_STENCIL_SIZE
                       << " (max overlaps seen = " << max_stencil_used
                       << "); weights renormalized over the largest-area overlaps kept.\n";
    } else if (m_remap_verbose >= 1) {
        amrex::Print() << "[driver] remap stencils: max overlaps per destination cell = "
                       << max_stencil_used << " of " << MAX_STENCIL_SIZE << "\n";
    }
}

void
CoasterMBContainer::BuildOceanToAtmosWeights (const RemapLevel& level)
{
    using namespace amrex;

    // Reset and compute O2A weight and index caches if active
    MultiFab* weight_o2a = level.weight_o2a;
    iMultiFab* index_o2a = level.index_o2a;
    iMultiFab* valid_o2a = level.valid_o2a;
    if (m_use_two_way_coupling && weight_o2a && index_o2a) {
        weight_o2a->setVal(0.0);
        index_o2a->setVal(-1);
        valid_o2a->setVal(0);
        MultiFab* cover_mf = level.cover_o2a;
        if (cover_mf) { cover_mf->setVal(0.0); }
        RequireHostAccessIfPresent("BuildOceanToAtmosWeights", cover_mf);

        int max_stencil_used = 0;
        amrex::Long dropped_overlaps = 0;
        Vector<int> candidates;
        Vector<std::pair<Real,IntVect>> overlaps;

        // Every destination cell gets one OwnerMatchStatus, and only Coupled cells
        // are valid. Water cells that are not Coupled keep ERF's own SST, but the
        // reasons differ and only some are suspicious: WaterOutside is expected
        // around the edge of the ocean grid; WaterOceanDry and LandOceanWet are the
        // two directions of mask disagreement, legitimate along a real coastline
        // but also exactly what a grid misalignment or a stale mask looks like.
        // ESMF draws the same first distinction in ESMF_REGRIDSTATUS, which
        // separates OUTSIDE from SRCMASKED for this reason.
        //
        // LandOceanWet cells keep their weights, since REMORA's pack already zeroes
        // ERF land, but are not valid: the coverage flag then means "ERF water with
        // a wet ocean donor" for every consumer, including ERF's range check.
        const Box dst_domain = valid_o2a->boxArray().minimalBox();
        std::array<OwnerMatchTally, static_cast<int>(OwnerMatchStatus::NumStatus)> owner_match;

        // ERF's land mask, read from ERF directly: m_erf_land_mask exists only in
        // the spherical frame. Copied onto the O2A layout and checked, since a copy
        // between non-intersecting layouts would silently report every cell as water.
        const iMultiFab* erf_is_land = level.erf_land;
        iMultiFab land_dst(valid_o2a->boxArray(), valid_o2a->DistributionMap(), 1, 0, HostArenaInfo());
        land_dst.setVal(0);
        if (erf_is_land != nullptr) {
            land_dst.ParallelCopy(*erf_is_land, 0, 0, 1);
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                land_dst.sum(0) == erf_is_land->sum(0),
                "BuildOceanToAtmosWeights: ERF land mask did not copy onto the O2A layout.");
        }

        auto classify = [&] (bool is_land, bool any_wet, bool any_geometric, Real covered_frac)
        {
            const bool enough = any_wet && covered_frac >= m_remap_min_coverage_frac;
            if (is_land)       { return enough ? OwnerMatchStatus::LandOceanWet : OwnerMatchStatus::Land; }
            if (!any_wet)      { return any_geometric ? OwnerMatchStatus::WaterOceanDry
                                                      : OwnerMatchStatus::WaterOutside; }
            return enough ? OwnerMatchStatus::Coupled : OwnerMatchStatus::WaterThin;
        };

        // Shared by the spherical and Cartesian loops once `overlaps` holds this
        // destination cell's wet REMORA overlaps: classify, flag, store the stencil.
        //
        // Coverage is thresholded on area rather than on whether any overlap exists
        // at all. A sliver overlap is worse than no overlap: normalization cannot
        // turn 1e-6 destination coverage into a trustworthy ocean answer, so it
        // keeps ERF's own lower-boundary SST. Thresholds of this kind are standard:
        // CESM drops mapping below a destination fraction of 0.001, OASIS/CERFACS
        // at 1/1000. classify() tests the overlap count as well as the fraction:
        // with remap_min_coverage_frac set to 0, a cell no ocean cell touches has
        // covered_frac == 0, and 0 >= 0 would otherwise report it as covered.
        // ERF land is never valid, even under a wet ocean cell.
        //
        // On a finer level, cover_arr gets geometric_frac, the fraction of the cell under
        // REMORA cells of the level, dry ones included, so that only cells at the edge of
        // REMORA's patch are partly covered.
        auto finish_cell = [&] (int i, int j, Real dst_area, Real covered_frac,
                                Real geometric_frac, bool is_land,
                                Array4<Real> const& weight_arr, Array4<int> const& index_arr,
                                Array4<int> const& valid_arr, Array4<Real> const& cover_arr)
        {
            const OwnerMatchStatus status =
                classify(is_land, !overlaps.empty(), geometric_frac > 0.0, covered_frac);
            owner_match[static_cast<int>(status)].add(dst_domain, i, j);
            if (overlaps.empty()) { return; }

            valid_arr(i, j, 0) = (status == OwnerMatchStatus::Coupled) ? 1 : 0;
            if (cover_mf) { cover_arr(i, j, 0) = std::min(geometric_frac, Real(1.0)); }

            max_stencil_used = std::max(max_stencil_used, static_cast<int>(overlaps.size()));
            if (static_cast<int>(overlaps.size()) > MAX_STENCIL_SIZE) {
                dropped_overlaps += static_cast<amrex::Long>(overlaps.size()) - MAX_STENCIL_SIZE;
                std::partial_sort(overlaps.begin(), overlaps.begin() + MAX_STENCIL_SIZE,
                                  overlaps.end(),
                                  [] (const std::pair<Real,IntVect>& a,
                                      const std::pair<Real,IntVect>& b) {
                                      return a.first > b.first;
                                  });
                overlaps.resize(MAX_STENCIL_SIZE);
            }

            for (int m = 0; m < static_cast<int>(overlaps.size()); ++m) {
                weight_arr(i, j, 0, m) = overlaps[m].first / dst_area;
                index_arr(i, j, 0, m * 3    ) = overlaps[m].second[0];
                index_arr(i, j, 0, m * 3 + 1) = overlaps[m].second[1];
                index_arr(i, j, 0, m * 3 + 2) = 0;
            }
        };

        // O2A deliberately does not donor-fill uncovered ERF cells. They keep
        // ERF's own wrflowinp SST, which is better than a distant ocean donor.
        if (m_remap_spherical) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                m_erf_node_coords != nullptr,
                "BuildOceanToAtmosWeights spherical path requires ERF corner coordinates.");
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                m_remora_staging_plan != nullptr &&
                m_remora_staging_plan->node_mf != nullptr &&
                m_remora_staging_plan->wet_mf != nullptr,
                "BuildOceanToAtmosWeights spherical path requires the staged REMORA corner mesh and wet mask.");

            RequireHostAccess("BuildOceanToAtmosWeights", *weight_o2a, *index_o2a,
                              *valid_o2a, land_dst, *m_erf_node_coords,
                              *m_remora_staging_plan->node_mf, *m_remora_staging_plan->wet_mf);
            for (MFIter mfi(*weight_o2a); mfi.isValid(); ++mfi) {
                Box bx = mfi.validbox();
                auto weight_arr = weight_o2a->array(mfi);
                auto index_arr = index_o2a->array(mfi);
                auto valid_arr = valid_o2a->array(mfi);
                auto cover_arr = cover_mf ? cover_mf->array(mfi) : Array4<Real>{};
                auto const& land_arr = land_dst.const_array(mfi);
                auto const& erf_node = m_erf_node_coords->const_array(mfi);
                auto const& remora_node = m_remora_staging_plan->node_mf->const_array(mfi);
                auto const& remora_wet = m_remora_staging_plan->wet_mf->const_array(mfi);
                const Box remora_staged_box = m_remora_staging_plan->wet_mf->boxArray()[mfi.index()];

                SourceSearchGrid search;
                const MultiFab* covered = m_remora_staging_plan->covered_mf.get();
                search.define(remora_staged_box,
                              Array4<const Real>(remora_node, 0),
                              Array4<const Real>(remora_node, 1),
                              m_remap_bin_cells,
                              covered ? covered->const_array(mfi) : Array4<const Real>{});

                for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
                    for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                        const Vector<Point2D> erf_poly =
                            ExtractCellQuadFromCoords(i, j,
                                                      Array4<const Real>(erf_node, 0),
                                                      Array4<const Real>(erf_node, 1));
                        const Real dst_area = PolygonArea(erf_poly);
                        if (dst_area <= 0.0) {
                            owner_match[static_cast<int>(OwnerMatchStatus::Degenerate)]
                                .add(dst_domain, i, j);
                            continue;
                        }

                        const PlanarBBox erf_bbox = BBoxOfPolygon(erf_poly);
                        search.query(erf_bbox, candidates);

                        overlaps.clear();
                        // Fraction of this ERF cell covered by wet REMORA rho cells.
                        // The raw intersect_area/dst_area weights are the destination
                        // fraction; after normalization their sum is one and cannot
                        // drive the uncovered-cell threshold.
                        Real covered_frac = 0.0;
                        // Dry cells are clipped as well as wet ones, but only to
                        // learn whether the ocean grid reaches this cell at all.
                        // They contribute nothing to coverage or to the stencil.
                        // Skipping them before the clip would be cheaper but would
                        // make "outside the ocean footprint" and "ocean says land"
                        // indistinguishable, which is the pair worth telling apart.
                        Real geometric_frac = 0.0;
                        for (const int item : candidates) {
                            const IntVect remora_ij = search.itemIndex(item);
                            const int src_i = remora_ij[0];
                            const int src_j = remora_ij[1];

                            const Vector<Point2D> remora_poly =
                                ExtractCellQuadFromCoords(src_i, src_j,
                                                          Array4<const Real>(remora_node, 0),
                                                          Array4<const Real>(remora_node, 1));
                            const Real intersect_area = ClippedArea(erf_poly, remora_poly);
                            if (intersect_area <= 0.0) { continue; }

                            geometric_frac += intersect_area / dst_area;
                            if (remora_wet(src_i, src_j, 0) <= Real(0.5)) { continue; }

                            covered_frac += intersect_area / dst_area;
                            overlaps.emplace_back(intersect_area, IntVect(src_i, src_j, 0));
                        }

                        finish_cell(i, j, dst_area, covered_frac, geometric_frac,
                                    land_arr(i,j,0) != 0, weight_arr, index_arr, valid_arr, cover_arr);
                    }
                }
            }
        } else {
            // Cartesian O2A still uses a replicated rho-mask lookup because it has
            // no staged REMORA source layout. Spherical O2A consumes
            // m_remora_staging_plan->wet_mf instead.
            const MultiFab* remora_mskr_dev = level.remora_mskr;
            MultiFab mskr_copy;
            const MultiFab* remora_mskr = HostView(remora_mskr_dev, mskr_copy);

            // The lookup spans REMORA's cells on the level: on a finer level, the bounding
            // box of its boxes rather than the whole refined domain
            Box remora_cell_domain = level.geom_ocn.Domain();
            if (!level.ocn_cells.empty()) {
                const Box bb = level.ocn_cells.minimalBox();
                remora_cell_domain.setSmall(0, bb.smallEnd(0)).setBig(0, bb.bigEnd(0))
                                  .setSmall(1, bb.smallEnd(1)).setBig(1, bb.bigEnd(1));
            }
            const bool use_remora_mskr =
                remora_mskr != nullptr &&
                remora_mskr->boxArray().ixType() == IndexType::TheCellType();
            const Vector<Real> remora_mskr_lookup =
                use_remora_mskr ? BuildReplicatedMaskLookup(*remora_mskr, remora_cell_domain)
                                : Vector<Real>{};
            auto remora_rho_is_wet = [&] (int src_i, int src_j) -> bool {
                if (!use_remora_mskr) { return true; }
                const int src_k = remora_cell_domain.smallEnd(2);
                return remora_mskr_lookup[FlatIndexInBox(remora_cell_domain, src_i, src_j, src_k)]
                       > Real(0.5);
            };

            RequireHostAccess("BuildOceanToAtmosWeights", *weight_o2a, *index_o2a,
                              *valid_o2a, land_dst);
            for (MFIter mfi(*weight_o2a); mfi.isValid(); ++mfi) {
                Box bx = mfi.validbox();
                auto weight_arr = weight_o2a->array(mfi);
                auto index_arr = index_o2a->array(mfi);
                auto valid_arr = valid_o2a->array(mfi);
                auto cover_arr = cover_mf ? cover_mf->array(mfi) : Array4<Real>{};
                auto const& land_arr = land_dst.const_array(mfi);

                for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
                    for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                        RealBox erf_bounds = CellBoundsFromGeom(level.geom_atm, i, j);
                        Vector<Point2D> erf_poly = {
                            {erf_bounds.lo(0), erf_bounds.lo(1)},
                            {erf_bounds.hi(0), erf_bounds.lo(1)},
                            {erf_bounds.hi(0), erf_bounds.hi(1)},
                            {erf_bounds.lo(0), erf_bounds.hi(1)}
                        };

                        Real dst_area = PolygonArea(erf_poly);
                        if (dst_area <= 0.0) {
                            owner_match[static_cast<int>(OwnerMatchStatus::Degenerate)]
                                .add(dst_domain, i, j);
                            continue;
                        }

                        RealBox erf_bbox = erf_bounds;
                        const RealBox& ocn_rb = level.ocn_rb;
                        const Vector<int>& ocn_n_cell = level.ocn_n_cell;
                        Box remora_candidate_box = level.geom_ocn.Domain();
                        int ocn_i_lo = std::floor((erf_bbox.lo(0) - ocn_rb.lo(0)) / (ocn_rb.hi(0) - ocn_rb.lo(0)) * ocn_n_cell[0]);
                        int ocn_i_hi = std::ceil((erf_bbox.hi(0) - ocn_rb.lo(0)) / (ocn_rb.hi(0) - ocn_rb.lo(0)) * ocn_n_cell[0]);
                        int ocn_j_lo = std::floor((erf_bbox.lo(1) - ocn_rb.lo(1)) / (ocn_rb.hi(1) - ocn_rb.lo(1)) * ocn_n_cell[1]);
                        int ocn_j_hi = std::ceil((erf_bbox.hi(1) - ocn_rb.lo(1)) / (ocn_rb.hi(1) - ocn_rb.lo(1)) * ocn_n_cell[1]);

                        ocn_i_lo = std::max(remora_candidate_box.smallEnd(0), ocn_i_lo - 1);
                        ocn_i_hi = std::min(remora_candidate_box.bigEnd(0), ocn_i_hi + 1);
                        ocn_j_lo = std::max(remora_candidate_box.smallEnd(1), ocn_j_lo - 1);
                        ocn_j_hi = std::min(remora_candidate_box.bigEnd(1), ocn_j_hi + 1);

                        overlaps.clear();
                        // Fraction of this ERF cell covered by wet REMORA rho cells.
                        // The raw intersect_area/dst_area weights are the destination
                        // fraction; after normalization their sum is one and cannot
                        // drive the uncovered-cell threshold.
                        Real covered_frac = 0.0;
                        // See the spherical branch: dry cells are clipped too,
                        // solely to distinguish "the ocean does not reach here"
                        // from "the ocean calls this land".
                        Real geometric_frac = 0.0;
                        for (int src_j = ocn_j_lo; src_j <= ocn_j_hi; ++src_j) {
                            for (int src_i = ocn_i_lo; src_i <= ocn_i_hi; ++src_i) {
                                // On a finer level, only REMORA's own cells there
                                if (!level.ocn_cells.empty() &&
                                    !level.ocn_cells.contains(IntVect(src_i, src_j, 0))) { continue; }
                                RealBox remora_cell_bounds = CellBoundsFromGeom(level.geom_ocn, src_i, src_j);
                                Vector<Point2D> remora_poly = {
                                    {remora_cell_bounds.lo(0), remora_cell_bounds.lo(1)},
                                    {remora_cell_bounds.hi(0), remora_cell_bounds.lo(1)},
                                    {remora_cell_bounds.hi(0), remora_cell_bounds.hi(1)},
                                    {remora_cell_bounds.lo(0), remora_cell_bounds.hi(1)}
                                };

                                Real intersect_area = ClippedArea(erf_poly, remora_poly);
                                if (intersect_area <= 0.0) { continue; }

                                geometric_frac += intersect_area / dst_area;
                                if (!remora_rho_is_wet(src_i, src_j)) { continue; }

                                covered_frac += intersect_area / dst_area;
                                overlaps.emplace_back(intersect_area, IntVect(src_i, src_j, 0));
                            }
                        }

                        finish_cell(i, j, dst_area, covered_frac, geometric_frac,
                                    land_arr(i,j,0) != 0, weight_arr, index_arr, valid_arr, cover_arr);
                    }
                }
            }
        }

        // No wet mask and no donor flag: O2A reports coverage over all ERF cells,
        // and the donor search is an atmosphere->ocean-only mechanism, so there is
        // no donor category to separate out here.
        // Its counts are stencils, which ERF-land cells under wet ocean keep; the
        // owner-match table below is the count of cells that take the coupled SST.
        NormalizeWeightsAndCheckConservation(*weight_o2a, *index_o2a,
                                             nullptr, nullptr,
                                             "O2A SST stencils; coupled cells in owner match below",
                                             cover_mf != nullptr);

        for (auto& t : owner_match) { t.reduce(); }

        // Where an example cell is, for the log. Collective: the owning rank
        // supplies the value and the others a sentinel.
        auto locate = [&] (const IntVect& ij) -> std::string {
            Real a = std::numeric_limits<Real>::max();
            Real b = std::numeric_limits<Real>::max();
            for (MFIter mfi(*weight_o2a); mfi.isValid(); ++mfi) {
                if (!mfi.validbox().contains(ij)) { continue; }
                if (m_remap_spherical) {
                    auto const& node = m_erf_node_coords->const_array(mfi);
                    const int i = ij[0], j = ij[1];
                    a = Real(0.25) * (node(i,j,0,0) + node(i+1,j,0,0) + node(i,j+1,0,0) + node(i+1,j+1,0,0));
                    b = Real(0.25) * (node(i,j,0,1) + node(i+1,j,0,1) + node(i,j+1,0,1) + node(i+1,j+1,0,1));
                } else {
                    a = level.geom_atm.ProbLo(0) + (ij[0] + Real(0.5)) * level.geom_atm.CellSize(0);
                    b = level.geom_atm.ProbLo(1) + (ij[1] + Real(0.5)) * level.geom_atm.CellSize(1);
                }
            }
            ParallelDescriptor::ReduceRealMin(a);
            ParallelDescriptor::ReduceRealMin(b);
            std::ostringstream os;
            os << "ERF (" << ij[0] << "," << ij[1] << ") "
               << (m_remap_spherical ? "lon " : "x ") << a
               << (m_remap_spherical ? " lat " : " y ") << b;
            return os.str();
        };

        // Reported unconditionally: a cell that is not Coupled is invisible in the
        // SST field, because ERF simply keeps its own value there, so the only way a
        // mask disagreement surfaces is if the split is written down. A large
        // disagreement count against a short coastline is the signature of a grid
        // misalignment or a stale ocean mask rather than of correct withholding.
        const std::string thin_effect = "keeps ERF SST; wet fraction < remap_min_coverage_frac="
                                      + std::to_string(m_remap_min_coverage_frac);
        struct Line { OwnerMatchStatus s; const char* what; std::string effect; };
        const Line lines[] = {
            {OwnerMatchStatus::Coupled,       "ERF water, wet ocean donor",    "coupled SST"},
            {OwnerMatchStatus::WaterOutside,  "ERF water, outside ocean grid", "keeps ERF SST"},
            {OwnerMatchStatus::WaterOceanDry, "ERF water, REMORA dry",         "keeps ERF SST; mask disagreement"},
            {OwnerMatchStatus::WaterThin,     "ERF water, thin wet overlap",   thin_effect},
            {OwnerMatchStatus::LandOceanWet,  "ERF land, REMORA wet",          "SST dropped; mask disagreement"},
            {OwnerMatchStatus::Land,          "ERF land, no/thin wet ocean",   "masks agree"},
            {OwnerMatchStatus::Degenerate,    "zero-area ERF cell",            "skipped; degenerate corner mesh"},
        };
        const amrex::Long n_cells = valid_o2a->boxArray().numPts();
        amrex::Long n_classified = 0;
        for (const auto& t : owner_match) { n_classified += t.count; }
        amrex::Print() << "[driver] O2A SST owner match over " << n_cells << " ERF surface cells"
                       << (level.lev_atm > 0 ? " on level " + std::to_string(level.lev_atm) : std::string{})
                       << (m_remap_spherical ? " (lon/lat in REMORA's convention)" : " (x/y in m)")
                       << ":\n";
        for (const auto& l : lines) {
            const auto& t = owner_match[static_cast<int>(l.s)];
            // Rank-uniform: counts are reduced, so every rank takes the same branch.
            const bool show_example = t.count > 0 && l.s != OwnerMatchStatus::Coupled
                                                  && l.s != OwnerMatchStatus::Land;
            const std::string where = show_example ? locate(t.example(dst_domain)) : std::string{};
            amrex::Print() << "[driver]   " << std::left << std::setw(30) << l.what << std::right
                           << std::setw(9) << t.count << "  " << l.effect;
            if (show_example) { amrex::Print() << " (e.g. " << where << "; " << t.extent() << ")"; }
            amrex::Print() << "\n";
        }
        if (n_classified != n_cells) {
            amrex::Print() << "[driver] WARNING O2A owner match: " << (n_cells - n_classified)
                           << " ERF surface cells were not classified.\n";
        }

        // 1 where the cell is not Coupled, for the level-0 O2A min/max diagnostics,
        // which otherwise count the zero-filled cells as ocean.
        if (level.lev_atm == 0) {
            m_o2a_uncoupled_mask = std::make_unique<MultiFab>(valid_o2a->boxArray(),
                                                              valid_o2a->DistributionMap(), 1, 0);
            for (MFIter mfi(*m_o2a_uncoupled_mask); mfi.isValid(); ++mfi) {
                auto const& valid = valid_o2a->const_array(mfi);
                auto const& mask = m_o2a_uncoupled_mask->array(mfi);
                amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    mask(i,j,k) = (valid(i,j,k) != 0) ? Real(0.0) : Real(1.0);
                });
            }
        }

        ParallelDescriptor::ReduceIntMax(max_stencil_used);
        ParallelDescriptor::ReduceLongSum(dropped_overlaps);
        if (dropped_overlaps > 0) {
            amrex::Print() << "[driver] WARNING BuildOceanToAtmosWeights: " << dropped_overlaps
                           << " ocean overlaps dropped because a destination cell exceeded "
                           << "MAX_STENCIL_SIZE=" << MAX_STENCIL_SIZE
                           << " (max overlaps seen = " << max_stencil_used
                           << "); weights normalized over the largest-area overlaps kept.\n";
        } else if (m_remap_verbose >= 1) {
            amrex::Print() << "[driver] O2A remap stencils: max overlaps per destination cell = "
                           << max_stencil_used << " of " << MAX_STENCIL_SIZE << "\n";
        }
    }
}

void
CoasterMBContainer::FillOceanToAtmosGhosts ()
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        m_geom.isPeriodic(0) == static_cast<bool>(m_is_periodic[0]) &&
        m_geom.isPeriodic(1) == static_cast<bool>(m_is_periodic[1]) &&
        m_geom.isPeriodic(2) == static_cast<bool>(m_is_periodic[2]),
        "Driver surface-slab geometry lost the requested periodic flags.");

    for (auto* mf : m_ocean_to_atmos) {
        if (mf != nullptr) {
            mf->FillBoundary(m_geom.periodicity());
        }
    }
}

void
CoasterMBContainer::PackOceanToAtmos (amrex::Vector<amrex::MultiFab*>& state,
                                                amrex::Real time)
{
    // ERF land mask on the destination (ERF) layout: zeroes out land cells in
    // every remapped ocean->atmos lane.
    const amrex::iMultiFab* erf_is_land = nullptr;
    ERFGetLandMask(m_erf, &erf_is_land);
    REMORAPackSurfaceState(m_remora, state, time,
                           m_weight_o2a_mf.get(), m_index_o2a_mf.get(), MAX_STENCIL_SIZE,
                           erf_is_land);
    // The current goes east and north, with the SST's weights; ERF turns it to its
    // grid axes and reads it where the SST's coverage flag is set.
    if (m_couple_currents) {
        AMREX_ALWAYS_ASSERT(state.size() > coupling::Voce &&
                            state[coupling::Uoce] != nullptr && state[coupling::Voce] != nullptr);
        REMORAPackSurfaceCurrents(m_remora, *state[coupling::Uoce], *state[coupling::Voce],
                                  m_weight_o2a_mf.get(), m_index_o2a_mf.get(), MAX_STENCIL_SIZE,
                                  erf_is_land);
    }
}

void
CoasterMBContainer::FillAtmosToOceanGhosts ()
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        m_geom_ocn.isPeriodic(0) == static_cast<bool>(m_is_periodic[0]) &&
        m_geom_ocn.isPeriodic(1) == static_cast<bool>(m_is_periodic[1]) &&
        m_geom_ocn.isPeriodic(2) == static_cast<bool>(m_is_periodic[2]),
        "Driver ocean-slab geometry lost the requested periodic flags.");

    for (auto* mf : m_atmos_to_ocean) {
        if (mf != nullptr && mf->nGrowVect().max() > 0) {
            mf->FillBoundary(m_geom_ocn.periodicity());
        }
    }
}

void
CoasterMBContainer::PrintDiagnostics (const char* label,
                             const amrex::Vector<amrex::MultiFab*>& fields,
                             const amrex::Vector<std::string>& names,
                             bool ocean_to_atmos) const
{
    // m_driver_verbose comes from ParmParse and is identical on every rank, so
    // this is a rank-uniform gate around the collective reductions below.
    if (m_driver_verbose < 1) { return; }

    const amrex::MultiFab* remora_mskr = nullptr;
    if (!ocean_to_atmos && m_remora != nullptr) {
        REMORAGetMasks(m_remora, &remora_mskr, nullptr, nullptr);
    }

    auto mask_for = [&] (const amrex::MultiFab& field) -> const amrex::MultiFab* {
        const amrex::MultiFab* candidate = nullptr;
        if (ocean_to_atmos) {
            // Not ERF land alone: water cells with no ocean donor are zero-filled too.
            candidate = m_o2a_uncoupled_mask ? m_o2a_uncoupled_mask.get()
                                             : m_erf_land_mask.get();
        } else {
            // Every A2O lane, TauX/TauY included, is on the REMORA rho layout.
            candidate = remora_mskr;
        }
        // MaskedMinMax indexes the mask with an MFIter built on the field, which is
        // only defined when the two share a BoxArray *and* a DistributionMapping --
        // matching ixType alone is not enough. The A2O masks come off the same
        // REMORA layout as their fields, but m_erf_land_mask is built on the ERF
        // solver's cell layout while the O2A cache lives on the driver's, so the
        // O2A pairing is the one that can differ. Fall back to an unmasked
        // reduction (reported as such) rather than reading across layouts.
        if (candidate != nullptr &&
            (candidate->boxArray() != field.boxArray() ||
             candidate->DistributionMap() != field.DistributionMap())) {
            candidate = nullptr;
        }
        return candidate;
    };

    amrex::Print() << label << "\n";
    for (int idx = 0; idx < static_cast<int>(fields.size()); ++idx) {
        if (fields[idx] == nullptr) {
            amrex::Print() << "  " << names[idx] << ": withheld (not supplied by ERF)\n";
            continue;
        }
        const amrex::MultiFab* mask = mask_for(*fields[idx]);
        const auto extrema = MaskedMinMax(*fields[idx], mask, ocean_to_atmos);
        const char* marker = (mask != nullptr) ? " (wet only)" : " (unmasked)";
        if (extrema.included_cells == 0) {
            amrex::Print() << "  " << names[idx] << ": no wet cells" << marker << "\n";
            continue;
        }
        if (!extrema.has_finite()) {
            amrex::Print() << "  " << names[idx] << ": all " << extrema.included_cells
                           << " cells non-finite" << marker << "\n";
            continue;
        }
        amrex::Print() << "  " << names[idx] << ": min=" << extrema.min_value
                       << " max=" << extrema.max_value;
        if (extrema.nonfinite_cells != 0) {
            amrex::Print() << " non-finite=" << extrema.nonfinite_cells;
        }
        amrex::Print() << marker << "\n";
        // The lane is a rate in kg m^-2 s^-1; 0.1 is 360 mm/h, beyond any observed
        // hourly rainfall, so a value past it is more likely an accumulation [kg m^-2]
        // or a rate in mm/h than a rate.
        if (names[idx] == "rain" && extrema.max_value > 0.1) {
            amrex::Print() << "  *** WARNING: rain above 0.1 kg m^-2 s^-1 (360 mm/h); "
                              "check that it is a rate in kg m^-2 s^-1 ***\n";
        }
    }
}

void
CoasterMBContainer::ValidateFields (const char* label,
                                              const amrex::Vector<amrex::MultiFab*>& fields,
                                              const amrex::Vector<std::string>& names,
                                              amrex::Real time,
                                              long long ocean_step,
                                              bool ocean_to_atmos) const
{
    if (fields.size() != names.size()) {
        amrex::Abort("ValidateFields field/name count mismatch.");
    }
    // Rank-uniform: m_driver_verbose is a ParmParse value shared by all ranks.
    if (m_driver_verbose < 1) { return; }

    const amrex::MultiFab* remora_mskr = nullptr;
    if (!ocean_to_atmos && m_remora != nullptr) {
        REMORAGetMasks(m_remora, &remora_mskr, nullptr, nullptr);
    }

    auto mask_for = [&] (const amrex::MultiFab& field) -> const amrex::MultiFab* {
        const amrex::MultiFab* candidate = nullptr;
        if (ocean_to_atmos) {
            // Not ERF land alone: water cells with no ocean donor are zero-filled too.
            candidate = m_o2a_uncoupled_mask ? m_o2a_uncoupled_mask.get()
                                             : m_erf_land_mask.get();
        } else {
            // Every A2O lane, TauX/TauY included, is on the REMORA rho layout.
            candidate = remora_mskr;
        }
        // MaskedMinMax indexes the mask with an MFIter built on the field, which is
        // only defined when the two share a BoxArray *and* a DistributionMapping --
        // matching ixType alone is not enough. The A2O masks come off the same
        // REMORA layout as their fields, but m_erf_land_mask is built on the ERF
        // solver's cell layout while the O2A cache lives on the driver's, so the
        // O2A pairing is the one that can differ. Fall back to an unmasked
        // reduction (reported as such) rather than reading across layouts.
        if (candidate != nullptr &&
            (candidate->boxArray() != field.boxArray() ||
             candidate->DistributionMap() != field.DistributionMap())) {
            candidate = nullptr;
        }
        return candidate;
    };

    for (int idx = 0; idx < static_cast<int>(fields.size()); ++idx) {
        const auto* mf = fields[idx];
        if (mf == nullptr) {
            // A null lane is deliberate, not a defect: it marks a field ERF cannot
            // fill, withheld so the receiving solver keeps its own forcing for it
            // (see SelectAtmosToOceanActiveView). Report it and move on.
            if (amrex::ParallelDescriptor::IOProcessor()) {
                amrex::Print() << label
                               << " ocean_step=" << ocean_step
                               << " time=" << time
                               << " field=" << names[idx]
                               << " withheld (not supplied by ERF)\n";
            }
            continue;
        }

        const amrex::MultiFab* mask = mask_for(*mf);
        const auto extrema = MaskedMinMax(*mf, mask, ocean_to_atmos);
        const char* marker = (mask != nullptr) ? " (wet only)" : " (unmasked)";

        if (amrex::ParallelDescriptor::IOProcessor()) {
            amrex::Print() << label
                           << " ocean_step=" << ocean_step
                           << " time=" << time
                           << " field=" << names[idx]
                           << " nboxes=" << mf->boxArray().size();
            if (extrema.included_cells == 0) {
                amrex::Print() << " no wet cells" << marker << "\n";
            } else if (!extrema.has_finite()) {
                amrex::Print() << " all " << extrema.included_cells
                               << " cells non-finite" << marker << "\n";
            } else {
                amrex::Print() << " min=" << extrema.min_value
                               << " max=" << extrema.max_value;
                if (extrema.nonfinite_cells != 0) {
                    amrex::Print() << " non-finite=" << extrema.nonfinite_cells;
                }
                amrex::Print() << marker << "\n";
            }
        }

        if (extrema.nonfinite_cells != 0) {
            amrex::Abort(std::string(label) + ": " + std::to_string(extrema.nonfinite_cells) +
                         " non-finite value(s) in field '" + names[idx] + "'" + marker +
                         " at ocean_step=" + std::to_string(ocean_step));
        }
    }
}

void
CoasterMBContainer::AbortOnNonFinite (const char* what,
                                                const amrex::Vector<amrex::MultiFab*>& lanes,
                                                const amrex::Vector<std::string>& names) const
{
    AMREX_ALWAYS_ASSERT(lanes.size() == names.size());
    // Every rank holds the same lane vector, so every rank enters the same
    // collectives in the same order.
    for (int idx = 0; idx < static_cast<int>(lanes.size()); ++idx) {
        if (lanes[idx] != nullptr && ContainsNonFinite(*lanes[idx])) {
            amrex::Abort(std::string("Non-finite value detected in ") + what +
                         " output, lane '" + names[idx] + "'.");
        }
    }
}

void
CoasterMBContainer::CheckDebugInjectNaNLane () const
{
    if (m_debug_inject_nan_lane.empty()) { return; }
    const auto& o2a = m_ocean_to_atmos_names;
    const bool is_o2a = m_use_two_way_coupling &&
        std::find(o2a.begin(), o2a.end(), m_debug_inject_nan_lane) != o2a.end();
    const bool is_a2o =
        std::find(m_atmos_to_ocean_active_names.begin(), m_atmos_to_ocean_active_names.end(),
                  m_debug_inject_nan_lane) != m_atmos_to_ocean_active_names.end();
    if (!is_o2a && !is_a2o) {
        amrex::Abort("driver.debug_inject_nan_lane='" + m_debug_inject_nan_lane +
                     "' is not an exchange lane of this run.");
    }
    if (is_o2a && m_debug_inject_nan_after_guard) {
        amrex::Abort("driver.debug_inject_nan_after_guard applies to atmos->ocean lanes only; "
                     "nothing checks an ocean->atmos lane between its pack and its apply.");
    }
    amrex::Print() << "WARNING: driver.debug_inject_nan_lane=" << m_debug_inject_nan_lane
                   << " will poison every exchange; this run is expected to abort.\n";
}

void
CoasterMBContainer::MaybeInjectDebugNaN (const amrex::Vector<amrex::MultiFab*>& lanes,
                                                   const amrex::Vector<std::string>& names,
                                                   bool after_guard) const
{
    if (m_debug_inject_nan_lane.empty() || after_guard != m_debug_inject_nan_after_guard) {
        return;
    }
    for (int idx = 0; idx < static_cast<int>(names.size()); ++idx) {
        if (names[idx] != m_debug_inject_nan_lane) { continue; }
        if (lanes[idx] == nullptr) {
            amrex::Abort("driver.debug_inject_nan_lane='" + m_debug_inject_nan_lane +
                         "' names a withheld lane.");
        }
        // Behind the post-pack guard only ValidateFields' wet-cell count can
        // see the NaN, so the cell has to be wet under the mask it will use.
        // Ahead of it the unmasked guard sees any cell.
        const amrex::MultiFab* wet_mask = nullptr;
        if (after_guard && m_remora != nullptr) {
            // Every A2O lane is on the REMORA rho layout, so mskr.
            REMORAGetMasks(m_remora, &wet_mask, nullptr, nullptr);
            // Same rule as ValidateFields: a mask on another layout is not used.
            if (wet_mask != nullptr &&
                (wet_mask->boxArray() != lanes[idx]->boxArray() ||
                 wet_mask->DistributionMap() != lanes[idx]->DistributionMap())) {
                wet_mask = nullptr;
            }
        }
        PoisonOneCellWithNaN(*lanes[idx], wet_mask);
        return;
    }
}

void
CoasterMBContainer::WriteExchangePlotfiles (amrex::Real o2a_time,
                                                      amrex::Real a2o_time,
                                                      amrex::Real dt_ocn,
                                                      long long ocean_step) const
{
    // The two directions are sampled at different instants once the atmosphere
    // substeps run before the A2O pack: ocean->atmos is packed from REMORA at the
    // start of the ocean interval, atmos->ocean after ERF has advanced across it.
    // Stamping both with one time silently mislabels the O2A output by a full ocean
    // step -- invisible to every test here, because each fcompare is a self-comparison
    // in which both sides move together.
    if (m_use_two_way_coupling) {
        ValidateFields("Exchange validation ocean->atmos",
                       m_ocean_to_atmos, m_ocean_to_atmos_names, o2a_time, ocean_step,
                       true);
    }
    ValidateFields("Exchange validation atmos->ocean",
                   m_atmos_to_ocean_active, m_atmos_to_ocean_active_names, a2o_time, ocean_step,
                   false);
    // Finer levels: the solvers' masks are level-0 layouts, so these reductions are unmasked
    for (int lev = 1; lev <= FineExchangeFinestLevel(); ++lev) {
        const std::string suffix = " level " + std::to_string(lev);
        if (m_use_two_way_coupling) {
            ValidateFields(("Exchange validation ocean->atmos" + suffix).c_str(),
                           m_fine[lev].o2a, m_ocean_to_atmos_names, o2a_time, ocean_step, true);
        }
        if (m_fine[lev].has_ocn) {
            ValidateFields(("Exchange validation atmos->ocean" + suffix).c_str(),
                           m_fine[lev].a2o_active, m_atmos_to_ocean_active_names, a2o_time,
                           ocean_step, false);
        }
    }

    if (m_use_two_way_coupling) {
        WriteExchangePlotfile(m_plot_file_exchange_o2a,
                              m_ocean_to_atmos,
                              m_ocean_to_atmos_names,
                              m_geom,
                              o2a_time,
                              o2a_time,
                              dt_ocn,
                              ocean_step,
                              true);
    }
    WriteExchangePlotfile(m_plot_file_exchange_a2o,
                          m_atmos_to_ocean_active,
                          m_atmos_to_ocean_active_names,
                          m_geom_ocn,
                          a2o_time,
                          o2a_time,
                          dt_ocn,
                          ocean_step,
                          false);
}

void
CoasterMBContainer::WriteExchangePlotfile (
    const std::string& prefix,
    const amrex::Vector<amrex::MultiFab*>& fields,
    const amrex::Vector<std::string>& names,
    const amrex::Geometry& geom,
    amrex::Real time,
    amrex::Real ocean_time,
    amrex::Real dt_ocn,
    long long ocean_step,
    bool ocean_to_atmos) const
{
    if (fields.empty()) {
        return;
    }
    if (fields.size() != names.size()) {
        amrex::Abort("Exchange plotfile field/name count mismatch.");
    }

    const int ncomp = static_cast<int>(fields.size());
    amrex::BoxArray plot_ba = amrex::convert(fields[0]->boxArray(), amrex::IntVect::TheCellVector());
    amrex::MultiFab plot_mf(plot_ba, fields[0]->DistributionMap(), ncomp, 0);
    for (int comp = 0; comp < ncomp; ++comp) {
        if (fields[comp] == nullptr) {
            amrex::Abort("Cannot write exchange plotfile with a null field.");
        }
        if (fields[comp]->boxArray() != plot_ba) {
            amrex::Abort("Exchange plotfile writer requires every field on one cell-centered slab layout.");
        }
        amrex::MultiFab::Copy(plot_mf, *fields[comp], 0, comp, 1, 0);
    }

    const std::string plotfilename = amrex::Concatenate(prefix, static_cast<int>(ocean_step), 5);
    const int finest = ocean_to_atmos ? FineOceanToAtmosFinestLevel()
                                      : FineAtmosToOceanFinestLevel();
    if (finest == 0) {
        amrex::WriteSingleLevelPlotfile(plotfilename, plot_mf, names, geom, time,
                                        static_cast<int>(ocean_step));
    } else {
        // With the exchange on the finer levels, one level per exchange level, each on the
        // receiving solver's layout of that level, and the fraction of each cell the remap
        // covered ("cover", 1 on level 0)
        amrex::Vector<std::string> level_names = names;
        level_names.push_back("cover");
        amrex::Vector<amrex::MultiFab> levels(finest + 1);
        amrex::Vector<amrex::Geometry> geoms(finest + 1);
        amrex::Vector<amrex::IntVect> ratios(finest);
        amrex::Vector<int> steps(finest + 1, static_cast<int>(ocean_step));
        levels[0].define(plot_ba, plot_mf.DistributionMap(), ncomp + 1, 0);
        amrex::MultiFab::Copy(levels[0], plot_mf, 0, 0, ncomp, 0);
        levels[0].setVal(1.0, ncomp, 1);
        geoms[0] = geom;
        for (int lev = 1; lev <= finest; ++lev) {
            const auto& F = m_fine[lev];
            const amrex::Vector<amrex::MultiFab*>& lanes = ocean_to_atmos ? F.o2a : F.a2o_active;
            const amrex::MultiFab* cover = ocean_to_atmos ? F.cover_o2a.get() : F.cover_a2o.get();
            AMREX_ALWAYS_ASSERT(static_cast<int>(lanes.size()) == ncomp && cover != nullptr);
            levels[lev].define(cover->boxArray(), cover->DistributionMap(), ncomp + 1, 0);
            for (int comp = 0; comp < ncomp; ++comp) {
                AMREX_ALWAYS_ASSERT(lanes[comp] != nullptr);
                amrex::MultiFab::Copy(levels[lev], *lanes[comp], 0, comp, 1, 0);
            }
            amrex::MultiFab::Copy(levels[lev], *cover, 0, ncomp, 1, 0);
            geoms[lev] = ocean_to_atmos ? F.geom_atm : F.geom_ocn;
            const amrex::IntVect& r = ocean_to_atmos ? m_atm_refinement.ref_ratio[lev-1]
                                                     : m_ocn_refinement.ref_ratio[lev-1];
            ratios[lev-1] = amrex::IntVect(AMREX_D_DECL(r[0], r[1], 1));
        }
        amrex::WriteMultiLevelPlotfile(plotfilename, finest + 1, amrex::GetVecOfConstPtrs(levels),
                                       level_names, geoms, time, steps, ratios);
    }
    // Written after the plotfile so the directory exists.
    WriteExchangeInfo(plotfilename, fields, names, time, ocean_time, dt_ocn, ocean_step,
                      ocean_to_atmos);
}

void
CoasterMBContainer::WriteExchangeInfo (const std::string& plotfilename,
                                                 const amrex::Vector<amrex::MultiFab*>& fields,
                                                 const amrex::Vector<std::string>& names,
                                                 amrex::Real time,
                                                 amrex::Real ocean_time,
                                                 amrex::Real dt_ocn,
                                                 long long ocean_step,
                                                 bool ocean_to_atmos) const
{
    if (!amrex::ParallelDescriptor::IOProcessor()) { return; }

    std::ofstream os(plotfilename + "/exchange_info", std::ios::trunc);
    if (!os.good()) { return; }

    const amrex::Real t_end = ocean_time + dt_ocn;
    os << "=== ERF/REMORA driver exchange ===\n"
       << "direction          : " << (ocean_to_atmos ? "ocean->atmos" : "atmos->ocean") << "\n"
       << "ocean_step         : " << ocean_step << "\n"
       << "plotfile time      : " << time << "\n"
       << "ocean interval     : [" << ocean_time << ", " << t_end << "]\n\n";

    os << "--- coupling ---\n"
       << "atm2ocn contract   : "
       << coupling::AtmosToOceanContractName(m_atmos_to_ocean_contract) << "\n"
       << "two-way coupling   : " << (m_use_two_way_coupling ? "yes" : "no") << "\n"
       << "remap frame        : " << (m_remap_spherical ? "spherical" : "cartesian") << "\n"
       << "donor fill mode    : "
       << (m_remap_donor_fill_mode == DonorFillMode::Coawst ? "coawst" : "withhold") << "\n"
       << "atm steps/exchange : " << m_atm_steps_per_exchange
       << "  (erf dt=" << m_erf_dt << ")\n"
       << "ocn steps/exchange : " << m_ocean_steps_per_exchange
       << "  (ocean dt=" << m_ocean_dt << ")\n\n";

    if (ocean_to_atmos) {
        os << "--- lanes ---\n"
           << "The ocean->atmos direction is packed from REMORA at the start of the ocean\n"
           << "interval and is never time-averaged, so every lane below represents t="
           << ocean_time << ".\n\n";
        for (int i = 0; i < static_cast<int>(names.size()); ++i) {
            const bool present = (i < static_cast<int>(fields.size()) && fields[i] != nullptr);
            os << "  " << names[i] << (present ? "" : "   [withheld]") << "\n";
        }
        return;
    }

    // ERF's rain is an interval mean however it is packed: ERF differences its
    // accumulation since the previous pack, which with averaging off is the
    // previous interval's end. Without it the rain lane is the driver's prefill.
    const bool erf_rain_mean = m_atmos_to_ocean_lane_sources_resolved &&
        m_atmos_to_ocean_lane_source[coupling::Rain] == coupling::LaneSource::Erf;
    auto interval_mean = [&] (int global_idx) {
        return global_idx >= 0 &&
               (TimeAverageAtmosToOceanLane(global_idx) ||
                (coupling::IsAccumulationRateLane(global_idx) && erf_rain_mean));
    };
    bool any_averaged = false;
    for (int global_idx : m_atmos_to_ocean_active_indices) {
        any_averaged = any_averaged || interval_mean(global_idx);
    }

    os << "--- time averaging ---\n"
       << "driver.time_average_atm2ocn_state : " << (m_time_average_atm2ocn_state ? 1 : 0) << "\n"
       << "driver.time_average_atm2ocn_flux  : " << (m_time_average_atm2ocn_flux ? 1 : 0) << "\n"
       << "any lane averaged                 : " << (any_averaged ? "yes" : "no")
       << (erf_rain_mean ? " (ERF rain is an interval mean under any setting)" : "") << "\n\n";

    os << "--- lanes ---\n"
       << "A lane is averaged according to its CHARACTER, so a view holding both\n"
       << "characters can carry lanes representing different instants under a single\n"
       << "plotfile time. 'represents' below is authoritative; 'plotfile time' is not.\n\n"
       << "  " << std::left << std::setw(10) << "name"
       << std::setw(12) << "character"
       << std::setw(11) << "averaged" << "represents\n";

    for (int local = 0; local < static_cast<int>(names.size()); ++local) {
        const bool present = (local < static_cast<int>(fields.size()) && fields[local] != nullptr);
        const int global_idx =
            (local < static_cast<int>(m_atmos_to_ocean_active_indices.size()))
                ? m_atmos_to_ocean_active_indices[local] : -1;
        const bool averaged = interval_mean(global_idx);
        const bool flux_character = (global_idx >= 0) &&
            (global_idx == coupling::Rain   || global_idx == coupling::SWrad  ||
             global_idx == coupling::LWrad  || global_idx == coupling::TauX   ||
             global_idx == coupling::TauY   || global_idx == coupling::SHflux ||
             global_idx == coupling::LHflux || global_idx == coupling::Evap);

        std::string represents;
        if (!present) {
            represents = "withheld -- not supplied by ERF";
        } else if (averaged) {
            represents = "interval mean over [" + std::to_string(ocean_time) + ", " +
                         std::to_string(t_end) + "]";
        } else {
            represents = "instantaneous at t=" + std::to_string(t_end);
        }

        os << "  " << std::left << std::setw(10) << names[local]
           << std::setw(12) << (flux_character ? "flux" : "state")
           << std::setw(11) << (present ? (averaged ? "yes" : "no") : "n/a")
           << represents << "\n";
    }
}

void
CoasterMBContainer::AdvanceBlocks (int ocean_steps)
{
    // V1 Hard Invariants: Verify required solver instances are active
    if (!m_erf || !m_remora) {
        amrex::Abort("Coupling loop started without initialized ERF or REMORA solvers.");
    }

    // Verify subcycling ratio is strictly positive
    if (m_atm_steps_per_exchange <= 0 || m_ocean_steps_per_exchange <= 0 ||
        ocean_steps < 0 || ocean_steps % m_ocean_steps_per_exchange != 0 ||
        m_atm_tick % m_atm_steps_per_exchange != 0) {
        amrex::Abort("Invalid exchange schedule or restart boundary: ocean_steps=" +
                     std::to_string(ocean_steps) + " atm_tick=" + std::to_string(m_atm_tick) +
                     " atm_steps_per_exchange=" + std::to_string(m_atm_steps_per_exchange) +
                     " ocean_steps_per_exchange=" + std::to_string(m_ocean_steps_per_exchange));
    }

    AdvanceBlocksWithCallbacks(
        [this](amrex::Vector<amrex::MultiFab*>& state, amrex::Real time,
               long long /*ocean_step*/) {
            BL_PROFILE("Driver::Pack_Surface");
            PackOceanToAtmos(state, time);
            PackOceanToAtmosOnFineLevels(time);
            AverageDownOceanToAtmos(state);

            MaybeInjectDebugNaN(state, m_ocean_to_atmos_names, false);
            AbortOnNonFinite("PackSurfaceState", state, m_ocean_to_atmos_names);
        },
        [this](const amrex::Vector<amrex::MultiFab*>& state, amrex::Real time,
               long long /*ocean_step*/) {
            BL_PROFILE("Driver::Apply_Surface");
            // Hand the coverage flag over with the SST. Without it ERF cannot
            // tell an uncovered cell's zero fill from a genuine ocean value,
            // and would overwrite its own wrflowinp SST with 0 K wherever the
            // ocean grid does not reach the atmosphere footprint.
            if (FineOceanToAtmosFinestLevel() > 0) {
                ApplyOceanToAtmosOnLevels(state, time);
            } else {
                ERFApplyOceanSurfaceState(m_erf, state, time, m_valid_o2a_mf.get());
            }
        },
        [this](amrex::Vector<amrex::MultiFab*>& states, amrex::Real time,
               long long ocean_step) {
            BL_PROFILE("Driver::Pack_Atmos");
            // Every lane, vectors included, is remapped with the same
            // cell -> rho weights and masked with REMORA's rho wet/dry mask.
            // ERF packs Uwind/Vwind and TauX/TauY as eastward/northward
            // components; REMORA turns them to its grid axes. The driver
            // rotates nothing.
            const amrex::MultiFab* mskr = nullptr;
            REMORAGetMasks(m_remora, &mskr, nullptr, nullptr);
            ERFPackAtmosphericStates(m_erf, states, time, *m_weight_a2o_mf, *m_index_a2o_mf,
                                    MAX_STENCIL_SIZE, mskr);
            PackAtmosToOceanOnFineLevels(time);
            AverageDownAtmosToOcean(states);
            static int cloud_warn_count = 0;
            constexpr int cloud_warn_limit = 5;
            constexpr amrex::Real cloud_tol = 1.0e-6;

            MaybeInjectDebugNaN(states, m_atmos_to_ocean_active_names, false);
            AbortOnNonFinite("PackAtmosphericStates", states, m_atmos_to_ocean_active_names);
            MaybeInjectDebugNaN(states, m_atmos_to_ocean_active_names, true);

            for (int idx = 0; idx < static_cast<int>(states.size()); ++idx) {
                auto* mf = states[idx];
                if (mf) {
                    const bool is_cloud_lane = (idx < static_cast<int>(m_atmos_to_ocean_active_indices.size()) &&
                                                m_atmos_to_ocean_active_indices[idx] == coupling::Cloud);
                    if (is_cloud_lane) {
                        // MaskedMinMax is collective (MPI_Allreduce), so it is issued
                        // unconditionally here, exactly as the finite check above is.
                        // cloud_warn_count is a process-local static; gating the
                        // reductions on it is what let the IO rank stop entering
                        // collectives that every other rank still executed. The counter
                        // now limits printing only.
                        const amrex::MultiFab* cloud_mask = mskr;
                        if (cloud_mask != nullptr &&
                            cloud_mask->boxArray().ixType() != mf->boxArray().ixType()) {
                            cloud_mask = nullptr;
                        }
                        const auto cloud_extrema = MaskedMinMax(*mf, cloud_mask, false);
                        const char* marker =
                            (cloud_mask != nullptr) ? " (wet only)" : " (unmasked)";
                        const bool no_wet_cells = (cloud_extrema.included_cells == 0);
                        const bool outside_tolerance =
                            !no_wet_cells &&
                            (cloud_extrema.min_value < -cloud_tol ||
                             cloud_extrema.max_value > amrex::Real(1.0) + cloud_tol);
                        if ((no_wet_cells || outside_tolerance) &&
                            cloud_warn_count < cloud_warn_limit) {
                            ++cloud_warn_count;
                            if (amrex::ParallelDescriptor::IOProcessor()) {
                                if (no_wet_cells) {
                                    amrex::Print() << "WARNING: packed cloud lane has no wet cells; "
                                                     "range check skipped" << marker << "\n";
                                } else {
                                    amrex::Print() << "WARNING: packed cloud lane outside tolerance "
                                                     "[-1e-6,1+1e-6]: min="
                                                   << cloud_extrema.min_value
                                                   << " max=" << cloud_extrema.max_value
                                                   << marker << "\n";
                                }
                            }
                        }
                    }
                }
            }
            ValidateFields("Post-pack atmos->ocean validation",
                           states, m_atmos_to_ocean_active_names, time, ocean_step, false);
        },
        [this](const amrex::Vector<amrex::MultiFab*>& states, amrex::Real time,
               long long ocean_step) {
            BL_PROFILE("Driver::Apply_Atmos");
            ValidateFields("Pre-apply atmos->ocean validation",
                           states, m_atmos_to_ocean_active_names, time, ocean_step, false);
            if (FineAtmosToOceanFinestLevel() > 0) {
                ApplyAtmosToOceanOnLevels(states, time);
            } else if (ActiveAtmosToOceanContract() == coupling::AtmosToOceanContract::FluxPassing) {
                REMORAApplyAtmosphericFluxes(m_remora, states, time);
            } else {
                REMORAApplyAtmosphericStates(m_remora, states, time);
            }
            ValidateFields("Post-apply atmos->ocean validation",
                           states, m_atmos_to_ocean_active_names, time, ocean_step, false);
        },
        ocean_steps);
}

amrex::Vector<amrex::MultiFab*>&
CoasterMBContainer::AtmosToOceanActiveCache ()
{
    return m_atmos_to_ocean_active;
}

const amrex::Vector<std::string>&
CoasterMBContainer::AtmosToOceanActiveNames () const
{
    return m_atmos_to_ocean_active_names;
}

coupling::AtmosToOceanContract
CoasterMBContainer::ActiveAtmosToOceanContract () const
{
    return m_atmos_to_ocean_contract;
}

namespace {
// Fixed-column padding for the provenance table, without pulling in <iomanip>.
std::string
PadTo (const std::string& text, std::size_t width)
{
    std::string padded = text;
    if (padded.size() < width) { padded.append(width - padded.size(), ' '); }
    return padded;
}
} // namespace

void
CoasterMBContainer::ResolveAtmosToOceanLaneSources ()
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        m_erf != nullptr && m_remora != nullptr,
        "ResolveAtmosToOceanLaneSources requires both solvers to exist");

    const int n_lanes = coupling::NumAtmosToOceanLayers;
    m_atmos_to_ocean_lane_source.assign(n_lanes, coupling::LaneSource::RemoraDefault);
    m_atmos_to_ocean_lane_reason.assign(n_lanes, std::string("not in either active view"));

    // Both signals arrive in active-view slot order, the same order the pack and
    // apply vectors use, so map back to lane identity through *_active_indices.
    amrex::Vector<int> erf_can_fill_state;
    amrex::Vector<int> erf_can_fill_flux;
    ERFGetFillableAtmosToOceanLanes(m_erf, /*state_contract=*/true,  erf_can_fill_state);
    ERFGetFillableAtmosToOceanLanes(m_erf, /*state_contract=*/false, erf_can_fill_flux);

    amrex::Vector<int> deck_configured;
    REMORAGetDeckConfiguredAtmosLanes(m_remora, deck_configured);

    // driver.atm2ocn_lane_source.<lane> = erf | remora | auto
    const std::string lane_source_prefix = "driver.atm2ocn_lane_source";
    amrex::ParmParse pp_lane(lane_source_prefix);

    // Reject a misspelled lane rather than ignoring it: these are read with
    // query(), so "...lane_source.Uwnd = erf" would otherwise do nothing and
    // leave the lane wherever the default rule put it.
    for (const auto& entry : amrex::ParmParse::getEntries(lane_source_prefix)) {
        const std::string lane_name = entry.substr(lane_source_prefix.size() + 1);
        bool known = false;
        for (const auto& candidate : coupling::AtmosToOceanLaneSpecs()) {
            if (lane_name == candidate.name) { known = true; break; }
        }
        if (!known) {
            std::string valid;
            for (const auto& candidate : coupling::AtmosToOceanLaneSpecs()) {
                if (candidate.index >= coupling::NumAtmosToOceanStateLayers) { break; }
                if (!valid.empty()) { valid += ", "; }
                valid += candidate.name;
            }
            amrex::Abort(entry + " names no atmos->ocean lane. Valid lanes: " + valid + ".");
        }
    }

    const auto& state_indices = m_atmos_to_ocean_state_active_indices;
    for (int local = 0; local < static_cast<int>(state_indices.size()); ++local) {
        const int global_idx = state_indices[local];
        const auto& spec = coupling::AtmosToOceanLane(global_idx);

        const bool erf_can_fill =
            (local < static_cast<int>(erf_can_fill_state.size())) && erf_can_fill_state[local] != 0;
        const bool deck_owns =
            (local < static_cast<int>(deck_configured.size())) && deck_configured[local] != 0;

        std::string requested = "auto";
        const bool has_override = pp_lane.query(spec.name, requested);
        requested = amrex::toLower(requested);
        if (has_override && requested != "erf" && requested != "remora" && requested != "auto") {
            amrex::Abort("driver.atm2ocn_lane_source." + std::string(spec.name) + " = " + requested +
                         " is not a source. Valid values: erf, remora, auto.");
        }

        coupling::LaneSource source = coupling::LaneSource::RemoraDefault;
        std::string reason;

        if (has_override && requested == "erf") {
            // Unsatisfiable, not a preference: the lane would reach REMORA
            // holding the driver's prefill. Say so rather than quietly obeying.
            if (!erf_can_fill) {
                amrex::Abort("driver.atm2ocn_lane_source." + std::string(spec.name) +
                             " = erf, but ERF's pack does not fill the " + spec.name +
                             " lane in this configuration, so the lane would carry only the "
                             "driver's prefill. Configure ERF to produce it, or drop the override.");
            }
            source = coupling::LaneSource::Erf;
            reason = "forced by driver.atm2ocn_lane_source." + std::string(spec.name) + "=erf";
        } else if (has_override && requested == "remora") {
            source = deck_owns ? coupling::LaneSource::RemoraDeck
                               : coupling::LaneSource::RemoraDefault;
            reason = "withheld by driver.atm2ocn_lane_source." + std::string(spec.name) + "=remora";
        } else if (deck_owns) {
            // The one case where ERF could supply a lane and deliberately does not.
            source = coupling::LaneSource::RemoraDeck;
            reason = spec.remora_type_key != nullptr
                         ? "remora." + std::string(spec.remora_type_key) + " or its value set in deck"
                         : std::string("set in deck");
        } else if (erf_can_fill) {
            source = coupling::LaneSource::Erf;
            reason = "packed by ERF";
        } else {
            source = coupling::LaneSource::RemoraDefault;
            reason = "ERF does not fill it; REMORA default stands";
        }

        m_atmos_to_ocean_lane_source[global_idx] = source;
        m_atmos_to_ocean_lane_reason[global_idx] = reason;
    }

    // The wind crosses as an eastward/northward pair that REMORA turns to its grid axes
    // together, so ERF supplies both components or neither. A deck's own wind component is
    // along REMORA's grid axes, and pairing it with ERF's other one would mix two frames.
    // Flux mode sends no wind, so only the state contract is checked.
    if (m_atmos_to_ocean_contract == coupling::AtmosToOceanContract::StatePassing) {
        const auto& sources = m_atmos_to_ocean_lane_source;
        const bool u_erf = sources[coupling::Uwind] == coupling::LaneSource::Erf;
        const bool v_erf = sources[coupling::Vwind] == coupling::LaneSource::Erf;
        if (u_erf != v_erf) {
            const int deck_lane = u_erf ? coupling::Vwind : coupling::Uwind;
            amrex::Abort(std::string(coupling::AtmosToOceanLane(deck_lane).name) +
                         " is not taken from ERF (" + m_atmos_to_ocean_lane_reason[deck_lane] +
                         ") but the other wind component is. The wind crosses as an "
                         "eastward/northward pair, so take Uwind and Vwind from the same source: "
                         "configure both or neither in the REMORA deck, or set "
                         "driver.atm2ocn_lane_source.Uwind and .Vwind alike.");
        }
    }

    // Flux lanes are reported but never withheld: ApplyAtmosphericFluxes skips
    // the whole application if any of the eight is null. Recorded so the report
    // can still say which ones ERF computes.
    const auto& flux_indices = m_atmos_to_ocean_flux_active_indices;
    for (int local = 0; local < static_cast<int>(flux_indices.size()); ++local) {
        const int global_idx = flux_indices[local];
        if (global_idx < coupling::TauX) {
            continue; // SWrad/LWrad/Rain sit in both views; the state pass owns them.
        }
        const bool erf_can_fill =
            (local < static_cast<int>(erf_can_fill_flux.size())) && erf_can_fill_flux[local] != 0;
        m_atmos_to_ocean_lane_source[global_idx] =
            erf_can_fill ? coupling::LaneSource::Erf : coupling::LaneSource::RemoraDefault;
        m_atmos_to_ocean_lane_reason[global_idx] =
            erf_can_fill ? "packed by ERF"
                         : "ERF does not compute it; passed as zero (flux mode passes every lane)";
    }

    // The one lane ERF fills that REMORA would otherwise ignore: lwrad_type
    // defaults to "computed", under which bulk_fluxes gets a null longwave
    // pointer and uses Berliand, so copying ERF's longwave in accomplishes
    // nothing. A deck that set lwrad_type resolved to RemoraDeck above and never
    // reaches here, so this cannot override an explicit choice.
    if (m_atmos_to_ocean_lane_source[coupling::LWrad] == coupling::LaneSource::Erf) {
        SetREMORALongwaveFromDriver(m_remora);
        m_atmos_to_ocean_lane_reason[coupling::LWrad] +=
            "; REMORA longwave set to external downward";
    }

    // SWrad, LWrad and rain sit in both views and were resolved above as state
    // lanes. The flux contract hands REMORA every flux lane, so there they reach
    // REMORA from ERF whatever the state rules said, or as zero where ERF computes
    // none: a deck's own forcing for them is overwritten, and a request to keep
    // it cannot be met. Say which, and refuse that request.
    if (m_atmos_to_ocean_contract == coupling::AtmosToOceanContract::FluxPassing) {
        for (int local = 0; local < static_cast<int>(flux_indices.size()); ++local) {
            const int global_idx = flux_indices[local];
            if (global_idx >= coupling::TauX) { continue; }
            const auto& spec = coupling::AtmosToOceanLane(global_idx);

            std::string requested = "auto";
            if (pp_lane.query(spec.name, requested) && amrex::toLower(requested) == "remora") {
                amrex::Abort("driver.atm2ocn_lane_source." + std::string(spec.name) +
                             " = remora cannot be honored with driver.atm2ocn_mode = flux: the flux "
                             "contract passes every flux lane, " + spec.name + " included, so "
                             "REMORA's own " + spec.name + " forcing is replaced either way. "
                             "Drop the override or use driver.atm2ocn_mode = state.");
            }
            if (m_atmos_to_ocean_lane_source[global_idx] == coupling::LaneSource::Erf) { continue; }

            const bool erf_can_fill =
                (local < static_cast<int>(erf_can_fill_flux.size())) && erf_can_fill_flux[local] != 0;
            const std::string state_reason = m_atmos_to_ocean_lane_reason[global_idx];
            if (erf_can_fill) {
                m_atmos_to_ocean_lane_source[global_idx] = coupling::LaneSource::Erf;
                m_atmos_to_ocean_lane_reason[global_idx] =
                    "packed by ERF; flux mode passes every lane, overriding " + state_reason;
            } else {
                m_atmos_to_ocean_lane_source[global_idx] = coupling::LaneSource::RemoraDefault;
                m_atmos_to_ocean_lane_reason[global_idx] =
                    "ERF does not compute it; passed as zero (flux mode passes every lane)";
            }
        }
    }

    m_atmos_to_ocean_lane_sources_resolved = true;
}

void
CoasterMBContainer::PrintAtmosToOceanLaneProvenance () const
{
    amrex::Print() << "Atmos->ocean lane provenance (configured mode="
                   << coupling::AtmosToOceanContractName(m_atmos_to_ocean_contract) << ")\n"
                   << "  " << PadTo("lane", 8) << PadTo("source", 8) << "reason\n";

    auto print_lane = [&](int global_idx) {
        const auto& spec = coupling::AtmosToOceanLane(global_idx);
        amrex::Print() << "  " << PadTo(spec.name, 8)
                       << PadTo(coupling::LaneSourceName(m_atmos_to_ocean_lane_source[global_idx]), 8)
                       << m_atmos_to_ocean_lane_reason[global_idx] << "\n";
    };

    for (int global_idx : m_atmos_to_ocean_state_active_indices) {
        print_lane(global_idx);
    }
    if (m_atmos_to_ocean_contract == coupling::AtmosToOceanContract::FluxPassing) {
        amrex::Print() << "  (flux mode: of the lanes above only SWrad, LWrad and rain reach REMORA; "
                          "the flux lanes follow)\n";
        for (int global_idx : m_atmos_to_ocean_flux_active_indices) {
            if (global_idx >= coupling::TauX) { print_lane(global_idx); }
        }
    }
    amrex::Print() << "  In state mode a lane sourced from REMORA is withheld from the apply view, so\n"
                      "  REMORA's own forcing for it stands. Override per lane with "
                      "driver.atm2ocn_lane_source.<lane>.\n";
}

void
CoasterMBContainer::SelectAtmosToOceanActiveView ()
{
    const auto active_contract = ActiveAtmosToOceanContract();
    if (active_contract == coupling::AtmosToOceanContract::FluxPassing) {
        m_atmos_to_ocean_active = m_atmos_to_ocean_flux_active;
        m_atmos_to_ocean_active_indices = m_atmos_to_ocean_flux_active_indices;
        m_atmos_to_ocean_active_names = m_atmos_to_ocean_flux_active_names;
    } else {
        m_atmos_to_ocean_active = m_atmos_to_ocean_state_active;
        m_atmos_to_ocean_active_indices = m_atmos_to_ocean_state_active_indices;
        m_atmos_to_ocean_active_names = m_atmos_to_ocean_state_active_names;
    }

    // The view handed to REMORA: the active view with every lane the driver does
    // not own nulled. REMORA reads authority purely from the pointer being
    // non-null, so a lane the atmosphere never wrote would read as "the
    // atmosphere says this" and displace REMORA's own forcing. Withholding is
    // how the driver declines a lane.
    //
    // ResolveAtmosToOceanLaneSources() decided which; this only applies it.
    //
    // State contract only. The flux contract has no per-lane fallback: REMORA's
    // ApplyAtmosphericFluxes requires all eight lanes non-null and skips the whole
    // application if any is missing, so withholding there would disable every flux
    // rather than one. In flux mode a zero radiative flux is at least a truthful
    // statement that the atmosphere computed none.
    m_atmos_to_ocean_apply_view = m_atmos_to_ocean_active;
    if (active_contract == coupling::AtmosToOceanContract::StatePassing &&
        m_atmos_to_ocean_lane_sources_resolved) {
        for (int local_idx = 0;
             local_idx < static_cast<int>(m_atmos_to_ocean_active_indices.size()); ++local_idx) {
            const int global_idx = m_atmos_to_ocean_active_indices[local_idx];
            if (m_atmos_to_ocean_lane_source[global_idx] != coupling::LaneSource::Erf) {
                m_atmos_to_ocean_apply_view[local_idx] = nullptr;
            }
        }
    }
    SelectFineAtmosToOceanActiveViews();
}

void
CoasterMBContainer::AdvanceBlocksWithCallbacks (const MutableStateFn& pack_surface_state,
                                                           const ConstStateFn& apply_ocean_surface_state,
                                                           const MutableStateFn& pack_atmos_states,
                                                           const ConstStateFn& apply_atmos_states,
                                                           int ocean_steps)
{
    // The whole coupled time loop: ERF, REMORA and the coupler together. Its inclusive
    // time minus Driver::ERF_Step and REMORA::EvolveOneStep() is the coupler's share.
    BL_PROFILE("Driver::Coupled_Loop");
    if (m_use_two_way_coupling) {
        PrintDiagnostics("Initial ocean->atmos cache", m_ocean_to_atmos,
                         m_ocean_to_atmos_names, true);
    }
    PrintDiagnostics("Initial atmos->ocean cache", m_atmos_to_ocean_active,
                     m_atmos_to_ocean_active_names, false);


    // Multi-rate clock rationale:
    // - ERF advances a compressible atmosphere where acoustic stability often drives
    //   dt to O(1-10 s).
    // - REMORA advances Boussinesq/split-explicit ocean dynamics with a much larger
    //   macro-step O(10^2-10^3 s).
    // Hold interval-start SST while advancing the atmosphere, then hold its
    // interval-mean flux throughout the ocean substeps.
    const amrex::Real exchange_interval = m_erf_dt * static_cast<amrex::Real>(m_atm_steps_per_exchange);
    const long long starting_atm_tick = m_atm_tick;
    const long long expected_atm_ticks = starting_atm_tick +
                                         static_cast<long long>(ocean_steps / m_ocean_steps_per_exchange) *
                                         static_cast<long long>(m_atm_steps_per_exchange);
    const amrex::Real abs_tol = 1.0e-12;
    const amrex::Real rel_tol = 1.0e-8;

    amrex::Print() << "Coupled cadence plan:"
                       << " ocean_steps=" << ocean_steps
                       << " starting_atm_tick=" << starting_atm_tick
                       << " atm_steps_per_exchange=" << m_atm_steps_per_exchange
                       << " target_atm_tick=" << expected_atm_ticks
                       << " expected_run_time=" << (m_ocean_dt * static_cast<amrex::Real>(ocean_steps))
                       << std::endl;

    auto enforce_dt = [&] (const char* solver_name, amrex::Real dt_request, amrex::Real dt_used,
                           int ocean_step, int substep) {
        const amrex::Real err = amrex::Math::abs(dt_used - dt_request);
        const amrex::Real tol = amrex::max(abs_tol, rel_tol * amrex::Math::abs(dt_request));
        if (!std::isfinite(dt_used) || err > tol) {
            amrex::Print() << "Coupled cadence mismatch before abort:"
                           << " solver=" << solver_name
                           << " ocean_step=" << ocean_step
                           << " substep=" << substep
                           << " dt_request=" << dt_request
                           << " dt_used=" << dt_used
                           << " abs_err=" << err
                           << " tol=" << tol
                           << " m_erf_dt=" << m_erf_dt
                           << " atm_steps_per_exchange=" << m_atm_steps_per_exchange
                           << " expected_ocean_macro_dt=" << exchange_interval
                           << std::endl;
            amrex::Abort(std::string("Coupled cadence drift in ") + solver_name +
                         " at ocean_step=" + std::to_string(ocean_step) +
                         " substep=" + std::to_string(substep) +
                         " dt_request=" + std::to_string(dt_request) +
                         " dt_used=" + std::to_string(dt_used) +
                         " abs_err=" + std::to_string(err) +
                         " tol=" + std::to_string(tol));
        }
    };

    SelectAtmosToOceanActiveView();
    const bool averaging_active = AtmosToOceanAveragingActive();
    for (int ocean_step = 0; ocean_step < ocean_steps; ocean_step += m_ocean_steps_per_exchange) {
        bool stop_coupling = false;
        if (m_atm_tick >= expected_atm_ticks) {
            amrex::Print() << "Reached expected coupled end time before ocean_step "
                                << ocean_step << "; stopping cleanly at atmosphere tick "
                                << m_atm_tick << " of " << expected_atm_ticks << std::endl;
            break;
        }
        const amrex::Real ocean_time = m_ocean_time_offset + m_atm_tick * m_erf_dt;
        const long long global_ocean_step =
            (m_atm_tick / m_atm_steps_per_exchange) * m_ocean_steps_per_exchange;
        const bool use_state_contract =
            (ActiveAtmosToOceanContract() == coupling::AtmosToOceanContract::StatePassing);
        DriverPrintLine(
            m_driver_verbose,
            std::string("ocean_step=") + std::to_string(global_ocean_step) +
                " set ERF atm2ocn contract to " + (use_state_contract ? "state" : "flux"));
        SetERFDriverAtmosToOceanStateContract(m_erf, use_state_contract);
        DriverPrintLine(
            m_driver_verbose,
            std::string("ocean_step=") + std::to_string(global_ocean_step) +
                " set REMORA atm2ocn contract to " + (use_state_contract ? "state" : "flux"));
        SetREMORADriverAtmosToOceanStateContract(m_remora, use_state_contract);
        if (m_use_two_way_coupling) {
            DriverPrintLine(
                m_driver_verbose,
                std::string("ocean_step=") + std::to_string(global_ocean_step) +
                    " pack ocean->atmos surface state from REMORA at time=" +
                    std::to_string(ocean_time));
            pack_surface_state(m_ocean_to_atmos, ocean_time, global_ocean_step);
            FillOceanToAtmosGhosts();
        }

        if (averaging_active) {
            ResetAtmosToOceanAccumulators();
        }

        // At global_ocean_step 0 on a cold start the atmosphere has not advanced
        // yet, so ERF's diagnostic flux arrays (Tau, SFS_*) still hold the
        // setVal(zero) from allocation in ERF_MakeNewArrays.cpp rather than a
        // physical state at t. Sampling them as the trapezoid's left endpoint
        // would fold an exact zero into the interval mean at weight 0.5/n. So
        // skip that sample and reconstruct f(t) from the first two post-advance
        // samples instead -- see the weight correction below. On a restart Tau is
        // checkpointed and m_atm_tick is restored, so global_ocean_step > 0 and
        // the ordinary trapezoid runs untouched.
        const bool cold_start_extrapolate = (global_ocean_step == 0);

        for (int substep = 0; substep < m_atm_steps_per_exchange; ++substep) {
            if (m_atm_tick >= expected_atm_ticks) {
                amrex::Print() << "Reached expected coupled end time before ERF advance at ocean_step="
                                    << ocean_step << " substep=" << substep
                                    << "; skipping remaining substeps and exiting cleanly."
                                    << std::endl;
                stop_coupling = true;
                break;
            }

            if (averaging_active && substep == 0 && !cold_start_extrapolate) {
                pack_atmos_states(m_atmos_to_ocean_active, ocean_time, global_ocean_step);
                AccumulateAtmosToOcean(amrex::Real(0.5), amrex::Real(0.0));
            }
            const amrex::Real atm_time = m_atm_tick * m_erf_dt;

            // Once per exchange: the ocean state does not change between the
            // substeps, and ERF keeps what it is given (the SST and the current
            // are held in ERF's own arrays, which its surface layer reads every
            // step). A time-interpolated ocean state would need every substep.
            if (m_use_two_way_coupling && substep == 0) {
                DriverPrintLine(
                    m_driver_verbose,
                    std::string("atm_tick=") + std::to_string(m_atm_tick) +
                        " apply ocean->atmos surface state to ERF at time=" +
                        std::to_string(atm_time));
                apply_ocean_surface_state(m_ocean_to_atmos, atm_time, global_ocean_step);
            }
            // One ERF step and nothing else: the surface hand-off above and the
            // averaging pack below are timed by their own Driver:: regions.
            BL_PROFILE_VAR("Driver::ERF_Step", erf_step);
            const amrex::Real dt_used = ERFEvolveOneStep(m_erf, atm_time, m_erf_dt);
            BL_PROFILE_VAR_STOP(erf_step);
            if (dt_used == amrex::Real(0.0)) {
                amrex::Print() << "ERF returned dt=0 before the driver completed the planned"
                                    << " atmosphere subcycling schedule."
                                    << " ocean_step=" << ocean_step
                                    << " substep=" << substep
                                    << " atm_tick=" << m_atm_tick
                                    << " expected_atm_ticks=" << expected_atm_ticks
                                    << std::endl;
                amrex::Abort("ERF terminated before the driver reached a valid coupled macro-step boundary.");
            }
            enforce_dt("ERF", m_erf_dt, dt_used, ocean_step, substep);

            ++m_atm_tick;

            if (averaging_active) {
                const amrex::Real substep_end_time =
                    ocean_time + static_cast<amrex::Real>(substep + 1) * m_erf_dt;
                pack_atmos_states(m_atmos_to_ocean_active,
                                  substep_end_time, global_ocean_step);
                amrex::Real sample_weight =
                    (substep == m_atm_steps_per_exchange - 1)
                        ? amrex::Real(0.5) : amrex::Real(1.0);
                // Cold-start reconstruction of the left endpoint skipped above.
                // Linear extrapolation f(t) ~= 2*f1 - f2 is exact for linear
                // forcing, which is the property the trapezoid was chosen for, so
                // folding 0.5*f(t) into the sum adds +1.0 to f1's weight and
                // -0.5 to f2's and leaves the total at n:
                //   n=10 -> 2.0 + 0.5 + 7*1.0 + 0.5 = 10.
                // At n=2 the last-substep 0.5 and this -0.5 cancel, so f2 drops
                // out and the mean collapses to f1 -- the interval midpoint,
                // which is the exact linear answer over [t, t+2*dt]. f2 then
                // carries zero trapezoid weight, but it is still packed and
                // accumulated: the rain lane takes it at its per-step weight, and
                // non-averaged lanes keep that interval-end sample. At n=1 there
                // is no f2 to extrapolate from, so the correction is skipped
                // entirely; DrainAtmosToOceanAccumulators divides by the total
                // accumulated weight, so that interval degrades cleanly to the
                // single sample f1 rather than being mis-normalized.
                if (cold_start_extrapolate && m_atm_steps_per_exchange >= 2) {
                    if (substep == 0) {
                        sample_weight += amrex::Real(1.0);
                    } else if (substep == 1) {
                        sample_weight -= amrex::Real(0.5);
                    }
                }
                AccumulateAtmosToOcean(sample_weight, amrex::Real(1.0));
            }
        }

        if (stop_coupling) {
            break;
        }

        // An interval mean is stamped at its midpoint. With averaging disabled,
        // preserve commit 1's interval-end sample and label exactly.
        const amrex::Real a2o_sample_time =
            averaging_active ? ocean_time + amrex::Real(0.5) * exchange_interval
                             : ocean_time + exchange_interval;
        if (averaging_active) {
            DriverPrintLine(
                m_driver_verbose,
                std::string("ocean_step=") + std::to_string(global_ocean_step) +
                    " drain atmos->ocean time average at time=" +
                    std::to_string(a2o_sample_time));
            DrainAtmosToOceanAccumulators();
        } else {
            DriverPrintLine(
                m_driver_verbose,
                std::string("ocean_step=") + std::to_string(global_ocean_step) +
                    " pack atmos->ocean " + (use_state_contract ? "state" : "flux") +
                    " from ERF at time=" + std::to_string(a2o_sample_time));
            pack_atmos_states(m_atmos_to_ocean_active, a2o_sample_time, global_ocean_step);
        }
        if (m_plot_int_exchange > 0 &&
            (global_ocean_step % static_cast<long long>(m_plot_int_exchange)) == 0) {
            // O2A was packed at ocean_time, A2O at a2o_sample_time; stamp each
            // with the instant it actually represents.
            WriteExchangePlotfiles(ocean_time, a2o_sample_time, exchange_interval, global_ocean_step);
        }
        FillAtmosToOceanGhosts();
        DriverPrintLine(
            m_driver_verbose,
            std::string("ocean_step=") + std::to_string(global_ocean_step) +
                " apply atmos->ocean " + (use_state_contract ? "state" : "flux") +
                " to REMORA at time=" + std::to_string(a2o_sample_time));
        // Masked view: lanes ERF cannot fill are nulled so REMORA keeps its own
        // forcing for them (see SelectAtmosToOceanActiveView).
        for (int ocn_substep = 0; ocn_substep < m_ocean_steps_per_exchange; ++ocn_substep) {
            const amrex::Real step_time = ocean_time + ocn_substep * m_ocean_dt;
            // Reapply the same interval-mean cache before every ocean advance;
            // REMORA may refresh forcing arrays inside an individual timestep.
            apply_atmos_states(m_atmos_to_ocean_apply_view, a2o_sample_time,
                               global_ocean_step + ocn_substep);
            const amrex::Real used = REMORAEvolveOneStep(m_remora, step_time, m_ocean_dt);
            if (!std::isfinite(used) || used <= amrex::Real(0.0)) {
                amrex::Abort("REMORA terminated before completing the exchange interval.");
            }
            enforce_dt("REMORA", m_ocean_dt, used, ocean_step + ocn_substep, ocn_substep);
        }
        amrex::Print() << "Completed exchange " << (m_atm_tick / m_atm_steps_per_exchange)
                       << " elapsed_time=" << m_atm_tick * m_erf_dt
                       << " atmosphere_tick=" << m_atm_tick
                       << " completed_ocean_steps=" << global_ocean_step + m_ocean_steps_per_exchange
                       << "\n";

        if (m_use_two_way_coupling) {
            PrintDiagnostics("Ocean->atmos cache", m_ocean_to_atmos,
                             m_ocean_to_atmos_names, true);
        }
        PrintDiagnostics("Atmos->ocean cache", m_atmos_to_ocean_active,
                         m_atmos_to_ocean_active_names, false);
    }
    REMORAWriteAtFinalTime(m_remora);
    ERFWriteAtFinalTime(m_erf);

}
} // namespace coaster
