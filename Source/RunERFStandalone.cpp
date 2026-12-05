#include "StandaloneSolverRuns.H"

#include <ERF.H>

namespace coaster
{
void*
CreateERFSolver (const CoasterMBContainer& container)
{
    void* erf_handle = CreateERFSolver(container.GetAtmRealBox(),
                                       container.GetAtmRefinement().max_level,
                                       container.GetAtmNCell(),
                                       container.GetCoord(),
                                       container.GetAtmRefinement().ref_ratio,
                                       container.GetIsPeriodic());

    // A nest init file that starts after the run makes or remakes its level when it starts,
    // whatever erf.regrid_int is, and the driver keeps the grids made at initialization
    const ERF* erf = static_cast<const ERF*>(erf_handle);
    const std::string delayed = erf->delayed_nest_file(1, erf->maxLevel());
    if (!delayed.empty()) {
        amrex::Abort("A coupled run keeps the grids made at initialization, but " + delayed +
                     ". Start every nest at the start of the run.");
    }
    return erf_handle;
}

void*
CreateERFSolver (const amrex::RealBox& atm_rb,
                 int max_level,
                 const amrex::Vector<int>& n_cell_atm,
                 int coord,
                 const amrex::Vector<amrex::IntVect>& ref_ratio,
                 const amrex::Array<int,AMREX_SPACEDIM>& is_periodic)
{
    return static_cast<void*>(new ERF(atm_rb, max_level, n_cell_atm, coord,
                                      ref_ratio, is_periodic, "erf"));
}

const amrex::BoxArray&
ERF_Grids (void* erf_handle) noexcept
{
    ERF* my_erf = (ERF*)(erf_handle);
    return my_erf->boxArray(0);
}

const amrex::DistributionMapping&
ERF_DMap (void* erf_handle) noexcept
{
    ERF* my_erf = (ERF*)(erf_handle);
    return my_erf->DistributionMap(0);
}


void
DestroyERFSolver (void* erf_handle) noexcept
{
    delete static_cast<ERF*>(erf_handle);
}

void
ConfigureERFDriverAtmosToOceanCoupling (void* erf_handle,
                                       bool use_coupling_driver,
                                       bool use_two_way_coupling,
                                       bool use_state_contract)
{
    static_cast<ERF*>(erf_handle)->ConfigureDriverAtmosToOceanCoupling(
        use_coupling_driver, use_two_way_coupling, use_state_contract);
}

void
SetERFDriverAtmosToOceanStateContract (void* erf_handle,
                                      bool use_state_contract)
{
    static_cast<ERF*>(erf_handle)->SetDriverAtmosToOceanStateContract(use_state_contract);
}

void
InitERFSolver (void* erf_handle)
{
    static_cast<ERF*>(erf_handle)->InitData();
}

void
ERFGetOceanToAtmosSurfaceLayout (void* erf_handle,
                                amrex::BoxArray& ba,
                                amrex::DistributionMapping& dm)
{
    static_cast<ERF*>(erf_handle)->GetOceanToAtmosSurfaceLayout(ba, dm);
}

void
ERFGetOceanToAtmosCellCenterLonLat (void* erf_handle,
                                   const amrex::MultiFab** lon_cc,
                                   const amrex::MultiFab** lat_cc)
{
    const amrex::MultiFab* lon = nullptr;
    const amrex::MultiFab* lat = nullptr;
    static_cast<ERF*>(erf_handle)->GetOceanToAtmosCellCenterLonLat(lon, lat);
    if (lon_cc) { *lon_cc = lon; }
    if (lat_cc) { *lat_cc = lat; }
}

void
ERFGetLandMask (void* erf_handle, const amrex::iMultiFab** is_land)
{
    const amrex::iMultiFab* lmask = nullptr;
    static_cast<ERF*>(erf_handle)->GetLandMask(lmask);
    if (is_land) { *is_land = lmask; }
}

void
ERFGetFillableAtmosToOceanLanes (void* erf_handle,
                                bool state_contract,
                                amrex::Vector<int>& can_fill)
{
    if (erf_handle == nullptr) {
        // No atmosphere fills nothing. Claiming otherwise would have the driver
        // hand REMORA a view of prefill.
        can_fill.clear();
        return;
    }
    static_cast<ERF*>(erf_handle)->GetFillableAtmosToOceanLanes(state_contract, can_fill);
}

void
ERFApplyOceanSurfaceState (void* erf_handle,
                          const amrex::Vector<amrex::MultiFab*>& state,
                          amrex::Real time,
                          const amrex::iMultiFab* erf_coverage)
{
    static_cast<ERF*>(erf_handle)->ApplyOceanSurfaceState(state, time, erf_coverage);
}

void
ERFPackAtmosphericStates (void* erf_handle,
                         amrex::Vector<amrex::MultiFab*>& states,
                         amrex::Real time,
                         const amrex::MultiFab& weight_mf,
                         const amrex::iMultiFab& index_mf,
                         int max_stencil_size,
                         const amrex::MultiFab* dst_mskr)
{
    static_cast<ERF*>(erf_handle)->PackAtmosphericStates(
        states, time, weight_mf, index_mf, max_stencil_size, dst_mskr);
}

void
ERFEnableWaveCoupling (void* erf_handle)
{
    static_cast<ERF*>(erf_handle)->EnableDriverWaveCoupling();
}

void
ERFGetWaveForcingWind (void* erf_handle,
                      amrex::MultiFab& wind_speed,
                      amrex::MultiFab& wind_dir)
{
    static_cast<ERF*>(erf_handle)->GetWaveForcingWind(wind_speed, wind_dir);
}

void
ERFSetWaveFields (void* erf_handle,
                 const amrex::MultiFab& hs,
                 const amrex::MultiFab& lwave)
{
    static_cast<ERF*>(erf_handle)->SetWaveFields(hs, lwave);
}

void
ERFGetWaveFields (void* erf_handle,
                 const amrex::MultiFab** hs,
                 const amrex::MultiFab** lwave)
{
    const amrex::MultiFab* h = nullptr;
    const amrex::MultiFab* l = nullptr;
    static_cast<ERF*>(erf_handle)->GetWaveFields(h, l);
    if (hs) { *hs = h; }
    if (lwave) { *lwave = l; }
}

amrex::Real
ERFEvolveOneStep (void* erf_handle, amrex::Real time, amrex::Real dt_request)
{
    return static_cast<ERF*>(erf_handle)->EvolveOneStep(time, dt_request);
}

void
ERFWriteAtFinalTime (void* erf_handle)
{
    return static_cast<ERF*>(erf_handle)->WriteAtFinalTime();
}
} // namespace coaster
