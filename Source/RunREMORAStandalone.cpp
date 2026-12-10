#include "StandaloneSolverRuns.H"

#include <REMORA.H>

#include <array>

namespace coaster
{
void*
CreateREMORASolver (const CoasterMBContainer& container)
{
    return static_cast<void*>(new REMORA(
        container.GetOcnRealBox(),
        container.GetOcnRefinement().max_level,
        container.GetOcnNCell(),
        container.GetCoord(),
        container.GetOcnRefinement().ref_ratio,
        container.GetIsPeriodic(),
        "remora"));
}

void
DestroyREMORASolver (void* remora_handle) noexcept
{
    delete static_cast<REMORA*>(remora_handle);
}

void
ConfigureREMORADriverAtmosToOceanCoupling (void* remora_handle,
                                          bool use_coupling_driver,
                                          bool use_two_way_coupling,
                                          bool use_state_contract)
{
    const auto mode = use_state_contract
        ? REMORA::DriverAtmosForcingMode::State
        : REMORA::DriverAtmosForcingMode::Flux;
    static_cast<REMORA*>(remora_handle)->ConfigureDriverAtmosToOceanCoupling(
        use_coupling_driver, use_two_way_coupling, mode);
}

void
SetREMORAStartTime (void* remora_handle, amrex::Real time)
{
    static_cast<REMORA*>(remora_handle)->SetStartTime(time);
}

void
SetREMORADriverAtmosToOceanStateContract (void* remora_handle,
                                         bool use_state_contract)
{
    const auto mode = use_state_contract
        ? REMORA::DriverAtmosForcingMode::State
        : REMORA::DriverAtmosForcingMode::Flux;
    static_cast<REMORA*>(remora_handle)->SetDriverAtmosToOceanForcingMode(mode);
}

void
InitREMORASolver (void* remora_handle)
{
    static_cast<REMORA*>(remora_handle)->InitData();
}

int
REMORAFinestLevel (void* remora_handle)
{
    return static_cast<REMORA*>(remora_handle)->finestLevel();
}

void
REMORAGetAtmosToOceanRhoLayout (void* remora_handle,
                               amrex::BoxArray& ba,
                               amrex::DistributionMapping& dm,
                               int lev)
{
    static_cast<REMORA*>(remora_handle)->GetAtmosToOceanRhoLayout(ba, dm, lev);
}

void
REMORAGetAtmosToOceanPsiCoordinates (void* remora_handle,
                                    const amrex::MultiFab** x_psi,
                                    const amrex::MultiFab** y_psi,
                                    int lev)
{
    const amrex::MultiFab* xp = nullptr;
    const amrex::MultiFab* yp = nullptr;
    static_cast<REMORA*>(remora_handle)->GetAtmosToOceanPsiCoordinates(xp, yp, lev);
    if (x_psi) { *x_psi = xp; }
    if (y_psi) { *y_psi = yp; }
}

void
REMORAGetAtmosToOceanPsiLonLat (void* remora_handle,
                               const amrex::MultiFab** lon_psi,
                               const amrex::MultiFab** lat_psi,
                               int lev)
{
    const amrex::MultiFab* lonp = nullptr;
    const amrex::MultiFab* latp = nullptr;
    static_cast<REMORA*>(remora_handle)->GetAtmosToOceanPsiLonLat(lonp, latp, lev);
    if (lon_psi) { *lon_psi = lonp; }
    if (lat_psi) { *lat_psi = latp; }
}

void
REMORAGetMasks (void* remora_handle,
              const amrex::MultiFab** mskr,
              const amrex::MultiFab** msku,
              const amrex::MultiFab** mskv,
              int lev)
{
    const amrex::MultiFab* r = nullptr;
    const amrex::MultiFab* u = nullptr;
    const amrex::MultiFab* v = nullptr;
    static_cast<REMORA*>(remora_handle)->GetLandSeaMasks(r, u, v, lev);
    if (mskr) { *mskr = r; }
    if (msku) { *msku = u; }
    if (mskv) { *mskv = v; }
}

void
REMORAPackSurfaceState (void* remora_handle,
                       amrex::Vector<amrex::MultiFab*>& state,
                       amrex::Real time,
                       const amrex::MultiFab* weight_o2a_mf,
                       const amrex::iMultiFab* index_o2a_mf,
                       int max_stencil_size,
                       const amrex::iMultiFab* dst_land_mask,
                       int lev)
{
    static_cast<REMORA*>(remora_handle)->PackSurfaceState(
        state, time, weight_o2a_mf, index_o2a_mf, max_stencil_size, dst_land_mask, lev);
}

void
REMORAPackSurfaceCurrents (void* remora_handle,
                          amrex::MultiFab& east_dst,
                          amrex::MultiFab& north_dst,
                          const amrex::MultiFab* weight_o2a_mf,
                          const amrex::iMultiFab* index_o2a_mf,
                          int max_stencil_size,
                          const amrex::iMultiFab* dst_land_mask,
                          int lev)
{
    static_cast<REMORA*>(remora_handle)->PackSurfaceCurrents(
        east_dst, north_dst, weight_o2a_mf, index_o2a_mf, max_stencil_size, dst_land_mask, lev);
}

void
REMORAGetDeckConfiguredAtmosLanes (void* remora_handle,
                                  amrex::Vector<int>& deck_configured)
{
    deck_configured.clear();
    if (remora_handle == nullptr) { return; }
    std::array<bool, AtmosState::NumTypes> configured{};
    static_cast<REMORA*>(remora_handle)->GetDeckConfiguredAtmosStateLanes(configured);
    deck_configured.resize(AtmosState::NumTypes, 0);
    for (int lane = 0; lane < AtmosState::NumTypes; ++lane) {
        deck_configured[lane] = configured[lane] ? 1 : 0;
    }
}

void
SetREMORALongwaveFromDriver (void* remora_handle)
{
    if (remora_handle == nullptr) { return; }
    static_cast<REMORA*>(remora_handle)->SetLongwaveFromDriver();
}

void
REMORAApplyAtmosphericStates (void* remora_handle,
                             const amrex::Vector<amrex::MultiFab*>& states,
                             amrex::Real time)
{
    static_cast<REMORA*>(remora_handle)->ApplyAtmosphericStates(states, time);
}

void
REMORAApplyAtmosphericFluxes (void* remora_handle,
                             const amrex::Vector<amrex::MultiFab*>& states,
                             amrex::Real time)
{
    static_cast<REMORA*>(remora_handle)->ApplyAtmosphericFluxes(states, time);
}

void
REMORAApplyAtmosphericStatesOnLevels (void* remora_handle,
                                     const amrex::Vector<amrex::Vector<amrex::MultiFab*>>& states,
                                     const amrex::Vector<const amrex::MultiFab*>& coverage,
                                     amrex::Real time)
{
    static_cast<REMORA*>(remora_handle)->ApplyAtmosphericStatesOnLevels(states, coverage, time);
}

void
REMORAApplyAtmosphericFluxesOnLevels (void* remora_handle,
                                     const amrex::Vector<amrex::Vector<amrex::MultiFab*>>& states,
                                     const amrex::Vector<const amrex::MultiFab*>& coverage,
                                     amrex::Real time)
{
    static_cast<REMORA*>(remora_handle)->ApplyAtmosphericFluxesOnLevels(states, coverage, time);
}

amrex::Real
REMORAEvolveOneStep (void* remora_handle, amrex::Real time, amrex::Real dt_request)
{
    return static_cast<REMORA*>(remora_handle)->EvolveOneStep(time, dt_request);
}

void
REMORAWriteAtFinalTime (void* remora_handle)
{
    return static_cast<REMORA*>(remora_handle)->WriteAtFinalTime();
}
} // namespace coaster
