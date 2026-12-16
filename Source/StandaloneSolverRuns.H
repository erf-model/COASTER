#ifndef COASTER_STANDALONE_SOLVER_RUNS_H_
#define COASTER_STANDALONE_SOLVER_RUNS_H_

#include "CoasterMBContainer.H"

#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

namespace coaster
{
// Keep solver includes in separate translation units so ERF.H and REMORA.H
// never appear together in one TU.

const amrex::BoxArray&
ERF_Grids (void* erf_handle) noexcept;

const amrex::DistributionMapping&
ERF_DMap (void* erf_handle) noexcept;

// Persistent coupled-mode shims. Opaque handles keep ERF.H and REMORA.H out of
// driver container translation units.
void* CreateERFSolver (const CoasterMBContainer& container);
// The same from the atmosphere topology alone, for a run with no ocean model
void* CreateERFSolver (const amrex::RealBox& atm_rb,
                       int max_level,
                       const amrex::Vector<int>& n_cell_atm,
                       int coord,
                       const amrex::Vector<amrex::IntVect>& ref_ratio,
                       const amrex::Array<int,AMREX_SPACEDIM>& is_periodic);
void DestroyERFSolver (void* erf_handle) noexcept;
void ConfigureERFDriverAtmosToOceanCoupling (void* erf_handle,
                                            bool use_coupling_driver,
                                            bool use_two_way_coupling,
                                            bool use_state_contract);
void SetERFDriverAtmosToOceanStateContract (void* erf_handle,
                                           bool use_state_contract);
void InitERFSolver (void* erf_handle);
// The finest level ERF has now
int ERFFinestLevel (void* erf_handle);
// Describes an ERF nest, read from a file, that starts after the run does; empty if none
std::string ERFDelayedNestFile (void* erf_handle);
// Every getter, pack and apply below takes the level it works on; level 0 by default.
void ERFGetOceanToAtmosSurfaceLayout (void* erf_handle,
                                     amrex::BoxArray& ba,
                                     amrex::DistributionMapping& dm,
                                     int lev = 0);
// Lon/lat at ERF mass points (cell centers, not corners).
void ERFGetOceanToAtmosCellCenterLonLat (void* erf_handle,
                                        const amrex::MultiFab** lon_cc,
                                        const amrex::MultiFab** lat_cc,
                                        int lev = 0);
// Land mask (1 = land, 0 = water), cell-centered.
void ERFGetLandMask (void* erf_handle, const amrex::iMultiFab** is_land, int lev = 0);
// Which atmos->ocean lanes ERF's pack actually writes, as 0/1 in active-view
// slot order (9 state lanes, or 8 flux). A lane reported 0 would reach REMORA
// holding only the driver's prefill, which REMORA treats as authoritative.
// Defined next to ERF's pack so the two cannot drift apart.
void ERFGetFillableAtmosToOceanLanes (void* erf_handle,
                                     bool state_contract,
                                     amrex::Vector<int>& can_fill);
// erf_coverage is the per-cell ocean->atmos coverage flag on the layout returned by
// ERFGetOceanToAtmosSurfaceLayout: nonzero where the remap found enough wet
// REMORA rho-cell source area and at least one ocean donor for that ERF cell.
// Where it is zero, state[0] holds the remap's zero fill rather than an ocean
// value, and ERF keeps its own lower-boundary SST. Passing nullptr therefore
// means "nothing is covered", not "everything is".
void ERFApplyOceanSurfaceState (void* erf_handle,
                               const amrex::Vector<amrex::MultiFab*>& state,
                               amrex::Real time,
                               const amrex::iMultiFab* erf_coverage = nullptr);
// The same with state, coverage flag and covered fraction for each level, each on that
// level's layout (ERF::ApplyOceanSurfaceStateOnLevels); entry 0 is what
// ERFApplyOceanSurfaceState takes, and cover_fraction[0] is not read.
void ERFApplyOceanSurfaceStateOnLevels (void* erf_handle,
                                       const amrex::Vector<amrex::Vector<amrex::MultiFab*>>& state,
                                       const amrex::Vector<const amrex::iMultiFab*>& erf_coverage,
                                       const amrex::Vector<const amrex::MultiFab*>& cover_fraction,
                                       amrex::Real time);
// weight_mf/index_mf are the cell -> rho remap set, shared by every lane.
// Vectors (Uwind/Vwind, TauX/TauY) are packed as eastward/northward
// components at ERF cell centers; dst_mskr is REMORA's rho wet/dry mask.
void ERFPackAtmosphericStates (void* erf_handle,
                              amrex::Vector<amrex::MultiFab*>& states,
                              amrex::Real time,
                              const amrex::MultiFab& weight_mf,
                              const amrex::iMultiFab& index_mf,
                              int max_stencil_size,
                              const amrex::MultiFab* dst_mskr = nullptr,
                              int lev = 0);
// Wave coupling (ERF::EnableDriverWaveCoupling and the rest). ERFEnableWaveCoupling
// must precede InitERFSolver. Every field is on, or copied from, ERF's level-0 layout.
void ERFEnableWaveCoupling (void* erf_handle);
void ERFGetWaveForcingWind (void* erf_handle,
                           amrex::MultiFab& wind_speed,
                           amrex::MultiFab& wind_dir);
void ERFSetWaveFields (void* erf_handle,
                      const amrex::MultiFab& hs,
                      const amrex::MultiFab& lwave);
void ERFGetWaveFields (void* erf_handle,
                      const amrex::MultiFab** hs,
                      const amrex::MultiFab** lwave);
amrex::Real ERFEvolveOneStep (void* erf_handle, amrex::Real time, amrex::Real dt_request);
void ERFWriteAtFinalTime (void* erf_handle);

void* CreateREMORASolver (const CoasterMBContainer& container);
void DestroyREMORASolver (void* remora_handle) noexcept;
void ConfigureREMORADriverAtmosToOceanCoupling (void* remora_handle,
                                               bool use_coupling_driver,
                                               bool use_two_way_coupling,
                                               bool use_state_contract);
void SetREMORAStartTime (void* remora_handle, amrex::Real time);
void SetREMORADriverAtmosToOceanStateContract (void* remora_handle,
                                              bool use_state_contract);
void InitREMORASolver (void* remora_handle);
// The finest level REMORA has now
int REMORAFinestLevel (void* remora_handle);
// As for ERF, the getters, packs and applies below take a level, 0 by default.
void REMORAGetAtmosToOceanRhoLayout (void* remora_handle,
                                    amrex::BoxArray& ba,
                                    amrex::DistributionMapping& dm,
                                    int lev = 0);
void REMORAGetAtmosToOceanPsiCoordinates (void* remora_handle,
                                         const amrex::MultiFab** x_psi,
                                         const amrex::MultiFab** y_psi,
                                         int lev = 0);
// Spherical (degrees east/north) psi-point corner coordinates. Null when the
// REMORA grid file carried no lon_psi/lat_psi, which is the signal that the
// spherical remap frame is unavailable for this case.
void REMORAGetAtmosToOceanPsiLonLat (void* remora_handle,
                                    const amrex::MultiFab** lon_psi,
                                    const amrex::MultiFab** lat_psi,
                                    int lev = 0);
// Wet/dry masks (1 = wet, 0 = land) at rho, u-face, and v-face points.
void REMORAGetMasks (void* remora_handle,
                    const amrex::MultiFab** mskr,
                    const amrex::MultiFab** msku,
                    const amrex::MultiFab** mskv,
                    int lev = 0);
void REMORAPackSurfaceState (void* remora_handle,
                            amrex::Vector<amrex::MultiFab*>& state,
                            amrex::Real time,
                            const amrex::MultiFab* weight_o2a_mf,
                            const amrex::iMultiFab* index_o2a_mf,
                            int max_stencil_size,
                            const amrex::iMultiFab* dst_land_mask = nullptr,
                            int lev = 0);
// REMORA's top-level current, east and north, remapped onto ERF's layout with the
// SST's weights (REMORA::PackSurfaceCurrents)
void REMORAPackSurfaceCurrents (void* remora_handle,
                               amrex::MultiFab& east_dst,
                               amrex::MultiFab& north_dst,
                               const amrex::MultiFab* weight_o2a_mf,
                               const amrex::iMultiFab* index_o2a_mf,
                               int max_stencil_size,
                               const amrex::iMultiFab* dst_land_mask,
                               int lev = 0);
// Which atmos->ocean state lanes this run's REMORA deck configured explicitly,
// as 0/1 in state active-view slot order. Not recoverable from ParmParse: REMORA
// reads those keys with queryAdd, which materializes the defaults, so it records
// the answer during parsing instead.
void REMORAGetDeckConfiguredAtmosLanes (void* remora_handle,
                                       amrex::Vector<int>& deck_configured);
// Have REMORA consume the driver-supplied DOWNWARD longwave rather than
// computing it. Without this its default lwrad_type of "computed" ignores the
// lane and uses Berliand. Must precede REMORA InitData, which opens NetCDF
// forcing handles off the same selector this changes.
void SetREMORALongwaveFromDriver (void* remora_handle);
void REMORAApplyAtmosphericStates (void* remora_handle,
                                  const amrex::Vector<amrex::MultiFab*>& states,
                                  amrex::Real time);
void REMORAApplyAtmosphericFluxes (void* remora_handle,
                                  const amrex::Vector<amrex::MultiFab*>& states,
                                  amrex::Real time);
// The same with lanes for each level, each on that level's rho layout, and the covered
// fraction of each cell (REMORA::ApplyAtmospheric{States,Fluxes}OnLevels); entry 0 is
// what the calls above take, and coverage[0] is not read.
void REMORAApplyAtmosphericStatesOnLevels (void* remora_handle,
                                          const amrex::Vector<amrex::Vector<amrex::MultiFab*>>& states,
                                          const amrex::Vector<const amrex::MultiFab*>& coverage,
                                          amrex::Real time);
void REMORAApplyAtmosphericFluxesOnLevels (void* remora_handle,
                                          const amrex::Vector<amrex::Vector<amrex::MultiFab*>>& states,
                                          const amrex::Vector<const amrex::MultiFab*>& coverage,
                                          amrex::Real time);
amrex::Real REMORAEvolveOneStep (void* remora_handle, amrex::Real time, amrex::Real dt_request);
void REMORAWriteAtFinalTime (void* remora_handle);
} // namespace coaster

#endif
