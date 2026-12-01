#ifndef COASTER_WAVE_COUPLER_H_
#define COASTER_WAVE_COUPLER_H_

#include <AMReX_Box.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <string>

namespace erf_remora
{
// What the coupler does when the wave model's land points (Hs < 0) and ERF's land
// mask disagree: stop the run, report it and go on, or not look.
enum class WaveMaskCheck {
    Abort,
    Warn,
    Off
};

WaveMaskCheck ParseWaveMaskCheck (const std::string& value);

/**
 * CoasterWaveCoupler moves data between ERF and WW3 when the two run as the two
 * programs of an amrex::MPMD pair (mpiexec -np N ww3_shel : -np M coaster).
 *
 * Each Exchange() sends WW3 the 10 m wind speed and direction from ERF's level 0,
 * then receives the significant wave height Hs and mean wavelength L on WW3's grid.
 * That grid must be ERF's level-0 grid cell for cell, or that grid with a ring of
 * one cell around it (a regional WW3 grid, whose outermost points are its boundary
 * and whose sea points are the interior); the ring is dropped. Hs and L are handed
 * to ERF for erf.most.roughness_type_sea = wave_coupled. ERF's land mask is not changed: it is
 * checked against the land points of WW3, the cells where WW3 sends Hs < 0.
 *
 * Wire protocol, point to point on MPI_COMM_WORLD between the rank 0 of each program
 * (the tag depends on whether COASTER is the first or second program):
 *
 *   direction       what                    type        tag (COASTER first / second)
 *   COASTER -> WW3  number of wind points   MPI_INT     11 / 10
 *   COASTER -> WW3  wind speed [m s^-1]     MPI_DOUBLE  13 / 12
 *   COASTER -> WW3  wind direction [rad]    MPI_DOUBLE  15 / 14
 *   WW3 -> COASTER  nx                      MPI_INT      1 /  0
 *   WW3 -> COASTER  ny                      MPI_INT      7 /  6
 *   WW3 -> COASTER  Hs [m]                  MPI_DOUBLE   3 /  2
 *   WW3 -> COASTER  L  [m]                  MPI_DOUBLE   5 /  4
 *
 * The wind is ERF's level-0 grid, x fastest, which is the order of WW3's sea points
 * when they are the interior of its grid. Hs and L are nx*ny values, x fastest. These
 * are the tags ERF's own MPMD exchange used, so the erf-model/WW3 fork needs no change.
 */
class CoasterWaveCoupler
{
public:
    CoasterWaveCoupler (void* erf_handle, WaveMaskCheck mask_check, int verbose);

    // One exchange: wind out, wave fields in, land masks compared
    void Exchange ();

    [[nodiscard]] int NumExchanges () const { return m_num_exchanges; }

private:
    void SendWind ();
    void ReceiveWaves ();
    void CheckLandMask () const;

    void* m_erf = nullptr;
    WaveMaskCheck m_mask_check = WaveMaskCheck::Abort;
    int m_verbose = 0;
    int m_num_exchanges = 0;

    // ERF's level-0 domain in x and y (k = 0), and a single box covering it on rank 0
    // of this program, in pinned memory so the host can read what the kernels wrote
    amrex::Box m_domain2d;
    amrex::BoxArray m_ba_one;
    amrex::DistributionMapping m_dm_one;
    amrex::MultiFab m_hs_one;
    amrex::MultiFab m_lw_one;

    bool m_first_program = true;
    int m_other_root = 0;
    bool m_is_root = false;
};
} // namespace erf_remora

#endif
