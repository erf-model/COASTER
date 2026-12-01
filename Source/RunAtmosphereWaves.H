#ifndef COASTER_RUN_ATMOSPHERE_WAVES_H_
#define COASTER_RUN_ATMOSPHERE_WAVES_H_

namespace erf_remora
{
// Run ERF coupled to WW3 with no ocean model (driver.ocean_model = none). COASTER is
// one program of an amrex::MPMD pair, WW3 the other; ERF and WW3 exchange once after
// ERF's InitData and once before every ERF step.
void RunAtmosphereWaves (int driver_verbose);
} // namespace erf_remora

#endif
