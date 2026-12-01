// A stand-in for WW3 in the MPMD tests of the ERF <-> WW3 exchange. It speaks the wire
// protocol of Source/CoasterWaveCoupler.H, from WW3's side, without WW3's Fortran:
//
//   mpiexec -np 1 fake_ww3 <nx> <ny> <n_exchanges> [ring] [land <i> <j>] : -np M coaster <inputs>
//
// Each exchange it receives the wind, checks that its values are finite, and
// sends back nx, ny, Hs = 1 m and L = 20 m, with Hs = -1 (WW3's land) at point (i,j)
// of its grid when "land i j" is given. With "ring", the outermost points of its grid
// are boundary points, which a regional WW3 grid sends as UNDEF. It then waits at the
// barrier COASTER ends on, as WW3 does.

#include <AMReX_MPMD.H>

#include <mpi.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace
{
void
Fail (const char* what)
{
    std::fprintf(stderr, "fake_ww3: %s\n", what);
    MPI_Abort(MPI_COMM_WORLD, 1);
}
} // namespace

int
main (int argc, char* argv[])
{
    // The same split COASTER makes, collective over both programs
    MPI_Comm comm = amrex::MPMD::Initialize(argc, argv);

    if (argc < 4) {
        Fail("usage: fake_ww3 <nx> <ny> <n_exchanges> [ring] [land <i> <j>]");
    }
    const int nx = std::atoi(argv[1]);
    const int ny = std::atoi(argv[2]);
    const int n_exchanges = std::atoi(argv[3]);
    bool ring = false;
    int land_i = -1, land_j = -1;
    for (int a = 4; a < argc; ++a) {
        if (std::strcmp(argv[a], "ring") == 0) {
            ring = true;
        } else if (std::strcmp(argv[a], "land") == 0 && a + 2 < argc) {
            land_i = std::atoi(argv[a+1]);
            land_j = std::atoi(argv[a+2]);
            a += 2;
        } else {
            Fail("the optional arguments are: ring, land <i> <j>");
        }
    }

    int app_rank = 0, app_size = 0;
    MPI_Comm_rank(comm, &app_rank);
    MPI_Comm_size(comm, &app_size);
    const int rank_offset = amrex::MPMD::MyProc() - app_rank;
    const bool first = (rank_offset == 0);
    const int other_root = first ? app_size : 0;

    // WW3's tags: the mirror of COASTER's (CoasterWaveCoupler.cpp)
    const int tag_npts  = first ? 10 : 11;
    const int tag_speed = first ? 12 : 13;
    const int tag_dir   = first ? 14 : 15;
    const int tag_nx    = first ?  0 :  1;
    const int tag_ny    = first ?  6 :  7;
    const int tag_hs    = first ?  2 :  3;
    const int tag_lw    = first ?  4 :  5;

    const int n = nx * ny;
    std::vector<double> speed, dir;
    std::vector<double> hs(n, 1.0), lw(n, 20.0);
    if (ring) {
        // WW3's UNDEF
        constexpr double undef = -999.9;
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                if (i == 0 || j == 0 || i == nx-1 || j == ny-1) {
                    hs[i + j * nx] = undef;
                    lw[i + j * nx] = undef;
                }
            }
        }
    }
    if (land_i >= 0) { hs[land_i + land_j * nx] = -1.0; }

    if (app_rank == 0) {
        for (int e = 0; e < n_exchanges; ++e) {
            // The wind comes on ERF's grid, which a test may make differ from nx x ny:
            //    taking it as it comes leaves COASTER to report the mismatch
            int npts = -1;
            MPI_Recv(&npts, 1, MPI_INT, other_root, tag_npts, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            speed.resize(npts);
            dir.resize(npts);
            MPI_Recv(speed.data(), npts, MPI_DOUBLE, other_root, tag_speed, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            MPI_Recv(dir.data(),   npts, MPI_DOUBLE, other_root, tag_dir,   MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            for (int p = 0; p < npts; ++p) {
                if (!std::isfinite(speed[p]) || !std::isfinite(dir[p]) || speed[p] < 0.0) {
                    Fail("the wind holds a negative or non-finite value");
                }
            }

            int dims[2] = {nx, ny};
            MPI_Send(&dims[0], 1, MPI_INT, other_root, tag_nx, MPI_COMM_WORLD);
            MPI_Send(&dims[1], 1, MPI_INT, other_root, tag_ny, MPI_COMM_WORLD);
            MPI_Send(hs.data(), n, MPI_DOUBLE, other_root, tag_hs, MPI_COMM_WORLD);
            MPI_Send(lw.data(), n, MPI_DOUBLE, other_root, tag_lw, MPI_COMM_WORLD);
        }
        std::printf("fake_ww3: completed %d exchanges\n", n_exchanges);
        std::fflush(stdout);
    }

    MPI_Barrier(MPI_COMM_WORLD);
    amrex::MPMD::Finalize();
    return 0;
}
