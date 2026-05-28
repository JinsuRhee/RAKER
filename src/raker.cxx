#include "global.h"
#include "config.h"
#include "read_cell.h"
#include "cell_hash.h"
#include "ghost_cell.h"
#include "utilities.h"
#include "find_shock.h"
#include "group_shock.h"
#include "save_shock.h"

#ifdef RAKER_USE_MPI
#include <mpi.h>
#endif
#include <unistd.h>  // getpid()

#ifdef RAKER_USE_OMP
#include <omp.h>
#endif

//----- Main code
int main(int argc, char **argv)
{
#ifdef RAKER_USE_MPI
  MPI_Init(&argc, &argv);
  int myrank, nprocs;
  MPI_Comm_rank(MPI_COMM_WORLD, &myrank);
  MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
  // Sanity check: each rank reports itself to stderr immediately after MPI_Init.
  // If all lines say "rank 0 of 1", MPI is not establishing inter-process
  // communication (PMI mismatch, running outside of mpirun, etc.).
  fprintf(stderr, "[MPI init] rank %d of %d  (pid %d)\n",
          myrank, nprocs, (int)getpid());
  fflush(stderr);
#else
  int myrank = 0, nprocs = 1;
#endif

#ifdef RAKER_USE_OMP
  int nthreads = omp_get_max_threads();
  omp_set_num_threads(nthreads);
#endif

  //-----
  // Initial Part
  //-----

  // Logo print
  if (myrank == 0)
    u_printlogo();

  // Load Configuration
  raker::Settings vh;
  if (!g_load_config(argv[1], vh))
  {
    u_stop();
  }
  else
  {
    if (myrank == 0)
      LOG() << "  Configuration Loaded";
  }

  if (myrank == 0)
    print_config(vh);

  //-----
  // Read Cells
  //-----
  cell::CellArr cell = read_cell(vh);
  {
    std::int64_t ncell_local = static_cast<std::int64_t>(cell.size());
    std::int64_t ncell_total = ncell_local;
#ifdef RAKER_USE_MPI
    MPI_Reduce(&ncell_local, &ncell_total, 1, MPI_INT64_T, MPI_SUM, 0, MPI_COMM_WORLD);
#endif
    if (myrank == 0)
      LOG() << "  Cell Loaded — local: " << ncell_local << "  total: " << ncell_total;
  }

  // Convert T_min from physical Kelvin to simulation units (p/rho)
  // T_sim = T_K * kB / (unit_v^2 * mu * mp)  where unit_v = unit_l/unit_t
  if (vh.shock_set.T_min > 0.0 && vh.unit_l != 1.0 && vh.unit_t != 1.0) {
    constexpr double kB = 1.380649e-16;    // erg/K  (CGS)
    constexpr double mp = 1.6726219e-24;   // g      (CGS)
    constexpr double mu = 0.59;            // mean molecular weight (fully ionized)
    const double unit_v = vh.unit_l / vh.unit_t;
    const double T_min_K = vh.shock_set.T_min;
    vh.shock_set.T_min = T_min_K * kB / (unit_v * unit_v * mu * mp);
    if (myrank == 0)
      LOG() << "  T_min: " << T_min_K << " K → " << vh.shock_set.T_min << " (sim units)";
  }

  //-----
  // Find Shocks
  //-----

  find_shock(vh, cell);

#ifdef RAKER_USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  //-----
  // Group Shocks
  //-----
  group_shock(vh, cell);

#ifdef RAKER_USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
  //-----
  // Save
  //-----
  save_shock(vh, cell);

  //-----
  // Program End
  //-----
  if (myrank == 0)
  {
    LOG() << "Program end";
  }
#ifdef RAKER_USE_MPI
  MPI_Finalize();
#endif
  return 0;
}