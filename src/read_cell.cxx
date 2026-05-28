#include "read_cell.h"
#include "hilbert_select.h"
#include "utilities.h"
#include <cmath>
#include <cstdio>
#include <numeric>
#include <sstream>
#ifdef RAKER_USE_MPI
#include <mpi.h>
#endif
#ifdef RAKER_USE_HDF5
#include <hdf5.h>
#endif
#ifdef RAKER_USE_OMP
#include <omp.h>
#endif

std::int32_t get_totcell(raker::Settings &vh)
{

    if (vh.out_type == "ORG")
    {
        return get_totcell_ramorg(vh);
    }
    else if (vh.out_type == "HDF")
    {
        return get_totcell_ramhdf(vh);
    }
    else
    {
        LOG() << "Unknown out_type: " << vh.out_type;
        u_stop();
    }
    return 0;
}

std::int32_t get_totcell_ramorg(raker::Settings &vh)
{
    std::ostringstream snap_ss;
    snap_ss << std::setfill('0') << std::setw(5) << vh.snap;
    const std::string snap_str = snap_ss.str();
    const std::string outdir   = vh.raw_dir + "/output_" + snap_str;

    // ---- Parse info file: header + Hilbert domain boundaries ----
    std::ifstream info(outdir + "/info_" + snap_str + ".txt");
    if (!info) { LOG() << "Failed to open info file"; u_stop(); }

    auto parse_i = [](const std::string& s) -> std::int32_t {
        return std::stoi(s.substr(s.find('=') + 1));
    };
    std::string ln;
    std::getline(info, ln); const std::int32_t ncpu     = parse_i(ln);
    std::getline(info, ln); const std::int32_t ndim     = parse_i(ln);
    std::getline(info, ln);                               // levelmin (unused)
    std::getline(info, ln); const std::int32_t levelmax = parse_i(ln);

    // Scan for "ordering type=hilbert" then read domain Hilbert key boundaries.
    // bound_key[0] = 0, bound_key[i] = ind_max[i] for i = 1..ncpu.
    std::vector<double> bound_key(ncpu + 1, 0.0);
    bool hilbert_found = false;
    while (std::getline(info, ln)) {
        if (ln.find("ordering type") != std::string::npos &&
            ln.find("hilbert")       != std::string::npos) {
            hilbert_found = true;
            break;
        }
    }
    if (hilbert_found) {
        std::getline(info, ln); // skip "DOMAIN  ind_min  ind_max" header
        for (std::int32_t i = 1; i <= ncpu; ++i) {
            if (!std::getline(info, ln)) break;
            std::istringstream iss(ln);
            int dom; double kmin, kmax;
            iss >> dom >> kmin >> kmax;
            bound_key[i] = kmax;
        }
    }
    info.close();

    const std::int32_t twotondim = 1 << ndim;

    // ---- Hilbert-based file selection ----
    // All ranks compute the same deterministic list (no MPI needed here).
    vh.ramorg_files = hil::select_cpu_files(
        vh.box_xr[0], vh.box_xr[1],
        vh.box_yr[0], vh.box_yr[1],
        vh.box_zr[0], vh.box_zr[1],
        ncpu, levelmax,
        hilbert_found ? bound_key : std::vector<double>{});
    const std::int32_t nsel = static_cast<std::int32_t>(vh.ramorg_files.size());

    if (nsel == 0) {
        LOG() << "No CPU files overlap the requested box — check box_xr/yr/zr";
        vh.rank_files_start = 0;
        vh.rank_files_end   = -1;
        vh.ncell_local      = 0;
        return 0;
    }

    // ---- Fortran unformatted helpers ----
    auto f_skip = [](std::FILE *fp) {
        std::int32_t len;
        std::fread(&len, 4, 1, fp);
        std::fseek(fp, len, SEEK_CUR);
        std::fread(&len, 4, 1, fp);
    };
    auto f_read_i32 = [](std::FILE *fp, std::int32_t *buf, std::int32_t n) {
        std::int32_t len;
        std::fread(&len, 4, 1, fp);
        std::fread(buf, 4, n, fp);
        std::fread(&len, 4, 1, fp);
    };

    // nboundary from first AMR file
    const std::string amr1 = outdir + "/amr_" + snap_str + ".out00001";
    std::FILE *fh = std::fopen(amr1.c_str(), "rb");
    if (!fh) { LOG() << "Failed to open: " << amr1; u_stop(); }
    std::int32_t buf3[3], nboundary;
    f_skip(fh); f_skip(fh);
    f_read_i32(fh, buf3, 3);
    f_skip(fh); f_skip(fh);
    f_read_i32(fh, &nboundary, 1);
    std::fclose(fh);
    const std::int32_t ntot_dom = ncpu + nboundary;

#ifdef RAKER_USE_MPI
    int myrank, nprocs;
    MPI_Comm_rank(MPI_COMM_WORLD, &myrank);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
#else
    int myrank = 0, nprocs = 1;
#endif

    // ---- Count leaf cells per selected file (round-robin) ----
    std::vector<std::int32_t> ncell_sel(nsel, 0);

    for (std::int32_t fi = myrank; fi < nsel; fi += nprocs)
    {
        const std::int32_t icpu = vh.ramorg_files[fi];
        std::ostringstream cpu_ss;
        cpu_ss << std::setfill('0') << std::setw(5) << icpu;
        const std::string amr_file = outdir + "/amr_" + snap_str + ".out" + cpu_ss.str();

        std::FILE *fa = std::fopen(amr_file.c_str(), "rb");
        if (!fa) { LOG() << "Failed to open: " << amr_file; u_stop(); }

        for (int j = 0; j < 21; j++) f_skip(fa); // recs 1-21

        std::vector<std::int32_t> ngridfile(ntot_dom * levelmax, 0);
        {
            std::int32_t len;
            std::fread(&len, 4, 1, fa);
            for (int lv = 0; lv < levelmax; lv++)
                std::fread(&ngridfile[lv * ntot_dom], 4, ncpu, fa);
            std::fread(&len, 4, 1, fa);
        }
        f_skip(fa); // rec 23
        if (nboundary > 0) {
            f_skip(fa); f_skip(fa);
            std::int32_t len;
            std::fread(&len, 4, 1, fa);
            for (int lv = 0; lv < levelmax; lv++)
                std::fread(&ngridfile[lv * ntot_dom + ncpu], 4, nboundary, fa);
            std::fread(&len, 4, 1, fa);
        }
        for (int j = 0; j < 6; j++) f_skip(fa); // bisection skips

        for (int lv = 0; lv < levelmax; lv++)
        {
            const std::int32_t ngrida = ngridfile[lv * ntot_dom + (icpu - 1)];
            std::vector<std::int32_t> son(ngrida > 0 ? ngrida * twotondim : 0);

            for (int k = 0; k < ntot_dom; k++)
            {
                const std::int32_t ng = ngridfile[lv * ntot_dom + k];
                if (ng == 0) continue;
                f_skip(fa); f_skip(fa); f_skip(fa);
                for (int d = 0; d < ndim; d++) f_skip(fa);
                f_skip(fa);
                for (int d = 0; d < 2 * ndim; d++) f_skip(fa);
                for (int ind = 0; ind < twotondim; ind++) {
                    if (k == icpu - 1 && ngrida > 0)
                        f_read_i32(fa, &son[ind * ngrida], ngrida);
                    else
                        f_skip(fa);
                }
                for (int ind = 0; ind < twotondim; ind++) f_skip(fa);
                for (int ind = 0; ind < twotondim; ind++) f_skip(fa);
            }
            for (int k = 0; k < ngrida; k++)
                for (int ind = 0; ind < twotondim; ind++)
                    if (son[ind * ngrida + k] == 0)
                        ncell_sel[fi]++;
        }
        std::fclose(fa);
    }

#ifdef RAKER_USE_MPI
    MPI_Allreduce(MPI_IN_PLACE, ncell_sel.data(), nsel, MPI_INT32_T, MPI_SUM, MPI_COMM_WORLD);
#endif

    // ---- Greedy load-balanced assignment of selected files to ranks ----
    std::int32_t ntot = 0;
    std::vector<std::int64_t> prefix(nsel + 1, 0);
    for (std::int32_t i = 0; i < nsel; i++) {
        prefix[i + 1] = prefix[i] + ncell_sel[i];
        ntot += ncell_sel[i];
    }

    std::vector<std::int32_t> rfs(nprocs, 0), rfe(nprocs, -1);
    {
        int cur = 0;
        rfs[0] = 0;
        for (std::int32_t fi = 1; fi <= nsel; fi++) {
            if (cur < nprocs - 1 &&
                prefix[fi] >= static_cast<std::int64_t>(cur + 1) * ntot / nprocs) {
                rfe[cur] = fi - 1;
                cur++;
                rfs[cur] = fi;
            }
        }
        rfe[cur] = nsel - 1;
        for (int r = cur + 1; r < nprocs; r++) {
            rfs[r] = nsel;     // empty: start > end
            rfe[r] = nsel - 1;
        }
    }

    vh.rank_files_start = rfs[myrank];
    vh.rank_files_end   = rfe[myrank];
    vh.ncell_local = (rfs[myrank] <= rfe[myrank])
        ? static_cast<std::int32_t>(prefix[rfe[myrank] + 1] - prefix[rfs[myrank]])
        : 0;

    if (myrank == 0) {
        LOG() << "Selected files: " << nsel << " / " << ncpu
              << "  total cells: " << ntot;
        for (int r = 0; r < nprocs; r++) {
            const std::int32_t nc = (rfs[r] <= rfe[r])
                ? static_cast<std::int32_t>(prefix[rfe[r] + 1] - prefix[rfs[r]])
                : 0;
            LOG() << "  rank " << r
                  << ": files[" << rfs[r] << ".." << rfe[r] << "]"
                  << "  (" << (rfs[r] <= rfe[r] ? vh.ramorg_files[rfs[r]] : -1)
                  << ".." << (rfs[r] <= rfe[r] ? vh.ramorg_files[rfe[r]] : -1) << ")"
                  << "  ncell=" << nc;
        }
    }

    return ntot;
}

// Memory-side struct for partial compound read from /leaf/data
#ifdef RAKER_USE_HDF5
struct HdfLeafCell
{
    double x, y, z;
    int32_t lv;
    float rho, vx, vy, vz, p;
};
#endif

// Callback for H5Literate: finds the first dataset and stores its row count
static herr_t hdf5_find_first_dset(hid_t loc, const char *name,
                                   const H5L_info_t *, void *data)
{
#ifdef RAKER_USE_HDF5
    hsize_t *ncell = static_cast<hsize_t *>(data);
    if (*ncell > 0)
        return 1; // already found, stop iteration

    // H5Oget_info_by_name API changed in HDF5 1.12 — avoid it entirely.
    // Try opening as a dataset directly; suppress HDF5 error if it's a group.
    H5E_BEGIN_TRY
    {
        hid_t dset = H5Dopen(loc, name, H5P_DEFAULT);
        if (dset >= 0)
        {
            hid_t space = H5Dget_space(dset);
            hsize_t dims[4] = {0};
            H5Sget_simple_extent_dims(space, dims, nullptr);
            *ncell = dims[0];
            H5Sclose(space);
            H5Dclose(dset);
        }
    }
    H5E_END_TRY;
#endif
    return 0;
}

std::int32_t get_totcell_ramhdf(raker::Settings &vh)
{
#ifdef RAKER_USE_MPI
    int myrank, nprocs;
    MPI_Comm_rank(MPI_COMM_WORLD, &myrank);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
#else
    int myrank = 0, nprocs = 1;
#endif

    std::int32_t ntot_all = 0;

#ifdef RAKER_USE_HDF5
    constexpr std::int32_t NCHUNKS = 8000;

    std::vector<std::uint64_t> hbd(NCHUNKS + 1, 0); // hilbert_boundary lo values
    std::vector<std::int32_t>  cbound(NCHUNKS + 1, 0); // chunk_boundary cell offsets

    // ---- Rank 0 reads /leaf/{hilbert_boundary, chunk_boundary} + levelmax attr ----
    std::int32_t levelmax = 21; // default; overwritten from HDF attribute
    if (myrank == 0)
    {
        std::ostringstream snap_ss;
        snap_ss << std::setfill('0') << std::setw(5) << vh.snap;
        const std::string hdf_path = vh.hdf_dir + "/cell_" + snap_ss.str() + ".h5";

        hid_t file = H5Fopen(hdf_path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
        if (file < 0) { LOG() << "Failed to open: " << hdf_path; u_stop(); }

        hid_t grp = H5Gopen(file, "leaf", H5P_DEFAULT);
        if (grp < 0) { LOG() << "Cannot open /leaf in: " << hdf_path; u_stop(); }

        // levelmax attribute — stored by amr2hdf.py as the simulation's nlevelmax
        if (H5Aexists(grp, "levelmax") > 0)
        {
            hid_t attr = H5Aopen(grp, "levelmax", H5P_DEFAULT);
            H5Aread(attr, H5T_NATIVE_INT, &levelmax);
            H5Aclose(attr);
        }

        // hilbert_boundary: compound {hi, lo} uint64 — read only the "lo" field.
        // Valid for nlevelmax <= 21; for nlevelmax >= 22 the hi field becomes
        // nonzero and a 128-bit comparison would be needed.
        {
            hid_t dset = H5Dopen(grp, "hilbert_boundary", H5P_DEFAULT);
            if (dset < 0) { LOG() << "Cannot open hilbert_boundary"; u_stop(); }
            hid_t mt = H5Tcreate(H5T_COMPOUND, sizeof(std::uint64_t));
            H5Tinsert(mt, "lo", 0, H5T_NATIVE_UINT64);
            H5Dread(dset, mt, H5S_ALL, H5S_ALL, H5P_DEFAULT, hbd.data());
            H5Tclose(mt);
            H5Dclose(dset);
        }

        // chunk_boundary: int32, size NCHUNKS+1
        {
            hid_t dset = H5Dopen(grp, "chunk_boundary", H5P_DEFAULT);
            if (dset < 0) { LOG() << "Cannot open chunk_boundary"; u_stop(); }
            H5Dread(dset, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, cbound.data());
            H5Dclose(dset);
        }

        H5Gclose(grp);
        H5Fclose(file);

        ntot_all = cbound[NCHUNKS];
        LOG() << "Total cells (HDF): " << ntot_all
              << "  nchunks=" << NCHUNKS << "  levelmax=" << levelmax;
        if (levelmax >= 22)
            LOG() << "  WARNING: levelmax=" << levelmax
                  << " >= 22; HDF Hilbert keys exceed 64 bits — chunk selection may be inaccurate";
    }

#ifdef RAKER_USE_MPI
    MPI_Bcast(&ntot_all,  1,           MPI_INT32_T,  0, MPI_COMM_WORLD);
    MPI_Bcast(&levelmax,  1,           MPI_INT32_T,  0, MPI_COMM_WORLD);
    MPI_Bcast(hbd.data(),    NCHUNKS + 1, MPI_UINT64_T, 0, MPI_COMM_WORLD);
    MPI_Bcast(cbound.data(), NCHUNKS + 1, MPI_INT32_T,  0, MPI_COMM_WORLD);
#endif

    // ---- Hilbert-based chunk selection (all ranks compute identical result) ----
    vh.ramhdf_chunks = hil::select_hdf_chunks(
        vh.box_xr[0], vh.box_xr[1],
        vh.box_yr[0], vh.box_yr[1],
        vh.box_zr[0], vh.box_zr[1],
        NCHUNKS, levelmax, hbd);

    vh.hdf_chunk_boundary = cbound; // store for get_cell_ramhdf

    const std::int32_t nsel = static_cast<std::int32_t>(vh.ramhdf_chunks.size());

    if (myrank == 0)
        LOG() << "  Hilbert-selected HDF chunks: " << nsel << " / " << NCHUNKS;

    // ---- Cell count per selected chunk ----
    std::vector<std::int32_t> ncell_sel(nsel);
    for (std::int32_t fi = 0; fi < nsel; fi++)
    {
        const std::int32_t ci = vh.ramhdf_chunks[fi];
        ncell_sel[fi] = cbound[ci + 1] - cbound[ci];
    }

    // ---- Prefix sum ----
    std::vector<std::int32_t> prefix(nsel + 1, 0);
    for (std::int32_t fi = 0; fi < nsel; fi++)
        prefix[fi + 1] = prefix[fi] + ncell_sel[fi];
    const std::int32_t ntot_sel = prefix[nsel];

    // ---- Greedy load balance over selected chunks ----
    std::vector<std::int32_t> rfs(nprocs), rfe(nprocs);
    {
        int r = 0;
        rfs[0] = 0;
        for (std::int32_t fi = 0; fi < nsel; fi++)
        {
            if (r < nprocs - 1 &&
                prefix[fi + 1] >= static_cast<std::int64_t>(r + 1) * ntot_sel / nprocs)
            {
                rfe[r] = fi;
                r++;
                rfs[r] = fi + 1;
            }
        }
        rfe[r] = nsel - 1;
        for (int r2 = r + 1; r2 < nprocs; r2++)
        {
            rfs[r2] = nsel;
            rfe[r2] = nsel - 1; // start > end: empty
        }
    }

    vh.rank_hdf_start = rfs[myrank];
    vh.rank_hdf_end   = rfe[myrank];
    vh.ncell_local    = (rfs[myrank] <= rfe[myrank])
                            ? prefix[rfe[myrank] + 1] - prefix[rfs[myrank]]
                            : 0;

    if (myrank == 0)
    {
        for (int r = 0; r < nprocs; r++)
        {
            const std::int32_t nc = (rfs[r] <= rfe[r])
                                        ? prefix[rfe[r] + 1] - prefix[rfs[r]]
                                        : 0;
            LOG() << "  rank " << r << ": hdf_chunk_idx "
                  << rfs[r] << ".." << rfe[r] << "  ncell=" << nc;
        }
    }

#else
    if (myrank == 0)
    {
        LOG() << "HDF5 support not compiled (rebuild with -DUSE_HDF5=ON)";
        u_stop();
    }
#endif

    return ntot_all;
}

cell::CellArr get_cell_ramorg(raker::Settings &vh)
{

    std::ostringstream snap_ss;
    snap_ss << std::setfill('0') << std::setw(5) << vh.snap;
    const std::string snap_str = snap_ss.str();
    const std::string outdir = vh.raw_dir + "/output_" + snap_str;

    // ---- Parse info file ----
    std::ifstream info(outdir + "/info_" + snap_str + ".txt");
    if (!info)
    {
        LOG() << "Failed to open info file";
        u_stop();
    }

    auto parse_val = [](const std::string &s) -> std::int32_t
    {
        return std::stoi(s.substr(s.find('=') + 1));
    };
    std::string ln;
    std::getline(info, ln);
    const std::int32_t ncpu = parse_val(ln);
    std::getline(info, ln);
    const std::int32_t ndim = parse_val(ln);
    std::getline(info, ln);
    std::getline(info, ln);
    const std::int32_t levelmax = parse_val(ln);
    info.close();

    const std::int32_t twotondim = 1 << ndim;

    // ---- Fortran unformatted record helpers ----
    auto f_skip = [](std::FILE *fp)
    {
        std::int32_t len;
        std::fread(&len, 4, 1, fp);
        std::fseek(fp, len, SEEK_CUR);
        std::fread(&len, 4, 1, fp);
    };
    auto f_read_i32 = [](std::FILE *fp, std::int32_t *buf, std::int32_t n)
    {
        std::int32_t len;
        std::fread(&len, 4, 1, fp);
        std::fread(buf, 4, n, fp);
        std::fread(&len, 4, 1, fp);
    };
    auto f_read_f64 = [](std::FILE *fp, double *buf, std::int32_t n)
    {
        std::int32_t len;
        std::fread(&len, 4, 1, fp);
        std::fread(buf, 8, n, fp);
        std::fread(&len, 4, 1, fp);
    };

    // ---- AMR global header: nx, ny, nz, nboundary (from file 1) ----
    const std::string amr1 = outdir + "/amr_" + snap_str + ".out00001";
    std::FILE *fh1 = std::fopen(amr1.c_str(), "rb");
    if (!fh1)
    {
        LOG() << "Failed to open: " << amr1;
        u_stop();
    }
    std::int32_t buf3[3], nboundary;
    f_skip(fh1);
    f_skip(fh1);
    f_read_i32(fh1, buf3, 3);
    f_skip(fh1);
    f_skip(fh1);
    f_read_i32(fh1, &nboundary, 1);
    std::fclose(fh1);

    // Fortran: xbound = dble(nx/2) — integer division, so nx=1 -> 0, nx=2 -> 1
    const double xbound[3] = { static_cast<double>(buf3[0] / 2),
                               static_cast<double>(buf3[1] / 2),
                               static_cast<double>(buf3[2] / 2) };
    const std::int32_t ntot_dom = ncpu + nboundary;

    // ---- Pre-allocate output (upper bound; box filter may reduce actual count) ----
    cell::CellArr cells(vh.ncell_local);
    std::int32_t cell_idx = 0;

    // ---- Loop over assigned files (index into vh.ramorg_files) ----
    for (std::int32_t fi = vh.rank_files_start; fi <= vh.rank_files_end; fi++)
    {
        const std::int32_t icpu = vh.ramorg_files[fi];
        std::ostringstream cpu_ss;
        cpu_ss << std::setfill('0') << std::setw(5) << icpu;
        const std::string amr_file = outdir + "/amr_" + snap_str + ".out" + cpu_ss.str();
        const std::string hydro_file = outdir + "/hydro_" + snap_str + ".out" + cpu_ss.str();

        // -- AMR file: skip recs 1-21, read ngridfile (rec 22) --
        std::FILE *fa = std::fopen(amr_file.c_str(), "rb");
        if (!fa)
        {
            LOG() << "Failed to open: " << amr_file;
            u_stop();
        }
        for (int j = 0; j < 21; j++)
            f_skip(fa);

        std::vector<std::int32_t> ngridfile(ntot_dom * levelmax, 0);
        {
            std::int32_t len;
            std::fread(&len, 4, 1, fa);
            for (int lv = 0; lv < levelmax; lv++)
                std::fread(&ngridfile[lv * ntot_dom], 4, ncpu, fa);
            std::fread(&len, 4, 1, fa);
        }
        f_skip(fa); // rec 23
        if (nboundary > 0)
        {
            f_skip(fa);
            f_skip(fa);
            std::int32_t len;
            std::fread(&len, 4, 1, fa);
            for (int lv = 0; lv < levelmax; lv++)
                std::fread(&ngridfile[lv * ntot_dom + ncpu], 4, nboundary, fa);
            std::fread(&len, 4, 1, fa);
        }
        f_skip(fa);
        f_skip(fa);
        f_skip(fa);
        f_skip(fa);
        f_skip(fa);
        f_skip(fa);

        // -- Hydro file: read nvarh from rec 2, skip recs 1,3-6 --
        std::FILE *fh = std::fopen(hydro_file.c_str(), "rb");
        if (!fh)
        {
            LOG() << "Failed to open: " << hydro_file;
            u_stop();
        }
        std::int32_t nvarh;
        f_skip(fh);
        f_read_i32(fh, &nvarh, 1);
        for (int j = 0; j < 4; j++)
            f_skip(fh);
        if (nvarh < 5)
        {
            LOG() << "nvarh=" << nvarh << " < 5";
            u_stop();
        }

        // ---- Loop over levels ----
        for (int lv = 0; lv < levelmax; lv++)
        {
            const double dx = std::pow(0.5, lv + 1);
            const double dx2 = 0.5 * dx;

            // Sub-cell offsets within each parent grid (octant corners)
            double xc[8][3];
            for (int ind = 0; ind < twotondim; ind++)
            {
                const int iz = ind / 4;
                const int iy = (ind - 4 * iz) / 2;
                const int ix = ind - 4 * iz - 2 * iy;
                xc[ind][0] = (ix - 0.5) * dx;
                xc[ind][1] = (iy - 0.5) * dx;
                xc[ind][2] = (iz - 0.5) * dx;
            }

            const std::int32_t ngrida = ngridfile[lv * ntot_dom + (icpu - 1)];

            // Buffers filled only for domain icpu; zero-size when ngrida==0
            std::vector<double> xg_buf(ndim * ngrida);
            std::vector<std::int32_t> son_buf(twotondim * ngrida);
            std::vector<double> var_buf(twotondim * 5 * ngrida);

            // ---- Loop over all domains (AMR + hydro must stay in sync) ----
            for (int k = 0; k < ntot_dom; k++)
            {
                const std::int32_t ng = ngridfile[lv * ntot_dom + k];
                const bool mine = (k == icpu - 1) && (ngrida > 0);

                // AMR records (only when domain has grids)
                if (ng > 0)
                {
                    f_skip(fa);
                    f_skip(fa);
                    f_skip(fa); // 3 header
                    for (int d = 0; d < ndim; d++)
                    { // grid centres
                        if (mine)
                            f_read_f64(fa, &xg_buf[d * ngrida], ngrida);
                        else
                            f_skip(fa);
                    }
                    f_skip(fa); // father
                    for (int d = 0; d < 2 * ndim; d++)
                        f_skip(fa); // neighbours
                    for (int ind = 0; ind < twotondim; ind++)
                    { // son
                        if (mine)
                            f_read_i32(fa, &son_buf[ind * ngrida], ngrida);
                        else
                            f_skip(fa);
                    }
                    for (int ind = 0; ind < twotondim; ind++)
                        f_skip(fa); // cpu map
                    for (int ind = 0; ind < twotondim; ind++)
                        f_skip(fa); // ref map
                }

                // Hydro: 2 header records always, data only when domain has grids
                f_skip(fh);
                f_skip(fh);
                if (ng > 0)
                {
                    for (int ind = 0; ind < twotondim; ind++)
                    {
                        for (int ivar = 0; ivar < nvarh; ivar++)
                        {
                            if (mine && ivar < 5)
                                f_read_f64(fh, &var_buf[(ind * 5 + ivar) * ngrida], ngrida);
                            else
                                f_skip(fh);
                        }
                    }
                }
            }

            if (ngrida == 0)
                continue;

            // ---- Fill leaf cells — OMP parallel over grids ----
#ifdef RAKER_USE_OMP
#pragma omp parallel for schedule(static) if (ngrida > 512)
#endif
            for (int k = 0; k < ngrida; k++)
            {
                for (int ind = 0; ind < twotondim; ind++)
                {
                    if (son_buf[ind * ngrida + k] != 0)
                        continue; // not a leaf

                    const double cx = xg_buf[0 * ngrida + k] + xc[ind][0] - xbound[0];
                    const double cy = xg_buf[1 * ngrida + k] + xc[ind][1] - xbound[1];
                    const double cz = xg_buf[2 * ngrida + k] + xc[ind][2] - xbound[2];

                    if (cx + dx2 < vh.box_xr[0] || cx - dx2 > vh.box_xr[1] ||
                        cy + dx2 < vh.box_yr[0] || cy - dx2 > vh.box_yr[1] ||
                        cz + dx2 < vh.box_zr[0] || cz - dx2 > vh.box_zr[1])
                        continue;

                    int pos;
#ifdef RAKER_USE_OMP
#pragma omp atomic capture
#endif
                    pos = cell_idx++;

                    cells[pos].x = cx;
                    cells[pos].y = cy;
                    cells[pos].z = cz;
                    cells[pos].dx = dx;
                    cells[pos].lv = static_cast<cell::CP_I32>(lv + 1);
                    cells[pos].rho = var_buf[(ind * 5 + 0) * ngrida + k];
                    cells[pos].vx = var_buf[(ind * 5 + 1) * ngrida + k];
                    cells[pos].vy = var_buf[(ind * 5 + 2) * ngrida + k];
                    cells[pos].vz = var_buf[(ind * 5 + 3) * ngrida + k];
                    cells[pos].p = var_buf[(ind * 5 + 4) * ngrida + k];
                }
            }
        }

        std::fclose(fa);
        std::fclose(fh);
    }

    cells.resize(cell_idx);
    return cells;
}

cell::CellArr get_cell_ramhdf(raker::Settings &vh)
{
#ifdef RAKER_USE_HDF5
    if (vh.rank_hdf_start > vh.rank_hdf_end || vh.ncell_local == 0)
        return {};

    std::ostringstream snap_ss;
    snap_ss << std::setfill('0') << std::setw(5) << vh.snap;
    const std::string hdf_path = vh.hdf_dir + "/cell_" + snap_ss.str() + ".h5";

    hid_t file = H5Fopen(hdf_path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (file < 0) { LOG() << "Failed to open: " << hdf_path; u_stop(); }

    hid_t dset = H5Dopen(file, "/leaf/data", H5P_DEFAULT);
    if (dset < 0) { LOG() << "Cannot open /leaf/data"; u_stop(); }

    // ---- Compound memory type: 9 fields ----
    hid_t mem_type = H5Tcreate(H5T_COMPOUND, sizeof(HdfLeafCell));
    H5Tinsert(mem_type, "position_x", HOFFSET(HdfLeafCell, x),   H5T_NATIVE_DOUBLE);
    H5Tinsert(mem_type, "position_y", HOFFSET(HdfLeafCell, y),   H5T_NATIVE_DOUBLE);
    H5Tinsert(mem_type, "position_z", HOFFSET(HdfLeafCell, z),   H5T_NATIVE_DOUBLE);
    H5Tinsert(mem_type, "level",      HOFFSET(HdfLeafCell, lv),  H5T_NATIVE_INT);
    H5Tinsert(mem_type, "density",    HOFFSET(HdfLeafCell, rho), H5T_NATIVE_FLOAT);
    H5Tinsert(mem_type, "velocity_x", HOFFSET(HdfLeafCell, vx),  H5T_NATIVE_FLOAT);
    H5Tinsert(mem_type, "velocity_y", HOFFSET(HdfLeafCell, vy),  H5T_NATIVE_FLOAT);
    H5Tinsert(mem_type, "velocity_z", HOFFSET(HdfLeafCell, vz),  H5T_NATIVE_FLOAT);
    H5Tinsert(mem_type, "pressure",   HOFFSET(HdfLeafCell, p),   H5T_NATIVE_FLOAT);

    hid_t fspace = H5Dget_space(dset);

    const auto& cbound = vh.hdf_chunk_boundary;

    // Pre-allocate at upper bound; box filter may reduce actual count
    cell::CellArr cells(vh.ncell_local);
    std::int32_t cell_idx = 0;

    // ---- Loop over this rank's assigned chunks ----
    for (std::int32_t fi = vh.rank_hdf_start; fi <= vh.rank_hdf_end; fi++)
    {
        const std::int32_t ci    = vh.ramhdf_chunks[fi];
        const hsize_t      start = static_cast<hsize_t>(cbound[ci]);
        const hsize_t      count = static_cast<hsize_t>(cbound[ci + 1] - cbound[ci]);
        if (count == 0) continue;

        std::vector<HdfLeafCell> hbuf(count);
        hid_t mspace = H5Screate_simple(1, &count, nullptr);
        H5Sselect_hyperslab(fspace, H5S_SELECT_SET, &start, nullptr, &count, nullptr);
        H5Dread(dset, mem_type, mspace, fspace, H5P_DEFAULT, hbuf.data());
        H5Sclose(mspace);

        for (hsize_t i = 0; i < count; i++)
        {
            const HdfLeafCell &h = hbuf[i];

            const double hdx = 0.5 * std::pow(0.5, h.lv);
            if (h.x + hdx < vh.box_xr[0] || h.x - hdx > vh.box_xr[1] ||
                h.y + hdx < vh.box_yr[0] || h.y - hdx > vh.box_yr[1] ||
                h.z + hdx < vh.box_zr[0] || h.z - hdx > vh.box_zr[1])
                continue;

            cells[cell_idx].x   = h.x;
            cells[cell_idx].y   = h.y;
            cells[cell_idx].z   = h.z;
            cells[cell_idx].dx  = std::pow(0.5, h.lv);
            cells[cell_idx].lv  = static_cast<cell::CP_I32>(h.lv);
            cells[cell_idx].rho = static_cast<double>(h.rho);
            cells[cell_idx].vx  = static_cast<double>(h.vx);
            cells[cell_idx].vy  = static_cast<double>(h.vy);
            cells[cell_idx].vz  = static_cast<double>(h.vz);
            cells[cell_idx].p   = static_cast<double>(h.p);
            cell_idx++;
        }
    }

    H5Sclose(fspace);
    H5Tclose(mem_type);
    H5Dclose(dset);
    H5Fclose(file);

    cells.resize(cell_idx);
    return cells;
#else
    if (mpi_rank() == 0)
    {
        LOG() << "HDF5 support not compiled (rebuild with -DUSE_HDF5=ON)";
        u_stop();
    }
    return {};
#endif
}

cell::CellArr get_cell(raker::Settings &vh)
{
    if (vh.out_type == "ORG")
        return get_cell_ramorg(vh);
    else if (vh.out_type == "HDF")
        return get_cell_ramhdf(vh);
    else
    {
        LOG() << "Unknown out_type: " << vh.out_type;
        u_stop();
    }
    return {};
}

cell::CellArr read_cell(raker::Settings &vh)
{
    // Parse unit_l and unit_t from RAMSES info file (needed for T_min conversion)
    {
        std::ostringstream snap_ss;
        snap_ss << std::setfill('0') << std::setw(5) << vh.snap;
        const std::string info_path = vh.raw_dir + "/output_" + snap_ss.str()
                                    + "/info_" + snap_ss.str() + ".txt";
        std::ifstream info_f(info_path);
        if (info_f) {
            std::string ln;
            while (std::getline(info_f, ln)) {
                auto eq = ln.find('=');
                if (eq == std::string::npos) continue;
                const std::string key = trim(ln.substr(0, eq));
                if (key == "unit_l")
                    vh.unit_l = std::stod(trim(ln.substr(eq + 1)));
                else if (key == "unit_t")
                    vh.unit_t = std::stod(trim(ln.substr(eq + 1)));
            }
            LOG() << "  units: unit_l=" << vh.unit_l << " cm  unit_t=" << vh.unit_t << " s";
        } else {
            LOG() << "  WARNING: cannot open " << info_path
                  << " — unit_l/unit_t default to 1 (T_min conversion skipped)";
        }
    }

    get_totcell(vh);
    return get_cell(vh);
}