// save_shock.cxx
//
// Writes two binary files (native endian) to vh.out_dir:
//
// shock.dat  ─────────────────────────────────────────────────────────────────
//   [4]  magic     char[4]  "RKSC"
//   [4]  version   int32    3
//   [8]  n_cells   int64    total cells across all ranks (ALL cells, not just shock)
//   [4]  rec_bytes int32    80  (bytes per record)
//   --- records, sorted by group_id (non-shock cells have group_id=-1, listed first) ---
//   per record (80 bytes):
//     [8] x        double
//     [8] y        double
//     [8] z        double
//     [8] rho      double
//     [8] p        double
//     [8] T        double
//     [8] divV     double
//     [8] S        double
//     [4] Mach     float    (0 for non-shock cells)
//     [4] lv       int32
//     [4] group_id int32    (-1 for non-shock cells)
//     [4] is_shock int32    1 if shock cell, 0 otherwise
//
// shock_group.dat ─────────────────────────────────────────────────────────────
//   [4]  magic     char[4]  "RKSG"
//   [4]  version   int32    1
//   [4]  n_groups  int32
//   --- per-group records, sorted by mach_peak desc, sequential ---
//   fixed header (112 bytes):  4×int32 + 12×double
//     [4]  group_id   int32
//     [4]  n_cells    int32
//     [4]  n_boundary int32
//     [4]  pad        int32    0
//     [8]  mach_peak  double
//     [8]  mach_mean  double
//     [8]  cx         double   centroid x
//     [8]  cy         double
//     [8]  cz         double
//     [8]  area       double   sum(dx^2) — shock surface area in code units
//     [8]  xmin       double   bounding box
//     [8]  xmax       double
//     [8]  ymin       double
//     [8]  ymax       double
//     [8]  zmin       double
//     [8]  zmax       double
//   variable: n_boundary × 12 bytes of boundary cell positions
//     [4]  x   float
//     [4]  y   float
//     [4]  z   float
//
// "Boundary cell" = shock cell whose at least one face-neighbor is not in the
// same shock group (or absent).  For a 1-cell-thick shock surface this covers
// all surface cells; for thicker shocks it gives the outer shell.
//
// shock_boundary.dat ──────────────────────────────────────────────────────────
//   [4]  magic    char[4]  "RKBD"
//   [4]  version  int32    1
//   [8]  n_total  int64    total boundary cells across all groups
//   --- flat records, sorted by group_id ---
//   per record (16 bytes):
//     [4]  group_id  int32
//     [4]  x         float
//     [4]  y         float
//     [4]  z         float

#include "save_shock.h"
#include "cell_hash.h"
#include "ghost_cell.h"
#include "utilities.h"
#include <algorithm>
#include <cstring>
#include <cstdio>
#include <cmath>
#include <filesystem>
#include <numeric>
#include <unordered_map>
#include <vector>

#ifdef RAKER_USE_MPI
#include <mpi.h>
#endif

namespace {

struct GAccum {
    int    n         = 0;
    double mach_sum  = 0.0, mach_peak = 0.0;
    double x_sum     = 0.0, y_sum     = 0.0, z_sum = 0.0;
    double area      = 0.0;
    double xmin =  1e30, xmax = -1e30;
    double ymin =  1e30, ymax = -1e30;
    double zmin =  1e30, zmax = -1e30;
    std::vector<float> bnd_xyz;  // flat: x0,y0,z0, x1,y1,z1, ...
};

} // namespace

void save_shock(raker::Settings &vh, cell::CellArr &cells)
{
    int myrank = 0, nprocs = 1;
#ifdef RAKER_USE_MPI
    MPI_Comm_rank(MPI_COMM_WORLD, &myrank);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
#endif

    const int n_cell = static_cast<int>(cells.size());

    // ── Collect shock cells (for group stats + boundary detection only) ──────
    std::vector<int> shock_idx;
    shock_idx.reserve(n_cell / 8);
    for (int i = 0; i < n_cell; i++)
        if (cells[i].shock_par >= 0)
            shock_idx.push_back(i);
    const int ns_shock = static_cast<int>(shock_idx.size());

    // ── Hash for boundary detection: CellKey → cells[] index ────────────────
    std::unordered_map<cell::CellKey, int, cell::CellKeyHash> smap;
    smap.reserve(ns_shock);
    for (int si = 0; si < ns_shock; si++)
        smap[cell::cell_to_key(cells[shock_idx[si]])] = shock_idx[si];

    // ── Per-group accumulator ────────────────────────────────────────────────
    std::unordered_map<int, GAccum> ga;
    ga.reserve(ns_shock / 8);

    for (int si = 0; si < ns_shock; si++) {
        const cell::CellSt &c = cells[shock_idx[si]];
        const int    gid = c.shock_par;
        const double m   = static_cast<double>(c.Mach);
        GAccum &a = ga[gid];
        a.n++;
        a.mach_sum  += m;
        a.mach_peak  = std::max(a.mach_peak, m);
        a.x_sum += c.x; a.y_sum += c.y; a.z_sum += c.z;
        a.area  += c.dx * c.dx;
        a.xmin = std::min(a.xmin, c.x); a.xmax = std::max(a.xmax, c.x);
        a.ymin = std::min(a.ymin, c.y); a.ymax = std::max(a.ymax, c.y);
        a.zmin = std::min(a.zmin, c.z); a.zmax = std::max(a.zmax, c.z);

        // Boundary: any face-neighbor absent or in a different group
        cell::CellKey nbrs[6];
        cell::face_neighbors(cell::cell_to_key(c), nbrs);
        for (const auto &nk : nbrs) {
            auto it = smap.find(nk);
            if (it == smap.end() || cells[it->second].shock_par != gid) {
                a.bnd_xyz.push_back(static_cast<float>(c.x));
                a.bnd_xyz.push_back(static_cast<float>(c.y));
                a.bnd_xyz.push_back(static_cast<float>(c.z));
                break;
            }
        }
    }

    // ── Pack ALL cells into 80-byte records, sorted locally by group_id ───────
    // Non-shock cells (shock_par=-1) sort before shock cells.
    const int ns = n_cell;
    std::vector<int> sc_order(ns);
    std::iota(sc_order.begin(), sc_order.end(), 0);
    std::sort(sc_order.begin(), sc_order.end(), [&](int a, int b) {
        return cells[a].shock_par < cells[b].shock_par;
    });
    std::vector<char> rec_buf(static_cast<size_t>(ns) * 80);
    for (int oi = 0; oi < ns; oi++) {
        const cell::CellSt &c = cells[sc_order[oi]];
        char *r = rec_buf.data() + static_cast<size_t>(oi) * 80;
        const double  x    = c.x,  y   = c.y,  z    = c.z;
        const double  rho  = static_cast<double>(c.rho);
        const double  p    = static_cast<double>(c.p);
        const double  T    = static_cast<double>(c.T);
        const double  divV = static_cast<double>(c.divV);
        const double  S    = static_cast<double>(c.S);
        const float   mach = static_cast<float> (c.Mach);
        const int32_t lv   = static_cast<int32_t>(c.lv);
        const int32_t gid  = c.shock_par;
        const int32_t issh = (c.shock_par >= 0) ? 1 : 0;
        std::memcpy(r+ 0, &x,    8);
        std::memcpy(r+ 8, &y,    8);
        std::memcpy(r+16, &z,    8);
        std::memcpy(r+24, &rho,  8);
        std::memcpy(r+32, &p,    8);
        std::memcpy(r+40, &T,    8);
        std::memcpy(r+48, &divV, 8);
        std::memcpy(r+56, &S,    8);
        std::memcpy(r+64, &mach, 4);
        std::memcpy(r+68, &lv,   4);
        std::memcpy(r+72, &gid,  4);
        std::memcpy(r+76, &issh, 4);
    }

    // Group stats: 15 doubles per group entry
    // [gid, n, mach_sum, mach_peak, x_sum,y_sum,z_sum, area,
    //  xmin,xmax,ymin,ymax,zmin,zmax, n_bnd]
    constexpr int GPACK = 15;
    std::vector<double> g_buf;
    g_buf.reserve(ga.size() * GPACK);
    for (auto &[gid, a] : ga) {
        g_buf.push_back(static_cast<double>(gid));
        g_buf.push_back(static_cast<double>(a.n));
        g_buf.push_back(a.mach_sum);       g_buf.push_back(a.mach_peak);
        g_buf.push_back(a.x_sum);          g_buf.push_back(a.y_sum);   g_buf.push_back(a.z_sum);
        g_buf.push_back(a.area);
        g_buf.push_back(a.xmin);           g_buf.push_back(a.xmax);
        g_buf.push_back(a.ymin);           g_buf.push_back(a.ymax);
        g_buf.push_back(a.zmin);           g_buf.push_back(a.zmax);
        g_buf.push_back(static_cast<double>(a.bnd_xyz.size() / 3));
    }
    const int my_ng = static_cast<int>(g_buf.size() / GPACK);

    // Boundary cells: 4 doubles per cell  [gid, x, y, z]
    constexpr int BPACK = 4;
    std::vector<double> b_buf;
    b_buf.reserve(ga.size() * 16 * BPACK);
    for (auto &[gid, a] : ga) {
        const double dgid = static_cast<double>(gid);
        for (int k = 0; k + 2 < static_cast<int>(a.bnd_xyz.size()); k += 3) {
            b_buf.push_back(dgid);
            b_buf.push_back(a.bnd_xyz[k]);
            b_buf.push_back(a.bnd_xyz[k+1]);
            b_buf.push_back(a.bnd_xyz[k+2]);
        }
    }
    const int my_nb = static_cast<int>(b_buf.size() / BPACK);

    // ── Create output directory (all ranks) ──────────────────────────────────
    std::filesystem::create_directories(vh.out_dir);
    const std::filesystem::path out(vh.out_dir);

    std::ostringstream snap_ss;
    snap_ss << std::setfill('0') << std::setw(5) << vh.snap;
    const std::string snap_str = snap_ss.str();

    // ── Write shock.dat: rank 0 writes, others stream via MPI_Send ────────────
    // MPI-IO is avoided because /data100 is NFS and concurrent parallel writes
    // to the same file cause hangs.  Rank 0 receives each rank's rec_buf in
    // 128 MB chunks and fwrites them sequentially.
    {
        int64_t total_n = static_cast<int64_t>(ns);
        const std::string path = (out / ("shock_" + snap_str + ".dat")).string();
        const int32_t REC = 80;

#ifdef RAKER_USE_MPI
        {
            int64_t local_n = ns;
            MPI_Allreduce(&local_n, &total_n, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
        }
        LOG() << "save_shock: writing results → " << vh.out_dir;
        LOG() << "save_shock: writing shock.dat  (" << total_n << " cells, "
              << (total_n * REC / (1024*1024)) << " MB)  sequential ring write...";

        constexpr size_t CHUNK = 128ULL * 1024 * 1024;  // 128 MB per send/recv

        if (myrank == 0) {
            FILE *fp = fopen(path.c_str(), "wb");
            if (!fp) { LOG() << "save_shock: [ERROR] cannot open " << path; MPI_Abort(MPI_COMM_WORLD, 1); }

            const char    magic[4]  = {'R','K','S','C'};
            const int32_t version   = 3;
            const int64_t n_total_w = total_n;
            fwrite(magic,       1,               4, fp);
            fwrite(&version,    sizeof(int32_t), 1, fp);
            fwrite(&n_total_w,  sizeof(int64_t), 1, fp);
            fwrite(&REC,        sizeof(int32_t), 1, fp);

            // Write rank 0's own data
            if (ns > 0) fwrite(rec_buf.data(), REC, ns, fp);

            // Receive and write from ranks 1..nprocs-1 one at a time
            std::vector<char> tmp(CHUNK);
            for (int r = 1; r < nprocs; r++) {
                int64_t other_ns = 0;
                MPI_Recv(&other_ns, 1, MPI_INT64_T, r, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                const size_t total_bytes = static_cast<size_t>(other_ns) * REC;
                for (size_t off = 0; off < total_bytes; off += CHUNK) {
                    const int sz = static_cast<int>(std::min(CHUNK, total_bytes - off));
                    MPI_Recv(tmp.data(), sz, MPI_BYTE, r, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                    fwrite(tmp.data(), 1, sz, fp);
                }
                LOG() << "save_shock: shock.dat  rank " << r << "/" << (nprocs-1) << " received";
            }
            fclose(fp);
        } else {
            // Send our rec_buf to rank 0 in 128 MB chunks
            int64_t local_ns = ns;
            MPI_Send(&local_ns, 1, MPI_INT64_T, 0, 0, MPI_COMM_WORLD);
            const size_t total_bytes = static_cast<size_t>(ns) * REC;
            for (size_t off = 0; off < total_bytes; off += CHUNK) {
                const int sz = static_cast<int>(std::min(CHUNK, total_bytes - off));
                MPI_Send(rec_buf.data() + off, sz, MPI_BYTE, 0, 1, MPI_COMM_WORLD);
            }
        }
        MPI_Barrier(MPI_COMM_WORLD);

#else
        FILE *fp = fopen(path.c_str(), "wb");
        if (!fp) { LOG() << "save_shock: [ERROR] cannot open " << path; return; }
        const char    magic[4]  = {'R','K','S','C'};
        const int32_t version   = 3;
        const int64_t n_total_w = total_n;
        fwrite(magic,       1,               4, fp);
        fwrite(&version,    sizeof(int32_t), 1, fp);
        fwrite(&n_total_w,  sizeof(int64_t), 1, fp);
        fwrite(&REC,        sizeof(int32_t), 1, fp);
        if (ns > 0) fwrite(rec_buf.data(), REC, ns, fp);
        LOG() << "save_shock: writing results → " << vh.out_dir;
        fclose(fp);
#endif
        LOG() << "save_shock: saved " << path << "  (" << total_n << " cells total)";
    }

    // ── Gather group stats + boundary cells to rank 0 ─────────────────────────
    std::vector<double> gathered_g, gathered_b;
    std::unordered_map<int, GAccum> merged_ga;
    std::unordered_map<int, GAccum> *write_ga = &ga;

#ifdef RAKER_USE_MPI
    {
        auto make_displs = [&](const std::vector<int> &cnt, int stride,
                               std::vector<int> &rc, std::vector<int> &dis) {
            rc.resize(nprocs); dis.resize(nprocs + 1, 0);
            for (int r = 0; r < nprocs; r++) { rc[r] = cnt[r]*stride; dis[r+1] = dis[r]+rc[r]; }
        };
        std::vector<int> cnt_g(nprocs), cnt_b(nprocs);
        MPI_Gather(&my_ng, 1, MPI_INT, cnt_g.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);
        MPI_Gather(&my_nb, 1, MPI_INT, cnt_b.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);
        std::vector<int> rc_g, dis_g, rc_b, dis_b;
        if (myrank == 0) {
            make_displs(cnt_g, GPACK, rc_g, dis_g);
            make_displs(cnt_b, BPACK, rc_b, dis_b);
            gathered_g.resize(dis_g[nprocs]);
            gathered_b.resize(dis_b[nprocs]);
        }
        MPI_Gatherv(g_buf.data(), my_ng*GPACK, MPI_DOUBLE,
                    gathered_g.data(), rc_g.data(), dis_g.data(), MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Gatherv(b_buf.data(), my_nb*BPACK, MPI_DOUBLE,
                    gathered_b.data(), rc_b.data(), dis_b.data(), MPI_DOUBLE, 0, MPI_COMM_WORLD);
    }
    if (myrank != 0) return;

    // Merge group stats from all ranks
    const int total_ge = static_cast<int>(gathered_g.size()) / GPACK;
    merged_ga.reserve(total_ge);
    for (int ei = 0; ei < total_ge; ei++) {
        const double *ep = &gathered_g[ei * GPACK];
        const int gid = static_cast<int>(ep[0]);
        GAccum &a = merged_ga[gid];
        a.n        += static_cast<int>(ep[1]);
        a.mach_sum += ep[2];  a.mach_peak = std::max(a.mach_peak, ep[3]);
        a.x_sum += ep[4];     a.y_sum += ep[5];   a.z_sum += ep[6];
        a.area  += ep[7];
        a.xmin = std::min(a.xmin, ep[8]);  a.xmax = std::max(a.xmax, ep[9]);
        a.ymin = std::min(a.ymin, ep[10]); a.ymax = std::max(a.ymax, ep[11]);
        a.zmin = std::min(a.zmin, ep[12]); a.zmax = std::max(a.zmax, ep[13]);
    }
    const int total_be = static_cast<int>(gathered_b.size()) / BPACK;
    for (int bi = 0; bi < total_be; bi++) {
        const double *bp = &gathered_b[bi * BPACK];
        const int gid = static_cast<int>(bp[0]);
        GAccum &a = merged_ga[gid];
        a.bnd_xyz.push_back(static_cast<float>(bp[1]));
        a.bnd_xyz.push_back(static_cast<float>(bp[2]));
        a.bnd_xyz.push_back(static_cast<float>(bp[3]));
    }
    write_ga = &merged_ga;
#endif

    // ── Write shock_group.dat ────────────────────────────────────────────────
    {
        const std::string path = (out / ("shock_group_" + snap_str + ".dat")).string();
        FILE *fp = fopen(path.c_str(), "wb");
        if (!fp) { LOG() << "save_shock: [ERROR] cannot open " << path; return; }

        // Sort groups by mach_peak descending
        std::vector<int> gids;
        gids.reserve(write_ga->size());
        for (auto &[gid, a] : *write_ga) gids.push_back(gid);
        std::sort(gids.begin(), gids.end(), [&](int a, int b) {
            return (*write_ga)[a].mach_peak > (*write_ga)[b].mach_peak;
        });
        const int32_t n_groups = static_cast<int32_t>(gids.size());

        const char    magic[4] = {'R','K','S','G'};
        const int32_t version  = 1;
        fwrite(magic,     1,               4, fp);
        fwrite(&version,  sizeof(int32_t), 1, fp);
        fwrite(&n_groups, sizeof(int32_t), 1, fp);

        for (int gid : gids) {
            const GAccum &a      = (*write_ga)[gid];
            const int32_t gid32  = static_cast<int32_t>(gid);
            const int32_t nc     = static_cast<int32_t>(a.n);
            const int32_t nb     = static_cast<int32_t>(a.bnd_xyz.size() / 3);
            const int32_t pad    = 0;
            const double  mm     = a.mach_sum / a.n;
            const double  cx     = a.x_sum    / a.n;
            const double  cy     = a.y_sum    / a.n;
            const double  cz     = a.z_sum    / a.n;

            fwrite(&gid32,      sizeof(int32_t), 1, fp);
            fwrite(&nc,         sizeof(int32_t), 1, fp);
            fwrite(&nb,         sizeof(int32_t), 1, fp);
            fwrite(&pad,        sizeof(int32_t), 1, fp);
            fwrite(&a.mach_peak,sizeof(double),  1, fp);
            fwrite(&mm,         sizeof(double),  1, fp);
            fwrite(&cx,         sizeof(double),  1, fp);
            fwrite(&cy,         sizeof(double),  1, fp);
            fwrite(&cz,         sizeof(double),  1, fp);
            fwrite(&a.area,     sizeof(double),  1, fp);
            fwrite(&a.xmin,     sizeof(double),  1, fp);
            fwrite(&a.xmax,     sizeof(double),  1, fp);
            fwrite(&a.ymin,     sizeof(double),  1, fp);
            fwrite(&a.ymax,     sizeof(double),  1, fp);
            fwrite(&a.zmin,     sizeof(double),  1, fp);
            fwrite(&a.zmax,     sizeof(double),  1, fp);

            if (nb > 0)
                fwrite(a.bnd_xyz.data(), sizeof(float), a.bnd_xyz.size(), fp);
        }
        fclose(fp);
        LOG() << "save_shock: saved " << path << "  (" << n_groups << " groups)";
    }

    // ── Write shock_boundary.dat ─────────────────────────────────────────────
    {
        const std::string path = (out / ("shock_boundary_" + snap_str + ".dat")).string();
        FILE *fp = fopen(path.c_str(), "wb");
        if (!fp) { LOG() << "save_shock: [ERROR] cannot open " << path; return; }

        // Sort groups by group_id ascending for flat boundary file
        std::vector<int> bgids;
        bgids.reserve(write_ga->size());
        for (auto &[gid, a] : *write_ga) bgids.push_back(gid);
        std::sort(bgids.begin(), bgids.end());

        int64_t n_total_b = 0;
        for (int gid : bgids)
            n_total_b += static_cast<int64_t>((*write_ga)[gid].bnd_xyz.size() / 3);

        const char    magic[4] = {'R','K','B','D'};
        const int32_t version  = 1;
        fwrite(magic,     1,               4, fp);
        fwrite(&version,  sizeof(int32_t), 1, fp);
        fwrite(&n_total_b,sizeof(int64_t), 1, fp);

        for (int gid : bgids) {
            const GAccum &a   = (*write_ga)[gid];
            const int32_t gid32 = static_cast<int32_t>(gid);
            const int nb = static_cast<int>(a.bnd_xyz.size() / 3);
            for (int k = 0; k < nb; k++) {
                fwrite(&gid32,           sizeof(int32_t), 1, fp);
                fwrite(&a.bnd_xyz[k*3+0],sizeof(float),   1, fp);
                fwrite(&a.bnd_xyz[k*3+1],sizeof(float),   1, fp);
                fwrite(&a.bnd_xyz[k*3+2],sizeof(float),   1, fp);
            }
        }
        fclose(fp);
        LOG() << "save_shock: saved " << path << "  (" << n_total_b << " boundary cells)";
    }
}
