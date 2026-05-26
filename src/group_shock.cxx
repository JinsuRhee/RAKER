#include "group_shock.h"
#include "cell_hash.h"
#include "ghost_cell.h"
#include "utilities.h"
#include <algorithm>
#include <iomanip>
#include <numeric>
#include <sstream>
#include <unordered_map>
#include <vector>
#include <cmath>

#ifdef RAKER_USE_MPI
#include <mpi.h>
#endif

// ── Union-Find with iterative path compression ──────────────────────────────
namespace
{

    struct UF
    {
        std::vector<int> p;
        explicit UF(int n) : p(n) { std::iota(p.begin(), p.end(), 0); }

        int find(int x) noexcept
        {
            int root = x;
            while (p[root] != root)
                root = p[root];
            while (p[x] != root)
            {
                int nx = p[x];
                p[x] = root;
                x = nx;
            }
            return root;
        }

        void unite(int a, int b) noexcept
        {
            a = find(a);
            b = find(b);
            if (a != b)
                p[a] = b;
        }
    };

    struct GroupAccum
    {
        double mach_sum = 0.0;
        double mach_peak = 0.0;
        double area = 0.0;
        double x_sum = 0.0;
        double y_sum = 0.0;
        double z_sum = 0.0;
        int n = 0;
    };

} // namespace

// ── Main routine ─────────────────────────────────────────────────────────────

void group_shock(raker::Settings &vh, cell::CellArr &cells)
{
    int myrank = 0, nprocs = 1;
#ifdef RAKER_USE_MPI
    MPI_Comm_rank(MPI_COMM_WORLD, &myrank);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
#endif

    const int n_cell = static_cast<int>(cells.size());
    const double tol = vh.shock_set.group_mach_tol;

    // ── Step 1: collect shock cells ──────────────────────────────────────────
    std::vector<int> sc_idx;
    sc_idx.reserve(n_cell / 4);
    for (int i = 0; i < n_cell; i++)
        if (cells[i].shock_par >= 0)
            sc_idx.push_back(i);

    const int ns = static_cast<int>(sc_idx.size());

    // Per-rank: local shock cell count
    RLOG(myrank, nprocs) << "group_shock: " << ns << " local shock cells";

    {
        std::int64_t ns64 = ns, total64 = ns;
#ifdef RAKER_USE_MPI
        MPI_Reduce(&ns64, &total64, 1, MPI_INT64_T, MPI_SUM, 0, MPI_COMM_WORLD);
#endif
        LOG() << "group_shock: " << total64 << " total shock cells  (tol=" << tol << ")";
    }

    // NOTE: do NOT return early here even if ns==0.
    // All ranks must participate in the MPI collectives below (Exscan, Allreduce,
    // Allgather, etc.).  A rank with ns==0 simply contributes zeros.

    // ── Step 2: build hash (CellKey → sc_idx position) ──────────────────────
    std::unordered_map<cell::CellKey, int, cell::CellKeyHash> smap;
    smap.reserve(ns);
    for (int si = 0; si < ns; si++)
        smap[cell::cell_to_key(cells[sc_idx[si]])] = si;

    // ── Step 3: local Union-Find ─────────────────────────────────────────────
    UF uf(ns);
    for (int si = 0; si < ns; si++)
    {
        const cell::CellSt &c = cells[sc_idx[si]];
        const double mi = static_cast<double>(c.Mach);
        cell::CellKey nbrs[6];
        cell::face_neighbors(cell::cell_to_key(c), nbrs);
        for (const auto &nk : nbrs)
        {
            auto it = smap.find(nk);
            if (it == smap.end())
                continue;
            const int sj = it->second;
            const double mj = static_cast<double>(cells[sc_idx[sj]].Mach);
            if (std::abs(mi - mj) / std::max(mi, mj) <= tol)
                uf.unite(si, sj);
        }
    }

    // Map root → contiguous local group id
    std::unordered_map<int, int> root2lid;
    root2lid.reserve(ns / 4);
    for (int si = 0; si < ns; si++)
    {
        int r = uf.find(si);
        if (root2lid.find(r) == root2lid.end())
            root2lid[r] = static_cast<int>(root2lid.size());
    }
    const int n_local = static_cast<int>(root2lid.size());

    // Per-rank: local Union-Find result
    RLOG(myrank, nprocs) << "local UF done — " << n_local << " local groups";

    // local_gid(si) = local group id for shock cell si
    auto local_gid = [&](int si) -> int
    { return root2lid[uf.find(si)]; };

#ifdef RAKER_USE_MPI
    // ── Step 4: assign global IDs via prefix scan ────────────────────────────
    int offset = 0;
    MPI_Exscan(&n_local, &offset, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    // rank 0: offset remains 0 (MPI_Exscan result is undefined for rank 0)

    int total_groups = 0;
    MPI_Allreduce(&n_local, &total_groups, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

    auto global_gid = [&](int si) -> int
    { return offset + local_gid(si); };

    // ── Step 5: exchange boundary shock cells ────────────────────────────────
    // "Boundary" = shock cell whose at least one face-neighbor is absent from
    // local_map (i.e. might live on another rank).  Using local_map instead of
    // smap prevents exchanging ALL thin-shock cells (which have non-shock local
    // neighbors), keeping the Allgatherv buffer small.
    cell::CellHashMap local_map = cell::build_cell_hash(cells);

    constexpr int BPACK = 6;
    std::vector<double> bnd_buf;
    for (int si = 0; si < ns; si++)
    {
        const cell::CellSt &c = cells[sc_idx[si]];
        cell::CellKey nbrs[6];
        cell::face_neighbors(cell::cell_to_key(c), nbrs);
        bool is_bnd = false;
        for (const auto &nk : nbrs)
            if (local_map.find(nk) == local_map.end())
            {
                is_bnd = true;
                break;
            }
        if (!is_bnd)
            continue;
        bnd_buf.push_back(c.x);
        bnd_buf.push_back(c.y);
        bnd_buf.push_back(c.z);
        bnd_buf.push_back(static_cast<double>(c.lv));
        bnd_buf.push_back(static_cast<double>(global_gid(si)));
        bnd_buf.push_back(static_cast<double>(c.Mach));
    }
    const int my_nbnd = static_cast<int>(bnd_buf.size() / BPACK);

    // Per-rank: boundary cell count
    RLOG(myrank, nprocs) << "boundary shock cells: " << my_nbnd;

    std::vector<int> all_nbnd(nprocs);
    MPI_Allgather(&my_nbnd, 1, MPI_INT, all_nbnd.data(), 1, MPI_INT, MPI_COMM_WORLD);

    std::vector<int> bdispls(nprocs + 1, 0);
    std::vector<int> brcounts(nprocs);
    for (int r = 0; r < nprocs; r++)
    {
        brcounts[r] = all_nbnd[r] * BPACK;
        bdispls[r + 1] = bdispls[r] + brcounts[r];
    }
    std::vector<double> all_bnd(bdispls[nprocs]);
    MPI_Allgatherv(bnd_buf.data(), my_nbnd * BPACK, MPI_DOUBLE,
                   all_bnd.data(), brcounts.data(), bdispls.data(),
                   MPI_DOUBLE, MPI_COMM_WORLD);
    bnd_buf.clear();

    // Precompute rank-of-cell lookup
    const int total_bnd = bdispls[nprocs] / BPACK;
    std::vector<int> cell_rank(total_bnd);
    for (int r = 0; r < nprocs; r++)
        for (int bi = bdispls[r] / BPACK; bi < bdispls[r + 1] / BPACK; bi++)
            cell_rank[bi] = r;

    // ── Step 6: find cross-rank merge pairs ──────────────────────────────────
    std::vector<int> pair_local; // packed as [gid_A, gid_B, ...]
    for (int bi = 0; bi < total_bnd; bi++)
    {
        if (cell_rank[bi] == myrank)
            continue;
        const double *bd = &all_bnd[bi * BPACK];
        const int blv = static_cast<int>(bd[3]);
        const int bgid = static_cast<int>(bd[4]);
        const double bmach = bd[5];

        cell::CellKey bkey = cell::pos_to_key(bd[0], bd[1], bd[2], blv);
        cell::CellKey nbrs[6];
        cell::face_neighbors(bkey, nbrs);
        for (const auto &nk : nbrs)
        {
            auto it = smap.find(nk);
            if (it == smap.end())
                continue;
            const int sj = it->second;
            const double mj = static_cast<double>(cells[sc_idx[sj]].Mach);
            if (std::abs(bmach - mj) / std::max(bmach, mj) <= tol)
            {
                pair_local.push_back(bgid);
                pair_local.push_back(global_gid(sj));
            }
        }
    }
    all_bnd.clear();

    // ── Step 7: allgatherv merge pairs, then global Union-Find ───────────────
    const int my_npairs = static_cast<int>(pair_local.size() / 2);
    std::vector<int> all_npairs(nprocs);
    MPI_Allgather(&my_npairs, 1, MPI_INT, all_npairs.data(), 1, MPI_INT, MPI_COMM_WORLD);

    std::vector<int> pdispls(nprocs + 1, 0);
    std::vector<int> prcounts(nprocs);
    for (int r = 0; r < nprocs; r++)
    {
        prcounts[r] = all_npairs[r] * 2;
        pdispls[r + 1] = pdispls[r] + prcounts[r];
    }
    std::vector<int> all_pairs(pdispls[nprocs]);
    MPI_Allgatherv(pair_local.data(), my_npairs * 2, MPI_INT,
                   all_pairs.data(), prcounts.data(), pdispls.data(),
                   MPI_INT, MPI_COMM_WORLD);
    pair_local.clear();

    // All ranks apply the same global Union-Find → consistent group assignment
    UF guf(total_groups);
    const int npairs_total = static_cast<int>(all_pairs.size() / 2);
    for (int pi = 0; pi < npairs_total; pi++)
        guf.unite(all_pairs[pi * 2], all_pairs[pi * 2 + 1]);
    all_pairs.clear();

    LOG() << "group_shock: global UF — "
          << total_groups << " pre-merge groups  "
          << npairs_total << " cross-rank pairs";

    // Write final group id back into shock_par
    for (int si = 0; si < ns; si++)
        cells[sc_idx[si]].shock_par = guf.find(global_gid(si));

    // Per-rank: done with group assignment
    RLOG(myrank, nprocs) << "group assignment done";

#else
    // Single-rank: local group id is final
    for (int si = 0; si < ns; si++)
        cells[sc_idx[si]].shock_par = local_gid(si);
    const int total_groups = n_local;
    (void)total_groups;
#endif

    // ── Step 8: accumulate per-group statistics ──────────────────────────────
    std::unordered_map<int, GroupAccum> accum;
    accum.reserve(n_local);
    for (int si = 0; si < ns; si++)
    {
        const cell::CellSt &c = cells[sc_idx[si]];
        GroupAccum &a = accum[c.shock_par];
        const double m = static_cast<double>(c.Mach);
        a.n++;
        a.mach_sum += m;
        a.mach_peak = std::max(a.mach_peak, m);
        a.area += c.dx * c.dx;
        a.x_sum += c.x;
        a.y_sum += c.y;
        a.z_sum += c.z;
    }

#ifdef RAKER_USE_MPI
    // ── Step 9: gather stats to rank 0 and print catalog ────────────────────
    // Pack: [group_id, n, mach_sum, mach_peak, area, x_sum, y_sum, z_sum]
    constexpr int GPACK = 8;
    std::vector<double> gstat;
    gstat.reserve(accum.size() * GPACK);
    for (auto &[gid_f, a] : accum)
    {
        gstat.push_back(static_cast<double>(gid_f));
        gstat.push_back(static_cast<double>(a.n));
        gstat.push_back(a.mach_sum);
        gstat.push_back(a.mach_peak);
        gstat.push_back(a.area);
        gstat.push_back(a.x_sum);
        gstat.push_back(a.y_sum);
        gstat.push_back(a.z_sum);
    }
    const int my_ng = static_cast<int>(gstat.size() / GPACK);

    std::vector<int> all_ng(nprocs);
    MPI_Gather(&my_ng, 1, MPI_INT, all_ng.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);

    if (myrank == 0)
    {
        std::vector<int> gdispls(nprocs + 1, 0);
        std::vector<int> grcounts(nprocs);
        for (int r = 0; r < nprocs; r++)
        {
            grcounts[r] = all_ng[r] * GPACK;
            gdispls[r + 1] = gdispls[r] + grcounts[r];
        }
        std::vector<double> all_gstat(gdispls[nprocs]);
        MPI_Gatherv(gstat.data(), my_ng * GPACK, MPI_DOUBLE,
                    all_gstat.data(), grcounts.data(), gdispls.data(),
                    MPI_DOUBLE, 0, MPI_COMM_WORLD);

        // Merge contributions from all ranks into final map
        std::unordered_map<int, GroupAccum> final_acc;
        const int total_entries = gdispls[nprocs] / GPACK;
        for (int ei = 0; ei < total_entries; ei++)
        {
            const double *ep = &all_gstat[ei * GPACK];
            GroupAccum &a = final_acc[static_cast<int>(ep[0])];
            a.n += static_cast<int>(ep[1]);
            a.mach_sum += ep[2];
            a.mach_peak = std::max(a.mach_peak, ep[3]);
            a.area += ep[4];
            a.x_sum += ep[5];
            a.y_sum += ep[6];
            a.z_sum += ep[7];
        }

        // Sort by peak Mach descending
        std::vector<std::pair<int, GroupAccum *> > sorted;
        sorted.reserve(final_acc.size());
        for (auto &[gid_f, a] : final_acc)
            sorted.emplace_back(gid_f, &a);
        std::sort(sorted.begin(), sorted.end(),
                  [](const auto &x, const auto &y)
                  { return x.second->mach_peak > y.second->mach_peak; });

        LOG() << "  Shock Catalog: " << sorted.size() << " groups";
        LOG() << "  "
              << std::setw(8) << "group_id"
              << std::setw(8) << "n_cells"
              << std::setw(10) << "Mach_pk"
              << std::setw(10) << "Mach_mn"
              << std::setw(10) << "cx"
              << std::setw(10) << "cy"
              << std::setw(10) << "cz"
              << std::setw(12) << "area";
        for (auto &[gid_f, ap] : sorted)
        {
            const GroupAccum &a = *ap;
            const double inv_n = 1.0 / a.n;
            LOG() << "  "
                  << std::setw(8) << gid_f
                  << std::setw(8) << a.n
                  << std::setw(10) << std::fixed << std::setprecision(3) << a.mach_peak
                  << std::setw(10) << a.mach_sum * inv_n
                  << std::setw(10) << a.x_sum * inv_n
                  << std::setw(10) << a.y_sum * inv_n
                  << std::setw(10) << a.z_sum * inv_n
                  << std::setw(12) << std::scientific << std::setprecision(3) << a.area;
        }
        LOG() << "  group_shock done";
    }
    else
    {
        MPI_Gatherv(gstat.data(), my_ng * GPACK, MPI_DOUBLE,
                    nullptr, nullptr, nullptr, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    }
#else
    // Single rank: print directly
    std::vector<std::pair<int, GroupAccum *> > sorted;
    sorted.reserve(accum.size());
    for (auto &[gid_f, a] : accum)
        sorted.emplace_back(gid_f, &a);
    std::sort(sorted.begin(), sorted.end(),
              [](const auto &x, const auto &y)
              { return x.second->mach_peak > y.second->mach_peak; });

    //    LOG() << "  Shock Catalog: " << sorted.size() << " groups";
    //    LOG() << "  "
    //          << std::setw(8)  << "group_id"
    //          << std::setw(8)  << "n_cells"
    //          << std::setw(10) << "Mach_pk"
    //          << std::setw(10) << "Mach_mn"
    //          << std::setw(10) << "cx"
    //          << std::setw(10) << "cy"
    //          << std::setw(10) << "cz"
    //          << std::setw(12) << "area";
    //    for (auto &[gid_f, ap] : sorted) {
    //        const GroupAccum &a = *ap;
    //        const double inv_n  = 1.0 / a.n;
    //        LOG() << "  "
    //              << std::setw(8)  << gid_f
    //              << std::setw(8)  << a.n
    //              << std::setw(10) << std::fixed << std::setprecision(3) << a.mach_peak
    //              << std::setw(10) << a.mach_sum * inv_n
    //              << std::setw(10) << a.x_sum * inv_n
    //              << std::setw(10) << a.y_sum * inv_n
    //              << std::setw(10) << a.z_sum * inv_n
    //              << std::setw(12) << std::scientific << std::setprecision(3) << a.area;
    //    }
    LOG() << "  group_shock done";
#endif
}
