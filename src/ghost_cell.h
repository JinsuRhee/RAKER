#pragma once
#include "global.h"
#include "cell_hash.h"
#include "utilities.h"
#ifdef RAKER_USE_MPI
#include <mpi.h>
#endif
#include <cmath>
#include <unordered_map>
#include <unordered_set>

namespace cell {

// Returns the 6 face-neighbor keys of `key` at the same AMR level.
// Indices wrap periodically within [0, 2^lv).
inline void face_neighbors(const CellKey& k, CellKey out[6]) noexcept {
    const std::int32_t n  = 1 << k.lv;
    const std::int32_t lv = k.lv;
    out[0] = { (k.i + 1) % n,     k.j,               k.k,               lv };
    out[1] = { (k.i - 1 + n) % n, k.j,               k.k,               lv };
    out[2] = { k.i,               (k.j + 1) % n,     k.k,               lv };
    out[3] = { k.i,               (k.j - 1 + n) % n, k.k,               lv };
    out[4] = { k.i,               k.j,               (k.k + 1) % n,     lv };
    out[5] = { k.i,               k.j,               (k.k - 1 + n) % n, lv };
}

// ---- Internal helpers for ghost cell synthesis ----

// Build a same-level ghost at position F by copying a coarser cell's values.
// (constant / 0th-order interpolation: treat coarser cell as 8 identical sub-cells)
inline CellSt synthesize_from_coarser(const CellSt& src, const CellKey& F) noexcept {
    const double dx = std::pow(0.5, F.lv);
    CellSt g{};
    g.x   = (F.i + 0.5) * dx;
    g.y   = (F.j + 0.5) * dx;
    g.z   = (F.k + 0.5) * dx;
    g.dx  = dx;
    g.lv  = F.lv;
    g.rho = src.rho;
    g.vx  = src.vx;
    g.vy  = src.vy;
    g.vz  = src.vz;
    g.p   = src.p;
    return g;
}

// Build a same-level ghost at position F by aggregating N finer children.
// rho, p: arithmetic mean (equal sub-cell volumes)
// vx, vy, vz: density-weighted mean
inline CellSt synthesize_from_finer(const CellSt* ch, int n,
                                    const CellKey& F) noexcept {
    double sum_rho = 0, sum_rho_vx = 0, sum_rho_vy = 0, sum_rho_vz = 0, sum_p = 0;
    for (int i = 0; i < n; i++) {
        sum_rho    += ch[i].rho;
        sum_rho_vx += ch[i].rho * ch[i].vx;
        sum_rho_vy += ch[i].rho * ch[i].vy;
        sum_rho_vz += ch[i].rho * ch[i].vz;
        sum_p      += ch[i].p;
    }
    const double dx = std::pow(0.5, F.lv);
    CellSt g{};
    g.x   = (F.i + 0.5) * dx;
    g.y   = (F.j + 0.5) * dx;
    g.z   = (F.k + 0.5) * dx;
    g.dx  = dx;
    g.lv  = F.lv;
    g.rho = sum_rho / n;
    g.vx  = (sum_rho > 0.0) ? sum_rho_vx / sum_rho : 0.0;
    g.vy  = (sum_rho > 0.0) ? sum_rho_vy / sum_rho : 0.0;
    g.vz  = (sum_rho > 0.0) ? sum_rho_vz / sum_rho : 0.0;
    g.p   = sum_p / n;
    return g;
}

// Look up key in local_map first, then a received raw-cell map.
// Returns nullptr if absent in both.
using RawMap = std::unordered_map<CellKey, CellSt, CellKeyHash>;
inline const CellSt* lookup2(const CellHashMap& lmap, const CellArr& cells,
                              const RawMap& rmap, const CellKey& k) noexcept {
    auto it = lmap.find(k);
    if (it != lmap.end()) return &cells[it->second];
    auto ir = rmap.find(k);
    if (ir != rmap.end()) return &ir->second;
    return nullptr;
}

// ---- Main exchange function ----
//
// For each local "boundary" cell (one whose face-neighbor is missing from
// local_map), synthesizes a same-level ghost cell via MPI exchange.
//
// Protocol (10x less Allgatherv traffic than the naive approach):
//   1. Collect exact wanted face-neighbor keys (1 key per missing face).
//   2. MPI_Allgatherv to share all ranks' wanted keys.
//   3. Each rank answers its local portion: looks up each requested key F in
//      local_map using tier1/2/3 (same-level → coarser → finer), synthesizes
//      a same-level ghost at F, packs it.
//   4. MPI_Alltoallv to deliver packed ghosts back to the requesting ranks.
//   5. Build ghost_map from received data; set T = p/rho for walk use.
//
// By moving tier2/3 synthesis to the answering side we avoid broadcasting
// parent + 8 children keys (10x per wanted face) and instead broadcast only
// the exact requested keys.  Allgatherv buffer is 10x smaller.
//
// After this call, ghost_cells + ghost_map are ready for use.

inline void exchange_ghost_cells(
    const CellArr&     cells,
    const CellHashMap& local_map,
    CellArr&           ghost_cells,
    CellHashMap&       ghost_map)
{
    ghost_cells.clear();
    ghost_map.clear();

#ifndef RAKER_USE_MPI
    return;  // single-process build: no cross-rank ghosts
#else
    int myrank, nprocs;
    MPI_Comm_rank(MPI_COMM_WORLD, &myrank);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
    if (nprocs == 1) return;

    // ================================================================
    // Step 1: collect wanted_faces — face-neighbor keys that are absent
    // from local_map at ALL tiers (same-level, coarser, finer).
    //
    // AMR cells are often adjacent to cells at level±1.  If the coarser or
    // finer neighbor exists in local_map, get_face_neighbors() already handles
    // it without MPI.  Only keys with no local match at any tier go here,
    // i.e., genuinely cross-rank cells.  This keeps the Allgatherv buffer
    // O(rank-boundary faces) rather than O(all refinement-boundary faces).
    // ================================================================
    std::unordered_set<CellKey, CellKeyHash> wanted_set;
    wanted_set.reserve(cells.size() / 32);
    for (const CellSt& c : cells) {
        CellKey nbrs[6];
        face_neighbors(cell_to_key(c), nbrs);
        for (const CellKey& F : nbrs) {
            // Tier 1: exact same-level match locally
            if (local_map.find(F) != local_map.end()) continue;
            // Tier 2: coarser (lv-1) match locally
            if (F.lv > 1) {
                CellKey coarse{ F.i >> 1, F.j >> 1, F.k >> 1, F.lv - 1 };
                if (local_map.find(coarse) != local_map.end()) continue;
            }
            // Tier 3: any finer (lv+1) child match locally
            if (F.lv < 30) {
                bool any_child = false;
                for (int iz = 0; iz < 2 && !any_child; iz++)
                for (int iy = 0; iy < 2 && !any_child; iy++)
                for (int ix = 0; ix < 2 && !any_child; ix++) {
                    CellKey child{ 2*F.i+ix, 2*F.j+iy, 2*F.k+iz, F.lv+1 };
                    if (local_map.find(child) != local_map.end()) any_child = true;
                }
                if (any_child) continue;
            }
            // Truly missing at all tiers locally — needs MPI
            wanted_set.insert(F);
        }
    }
    std::vector<CellKey> wanted_faces(wanted_set.begin(), wanted_set.end());
    wanted_set.clear();

    const std::int32_t my_nwanted = static_cast<std::int32_t>(wanted_faces.size());

    // Diagnostic: report cross-rank wanted-key count on rank 0
    {
        std::int32_t total_wanted = my_nwanted;
#ifdef RAKER_USE_MPI
        std::int32_t local_wanted = my_nwanted;
        MPI_Reduce(&local_wanted, &total_wanted, 1, MPI_INT32_T, MPI_SUM, 0, MPI_COMM_WORLD);
#endif
        if (myrank == 0)
            std::cout << "[ghost_exchange] cross-rank wanted faces: "
                      << total_wanted << " total\n" << std::flush;
    }

    std::vector<std::int32_t> my_want_buf(my_nwanted * 4);
    for (std::int32_t w = 0; w < my_nwanted; w++) {
        my_want_buf[w*4+0] = wanted_faces[w].i;
        my_want_buf[w*4+1] = wanted_faces[w].j;
        my_want_buf[w*4+2] = wanted_faces[w].k;
        my_want_buf[w*4+3] = wanted_faces[w].lv;
    }

    // ================================================================
    // Step 2: MPI_Allgatherv — share all ranks' wanted keys (1x, not 10x).
    // ================================================================
    std::vector<std::int32_t> all_nwanted(nprocs);
    MPI_Allgather(&my_nwanted, 1, MPI_INT32_T,
                  all_nwanted.data(), 1, MPI_INT32_T, MPI_COMM_WORLD);

    std::vector<std::int32_t> recvcounts(nprocs), displs(nprocs + 1, 0);
    for (int r = 0; r < nprocs; r++) {
        recvcounts[r] = all_nwanted[r] * 4;
        displs[r + 1]  = displs[r] + recvcounts[r];
    }
    std::vector<std::int32_t> all_want_buf(displs[nprocs]);
    MPI_Allgatherv(my_want_buf.data(), my_nwanted * 4, MPI_INT32_T,
                   all_want_buf.data(), recvcounts.data(), displs.data(),
                   MPI_INT32_T, MPI_COMM_WORLD);
    my_want_buf.clear();

    // ================================================================
    // Step 3: For each rank's requested keys, search local_map with
    //         tier1/2/3 and synthesize a same-level ghost at F.
    //
    //   Tier 1: exact same-level match in local_map  → send as-is.
    //   Tier 2: coarser (lv-1) in local_map          → constant-fill to F.lv.
    //   Tier 3: finer (lv+1) in local_map            → aggregate to F.lv.
    //   No match → skip (requesting rank falls back to one-sided diff).
    //
    // Doing tier2/3 on the answering side avoids the 10x key expansion.
    // ================================================================
    constexpr int PACK = 10;  // x, y, z, dx, lv(as double), rho, vx, vy, vz, p
    auto pack_cell = [](const CellSt& c, double* buf) noexcept {
        buf[0] = c.x;  buf[1] = c.y;  buf[2] = c.z;  buf[3] = c.dx;
        buf[4] = static_cast<double>(c.lv);
        buf[5] = c.rho; buf[6] = c.vx; buf[7] = c.vy; buf[8] = c.vz; buf[9] = c.p;
    };

    std::vector<std::vector<double>> send_bufs(nprocs);
    for (int r = 0; r < nprocs; r++) {
        if (r == myrank) continue;
        for (std::int32_t w = 0; w < all_nwanted[r]; w++) {
            const int base = displs[r] + w * 4;
            const CellKey F{ all_want_buf[base],   all_want_buf[base+1],
                             all_want_buf[base+2], all_want_buf[base+3] };

            // Tier 1: exact same-level match
            {
                auto it = local_map.find(F);
                if (it != local_map.end()) {
                    double packed[PACK];
                    pack_cell(cells[it->second], packed);
                    send_bufs[r].insert(send_bufs[r].end(), packed, packed + PACK);
                    continue;
                }
            }
            // Tier 2: coarser (lv-1) → constant-fill to F.lv
            if (F.lv > 1) {
                CellKey coarse{ F.i >> 1, F.j >> 1, F.k >> 1, F.lv - 1 };
                auto it = local_map.find(coarse);
                if (it != local_map.end()) {
                    double packed[PACK];
                    pack_cell(synthesize_from_coarser(cells[it->second], F), packed);
                    send_bufs[r].insert(send_bufs[r].end(), packed, packed + PACK);
                    continue;
                }
            }
            // Tier 3: finer (lv+1) → aggregate up to 8 oct-children to F.lv
            if (F.lv < 30) {
                CellSt children[8];
                int n_found = 0;
                for (int iz = 0; iz < 2; iz++)
                for (int iy = 0; iy < 2; iy++)
                for (int ix = 0; ix < 2; ix++) {
                    CellKey child{ 2*F.i+ix, 2*F.j+iy, 2*F.k+iz, F.lv+1 };
                    auto it = local_map.find(child);
                    if (it != local_map.end())
                        children[n_found++] = cells[it->second];
                }
                if (n_found > 0) {
                    double packed[PACK];
                    pack_cell(synthesize_from_finer(children, n_found, F), packed);
                    send_bufs[r].insert(send_bufs[r].end(), packed, packed + PACK);
                    continue;
                }
            }
            // No match — domain boundary or level gap > 1; skip silently
        }
    }
    all_want_buf.clear();

    // ================================================================
    // Step 4: MPI_Alltoallv — deliver synthesized ghost cells
    // ================================================================
    std::vector<std::int32_t> sendcounts(nprocs), sdispls(nprocs + 1, 0);
    for (int r = 0; r < nprocs; r++) {
        sendcounts[r]  = static_cast<std::int32_t>(send_bufs[r].size());
        sdispls[r + 1] = sdispls[r] + sendcounts[r];
    }
    std::vector<std::int32_t> rcvcounts2(nprocs), rdispls(nprocs + 1, 0);
    MPI_Alltoall(sendcounts.data(), 1, MPI_INT32_T,
                 rcvcounts2.data(), 1, MPI_INT32_T, MPI_COMM_WORLD);
    for (int r = 0; r < nprocs; r++)
        rdispls[r + 1] = rdispls[r] + rcvcounts2[r];

    std::vector<double> send_flat(sdispls[nprocs]);
    for (int r = 0; r < nprocs; r++)
        std::copy(send_bufs[r].begin(), send_bufs[r].end(),
                  send_flat.begin() + sdispls[r]);
    send_bufs.clear();

    std::vector<double> recv_flat(rdispls[nprocs]);
    MPI_Alltoallv(send_flat.data(), sendcounts.data(), sdispls.data(), MPI_DOUBLE,
                  recv_flat.data(), rcvcounts2.data(), rdispls.data(), MPI_DOUBLE,
                  MPI_COMM_WORLD);
    send_flat.clear();

    // ================================================================
    // Step 5: Build ghost_cells / ghost_map from received ghosts.
    //         T = p/rho is set explicitly so the shock walk can use it.
    //         Duplicates (two ranks both answered) → keep first received.
    // ================================================================
    const std::int32_t nrecv = rdispls[nprocs] / PACK;
    ghost_cells.reserve(wanted_faces.size());
    ghost_map.reserve(wanted_faces.size());
    for (std::int32_t g = 0; g < nrecv; g++) {
        const double* buf = &recv_flat[g * PACK];
        CellSt c{};
        c.x   = buf[0]; c.y = buf[1]; c.z = buf[2]; c.dx = buf[3];
        c.lv  = static_cast<CP_I32>(buf[4]);
        c.rho = buf[5]; c.vx = buf[6]; c.vy = buf[7]; c.vz = buf[8]; c.p = buf[9];
        c.T   = (c.rho > 0.0) ? c.p / c.rho : 0.0;
        const CellKey key = cell_to_key(c);
        if (ghost_map.find(key) == ghost_map.end()) {
            ghost_map[key] = static_cast<std::int32_t>(ghost_cells.size());
            ghost_cells.push_back(c);
        }
    }
#endif
}

// ---- Combined lookup ----
// Searches local cells first, then ghost cells. Returns nullptr if absent.
inline const CellSt* find_cell_or_ghost(
    const CellHashMap& local_map,  const CellArr& cells,
    const CellHashMap& ghost_map,  const CellArr& ghost_cells,
    const CellKey& key) noexcept
{
    auto it = local_map.find(key);
    if (it != local_map.end()) return &cells[it->second];
    auto ig = ghost_map.find(key);
    if (ig != ghost_map.end()) return &ghost_cells[ig->second];
    return nullptr;
}

// ---- Face-neighbor accessor ----
//
// For a given cell `c`, returns its 6 same-level face neighbors in order:
//   [0] +x,  [1] -x,  [2] +y,  [3] -y,  [4] +z,  [5] -z
//
// Each neighbor is guaranteed to be at the same AMR level as `c`:
//   • Direct match    — same-level cell found in local_map or ghost_map.
//   • Coarser (lv-1)  — constant-fill: values copied, position/dx set to same level.
//   • Finer  (lv+1)   — aggregate: density-weighted mean of up to 8 oct-children.
//
// After exchange_ghost_cells() the ghost_map already holds all synthesized
// virtual cells, so Tiers 2/3 below act only as a local fallback (single-
// rank builds, or cells whose neighbors are local but at a different level).
//
// valid[d] == false means face d is a domain boundary (no neighbor at any level).

struct FaceNeighbors {
    std::array<CellSt, 6> cells;
    std::array<bool,   6> valid;
};

inline FaceNeighbors get_face_neighbors(
    const CellSt&      c,
    const CellHashMap& local_map,  const CellArr& cells,
    const CellHashMap& ghost_map,  const CellArr& ghost_cells) noexcept
{
    FaceNeighbors result{};
    result.valid.fill(false);

    CellKey F[6];
    face_neighbors(cell_to_key(c), F);

    for (int d = 0; d < 6; d++) {

        // ---- Tier 1: same-level cell (local or ghost-exchanged) ----
        const CellSt* p = find_cell_or_ghost(local_map, cells,
                                             ghost_map,  ghost_cells, F[d]);
        if (p) {
            result.cells[d] = *p;
            result.valid[d] = true;
            continue;
        }

        // ---- Tier 2: coarser (lv-1) — local fallback ----
        if (F[d].lv > 1) {
            CellKey coarse{ F[d].i >> 1, F[d].j >> 1, F[d].k >> 1, F[d].lv - 1 };
            auto it = local_map.find(coarse);
            if (it != local_map.end()) {
                result.cells[d] = synthesize_from_coarser(cells[it->second], F[d]);
                result.valid[d] = true;
                continue;
            }
        }

        // ---- Tier 3: finer (lv+1) — local fallback, aggregate up to 8 children ----
        if (F[d].lv < 30) {
            CellSt children[8];
            int n_found = 0;
            for (int iz = 0; iz < 2; iz++)
            for (int iy = 0; iy < 2; iy++)
            for (int ix = 0; ix < 2; ix++) {
                CellKey child{ 2*F[d].i + ix, 2*F[d].j + iy, 2*F[d].k + iz,
                               F[d].lv + 1 };
                auto it = local_map.find(child);
                if (it != local_map.end())
                    children[n_found++] = cells[it->second];
            }
            if (n_found > 0) {
                result.cells[d] = synthesize_from_finer(children, n_found, F[d]);
                result.valid[d] = true;
                continue;
            }
        }

        // valid[d] remains false — domain boundary (no neighbor at lv, lv±1)
    }

    return result;
}

} // namespace cell
