#pragma once
#include "global.h"
#include <algorithm>
#include <cmath>
#include <numeric>

// Hilbert space-filling curve utilities for RAMSES domain selection.
//
// Matches the IDL veluga::g_hilbert3d / g_hkey implementation:
//   - 12-state, 3-bit-per-level state machine (Skilling 2004 variant)
//   - Key at level L spans [0, 8^L); 3 output bits per spatial level
//
// Usage:
//   auto files = hil::select_cpu_files(
//       xmin, xmax, ymin, ymax, zmin, zmax,
//       ncpu, levelmax, bound_key);
//   → vector of 1-indexed CPU file numbers whose Hilbert range may
//     overlap the query box.

namespace hil {

// ---- Hilbert 3D key computation ----
//
// Computes the Hilbert key for grid cell (ix, iy, iz) at resolution
// 2^bit_length cells per dimension.  Matches IDL g_hilbert3d exactly.
//
// Tables are derived from IDL vals[192] via:
//   sd = REFORM(vals, 8, 2, 12)         ; column-major
//   nstate_tbl[d, s] = sd[d, 0, s]      ; indexed [state][sdigit] in C++
//   hdigit_tbl[d, s] = sd[d, 1, s]

inline std::uint64_t hilbert3d(std::int32_t ix, std::int32_t iy, std::int32_t iz,
                                int bit_length) noexcept {
    static constexpr std::uint8_t NS[12][8] = {   // next-state table
        { 1, 2, 3, 2, 4, 5, 3, 5},   //  0
        { 2, 6, 0, 7, 8, 8, 0, 7},   //  1
        { 0, 9,10, 9, 1, 1,11,11},   //  2
        { 6, 0, 6,11, 9, 0, 9, 8},   //  3
        {11,11, 0, 7, 5, 9, 0, 7},   //  4
        { 4, 4, 8, 8, 0, 6,10, 6},   //  5
        { 5, 7, 5, 3, 1, 1,11,11},   //  6
        { 6, 1, 6,10, 9, 4, 9,10},   //  7
        {10, 3, 1, 1,10, 3, 5, 9},   //  8
        { 4, 4, 8, 8, 2, 7, 2, 3},   //  9
        { 7, 2,11, 2, 7, 5, 8, 5},   // 10
        {10, 3, 2, 6,10, 3, 4, 4},   // 11
    };
    static constexpr std::uint8_t HD[12][8] = {   // hilbert-digit table
        {0,1,3,2,7,6,4,5},   //  0
        {0,7,1,6,3,4,2,5},   //  1
        {0,3,7,4,1,2,6,5},   //  2
        {2,3,1,0,5,4,6,7},   //  3
        {4,3,5,2,7,0,6,1},   //  4
        {6,5,1,2,7,4,0,3},   //  5
        {4,7,3,0,5,6,2,1},   //  6
        {6,7,5,4,1,0,2,3},   //  7
        {2,5,3,4,1,6,0,7},   //  8
        {2,1,5,6,3,0,4,7},   //  9
        {4,5,7,6,3,2,0,1},   // 10
        {6,1,7,0,5,2,4,3},   // 11
    };

    std::uint64_t key = 0;
    int state = 0;
    for (int bit = bit_length - 1; bit >= 0; --bit) {
        const int sd = ((ix >> bit) & 1) * 4
                     + ((iy >> bit) & 1) * 2
                     + ((iz >> bit) & 1);
        const int hd = HD[state][sd];
        state = NS[state][sd];
        const int bp = 3 * bit;
        key |= static_cast<std::uint64_t>( hd        & 1) << bp;
        key |= static_cast<std::uint64_t>((hd >> 1)  & 1) << (bp + 1);
        key |= static_cast<std::uint64_t>((hd >> 2)  & 1) << (bp + 2);
    }
    return key;
}

// ---- Box-to-file selection ----
//
// Returns the list of 1-indexed RAMSES CPU file numbers whose Hilbert key
// range overlaps the query box [xmin,xmax] × [ymin,ymax] × [zmin,zmax]
// (in normalised [0,1] box coordinates).
//
// Parameters:
//   ncpu       — total number of CPU files
//   levelmax   — nlevelmax read from the RAMSES info file
//   bound_key  — per-domain boundaries: bound_key[0]=0,
//                bound_key[i] = ind_max of domain i (for i=1..ncpu)
//                Read from info file "ordering type=hilbert" section.
//
// RAMSES computes bound_key at bit_length = nlevelmax+1 (bscale = 2^(nlevelmax+1)
// in cmp_ordering / load_balance.f90), so the key space is [0, 8^(nlevelmax+1)).
// Query keys are therefore shifted to (nlevelmax+1) scale here.
//
// Algorithm (matches pyramis compute_chunk_list_from_hilbert with level_hilbert=nlevelmax+1):
//   1. level_divide = ceil(-log2(box_side)) + 2, capped at nlevelmax+1.
//   2. For each grid cell at level_divide: Hilbert key k, shift to nlevelmax+1 scale:
//        key_range = [k * 8^((lmax+1)-ld), (k+1) * 8^((lmax+1)-ld))
//   3. Binary-search bound_key to mark all overlapping domains.
//
// Falls back to returning all files if:
//   • bound_key is empty / too short (non-Hilbert ordering)
//   • box covers the full [0,1]^3

inline std::vector<std::int32_t> select_cpu_files(
    double xmin, double xmax,
    double ymin, double ymax,
    double zmin, double zmax,
    std::int32_t ncpu, std::int32_t levelmax,
    const std::vector<double>& bound_key)
{
    // Clamp to [0, 1]
    xmin = std::max(xmin, 0.0);  xmax = std::min(xmax, 1.0);
    ymin = std::max(ymin, 0.0);  ymax = std::min(ymax, 1.0);
    zmin = std::max(zmin, 0.0);  zmax = std::min(zmax, 1.0);

    auto all_files = [&]() -> std::vector<std::int32_t> {
        std::vector<std::int32_t> v(ncpu);
        std::iota(v.begin(), v.end(), 1);
        return v;
    };

    if (static_cast<std::int32_t>(bound_key.size()) < ncpu + 1) return all_files();
    if (xmin >= xmax || ymin >= ymax || zmin >= zmax)            return {};
    if (xmin <= 0.0 && xmax >= 1.0 &&
        ymin <= 0.0 && ymax >= 1.0 &&
        zmin <= 0.0 && zmax >= 1.0)                              return all_files();

    const double box_side = std::min({xmax - xmin, ymax - ymin, zmax - zmin});

    // RAMSES key space is 8^(levelmax+1): cap level_divide at levelmax+1
    const int level_hilbert = levelmax + 1;
    const int level_subdivide = 2;
    int ld = static_cast<int>(std::ceil(-std::log2(box_side))) + level_subdivide;
    ld = std::max(1, std::min(ld, level_hilbert));

    const std::int32_t two_ld  = 1 << ld;
    const double       gs      = 1.0 / two_ld;                  // grid spacing
    const double       scale   = std::pow(8.0, level_hilbert - ld); // 8^((lmax+1)-ld)

    // Grid index ranges covering the box (inclusive ix0..ix1-1)
    const std::int32_t ix0 = std::max(0, static_cast<std::int32_t>(std::floor(xmin / gs)));
    const std::int32_t ix1 = std::min(two_ld, static_cast<std::int32_t>(std::ceil(xmax / gs)));
    const std::int32_t iy0 = std::max(0, static_cast<std::int32_t>(std::floor(ymin / gs)));
    const std::int32_t iy1 = std::min(two_ld, static_cast<std::int32_t>(std::ceil(ymax / gs)));
    const std::int32_t iz0 = std::max(0, static_cast<std::int32_t>(std::floor(zmin / gs)));
    const std::int32_t iz1 = std::min(two_ld, static_cast<std::int32_t>(std::ceil(zmax / gs)));

    std::vector<bool> hit(ncpu + 1, false);

    for (std::int32_t ix = ix0; ix < ix1; ++ix)
    for (std::int32_t iy = iy0; iy < iy1; ++iy)
    for (std::int32_t iz = iz0; iz < iz1; ++iz) {
        const std::uint64_t k = hilbert3d(ix, iy, iz, ld);
        const double qmin = static_cast<double>(k)     * scale;
        const double qmax = static_cast<double>(k + 1) * scale;

        // Binary-search: first domain i with bound_key[i] > qmin
        // (bound_key is sorted ascending)
        int lo = 1, hi = ncpu;
        while (lo < hi) {
            const int mid = (lo + hi) / 2;
            (bound_key[mid] <= qmin) ? (lo = mid + 1) : (hi = mid);
        }
        // Domains lo..ncpu have bound_key[i] > qmin.
        // Keep while bound_key[i-1] < qmax (overlap condition).
        for (int i = lo; i <= ncpu && bound_key[i - 1] < qmax; ++i)
            hit[i] = true;
    }

    std::vector<std::int32_t> result;
    result.reserve(ncpu);
    for (int i = 1; i <= ncpu; ++i)
        if (hit[i]) result.push_back(i);
    return result;
}

// ---- HDF chunk selection ----
//
// Returns 0-indexed chunk indices (0..nchunks-1) whose Hilbert key range
// overlaps the query box.  The HDF file stores per-chunk Hilbert boundaries as
// uint64_t keys in the same [0, 8^levelmax) space.
//
// Parameters:
//   nchunks  — number of chunks (typically 8000)
//   levelmax — Hilbert key scale; pass (int)round(log2(hbd[nchunks]) / 3.0)
//   hbd      — hbd[i] = lower key bound of chunk i (size nchunks+1)
//              read from /leaf/hilbert_boundary (only the "lo" field)
//
// Query keys are computed at level_divide, then bit-shifted to levelmax scale:
//   key_min = k << (3*(levelmax - level_divide))
//   key_max = (k+1) << (3*(levelmax - level_divide))
// A chunk i is selected when  hbd[i] < key_max  &&  hbd[i+1] > key_min.

inline std::vector<std::int32_t> select_hdf_chunks(
    double xmin, double xmax,
    double ymin, double ymax,
    double zmin, double zmax,
    std::int32_t nchunks,
    int levelmax,
    const std::vector<std::uint64_t>& hbd)
{
    xmin = std::max(xmin, 0.0);  xmax = std::min(xmax, 1.0);
    ymin = std::max(ymin, 0.0);  ymax = std::min(ymax, 1.0);
    zmin = std::max(zmin, 0.0);  zmax = std::min(zmax, 1.0);

    auto all_chunks = [&]() -> std::vector<std::int32_t> {
        std::vector<std::int32_t> v(nchunks);
        std::iota(v.begin(), v.end(), 0);
        return v;
    };

    if (static_cast<std::int32_t>(hbd.size()) < nchunks + 1) return all_chunks();
    if (xmin >= xmax || ymin >= ymax || zmin >= zmax)            return {};
    if (xmin <= 0.0 && xmax >= 1.0 &&
        ymin <= 0.0 && ymax >= 1.0 &&
        zmin <= 0.0 && zmax >= 1.0)                              return all_chunks();

    const double box_side = std::min({xmax - xmin, ymax - ymin, zmax - zmin});

    const int level_subdivide = 2;
    int ld = static_cast<int>(std::ceil(-std::log2(box_side))) + level_subdivide;
    ld = std::max(1, std::min(ld, levelmax));

    const std::int32_t two_ld = 1 << ld;
    const double       gs     = 1.0 / two_ld;
    const int          shift  = 3 * (levelmax - ld);   // bit-shift to levelmax scale

    const std::int32_t ix0 = std::max(0, static_cast<std::int32_t>(std::floor(xmin / gs)));
    const std::int32_t ix1 = std::min(two_ld, static_cast<std::int32_t>(std::ceil(xmax / gs)));
    const std::int32_t iy0 = std::max(0, static_cast<std::int32_t>(std::floor(ymin / gs)));
    const std::int32_t iy1 = std::min(two_ld, static_cast<std::int32_t>(std::ceil(ymax / gs)));
    const std::int32_t iz0 = std::max(0, static_cast<std::int32_t>(std::floor(zmin / gs)));
    const std::int32_t iz1 = std::min(two_ld, static_cast<std::int32_t>(std::ceil(zmax / gs)));

    std::vector<bool> hit(nchunks, false);

    for (std::int32_t ix = ix0; ix < ix1; ++ix)
    for (std::int32_t iy = iy0; iy < iy1; ++iy)
    for (std::int32_t iz = iz0; iz < iz1; ++iz) {
        const std::uint64_t k  = hilbert3d(ix, iy, iz, ld);
        const std::uint64_t m0 = k  << shift;
        const std::uint64_t m1 = (k + 1) << shift;

        // Binary search: first chunk i where hbd[i+1] > m0
        int lo = 0, hi = nchunks;
        while (lo < hi) {
            const int mid = (lo + hi) / 2;
            (hbd[mid + 1] <= m0) ? (lo = mid + 1) : (hi = mid);
        }
        for (int i = lo; i < nchunks && hbd[i] < m1; ++i)
            hit[i] = true;
    }

    std::vector<std::int32_t> result;
    result.reserve(nchunks);
    for (int i = 0; i < nchunks; ++i)
        if (hit[i]) result.push_back(i);
    return result;
}

} // namespace hil
