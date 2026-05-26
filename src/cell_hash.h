#pragma once
#include "global.h"
#include <cmath>
#include <unordered_map>

namespace cell {

// ---- Key: integer grid indices + AMR level ----

struct CellKey {
    std::int32_t i, j, k, lv;

    bool operator==(const CellKey& o) const noexcept {
        return i == o.i && j == o.j && k == o.k && lv == o.lv;
    }
};

// Boost-style hash combining 4 int32 values
struct CellKeyHash {
    std::size_t operator()(const CellKey& key) const noexcept {
        std::size_t h = 0;
        auto mix = [&h](std::int32_t v) noexcept {
            h ^= std::hash<std::int32_t>{}(v) + 0x9e3779b9u
               + (h << 6) + (h >> 2);
        };
        mix(key.i); mix(key.j); mix(key.k); mix(key.lv);
        return h;
    }
};

// Local hash table: (i,j,k,lv) → index into a CellArr
using CellHashMap = std::unordered_map<CellKey, std::int32_t, CellKeyHash>;

// ---- Key computation ----
//
// Cell at level lv has size dx = 0.5^lv.
// Grid index i = floor(x / dx) = floor(x * 2^lv),
// where x is the position in [0, 1] box coordinates.
// Both ORG and HDF5 formats store positions in [0, 1].

inline CellKey pos_to_key(double x, double y, double z,
                           std::int32_t lv) noexcept {
    const std::int32_t n = 1 << lv;   // 2^lv cells per dim; valid for lv ≤ 30
    return {
        static_cast<std::int32_t>(x * n),
        static_cast<std::int32_t>(y * n),
        static_cast<std::int32_t>(z * n),
        lv
    };
}

inline CellKey cell_to_key(const CellSt& c) noexcept {
    return pos_to_key(c.x, c.y, c.z, c.lv);
}

// ---- Build a local hash table ----
//
// Maps every cell in `cells` to its index.

inline CellHashMap build_cell_hash(const CellArr& cells) {
    CellHashMap map;
    map.reserve(cells.size());
    for (std::int32_t idx = 0; idx < static_cast<std::int32_t>(cells.size()); ++idx)
        map[cell_to_key(cells[idx])] = idx;
    return map;
}

// ---- Lookup helpers ----

// Returns a pointer to the matching cell, or nullptr if not found.
inline const CellSt* find_cell(const CellHashMap& map,
                                const CellArr&    cells,
                                const CellKey&    key) noexcept {
    auto it = map.find(key);
    return (it != map.end()) ? &cells[it->second] : nullptr;
}

inline const CellSt* find_cell(const CellHashMap& map,
                                const CellArr&    cells,
                                double x, double y, double z,
                                std::int32_t lv) noexcept {
    return find_cell(map, cells, pos_to_key(x, y, z, lv));
}

} // namespace cell
