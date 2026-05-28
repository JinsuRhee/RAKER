# RAKER — AMR Shock Finder

RAKER detects, groups, and catalogues cosmological shock surfaces in
Ramses AMR simulation outputs.

## References

This code is based on algorithms and methodology described in the
following papers:

- **Ryu et al. 2003** — shock detection via velocity divergence and
  temperature/density jumps  
  DOI: [10.1086/376723](https://doi.org/10.1086/376723)

- **Skillman et al. 2008** — cosmological shock finding on AMR grids  
  DOI: [10.1086/592496](https://doi.org/10.1086/592496)

- **Lee et al. 2020** — shock surface grouping and Mach number statistics  
  DOI: [10.3847/1538-4357/ab855f](https://doi.org/10.3847/1538-4357/ab855f)

---

## Requirements

| Library | Purpose | CMake flag |
|---------|---------|------------|
| MPI     | Multi-rank parallelism | `USE_MPI=ON` (default) |
| OpenMP  | Intra-rank threading   | `USE_OMP=ON` (default) |
| HDF5    | Reading HDF cell files | `USE_HDF5=ON` (default) |

C++17 compiler required (GCC ≥ 9 or Intel oneAPI ≥ 2021).

---

## Build

```bash
mkdir build && cd build
cmake ..
make -j$(nproc)
```

The executable is `build/raker`.

### Optional flags

```bash
# disable MPI (single-process build)
cmake .. -DUSE_MPI=OFF

# disable HDF5 (ORG-only build)
cmake .. -DUSE_HDF5=OFF

# Release build with optimisations
cmake .. -DCMAKE_BUILD_TYPE=Release
```

### Example (Intel oneAPI cluster)

```bash
module load inteloneapi/2025.1.0 gcc/9.5.0
mkdir build && cd build
cmake ..
make -j12
```

---

## Configuration

All parameters are set in a plain-text `.cfg` file.

```ini
#----- Paths
out_dir = /path/to/output          # directory for shock*.dat files
raw_dir = /path/to/ramses/snapshots
hdf_dir = /path/to/hdf/cells       # only needed for out_type = hdf

#----- Run
out_type        = hdf              # hdf | org  (input data format)
snap            = 620              # snapshot number (5-digit zero-padded)
shock_levelmin  = 8                # minimum AMR level for shock detection
T_min           = 1e4              # pre-shock temperature floor [K]

#----- Bounding box (Ramses code units, 0..1)
xmin = 0.505
xmax = 0.518
ymin = 0.492
ymax = 0.505
zmin = 0.495
zmax = 0.510
```

`T_min` is given in physical Kelvin and is automatically converted to
simulation units using `unit_l` and `unit_t` from the Ramses info file.

---

## Running

```bash
# Single process
./build/raker example/example.cfg

# MPI (12 ranks, SLURM)
mpirun -np 12 ./build/raker example/example.cfg
```

See `example/run.sh` for a complete SLURM batch script.

---

## Output files

All files are written to `out_dir` and include the zero-padded snapshot
number (e.g. snap 620 → `shock_00620.dat`).

### `shock_XXXXX.dat`  — per-cell data

Binary, native endian.

| Offset | Type | Field |
|--------|------|-------|
| 0 | `char[4]` | magic `"RKSC"` |
| 4 | `int32` | version (3) |
| 8 | `int64` | n_cells (ALL cells, not just shock) |
| 16 | `int32` | rec_bytes (80) |
| 20 + i×80 | see below | record i |

Per record (80 bytes):

| Bytes | Type | Field |
|-------|------|-------|
| 0–7 | `double` | x (code units) |
| 8–15 | `double` | y |
| 16–23 | `double` | z |
| 24–31 | `double` | rho |
| 32–39 | `double` | p |
| 40–47 | `double` | T = p/rho (sim units) |
| 48–55 | `double` | divV |
| 56–63 | `double` | S (entropy) |
| 64–67 | `float` | Mach (0 for non-shock cells) |
| 68–71 | `int32` | lv (AMR level) |
| 72–75 | `int32` | gid (group id; −1 for non-shock) |
| 76–79 | `int32` | is_shock (1 = shock cell) |

Records are sorted by `gid`: non-shock cells (`gid = −1`) first, then
shock cells in ascending group id order.

### `shock_group_XXXXX.dat`  — per-group statistics

Binary, native endian. Groups are sorted by `mach_peak` descending.

| Offset | Type | Field |
|--------|------|-------|
| 0 | `char[4]` | magic `"RKSG"` |
| 4 | `int32` | version (1) |
| 8 | `int32` | n_groups |

Per group — fixed header (112 bytes) + variable boundary cells:

| Bytes | Type | Field |
|-------|------|-------|
| 0–3 | `int32` | group_id |
| 4–7 | `int32` | n_cells |
| 8–11 | `int32` | n_boundary |
| 12–15 | `int32` | pad (0) |
| 16–23 | `double` | mach_peak |
| 24–31 | `double` | mach_mean |
| 32–39 | `double` | cx (centroid x) |
| 40–47 | `double` | cy |
| 48–55 | `double` | cz |
| 56–63 | `double` | area (Σ dx²) |
| 64–71 | `double` | xmin |
| 72–79 | `double` | xmax |
| 80–87 | `double` | ymin |
| 88–95 | `double` | ymax |
| 96–103 | `double` | zmin |
| 104–111 | `double` | zmax |
| 112+ | `float[3×n_boundary]` | boundary cell positions (x,y,z) |

### `shock_boundary_XXXXX.dat`  — flat boundary cell list

Binary, native endian.

| Offset | Type | Field |
|--------|------|-------|
| 0 | `char[4]` | magic `"RKBD"` |
| 4 | `int32` | version (1) |
| 8 | `int64` | n_total (total boundary cells) |
| 16 + i×16 | see below | record i |

Per record (16 bytes): `int32 group_id`, `float x`, `float y`, `float z`.

---

## Reading the output

### Python (`example/read.py`)

```python
import numpy as np
from example.read import read_shock, read_shock_group, read_shock_boundary

cells  = read_shock('shock_00620.dat')
groups = read_shock_group('shock_group_00620.dat')
bnd    = read_shock_boundary('shock_boundary_00620.dat')

# shock cells only
shock = cells[cells['is_shock'] == 1]
print(f"{len(shock)} shock cells, max Mach = {shock['Mach'].max():.2f}")
```

### IDL (`example/read.pro`)

```idl
cells  = raker_read_shock('shock_00620.dat')
groups = raker_read_shock_group('shock_group_00620.dat')
```
