"""
read.py — RAKER output reader (Python / NumPy)

Functions
---------
read_shock(path)
    Read shock_XXXXX.dat → structured numpy array, one row per cell.

read_shock_group(path)
    Read shock_group_XXXXX.dat → list of dicts, one per group.
    Each dict contains scalar fields and numpy arrays for boundary cells.

read_shock_boundary(path)
    Read shock_boundary_XXXXX.dat → structured numpy array, one row per
    boundary cell.

Quick start
-----------
    from read import read_shock, read_shock_group

    cells  = read_shock('shock_00620.dat')
    groups = read_shock_group('shock_group_00620.dat')

    shock = cells[cells['is_shock'] == 1]
    print(f"{len(shock)} shock cells, Mach max = {shock['Mach'].max():.2f}")

    # 10 strongest groups
    for g in groups[:10]:
        print(f"  gid={g['gid']:6d}  n={g['n_cells']:6d}"
              f"  Mach_peak={g['mach_peak']:.2f}")
"""

import struct
import numpy as np


# ── shock_XXXXX.dat ──────────────────────────────────────────────────────────

#: dtype for one 80-byte shock cell record
SHOCK_DTYPE = np.dtype([
    ('x',        '<f8'),
    ('y',        '<f8'),
    ('z',        '<f8'),
    ('rho',      '<f8'),
    ('p',        '<f8'),
    ('T',        '<f8'),
    ('divV',     '<f8'),
    ('S',        '<f8'),
    ('Mach',     '<f4'),
    ('lv',       '<i4'),
    ('gid',      '<i4'),
    ('is_shock', '<i4'),
])
assert SHOCK_DTYPE.itemsize == 80


def read_shock(path: str) -> np.ndarray:
    """
    Read shock_XXXXX.dat and return a structured numpy array.

    Parameters
    ----------
    path : str
        Path to shock_XXXXX.dat.

    Returns
    -------
    numpy.ndarray of shape (n_cells,) with dtype SHOCK_DTYPE.
        Key fields:
          x, y, z    — position in Ramses code units [0..1]
          rho, p, T  — density, pressure, temperature (code units)
          divV        — velocity divergence
          S           — entropy (p / rho^gamma)
          Mach        — Mach number (0 for non-shock cells)
          lv          — AMR level
          gid         — group id (−1 for non-shock cells)
          is_shock    — 1 if shock cell, 0 otherwise
    """
    with open(path, 'rb') as f:
        magic = f.read(4)
        if magic != b'RKSC':
            raise ValueError(f"Bad magic: expected b'RKSC', got {magic!r}")
        version  = struct.unpack('<i', f.read(4))[0]
        n_cells  = struct.unpack('<q', f.read(8))[0]
        rec_bytes = struct.unpack('<i', f.read(4))[0]
        if rec_bytes != 80:
            raise ValueError(f"Unexpected rec_bytes={rec_bytes} (expected 80)")
        print(f"shock.dat  version={version}  n_cells={n_cells}")
        data = np.frombuffer(f.read(n_cells * 80), dtype=SHOCK_DTYPE).copy()
    return data


# ── shock_group_XXXXX.dat ────────────────────────────────────────────────────

def read_shock_group(path: str) -> list:
    """
    Read shock_group_XXXXX.dat and return a list of group dicts.

    Groups are in the order written by RAKER (mach_peak descending).

    Each dict has the following keys:
        gid         int    — group id
        n_cells     int    — number of shock cells in this group
        n_boundary  int    — number of boundary cells
        mach_peak   float  — peak Mach number
        mach_mean   float  — mean Mach number
        cx, cy, cz  float  — centroid (code units)
        area        float  — surface area (sum of dx²)
        xmin, xmax  float  — bounding box
        ymin, ymax  float
        zmin, zmax  float
        bnd_x       np.ndarray(float32, shape=(n_boundary,))
        bnd_y       np.ndarray(float32, shape=(n_boundary,))
        bnd_z       np.ndarray(float32, shape=(n_boundary,))
    """
    with open(path, 'rb') as f:
        magic = f.read(4)
        if magic != b'RKSG':
            raise ValueError(f"Bad magic: expected b'RKSG', got {magic!r}")
        version  = struct.unpack('<i', f.read(4))[0]
        n_groups = struct.unpack('<i', f.read(4))[0]
        print(f"shock_group.dat  version={version}  n_groups={n_groups}")

        groups = []
        for _ in range(n_groups):
            gid, nc, nb, _pad = struct.unpack('<4i', f.read(16))
            mach_peak, mach_mean, cx, cy, cz, area = struct.unpack('<6d', f.read(48))
            xmin, xmax, ymin, ymax, zmin, zmax     = struct.unpack('<6d', f.read(48))

            if nb > 0:
                xyz = np.frombuffer(f.read(nb * 12), dtype='<f4').reshape(nb, 3).copy()
                bnd_x, bnd_y, bnd_z = xyz[:, 0], xyz[:, 1], xyz[:, 2]
            else:
                bnd_x = bnd_y = bnd_z = np.empty(0, dtype='<f4')

            groups.append({
                'gid':        gid,
                'n_cells':    nc,
                'n_boundary': nb,
                'mach_peak':  mach_peak,
                'mach_mean':  mach_mean,
                'cx': cx, 'cy': cy, 'cz': cz,
                'area':       area,
                'xmin': xmin, 'xmax': xmax,
                'ymin': ymin, 'ymax': ymax,
                'zmin': zmin, 'zmax': zmax,
                'bnd_x': bnd_x,
                'bnd_y': bnd_y,
                'bnd_z': bnd_z,
            })
    return groups


# ── shock_boundary_XXXXX.dat ─────────────────────────────────────────────────

#: dtype for one 16-byte boundary record
BOUNDARY_DTYPE = np.dtype([
    ('group_id', '<i4'),
    ('x',        '<f4'),
    ('y',        '<f4'),
    ('z',        '<f4'),
])
assert BOUNDARY_DTYPE.itemsize == 16


def read_shock_boundary(path: str) -> np.ndarray:
    """
    Read shock_boundary_XXXXX.dat and return a structured numpy array.

    Returns
    -------
    numpy.ndarray of shape (n_total,) with dtype BOUNDARY_DTYPE.
        group_id  — group this boundary cell belongs to
        x, y, z   — position in Ramses code units (float32)
    """
    with open(path, 'rb') as f:
        magic = f.read(4)
        if magic != b'RKBD':
            raise ValueError(f"Bad magic: expected b'RKBD', got {magic!r}")
        version = struct.unpack('<i', f.read(4))[0]
        n_total = struct.unpack('<q', f.read(8))[0]
        print(f"shock_boundary.dat  version={version}  n_total={n_total}")
        data = np.frombuffer(f.read(n_total * 16), dtype=BOUNDARY_DTYPE).copy()
    return data


# ── Quick summary ─────────────────────────────────────────────────────────────

def raker_summary(out_dir: str, snap: int) -> None:
    """
    Print a quick summary of all three output files for snapshot `snap`.

    Parameters
    ----------
    out_dir : str
        Directory containing the RAKER output files.
    snap    : int
        Snapshot number (e.g. 620 → files named *_00620.dat).
    """
    tag = f"{snap:05d}"
    import os

    shock_path = os.path.join(out_dir, f"shock_{tag}.dat")
    group_path = os.path.join(out_dir, f"shock_group_{tag}.dat")
    bnd_path   = os.path.join(out_dir, f"shock_boundary_{tag}.dat")

    cells  = read_shock(shock_path)
    groups = read_shock_group(group_path)

    shock = cells[cells['is_shock'] == 1]
    print(f"\n  {len(cells)} total cells  ({len(shock)} shock)")
    if len(shock):
        print(f"  Mach : {shock['Mach'].min():.2f} – {shock['Mach'].max():.2f}")
        print(f"  groups: {shock['gid'].min()} – {shock['gid'].max()}")

    print(f"\n  {len(groups)} shock groups loaded")
    print("  Top groups by mach_peak:")
    for g in groups[:5]:
        print(f"    gid={g['gid']:6d}  n={g['n_cells']:6d}"
              f"  Mach_peak={g['mach_peak']:.2f}"
              f"  n_bnd={g['n_boundary']}")

    if os.path.exists(bnd_path):
        bnd = read_shock_boundary(bnd_path)
        print(f"\n  {len(bnd)} total boundary cells")


# ── CLI usage ─────────────────────────────────────────────────────────────────

if __name__ == '__main__':
    import sys
    if len(sys.argv) < 3:
        print("usage: python read.py <out_dir> <snap>")
        print("  e.g. python read.py /data100/jinsu/RAKER 620")
        sys.exit(1)
    raker_summary(sys.argv[1], int(sys.argv[2]))
