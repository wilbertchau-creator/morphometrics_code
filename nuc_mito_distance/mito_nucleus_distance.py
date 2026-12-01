#!/usr/bin/env python3
"""
Distance from each mitochondrion's centroid to the nearest nuclear surface voxel.

Saves a CSV with mito ID, volume (voxel^3 and nm^3), distance (nm), and whether
the centroid lies inside the nuclei mask (distance is 0 in that case).

The nuclear surface voxels are extracted once (slow: reads the whole nuclei zarr)
and cached to SURFACE_NPZ. Delete that file if you change the nuclei mask.

Usage:
    python mito_nucleus_distance.py
"""

import os
from itertools import product

import h5py
import numpy as np
import pandas as pd
import zarr
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from tqdm import tqdm

# ----------------------------- CONFIG ---------------------------------
NUCLEI_PATH = '/n/scratch/users/w/wic109/zarr/dorsal_2_full.zarr/empanada_nuclei'
MITO_PATH   = '/n/scratch/users/w/wic109/hdf5/dorsal_2_endothelial.hdf5'
SURFACE_NPZ = 'dorsal2_nuclei_surface_voxels.npz'   # cache of nuclear surface voxels
OUT_CSV     = 'dorsal2_simple.csv'

VOXEL_NM = 8.0         # isotropic 8 x 8 x 8 nm
BLOCK    = 256         # block edge (voxels) for surface extraction
# bounding_box layout: (ax0_min, ax0_max, ax1_min, ax1_max, ax2_min, ax2_max), max exclusive
# -----------------------------------------------------------------------


def extract_surface(nuclei):
    """Return (N, 3) int32 array of nuclear surface voxel coordinates."""
    shape = np.array(nuclei.shape)
    struct = ndi.generate_binary_structure(3, 1)          # 6-connectivity
    blocks = list(product(*[range(0, int(n), BLOCK) for n in shape]))
    out = []
    for start in tqdm(blocks, desc="Extracting nuclear surface"):
        start = np.array(start)
        end = np.minimum(start + BLOCK, shape)
        lo = np.maximum(start - 1, 0)                     # 1-voxel halo
        hi = np.minimum(end + 1, shape)
        sub = np.asarray(nuclei[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]]) > 0
        if not sub.any():
            continue
        # border_value=1: the edge of the volume is not treated as background
        surf = sub & ~ndi.binary_erosion(sub, structure=struct, border_value=1)
        off, size = start - lo, end - start
        core = surf[off[0]:off[0] + size[0],
                    off[1]:off[1] + size[1],
                    off[2]:off[2] + size[2]]
        c = np.argwhere(core)
        if len(c):
            out.append((c + start).astype(np.int32))
    if not out:
        raise RuntimeError("No nucleus voxels found in the mask.")
    return np.concatenate(out)


def load_or_build_surface(nuclei):
    if os.path.exists(SURFACE_NPZ):
        print(f"Loaded cached surface from {SURFACE_NPZ}")
        return np.load(SURFACE_NPZ)['coords']
    surface = extract_surface(nuclei)
    np.savez(SURFACE_NPZ, coords=surface)
    print(f"Saved surface cache to {SURFACE_NPZ}")
    return surface


def main():
    print("Working directory:", os.getcwd())
    nuclei = zarr.open(NUCLEI_PATH, mode='r')
    shape = np.array(nuclei.shape)
    print(f"Nuclei array shape = {tuple(shape)}, chunks = {nuclei.chunks}")

    surface = load_or_build_surface(nuclei)
    print(f"{len(surface):,} nuclear surface voxels")
    tree = cKDTree(surface.astype(np.float64))

    results = []
    df = pd.DataFrame()
    with h5py.File(MITO_PATH, 'r') as store:
        mito_ids = sorted(store.keys(), key=lambda k: int(k))
        pbar = tqdm(mito_ids, desc="Mitochondria")
        try:
            for mid in pbar:
                pbar.set_description(f"Mito ID {mid}")
                ds = store[mid]
                b = [int(v) for v in ds.attrs['bounding_box']]
                bmin = np.array([b[0], b[2], b[4]])

                vox = np.argwhere(ds[:] > 0) + bmin       # mito voxels in zarr coordinates
                if len(vox) == 0:
                    tqdm.write(f"Mito {mid}: empty mask, skipped")
                    continue
                centroid = vox.mean(axis=0)

                # is the centroid inside a nucleus?
                ci = np.clip(np.round(centroid).astype(int), 0, shape - 1)
                inside = bool(nuclei[tuple(ci)] > 0)

                dist_vox = 0.0 if inside else tree.query(centroid)[0]
                volume = float(ds.attrs['volume'])        # voxel^3, as stored

                results.append({'mito_id': int(mid),
                                'volume': volume,
                                'volume_nm3': volume * VOXEL_NM ** 3,
                                'distance_nm': float(dist_vox * VOXEL_NM),
                                'centroid_inside_nucleus': inside})
        finally:
            df = pd.DataFrame(results)
            df.to_csv(OUT_CSV, index=False)               # saved even if interrupted
            print(f"\nSaved {len(df)} rows to {OUT_CSV}")

    print(df.head())


if __name__ == '__main__':
    main()