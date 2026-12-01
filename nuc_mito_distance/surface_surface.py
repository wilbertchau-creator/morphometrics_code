#!/usr/bin/env python3
"""
Mito -> nearest nuclear surface voxel distances, plus a scatter plot.

Stages:
  1. Find the real nuclei (low-res labelling + size filter) and extract their
     full-res surface voxels. Cached to SURFACE_NPZ.
  2. For each mito, compute the distance to the nearest nuclear surface voxel
     (k-d tree), save a CSV.
  3. Scatter plot of mito volume vs. distance (shown, not saved).

Everything is in raw array-axis coordinates. The mito bounding_box layout is
(ax0_min, ax0_max, ax1_min, ax1_max, ax2_min, ax2_max), max exclusive, and it
indexes the same zarr layout as the nuclei, so xyz/zyx naming doesn't matter
(voxels are isotropic).
"""

import os
from itertools import product

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import zarr
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from tqdm import tqdm

# ----------------------------- CONFIG ---------------------------------
NUCLEI_PATH = '/n/scratch/users/w/wic109/zarr/dorsal_2_full.zarr/empanada_nuclei'
MITO_PATH   = '/n/scratch/users/w/wic109/hdf5/dorsal_2_endothelial.hdf5'

SURFACE_NPZ = 'nuclei_surface.npz'
OUT_CSV     = 'mito_nucleus_surface_distances.csv'

VOXEL_NM           = 8.0            # isotropic voxel size
DOWNSAMPLE         = 4              # only used to find/label the nuclei
MIN_NUCLEUS_VOXELS = 100_000_000    # full-res voxels; smaller components = debris
BLOCK              = 256            # full-res block edge for surface extraction (multiple of DOWNSAMPLE)

FORCE_RECOMPUTE_SURFACE = False     # True = ignore an existing SURFACE_NPZ

MAKE_PLOT = True
PLOT_X    = 'distance_um'           # 'distance_um' (centroid) or 'dist_min_um' (closest mito voxel)
LOG_Y     = True
# -----------------------------------------------------------------------


# ======================= stage 1: nuclear surface =====================
def read_downsampled_mask(nuclei, f):
    """Read the binary mask slab by slab, keeping every f-th voxel per axis."""
    n0, n1, n2 = nuclei.shape
    low = np.zeros((-(-n0 // f), -(-n1 // f), -(-n2 // f)), dtype=bool)
    slab = max(nuclei.chunks[0] // f, 1) * f
    for i in tqdm(range(0, n0, slab), desc="Reading nuclei mask (downsampled)"):
        sub = nuclei[i:min(i + slab, n0):f, ::f, ::f]
        low[i // f: i // f + sub.shape[0]] = sub > 0
    return low


def label_components(mask):
    try:
        import cc3d
        return cc3d.connected_components(mask, connectivity=26)
    except ImportError:
        labels, _ = ndi.label(mask, structure=np.ones((3, 3, 3)))
        return labels


def extract_surface(nuclei):
    """Return (coords [N,3] int32, nucleus_id [N] uint8) for kept nuclei."""
    f = DOWNSAMPLE
    assert BLOCK % f == 0, "BLOCK must be a multiple of DOWNSAMPLE"
    shape = np.array(nuclei.shape)

    # ---- find the real nuclei at low resolution ----
    low = read_downsampled_mask(nuclei, f)
    print("Labelling connected components ...")
    labels = label_components(low)
    del low

    n_labels = int(labels.max())
    counts = np.bincount(labels.ravel(), minlength=n_labels + 1)
    est_vox = counts * f ** 3
    est_vox[0] = 0                                    # background

    kept = np.flatnonzero(est_vox >= MIN_NUCLEUS_VOXELS)
    if len(kept) == 0:
        raise RuntimeError("No components passed the size filter.")
    kept = kept[np.argsort(-est_vox[kept])]           # largest first -> nucleus_id 1, 2, ...
    assert len(kept) < 255

    lut = np.zeros(n_labels + 1, dtype=np.uint8)
    lut[kept] = np.arange(1, len(kept) + 1)
    nuc_low = lut[labels]                             # uint8, value = nucleus_id
    del labels

    print(f"\nComponents found: {n_labels}, kept: {len(kept)}")
    for nid, raw in enumerate(kept, start=1):
        print(f"  nucleus {nid}: ~{est_vox[raw]:,} voxels")
    print()

    # dilate by one low-res cell so full-res voxels near the sampled boundary are covered
    dil = ndi.grey_dilation(nuc_low, size=(3, 3, 3))
    del nuc_low

    # ---- full-res surface voxels, only in blocks near the nuclei ----
    struct = ndi.generate_binary_structure(3, 1)      # 6-connectivity
    blocks = list(product(*[range(0, int(n), BLOCK) for n in shape]))

    all_coords, all_ids = [], []
    for start in tqdm(blocks, desc="Extracting nuclear surface"):
        start = np.array(start)
        end = np.minimum(start + BLOCK, shape)

        lo_c, hi_c = start // f, -(-end // f)
        if not dil[lo_c[0]:hi_c[0], lo_c[1]:hi_c[1], lo_c[2]:hi_c[2]].any():
            continue                                  # no nucleus nearby -> skip the read

        lo = np.maximum(start - 1, 0)                 # 1-voxel halo
        hi = np.minimum(end + 1, shape)
        sub = np.asarray(nuclei[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]]) > 0
        if not sub.any():
            continue

        # border_value=1: the volume edge is not counted as background
        surf = sub & ~ndi.binary_erosion(sub, structure=struct, border_value=1)
        off = start - lo
        size = end - start
        core = surf[off[0]:off[0] + size[0],
                    off[1]:off[1] + size[1],
                    off[2]:off[2] + size[2]]

        c = np.argwhere(core) + start
        if len(c) == 0:
            continue
        nid = dil[c[:, 0] // f, c[:, 1] // f, c[:, 2] // f]
        m = nid > 0                                   # drops debris surfaces
        all_coords.append(c[m].astype(np.int32))
        all_ids.append(nid[m])

    if not all_coords:
        raise RuntimeError("No surface voxels found.")
    return np.concatenate(all_coords), np.concatenate(all_ids)


def load_or_build_surface():
    if os.path.exists(SURFACE_NPZ) and not FORCE_RECOMPUTE_SURFACE:
        z = np.load(SURFACE_NPZ)
        if (int(z['downsample']) == DOWNSAMPLE
                and int(z['min_nucleus_voxels']) == MIN_NUCLEUS_VOXELS):
            print(f"Loaded cached surface from {SURFACE_NPZ}")
            return z['coords'], z['nucleus_id']
        print("Cached surface was built with different settings; recomputing.")

    nuclei = zarr.open(NUCLEI_PATH, mode='r')
    print(f"Nuclei array shape = {nuclei.shape}, chunks = {nuclei.chunks}")
    coords, nucleus_id = extract_surface(nuclei)
    np.savez(SURFACE_NPZ, coords=coords, nucleus_id=nucleus_id,
             downsample=DOWNSAMPLE, min_nucleus_voxels=MIN_NUCLEUS_VOXELS)
    print(f"\nSaved {len(coords):,} surface voxels to {SURFACE_NPZ}")
    return coords, nucleus_id


# ====================== stage 2: mito distances =======================
def compute_mito_distances(coords, sid):
    trees = {int(n): cKDTree(coords[sid == n].astype(np.float64)) for n in np.unique(sid)}
    n_nuc = len(trees)
    print(f"Surface voxels: {len(coords):,} across {n_nuc} nuclei")
    for n in sorted(trees):
        print(f"  nucleus {n}: {trees[n].n:,} surface voxels")

    nuclei = zarr.open(NUCLEI_PATH, mode='r')
    results = []
    df = pd.DataFrame()

    with h5py.File(MITO_PATH, 'r') as store:
        mito_ids = sorted(store.keys(), key=lambda k: int(k))
        pbar = tqdm(mito_ids, desc="Mitochondria")
        try:
            for mid in pbar:
                pbar.set_description(f"Mito ID {mid}")
                ds = store[mid]
                attrs = ds.attrs
                b = [int(v) for v in attrs['bounding_box']]
                bmin = np.array([b[0], b[2], b[4]])

                mask = ds[:] > 0
                vox = np.argwhere(mask) + bmin           # mito voxels, array coords
                if len(vox) == 0:
                    tqdm.write(f"Mito {mid}: empty mask, skipped")
                    continue
                centroid = vox.mean(axis=0)

                # distance to each nucleus's surface (voxels -> nm)
                d_cent = {n: t.query(centroid)[0] * VOXEL_NM for n, t in trees.items()}
                d_min = {n: t.query(vox, workers=-1)[0].min() * VOXEL_NM
                         for n, t in trees.items()}

                # overlap with the nuclei mask / is the centroid inside a nucleus?
                crop = np.asarray(nuclei[b[0]:b[1], b[2]:b[3], b[4]:b[5]]) > 0
                if crop.shape != mask.shape:
                    tqdm.write(f"Mito {mid}: mask shape {mask.shape} != bbox crop {crop.shape}")
                    overlap, inside = -1, False
                else:
                    overlap = int((crop & mask).sum())
                    ci = np.clip(np.round(centroid - bmin).astype(int),
                                 0, np.array(crop.shape) - 1)
                    inside = bool(crop[tuple(ci)])

                nearest = min(d_cent, key=d_cent.get)
                dist = d_cent[nearest]
                if inside:
                    dist = -dist                          # negative = centroid inside nucleus mask
                dmin = 0.0 if overlap > 0 else min(d_min.values())

                volume = float(attrs['volume'])           # voxel^3 (mesh in voxel coordinates)
                row = {'mito_id': int(mid),
                       'volume': volume,
                       'volume_um3': volume * VOXEL_NM ** 3 / 1e9,
                       'voxel_count': float(attrs.get('voxel_count', np.nan)),
                       'nearest_nucleus_id': int(nearest),
                       'distance_nm': float(dist),        # centroid -> nearest surface voxel
                       'distance_um': float(dist) / 1000.0,
                       'dist_min_nm': float(dmin),        # closest mito voxel -> surface
                       'dist_min_um': float(dmin) / 1000.0,
                       'centroid_inside_nucleus': inside,
                       'overlap_voxels': overlap,
                       'n_nuclei': n_nuc}
                for n in sorted(d_cent):
                    row[f'dist_nm_to_nucleus_{n}'] = float(d_cent[n])
                results.append(row)
        finally:
            # saved even if interrupted
            df = pd.DataFrame(results)
            df.to_csv(OUT_CSV, index=False)
            print(f"\nSaved {len(df)} rows to {OUT_CSV}")

    if len(df):
        print("Mitos assigned to each nucleus (nearest surface):")
        print(df.nearest_nucleus_id.value_counts().sort_index().to_string())
        print(f"Mitos overlapping the nuclei mask: {(df.overlap_voxels > 0).sum()}")
        print(f"Centroid distance (µm): min {df.distance_um.min():.2f}, "
              f"median {df.distance_um.median():.2f}, max {df.distance_um.max():.2f}")
    return df


# ========================== stage 3: plot =============================
def make_scatter(df):
    d = df[[PLOT_X, 'volume_um3', 'nearest_nucleus_id']]
    d = d.replace([np.inf, -np.inf], np.nan).dropna()
    if LOG_Y:
        d = d[d.volume_um3 > 0]
    if len(d) < 3:
        print("Not enough data to plot.")
        return

    rho, p = spearmanr(d[PLOT_X], d.volume_um3)
    print(f"\nn = {len(d)}, Spearman rho = {rho:.3f}, p = {p:.2e}")
    for nid, sub in d.groupby('nearest_nucleus_id'):
        if len(sub) > 3:
            r, pp = spearmanr(sub[PLOT_X], sub.volume_um3)
            print(f"  nucleus {nid}: n = {len(sub)}, rho = {r:.3f}, p = {pp:.2g}")

    fig, ax = plt.subplots(figsize=(8, 6))
    for nid, sub in d.groupby('nearest_nucleus_id'):
        ax.scatter(sub[PLOT_X], sub.volume_um3, s=20, alpha=0.6,
                   label=f'Nucleus {nid} (n={len(sub)})')
    if LOG_Y:
        ax.set_yscale('log')
    ax.set_xlabel('Distance to nearest nuclear surface (µm)')
    ax.set_ylabel('Mitochondrial volume (µm³)' + (', log scale' if LOG_Y else ''))
    ax.set_title(f'Mito volume vs. distance to nuclear surface\n'
                 f'Spearman ρ = {rho:.3f}, p = {p:.2g}, n = {len(d)}')
    ax.legend(title='Nearest nucleus')
    plt.tight_layout()
    plt.show()


# ============================== main ==================================
def main():
    coords, sid = load_or_build_surface()
    df = compute_mito_distances(coords, sid)
    if MAKE_PLOT and len(df):
        make_scatter(df)


if __name__ == '__main__':
    main()