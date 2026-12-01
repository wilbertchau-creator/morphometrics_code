#!/usr/bin/env python3
"""
morphometrics_then_convert.py

Computes morphometric attributes for mitochondria instances stored in an HDF5
file and writes the results back as attributes on each dataset, in nanometers
(8 nm isotropic voxels).

Usage:
    python morphometrics_then_convert.py --input /path/to/file.hdf5
"""

import argparse
import h5py
import numpy as np
import skimage as ski
import pyvista as pv
from scipy.ndimage import label as scipy_label
from scipy.spatial.distance import cdist
from scipy.spatial import ConvexHull

VOXEL_SIZE_NM = 16   # isotropic voxel size in nm


def to_nm(value, power):
    """
    Convert a voxel-unit value to nm.
        power = 1 -> length (nm)
        power = 2 -> area   (nm^2)
        power = 3 -> volume (nm^3)
    """
    return value * (VOXEL_SIZE_NM ** power)


# ─────────────────────────────────────────────────────────────────────────────
#  Helper functions (computed in voxel units)
# ─────────────────────────────────────────────────────────────────────────────

def keep_largest_component(data):
    """
    If the binary mask contains multiple disconnected components, keep only
    the largest one. Returns the cleaned array and the number of components
    that were found.
    """
    labeled, n = scipy_label(data)

    if n <= 1:
        return data, n

    volumes = [(i, np.sum(labeled == i)) for i in range(1, n + 1)]
    volumes.sort(key=lambda x: x[1], reverse=True)
    largest_label = volumes[0][0]

    return (labeled == largest_label).astype(np.uint8), n


def compute_bounding_box(data):
    """
    Compute the bounding box of nonzero voxels in a binary array.
    Returns [z_min, z_max, y_min, y_max, x_min, x_max] where the max values
    are exclusive (one past the last valid index).
    """
    nonzero_coords = np.argwhere(data == 1)
    mins = nonzero_coords.min(axis=0)
    maxs = nonzero_coords.max(axis=0) + 1  # exclusive upper bound

    return np.array([
        mins[0], maxs[0],
        mins[1], maxs[1],
        mins[2], maxs[2],
    ])


def build_smoothed_mesh(data):
    """
    Build a smoothed pyvista mesh from a binary voxel array using the same
    pipeline as the instancing script.
    """
    verts, faces, _, _ = ski.measure.marching_cubes(np.pad(data, 1), 0)
    mesh = pv.PolyData(
        verts,
        np.concatenate([np.repeat(3, len(faces)), faces.flatten(order='F')])
        .reshape(4, -1)
        .T,
    )
    surf = mesh.extract_surface()
    smooth = surf.smooth_taubin(n_iter=50, pass_band=0.05)
    smooth = smooth.decimate(0.9)
    return smooth


def compute_volume(smooth):
    return smooth.volume


def compute_surface_area(smooth):
    return smooth.area


def compute_sphericity(volume, surface_area):
    """Dimensionless, so it doesn't need unit conversion."""
    return (np.pi ** (1 / 3)) * ((6 * volume) ** (2 / 3)) / surface_area


def compute_pca(voxel_coords):
    """
    Compute PCA on voxel coordinates.
    Returns centered_coords, sorted eigenvalues, and sorted eigenvectors.
    """
    centroid = np.mean(voxel_coords, axis=0)
    centered_coords = voxel_coords - centroid

    cov_matrix = np.cov(centered_coords.T)
    eigenvalues, eigenvectors = np.linalg.eigh(cov_matrix)

    idx = np.argsort(eigenvalues)[::-1]
    eigenvalues  = eigenvalues[idx]
    eigenvectors = eigenvectors[:, idx]

    return centered_coords, eigenvalues, eigenvectors


def compute_2d_projections(centered_coords, eigenvectors):
    """
    For each of the 3 principal axes, project voxel coordinates onto the
    perpendicular 2D plane. Returns a list of 3 (N, 2) arrays.
    """
    projections = []
    for i in range(3):
        other_axes = [j for j in range(3) if j != i]
        proj_2d = np.column_stack([
            np.dot(centered_coords, eigenvectors[:, other_axes[0]]),
            np.dot(centered_coords, eigenvectors[:, other_axes[1]])
        ])
        projections.append(proj_2d)
    return projections


def compute_symmetry(projections):
    """
    DICE-based bilateral symmetry in the projected 2D plane for each
    principal axis. Dimensionless.
    """
    symmetries = np.zeros(3)
    for i, proj in enumerate(projections):
        proj_rounded     = np.round(proj).astype(int)
        unique_positions = np.unique(proj_rounded, axis=0)
        unique_set       = set(map(tuple, unique_positions))
        mirrored_set     = set((-p[0], -p[1]) for p in unique_positions)
        overlap          = len(unique_set & mirrored_set)
        total            = len(unique_positions)
        symmetries[i]    = (2 * overlap) / (2 * total) if total > 0 else 0
    return symmetries


def compute_circumference(projections):
    """
    Circumference (boundary voxel count in the projected 2D plane)
    for each principal axis.
    """
    circumferences = np.zeros(3)
    for i, proj in enumerate(projections):
        proj_rounded     = np.round(proj).astype(int)
        unique_positions = np.unique(proj_rounded, axis=0)
        unique_set       = set(map(tuple, unique_positions))

        perimeter = 0
        for pos in unique_positions:
            neighbors = [
                (pos[0] + dx, pos[1] + dy)
                for dx in [-1, 0, 1]
                for dy in [-1, 0, 1]
                if not (dx == 0 and dy == 0)
            ]
            if any(n not in unique_set for n in neighbors):
                perimeter += 1

        circumferences[i] = perimeter
    return circumferences


def compute_cross_sectional_area(projections):
    """
    Cross-sectional area (unique projected voxel count) in the 2D plane
    perpendicular to each principal axis.
    """
    cs_areas = np.zeros(3)
    for i, proj in enumerate(projections):
        proj_rounded = np.round(proj).astype(int)
        cs_areas[i]  = len(np.unique(proj_rounded, axis=0))
    return cs_areas


def compute_moment_of_inertia(projections):
    """
    Moment of inertia (I = Σ r²) about each principal axis,
    using the raw (non-rounded) 2D projections.
    """
    moments = np.zeros(3)
    for i, proj in enumerate(projections):
        moments[i] = np.sum(proj[:, 0] ** 2 + proj[:, 1] ** 2)
    return moments


def compute_lengths(centered_coords, eigenvectors):
    """
    Span (max − min projection) along each principal axis.
    """
    lengths = np.zeros(3)
    for i in range(3):
        proj       = np.dot(centered_coords, eigenvectors[:, i])
        lengths[i] = np.max(proj) - np.min(proj)
    return lengths


def compute_diameter(voxel_coords):
    """
    Approximate the maximum diameter using the two-sweep method.
    """
    dists1 = cdist(voxel_coords[0:1], voxel_coords)[0]
    p1     = voxel_coords[np.argmax(dists1):np.argmax(dists1) + 1]
    dists2 = cdist(p1, voxel_coords)[0]
    p2_idx = np.argmax(dists2)
    return np.linalg.norm(p1[0] - voxel_coords[p2_idx])


def compute_convex_hull_surface_area(voxel_coords):
    """
    Surface area of the convex hull of the 3D voxel coordinates.
    """
    hull = ConvexHull(voxel_coords)
    return hull.area


# ─────────────────────────────────────────────────────────────────────────────
#  Core processing
# ─────────────────────────────────────────────────────────────────────────────

def process_file(filepath):
    with h5py.File(filepath, 'r+') as store:
        mito_ids = list(store.keys())
        print(f"Found {len(mito_ids)} mitochondria in: {filepath}")
        print(f"Voxel size: {VOXEL_SIZE_NM} nm\n")

        for mito_id in mito_ids:
            try:
                data = np.array(store[mito_id])

                # ── Preserve existing attributes before any dataset changes ───
                existing_attrs = dict(store[mito_id].attrs)

                # ── Keep largest component if multiple exist ───────────────────
                data, n_components = keep_largest_component(data)

                if n_components > 1:
                    print(f"  [{mito_id}] {n_components} components found — keeping largest component.")

                    # Recalculate voxel count based on trimmed data
                    new_voxel_count = int(np.sum(data))
                    existing_attrs['voxel_count'] = new_voxel_count

                    # Recalculate bounding box based on trimmed data
                    new_bbox = compute_bounding_box(data)
                    existing_attrs['bounding_box'] = new_bbox
                    print(f"  [{mito_id}] Bounding box recalculated: {new_bbox}")
                    print(f"  [{mito_id}] Voxel count recalculated: {new_voxel_count}")

                    # Overwrite dataset with trimmed data
                    del store[mito_id]
                    store.create_dataset(
                        mito_id, data=data, dtype=np.uint8,
                        compression='gzip', compression_opts=7
                    )

                    # Restore all preserved + updated attributes
                    for key, value in existing_attrs.items():
                        store[mito_id].attrs[key] = value

                # ── Get voxel coordinates ─────────────────────────────────────
                voxel_coords = np.argwhere(data == 1)

                if len(voxel_coords) == 0:
                    print(f"  [{mito_id}] Skipped — no foreground voxels found.")
                    continue

                # ── Build smoothed mesh (shared by volume, surface area, sphericity) ──
                smooth       = build_smoothed_mesh(data)
                volume       = compute_volume(smooth)
                surface_area = compute_surface_area(smooth)

                if volume == 0 or surface_area == 0:
                    print(f"  [{mito_id}] Skipped — zero volume or surface area.")
                    continue

                sphericity = compute_sphericity(volume, surface_area)

                # ── Shared PCA computation (done once per mitochondrion) ──────
                centered_coords, eigenvalues, eigenvectors = compute_pca(voxel_coords)
                projections = compute_2d_projections(centered_coords, eigenvectors)

                # ── Metrics (voxel units) ─────────────────────────────────────
                symmetries     = compute_symmetry(projections)
                circumfs       = compute_circumference(projections)
                cs_areas       = compute_cross_sectional_area(projections)
                moments        = compute_moment_of_inertia(projections)
                lengths        = compute_lengths(centered_coords, eigenvectors)
                diameter       = compute_diameter(voxel_coords)
                convex_hull_sa = compute_convex_hull_surface_area(voxel_coords)

                # ── Write attributes, converted to nm ─────────────────────────
                #    (voxel_count and bounding_box stay in voxel units)
                a = store[mito_id].attrs

                a['volume']                          = to_nm(volume, 3)
                a['surface_area']                    = to_nm(surface_area, 2)
                a['convex_hull_surface_area']        = to_nm(convex_hull_sa, 2)
                a['sphericity']                      = sphericity            # dimensionless

                a['symmetry_major_axis']             = symmetries[0]         # dimensionless
                a['symmetry_intermediate_axis']      = symmetries[1]
                a['symmetry_minor_axis']             = symmetries[2]

                a['circumference_major_axis']        = to_nm(circumfs[0], 1)
                a['circumference_intermediate_axis'] = to_nm(circumfs[1], 1)
                a['circumference_minor_axis']        = to_nm(circumfs[2], 1)

                a['cs_area_major_axis']              = to_nm(cs_areas[0], 2)
                a['cs_area_intermediate_axis']       = to_nm(cs_areas[1], 2)
                a['cs_area_minor_axis']              = to_nm(cs_areas[2], 2)

                a['inertia_major_axis']              = to_nm(moments[0], 2)
                a['inertia_intermediate_axis']       = to_nm(moments[1], 2)
                a['inertia_minor_axis']              = to_nm(moments[2], 2)

                a['length_major_axis']               = to_nm(lengths[0], 1)
                a['length_intermediate_axis']        = to_nm(lengths[1], 1)
                a['length_minor_axis']               = to_nm(lengths[2], 1)

                a['diameter']                        = to_nm(diameter, 1)

                print(f"  [{mito_id}] Done.")

            except Exception as e:
                print(f"  [{mito_id}] ERROR: {e}")

        print(f"\nFinished. Processed {len(mito_ids)} mitochondria.")


# ─────────────────────────────────────────────────────────────────────────────
#  Entry point
# ─────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Compute morphometrics (in nm, 8 nm voxels) for mitochondria "
                    "instances in an HDF5 file."
    )
    parser.add_argument(
        '--input',
        required=True,
        help='Path to the HDF5 file containing mitochondria instances.'
    )
    args = parser.parse_args()
    process_file(args.input)


if __name__ == '__main__':
    main()