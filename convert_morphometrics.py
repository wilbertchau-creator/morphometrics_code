#!/usr/bin/env python3
"""
convert_morphometrics.py

Converts morphometric attributes stored in voxel units to nanometers.
Overwrites existing attributes with converted values.

Does NOT recalculate any morphometrics — only reads and converts existing
attributes.

Usage:
    python convert_morphometrics.py --input /path/to/file.hdf5 --voxel-size 8
    python convert_morphometrics.py --input /path/to/file.hdf5 --voxel-size 16
"""

import argparse
import h5py
import numpy as np


# ─────────────────────────────────────────────────────────────────────────────
#  Conversion definitions
#
#  Each entry is:
#      (attr, power)
#
#  The conversion factor is voxel_size ** power:
#      power = 1  →  linear (nm)       e.g. length, diameter, circumference
#      power = 2  →  area   (nm²)      e.g. surface area, cross-sectional area,
#                                           convex hull SA, moment of inertia
#      power = 3  →  volume (nm³)      e.g. volume
#
#  Dimensionless metrics (sphericity, symmetry) are not listed here and
#  are left untouched.
# ─────────────────────────────────────────────────────────────────────────────

CONVERSIONS = [
    # Volume
    ('volume',                          3),

    # Surface areas
    ('surface_area',                    2),
    ('convex_hull_surface_area',        2),

    # Cross-sectional areas
    ('cs_area_major_axis',              2),
    ('cs_area_intermediate_axis',       2),
    ('cs_area_minor_axis',              2),

    # Moments of inertia (units = sum of squared distances → nm²)
    ('inertia_major_axis',              2),
    ('inertia_intermediate_axis',       2),
    ('inertia_minor_axis',              2),

    # Lengths
    ('length_major_axis',               1),
    ('length_intermediate_axis',        1),
    ('length_minor_axis',               1),

    # Diameter
    ('diameter',                        1),

    # Circumferences
    ('circumference_major_axis',        1),
    ('circumference_intermediate_axis', 1),
    ('circumference_minor_axis',        1),
]


# ─────────────────────────────────────────────────────────────────────────────
#  Core processing
# ─────────────────────────────────────────────────────────────────────────────

def convert_file(filepath, voxel_size):
    with h5py.File(filepath, 'r+') as store:
        mito_ids = list(store.keys())
        print(f"Found {len(mito_ids)} mitochondria in: {filepath}")
        print(f"Voxel size: {voxel_size} nm\n")

        for mito_id in mito_ids:
            try:
                attrs = store[mito_id].attrs
                converted_count = 0
                skipped = []

                for attr, power in CONVERSIONS:
                    if attr in attrs:
                        factor = voxel_size ** power
                        attrs[attr] = attrs[attr] * factor
                        converted_count += 1
                    else:
                        skipped.append(attr)

                if skipped:
                    print(f"  [{mito_id}] Converted {converted_count} attributes. Missing: {skipped}")
                else:
                    print(f"  [{mito_id}] Done — {converted_count} attributes converted.")

            except Exception as e:
                print(f"  [{mito_id}] ERROR: {e}")

        print(f"\nFinished. Processed {len(mito_ids)} mitochondria.")


# ─────────────────────────────────────────────────────────────────────────────
#  Entry point
# ─────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Convert morphometric attributes from voxel units to nanometers."
    )
    parser.add_argument(
        '--input',
        required=True,
        help='Path to the HDF5 file containing mitochondria instances.'
    )
    parser.add_argument(
        '--voxel-size',
        required=True,
        type=int,
        choices=[8, 16],
        help='Isotropic voxel size in nanometers (8 or 16).'
    )
    args = parser.parse_args()
    convert_file(args.input, args.voxel_size)


if __name__ == '__main__':
    main()