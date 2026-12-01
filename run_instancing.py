import subprocess
from pathlib import Path

INSTANCE_PY = "/home/wic109/san/instance.py"
DATA_ROOT = Path("/n/scratch/users/w/wic109/zarr")
OUT_DIR = DATA_ROOT / "/n/scratch/users/w/wic109/hdf5"

INPUTS = {
    "endothelial": [
        ## brain chemfix
        # "dorsal_2_crop.zarr/labels/[mito_skelws]",
        # "cortex_3.zarr/labels/[empanada_mito_clean_skelws_no_nuclei]",
        # "cerebellum_4.zarr/labels/[empanada_mito_skelws_clean]",
        # "cerebellum_5.zarr/labels/[empanada_mito_skelws_ccl]",
        # "hippocampus_2.zarr/vessel_set_1/labels/[mito_ec_only_ws]",
        # "hippocampus_3.zarr/vessel_set_1/labels/[mito_ec_only_ws]",
        # "hippocampus_3.zarr/vessel_set_2/labels/[mito_ec_only_ws]",
        ## heart chemfix
        # "heart_6.zarr/vessel_set_1/labels/[mito_proofread_ec_only_dusted]",
        "heart_6.zarr/vessel_set_2/[mito_proofread_ec_only_dusted]", #filepath edited for O2
        ## liver chemfix
        # "jrc_mus-liver_crops.zarr/mito_vessel_s0_skelws_ccl",
        # ## kidney chemfix (mary_crop_1 ... mary_crop_14)
        # *[f"kidney_1.zarr/mary_crop_{n}/labels/[mito_overlap_skelws]" for n in range(1, 15)],
        # # brain HPF
        # "cortex_4.zarr/vessel_set_1/labels/[mito_proofread_ec]",
        # "cortex_4.zarr/vessel_set_2/labels/[mito_proofread_ec]",
        # ## heart HPF (vessel_crop_1 ... vessel_crop_18)
        # *[f"heart_4.zarr/vessel_crop_{n}/labels/[empanada_mito_skelws]" for n in range(1, 19)],
    ],
    "pericyte": [
        ## brain chemfix
        # "dorsal_2_crop.zarr/labels/[mito_pericyte_skelws]",
        # "cortex_3.zarr/labels/[mito_pericyte_skelws]",
        # "cerebellum_4.zarr/labels/[mito_pericyte_skelws]",
        # "cerebellum_5.zarr/labels/[mito_pericyte_skelws]",
        # "hippocampus_2.zarr/vessel_set_1/labels/[mito_pericyte_only_ws]",
        # "hippocampus_3.zarr/vessel_set_1/labels/[mito_pericyte_skelws]",
        # "hippocampus_3.zarr/vessel_set_2/labels/[mito_pericyte_skelws]",
        # ## heart chemfix
        # "heart_6.zarr/vessel_set_1/labels/[mito_proofread_pericyte_only]",
        # "heart_6.zarr/vessel_set_2/labels/[mito_proofread_pericyte_only]",
    ],
    "non_ec": [
        ## brain chemfix
        # "dorsal_2_crop.zarr/labels/[mito_non_EC_ccl]",
        # "cortex_3.zarr/labels/[empanada_mito_non-ec_ccl]",
        # "cerebellum_4.zarr/labels/[empanada_mito_non-ec_ccl]",
        # "cerebellum_5.zarr/labels/[empanada_mito_non-ec_ccl]",
        # "hippocampus_2.zarr/vessel_set_1/labels/[empanada_mito_non-ec_ccl]",
        "hippocampus_3.zarr/vessel_set_1/[empanada_mito_non-ec_ccl]", #filepath edited for O2
        "hippocampus_3.zarr/vessel_set_2/[empanada_mito_non-ec_ccl]", #filepath edited for O2
    ],
}

def out_name(celltype, rel):
    zarr, _, rest = rel.partition(".zarr/")
    sample = zarr.removesuffix("_crop")
    parts = rest.split("/")
    # subset = folders between the zarr and "labels/"
    # (if there's no "labels" folder, everything except the dataset name)
    if "labels" in parts:
        subset = parts[:parts.index("labels")]
    else:
        subset = parts[:-1]
    return "_".join([sample, *subset, celltype]) + ".hdf5"

OUT_DIR.mkdir(parents=True, exist_ok=True)

# Flatten into one list so we can count progress
jobs = [(ct, rel) for ct, rels in INPUTS.items() for rel in rels]
total = len(jobs)
failed = []

for i, (celltype, rel) in enumerate(jobs, start=1):
    name = out_name(celltype, rel)
    print(f"\n>>> [{i}/{total}] Starting: {name}")
    result = subprocess.run([
        "python3", INSTANCE_PY,
        "-i", str(DATA_ROOT / rel),
        "-o", str(OUT_DIR / name),
        "--cube-size", "512",
        "--dust-threshold", "1000",
        "--exclude-edge-instances",
    ])
    if result.returncode != 0:
        print(f"\n*** [{i}/{total}] FAILED: {name} (input: {rel}, exit code {result.returncode}) ***\n")
        failed.append(name)
    else:
        print(f"\n=== [{i}/{total}] DONE: {name} ===\n")

print(f"Finished. {total - len(failed)}/{total} succeeded.")
if failed:
    print("Failed jobs:")
    for name in failed:
        print(f"  - {name}")