#!/usr/bin/env bash

src="/home/albert/3dem/notebooks/mito_instances"
dest="wic109@transfer.rc.hms.harvard.edu:/n/scratch/users/w/wic109/hdf5"

files=(
  # heart_5_mito_unproofread_pericyte_only.hdf5
  # heart_5_mito_unproofread_ec_only.hdf5
  # heart_6_vessel_set_2_mito_round2.hdf5
  # heart_6_vessel_set_2_mito_round2_pericyte_only.hdf5
  # heart_6_vessel_set_2_mito_round2_ec_only.hdf5
  # heart_6_vessel_set_1_mito_round2.hdf5
  # heart_6_vessel_set_1_mito_round2_pericyte_only.hdf5
  # heart_6_vessel_set_1_mito_round2_ec_only.hdf5
  # heart_4_mito_unproofread.hdf5
  # heart_4_mito_unproofread_pericyte_only.hdf5
  # heart_4_mito_unproofread_ec_only.hdf5
  # heart_4_mito_proofread.hdf5
  # heart_4_mito_proofread_pericyte_only.hdf5
  # heart_4_mito_proofread_ec_only.hdf5
  # cortex_5_mito_pericyte_only.hdf5
  # cortex_5_mito_ec_only.hdf5
  # cortex_4_vessel_set_2_mito_pericyte_only.hdf5
  # cortex_4_vessel_set_2_mito_ec_only.hdf5
  # cortex_4_vessel_set_1_mito_pericyte_only.hdf5
  # cortex_4_vessel_set_1_mito_ec_only.hdf5
  # cortex_2_vessel_set_2_mito_pericyte_only.hdf5
  # cortex_2_vessel_set_2_mito_ec_only.hdf5
  # cortex_2_vessel_set_1_mito_pericyte_only.hdf5
  # cortex_2_vessel_set_1_mito_ec_only.hdf5
  kidney_1_mary_crop_1_mito_skelws_16nm.hdf5
  kidney_1_mary_crop_2_mito_skelws_16nm.hdf5
  kidney_1_mary_crop_3_mito_skelws_16nm.hdf5
  kidney_1_mary_crop_4_mito_skelws_16nm.hdf5
  kidney_1_mary_crop_5_mito_skelws_16nm.hdf5
  kidney_1_mary_crop_6_mito_skelws_16nm.hdf5
  kidney_1_mary_crop_7_mito_skelws_16nm.hdf5
  kidney_1_mary_crop_8_mito_skelws_16nm.hdf5
  kidney_1_mary_crop_9_mito_skelws_16nm.hdf5
  kidney_1_mary_crop_10_mito_skelws_16nm.hdf5
  kidney_1_mary_crop_11_mito_skelws_16nm.hdf5
  kidney_1_mary_crop_12_mito_skelws_16nm.hdf5
  kidney_1_mary_crop_13_mito_skelws_16nm.hdf5
  kidney_1_mary_crop_14_mito_skelws_16nm.hdf5
)

mkdir -p "$dest"

for file in "${files[@]}"; do
  sudo rsync -avP "$src/$file" "$dest/"
done