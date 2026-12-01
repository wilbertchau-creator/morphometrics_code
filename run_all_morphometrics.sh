path="/mnt/data/mito_all_morphometrics"

files=(
    # #brain chemfix endothelial
    # "dorsal_2_endothelial.hdf5"
    # "cortex_3_endothelial.hdf5"
    # "cerebellum_4_endothelial.hdf5"
    # "cerebellum_5_endothelial.hdf5"
    # "hippocampus_2_vessel_set_1_endothelial.hdf5"
    # "hippocampus_3_vessel_set_1_endothelial.hdf5"
    # "hippocampus_3_vessel_set_2_endothelial.hdf5"

    # ##brain chemfix pericyte
    # "dorsal_2_pericyte.hdf5"
    # "cortex_3_pericyte.hdf5"
    # "cerebellum_4_pericyte.hdf5"
    # "cerebellum_5_pericyte.hdf5"
    # "hippocampus_2_vessel_set_1_pericyte.hdf5"
    # "hippocampus_3_vessel_set_1_pericyte.hdf5"
    # "hippocampus_3_vessel_set_2_pericyte.hdf5"

    # ##brain chemfix non-ec
    # "dorsal_2_non_ec.hdf5"
    # "cortex_3_non_ec.hdf5"
    # "cerebellum_4_non_ec.hdf5"
    # "cerebellum_5_non_ec.hdf5"
    # "hippocampus_2_vessel_set_1_non_ec.hdf5"
    # #"hippocampus_3_vessel_set_1_non_ec.hdf5" not instanced yet
    # #"hippocampus_3_vessel_set_2_non_ec.hdf5" not instanced yet

    # #Heart chemfix endothelial 
    # "heart_6_vessel_set_1_endothelial.hdf5" 
    # #"heart_6_vessel_set_2_endothelial.hdf5" not instanced yet

    # #heart chemfix pericyte
    # "heart_6_vessel_set_1_pericyte.hdf5"
    # "heart_6_vessel_set_2_pericyte.hdf5"


    # ##liver chemfix endothelial
    # "jrc_mus-liver_crops_endothelial.hdf5"

    # ##kidney chemfix endothelial
    # "kidney_1_mary_crop_1_endothelial.hdf5"
    # "kidney_1_mary_crop_2_endothelial.hdf5"
    # "kidney_1_mary_crop_3_endothelial.hdf5"
    # "kidney_1_mary_crop_4_endothelial.hdf5"
    # "kidney_1_mary_crop_5_endothelial.hdf5"
    # "kidney_1_mary_crop_6_endothelial.hdf5"
    # "kidney_1_mary_crop_7_endothelial.hdf5"
    # "kidney_1_mary_crop_8_endothelial.hdf5"
    # "kidney_1_mary_crop_9_endothelial.hdf5"
    # "kidney_1_mary_crop_10_endothelial.hdf5"
    # "kidney_1_mary_crop_11_endothelial.hdf5"
    # "kidney_1_mary_crop_12_endothelial.hdf5"
    # "kidney_1_mary_crop_13_endothelial.hdf5"
    # "kidney_1_mary_crop_14_endothelial.hdf5"

    # ##Brain HPF endothelial
    # "cortex_4_vessel_set_1_endothelial.hdf5"
    # "cortex_4_vessel_set_2_endothelial.hdf5"

    # ##heart HPF endothelial
    # "heart_4_vessel_crop_1_endothelial.hdf5"
    # "heart_4_vessel_crop_2_endothelial.hdf5"
    # "heart_4_vessel_crop_6_endothelial.hdf5"
    # "heart_4_vessel_crop_8_endothelial.hdf5"
    # "heart_4_vessel_crop_10_endothelial.hdf5"
    # "heart_4_vessel_crop_11_endothelial.hdf5"
    # "heart_4_vessel_crop_12_endothelial.hdf5"
    # "heart_4_vessel_crop_13_endothelial.hdf5"
    # "heart_4_vessel_crop_14_endothelial.hdf5"
    # "heart_4_vessel_crop_15_endothelial.hdf5"
    # "heart_4_vessel_crop_16_endothelial.hdf5"
    # "heart_4_vessel_crop_17_endothelial.hdf5"
    # "heart_4_vessel_crop_18_endothelial.hdf5"

    ##New Files Nov.19

    "heart_6_vessel_set_2_mito_round2.hdf5"
    "heart_6_vessel_set_2_mito_round2_pericyte_only.hdf5"
    "heart_6_vessel_set_2_mito_round2_ec_only.hdf5" 
    "heart_6_vessel_set_1_mito_round2.hdf5" 
    "heart_6_vessel_set_1_mito_round2_pericyte_only.hdf5" 
    "heart_6_vessel_set_1_mito_round2_ec_only.hdf5"
    "heart_4_mito_unproofread.hdf5"
    "heart_4_mito_unproofread_pericyte_only.hdf5" 
    "heart_4_mito_unproofread_ec_only.hdf5" 
    "heart_4_mito_proofread.hdf5" 
    "heart_4_mito_proofread_pericyte_only.hdf5" 
    "heart_4_mito_proofread_ec_only.hdf5" 
    "cortex_5_mito_pericyte_only.hdf5" 
    "cortex_5_mito_ec_only.hdf5" 
    "cortex_4_vessel_set_2_mito_pericyte_only.hdf5" 
    "cortex_4_vessel_set_2_mito_ec_only.hdf5" 
    "cortex_4_vessel_set_1_mito_pericyte_only.hdf5" 
    "cortex_4_vessel_set_1_mito_ec_only.hdf5" 
    "cortex_2_vessel_set_2_mito_pericyte_only.hdf5" 
    "cortex_2_vessel_set_2_mito_ec_only.hdf5" 
    "cortex_2_vessel_set_1_mito_pericyte_only.hdf5" 
    "cortex_2_vessel_set_1_mito_ec_only.hdf5"
    


)


total=${#files[@]}
count=0

for filename in "${files[@]}"; do
    count=$((count + 1))
    echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
    echo "[$count/$total] Processing: $filename"
    echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
    python /home/wilbert/3dem/san/mito_morphometrics.py --input "$path/$filename"
done

echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "All $total files processed!"