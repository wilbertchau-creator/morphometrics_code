path="/n/scratch/users/w/wic109/hdf5"

files=(

        'dorsal_2_endothelial.hdf5'
        'cortex_3_endothelial.hdf5'
        'cerebellum_4_endothelial.hdf5'
        'cerebellum_5_endothelial.hdf5'
        'hippocampus_2_vessel_set_1_endothelial.hdf5'
        'hippocampus_3_vessel_set_1_endothelial.hdf5'
        'hippocampus_3_vessel_set_2_endothelial.hdf5'

        'dorsal_2_pericyte.hdf5'
        'cortex_3_pericyte.hdf5'
        'cerebellum_4_pericyte.hdf5'
        'cerebellum_5_pericyte.hdf5'
        'hippocampus_2_vessel_set_1_pericyte.hdf5'
        'hippocampus_3_vessel_set_1_pericyte.hdf5' 
        'hippocampus_3_vessel_set_2_pericyte.hdf5'

        'dorsal_2_non_ec.hdf5'
        'cortex_3_non_ec.hdf5'
        'cerebellum_4_non_ec.hdf5'
        'cerebellum_5_non_ec.hdf5'
        'hippocampus_2_vessel_set_1_non_ec.hdf5'
        'hippocampus_3_vessel_set_1_non_ec.hdf5'  
        'hippocampus_3_vessel_set_2_non_ec.hdf5' 

        #'heart_6_vessel_set_1_mito_round2.hdf5'
        #'heart_6_vessel_set_2_mito_round2.hdf5'
        'heart_6_vessel_set_2_mito_round2_ec_only.hdf5'
        'heart_6_vessel_set_1_mito_round2_ec_only.hdf5'

        'heart_6_vessel_set_1_mito_round2_pericyte_only.hdf5'
        'heart_6_vessel_set_2_mito_round2_pericyte_only.hdf5'

        'jrc_mus-liver_crops_endothelial.hdf5'

        'kidney_1_mary_crop_1_mito_skelws_16nm.hdf5'
        'kidney_1_mary_crop_2_mito_skelws_16nm.hdf5'
        'kidney_1_mary_crop_3_mito_skelws_16nm.hdf5'
        'kidney_1_mary_crop_4_mito_skelws_16nm.hdf5'
        'kidney_1_mary_crop_5_mito_skelws_16nm.hdf5'
        'kidney_1_mary_crop_6_mito_skelws_16nm.hdf5'
        'kidney_1_mary_crop_7_mito_skelws_16nm.hdf5'
        'kidney_1_mary_crop_8_mito_skelws_16nm.hdf5'
        'kidney_1_mary_crop_9_mito_skelws_16nm.hdf5'
        'kidney_1_mary_crop_10_mito_skelws_16nm.hdf5'
        'kidney_1_mary_crop_11_mito_skelws_16nm.hdf5'
        'kidney_1_mary_crop_12_mito_skelws_16nm.hdf5'
        'kidney_1_mary_crop_13_mito_skelws_16nm.hdf5'
        'kidney_1_mary_crop_14_mito_skelws_16nm.hdf5'

        'cortex_4_vessel_set_1_mito_ec_only.hdf5'
        'cortex_4_vessel_set_2_mito_ec_only.hdf5'
        'cortex_5_mito_ec_only.hdf5'
        'cortex_2_vessel_set_2_mito_ec_only.hdf5'
        'cortex_2_vessel_set_1_mito_ec_only.hdf5'

        'cortex_5_mito_pericyte_only.hdf5'
        'cortex_4_vessel_set_2_mito_pericyte_only.hdf5'
        'cortex_4_vessel_set_1_mito_pericyte_only.hdf5'
        'cortex_2_vessel_set_2_mito_pericyte_only.hdf5' 
        'cortex_2_vessel_set_1_mito_pericyte_only.hdf5'

        #'heart_4_mito_unproofread.hdf5'
        'heart_4_mito_unproofread_ec_only.hdf5'
        'heart_5_mito_unproofread_ec_only.hdf5'
        #'heart_4_mito_proofread.hdf5'
        'heart_4_mito_proofread_ec_only.hdf5'

        'heart_5_mito_unproofread_pericyte_only.hdf5'
        'heart_4_mito_unproofread_pericyte_only.hdf5'
        'heart_4_mito_proofread_pericyte_only.hdf5'
                
 

)

total=${#files[@]}
count=0

for filename in "${files[@]}"; do
    count=$((count + 1))
    echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
    echo "[$count/$total] Processing: $filename"
    echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
    python /home/wic109/morphometrics_code/convert_nm_to_um.py --input "$path/$filename"
done

echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "All $total files processed!"