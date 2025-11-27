raw_data_path="../../raw_data/Sim2Real-ST"
sample_patient=P2CRC

mkdir -p 0_records/${sample_patient}
    echo "Start patient_id: ${sample_patient} ....."
    python -u application_sp_main.py --raw_data_path ${raw_data_path} \
                         --sample_name ${sample_patient} \
                         --st_file HD.h5ad \
                         --sc_ref_file adata_sc_all_reanno.h5ad \
                         --subsample