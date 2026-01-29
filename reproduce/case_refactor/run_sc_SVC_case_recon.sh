#!/usr/bin/env bash

PATIENT_ID="P2CRC"
DATA_TYPE="Xenium"
SELECT_CT="Fibroblast"
SC_REF_FILE="adata_sc_all_reanno.h5ad"
RAW_DATA_PATH="../../raw_data/Real_application"
OUTPUT_ROOT="output/sc_SVC_case"

echo "Start patient_id: ${PATIENT_ID} ....."
python -u sc_SVC_case_recon.py --patient_id ${PATIENT_ID} \
                         --data_type ${DATA_TYPE} \
                         --raw_data_path ${RAW_DATA_PATH} \
                         --output_root  ${OUTPUT_ROOT} \
                         --sc_ref_file ${SC_REF_FILE}\
                         --select_ct ${SELECT_CT} \
                         --select_resolution 0.8
echo "All tasks are running! Check results in the 'logs' folder until all tasks are done."
