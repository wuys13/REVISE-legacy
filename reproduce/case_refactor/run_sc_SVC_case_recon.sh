#!/usr/bin/env bash

PATIENT_ID="P2CRC"
DATA_TYPE="Xenium"
SELECT_CT="Fibroblast"
SC_REF_FILE="adata_sc_all_reanno.h5ad"
RAW_DATA_PATH="../../raw_data"
OUTPUT_ROOT="output/sc_SVC_case"

mkdir -p 0_records/${PATIENT_ID}_application
echo "Start patient_id: ${PATIENT_ID} ....."
python -u sc_SVC_case_recon.py --patient-id ${PATIENT_ID} \
                         --data-type ${DATA_TYPE} \
                         --raw-data-path ${RAW_DATA_PATH} \
                         --output-root  ${OUTPUT_ROOT} \
                         --sc-ref-file ${SC_REF_FILE}\
                         --select-ct ${SELECT_CT} \
                         > 0_records/${PATIENT_ID}_application/sc_SVC_case_recon.log 2>&1 &
echo "All tasks are running! Check results in the 'logs' folder until all tasks are done."
