#!/usr/bin/env bash
set -euo pipefail

raw_data_path="${RAW_DATA_PATH:-./raw_data/Real_application}"
sample_name="${SAMPLE_NAME:-P2CRC}"
data_type="${DATA_TYPE:-Xenium}"
sc_ref_file="${SC_REF_FILE:-adata_sc_all_reanno.h5ad}"
save_path="${SAVE_PATH:-results_unified/application_sc_SVC_case}"
config_path="${CONFIG_PATH:-revise/revise.yaml}"

# Selected resolution for the target cell type.
select_ct="${SELECT_CT:-Fibroblast}"
select_resolution="${SELECT_RESOLUTION:-0.8}"

echo "Start sample_name: ${sample_name} ....."
python -u application_sc_SVC_recon.py \
    --config "${config_path}" \
    --sample_name "${sample_name}" \
    --data_type "${data_type}" \
    --raw_data_path "${raw_data_path}" \
    --save_path "${save_path}" \
    --sc_ref_file "${sc_ref_file}" \
    --select_ct "${select_ct}" \
    --select_resolution "${select_resolution}" \
    --legacy_mode \
    --save_adata_flag

echo "Finished. Check outputs under ${save_path}."
