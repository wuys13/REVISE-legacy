#!/usr/bin/env bash
set -euo pipefail

raw_data_path="${RAW_DATA_PATH:-./raw_data/Sim2Real-ST}"
run_stamp="${RUN_STAMP:-$(date +%Y%m%d_%H%M%S)}"
save_path="${SAVE_PATH:-results_unified/benchmark_runs/${run_stamp}}"
sample_patient="${SAMPLE_PATIENT:-P2CRC}"
sample_parts=(${SAMPLE_PARTS:-part1})
config_path="${CONFIG_PATH:-revise/revise.yaml}"

mkdir -p "${save_path}"


cf="segmentation"
for sample_part in "${sample_parts[@]}"; do
    mkdir -p 0_records/${sample_patient}_${sample_part}
    echo "Start patient_id: ${sample_patient}; part ${sample_part}; task ${cf} ....."
    nohup python -u benchmark_main.py --config "${config_path}" \
                             --cf ${cf} \
                             --raw_data_path "${raw_data_path}" \
                             --task ${cf} \
                             --st_file xenium_spot.h5ad \
                             --gt_svc_file selected_xenium.h5ad \
                             --sc_ref_file real_sc_ref.h5ad \
                             --sample_name "${sample_patient}/cut_${sample_part}" \
                             --save_path "${save_path}" \
                             > "0_records/${sample_patient}_${sample_part}/${cf}.log" 2>&1 &
done
wait
