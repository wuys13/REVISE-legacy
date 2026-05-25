#!/usr/bin/env bash
set -euo pipefail

# Supported confounding factors:
# segmentation/bin2cell/batch_effect/spot_size/gene_panel/gene_dropout
cfs=(segmentation bin2cell batch_effect spot_size gene_panel gene_dropout)

raw_data_path="${RAW_DATA_PATH:-./raw_data/Sim2Real-ST}"
run_stamp="$(date +%Y%m%d_%H%M%S)"
save_path="${SAVE_PATH:-results_unified/benchmark_runs/${run_stamp}}"
sample_patient="${SAMPLE_PATIENT:-P2CRC}"
sample_parts=(${SAMPLE_PARTS:-part1})
config_path="${CONFIG_PATH:-revise/revise.yaml}"

mkdir -p "${save_path}"
echo "Benchmark output root: ${save_path}"

for sample_part in "${sample_parts[@]}"; do
    sample_name="${sample_patient}/cut_${sample_part}"
    record_dir="0_records/${sample_patient}_${sample_part}"
    mkdir -p "${record_dir}"

    for cf in "${cfs[@]}"; do
        echo "Start sample=${sample_name}; cf=${cf} ....."
        nohup python -u benchmark_main.py \
            --config "${config_path}" \
            --confounding "${cf}" \
            --data-root "${raw_data_path}" \
            --dataset-task "${cf}" \
            --sample-name "${sample_name}" \
            --output-root "${save_path}" \
            > "${record_dir}/${cf}.log" 2>&1 &
    done
done

echo "All benchmark tasks are running. Check logs in 0_records/."
