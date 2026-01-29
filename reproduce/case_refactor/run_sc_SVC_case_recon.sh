#!/usr/bin/env bash
set -euo pipefail

# Example runner for sc_SVC_case_recon.py
# Adjust variables below as needed.

PATIENT_ID="P2CRC"
DATA_TYPE="Xenium"
RAW_DATA_PATH="/cpfs01/projects-HDD/cfff-c7cd658afc74_HDD/jiaoyifeng/code/raw_data"
OUTPUT_ROOT="output/sc_SVC_case"
SC_REF_FILE="adata_sc_all_reanno.h5ad"
SELECT_CT="Fibroblast"
CELL_TYPE_COL="Level1"
SUB_CELL_TYPE_COL="Level2"
ST_MIN_TRANSCRIPTS=60
ST_MIN_CELLS=100
SC_MIN_CELLS=100
RESOLUTIONS="0.6,0.7,0.8"
# SELECT_RES can be empty to auto-pick best resolution.
SELECT_RES=""

python sc_SVC_case_recon.py \
  --patient-id "${PATIENT_ID}" \
  --data-type "${DATA_TYPE}" \
  --raw-data-path "${RAW_DATA_PATH}" \
  --output-root "${OUTPUT_ROOT}" \
  --sc-ref-file "${SC_REF_FILE}" \
  --select-ct "${SELECT_CT}" \
  --cell-type-col "${CELL_TYPE_COL}" \
  --sub-cell-type-col "${SUB_CELL_TYPE_COL}" \
  --st-min-transcripts "${ST_MIN_TRANSCRIPTS}" \
  --st-min-cells "${ST_MIN_CELLS}" \
  --sc-min-cells "${SC_MIN_CELLS}" \
  --resolutions "${RESOLUTIONS}" \
  ${SELECT_RES:+--select-res "${SELECT_RES}"}
