# REVISE

<p align="center">
  <img src="./logo/REVISE.png" alt="REVISE logo" height="240" />
  <img src="./logo/Sim2Real-ST.png" alt="Sim2Real-ST logo" height="240" />
  <img src="./logo/SVC.png" alt="SVC logo" height="240" />
</p>

[![PyPI](https://img.shields.io/pypi/v/revise-svc.svg)](https://pypi.org/project/revise-svc/)
[![Documentation Status](https://readthedocs.org/projects/revise-svc/badge/?version=latest)](https://revise-svc.readthedocs.io/en/latest/?badge=latest)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

REVISE (REconstruction via Vision-integrated Spatial Estimation) reconstructs
**Spatially-inferred Virtual Cells (SVCs)** from spatial transcriptomics data
by integrating ST measurements, spatial or morphology-derived priors such as
segmentation mappings when available, and matched single-cell RNA-seq
references. The current public input layer consumes AnnData/H5AD by default
and optional SpatialData Zarr for ST tables; it does not require raw histology
image files.

The current codebase is organized around one configuration-driven engine,
`REVISEPipeline`, and two user-facing modes:

| Mode | Goal | Main entry points | Primary outputs |
| --- | --- | --- | --- |
| `benchmark` | Reproduce Sim2Real-ST evaluations across six confounding factors | `benchmark_main.py`, `benchmark_main.sh`, `reproduce/benchmark/*.ipynb` | `metrics_normalized.csv` with PCC, SSIM, MSE, and NRMSE |
| `application` | Reconstruct SVCs and run downstream real-data analysis | `application_sp_SVC_recon.py`, `application_sc_SVC_recon.py`, `reproduce/case/*.ipynb` | `sp_SVC.h5ad`, `sc_SVC_expr.h5ad`, `sc_SVC_spatial.h5ad`, notebook figures |

Documentation: <https://revise-svc.readthedocs.io/en/latest/>

Dataset and reproduced results: <https://zenodo.org/records/17705737>

## What REVISE Covers

Sim2Real-ST benchmarks six confounding factors across three spatial
transcriptomics platform types:

- Spatially heterogeneous factors: image segmentation artifacts and bin-to-cell
  assignment errors.
- Spatially homogeneous factors: spot size, batch effect, gene panel
  limitation, and gene dropout.

![Spatial transcriptomics limitations](png/ST_limitations.png)

<p align="center">Confounding factors that limit current spatial transcriptomics technologies</p>

REVISE reconstructs two complementary SVC types:

- `sp-SVC`: spatial refinement for hST platforms such as Visium HD.
- `sc-SVC`: molecular completion and cell-state refinement for iST/sST
  platforms such as Xenium and Visium.

![REVISE overview](png/REVISE_overview.png)

<p align="center">Overview of the REVISE framework</p>

## Architecture

Modern runs flow through:

1. `revise.framework.REVISEPipeline`
2. `revise/revise.yaml` profiles and runtime/io overrides
3. `revise.recon.pipeline.UnifiedReconstructionPipeline`
4. backend strategy and plugin registries in `revise/backend/`

`UnifiedReconstructionPipeline` owns the fixed lifecycle: input validation,
global anchoring, local unit preparation, graph construction, OT problem
construction, OT solving, expression update, SVC finalization, and optional
benchmark evaluation.

![REVISE workflow](png/revise-svc.png)

<p align="center">Configuration-driven REVISE workflow</p>

Compatibility runner classes are kept under `revise/backend/runners/` for
notebook compatibility and parity checks. New code should prefer
`REVISEPipeline` or the root wrapper scripts.

## Installation

Install the package from PyPI:

```bash
pip install revise-svc
```

Optional OT and analysis domains are installed independently:

```bash
pip install "revise-svc[tacco]"       # TACCO 0.5.0 for GA/LR OT
pip install "revise-svc[pathway]"     # pathway enrichment and AUCell
pip install "revise-svc[cci]"         # reproduce-notebook CCI dependencies
pip install "revise-svc[trajectory]"  # reproduce-notebook trajectory dependency
pip install "revise-svc[spatialdata]"
```

The CCI workflow still requires its separately obtained CellPhoneDB database
asset; the Python extra does not download research data.

Development install:

```bash
git clone https://github.com/wuys13/REVISE.git
cd REVISE
pip install -e ".[dev]"
```

Download Sim2Real-ST benchmark data and real application data from
[Zenodo](https://zenodo.org/records/17705737), then place them under
`raw_data/` if you want to reproduce the paper results.

## Quick Start

### Benchmark Mode

`benchmark_main.py` runs Sim2Real-ST cases and writes per-gene benchmark metrics.
The paper-facing metrics are PCC, SSIM, and MSE; NRMSE is also retained in the
CSV for compatibility with earlier reports.

```bash
python benchmark_main.py \
  --confounding segmentation \
  --data-root raw_data/Sim2Real-ST \
  --sample-name P2CRC/cut_part1 \
  --dataset-task segmentation \
  --output-root output/benchmark
```

Supported `--confounding` values:

- `segmentation`
- `bin2cell`
- `batch_effect`
- `spot_size`
- `gene_panel`
- `gene_dropout`

Use the merged launcher for multi-case reproduction:

```bash
bash benchmark_main.sh
```

### Application Mode

Application scripts default to `output/` subdirectories so notebook analysis can
load the reconstructed SVC files directly.

![SVC applications](png/SVC_applications.png)

<p align="center">Biological insights enabled by SVC reconstruction</p>

For hST / Visium HD style sp-SVC reconstruction:

```bash
python application_sp_SVC_recon.py \
  --data-root raw_data/Real_application \
  --sample-name P1CRC \
  --st-file HD.h5ad \
  --sc-ref-file adata_sc_all_reanno.h5ad
```

Default published notebook output:

```text
output/sp_SVC_case/<sample_name>/sp_SVC.h5ad
```

For iST / Xenium style sc-SVC reconstruction:

```bash
python application_sc_SVC_recon.py \
  --sample-name P2CRC \
  --st-file Xenium.h5ad \
  --data-root raw_data/Real_application \
  --sc-ref-file adata_sc_all_reanno.h5ad \
  --select-ct T
```

Default published notebook outputs:

```text
output/sc_SVC_case/<sample_name>_<data_type>/<select_ct>/sc_SVC_expr.h5ad
output/sc_SVC_case/<sample_name>_<data_type>/<select_ct>/sc_SVC_spatial.h5ad
```

### Minimal Input Format

For the default path, prepare two `.h5ad` files. Both files should use raw or
count-like expression in `X`; REVISE will do the route-specific normalization
internally. REVISE also supports optional SpatialData Zarr input for the ST
file; the selected SpatialData table is normalized into the same AnnData
contract before reconstruction. The single-cell reference and benchmark ground
truth inputs remain AnnData/H5AD inputs.

| File | Required fields | Meaning |
| --- | --- | --- |
| `st.h5ad` | `X`, `var_names`, `obsm["spatial"]` | Spatial unit by gene matrix and two spatial coordinates per row |
| `sc_ref.h5ad` | `X`, `var_names`, `obs["Level1"]` | Reference cell by gene matrix and one broad cell-type label per cell |

Rows in `st.h5ad` are platform-specific spatial units: spots for `sST`
(Visium-style spot data), segmented cells for `iST` (Xenium-style cell data),
and bins or pseudo-cells for `hST` (Visium HD-style data). The ST and reference
files must share at least one gene name in `var_names`.

For `sST` spot-based runs, REVISE uses `st_adata.uns["all_cells_in_spot"]` when
it is present. If it is missing, REVISE logs a warning and generates a default
virtual-cell mapping from spot transcript counts, assigning the median expressed
spot four virtual cells and clamping each spot to one through twelve virtual
cells. Benchmark runs with ground truth infer the mapping from nearest
ground-truth cell coordinates so evaluation remains matched to real cell ids.

Recommended but not required fields:

- `sc_ref_adata.obs["Level2"]`: finer labels used by some case notebooks.
- `st_adata.obs["transcript_counts"]` or `obs["total_counts"]`: used by the
  `sST` default virtual-cell fallback; if absent, REVISE computes row sums from
  `X`.
- `st_adata.uns["all_cells_in_spot"]`: optional for `sST`; provide it when you
  have nuclei segmentation, histology-derived cell counts, or curated
  spot-to-cell assignments.

### Optional Histology Preprocessing

When matched histology and a labeled segmentation mask are available, build the
spot-to-cell prior before running REVISE:

```bash
python scripts/build_histology_priors.py \
  --st-h5ad raw_data/sample/st.h5ad \
  --image raw_data/sample/histology.png \
  --mask raw_data/sample/segmentation_mask.tif \
  --out-h5ad raw_data/sample/st_with_histology_prior.h5ad \
  --spot-radius 55 \
  --report-json output/sample/histology_prior_report.json
```

The preprocessor directly reads the histology image and segmentation mask,
extracts segmented-cell centroids, areas, and optional image intensities, maps
cells to spot coordinates, and writes the standardized
`st_adata.uns["all_cells_in_spot"]` prior consumed by the reconstruction engine.
If `--spots` is omitted, spot coordinates are read from
`st_adata.obsm["spatial"]` or `obs[["x", "y"]]`; otherwise the CSV can use
Visium-style `pxl_col_in_fullres` and `pxl_row_in_fullres` columns. Spots not
covered by segmentation receive the existing deterministic virtual-cell
fallback, and this is recorded in `st_adata.uns["revise_histology_prior"]`.

Use the generated H5AD as the application `--st-file` when you want the optional
histology-derived prior path. When matched or high-quality histology is not
available, the same REVISE pipeline can still run from ST coordinates and
transcript counts using the fallback described above.

Quick input check:

```python
import scanpy as sc

st_adata = sc.read_h5ad("st.h5ad")
sc_ref_adata = sc.read_h5ad("sc_ref.h5ad")

assert st_adata.n_obs > 0 and st_adata.n_vars > 0
assert sc_ref_adata.n_obs > 0 and sc_ref_adata.n_vars > 0
assert "spatial" in st_adata.obsm and st_adata.obsm["spatial"].shape[1] >= 2
assert "Level1" in sc_ref_adata.obs
assert len(st_adata.var_names.intersection(sc_ref_adata.var_names)) > 0
```

SpatialData ST input is enabled through config overrides:

```bash
python application_sp_SVC_recon.py \
  --data-root raw_data/Real_application \
  --sample-name P1CRC \
  --st-file HD.h5ad \
  --sc-ref-file adata_sc_all_reanno.h5ad \
  --set io.input_format=spatialdata \
  --set io.spatialdata_path=/path/to/sample.zarr \
  --set io.spatialdata_table=table
```

Only SpatialData Zarr stores are supported in the current service layer. If
`io.input_format=auto`, `.zarr` ST paths are treated as SpatialData stores.
Use `io.spatialdata_table` when a store contains multiple tables, and
`io.spatialdata_spatial_element` when coordinates must be inferred from linked
spatial elements.

### Python API

```python
from revise.framework import REVISEPipeline

pipeline = REVISEPipeline()
svc = pipeline.run(
    profile="application_sc",
    runtime_overrides={"platform": "iST", "confounding": "segmentation"},
    io_overrides={
        "data_root": "raw_data/Real_application",
        "output_root": "output/sc_SVC_case",
        "sample_name": "P2CRC",
        "st_file": "Xenium.h5ad",
        "sc_ref_file": "adata_sc_all_reanno.h5ad",
        "patient_key": "Patient",
    },
    set_overrides=["sc.select_ct=T"],
)
```

SpatialData can also be selected through the Python API:

```python
svc = pipeline.run(
    profile="application_sp",
    io_overrides={
        "data_root": "raw_data/Real_application",
        "output_root": "output/sp_SVC_case",
        "sample_name": "P1CRC",
        "st_file": "HD.h5ad",
        "sc_ref_file": "adata_sc_all_reanno.h5ad",
    },
    set_overrides=[
        "io.input_format=spatialdata",
        "io.spatialdata_path=/path/to/sample.zarr",
        "io.spatialdata_table=table",
    ],
)
```

## Notebooks

| Area | Files | Purpose |
| --- | --- | --- |
| Benchmark | `reproduce/benchmark/seg_benchmark.ipynb`, `spot_benchmark.ipynb`, `batch_benchmark.ipynb`, `imputation_benchmark.ipynb` | Inspect Sim2Real-ST benchmark outputs and PCC/SSIM/MSE trends |
| Application reconstruction | `reproduce/case/*_recon.ipynb`, `reproduce/case/sp_SVC_case.ipynb` | Rebuild paper application cases from raw inputs |
| Application analysis | `reproduce/case/*_analysis.ipynb`, `application_sc_SVC_analysis_case.ipynb` | Analyze SVC outputs, cell states, pathways, spatial patterns, and downstream figures |

ReadTheDocs links the maintained benchmark and case notebooks through
`docs/benchmark/` and `docs/case/`.

## Repository Layout

- `revise/framework.py`: public `REVISEPipeline` entry point.
- `revise/revise.yaml`: routing profiles and default configuration.
- `revise/recon/`: unified pipeline context and lifecycle orchestration.
- `revise/backend/`: strategies, platform adapters, plugin registries, kernels,
  and lower-level operations.
- `revise/config/`: config loader and internal runner configuration contracts.
- `revise/analysis/`: benchmark metric and downstream analysis helpers.
- `reproduce/benchmark/`: benchmark launchers and analysis notebooks.
- `reproduce/case/`: real application reconstruction and analysis notebooks.
- `docs/`: ReadTheDocs / Sphinx source.

## License

REVISE is released under the MIT License.
