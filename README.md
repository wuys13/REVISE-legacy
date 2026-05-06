<p align="center">
  <img src="./logo/REVISE.png" alt="REVISE logo" height="240" style="margin: 0 100px;" />
  <img src="./logo/Sim2Real-ST.png" alt="Sim2Real-ST logo" height="240" style="margin: 0 100px;" />
  <img src="./logo/SVC.png" alt="SVC logo" height="240" style="margin: 0 100px;" />
</p>

<p align="center">
<strong>A powerful trio</strong>:  <strong><em>REVISE</em></strong> | <strong><em>Sim2Real-ST</em></strong> | <strong><em>SVC</em></strong> <br>
<strong><em>REVISE</em></strong> reconstructs Spatially-inferred Virtual Cell (<strong><em>SVC</em></strong> ) via vision-integrated optimal transport. Simulation-to-Real Spatial Transcriptomics (<strong><em>Sim2Real-ST</em></strong>) benchmark provides a comprehensive, unified benchmark spanning six confounding factors across three types of ST platforms.
</p>

---

# REVISE

REVISE (REconstruction via Vision-integrated Spatial Estimation) is a unified framework for reconstructing **Spatially-inferred Virtual Cells (SVCs)** by integrating spatial transcriptomics (ST) data, histological imaging, and matched single-cell RNA-seq references.

Visit our [documentation](https://revise-svc.readthedocs.io/en/latest/) for installation, tutorials, examples and more. Download Sim2Real-ST benchmark and Real application data in  [Zenodo](https://zenodo.org/records/17705737). Put them into [raw_data](./raw_data) dir if you want to reproduce our results.

You can also check out our [podcast](https://www.ximalaya.com/sound/938384285) and watch our intro [videos](https://www.youtube.com/watch?v=U7u3jlu-qjY) for a quick overview.

## Motivation

Current ST technologies are limited by six key **confounding factors (CFs)** that hinder the reconstruction of biologically coherent single-cell units:

![ST limitations](png/ST_limitations.png)

<p align="center">Current ST limitations</p>

- **Spatially heterogeneous CFs**: image segmentation artifacts, bin-to-cell assignment errors
- **Spatially homogeneous CFs**: spot size, batch effects, gene panel limitations, gene dropout

REVISE addresses these limitations through a **topology-aware hierarchical optimal transport (OT)** framework, generating two complementary types of virtual cells:

- **sp-SVC**: leverages spatial priors to correct spatially heterogeneous CFs and preserve local tissue architecture
- **sc-SVC**: integrates scRNA-seq references to restore transcriptome-wide coverage and correct dropout

![REVISE Overview](png/REVISE_overview.png)

<p align="center">Overview of the REVISE framework</p>

## Highlights

- **Unified Framework**: Handles six CFs across three ST platforms (sST, iST, hST)
- **Dual SVC Modes**: sp-SVC for spatial refinement, sc-SVC for molecular completeness
- **Benchmark Module**: Reproducible evaluation pipelines for simulated or public datasets
- **Application Module**: Annotation, reconstruction, and downstream analyses for real ST data

## SVC Applications

### sp-SVC Applications

- Recovers spatially resolved gene and pathway signals from Visium HD data
- Identifies localized transcriptional programs (e.g., EMT at tumor leading edge)
- Enhances spatial autocorrelation and clustering coherence

### sc-SVC Applications

- Reconstructs whole-transcriptome profiles for Xenium data
- Defines fine-grained immune subtypes (T cells, TAMs, CAFs)
- Reveals spatially organized cell-cell communication and clinical associations

![SVC Applications](png/SVC_applications.png)

<p align="center">Biological insights enabled by SVC reconstruction</p>

## Quick Start

Install the Python package via pip:

```bash
pip install revise-svc
```

REVISE now uses a unified configuration-driven entry point. For Python usage,
import `REVISEPipeline`; for reproducible runs, use the root wrapper scripts.

```python
from revise.framework import REVISEPipeline

pipeline = REVISEPipeline(config_path="revise/revise.yaml")
```

The two supported run modes are:

- **Application**: reconstruct SVC outputs for real ST data with
  `application_sp_SVC_recon.py` or `application_sc_SVC_recon.py`.
- **Benchmark**: run Sim2Real-ST benchmark cases with `benchmark_main.py`,
  which reports PCC, SSIM, and MSE in `metrics_normalized.csv`.

## Example

### Run benchmark settings

Please make sure that you have downloaded Sim2Real-ST benchmark datasets from
[Zenodo](https://zenodo.org/records/17705737).

```bash
python benchmark_main.py \
  --cf segmentation \
  --raw_data_path raw_data/Sim2Real-ST \
  --sample_name P2CRC/cut_part1 \
  --task segmentation \
  --save_path output/benchmark
```

The `--cf` argument supports `segmentation`, `bin2cell`, `batch_effect`,
`spot_size`, `gene_panel`, and `gene_dropout`.

Equivalent Python usage:

```python
from revise.framework import REVISEPipeline

pipeline = REVISEPipeline(config_path="revise/revise.yaml")
svc = pipeline.run(
    profile="benchmark_seg",
    runtime_overrides={"platform": "sim2real", "confounding": "segmentation"},
    io_overrides={
        "data_root": "raw_data/Sim2Real-ST/segmentation",
        "output_root": "output/benchmark",
        "sample_name": "P2CRC/cut_part1",
        "st_file": "xenium_spot.h5ad",
        "gt_svc_file": "selected_xenium.h5ad",
        "sc_ref_file": "real_sc_ref.h5ad",
        "seg_method": "seg_1",
    },
)
```

### Run application settings

For hST application data such as Visium HD:

```bash
python application_sp_SVC_recon.py \
  --raw_data_path raw_data/Real_application \
  --sample_name P1CRC \
  --st_file HD.h5ad \
  --sc_ref_file adata_sc_all_reanno.h5ad \
  --save_path output/sp_SVC_case
```

For iST application data such as Xenium:

```bash
python application_sc_SVC_recon.py \
  --sample_name P2CRC \
  --data_type Xenium \
  --raw_data_path raw_data/Real_application \
  --sc_ref_file adata_sc_all_reanno.h5ad \
  --select_ct T \
  --save_path output/sc_SVC_case
```

Equivalent Python usage:

```python
from revise.framework import REVISEPipeline

pipeline = REVISEPipeline(config_path="revise/revise.yaml")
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

## Reproducibility
If you want to reproduce our results based on the Sim2Real-ST benchmark setting, you can run single [bash](./reproduce/benchmark/benchmark_bin2cell.sh) script as following:

```bash
# for bin2cell
bash ./reproduce/benchmark/benchmark_bin2cell.sh

# for batch effect 
bash ./reproduce/benchmark/benchmark_batch_effect.sh

...
```

Or you can use our merged [benchmark_main.sh](./benchmark_main.sh) script as following:

```bash
bash benchmark_main.sh
```

## Repository Layout

- `revise/framework.py`: public `REVISEPipeline` entry point.
- `revise/revise.yaml`: unified routing and default configuration.
- `revise/recon/`: pipeline context and lifecycle orchestration.
- `revise/backend/`: strategy adapters, registries, kernels, and low-level ops.
- `revise/config/`: config loader and internal runner configuration contracts.
- `revise/analysis/`: reusable benchmark and application analysis helpers.

`REVISEPipeline.run()` resolves a profile plus runtime and IO overrides, then
routes to the correct backend strategy. The package keeps legacy-style runner
classes under `revise/backend/runners/` for compatibility with notebooks and
parity checks, but new code should prefer `REVISEPipeline` or the root wrapper
scripts.

![REVISE Workflow](png/revise-svc.png)

## License

REVISE is released under the MIT License.
