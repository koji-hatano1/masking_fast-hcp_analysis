# hcp_loghybrid_analysis

This repository provides analysis and documentation scripts used for the
manuscript:

**“Enabling Stable Cortical Reconstruction in the HCP Pipeline at Standard
Resolution Using FastSurfer Integration with Hybrid T2w–T1w-based Masking”**

The repository documents the processing logic used to compare HCP-style
cortical reconstruction workflows under standard-resolution conditions,
including FS6, FS7, FastSurfer, LogStrip, and LogHybrid.

The primary proposed workflow is **LogHybrid**, a FastSurfer-based
HCP-compatible workflow using a brain-extracted T1w image generated after
hybrid T2w- and T1w-based processing with `t2log-hybrid`.

---

## Repository structure

```text
hcp_loghybrid_analysis/
├── README.md
├── dataset/
│   └── build_master_data.sh
├── figure1/
├── figure2/
├── figure3/
├── figure4_S2_S3/
├── hcp_integration/
│   ├── fastsurfer_hcp_integration.md
│   └── fs7_hcp_integration.md
├── post_hcp/
│   ├── README.md
│   ├── generate_dkt_labels_for_fastsurfer_based.sh
│   ├── generate_dkt_labels_for_freesurfer.sh
│   └── smooth_cifti_maps_all_conditions.sh
├── table1/
└── table2_S1/
```

---

## Overview of included scripts

### `dataset/`

Contains scripts used to assemble master analysis tables from HCP-style
outputs.

The main script is:

```bash
bash dataset/build_master_data.sh
```

This script collects subject-level outputs across processing conditions and
prepares the master dataset used for quantitative comparisons.

Input data files are not included in this repository.

---

### `hcp_integration/`

Contains implementation notes describing how alternative reconstruction
engines were integrated into the HCP framework.

Included documents:

- `fastsurfer_hcp_integration.md`
- `fs7_hcp_integration.md`

These documents describe the integration strategy and processing outline.
They are not intended to serve as fully portable drop-in replacement scripts.

---

### `post_hcp/`

Contains post-HCP utility scripts used to prepare cortical maps and DKT
atlas-based label files.

Included scripts:

- `generate_dkt_labels_for_fastsurfer_based.sh`
- `generate_dkt_labels_for_freesurfer.sh`
- `smooth_cifti_maps_all_conditions.sh`

These scripts prepare DKT atlas-based label files and smoothed CIFTI maps
after HCP-style processing has completed.

For Figure 1, group-average cortical thickness and myelin maps were generated
using the HCP Pipelines group-average dataset generation utility, such as
`makeAverageDataset`, applied separately to each processing condition. The
resulting `GroupAverage_*` outputs were used as visualization source maps.

See `post_hcp/README.md` for details.

---

### `table1/`

Contains scripts related to global summary metrics, geometric comparisons,
Dice overlap, and processing-time summaries used for Table 1.

---

### `table2_S1/`

Contains scripts used to generate DKT atlas-based ROI metrics and ROI-wise
summary tables used for Table 2 and Supplementary Table S1.

The expected input table includes columns such as:

```text
Subj,Condition,Hemi,ROI_Name,Thickness,Myelin_BC
```

Actual subject-derived CSV files are not included.

---

### `figure1/`

Contains notes related to Figure 1 source maps.

The group-average source maps used for Figure 1 were generated from HCP-style
`GroupAverage_*` outputs. Final Figure 1 rendering, panel layout, colorbar
generation, and presentation-level visualization scripts are not included
because they involve manuscript-specific visualization settings.

---

### `figure2/`

Contains the script used to generate Figure 2, showing vertex-wise agreement
and Bland–Altman bias analyses of cortical thickness between LogHybrid and
reference pipelines.

---

### `figure3/`

Contains the script used to generate Figure 3, showing global and regional
thickness–myelin associations across processing pipelines.

The expected input is an ROI-level CSV file containing subject, condition,
hemisphere, ROI name, cortical thickness, and bias-corrected myelin values.

---

### `figure4_S2_S3/`

Contains scripts used to generate quantitative source maps for Figure 4 and
related supplementary analyses, including Supplementary Figures S2 and S3.

The included build script generates source statistical maps such as mean
differences, Cohen’s dz, mean interaction maps, and signed log-p maps.

Final figure rendering, panel merging, colorbar generation, and
presentation-level visualization scripts are not included.

---

## Processing overview

A typical processing sequence is:

1. Run HCP-style preprocessing and reconstruction for each processing
   condition.
2. Apply post-HCP DKT label preparation and CIFTI smoothing using scripts in
   `post_hcp/`.
3. Generate group-average maps using the HCP Pipelines group-average dataset
   utility, such as `makeAverageDataset`, for Figure 1 visualization source
   maps.
4. Assemble quantitative master datasets using scripts in `dataset/`.
5. Generate table summaries and figure-specific quantitative outputs.
6. Generate source statistical maps for Figure 4 and supplementary analyses.

---

## Processing conditions

The manuscript compares the following processing conditions:

| Condition | Description |
|---|---|
| FS6 | Original HCP pipeline using FreeSurfer v6 |
| FS7 | HCP-compatible workflow using FreeSurfer v7.4.1 |
| FastSurfer | FastSurfer-based HCP-compatible workflow |
| LogStrip | FastSurfer-based workflow using `t2log-strip` processing |
| LogHybrid | FastSurfer-based workflow using `t2log-hybrid` processing |

---

## What is included

This repository includes scripts and documentation needed to understand the
analysis workflow and reproduce the processing logic, assuming the required
MRI-derived inputs are available locally.

Included materials are:

- Dataset assembly scripts
- Post-HCP processing utilities
- Table-generation scripts
- Figure 2 and Figure 3 plotting scripts
- Figure 4 source-map generation scripts
- Integration documentation for FastSurfer and FreeSurfer v7.4.1 workflows

---

## What is not included

The following files are not included:

- Raw MRI data
- Subject-derived CSV files
- CIFTI, GIFTI, NIfTI, or MGZ outputs
- Final manuscript figure PNGs
- PowerPoint or presentation files
- Figure 1 rendering scripts
- Figure 4 and Supplementary Figures S2 and S3 rendering and merge scripts
- Colorbar-generation scripts
- Manuscript-specific visualization layout scripts

These omitted files either depend on institutional data access, local
HCP/FastSurfer outputs, or manuscript-specific visualization settings.

---

## Required software

The workflow was developed on Ubuntu 22.04.5 LTS using HCP Pipelines 5.0.0,
FreeSurfer 6.0.1 and 7.4.1, FastSurfer 2.4.2, FSL 6.0.7, Connectome
Workbench 2.1.0, MSM_HOCR_v3, and Python 3.10.

Python scripts use NumPy, Pandas, SciPy, NiBabel, Matplotlib, and Seaborn.

Some scripts assume that HCP-style directory structures and fsLR32k outputs
have already been generated.

---

## Expected input directory structure

Example public directory layout:

```text
/path/to/processed_data/
  FS6/
    sub-001/
      T1w/
      MNINonLinear/
        fsaverage_LR32k/
    GroupAverage_FS6/
      MNINonLinear/
        fsaverage_LR32k/
  FS7/
    sub-001/
      T1w/
      MNINonLinear/
        fsaverage_LR32k/
    GroupAverage_FS7/
      MNINonLinear/
        fsaverage_LR32k/
  FastSurfer/
    sub-001/
      T1w/
      MNINonLinear/
        fsaverage_LR32k/
    GroupAverage_FastSurfer/
      MNINonLinear/
        fsaverage_LR32k/
  t2log-strip/
    sub-001/
      T1w/
      MNINonLinear/
        fsaverage_LR32k/
    GroupAverage_t2log-strip/
      MNINonLinear/
        fsaverage_LR32k/
  t2log-hybrid/
    sub-001/
      T1w/
      MNINonLinear/
        fsaverage_LR32k/
    GroupAverage_t2log-hybrid/
      MNINonLinear/
        fsaverage_LR32k/
```

---

## Notes on reproducibility

The scripts are provided to document the processing logic and analysis workflow
used in the manuscript. They are not intended to run out-of-the-box without the
corresponding MRI-derived input files and local HCP/FastSurfer directory
structure.

Environment-specific paths have been replaced with generic paths such as:

```text
/path/to/processed_data
```

Subject identifiers have been replaced with generic labels such as:

```text
sub-001
sub-002
```

---

## Data availability

Input MRI-derived data and subject-level measurement files are not included in
this repository.

The repository provides the analysis workflow and processing logic. Additional
implementation details are available from the corresponding author upon
reasonable request.

---

## Contact

Koji Hatano  
Email: koji.hatano1@gmail.com
