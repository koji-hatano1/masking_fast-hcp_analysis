# Masking Strategies for FastSurfer Integration into the HCP Pipeline at Standard Resolution

This repository contains the processing, analysis, and figure-generation scripts for the study.

## Processing conditions
All four configurations use the HCP pipeline at 1 mm isotropic resolution. In three configurations, FastSurfer replaces the FreeSurfer 6 reconstruction step.

| Configuration | Brain masking and reconstruction | Cohort |
|---|---|---|
| FS6 | Standard HCP pipeline with FreeSurfer 6, configured for 1 mm isotropic MRI | 1 |
| FastSurfer | FastSurfer integrated into the HCP pipeline without an external mask | 1 and 2 |
| [LogStrip](https://github.com/koji-hatano1/t2log-strip) | FastSurfer with a refined T2w mask applied across the whole brain | 1 and 2 |
| [LogHybrid](https://github.com/koji-hatano1/t2log-hybrid) | FastSurfer with the T1w mask alone in the region anterior and inferior to the anterior commissure, and the intersection of the T1w and refined T2w masks elsewhere | 1 and 2 |

## Repository structure

| Directory | Purpose |
|---|---|
| [pre_hcp/](pre_hcp/) | Select Cohort 2 from HCP Young Adult S1200 and resample T1w and T2w images to 1 mm isotropic resolution. |
| [hcp_integration/](hcp_integration/fastsurfer_hcp_integration.md) | Outline how FastSurfer was integrated into the HCP pipeline. |
| [post_hcp/](post_hcp/) | Prepare DKT labels, smoothed CIFTI maps, and group averages. |
| [dataset/](dataset/) | Assemble subject-level measurements for both cohorts. |
| [table1/](table1/) | Summarize global cortical measures, surface distances, Dice overlap, and processing times for Cohort 1. |
| [cohort2/](cohort2/) | Calculate global measures for Cohort 2. |
| [table2/](table2/) | Calculate within-region vertex-wise correlations of cortical thickness. |
| [table3_S1/](table3_S1/) | Calculate across-subject correlations of regional mean cortical thickness. |
| [figure1/](figure1/), [figureS1/](figureS1/) | Show processing configurations and group-level mask differences. |
| [figure2/](figure2/), [figureS2/](figureS2/) | Overlay individual pial surfaces on T1w images. |
| [figure3/](figure3/) | Display group averages of unsmoothed, bias-corrected T1w/T2w maps. |
| [figure4/](figure4/) | Map the percentage of participants with high T1w/T2w outliers at each vertex. |
| [figure5/](figure5/) | Plot cortical thickness correlations, differences, and Bland–Altman agreement. |

## Requirements

The study used Ubuntu 22.04, HCP Pipelines 5.0.0, FreeSurfer 6.0.1 and 7.4.1, FastSurfer 2.4.2, FSL 6.0.7.17, Connectome Workbench 2.1.0, and Python 3.10. The Cohort 2 script uses MRtrix3 (`mrgrid`) to resample structural MRI scans.

Required Python packages are NumPy, pandas, SciPy, NiBabel, Matplotlib, Pillow, and Surfplot. Excel export requires openpyxl or XlsxWriter.

## Participant lists

List one numeric ID per line in `C1.txt` (10 participants) and `C2.txt` (20 participants). Preserve leading zeros and list order for the case selections in Figures 2 and S2.

Set `MASKING_ID_DIR` to the directory containing both files.

```bash
export MASKING_ID_DIR=/path/to/lists
```

## Processing overview

Run each script from its corresponding directory.

1. Configure local paths and run the HCP-style workflow for each condition.
2. Prepare DKT labels, cortical maps, and group averages using the [post-HCP scripts](post_hcp/).
3. Run `build_master_data_cohort1.sh` and `build_master_data_cohort2.sh` in `dataset/`. Table 1 also requires `dataset/runtime_summary.csv` with one row per condition and the columns `Condition`, `FS_sec` (FS-stage time in seconds), and `Total_sec` (total processing time in seconds).
4. Generate the tables and figures.

## Analysis details

Table 2 and the regional analysis for Figure 4 use the same fsaverage-derived [Desikan–Killiany–Tourville (DKT) atlas](https://doi.org/10.3389/fnins.2012.00171) across participants and conditions. The atlas was previously mapped to fsLR32k space using ciftify.

**Table 2 and Figure 5.** Use thickness maps smoothed at 4 mm FWHM in fsLR32k space. Match vertices by hemisphere and vertex ID and retain finite, positive values in both maps.

**Table 2.** For each participant, calculate the Pearson correlation between LogHybrid and LogStrip thickness values across matched vertices in each of 62 DKT regions (31 per hemisphere). Average the Fisher z-transformed correlations across participants within each cohort and convert the mean back to r.

**Table 3 and Supplementary Table S1.** Use participant- and configuration-specific DKT labels to extract regional means from unsmoothed thickness maps. For each region, correlate these means across participants.

**Figure 4.** For each participant and configuration, calculate `median + 5 × 1.4826 × MAD` from finite, positive cortical values in the unsmoothed `MyelinMap_BC`. This corresponds to a robust z-score cutoff of 5. At each vertex, report the percentage of the full cohort above the threshold.

## Data availability

MRI data, participant lists, and individual measurements are not included. If you need the participant lists, contact the corresponding author. Requests are subject to institutional approval and applicable data use terms.

The common atlas file `fsaverage.aparc.DKT40JT.32k_fs_LR.dlabel.nii` is not bundled with the scripts. For information on obtaining this file, contact the corresponding author.

## Contact

Koji Hatano  
koji.hatano1@gmail.com
