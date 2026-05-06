# Post-HCP Processing Utilities

This directory contains post-HCP utility scripts used to prepare cortical maps
and DKT atlas-based label files for downstream analyses.

These scripts assume that the main HCP-style processing has already been
completed for each processing condition.

---

## Scripts

### `smooth_cifti_maps_all_conditions.sh`

Applies surface-based CIFTI smoothing to selected cortical maps across all
manuscript conditions.

The script smooths cortical thickness, bias-corrected myelin maps, and an
auxiliary corrected-thickness map using Connectome Workbench
`wb_command -cifti-smoothing` on the HCP 32k fs_LR surface.

The primary maps used in the manuscript analyses are cortical thickness and
bias-corrected myelin. The corrected-thickness map is included for completeness
and downstream compatibility.

---

### `generate_dkt_labels_for_freesurfer.sh`

Generates HCP-compatible DKT atlas-based label files for FreeSurfer-based HCP
outputs, including FS6 and FS7.

The script generates DKT annotations using `recon-all`, converts FreeSurfer
annotation files to native-space GIFTI label files, resamples them to the HCP
32k fs_LR mesh, and combines the left and right hemisphere labels into a CIFTI
dlabel file.

This step is required because the DKT atlas-based 32k fs_LR label and dlabel
files are not generated in the same form as in the FastSurfer-based workflows.

---

### `generate_dkt_labels_for_fastsurfer_based.sh`

Generates HCP-compatible DKT atlas-based label files for FastSurfer-based
workflows, including FastSurfer, LogStrip, and LogHybrid.

These workflows already provide DKT annotation outputs. The script converts
the annotation files to native-space GIFTI label files, resamples them to the
HCP 32k fs_LR mesh, and combines the left and right hemisphere labels into a
CIFTI dlabel file.

---

## Group-average maps for Figure 1

For Figure 1, group-average cortical thickness and myelin maps were generated
after subject-level HCP-style outputs had been prepared.

This step was performed using the group-average dataset generation utility
provided with the HCP Pipelines, such as `makeAverageDataset`, applied
separately to each processing condition.

The resulting group-average outputs were organized under condition-specific
`GroupAverage_*` directories. For example:

```text
/path/to/processed_data/
  t2log-hybrid/
    GroupAverage_t2log-hybrid/
      MNINonLinear/
        fsaverage_LR32k/
          GroupAverage_t2log-hybrid.thickness.32k_fs_LR.dscalar.nii
          GroupAverage_t2log-hybrid.MyelinMap_BC.32k_fs_LR.dscalar.nii
```

Equivalent group-average outputs were generated for FS6, FS7, FastSurfer,
LogStrip, and LogHybrid.

The resulting group-average maps were used as visualization source maps for
Figure 1. Final figure rendering, panel layout, colorbar generation, and
presentation-level visualization scripts are not included in this repository
because they involve manuscript-specific figure preparation.

---

## Expected directory structure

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

## Processing order

A typical post-HCP processing order is:

1. Generate or harmonize DKT atlas-based label files.
   - Use `generate_dkt_labels_for_freesurfer.sh` for FS6 and FS7.
   - Use `generate_dkt_labels_for_fastsurfer_based.sh` for FastSurfer, LogStrip,
     and LogHybrid.

2. Apply surface-based CIFTI smoothing.
   - Use `smooth_cifti_maps_all_conditions.sh`.

3. Generate group-average maps for Figure 1.
   - Use the HCP Pipelines group-average dataset generation utility, such as
     `makeAverageDataset`, separately for each processing condition.
   - The resulting `GroupAverage_*` outputs are used as visualization source
     maps for Figure 1.

---

## Notes

The scripts in this directory are provided to document the post-HCP processing
logic used in the manuscript. They are not intended to run out-of-the-box
without the corresponding HCP-style outputs, FreeSurfer/FastSurfer outputs,
and local installations of the HCP Pipelines, FreeSurfer, and Connectome
Workbench.

Final figure rendering, panel merging, colorbar generation, and
presentation-level visualization scripts are not included because they are
manuscript-specific visualization steps rather than core quantitative analysis
steps.
