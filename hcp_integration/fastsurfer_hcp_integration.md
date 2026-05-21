# FastSurfer Integration into the HCP Pipeline

This document summarizes the integration strategy used to replace the standard
`recon-all` execution in the HCP FreeSurferPipeline stage with FastSurfer-based
cortical reconstruction.

The LogHybrid configuration uses a brain-extracted T1w image generated after
hybrid T2w- and T1w-based processing with `t2log-hybrid`. This image is placed
in the FastSurfer subject directory as `mask.manedit.mgz` and applied using the
FastSurfer `--edits` option.

The same integration framework can be used for related configurations:

- FastSurfer-only: omit the external edit input step.
- LogStrip: replace the `t2log-hybrid` step with `t2log-strip`, and supply the
  corresponding brain-extracted T1w image in the same manner.

The examples below show the core integration steps used for the LogHybrid
configuration. Downstream adaptation steps required to make FastSurfer outputs
compatible with the HCP pipeline are summarized as an implementation outline,
rather than distributed as a fully portable drop-in replacement script.

---

## Step 1. Disable the original `recon-all` call

In the HCP FreeSurferPipeline stage, the original FreeSurfer `recon-all`
execution is disabled and replaced by the FastSurfer call shown below.

```bash
# Disable the original recon-all call in the HCP FreeSurferPipeline stage.
# "${recon_all_cmd[@]}"
```

---

## Step 2. Place the brain-extracted T1w image as `mask.manedit.mgz`

After `t2log-hybrid` processing, the resulting brain-extracted T1w image is
converted into FreeSurfer format and placed in the subject `mri` directory as
`mask.manedit.mgz`.

```bash
# Place the LogHybrid-derived brain-extracted T1w image
# as the FastSurfer manual edit input.
mridir="${SessionDIR}/${SessionID}/mri"
mkdir -p "${mridir}"

mri_convert \
    "${SessionDIR}/T1w_acpc_dc_restore_brain.nii.gz" \
    "${mridir}/mask.manedit.mgz"
```

For the FastSurfer-only configuration, this step is omitted.

For the LogStrip configuration, the corresponding brain-extracted T1w image
generated after `t2log-strip` processing is supplied in the same manner.

**Note on Input Format and Compatibility:** In this implementation, `mask.manedit.mgz` contains the intensity-preserved (brain-extracted) T1w image rather than a binary mask. While FastSurfer typically expects a binary format for mask inputs, the underlying FreeSurfer tool (`mri_mask`) treats all non-zero voxels as the mask region; based on this specification, **our direct comparison confirmed that using this intensity-preserved format yields identical outputs to using a binary mask.** Furthermore, maintaining the intensity-preserved format aligns with FreeSurfer’s standard `brainmask.mgz` structure, which ensures data consistency and simplifies future integration with the downstream HCP pipeline.

---

## Step 3. Run FastSurfer with the external edit input

FastSurfer is then executed using the HCP-aligned T1w image. The `--edits`
option ensures that the externally supplied `mask.manedit.mgz` is used during
reconstruction.

```bash
# Configure the Python environment used by FastSurfer.
export PATH="$HOME/.local/bin:$PATH"
export PYTHONPATH="$HOME/.local/lib/python3.10/site-packages"

# Run FastSurfer with the externally supplied edit input.
"$HOME/FastSurfer/run_fastsurfer.sh" \
    --t1 "$T1wImage" \
    --sid "$SessionID" \
    --sd "$SessionDIR" \
    --fs_license "$HOME/freesurfer/license.txt" \
    --edits \
    --no_cereb \
    --no_hypothal \
    --vox_size 1 \
    --device cpu \
    --parallel \
    --threads 4
```

The options `--no_cereb` and `--no_hypothal` were used to restrict the run to
the outputs required for the cortical reconstruction workflow used in this
study. The processing was performed on CPU with parallel execution enabled.

---

## Step 4. Adapt FastSurfer outputs to HCP-compatible filenames

After FastSurfer completes, selected outputs are adapted to the naming
conventions expected by the downstream HCP pipeline.

This step includes:

1. Mapping FastSurfer segmentation outputs to HCP-compatible FreeSurfer names.
2. Creating or replacing `aparc+aseg.mgz` from the FastSurfer DKT-based
   segmentation output.
3. Ensuring that `brainmask.mgz`, `T1.mgz`, and `rawavg.mgz` are available
   under the expected FreeSurfer subject directory.
4. Generating missing auxiliary segmentation files when required.

These operations are project- and environment-specific and are therefore
documented here as processing requirements rather than provided as a portable
script.

---

## Step 5. Restore T2w references and identity transforms

Because the HCP pipeline expects T2w-related files and transform information
within the FreeSurfer subject directory, the T2w image already aligned to T1w
space is restored into the expected locations.

This step includes:

1. Converting the T2w image into FreeSurfer format as `T2.mgz`.
2. Placing T2w references in the `mri/orig` and `mri` directories.
3. Creating identity transform files for T2w-to-T1w alignment.
4. Providing transform files expected by downstream HCP processing.

In this implementation, the T2w image is treated as already aligned to the T1w
space at this stage, and identity transforms are used to maintain consistency
with the downstream HCP workflow.

---

## Step 6. Generate auxiliary HCP-compatible files

Additional files required by the HCP PostFreeSurfer stage are generated or
linked as needed.

This includes:

1. Creating transform placeholder files expected by the HCP scripts.
2. Creating symbolic links for brain mask files when required.
3. Ensuring that FreeSurfer-compatible registration utilities are available.
4. Computing C-RAS offsets from the reconstructed FreeSurfer volume.
5. Writing a corresponding C-RAS matrix for downstream surface alignment.

These steps ensure that the FastSurfer-derived reconstruction can be passed to
the HCP PostFreeSurfer stage without changing the downstream HCP directory
structure.

---

## Step 7. Generate deformed white and pial surfaces

The HCP pipeline expects deformed surface files in rawavg/T1w-compatible space.
Therefore, the FastSurfer-derived white and pial surfaces are transformed into
the corresponding space using FreeSurfer surface utilities.

This step includes:

1. Generating a registration between the conformed FreeSurfer volume and the
   rawavg/T1w-compatible space.
2. Creating left and right `white.deformed` surfaces.
3. Creating left and right `pial.deformed` surfaces.
4. Verifying successful completion of each surface transformation step.

These deformed surfaces are required for subsequent HCP-style processing,
including boundary-based registration and downstream surface-based analyses.

---

## Notes on implementation scope

The public repository provides the integration logic and processing outline
needed to understand how FastSurfer was incorporated into the HCP framework.
The full compatibility script contains environment-specific path handling,
project-specific rescue operations, and local workflow assumptions.

For this reason, the complete adaptation script is not distributed as a
portable drop-in replacement. Additional implementation details are available
from the corresponding author upon reasonable request.

---

## Summary of configurations

| Configuration | External edit input | Reconstruction engine | HCP adaptation |
|---|---|---|---|
| FastSurfer | None | FastSurfer | Yes |
| LogStrip | Brain-extracted T1w image generated after `t2log-strip` processing | FastSurfer with `--edits` | Yes |
| LogHybrid | Brain-extracted T1w image generated after `t2log-hybrid` processing | FastSurfer with `--edits` | Yes |

The LogHybrid configuration was used as the primary proposed workflow in this
study. FastSurfer and LogStrip were used as comparison configurations to
separate the effects of the reconstruction engine and masking strategy.
