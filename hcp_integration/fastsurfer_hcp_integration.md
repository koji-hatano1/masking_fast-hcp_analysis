# FastSurfer Integration into the HCP Pipeline

The HCP FreeSurferPipeline stage calls FastSurfer in place of the standard
FreeSurfer reconstruction. The example below uses LogHybrid. Steps 4–7
outline the adaptations needed by PostFreeSurfer.

| Configuration | Input to `--edits` |
|---|---|
| FastSurfer | Omit `--edits` |
| LogStrip | Brain-extracted T1w image from `t2log-strip` |
| LogHybrid | Brain-extracted T1w image from `t2log-hybrid` |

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

The file retains T1w intensities. The mask consists of nonzero voxels.
For LogStrip, use the corresponding output of `t2log-strip`. Skip this
step for FastSurfer without external masking.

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
