# FreeSurfer 7 Integration into the HCP Pipeline

This document summarizes the integration strategy used to replace the standard
FreeSurfer v6 execution in the HCP FreeSurferPipeline stage with FreeSurfer
v7.4.1-based cortical reconstruction.

The FS7 configuration uses the HCP-aligned T1w and T2w images as inputs to
`recon-all`, with T2w-based pial refinement enabled using the `-T2pial`
option. Unlike the LogHybrid and LogStrip configurations, no external edit
input is injected as `mask.manedit.mgz`.

After FreeSurfer v7.4.1 reconstruction, selected outputs are adapted to the
file naming, T2w reference, transform, and surface conventions expected by the
downstream HCP pipeline.

---

## Step 1. Disable the original HCP FreeSurfer v6 `recon-all` call

In the HCP FreeSurferPipeline stage, the original FreeSurfer v6 `recon-all`
execution is disabled and replaced by the FreeSurfer v7.4.1 call shown below.

```bash
# Disable the original recon-all call in the HCP FreeSurferPipeline stage.
# "${recon_all_cmd[@]}"
```

## Step 2. Set the FreeSurfer subject directory

The HCP `T1w` directory is used as the FreeSurfer `SUBJECTS_DIR`, so that the
FreeSurfer output is written into the subject directory expected by downstream
HCP processing.

```bash
# Set the FreeSurfer subject directory to the HCP T1w directory.
export SUBJECTS_DIR="$SessionDIR"
```

---

## Step 3. Run FreeSurfer v7.4.1 with T2w pial refinement

FreeSurfer v7.4.1 is executed using the HCP-aligned T1w image and the
corresponding T2w image. T2w-based pial refinement is enabled using `-T2pial`.

```bash
# Run FreeSurfer v7.4.1 within the HCP FreeSurferPipeline stage.
recon-all \
    -i "$T1wImage" \
    -T2 "$T2wImage" \
    -s "$SessionID" \
    -all \
    -T2pial \
    -parallel \
    -threads 4
```

This configuration corresponds to the FS7 comparison pipeline used in the
study.

---

## Step 4. Adapt FreeSurfer v7 outputs to HCP-compatible filenames

After FreeSurfer v7.4.1 completes, selected outputs are adapted to the naming
conventions expected by the downstream HCP pipeline.

This step includes:

1. Identifying the available DKT-based segmentation output.
2. Creating or replacing `aparc+aseg.mgz` from the available segmentation file.
3. Ensuring that `brainmask.mgz`, `T1.mgz`, and `rawavg.mgz` are present in the
   expected FreeSurfer subject directory.
4. Generating missing auxiliary segmentation files when required.

These operations account for minor differences in output naming between
FreeSurfer v7.4.1 outputs and the HCP downstream expectations.

---

## Step 5. Restore T2w references and identity transforms

Because the HCP pipeline expects T2w-related files and transform information
within the FreeSurfer subject directory, the T2w image already aligned to T1w
space is restored into the expected locations.

This step includes:

1. Ensuring that `T2.mgz` is available in the FreeSurfer `mri` directory.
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

These steps allow the FreeSurfer v7.4.1 reconstruction to be passed to the HCP
PostFreeSurfer stage without changing the downstream HCP directory structure.

---

## Step 7. Generate deformed white and pial surfaces

The HCP pipeline expects deformed surface files in rawavg/T1w-compatible space.
Therefore, the FreeSurfer-derived white and pial surfaces are transformed into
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
needed to understand how FreeSurfer v7.4.1 was incorporated into the HCP
framework.

The full compatibility script contains environment-specific path handling,
project-specific rescue operations, and local workflow assumptions. For this
reason, the complete adaptation script is documented as an implementation
outline rather than distributed as a fully portable drop-in replacement.

Additional implementation details are available from the corresponding author
upon reasonable request.

---

## Summary of configurations

| Configuration | External edit input | Reconstruction engine | T2w pial refinement | HCP adaptation |
|---|---|---|---|---|
| FS6 | None | FreeSurfer v6.0.1 | Yes | Native HCP baseline |
| FS7 | None | FreeSurfer v7.4.1 | Yes, using `-T2pial` | Yes |
| FastSurfer | None | FastSurfer | Not via `recon-all -T2pial` | Yes |
| LogStrip | Brain-extracted T1w image generated after `t2log-strip` processing | FastSurfer with `--edits` | Not via `recon-all -T2pial` | Yes |
| LogHybrid | Brain-extracted T1w image generated after `t2log-hybrid` processing | FastSurfer with `--edits` | Not via `recon-all -T2pial` | Yes |

The FS7 configuration was used as a FreeSurfer v7.4.1 comparison pipeline
within the HCP framework. It differs from the FastSurfer-based configurations
in that reconstruction is performed by `recon-all`, whereas FastSurfer,
LogStrip, and LogHybrid use FastSurfer-based reconstruction followed by HCP
adaptation.
