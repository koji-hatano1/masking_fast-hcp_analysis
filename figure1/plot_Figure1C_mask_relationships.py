#!/usr/bin/env python3
# Plot group mask differences for Figure 1C.
# Check overlap in the MNI volume and the displayed sagittal slice.

from pathlib import Path

import numpy as np
import nibabel as nib

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

# ==========================================================================================
# USER SETTINGS
# ==========================================================================================

SLICE_X_MM = 5.0

# 0.30 = at least 3 of 10 participants in Cohort 1
DISPLAY_THRESHOLD = 0.30


# ==========================================================================================
# MNI DISPLAY FIELD OF VIEW
#
# Figure 1C-specific sagittal display limits.
# ==========================================================================================

Y_MIN = -107
Y_MAX = 78

Z_MIN = -71
Z_MAX = 105


# ==========================================================================================
# CATEGORY COLORS
# ==========================================================================================

# Direction A
COLOR_A = np.array(
    [
        1.0,
        0.0,
        0.0,
        1.0,
    ],
    dtype=np.float32,
)


# Direction B
COLOR_B = np.array(
    [
        0.0,
        0.0,
        1.0,
        1.0,
    ],
    dtype=np.float32,
)


# Spatial overlap
COLOR_OVERLAP = np.array(
    [
        0.5,
        0.0,
        0.5,
        1.0,
    ],
    dtype=np.float32,
)


# ==========================================================================================
# PATHS
# ==========================================================================================

BASE = Path.cwd()

OUT_DIR = BASE / "Figure1C"


BG_FILE = Path("/home/monster/HCPpipelines/global/templates/" "MNI152_T1_1mm.nii.gz")


GROUP_FILES = {
    "C1_T1": (OUT_DIR / "C1_T1w_only_proportion.nii.gz"),
    "C1_T2": (OUT_DIR / "C1_T2w_only_proportion.nii.gz"),
    "C2_REMOVED": (OUT_DIR / "C2_T2w_removed_by_threshold_proportion.nii.gz"),
    "C3_HYBRID": (OUT_DIR / "C3_Hybrid_only_proportion.nii.gz"),
    "C3_STRIP": (OUT_DIR / "C3_Strip_only_proportion.nii.gz"),
}


QC_FILE = OUT_DIR / "Figure1C_mask_relationships_QC.txt"


# ==========================================================================================
# DISPLAY SETTINGS
#
# Figure dimensions and layout consistent with Figure 1B.
# ==========================================================================================

DPI = 600

MM_PER_INCH = 25.4
FIG_WIDTH = 190.0 / MM_PER_INCH
FIG_HEIGHT = 66.3 / MM_PER_INCH
FONT = "TeX Gyre Heros"

LEFT_MARGIN = 0.025
RIGHT_MARGIN = 0.975
BOTTOM_MARGIN = 0.02
TOP_MARGIN = 0.88
WSPACE = 0.045

PANEL_FONTSIZE = 10
TITLE_FONTSIZE = 9
TITLE_FONTWEIGHT = "bold"
TITLE_PAD = 6


PANEL_TITLES = {
    "C1": "T1w vs T2w masks",
    "C2": "T2w refinement",
    "C3": "t2log-strip vs t2log-hybrid",
}


# ==========================================================================================
# BASIC NIFTI FUNCTIONS
# ==========================================================================================


def load_nifti(path):
    """Load a NIfTI image."""

    if not path.exists():

        raise FileNotFoundError(f"Missing NIfTI file:\n{path}")

    img = nib.load(str(path))

    data = img.get_fdata()

    return img, data


# ==========================================================================================
# COORDINATE FUNCTIONS
# ==========================================================================================


def find_sagittal_index(
    img,
    x_mm,
):
    """
    Find the voxel index whose MNI/world x coordinate is
    closest to the requested sagittal coordinate.

    This follows the Figure 1B display logic.
    """

    nx = img.shape[0]

    x_coordinates = np.empty(
        nx,
        dtype=float,
    )

    for i in range(nx):

        xyz = img.affine @ np.array(
            [
                i,
                0,
                0,
                1,
            ],
            dtype=float,
        )

        x_coordinates[i] = xyz[0]

    index = int(np.argmin(np.abs(x_coordinates - x_mm)))

    actual_x = float(x_coordinates[index])

    return index, actual_x


def sagittal_extent(img):
    """
    Determine the full MNI y-z extent for sagittal display.

    Same logic as Figure 1B.
    """

    shape = img.shape[:3]

    corners = np.array(
        [
            [
                0,
                0,
                0,
                1,
            ],
            [
                0,
                shape[1] - 1,
                0,
                1,
            ],
            [
                0,
                0,
                shape[2] - 1,
                1,
            ],
            [
                0,
                shape[1] - 1,
                shape[2] - 1,
                1,
            ],
        ],
        dtype=float,
    ).T

    xyz = img.affine @ corners

    y_min = float(xyz[1].min())

    y_max = float(xyz[1].max())

    z_min = float(xyz[2].min())

    z_max = float(xyz[2].max())

    return [
        y_min,
        y_max,
        z_min,
        z_max,
    ]


# ==========================================================================================
# SAGITTAL SLICE
# ==========================================================================================


def get_sagittal_slice(
    data,
    index,
):
    """Extract sagittal slice and orient it for matplotlib."""

    if index < 0 or index >= data.shape[0]:

        raise IndexError(f"Sagittal index out of range: {index}")

    return data[index, :, :].T


# ==========================================================================================
# BACKGROUND WINDOW
# ==========================================================================================


def robust_window(data):
    """
    Determine anatomical background intensity window.

    Same logic as Figure 1B.
    """

    positive = data[data > 0]

    if positive.size == 0:

        return 0.0, 1.0

    vmin = np.percentile(
        positive,
        1.0,
    )

    vmax = np.percentile(
        positive,
        99.5,
    )

    return (
        float(vmin),
        float(vmax),
    )


# ==========================================================================================
# THRESHOLD MASK
# ==========================================================================================


def threshold_mask(data):
    """
    Return voxels meeting the group prevalence threshold.
    """

    return np.isfinite(data) & (data >= DISPLAY_THRESHOLD)


# ==========================================================================================
# LOAD AND VERIFY ORIGINAL GROUP MAPS
# ==========================================================================================


def load_original_group_maps(
    bg_img,
    bg_data,
):
    """
    Load all original 3D group proportion maps and verify
    the common MNI grid.
    """

    group_maps = {}

    for key, path in GROUP_FILES.items():

        map_img, map_data = load_nifti(path)

        if map_data.shape != bg_data.shape:

            raise ValueError(
                f"{key}: background/map shape mismatch.\n"
                f"Background: {bg_data.shape}\n"
                f"{key}: {map_data.shape}"
            )

        if not np.allclose(
            map_img.affine,
            bg_img.affine,
            atol=1e-3,
        ):

            raise ValueError(f"{key}: background/map affine mismatch.")

        group_maps[key] = map_data.astype(np.float32)

    return group_maps


# ==========================================================================================
# QC
# ==========================================================================================


def calculate_directional_counts(
    map_a,
    map_b,
):
    """
    Calculate thresholded directional counts, overlap, union,
    and overlap/union percentage.
    """

    a = threshold_mask(map_a)

    b = threshold_mask(map_b)

    overlap = a & b

    a_only = a & ~b

    b_only = b & ~a

    union = a | b

    n_a = int(np.count_nonzero(a))

    n_b = int(np.count_nonzero(b))

    n_a_only = int(np.count_nonzero(a_only))

    n_b_only = int(np.count_nonzero(b_only))

    n_overlap = int(np.count_nonzero(overlap))

    n_union = int(np.count_nonzero(union))

    if n_union > 0:

        overlap_union_pct = 100.0 * n_overlap / n_union

    else:

        overlap_union_pct = 0.0

    return {
        "a_total": n_a,
        "b_total": n_b,
        "a_only": n_a_only,
        "b_only": n_b_only,
        "overlap": n_overlap,
        "union": n_union,
        "overlap_union_pct": overlap_union_pct,
    }


def format_directional_counts(
    panel_name,
    scope_name,
    label_a,
    label_b,
    counts,
):
    """
    Format QC results.
    """

    lines = []

    threshold_label = f">={DISPLAY_THRESHOLD * 100:.0f}%"

    lines.append(f"{panel_name} — {scope_name}")

    lines.append(
        f"  {label_a + ' ' + threshold_label:<30}: " f"{counts['a_total']:8d} voxels"
    )

    lines.append(
        f"  {label_b + ' ' + threshold_label:<30}: " f"{counts['b_total']:8d} voxels"
    )

    lines.append(f"  {label_a + ' only':<30}: " f"{counts['a_only']:8d} voxels")

    lines.append(f"  {label_b + ' only':<30}: " f"{counts['b_only']:8d} voxels")

    lines.append(f"  {'Spatial overlap':<30}: " f"{counts['overlap']:8d} voxels")

    lines.append(f"  {'Union':<30}: " f"{counts['union']:8d} voxels")

    lines.append(f"  {'Overlap / union':<30}: " f"{counts['overlap_union_pct']:8.4f} %")

    if counts["overlap"] == 0:

        lines.append("  Overlap check                 : NONE")

    else:

        lines.append("  Overlap check                 : PRESENT")

    return lines


def run_overlap_qc(
    group_maps,
    slice_index,
):
    """
    Perform overlap QC on:
      1. Entire original 3D MNI group volumes
      2. Original 1-mm MNI sagittal slice at x = +5 mm
    """

    report = []

    report.append("============================================================")

    report.append("Figure 1C mask relationship QC")

    report.append("============================================================")

    report.append("")

    report.append("QC calculated from the original MNI-space group proportion maps.")

    report.append("No display processing is involved in the voxel counts.")

    report.append("")

    report.append(
        f"Group prevalence threshold : "
        f"{DISPLAY_THRESHOLD:.2f} "
        f"({DISPLAY_THRESHOLD * 100:.0f}%)"
    )

    report.append(f"Displayed sagittal slice   : " f"x = {SLICE_X_MM:.1f} mm")

    report.append(f"MNI sagittal voxel index   : " f"{slice_index}")

    report.append("")

    # C1 whole-brain

    c1_whole = calculate_directional_counts(
        group_maps["C1_T1"],
        group_maps["C1_T2"],
    )

    report.extend(
        format_directional_counts(
            "C1",
            "whole-brain MNI 3D",
            "T1w-only",
            "T2w-only",
            c1_whole,
        )
    )

    report.append("")

    # C1 original MNI slice

    c1_t1_slice = group_maps["C1_T1"][slice_index, :, :]

    c1_t2_slice = group_maps["C1_T2"][slice_index, :, :]

    c1_slice = calculate_directional_counts(
        c1_t1_slice,
        c1_t2_slice,
    )

    report.extend(
        format_directional_counts(
            "C1",
            f"original MNI slice x={SLICE_X_MM:.1f} mm",
            "T1w-only",
            "T2w-only",
            c1_slice,
        )
    )

    report.append("")

    # C3 whole-brain

    c3_whole = calculate_directional_counts(
        group_maps["C3_HYBRID"],
        group_maps["C3_STRIP"],
    )

    report.extend(
        format_directional_counts(
            "C3",
            "whole-brain MNI 3D",
            "t2log-hybrid-only",
            "t2log-strip-only",
            c3_whole,
        )
    )

    report.append("")

    # C3 original MNI slice

    c3_hybrid_slice = group_maps["C3_HYBRID"][slice_index, :, :]

    c3_strip_slice = group_maps["C3_STRIP"][slice_index, :, :]

    c3_slice = calculate_directional_counts(
        c3_hybrid_slice,
        c3_strip_slice,
    )

    report.extend(
        format_directional_counts(
            "C3",
            f"original MNI slice x={SLICE_X_MM:.1f} mm",
            "t2log-hybrid-only",
            "t2log-strip-only",
            c3_slice,
        )
    )

    report.append("")

    report.append("============================================================")

    report_text = "\n".join(report)

    print("")
    print(report_text)

    with open(
        QC_FILE,
        "w",
        encoding="utf-8",
    ) as f:

        f.write(report_text)

        f.write("\n")

    print("")
    print(f"QC report saved: {QC_FILE}")


# ==========================================================================================
# CATEGORICAL OVERLAYS
# ==========================================================================================


def make_directional_rgba(
    map_a,
    map_b,
):
    """
    Convert two group proportion maps into a categorical RGBA image.

    A only  : red
    B only  : blue
    overlap : purple

    All displayed pixels use alpha = 1.0.
    """

    a = threshold_mask(map_a)

    b = threshold_mask(map_b)

    a_only = a & ~b

    b_only = b & ~a

    overlap = a & b

    rgba = np.zeros(
        (
            map_a.shape[0],
            map_a.shape[1],
            4,
        ),
        dtype=np.float32,
    )

    rgba[a_only] = COLOR_A

    rgba[b_only] = COLOR_B

    rgba[overlap] = COLOR_OVERLAP

    return rgba


def make_single_rgba(
    group_map,
):
    """
    Convert one group proportion map into a fixed red categorical overlay.
    """

    present = threshold_mask(group_map)

    rgba = np.zeros(
        (
            group_map.shape[0],
            group_map.shape[1],
            4,
        ),
        dtype=np.float32,
    )

    rgba[present] = COLOR_A

    return rgba


# ==========================================================================================
# DRAW FIGURE
# ==========================================================================================


def draw_figure(
    bg_img,
    bg_data,
    group_maps,
    slice_index,
):

    # --------------------------------------------------------------------------------------
    # Extract original MNI sagittal slices
    # --------------------------------------------------------------------------------------

    background = get_sagittal_slice(
        bg_data,
        slice_index,
    )

    c1_t1 = get_sagittal_slice(
        group_maps["C1_T1"],
        slice_index,
    )

    c1_t2 = get_sagittal_slice(
        group_maps["C1_T2"],
        slice_index,
    )

    c2_removed = get_sagittal_slice(
        group_maps["C2_REMOVED"],
        slice_index,
    )

    c3_hybrid = get_sagittal_slice(
        group_maps["C3_HYBRID"],
        slice_index,
    )

    c3_strip = get_sagittal_slice(
        group_maps["C3_STRIP"],
        slice_index,
    )

    # --------------------------------------------------------------------------------------
    # MNI sagittal display geometry
    # --------------------------------------------------------------------------------------

    extent = sagittal_extent(bg_img)

    vmin, vmax = robust_window(bg_data)

    # --------------------------------------------------------------------------------------
    # Build categorical overlays
    # --------------------------------------------------------------------------------------

    c1_rgba = make_directional_rgba(
        c1_t1,
        c1_t2,
    )

    c2_rgba = make_single_rgba(c2_removed)

    c3_rgba = make_directional_rgba(
        c3_hybrid,
        c3_strip,
    )

    # --------------------------------------------------------------------------------------
    # Figure
    # --------------------------------------------------------------------------------------

    fig, axes = plt.subplots(
        1,
        3,
        figsize=(
            FIG_WIDTH,
            FIG_HEIGHT,
        ),
        facecolor="white",
    )

    # --------------------------------------------------------------------------------------
    # Anatomical backgrounds
    # --------------------------------------------------------------------------------------

    for ax, panel_name in zip(
        axes,
        [
            "C1",
            "C2",
            "C3",
        ],
    ):

        ax.imshow(
            background,
            cmap="gray",
            origin="lower",
            extent=extent,
            vmin=vmin,
            vmax=vmax,
            interpolation="nearest",
        )

        ax.set_xlim(
            Y_MIN,
            Y_MAX,
        )

        ax.set_ylim(
            Z_MIN,
            Z_MAX,
        )

        ax.set_title(
            PANEL_TITLES[panel_name],
            fontsize=TITLE_FONTSIZE,
            fontfamily=FONT,
            fontweight=TITLE_FONTWEIGHT,
            pad=TITLE_PAD,
            color="black",
        )

        ax.axis("off")

    # --------------------------------------------------------------------------------------
    # C1
    # --------------------------------------------------------------------------------------

    axes[0].imshow(
        c1_rgba,
        origin="lower",
        extent=extent,
        interpolation="nearest",
    )

    # --------------------------------------------------------------------------------------
    # C2
    # --------------------------------------------------------------------------------------

    axes[1].imshow(
        c2_rgba,
        origin="lower",
        extent=extent,
        interpolation="nearest",
    )

    # --------------------------------------------------------------------------------------
    # C3
    # --------------------------------------------------------------------------------------

    axes[2].imshow(
        c3_rgba,
        origin="lower",
        extent=extent,
        interpolation="nearest",
    )

    # Keep identical MNI limits after overlays
    for ax in axes:

        ax.set_xlim(
            Y_MIN,
            Y_MAX,
        )

        ax.set_ylim(
            Z_MIN,
            Z_MAX,
        )

        ax.axis("off")

    # --------------------------------------------------------------------------------------
    # Panel label
    # --------------------------------------------------------------------------------------

    fig.text(
        0.008,
        0.975,
        "C",
        ha="left",
        va="top",
        fontsize=PANEL_FONTSIZE,
        fontfamily=FONT,
        fontweight="bold",
        color="black",
    )

    # --------------------------------------------------------------------------------------
    # Layout
    #
    # Identical to Figure 1B.
    # --------------------------------------------------------------------------------------

    plt.subplots_adjust(
        left=LEFT_MARGIN,
        right=RIGHT_MARGIN,
        bottom=BOTTOM_MARGIN,
        top=TOP_MARGIN,
        wspace=WSPACE,
    )

    # --------------------------------------------------------------------------------------
    # Save
    # --------------------------------------------------------------------------------------

    out_png = OUT_DIR / "Figure1C_mask_relationships.png"

    fig.savefig(
        out_png,
        dpi=DPI,
        facecolor="white",
    )

    plt.close(fig)

    print("")
    print(f"Saved: {out_png}")


# ==========================================================================================
# MAIN
# ==========================================================================================


def main():

    print("")
    print("============================================================")
    print("Figure 1C categorical plot from EXISTING group maps")
    print("============================================================")

    print("NO mask recalculation")

    print("NO subject-level recalculation")

    print("NO group-map recalculation")

    print("")

    print(f"Slice              : sagittal x = {SLICE_X_MM:.1f} mm")

    print(f"MNI y range        : {Y_MIN} to {Y_MAX} mm")

    print(f"MNI z range        : {Z_MIN} to {Z_MAX} mm")

    print(
        f"Group threshold    : "
        f"{DISPLAY_THRESHOLD:.2f} "
        f"({DISPLAY_THRESHOLD * 100:.0f}%)"
    )

    print("Displayed intensity: fixed categorical colors")

    print("Direction A        : red")

    print("Direction B        : blue")

    print("Spatial overlap    : purple")

    print("Colorbar           : none (categorical display)")

    print(f"Input/output       : {OUT_DIR}")

    print("============================================================")

    # --------------------------------------------------------------------------------------
    # Verify files
    # --------------------------------------------------------------------------------------

    if not BG_FILE.exists():

        raise FileNotFoundError(f"Missing background:\n{BG_FILE}")

    for key, path in GROUP_FILES.items():

        if not path.exists():

            raise FileNotFoundError(f"Missing existing group map ({key}):\n{path}")

        print(f"Found {key}: {path}")

    # --------------------------------------------------------------------------------------
    # Load original MNI data
    # --------------------------------------------------------------------------------------

    bg_img, bg_data = load_nifti(BG_FILE)

    slice_index, actual_x = find_sagittal_index(
        bg_img,
        SLICE_X_MM,
    )

    print("")

    print(f"Requested sagittal coordinate: " f"x = {SLICE_X_MM:.1f} mm")

    print(f"Displayed sagittal coordinate: " f"x = {actual_x:.1f} mm")

    print(f"MNI sagittal voxel index: " f"{slice_index}")

    group_maps = load_original_group_maps(
        bg_img,
        bg_data,
    )

    # --------------------------------------------------------------------------------------
    # QC on original MNI data
    # --------------------------------------------------------------------------------------

    run_overlap_qc(
        group_maps,
        slice_index,
    )

    # --------------------------------------------------------------------------------------
    # Plot
    # --------------------------------------------------------------------------------------

    draw_figure(
        bg_img,
        bg_data,
        group_maps,
        slice_index,
    )

    print("")
    print("============================================================")
    print("Done.")
    print("Existing proportion maps were NOT modified.")
    print("QC counts were calculated on the original MNI grid.")
    print("Figure 1C uses Figure 1C-specific MNI display limits.")

    print(f"QC report: {QC_FILE}")

    print("============================================================")


if __name__ == "__main__":
    main()
