#!/usr/bin/env python3
# Display the group masks and schematic AC-based switching region for Figure 1B.

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import nibabel as nib
import numpy as np
from matplotlib.colors import ListedColormap

# ============================================================
# Paths
# ============================================================

BASE = Path.cwd()
GROUP_DIR = BASE / "Figure1B"

BG_FILE = Path("/home/monster/HCPpipelines/global/templates/" "MNI152_T1_1mm.nii.gz")

LOGSTRIP_FILE = GROUP_DIR / "t2log-strip_proportion.nii.gz"
LOGHYBRID_FILE = GROUP_DIR / "t2log-hybrid_proportion.nii.gz"

OUT_PNG = GROUP_DIR / "Figure1B_masking_concept.png"


# ============================================================
# Display settings
# ============================================================

# Sagittal MNI coordinate
X_MM = 5.0

# Group proportion threshold used to define the displayed
# group-average mask shape
MASK_THRESHOLD = 0.50

# Transparency
MASK_ALPHA = 0.35

# MNI display crop
Y_MIN = -105
Y_MAX = 80

Z_MIN = -71
Z_MAX = 105

# Panel-center coordinates in displayed MNI y-z space
CENTER_X = 0.5 * (Y_MIN + Y_MAX)
CENTER_Z = 0.5 * (Z_MIN + Z_MAX)

# Figure size
MM_PER_INCH = 25.4
FIG_W = 190.0 / MM_PER_INCH
FIG_H = 66.3 / MM_PER_INCH

FONT = "TeX Gyre Heros"
TITLE_FS = 9
ANNOT_FS = 8
PANEL_FS = 10


# ============================================================
# Colors
# ============================================================

# Refined T2w-derived masking
T2_RGBA = (
    86 / 255,
    180 / 255,
    233 / 255,
    MASK_ALPHA,
)


# T1w-derived masking in the switching region
T1_RGBA = (
    230 / 255,
    159 / 255,
    0 / 255,
    MASK_ALPHA + 0.05,
)


CONTOUR_COLOR = "white"
DIVISION_COLOR = "white"
TEXT_COLOR = "white"

AC_COLOR = "red"


# ============================================================
# Utility functions
# ============================================================


def load_image(path):
    if not path.exists():
        raise FileNotFoundError(f"Missing file: {path}")

    img = nib.load(str(path))

    data = np.asarray(
        img.get_fdata(),
        dtype=np.float32,
    )

    return img, data


def check_same_grid(
    reference_img,
    test_img,
    name,
):
    if reference_img.shape[:3] != test_img.shape[:3]:
        raise RuntimeError(
            f"{name}: shape mismatch\n"
            f"  template: {reference_img.shape[:3]}\n"
            f"  image:    {test_img.shape[:3]}"
        )

    if not np.allclose(
        reference_img.affine,
        test_img.affine,
        atol=1e-4,
    ):
        raise RuntimeError(f"{name}: affine does not match " f"the HCP MNI template.")


def find_sagittal_index(
    img,
    x_mm,
):
    """
    Find the voxel index whose MNI/world x coordinate is
    closest to the requested sagittal coordinate.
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
    Determine the MNI y-z extent for sagittal display.
    """

    shape = img.shape[:3]

    corners = np.array(
        [
            [0, 0, 0, 1],
            [0, shape[1] - 1, 0, 1],
            [0, 0, shape[2] - 1, 1],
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


def get_sagittal_slice(
    data,
    index,
):
    """
    Extract sagittal slice and orient it for matplotlib.
    """

    return data[index, :, :].T


def robust_window(data):
    """
    Determine a robust intensity window for the anatomical
    background.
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


def add_halo(
    text_object,
    linewidth=2.5,
):
    """
    Add a black halo around white text.
    """

    text_object.set_path_effects(
        [
            pe.withStroke(
                linewidth=linewidth,
                foreground="black",
            )
        ]
    )


def add_label(
    ax,
    x,
    y,
    text,
    fontsize=ANNOT_FS,
    ha="center",
    va="center",
):
    """
    Add a white label with a black halo.
    """

    text_object = ax.text(
        x,
        y,
        text,
        ha=ha,
        va=va,
        fontsize=fontsize,
        fontfamily=FONT,
        fontweight="normal",
        color=TEXT_COLOR,
        zorder=20,
    )

    add_halo(
        text_object,
        linewidth=2.5,
    )

    return text_object


# ============================================================
# Load images
# ============================================================

bg_img, bg = load_image(BG_FILE)

ls_img, logstrip = load_image(LOGSTRIP_FILE)

lh_img, loghybrid = load_image(LOGHYBRID_FILE)


# ============================================================
# Confirm common MNI grid
# ============================================================

check_same_grid(
    bg_img,
    ls_img,
    "t2log-strip",
)

check_same_grid(
    bg_img,
    lh_img,
    "t2log-hybrid",
)


# ============================================================
# Find sagittal x = +5 mm
# ============================================================

x_index, actual_x = find_sagittal_index(
    bg_img,
    X_MM,
)

print(f"Requested sagittal coordinate: " f"x = {X_MM:.1f} mm")

print(f"Displayed sagittal coordinate: " f"x = {actual_x:.1f} mm")

print(f"Voxel index: {x_index}")


# ============================================================
# Extract sagittal slices
# ============================================================

bg_slice = get_sagittal_slice(
    bg,
    x_index,
)

ls_slice = get_sagittal_slice(
    logstrip,
    x_index,
)

lh_slice = get_sagittal_slice(
    loghybrid,
    x_index,
)


# ============================================================
# Display parameters
# ============================================================

extent = sagittal_extent(bg_img)

vmin, vmax = robust_window(bg)


# ============================================================
# Prepare group-average mask shapes
# ============================================================

ls_mask = ls_slice >= MASK_THRESHOLD

lh_mask = lh_slice >= MASK_THRESHOLD


# ============================================================
# Build MNI y-z coordinate grids
#
# Sagittal view:
# horizontal axis = MNI y
# vertical axis   = MNI z
# ============================================================

ny = bg_img.shape[1]
nz = bg_img.shape[2]

y_coords = np.empty(
    ny,
    dtype=float,
)

z_coords = np.empty(
    nz,
    dtype=float,
)

for j in range(ny):
    xyz = bg_img.affine @ np.array(
        [
            x_index,
            j,
            0,
            1,
        ],
        dtype=float,
    )

    y_coords[j] = xyz[1]


for k in range(nz):
    xyz = bg_img.affine @ np.array(
        [
            x_index,
            0,
            k,
            1,
        ],
        dtype=float,
    )

    z_coords[k] = xyz[2]


Y, Z = np.meshgrid(
    y_coords,
    z_coords,
)


# ============================================================
# Conceptual AC-referenced switching region
#
# anterior to AC:
#     y >= 0
#
# inferior to AC:
#     z <= 0
# ============================================================

switch_region = (Y >= 0.0) & (Z <= 0.0)


# ============================================================
# Split t2log-hybrid mask according to switching rule
# ============================================================

lh_t1_region = lh_mask & switch_region

lh_t2_region = lh_mask & (~switch_region)


# ============================================================
# Colormaps
# ============================================================

t2_cmap = ListedColormap(
    [
        (0, 0, 0, 0),
        T2_RGBA,
    ]
)

t1_cmap = ListedColormap(
    [
        (0, 0, 0, 0),
        T1_RGBA,
    ]
)


# ============================================================
# Create figure
# ============================================================

fig, axes = plt.subplots(
    1,
    3,
    figsize=(
        FIG_W,
        FIG_H,
    ),
)


titles = [
    "FastSurfer",
    "t2log-strip",
    "t2log-hybrid",
]


# ============================================================
# Anatomical background
# ============================================================

for ax, title in zip(
    axes,
    titles,
):

    ax.imshow(
        bg_slice,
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
        title,
        fontsize=TITLE_FS,
        fontfamily=FONT,
        fontweight="bold",
        pad=6,
    )

    ax.axis("off")


# ============================================================
# B1: FastSurfer
#
# Center the explanatory label within the panel.
# ============================================================

add_label(
    axes[0],
    -14,
    42,
    "No additional masking",
)


# ============================================================
# B2: t2log-strip
#
# Use the actual group-average t2log-strip mask shape.
# Center the label within the panel.
# ============================================================

axes[1].imshow(
    ls_mask.astype(float),
    cmap=t2_cmap,
    origin="lower",
    extent=extent,
    interpolation="nearest",
    vmin=0,
    vmax=1,
)

axes[1].contour(
    ls_mask.astype(float),
    levels=[0.5],
    colors=CONTOUR_COLOR,
    linewidths=1.3,
    origin="lower",
    extent=extent,
)

add_label(
    axes[1],
    -14,
    42,
    "T2w-based mask",
)


# ============================================================
# B3: t2log-hybrid
#
# Use the actual group-average t2log-hybrid mask shape.
# ============================================================

axes[2].imshow(
    lh_t2_region.astype(float),
    cmap=t2_cmap,
    origin="lower",
    extent=extent,
    interpolation="nearest",
    vmin=0,
    vmax=1,
)

axes[2].imshow(
    lh_t1_region.astype(float),
    cmap=t1_cmap,
    origin="lower",
    extent=extent,
    interpolation="nearest",
    vmin=0,
    vmax=1,
)

axes[2].contour(
    lh_mask.astype(float),
    levels=[0.5],
    colors=CONTOUR_COLOR,
    linewidths=1.3,
    origin="lower",
    extent=extent,
)


# ============================================================
# AC-referenced conceptual division lines
# ============================================================

axes[2].plot(
    [
        0,
        0,
    ],
    [
        Z_MIN,
        0,
    ],
    linestyle="--",
    linewidth=1.2,
    color=DIVISION_COLOR,
    zorder=10,
)

axes[2].plot(
    [
        0,
        Y_MAX,
    ],
    [
        0,
        0,
    ],
    linestyle="--",
    linewidth=1.2,
    color=DIVISION_COLOR,
    zorder=10,
)


# ============================================================
# AC marker
# ============================================================

axes[2].plot(
    0,
    0,
    marker="+",
    markersize=12,
    markeredgewidth=2.0,
    color=AC_COLOR,
    zorder=15,
)


# ============================================================
# AC label
# ============================================================

ac_text = axes[2].text(
    -5,
    1,
    "AC",
    ha="right",
    va="bottom",
    fontsize=ANNOT_FS,
    fontfamily=FONT,
    fontweight="normal",
    color=TEXT_COLOR,
    zorder=16,
)

add_halo(
    ac_text,
    linewidth=2.5,
)


# Hybrid mask labels

add_label(
    axes[2],
    -14,
    42,
    "T2w-based mask",
)

add_label(
    axes[2],
    38,
    -15,
    "T1w-based\nmask",
)


# ============================================================
# Panel label
# ============================================================

fig.text(
    0.008,
    0.975,
    "B",
    ha="left",
    va="top",
    fontsize=PANEL_FS,
    fontfamily=FONT,
    fontweight="bold",
)


# ============================================================
# Layout
# ============================================================

plt.subplots_adjust(
    left=0.025,
    right=0.975,
    bottom=0.02,
    top=0.88,
    wspace=0.045,
)


# ============================================================
# Save
# ============================================================

fig.savefig(
    OUT_PNG,
    dpi=600,
    facecolor="white",
)


plt.close(fig)


print()
print("============================================================")
print("Figure 1B saved")
print("============================================================")
print(f"PNG: {OUT_PNG}")
