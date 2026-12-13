#!/usr/bin/env python3
# Draw the four processing configurations for Figure 1A.

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

# ============================================================
# Output
# ============================================================

BASE = Path.cwd()

OUT_DIR = BASE / "Figure1A"
OUT_DIR.mkdir(
    parents=True,
    exist_ok=True,
)

OUT_PNG = OUT_DIR / "Figure1A_processing_configurations.png"


# ============================================================
# Figure layout
# ============================================================

MM_PER_INCH = 25.4
FIG_W = 190.0 / MM_PER_INCH
FIG_H = 81.7 / MM_PER_INCH
FONT = "TeX Gyre Heros"

X_LABEL = 0.60
X_PRE = 4.10
X_MASK = 7.55
X_RECON = 10.95
X_POST = 14.35

ROWS = {
    "FS6": 5.25,
    "FastSurfer": 4.00,
    "LogStrip": 2.75,
    "LogHybrid": 1.50,
}

TITLE_Y = 7.10
HEADER_Y = 6.10

BOX_W = 2.65
BOX_H = 0.90


# ============================================================
# Colors and line settings
# ============================================================

WHITE = "1.00"
FASTSURFER_GRAY = "0.88"

TEXT_COLOR = "black"

EDGE_WIDTH = 0.8
ARROW_WIDTH = 0.8
ARROW_GAP = 0.12


# ============================================================
# Font sizes
# ============================================================

TITLE_FS = 9
PANEL_FS = 10

UNIFORM_FS = 8
HEADER_FS = 9
SUB_FS = 7


# ============================================================
# Drawing functions
# ============================================================


def add_box(
    ax,
    x,
    y,
    title,
    subtitle=None,
    fill=WHITE,
    bold=False,
):
    patch = FancyBboxPatch(
        (x - BOX_W / 2, y - BOX_H / 2),
        BOX_W,
        BOX_H,
        boxstyle="square,pad=0.0",
        linewidth=EDGE_WIDTH,
        edgecolor="black",
        facecolor=fill,
        zorder=3,
    )

    ax.add_patch(patch)

    if subtitle is None:

        ax.text(
            x,
            y,
            title,
            ha="center",
            va="center",
            fontsize=UNIFORM_FS,
            fontfamily=FONT,
            fontweight="bold" if bold else "normal",
            color=TEXT_COLOR,
            zorder=4,
        )

    else:

        ax.text(
            x,
            y + 0.18,
            title,
            ha="center",
            va="center",
            fontsize=UNIFORM_FS,
            fontfamily=FONT,
            fontweight="bold" if bold else "normal",
            color=TEXT_COLOR,
            zorder=4,
        )

        ax.text(
            x,
            y - 0.20,
            subtitle,
            ha="center",
            va="center",
            fontsize=SUB_FS,
            fontfamily=FONT,
            color=TEXT_COLOR,
            linespacing=1.03,
            zorder=4,
        )


def add_arrow(
    ax,
    x1,
    x2,
    y,
):
    start = x1 + BOX_W / 2 + ARROW_GAP

    end = x2 - BOX_W / 2 - ARROW_GAP

    ax.add_patch(
        FancyArrowPatch(
            (start, y),
            (end, y),
            arrowstyle="-|>",
            mutation_scale=8,
            linewidth=ARROW_WIDTH,
            color="black",
            shrinkA=0,
            shrinkB=0,
            zorder=2,
        )
    )


def add_row_label(
    ax,
    y,
    title,
    subtitle=None,
    subtitle_fs=SUB_FS,
):
    ax.text(
        X_LABEL,
        y + (0.14 if subtitle else 0.0),
        title,
        ha="left",
        va="center",
        fontsize=UNIFORM_FS,
        fontfamily=FONT,
        fontweight="bold",
        color=TEXT_COLOR,
    )

    if subtitle:

        ax.text(
            X_LABEL,
            y - 0.25,
            subtitle,
            ha="left",
            va="center",
            fontsize=subtitle_fs,
            fontfamily=FONT,
            color=TEXT_COLOR,
        )


# ============================================================
# Figure
# ============================================================

fig, ax = plt.subplots(
    figsize=(
        FIG_W,
        FIG_H,
    )
)

ax.set_xlim(
    0,
    16.8,
)

ax.set_ylim(
    0.85,
    7.35,
)

ax.axis("off")


# ============================================================
# Panel label and title
# ============================================================

fig.text(
    0.008,
    0.975,
    "A",
    ha="left",
    va="top",
    fontsize=PANEL_FS,
    fontfamily=FONT,
    fontweight="bold",
    color=TEXT_COLOR,
)

ax.text(
    8.4,
    TITLE_Y,
    "Processing configurations",
    ha="center",
    va="top",
    fontsize=TITLE_FS,
    fontfamily=FONT,
    fontweight="bold",
    color=TEXT_COLOR,
)


# ============================================================
# Column headers
# ============================================================

for x, label in [
    (
        X_PRE,
        "Preprocessing",
    ),
    (
        X_MASK,
        "Masking",
    ),
    (
        X_RECON,
        "Reconstruction",
    ),
    (
        X_POST,
        "Postprocessing",
    ),
]:

    ax.text(
        x,
        HEADER_Y,
        label,
        ha="center",
        va="center",
        fontsize=HEADER_FS,
        fontfamily=FONT,
        color=TEXT_COLOR,
        fontweight="bold",
    )


# ============================================================
# FS6
# ============================================================

y = ROWS["FS6"]

add_row_label(
    ax,
    y,
    "FS6",
)

add_box(
    ax,
    X_PRE,
    y,
    "PreFreeSurfer",
)

add_box(
    ax,
    X_RECON,
    y,
    "FreeSurfer",
)

add_box(
    ax,
    X_POST,
    y,
    "PostFreeSurfer",
)

add_arrow(
    ax,
    X_PRE,
    X_RECON,
    y,
)

add_arrow(
    ax,
    X_RECON,
    X_POST,
    y,
)


# ============================================================
# FastSurfer
# ============================================================

y = ROWS["FastSurfer"]

add_row_label(
    ax,
    y,
    "FastSurfer",
)

add_box(
    ax,
    X_PRE,
    y,
    "PreFreeSurfer",
)

add_box(
    ax,
    X_RECON,
    y,
    "FastSurfer",
    fill=FASTSURFER_GRAY,
)

add_box(
    ax,
    X_POST,
    y,
    "PostFreeSurfer",
)

add_arrow(
    ax,
    X_PRE,
    X_RECON,
    y,
)

add_arrow(
    ax,
    X_RECON,
    X_POST,
    y,
)


# ============================================================
# LogStrip
# ============================================================

y = ROWS["LogStrip"]

add_row_label(
    ax,
    y,
    "LogStrip",
)

add_box(
    ax,
    X_PRE,
    y,
    "PreFreeSurfer",
)

add_box(
    ax,
    X_MASK,
    y,
    "t2log-strip",
    "T2w refinement only",
    fill=FASTSURFER_GRAY,
    bold=True,
)

add_box(
    ax,
    X_RECON,
    y,
    "FastSurfer",
    fill=FASTSURFER_GRAY,
)

add_box(
    ax,
    X_POST,
    y,
    "PostFreeSurfer",
)

add_arrow(
    ax,
    X_PRE,
    X_MASK,
    y,
)

add_arrow(
    ax,
    X_MASK,
    X_RECON,
    y,
)

add_arrow(
    ax,
    X_RECON,
    X_POST,
    y,
)


# ============================================================
# LogHybrid
# ============================================================

y = ROWS["LogHybrid"]

add_row_label(
    ax,
    y,
    "LogHybrid",
)

add_box(
    ax,
    X_PRE,
    y,
    "PreFreeSurfer",
)

add_box(
    ax,
    X_MASK,
    y,
    "t2log-hybrid",
    "T2w refinement\n+ T1w switching",
    fill=FASTSURFER_GRAY,
    bold=True,
)

add_box(
    ax,
    X_RECON,
    y,
    "FastSurfer",
    fill=FASTSURFER_GRAY,
)

add_box(
    ax,
    X_POST,
    y,
    "PostFreeSurfer",
)

add_arrow(
    ax,
    X_PRE,
    X_MASK,
    y,
)

add_arrow(
    ax,
    X_MASK,
    X_RECON,
    y,
)

add_arrow(
    ax,
    X_RECON,
    X_POST,
    y,
)


# ============================================================
# Save
# ============================================================

plt.tight_layout(pad=0.15)

fig.savefig(
    OUT_PNG,
    dpi=600,
    facecolor="white",
)

plt.close(fig)


print()
print("============================================================")
print("Figure 1A saved")
print("============================================================")
print(f"PNG: {OUT_PNG}")
