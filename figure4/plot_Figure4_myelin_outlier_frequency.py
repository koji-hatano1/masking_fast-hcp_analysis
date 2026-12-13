#!/usr/bin/env python3
"""Plot outlier frequencies from both cohorts on a shared 0–100% scale."""

import os
import glob
import uuid
from pathlib import Path
from figure4_run_check import require_complete
import numpy as np
import nibabel as nib
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.font_manager import FontProperties
from surfplot import Plot
from PIL import Image, ImageChops

# Paths and conditions
BASE_ROOT = "/mnt/data"
INPUT_DIR = Path(__file__).resolve().parent / "WholeCortex_Outliers_ConditionSpecific"
OUT_DIR = Path(__file__).resolve().parent / "Figure_Outlier_Myelin"
TMP_DIR = OUT_DIR / "tmp"
OUT_DIR.mkdir(parents=True, exist_ok=True)
TMP_DIR.mkdir(parents=True, exist_ok=True)

COHORTS = [
    dict(id="C1", folder="Cohort1", n=10, label="Cohort 1 (n = 10)"),
    dict(id="C2", folder="Cohort2", n=20, label="Cohort 2 (n = 20)"),
]
PIPELINES = ["FastSurfer", "LogStrip", "LogHybrid", "FS6"]

# Cohort 2 has no FS6 panel.
AVAILABLE = {
    (c["id"], p): not (c["id"] == "C2" and p == "FS6")
    for c in COHORTS
    for p in PIPELINES
}
MEASURE = "MyelinMap_BC"

# Surface rendering and layout
RENDER_DPI = 300
FINAL_DPI = 600
FINAL_WIDTH_MM = 135.0
FIG_HEIGHT_MM = 185.0
SURFACE_SIZE = (800, 800)
BRIGHTNESS = 0.5
ZOOM = 1.24
GAP_PX = 80
MARGIN_PX = 100
FINAL_PADDING_PX = 30
FONT_FAMILY = "TeX Gyre Heros"
COLUMN_TITLE_PT = 9
ROW_LABEL_PT = 9
PANEL_LETTER_PT = 10
COLORBAR_LABEL_PT = 8
COLORBAR_TICK_PT = 7
LEFT_MARGIN = 0.075
RIGHT_MARGIN = 0.975
TOP_MARGIN = 0.925
BOTTOM_MARGIN = 0.020
HSPACE = 0.04
VSPACE = 0.055
COHORT_TITLE_PAD = 13
PANEL_LETTER_Y = 1.25
PANEL_A_X = -0.18
PANEL_B_X = -0.08
REUSE_EXISTING_PANELS = False

# Fixed percentage scale. Zero-frequency vertices are displayed as gray cortex.
VMIN = 0.0
VMAX = 100.0
COLORBAR_TICKS = (0, 20, 40, 60, 80, 100)
CMAP = LinearSegmentedColormap.from_list(
    "fsl_red_yellow", ["#b00000", "#ff4000", "#ff9b00", "#ffff00"], N=256
)


def discover_surfaces(cohort, pipeline):
    """Use the exact cohort/pipeline group-average very-inflated surfaces as Fig. 3."""
    base = (
        Path(BASE_ROOT)
        / cohort["folder"]
        / pipeline
        / f'GroupAnalysis_n{cohort["n"]}'
        / "MNINonLinear"
        / "fsaverage_LR32k"
    )
    result = []
    for hemi in ("L", "R"):
        pattern = str(base / f"*.{hemi}.very_inflated.32k_fs_LR.surf.gii")
        matches = sorted(glob.glob(pattern))
        if len(matches) != 1:
            raise FileNotFoundError(
                f"Expected exactly one {hemi} very-inflated group surface; "
                f"found {len(matches)}: {pattern}"
            )
        result.append(matches[0])
    return result


def load_frequency(cohort, pipeline):
    conditions = [p for p in PIPELINES if AVAILABLE[(cohort["id"], p)]]
    require_complete(INPUT_DIR, cohort["id"], cohort["n"], conditions)
    path = (
        INPUT_DIR
        / cohort["id"]
        / MEASURE
        / f'{pipeline}.outlier_frequency_n{cohort["n"]}.32k_fs_LR.dscalar.nii'
    )
    if not path.is_file():
        raise FileNotFoundError(
            f"Missing frequency CIFTI (check make script output): {path}"
        )
    img = nib.load(str(path))
    names = list(img.header.get_axis(0).name)
    if "Percent_subjects_outlier" not in names:
        raise ValueError(f"Percent_subjects_outlier missing: {path}")

    values = np.asarray(img.dataobj)[names.index("Percent_subjects_outlier")]
    if not np.any(np.isfinite(values) & (values > 0)):
        print(f"[NOTICE] All frequencies are zero: {path}", flush=True)

    lh = np.full(32492, np.nan, dtype=np.float32)
    rh = np.full(32492, np.nan, dtype=np.float32)
    found = set()

    for structure, slc, model in img.header.get_axis(1).iter_structures():
        if structure == "CIFTI_STRUCTURE_CORTEX_LEFT":
            lh[np.asarray(model.vertex, dtype=int)] = values[slc]
            found.add("L")
        elif structure == "CIFTI_STRUCTURE_CORTEX_RIGHT":
            rh[np.asarray(model.vertex, dtype=int)] = values[slc]
            found.add("R")

    if found != {"L", "R"}:
        raise ValueError(f"Both cortical hemispheres required: {path}")

    print(
        f'{cohort["id"]} {pipeline}: '
        f"nonzero={(values > 0).sum()} "
        f"max={np.nanmax(values):.1f}%",
        flush=True,
    )
    return lh, rh


def trim_transparent(img):
    bbox = img.getchannel("A").getbbox()
    return img.crop(bbox) if bbox else img


def render_brain(surf, view, data, name):
    p = Plot(surf, views=view, zoom=ZOOM, size=SURFACE_SIZE, brightness=BRIGHTNESS)

    # Zero-frequency vertices remain gray; only positive frequencies are colored.
    data = np.where(np.isfinite(data) & (data > 0), data, np.nan)
    p.add_layer(data, cmap=CMAP, color_range=(VMIN, VMAX), cbar=False)
    fig = p.build()
    path = TMP_DIR / f"{name}_{uuid.uuid4().hex}.png"
    fig.savefig(
        path, bbox_inches="tight", pad_inches=0, transparent=True, dpi=RENDER_DPI
    )
    plt.close(fig)

    with Image.open(path) as im:
        result = trim_transparent(im.convert("RGBA")).copy()
    path.unlink()
    return result


def build_panel(lh_surf, rh_surf, lh, rh, name):
    rendered = {
        "l_lat": render_brain(lh_surf, "lateral", lh, name + "_l_lat"),
        "r_med": render_brain(rh_surf, "medial", rh, name + "_r_med"),
        "l_med": render_brain(lh_surf, "medial", lh, name + "_l_med"),
        "r_lat": render_brain(rh_surf, "lateral", rh, name + "_r_lat"),
    }
    max_w = max(im.width for im in rendered.values())
    max_h = max(im.height for im in rendered.values())

    canvas = Image.new(
        "RGBA",
        (2 * max_w + GAP_PX + 2 * MARGIN_PX, 2 * max_h + GAP_PX + 2 * MARGIN_PX),
        (0, 0, 0, 0),
    )
    for key, col, row in [
        ("l_lat", 0, 0),
        ("r_med", 1, 0),
        ("l_med", 0, 1),
        ("r_lat", 1, 1),
    ]:
        im = rendered[key]
        x = MARGIN_PX + col * (max_w + GAP_PX) + (max_w - im.width) // 2
        y = MARGIN_PX + row * (max_h + GAP_PX) + (max_h - im.height) // 2
        canvas.paste(im, (x, y), im)

    bbox = canvas.getchannel("A").getbbox()
    if bbox:
        canvas = canvas.crop(bbox)

    padded = Image.new(
        "RGBA",
        (canvas.width + 2 * FINAL_PADDING_PX, canvas.height + 2 * FINAL_PADDING_PX),
        (255, 255, 255, 255),
    )
    padded.paste(canvas, (FINAL_PADDING_PX, FINAL_PADDING_PX), canvas)
    return padded


def collect_panels():
    entries = {}
    observed_max = 0.0

    for cohort in COHORTS:
        for pipeline in PIPELINES:
            if not AVAILABLE[(cohort["id"], pipeline)]:
                continue

            lh, rh = load_frequency(cohort, pipeline)
            observed_max = max(observed_max, float(np.nanmax(lh)), float(np.nanmax(rh)))
            surf_l, surf_r = discover_surfaces(cohort, pipeline)
            entries[(cohort["id"], pipeline)] = (lh, rh, surf_l, surf_r)

    print(
        f"[SCALE] Observed maximum = {observed_max:.1f}%; "
        f"fixed common color range = {VMIN:g}-{VMAX:g}%",
        flush=True,
    )

    panels = {}
    for (cohort_id, pipeline), (lh, rh, surf_l, surf_r) in entries.items():
        # Panel filenames include the display scale.
        panel_path = (
            OUT_DIR / f"Outlier_panel_{cohort_id}_{pipeline}_"
            f"FSLredyellow_0_{VMAX:g}.png"
        )
        if REUSE_EXISTING_PANELS and panel_path.is_file():
            print(f"Reusing: {panel_path}", flush=True)
            with Image.open(panel_path) as im:
                panels[(cohort_id, pipeline)] = im.convert("RGBA").copy()
        else:
            print(f"Rendering: {cohort_id} {pipeline}", flush=True)
            panel = build_panel(surf_l, surf_r, lh, rh, f"{cohort_id}_{pipeline}")
            panel.save(panel_path)
            panels[(cohort_id, pipeline)] = panel

    return panels


def assemble(panels):
    fig = plt.figure(
        figsize=(FINAL_WIDTH_MM / 25.4, FIG_HEIGHT_MM / 25.4), dpi=FINAL_DPI
    )
    gs = fig.add_gridspec(
        4,
        2,
        left=LEFT_MARGIN,
        right=RIGHT_MARGIN,
        top=TOP_MARGIN,
        bottom=BOTTOM_MARGIN,
        wspace=HSPACE,
        hspace=VSPACE,
    )

    title_fp = FontProperties(family=FONT_FAMILY, weight="bold", size=COLUMN_TITLE_PT)
    row_fp = FontProperties(family=FONT_FAMILY, weight="bold", size=ROW_LABEL_PT)
    letter_fp = FontProperties(family=FONT_FAMILY, weight="bold", size=PANEL_LETTER_PT)
    cbar_label_fp = FontProperties(family=FONT_FAMILY, size=COLORBAR_LABEL_PT)
    cbar_tick_fp = FontProperties(family=FONT_FAMILY, size=COLORBAR_TICK_PT)

    axes = {}
    for row, pipeline in enumerate(PIPELINES):
        for col, cohort in enumerate(COHORTS):
            ax = fig.add_subplot(gs[row, col])
            axes[(row, col)] = ax
            ax.set_axis_off()
            key = (cohort["id"], pipeline)
            if key in panels:
                ax.imshow(np.asarray(panels[key].convert("RGBA")))
                ax.set_aspect("equal")

    axes[(0, 0)].set_title(
        "Cohort 1 (n = 10)", fontproperties=title_fp, pad=COHORT_TITLE_PAD
    )
    axes[(0, 1)].set_title(
        "Cohort 2 (n = 20)", fontproperties=title_fp, pad=COHORT_TITLE_PAD
    )

    for row, pipeline in enumerate(PIPELINES):
        axes[(row, 0)].text(
            -0.08,
            0.5,
            pipeline,
            transform=axes[(row, 0)].transAxes,
            rotation=90,
            va="center",
            ha="right",
            fontproperties=row_fp,
        )

    axes[(0, 0)].text(
        PANEL_A_X,
        PANEL_LETTER_Y,
        "A",
        transform=axes[(0, 0)].transAxes,
        va="top",
        ha="left",
        fontproperties=letter_fp,
    )
    axes[(0, 1)].text(
        PANEL_B_X,
        PANEL_LETTER_Y,
        "B",
        transform=axes[(0, 1)].transAxes,
        va="top",
        ha="left",
        fontproperties=letter_fp,
    )

    # One shared horizontal colorbar in the empty C2/FS6 cell.
    bbox = axes[(3, 1)].get_position()
    cbar_width = bbox.width * 0.78
    cbar_height = bbox.height * 0.065
    cbar_left = bbox.x0 + (bbox.width - cbar_width) / 2
    cbar_bottom = bbox.y0 + bbox.height * 0.50

    sm = ScalarMappable(norm=Normalize(vmin=VMIN, vmax=VMAX), cmap=CMAP)
    sm.set_array([])
    cax = fig.add_axes([cbar_left, cbar_bottom, cbar_width, cbar_height])
    cbar = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cbar.set_label("Outlier frequency (%)", fontproperties=cbar_label_fp, labelpad=2)
    cbar.set_ticks(COLORBAR_TICKS)
    cbar.set_ticklabels([str(tick) for tick in COLORBAR_TICKS])

    for tick in cbar.ax.get_xticklabels():
        tick.set_fontproperties(cbar_tick_fp)

    out_png = OUT_DIR / "Figure4_MyelinMap_BC_OutlierFrequency.png"
    out_pdf = OUT_DIR / "Figure4_MyelinMap_BC_OutlierFrequency.pdf"

    fig.savefig(
        out_png, dpi=FINAL_DPI, facecolor="white", bbox_inches=None, pad_inches=0
    )
    fig.savefig(out_pdf, facecolor="white", bbox_inches=None, pad_inches=0)
    plt.close(fig)

    print(f"Saved: {out_png.resolve()}", flush=True)
    print(f"Saved: {out_pdf.resolve()}", flush=True)


def main():
    assemble(collect_panels())


if __name__ == "__main__":
    main()
