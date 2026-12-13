#!/usr/bin/env python3
# Plot unsmoothed group-average MyelinMap_BC maps for Figure 3.
# Use the pooled 4th and 96th percentiles within each cohort as color limits.

import os
import glob
import uuid
import logging
import nibabel as nib
import numpy as np
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.font_manager import FontProperties
from surfplot import Plot
from PIL import Image, ImageChops

# =========================================================
# 0. Configuration
# =========================================================
COHORTS = [
    {
        "id": "Cohort1",
        "label": "Cohort 1 (n = 10)",
        "n": 10,
    },
    {
        "id": "Cohort2",
        "label": "Cohort 2 (n = 20)",
        "n": 20,
    },
]

PIPELINES = [
    {"id": "FastSurfer", "label": "FastSurfer"},
    {"id": "LogStrip", "label": "LogStrip"},
    {"id": "LogHybrid", "label": "LogHybrid"},
    {"id": "FS6", "label": "FS6"},
]

AVAILABLE = {
    ("Cohort1", "FastSurfer"): True,
    ("Cohort1", "LogStrip"): True,
    ("Cohort1", "LogHybrid"): True,
    ("Cohort1", "FS6"): True,
    ("Cohort2", "FastSurfer"): True,
    ("Cohort2", "LogStrip"): True,
    ("Cohort2", "LogHybrid"): True,
    ("Cohort2", "FS6"): False,
}

BASE_ROOT = "/mnt/data"

GROUP_DIR_TEMPLATE = "GroupAnalysis_n{n}"
FS_LR_DIR = os.path.join(
    "MNINonLinear",
    "fsaverage_LR32k",
)

DATA_TOKEN = "MyelinMap_BC"
DATA_LABEL = "T1w/T2w-derived Myelin"

OUT_DIR = "./Figure3_myelin"
TMP_DIR = os.path.join(
    OUT_DIR,
    "tmp",
)

os.makedirs(
    OUT_DIR,
    exist_ok=True,
)

os.makedirs(
    TMP_DIR,
    exist_ok=True,
)

RUN_LOG = os.path.join(
    OUT_DIR,
    "figure3_render_run.log",
)

ERROR_LOG = os.path.join(
    OUT_DIR,
    "figure3_render_error.log",
)


# =========================================================
# Output resolution
# =========================================================
RENDER_DPI = 300
FINAL_DPI = 600


# =========================================================
# Final figure size
# =========================================================
FINAL_WIDTH_MM = 135.0
FIG_HEIGHT_MM = 185.0


# =========================================================
# Surface rendering
# =========================================================
SURFACE_SIZE = (
    800,
    800,
)

BRIGHTNESS = 0.5

ZOOM = 1.24

GAP_PX = 80
MARGIN_PX = 100
FINAL_PADDING_PX = 30

BG_TRANSPARENT = (
    0,
    0,
    0,
    0,
)

BG_WHITE = (
    255,
    255,
    255,
    255,
)


# =========================================================
# Display range
# =========================================================
LOWER_PERCENTILE = 4
UPPER_PERCENTILE = 96


# =========================================================
# Typography
# =========================================================
FONT_FAMILY = "TeX Gyre Heros"

COLUMN_TITLE_PT = 9
ROW_LABEL_PT = 9
PANEL_LETTER_PT = 10

COLORBAR_LABEL_PT = 8
COLORBAR_TICK_PT = 7


# =========================================================
# Final montage geometry
# =========================================================
LEFT_MARGIN = 0.075
RIGHT_MARGIN = 0.975
TOP_MARGIN = 0.925
BOTTOM_MARGIN = 0.020

HSPACE = 0.04
VSPACE = 0.055


# =========================================================
# Fine positioning
# =========================================================

# Cohort heading position.
COHORT_TITLE_PAD = 13

# Panel label position.
PANEL_LETTER_Y = 1.25

# Panel label horizontal positions.
PANEL_A_X = -0.18
PANEL_B_X = -0.08

# Colorbar vertical positions.
COLORBAR_1_Y = 0.71
COLORBAR_2_Y = 0.29


# Cached panels must match the cohort color range.
REUSE_EXISTING_PANELS = False


# =========================================================
# 1. Logging
# =========================================================
def setup_logger():
    """Set up run and error loggers."""
    logger = logging.getLogger("figure3_render_logger")

    logger.setLevel(logging.INFO)

    logger.handlers.clear()

    run_handler = logging.FileHandler(
        RUN_LOG,
        mode="w",
    )

    run_handler.setLevel(logging.INFO)

    run_handler.setFormatter(logging.Formatter("[%(asctime)s] %(message)s"))

    error_handler = logging.FileHandler(
        ERROR_LOG,
        mode="w",
    )

    error_handler.setLevel(logging.WARNING)

    error_handler.setFormatter(
        logging.Formatter("[%(asctime)s] " "[%(levelname)s] " "%(message)s")
    )

    logger.addHandler(run_handler)

    logger.addHandler(error_handler)

    return logger


logger = setup_logger()


def log_info(message):
    """Write an informational message to the run log and stdout."""
    logger.info(message)

    print(
        message,
        flush=True,
    )


def log_warning(message):
    """Write a warning message to the error log and stdout."""
    logger.warning(message)

    print(
        f"[WARN] {message}",
        flush=True,
    )


# =========================================================
# 2. Colormap
# =========================================================
v_tuned_workbench_rgb = [
    (0, 0, 0),
    (102, 0, 51),
    (51, 51, 76),
    (76, 76, 127),
    (127, 127, 204),
    (0, 255, 0),
    (16, 176, 16),
    (255, 255, 0),
    (255, 153, 0),
    (252, 105, 0),
    (255, 0, 0),
]

v_tuned_workbench = [
    (
        r / 255,
        g / 255,
        b / 255,
    )
    for r, g, b in v_tuned_workbench_rgb
]

v_cmap = LinearSegmentedColormap.from_list(
    "tuned_videen",
    v_tuned_workbench,
    N=256,
)


# =========================================================
# 3. Path discovery
# =========================================================
def get_group_base_dir(
    cohort,
    pipeline,
):
    """Return the fsLR32k group-analysis directory."""
    return os.path.join(
        BASE_ROOT,
        cohort["id"],
        pipeline["id"],
        GROUP_DIR_TEMPLATE.format(n=cohort["n"]),
        FS_LR_DIR,
    )


def require_single_match(
    pattern,
    description,
):
    """Return exactly one matching path or raise a clear error."""
    matches = sorted(glob.glob(pattern))

    if len(matches) == 0:
        raise FileNotFoundError(f"No {description} matched:\n" f"  {pattern}")

    if len(matches) > 1:
        raise RuntimeError(
            f"Multiple {description} files matched; "
            f"refusing to guess:\n" + "\n".join(f"  {p}" for p in matches)
        )

    return matches[0]


def discover_group_paths(
    cohort,
    pipeline,
):
    """
    Return the existing group-average CIFTI and very-inflated
    surfaces.

    Group-average myelin files:
      GroupAnalysis_n10.MyelinMap_BC.32k_fs_LR.dscalar.nii
      GroupAnalysis_n20.MyelinMap_BC.32k_fs_LR.dscalar.nii

    Files containing ".All." are not used.
    """
    base_dir = get_group_base_dir(
        cohort,
        pipeline,
    )

    if not os.path.isdir(base_dir):
        raise FileNotFoundError(f"Missing group directory:\n" f"  {base_dir}")

    group_name = GROUP_DIR_TEMPLATE.format(n=cohort["n"])

    cifti_path = os.path.join(
        base_dir,
        (f"{group_name}." f"MyelinMap_BC." f"32k_fs_LR.dscalar.nii"),
    )

    if not os.path.exists(cifti_path):
        raise FileNotFoundError(f"Missing MyelinMap_BC CIFTI:\n" f"  {cifti_path}")

    surf_lh = require_single_match(
        os.path.join(
            base_dir,
            "*.L.very_inflated." "32k_fs_LR.surf.gii",
        ),
        "left very-inflated surface",
    )

    surf_rh = require_single_match(
        os.path.join(
            base_dir,
            "*.R.very_inflated." "32k_fs_LR.surf.gii",
        ),
        "right very-inflated surface",
    )

    return (
        surf_lh,
        surf_rh,
        cifti_path,
    )


# =========================================================
# 4. CIFTI utilities
# =========================================================
def load_cifti_data(
    cifti_path,
):
    """Load a CIFTI dscalar file as a one-dimensional array."""
    img = nib.load(cifti_path)

    data = np.asarray(img.get_fdata()).squeeze()

    if data.ndim != 1:
        raise ValueError(
            f"Expected 1D scalar data, " f"got shape {data.shape} " f"in {cifti_path}"
        )

    return (
        img,
        data,
    )


def split_cifti_to_lr(
    img,
    data,
):
    """Split CIFTI dscalar data into left and right fsLR32k arrays."""
    matrix = img.header.get_index_map(1)

    lh = np.zeros(
        32492,
        dtype=np.float32,
    )

    rh = np.zeros(
        32492,
        dtype=np.float32,
    )

    offset = 0

    for brain_model in matrix.brain_models:

        count = brain_model.index_count

        vals = data[offset : offset + count]

        if brain_model.brain_structure == "CIFTI_STRUCTURE_CORTEX_LEFT":

            lh[np.asarray(brain_model.vertex_indices)] = vals

        elif brain_model.brain_structure == "CIFTI_STRUCTURE_CORTEX_RIGHT":

            rh[np.asarray(brain_model.vertex_indices)] = vals

        offset += count

    return (
        lh,
        rh,
    )


def summarize_array(
    values,
    label,
):
    """Log summary statistics for finite positive values."""
    values = np.asarray(values)

    valid = values[np.isfinite(values) & (values > 0)]

    if valid.size == 0:
        log_warning(f"No valid positive values " f"found for {label}")
        return

    log_info(
        f"{label}: "
        f"n={valid.size}, "
        f"mean={np.mean(valid):.6f}, "
        f"sd={np.std(valid):.6f}, "
        f"min={np.min(valid):.6f}, "
        f"max={np.max(valid):.6f}, "
        f"p{LOWER_PERCENTILE}="
        f"{np.percentile(valid, LOWER_PERCENTILE):.6f}, "
        f"p{UPPER_PERCENTILE}="
        f"{np.percentile(valid, UPPER_PERCENTILE):.6f}"
    )


# =========================================================
# 5. Surface rendering
# =========================================================
def trim_transparent_margin(
    img,
):
    """Trim transparent margins from an RGBA image."""
    bg = Image.new(
        "RGBA",
        img.size,
        BG_TRANSPARENT,
    )

    diff = ImageChops.difference(
        img,
        bg,
    )

    bbox = diff.getbbox()

    if bbox:
        return img.crop(bbox)

    return img


def render_brain(
    side,
    view,
    data,
    surf_path,
    c_min,
    c_max,
    tmp_prefix,
):
    """Render one cortical surface view."""
    plot = Plot(
        surf_path,
        views=view,
        zoom=ZOOM,
        size=SURFACE_SIZE,
        brightness=BRIGHTNESS,
    )

    plot.add_layer(
        data,
        cmap=v_cmap,
        color_range=(
            c_min,
            c_max,
        ),
        cbar=False,
    )

    fig = plot.build()

    tmp_png = os.path.join(
        TMP_DIR,
        (f"{tmp_prefix}_" f"{side}_" f"{view}_" f"{uuid.uuid4().hex}.png"),
    )

    fig.savefig(
        tmp_png,
        bbox_inches="tight",
        pad_inches=0,
        transparent=True,
        dpi=RENDER_DPI,
    )

    plt.close(fig)

    img = Image.open(tmp_png).convert("RGBA")

    os.remove(tmp_png)

    return trim_transparent_margin(img)


def paste_center(
    canvas,
    img,
    col,
    row,
    max_w,
    max_h,
):
    """Paste an image into a centered 2x2 surface-panel position."""
    x = MARGIN_PX + col * (max_w + GAP_PX) + (max_w - img.width) // 2

    y = MARGIN_PX + row * (max_h + GAP_PX) + (max_h - img.height) // 2

    canvas.paste(
        img,
        (
            int(x),
            int(y),
        ),
        img,
    )


def add_white_padding(
    img,
    padding,
):
    """Add uniform white padding around an RGBA image."""
    new_size = (
        img.width + padding * 2,
        img.height + padding * 2,
    )

    bg = Image.new(
        "RGBA",
        new_size,
        BG_WHITE,
    )

    bg.paste(
        img,
        (
            padding,
            padding,
        ),
        img,
    )

    return bg


def build_surface_panel(
    rendered,
):
    """
    Build the 2x2 lateral/medial surface arrangement.

    Top:
        left lateral | right medial

    Bottom:
        left medial  | right lateral
    """
    max_w = max(img.width for img in rendered.values())

    max_h = max(img.height for img in rendered.values())

    canvas_w = max_w * 2 + GAP_PX + MARGIN_PX * 2

    canvas_h = max_h * 2 + GAP_PX + MARGIN_PX * 2

    canvas = Image.new(
        "RGBA",
        (
            int(canvas_w),
            int(canvas_h),
        ),
        BG_TRANSPARENT,
    )

    paste_center(
        canvas,
        rendered["l_lat"],
        0,
        0,
        max_w,
        max_h,
    )

    paste_center(
        canvas,
        rendered["r_med"],
        1,
        0,
        max_w,
        max_h,
    )

    paste_center(
        canvas,
        rendered["l_med"],
        0,
        1,
        max_w,
        max_h,
    )

    paste_center(
        canvas,
        rendered["r_lat"],
        1,
        1,
        max_w,
        max_h,
    )

    bbox = canvas.split()[-1].getbbox()

    if bbox:
        canvas = canvas.crop(bbox)

    return add_white_padding(
        canvas,
        FINAL_PADDING_PX,
    )


def render_pipeline_panel(
    entry,
    c_min,
    c_max,
):
    """Render one cohort/pipeline group-average myelin panel."""
    label = f"{entry['cohort_label']}_" f"{entry['pipeline_label']}"

    log_info(
        f"Rendering {label} | "
        f"{DATA_TOKEN} | "
        f"scale="
        f"{c_min:.4f}-"
        f"{c_max:.4f}"
    )

    rendered = {
        "l_lat": render_brain(
            "L",
            "lateral",
            entry["lh"],
            entry["surf_lh"],
            c_min,
            c_max,
            label,
        ),
        "r_lat": render_brain(
            "R",
            "lateral",
            entry["rh"],
            entry["surf_rh"],
            c_min,
            c_max,
            label,
        ),
        "l_med": render_brain(
            "L",
            "medial",
            entry["lh"],
            entry["surf_lh"],
            c_min,
            c_max,
            label,
        ),
        "r_med": render_brain(
            "R",
            "medial",
            entry["rh"],
            entry["surf_rh"],
            c_min,
            c_max,
            label,
        ),
    }

    return build_surface_panel(rendered)


# =========================================================
# 6. Data collection and cohort-specific color ranges
# =========================================================
def collect_all_data():
    """
    Load the seven available group-average maps and calculate
    a separate display range for each cohort.

    Cohort 1:
        FastSurfer
        LogStrip
        LogHybrid
        FS6

    Cohort 2:
        FastSurfer
        LogStrip
        LogHybrid

    Each cohort uses its own pooled p4-p96 range.
    """
    data_store = {}

    valid_values_by_cohort = {cohort["id"]: [] for cohort in COHORTS}

    log_info("Collecting group-average MyelinMap_BC data")

    for cohort in COHORTS:

        for pipeline in PIPELINES:

            key = (
                cohort["id"],
                pipeline["id"],
            )

            if not AVAILABLE[key]:
                continue

            (
                surf_lh,
                surf_rh,
                cifti_path,
            ) = discover_group_paths(
                cohort,
                pipeline,
            )

            log_info(
                f"Loading "
                f"{cohort['label']} | "
                f"{pipeline['label']} | "
                f"{cifti_path}"
            )

            img, data = load_cifti_data(cifti_path)

            lh, rh = split_cifti_to_lr(
                img,
                data,
            )

            data_store[key] = {
                "cohort_label": cohort["label"],
                "pipeline_label": pipeline["label"],
                "surf_lh": surf_lh,
                "surf_rh": surf_rh,
                "cifti_path": cifti_path,
                "lh": lh,
                "rh": rh,
            }

            valid = data[np.isfinite(data) & (data > 0)]

            if valid.size == 0:
                raise ValueError(f"No valid positive values " f"in {cifti_path}")

            valid_values_by_cohort[cohort["id"]].append(valid)

            summarize_array(
                valid,
                (f"{cohort['label']} | " f"{pipeline['label']} | " f"{DATA_TOKEN}"),
            )

    ranges = {}

    for cohort in COHORTS:

        cohort_id = cohort["id"]

        arrays = valid_values_by_cohort[cohort_id]

        if not arrays:
            raise RuntimeError(f"No valid data loaded for " f"{cohort['label']}")

        pooled = np.concatenate(arrays)

        c_min = float(
            np.percentile(
                pooled,
                LOWER_PERCENTILE,
            )
        )

        c_max = float(
            np.percentile(
                pooled,
                UPPER_PERCENTILE,
            )
        )

        ranges[cohort_id] = (
            c_min,
            c_max,
        )

        log_info(
            f"Common range within "
            f"{cohort['label']}: "
            f"p{LOWER_PERCENTILE}="
            f"{c_min:.6f}, "
            f"p{UPPER_PERCENTILE}="
            f"{c_max:.6f}, "
            f"pooled_n="
            f"{pooled.size}"
        )

    return (
        data_store,
        ranges,
    )


# =========================================================
# 7. Existing panel reuse
# =========================================================
def get_panel_path(
    cohort,
    pipeline,
    c_min,
    c_max,
):
    """
    Return the exact panel filename used by this script.

    The filename includes the cohort-specific p4-p96 display range.
    """
    panel_name = (
        f"Figure3_panel_"
        f"{cohort['id']}_"
        f"{pipeline['label']}_"
        f"{c_min:.2f}_"
        f"{c_max:.2f}.png"
    )

    return os.path.join(
        OUT_DIR,
        panel_name,
    )


def load_or_render_panel(
    cohort,
    pipeline,
    entry,
    c_min,
    c_max,
):
    """
    Render a cortical panel from the group-average CIFTI.

    The optional cache is controlled by REUSE_EXISTING_PANELS.
    """
    panel_path = get_panel_path(
        cohort,
        pipeline,
        c_min,
        c_max,
    )

    if REUSE_EXISTING_PANELS and os.path.exists(panel_path):
        log_info(f"Reusing existing panel: " f"{panel_path}")

        with Image.open(panel_path) as img:
            return img.convert("RGBA").copy()

    panel_img = render_pipeline_panel(
        entry,
        c_min,
        c_max,
    )

    panel_img.save(
        panel_path,
        dpi=(
            RENDER_DPI,
            RENDER_DPI,
        ),
    )

    log_info(f"Saved panel: " f"{panel_path}")

    return panel_img


# =========================================================
# 8. Final Figure 3 assembly
# =========================================================
def pil_to_array(
    img,
):
    """Convert a PIL RGBA image to an array for matplotlib."""
    return np.asarray(img.convert("RGBA"))


def assemble_figure(
    panel_images,
    ranges,
):
    """
    Assemble Figure 3.

    Rows:
        FastSurfer
        LogStrip
        LogHybrid
        FS6

    Columns:
        Cohort 1
        Cohort 2

    Cohort-specific color ranges are used.

    The unavailable FS6 x Cohort 2 cell contains the two
    cohort-specific horizontal color bars.
    """
    width_in = FINAL_WIDTH_MM / 25.4

    height_in = FIG_HEIGHT_MM / 25.4

    fig = plt.figure(
        figsize=(
            width_in,
            height_in,
        ),
        dpi=FINAL_DPI,
    )

    gs = fig.add_gridspec(
        nrows=4,
        ncols=2,
        left=LEFT_MARGIN,
        right=RIGHT_MARGIN,
        top=TOP_MARGIN,
        bottom=BOTTOM_MARGIN,
        wspace=HSPACE,
        hspace=VSPACE,
    )

    title_fp = FontProperties(
        family=FONT_FAMILY,
        weight="bold",
        size=COLUMN_TITLE_PT,
    )

    row_fp = FontProperties(
        family=FONT_FAMILY,
        weight="bold",
        size=ROW_LABEL_PT,
    )

    letter_fp = FontProperties(
        family=FONT_FAMILY,
        weight="bold",
        size=PANEL_LETTER_PT,
    )

    cbar_label_fp = FontProperties(
        family=FONT_FAMILY,
        weight="normal",
        size=COLORBAR_LABEL_PT,
    )

    cbar_tick_fp = FontProperties(
        family=FONT_FAMILY,
        weight="normal",
        size=COLORBAR_TICK_PT,
    )

    axes = {}

    # -----------------------------------------------------
    # Surface panels
    # -----------------------------------------------------
    for row, pipeline in enumerate(PIPELINES):

        for col, cohort in enumerate(COHORTS):

            ax = fig.add_subplot(
                gs[
                    row,
                    col,
                ]
            )

            axes[
                (
                    row,
                    col,
                )
            ] = ax

            ax.set_axis_off()

            key = (
                cohort["id"],
                pipeline["id"],
            )

            if AVAILABLE[key]:

                ax.imshow(pil_to_array(panel_images[key]))

                ax.set_aspect("equal")

    # -----------------------------------------------------
    # Column headings
    # -----------------------------------------------------
    axes[(0, 0)].set_title(
        "Cohort 1 (n = 10)",
        fontproperties=title_fp,
        pad=COHORT_TITLE_PAD,
    )

    axes[(0, 1)].set_title(
        "Cohort 2 (n = 20)",
        fontproperties=title_fp,
        pad=COHORT_TITLE_PAD,
    )

    # -----------------------------------------------------
    # Row headings
    # -----------------------------------------------------
    for row, pipeline in enumerate(PIPELINES):

        axes[(row, 0)].text(
            -0.08,
            0.5,
            pipeline["label"],
            transform=axes[(row, 0)].transAxes,
            rotation=90,
            va="center",
            ha="right",
            fontproperties=row_fp,
        )

    # -----------------------------------------------------
    # Panel letters
    # -----------------------------------------------------
    # A/B are moved further upward than the cohort headings.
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

    # -----------------------------------------------------
    # Two cohort-specific color bars
    # -----------------------------------------------------
    empty_ax = axes[(3, 1)]

    empty_ax.set_axis_off()

    bbox = empty_ax.get_position()

    cbar_width = bbox.width * 0.78

    cbar_height = bbox.height * 0.065

    cbar_left = bbox.x0 + (bbox.width - cbar_width) / 2

    # Position the two color bars within the empty
    # FS6 x Cohort 2 region.
    colorbar_specs = [
        (
            "Cohort 1",
            "Cohort1",
            bbox.y0 + bbox.height * COLORBAR_1_Y,
        ),
        (
            "Cohort 2",
            "Cohort2",
            bbox.y0 + bbox.height * COLORBAR_2_Y,
        ),
    ]

    for (
        label,
        cohort_id,
        cbar_bottom,
    ) in colorbar_specs:

        c_min, c_max = ranges[cohort_id]

        cax = fig.add_axes(
            [
                cbar_left,
                cbar_bottom,
                cbar_width,
                cbar_height,
            ]
        )

        norm = Normalize(
            vmin=c_min,
            vmax=c_max,
        )

        sm = ScalarMappable(
            norm=norm,
            cmap=v_cmap,
        )

        sm.set_array([])

        cbar = fig.colorbar(
            sm,
            cax=cax,
            orientation="horizontal",
        )

        cbar.set_label(
            (f"{label}  " f"{DATA_LABEL}"),
            fontproperties=cbar_label_fp,
            labelpad=2,
        )

        ticks = np.linspace(
            c_min,
            c_max,
            5,
        )

        cbar.set_ticks(ticks)

        cbar.set_ticklabels([f"{x:.2f}" for x in ticks])

        for tick in cbar.ax.get_xticklabels():

            tick.set_fontproperties(cbar_tick_fp)

    # -----------------------------------------------------
    # Save final figure
    # -----------------------------------------------------
    out_png = os.path.join(
        OUT_DIR,
        ("Figure3_Myelin_" "CohortSpecificRanges.png"),
    )

    out_pdf = os.path.join(
        OUT_DIR,
        ("Figure3_Myelin_" "CohortSpecificRanges.pdf"),
    )

    fig.savefig(
        out_png,
        dpi=FINAL_DPI,
        facecolor="white",
        bbox_inches=None,
        pad_inches=0,
    )

    fig.savefig(
        out_pdf,
        facecolor="white",
        bbox_inches=None,
        pad_inches=0,
    )

    plt.close(fig)

    log_info(f"Saved final PNG: " f"{out_png}")

    log_info(f"Saved final PDF: " f"{out_pdf}")


# =========================================================
# 9. Main procedure
# =========================================================
def main():
    """
    Render and assemble Figure 3 from existing group-average
    files.

    Render cortical panels and assemble the cohort comparison.
    """
    log_info("Started Figure 3 myelin rendering")

    log_info("No subject-level averaging will be performed.")

    log_info(f"Reuse existing panels: " f"{REUSE_EXISTING_PANELS}")

    log_info(f"Intermediate cortical render DPI: " f"{RENDER_DPI}")

    log_info(f"Final Figure 3 DPI: " f"{FINAL_DPI}")

    log_info(
        f"Final Figure 3 size: " f"{FINAL_WIDTH_MM:.1f} x " f"{FIG_HEIGHT_MM:.1f} mm"
    )

    log_info(f"Surface zoom: " f"{ZOOM:.2f}")

    log_info(
        "Expected roots: "
        "/mnt/data/Cohort1/<pipeline>/GroupAnalysis_n10 "
        "and "
        "/mnt/data/Cohort2/<pipeline>/GroupAnalysis_n20"
    )

    # Determine cohort-specific p4-p96 display ranges from the CIFTI data.
    data_store, ranges = collect_all_data()

    panel_images = {}

    for cohort in COHORTS:

        c_min, c_max = ranges[cohort["id"]]

        for pipeline in PIPELINES:

            key = (
                cohort["id"],
                pipeline["id"],
            )

            if not AVAILABLE[key]:
                continue

            panel_images[key] = load_or_render_panel(
                cohort,
                pipeline,
                data_store[key],
                c_min,
                c_max,
            )

    assemble_figure(
        panel_images,
        ranges,
    )

    log_info("Finished Figure 3 myelin rendering")

    print("\n[Completed] " "Figure 3 generated successfully.")

    print(f"Output directory: " f"{OUT_DIR}")

    print(f"Run log: " f"{RUN_LOG}")

    print(f"Error log: " f"{ERROR_LOG}")

    print(f"Final size: " f"{FINAL_WIDTH_MM:.1f} x " f"{FIG_HEIGHT_MM:.1f} mm")

    for cohort in COHORTS:

        c_min, c_max = ranges[cohort["id"]]

        print(f"{cohort['label']} " f"color range: " f"{c_min:.6f} - " f"{c_max:.6f}")


if __name__ == "__main__":
    main()
