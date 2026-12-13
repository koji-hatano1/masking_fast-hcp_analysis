#!/usr/bin/env python3
# Overlay pial surfaces on ACPC-aligned T1w images for Supplementary Figure S2.
# Panel indices refer to the original order of the participant list.
# Horizontal/vertical shifts: axial x/y, coronal x/z, sagittal y/z.

from pathlib import Path

import numpy as np
import nibabel as nib
from nibabel.freesurfer.io import read_geometry

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import matplotlib.patheffects as pe

# ==========================================================================================
# TYPOGRAPHY
# ==========================================================================================

plt.rcParams.update(
    {
        "font.family": "TeX Gyre Heros",
        "font.size": 8,
        "axes.titlesize": 8,
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "axes.linewidth": 0.4,
        "grid.linewidth": 0.4,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)


# ==========================================================================================
# PHYSICAL UNITS / FINAL OUTPUT
# ==========================================================================================

MM = 1.0 / 25.4

FINAL_WIDTH_MM = 190.0

DPI = 600

# Line width in points, independent of zoom.
SURFACE_LINEWIDTH = 0.8

# Major panel labels: A / B / C
ROW_PANEL_LABEL_FONTSIZE = 10.0
ROW_PANEL_LABEL_FONTWEIGHT = "bold"

# Anatomical category titles
ROW_TITLE_FONTSIZE = 9.0
ROW_TITLE_FONTWEIGHT = "bold"

# Numbers shown inside the panels of the final 9-panel figure
PANEL_NUMBER_FONTSIZE = 8.0
PANEL_NUMBER_FONTWEIGHT = "normal"
PANEL_NUMBER_STROKE = 1.2

T1_DISPLAY_DARKEN = 1.50


# ==========================================================================================
# OUTPUT SELECTION
# ==========================================================================================

RENDER_INDIVIDUAL_PANELS = 1

ASSEMBLE_THREE_PANEL_ROWS = 0

ASSEMBLE_NINE_PANEL_FIGURE = 1


# ==========================================================================================
# PATHS
# ==========================================================================================

COHORT2_ROOT = Path("/mnt/data/Cohort2")

FIGURE2_OUTDIR = Path.cwd() / "SupplementaryFigureS2_Cohort2"

INDIVIDUAL_OUTDIR = FIGURE2_OUTDIR / "individual"

INDIVIDUAL_OUTDIR.mkdir(parents=True, exist_ok=True)


# ==========================================================================================
# PANEL SETTINGS
# ==========================================================================================

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from subject_ids import load_subjects

PANEL_SUBJECTS = load_subjects("C2")

PANELS = {
    # --------------------------------------------------------------------------------------
    # A: Venous sinus
    # --------------------------------------------------------------------------------------
    "A1": {
        "category": "Venous sinus",
        "subject": PANEL_SUBJECTS[12],
        "axis": "z",
        "slice_mm": 16.0,
        "zoom": 3.2,
        "shift_x": 1.0,
        "shift_y": -65.0,
        "shift_z": 0.0,
        "surfaces": [
            "FastSurfer",
            "LogStrip",
            "LogHybrid",
        ],
    },
    "A2": {
        "category": "Venous sinus",
        "subject": PANEL_SUBJECTS[10],
        "axis": "x",
        "slice_mm": -2.0,
        "zoom": 2.5,
        "shift_x": 0.0,
        "shift_y": -21.0,
        "shift_z": 35.0,
        "surfaces": [
            "FastSurfer",
            "LogStrip",
            "LogHybrid",
        ],
    },
    "A3": {
        "category": "Venous sinus",
        "subject": PANEL_SUBJECTS[1],
        "axis": "x",
        "slice_mm": -5.0,
        "zoom": 2.65,
        "shift_x": 0.0,
        "shift_y": -66.0,
        "shift_z": -5.0,
        "surfaces": [
            "FastSurfer",
            "LogStrip",
            "LogHybrid",
        ],
    },
    # --------------------------------------------------------------------------------------
    # B: Dura
    # --------------------------------------------------------------------------------------
    "B1": {
        "category": "Dura",
        "subject": PANEL_SUBJECTS[14],
        "axis": "y",
        "slice_mm": -58.0,
        "zoom": 2.5,
        "shift_x": -24.0,
        "shift_y": 0.0,
        "shift_z": 32.0,
        "surfaces": [
            "FastSurfer",
            "LogStrip",
            "LogHybrid",
        ],
    },
    "B2": {
        "category": "Dura",
        "subject": PANEL_SUBJECTS[8],
        "axis": "y",
        "slice_mm": -34.0,
        "zoom": 2.5,
        "shift_x": -19.0,
        "shift_y": 0.0,
        "shift_z": 42.0,
        "surfaces": [
            "FastSurfer",
            "LogStrip",
            "LogHybrid",
        ],
    },
    "B3": {
        "category": "Dura",
        "subject": PANEL_SUBJECTS[7],
        "axis": "x",
        "slice_mm": 26.0,
        "zoom": 2.5,
        "shift_x": 0.0,
        "shift_y": 21.0,
        "shift_z": 32.0,
        "surfaces": [
            "FastSurfer",
            "LogStrip",
            "LogHybrid",
        ],
    },
    # --------------------------------------------------------------------------------------
    # C: Orbitofrontal cortex
    # --------------------------------------------------------------------------------------
    "C1": {
        "category": "Orbitofrontal cortex",
        "subject": PANEL_SUBJECTS[13],
        "axis": "x",
        "slice_mm": 8.0,
        "zoom": 4.5,
        "shift_x": 0.0,
        "shift_y": 68.0,
        "shift_z": -42.0,
        "surfaces": [
            "FastSurfer",
            "LogStrip",
            "LogHybrid",
        ],
    },
    "C2": {
        "category": "Orbitofrontal cortex",
        "subject": PANEL_SUBJECTS[3],
        "axis": "x",
        "slice_mm": -27.0,
        "zoom": 4.5,
        "shift_x": 0.0,
        "shift_y": 71.0,
        "shift_z": -36.0,
        "surfaces": [
            "FastSurfer",
            "LogStrip",
            "LogHybrid",
        ],
    },
    "C3": {
        "category": "Orbitofrontal cortex",
        "subject": PANEL_SUBJECTS[16],
        "axis": "x",
        "slice_mm": 5.0,
        "zoom": 4.5,
        "shift_x": 0.0,
        "shift_y": 53.0,
        "shift_z": -41.0,
        "surfaces": [
            "FastSurfer",
            "LogStrip",
            "LogHybrid",
        ],
    },
}


# ==========================================================================================
# ROW DEFINITIONS
# ==========================================================================================

ROWS = {
    "A": {
        "file_key": "VenousSinus",
        "title": "Venous sinus",
        "panels": [
            "A1",
            "A2",
            "A3",
        ],
    },
    "B": {
        "file_key": "Dura",
        "title": "Dura",
        "panels": [
            "B1",
            "B2",
            "B3",
        ],
    },
    "C": {
        "file_key": "OFC",
        "title": "Orbitofrontal cortex",
        "panels": [
            "C1",
            "C2",
            "C3",
        ],
    },
}


# ==========================================================================================
# SURFACE SETS
# ==========================================================================================

SURFACE_SETS = {
    "FastSurfer": {
        "root": (COHORT2_ROOT / "FastSurfer"),
        "color": "red",
        "alpha": 1.0,
        "zorder": 10,
    },
    "LogStrip": {
        "root": (COHORT2_ROOT / "LogStrip"),
        "color": "cyan",
        "alpha": 1.0,
        "zorder": 11,
    },
    "LogHybrid": {
        "root": (COHORT2_ROOT / "LogHybrid"),
        "color": "blue",
        "alpha": 1.0,
        "zorder": 12,
    },
}


# ==========================================================================================
# PHYSICAL FIGURE DIMENSIONS
# ==========================================================================================

THREE_PANEL_WIDTH_MM = FINAL_WIDTH_MM
THREE_PANEL_HEIGHT_MM = 64.0

NINE_PANEL_WIDTH_MM = FINAL_WIDTH_MM
NINE_PANEL_HEIGHT_MM = 205.0

INDIVIDUAL_PANEL_SIZE_MM = 60.0


# ==========================================================================================
# LAYOUT
# ==========================================================================================

INDIVIDUAL_MARGIN = 0.0


# ------------------------------------------------------------------------------------------
# Three-panel row
# ------------------------------------------------------------------------------------------

ROW_LEFT = 0.015
ROW_RIGHT = 0.985

ROW_BOTTOM = 0.015
ROW_TOP = 0.845

ROW_WSPACE = 0.020

ROW_TITLE_Y = 0.955


# ------------------------------------------------------------------------------------------
# Nine-panel
# ------------------------------------------------------------------------------------------

NINE_LEFT = 0.015
NINE_RIGHT = 0.985

NINE_BOTTOM = 0.010
NINE_TOP = 0.960

NINE_WSPACE = 0.020

# Enough inter-row space for the heading.
NINE_HSPACE = 0.145

# Put the heading immediately above its own row.
NINE_ROW_TITLE_OFFSET = 0.010


# ==========================================================================================
# BASIC I/O
# ==========================================================================================


def load_nifti(path):

    img = nib.load(str(path))

    data = img.get_fdata()

    return (img, data)


def find_t1w(subject_dir):

    t1w_dir = subject_dir / "T1w"

    candidates = [
        t1w_dir / "T1w_acpc_dc_restore.nii.gz",
        t1w_dir / "T1w_acpc_dc.nii.gz",
        t1w_dir / "T1w_acpc.nii.gz",
    ]

    for path in candidates:

        if path.exists():

            return path

    raise FileNotFoundError(
        "T1w ACPC image not found. Checked:\n  "
        + "\n  ".join(str(p) for p in candidates)
    )


# ==========================================================================================
# SLICE HANDLING
# ==========================================================================================


def mm_to_voxel_index(affine, axis, slice_mm):

    if axis == "x":

        xyz_mm = [
            slice_mm,
            0.0,
            0.0,
        ]

    elif axis == "y":

        xyz_mm = [
            0.0,
            slice_mm,
            0.0,
        ]

    elif axis == "z":

        xyz_mm = [
            0.0,
            0.0,
            slice_mm,
        ]

    else:

        raise ValueError("axis must be 'x', 'y', or 'z'.")

    xyz_vox = np.linalg.inv(affine).dot(
        [
            xyz_mm[0],
            xyz_mm[1],
            xyz_mm[2],
            1.0,
        ]
    )[:3]

    if axis == "x":

        return int(round(xyz_vox[0]))

    if axis == "y":

        return int(round(xyz_vox[1]))

    return int(round(xyz_vox[2]))


def get_slice(data, axis, index):

    if axis == "x":

        if index < 0 or index >= data.shape[0]:

            raise IndexError(f"x slice index must be " f"0-{data.shape[0] - 1}")

        return data[index, :, :].T

    if axis == "y":

        if index < 0 or index >= data.shape[1]:

            raise IndexError(f"y slice index must be " f"0-{data.shape[1] - 1}")

        return data[:, index, :].T

    if axis == "z":

        if index < 0 or index >= data.shape[2]:

            raise IndexError(f"z slice index must be " f"0-{data.shape[2] - 1}")

        return data[:, :, index].T

    raise ValueError("axis must be 'x', 'y', or 'z'.")


# ==========================================================================================
# PANEL DATA
# ==========================================================================================


def prepare_panel_data(panel_name, cfg):

    subject = cfg["subject"]

    axis = cfg["axis"]

    slice_mm = cfg["slice_mm"]

    if axis not in [
        "x",
        "y",
        "z",
    ]:

        raise ValueError(f"Panel {panel_name}: " "axis must be x, y, or z.")

    subject_dir = COHORT2_ROOT / "LogHybrid" / subject

    t1_file = find_t1w(subject_dir)

    t1_img, t1_data = load_nifti(t1_file)

    slice_index = mm_to_voxel_index(
        t1_img.affine,
        axis,
        slice_mm,
    )

    t1_slice = get_slice(
        t1_data,
        axis,
        slice_index,
    )

    positive = t1_slice[t1_slice > 0]

    if positive.size == 0:

        raise ValueError(
            f"Panel {panel_name}: " "selected T1w slice contains no positive voxels."
        )

    vmin = np.percentile(
        positive,
        1.0,
    )

    vmax = (
        np.percentile(
            positive,
            99.0,
        )
        * T1_DISPLAY_DARKEN
    )

    return {
        "panel_name": panel_name,
        "category": (cfg["category"]),
        "subject": subject,
        "axis": axis,
        "slice_mm": (float(slice_mm)),
        "slice_index": slice_index,
        "zoom": float(
            cfg.get(
                "zoom",
                1.0,
            )
        ),
        "shift_x": float(
            cfg.get(
                "shift_x",
                0.0,
            )
        ),
        "shift_y": float(
            cfg.get(
                "shift_y",
                0.0,
            )
        ),
        "shift_z": float(
            cfg.get(
                "shift_z",
                0.0,
            )
        ),
        "surfaces": (cfg.get("surfaces", [])),
        "t1_img": t1_img,
        "t1_slice": t1_slice,
        "vmin": vmin,
        "vmax": vmax,
    }


# ==========================================================================================
# VIEWPORT
# ==========================================================================================


def calculate_viewport(
    image_shape, zoom, shift_horizontal, shift_vertical, display_aspect
):

    if zoom <= 0:

        raise ValueError("zoom must be greater than zero.")

    image_height = float(image_shape[0])

    image_width = float(image_shape[1])

    center_x = (image_width - 1.0) / 2.0 + shift_horizontal

    center_y = (image_height - 1.0) / 2.0 + shift_vertical

    image_aspect = image_width / image_height

    if image_aspect >= display_aspect:

        base_height = image_height

        base_width = base_height * display_aspect

    else:

        base_width = image_width

        base_height = base_width / display_aspect

    view_width = base_width / zoom

    view_height = base_height / zoom

    x_min = center_x - view_width / 2.0

    x_max = center_x + view_width / 2.0

    y_min = center_y - view_height / 2.0

    y_max = center_y + view_height / 2.0

    return (
        (
            x_min,
            x_max,
        ),
        (
            y_min,
            y_max,
        ),
    )


def get_inplane_shifts(panel_data):

    axis = panel_data["axis"]

    shift_x = panel_data["shift_x"]

    shift_y = panel_data["shift_y"]

    shift_z = panel_data["shift_z"]

    if axis == "x":

        return (
            shift_y,
            shift_z,
        )

    if axis == "y":

        return (
            shift_x,
            shift_z,
        )

    if axis == "z":

        return (
            shift_x,
            shift_y,
        )

    raise ValueError("axis must be 'x', 'y', or 'z'.")


def apply_viewport(ax, panel_data):

    shift_horizontal, shift_vertical = get_inplane_shifts(panel_data)

    xlim, ylim = calculate_viewport(
        image_shape=panel_data["t1_slice"].shape,
        zoom=panel_data["zoom"],
        shift_horizontal=shift_horizontal,
        shift_vertical=shift_vertical,
        display_aspect=1.0,
    )

    ax.set_aspect(
        "equal",
        adjustable="box",
    )

    ax.set_autoscale_on(False)

    ax.set_xlim(xlim)

    ax.set_ylim(ylim)

    ax.set_xticks([])

    ax.set_yticks([])

    for spine in ax.spines.values():

        spine.set_visible(False)

    print(
        f"  {panel_data['panel_name']} viewport: "
        f"zoom={panel_data['zoom']:.2f}, "
        f"H/V shift="
        f"{shift_horizontal:+.1f}/"
        f"{shift_vertical:+.1f}, "
        f"xlim={xlim[0]:.1f}..{xlim[1]:.1f}, "
        f"ylim={ylim[0]:.1f}..{ylim[1]:.1f}"
    )


# ==========================================================================================
# SURFACE PATH HANDLING
# ==========================================================================================


def resolve_surface_subject_dir(root, subject):

    root = Path(root)

    candidates = [
        root / subject,
        root / subject / "T1w" / subject,
        root / subject / subject,
    ]

    for candidate in candidates:

        if (candidate / "surf").is_dir() and (candidate / "mri").is_dir():

            return candidate

    raise FileNotFoundError(
        "Could not locate FreeSurfer subject directory.\n"
        "Checked:\n  " + "\n  ".join(str(p) for p in candidates)
    )


def find_orig_mgz(fs_subject_dir):

    candidates = [
        fs_subject_dir / "mri" / "orig.mgz",
        fs_subject_dir / "mri" / "orig" / "001.mgz",
        fs_subject_dir / "mri" / "T1.mgz",
    ]

    for path in candidates:

        if path.exists():

            return path

    raise FileNotFoundError(
        "Could not find orig.mgz/T1.mgz. Checked:\n  "
        + "\n  ".join(str(p) for p in candidates)
    )


# ==========================================================================================
# SURFACE COORDINATE CONVERSION
# ==========================================================================================


def surface_vertices_to_t1_voxels(vertices_tkras, orig_mgz, t1_img):

    orig_img = nib.load(str(orig_mgz))

    vox2ras = orig_img.header.get_vox2ras()

    vox2ras_tkr = orig_img.header.get_vox2ras_tkr()

    tkras_to_scanner_ras = vox2ras @ np.linalg.inv(vox2ras_tkr)

    scanner_ras_to_t1_vox = np.linalg.inv(t1_img.affine)

    transform = scanner_ras_to_t1_vox @ tkras_to_scanner_ras

    vertices_h = np.column_stack(
        [
            vertices_tkras,
            np.ones(len(vertices_tkras)),
        ]
    )

    vertices_vox = (transform @ vertices_h.T).T[:, :3]

    return vertices_vox


# ==========================================================================================
# TRIANGLE / SLICE INTERSECTION
# ==========================================================================================


def triangle_plane_segments(vertices_vox, faces, axis, plane_value, tolerance=1e-8):

    axis_index = {
        "x": 0,
        "y": 1,
        "z": 2,
    }[axis]

    segments = []

    edges = [
        (0, 1),
        (1, 2),
        (2, 0),
    ]

    for face in faces:

        tri = vertices_vox[face]

        d = tri[:, axis_index] - plane_value

        if np.all(d > tolerance) or np.all(d < -tolerance):

            continue

        points = []

        for i0, i1 in edges:

            p0 = tri[i0]

            p1 = tri[i1]

            d0 = d[i0]

            d1 = d[i1]

            if abs(d0) <= tolerance:

                points.append(p0)

            if (d0 < -tolerance and d1 > tolerance) or (
                d0 > tolerance and d1 < -tolerance
            ):

                t = -d0 / (d1 - d0)

                point = p0 + t * (p1 - p0)

                points.append(point)

        if len(points) < 2:

            continue

        unique_points = []

        for point in points:

            duplicate = False

            for existing in unique_points:

                if np.linalg.norm(point - existing) < 1e-6:

                    duplicate = True
                    break

            if not duplicate:

                unique_points.append(point)

        if len(unique_points) < 2:

            continue

        p0 = unique_points[0]

        p1 = unique_points[1]

        if axis == "x":

            segment = np.array(
                [
                    [
                        p0[1],
                        p0[2],
                    ],
                    [
                        p1[1],
                        p1[2],
                    ],
                ]
            )

        elif axis == "y":

            segment = np.array(
                [
                    [
                        p0[0],
                        p0[2],
                    ],
                    [
                        p1[0],
                        p1[2],
                    ],
                ]
            )

        else:

            segment = np.array(
                [
                    [
                        p0[0],
                        p0[1],
                    ],
                    [
                        p1[0],
                        p1[1],
                    ],
                ]
            )

        segments.append(segment)

    return segments


# ==========================================================================================
# SURFACE LOADING
# ==========================================================================================


def load_surface_segments(surface_name, subject, axis, slice_index, t1_img):

    if surface_name not in SURFACE_SETS:

        raise KeyError(f"Unknown surface set: " f"{surface_name}")

    surface_cfg = SURFACE_SETS[surface_name]

    root = surface_cfg["root"]

    fs_subject_dir = resolve_surface_subject_dir(root, subject)

    orig_mgz = find_orig_mgz(fs_subject_dir)

    all_segments = []

    for hemi in [
        "lh",
        "rh",
    ]:

        pial_file = fs_subject_dir / "surf" / f"{hemi}.pial"

        if not pial_file.exists():

            raise FileNotFoundError(f"Missing pial surface:\n" f"{pial_file}")

        vertices_tkras, faces = read_geometry(str(pial_file))

        vertices_vox = surface_vertices_to_t1_voxels(vertices_tkras, orig_mgz, t1_img)

        segments = triangle_plane_segments(
            vertices_vox=vertices_vox,
            faces=faces,
            axis=axis,
            plane_value=float(slice_index),
        )

        all_segments.extend(segments)

    return all_segments


# ==========================================================================================
# DRAWING
# ==========================================================================================


def draw_background(ax, panel_data):

    ax.set_facecolor("black")

    ax.imshow(
        panel_data["t1_slice"],
        cmap="gray",
        origin="lower",
        vmin=panel_data["vmin"],
        vmax=panel_data["vmax"],
        interpolation="nearest",
    )


def draw_surface_panel(ax, panel_data):

    draw_background(ax, panel_data)

    subject = panel_data["subject"]

    axis = panel_data["axis"]

    slice_index = panel_data["slice_index"]

    t1_img = panel_data["t1_img"]

    for surface_name in panel_data["surfaces"]:

        cfg = SURFACE_SETS[surface_name]

        segments = load_surface_segments(
            surface_name=surface_name,
            subject=subject,
            axis=axis,
            slice_index=slice_index,
            t1_img=t1_img,
        )

        for segment in segments:

            ax.plot(
                segment[:, 0],
                segment[:, 1],
                color=cfg["color"],
                linewidth=SURFACE_LINEWIDTH,
                alpha=cfg["alpha"],
                zorder=cfg["zorder"],
                solid_capstyle="round",
            )

    apply_viewport(ax, panel_data)


# ==========================================================================================
# OUTPUT NAMES
# ==========================================================================================


def coordinate_tag_from_cfg(cfg):

    axis = cfg["axis"].upper()

    value = float(cfg["slice_mm"])

    if value >= 0:

        value_text = f"p{abs(value):g}"

    else:

        value_text = f"m{abs(value):g}"

    return f"{axis}{value_text}"


def individual_panel_path(panel_name):

    cfg = PANELS[panel_name]

    subject = cfg["subject"]

    coordinate_tag = coordinate_tag_from_cfg(cfg)

    return INDIVIDUAL_OUTDIR / (
        f"SupplementaryFigureS2_{panel_name}" f"_sub{subject}" f"_{coordinate_tag}.png"
    )


# ==========================================================================================
# INDIVIDUAL PANEL RENDERING
# ==========================================================================================


def render_individual_panel(panel_name):

    cfg = PANELS[panel_name]

    panel_data = prepare_panel_data(panel_name, cfg)

    fig = plt.figure(
        figsize=(
            INDIVIDUAL_PANEL_SIZE_MM * MM,
            INDIVIDUAL_PANEL_SIZE_MM * MM,
        ),
        facecolor="white",
    )

    ax = fig.add_axes(
        [
            INDIVIDUAL_MARGIN,
            INDIVIDUAL_MARGIN,
            1.0 - 2.0 * INDIVIDUAL_MARGIN,
            1.0 - 2.0 * INDIVIDUAL_MARGIN,
        ]
    )

    draw_surface_panel(ax, panel_data)

    out_png = individual_panel_path(panel_name)

    fig.savefig(
        out_png,
        dpi=DPI,
        facecolor="white",
        edgecolor="none",
    )

    plt.close(fig)

    print(f"Saved individual panel: " f"{out_png}")


# ==========================================================================================
# PNG ASSEMBLY
# ==========================================================================================


def load_individual_png(panel_name):

    path = individual_panel_path(panel_name)

    if not path.exists():

        raise FileNotFoundError("Missing individual panel PNG:\n" f"{path}")

    return mpimg.imread(path)


def draw_png_panel(ax, panel_name):

    image = load_individual_png(panel_name)

    ax.imshow(
        image,
        interpolation="nearest",
    )

    ax.set_axis_off()

    ax.set_box_aspect(1.0)


# ==========================================================================================
# THREE-PANEL ROW
# ==========================================================================================


def assemble_three_panel_row(row_letter):

    row_cfg = ROWS[row_letter]

    fig, axes = plt.subplots(
        1,
        3,
        figsize=(
            THREE_PANEL_WIDTH_MM * MM,
            THREE_PANEL_HEIGHT_MM * MM,
        ),
        facecolor="white",
    )

    plt.subplots_adjust(
        left=ROW_LEFT,
        right=ROW_RIGHT,
        bottom=ROW_BOTTOM,
        top=ROW_TOP,
        wspace=ROW_WSPACE,
    )

    for ax, panel_name in zip(
        axes,
        row_cfg["panels"],
    ):

        draw_png_panel(ax, panel_name)

    # Major panel label at the left.
    fig.text(
        ROW_LEFT,
        ROW_TITLE_Y,
        row_letter,
        ha="left",
        va="top",
        fontsize=ROW_PANEL_LABEL_FONTSIZE,
        fontweight=ROW_PANEL_LABEL_FONTWEIGHT,
        color="black",
    )

    # Anatomical category centered over the complete row.
    fig.text(
        0.5,
        ROW_TITLE_Y,
        row_cfg["title"],
        ha="center",
        va="top",
        fontsize=ROW_TITLE_FONTSIZE,
        fontweight=ROW_TITLE_FONTWEIGHT,
        color="black",
    )

    out_png = FIGURE2_OUTDIR / (
        f"SupplementaryFigureS2_" f"{row_cfg['file_key']}" f"_3panel.png"
    )

    fig.savefig(
        out_png,
        dpi=DPI,
        facecolor="white",
        edgecolor="none",
    )

    plt.close(fig)

    print(f"Saved 3-panel row: " f"{out_png}")


# ==========================================================================================
# NINE-PANEL FIGURE
# ==========================================================================================


def assemble_nine_panel_figure():

    fig, axes = plt.subplots(
        3,
        3,
        figsize=(
            NINE_PANEL_WIDTH_MM * MM,
            NINE_PANEL_HEIGHT_MM * MM,
        ),
        facecolor="white",
    )

    plt.subplots_adjust(
        left=NINE_LEFT,
        right=NINE_RIGHT,
        bottom=NINE_BOTTOM,
        top=NINE_TOP,
        wspace=NINE_WSPACE,
        hspace=NINE_HSPACE,
    )

    row_letters = [
        "A",
        "B",
        "C",
    ]

    for row_index, row_letter in enumerate(row_letters):

        row_cfg = ROWS[row_letter]

        for column_index, panel_name in enumerate(row_cfg["panels"]):

            ax = axes[row_index, column_index]

            draw_png_panel(ax, panel_name)

            ax.text(
                0.02,
                0.98,
                str(column_index + 1),
                transform=ax.transAxes,
                ha="left",
                va="top",
                fontsize=PANEL_NUMBER_FONTSIZE,
                fontweight=PANEL_NUMBER_FONTWEIGHT,
                color="white",
                path_effects=[
                    pe.withStroke(
                        linewidth=PANEL_NUMBER_STROKE,
                        foreground="black",
                    )
                ],
                zorder=100,
            )

        left_ax = axes[row_index, 0]

        middle_ax = axes[row_index, 1]

        row_top = left_ax.get_position().y1

        # Major panel label A/B/C:
        # left aligned with the image row.
        fig.text(
            NINE_LEFT,
            row_top + NINE_ROW_TITLE_OFFSET,
            row_letter,
            ha="left",
            va="bottom",
            fontsize=ROW_PANEL_LABEL_FONTSIZE,
            fontweight=ROW_PANEL_LABEL_FONTWEIGHT,
            color="black",
        )

        # Anatomical category:
        # centered over the complete three-image row.
        row_center_x = (
            middle_ax.get_position().x0 + middle_ax.get_position().width / 2.0
        )

        fig.text(
            row_center_x,
            row_top + NINE_ROW_TITLE_OFFSET,
            row_cfg["title"],
            ha="center",
            va="bottom",
            fontsize=ROW_TITLE_FONTSIZE,
            fontweight=ROW_TITLE_FONTWEIGHT,
            color="black",
        )

    out_png = (
        FIGURE2_OUTDIR / "SupplementaryFigureS2_surface_examples_Cohort2_9panel.png"
    )

    fig.savefig(
        out_png,
        dpi=DPI,
        facecolor="white",
        edgecolor="none",
    )

    plt.close(fig)

    print(f"Saved 9-panel figure: " f"{out_png}")


# ==========================================================================================
# VALIDATION
# ==========================================================================================


def validate_surface_roots():

    for surface_name, cfg in SURFACE_SETS.items():

        root = cfg["root"]

        if not root.exists():

            raise FileNotFoundError(
                f"Surface root does not exist " f"for {surface_name}:\n" f"{root}"
            )


# ==========================================================================================
# PRINT SETTINGS
# ==========================================================================================


def print_settings():

    print("")
    print("============================================================")

    print("Supplementary Figure S2 settings")

    print("============================================================")

    print(f"Final width       : " f"{FINAL_WIDTH_MM:.1f} mm")

    print(f"Resolution        : " f"{DPI} dpi")

    print(f"Surface linewidth : " f"{SURFACE_LINEWIDTH:.1f} pt fixed")

    print(f"Panel labels      : " f"{ROW_PANEL_LABEL_FONTSIZE:.1f} pt bold")

    print(f"Row titles        : " f"{ROW_TITLE_FONTSIZE:.1f} pt regular")

    print(f"Panel numbers     : " f"{PANEL_NUMBER_FONTSIZE:.1f} pt regular")

    for row_letter in [
        "A",
        "B",
        "C",
    ]:

        row_cfg = ROWS[row_letter]

        print("")
        print(f"{row_letter}  " f"{row_cfg['title']}")

        for panel_name in row_cfg["panels"]:

            cfg = PANELS[panel_name]

            print(
                f"  {panel_name}: "
                f"subject={cfg['subject']}  "
                f"{cfg['axis'].upper()}="
                f"{cfg['slice_mm']:+g} mm  "
                f"zoom={cfg['zoom']:.2f}  "
                f"shift=("
                f"{cfg['shift_x']:+g}, "
                f"{cfg['shift_y']:+g}, "
                f"{cfg['shift_z']:+g})"
            )


# ==========================================================================================
# MAIN
# ==========================================================================================

if __name__ == "__main__":

    FIGURE2_OUTDIR.mkdir(parents=True, exist_ok=True)

    print_settings()

    # --------------------------------------------------------------------------------------
    # Stage 1: render the 9 individual surface panels.
    # --------------------------------------------------------------------------------------

    if RENDER_INDIVIDUAL_PANELS:

        validate_surface_roots()

        print("")
        print("============================================================")

        print("Stage 1: Rendering individual surface panels")

        print("============================================================")

        for panel_name in [
            "A1",
            "A2",
            "A3",
            "B1",
            "B2",
            "B3",
            "C1",
            "C2",
            "C3",
        ]:

            render_individual_panel(panel_name)

    # --------------------------------------------------------------------------------------
    # Stage 2: assemble the three row figures from individual PNGs.
    # --------------------------------------------------------------------------------------

    if ASSEMBLE_THREE_PANEL_ROWS:

        print("")
        print("============================================================")

        print("Stage 2: Assembling 3-panel rows from PNGs")

        print("============================================================")

        for row_letter in [
            "A",
            "B",
            "C",
        ]:

            assemble_three_panel_row(row_letter)

    # --------------------------------------------------------------------------------------
    # Stage 3: assemble final 9-panel figure from the same PNGs.
    # --------------------------------------------------------------------------------------

    if ASSEMBLE_NINE_PANEL_FIGURE:

        print("")
        print("============================================================")

        print("Stage 3: Assembling 9-panel figure from PNGs")

        print("============================================================")

        assemble_nine_panel_figure()

    print("")
    print("============================================================")

    print("Done.")

    print("============================================================")
