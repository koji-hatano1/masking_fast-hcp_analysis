"""Strict cortical CIFTI loading for Figure 5. Inputs must already be fsLR32k."""

import numpy as np
import nibabel as nib

HEMIS = ("CIFTI_STRUCTURE_CORTEX_LEFT", "CIFTI_STRUCTURE_CORTEX_RIGHT")
N_VERTICES = 32492


def cortex_array(data, axis):
    """Align by hemisphere and surface vertex ID, never by array position."""
    full = np.full(2 * N_VERTICES, np.nan, dtype=float)
    seen = set()
    for structure, slc, model in axis.iter_structures():
        if structure not in HEMIS:
            continue
        if structure in seen:
            raise ValueError(f"Duplicate cortical structure: {structure}")
        seen.add(structure)
        if int(model.nvertices[structure]) != N_VERTICES:
            raise ValueError(f"Expected fsLR32k surface: {structure}")
        vertices = np.asarray(model.vertex, dtype=int)
        if (
            np.any(vertices < 0)
            or np.any(vertices >= N_VERTICES)
            or len(np.unique(vertices)) != len(vertices)
        ):
            raise ValueError(f"Invalid or duplicate vertex IDs: {structure}")
        offset = HEMIS.index(structure) * N_VERTICES
        full[offset + vertices] = data[slc]
    if seen != set(HEMIS):
        raise ValueError("Both cortical hemispheres are required")
    return full


def load_image(path, label=False):
    img = nib.load(str(path))
    if not isinstance(img, nib.Cifti2Image) or img.ndim != 2 or img.shape[0] != 1:
        raise ValueError(f"Expected a single-map CIFTI: {path}")
    expected = (
        nib.cifti2.cifti2_axes.LabelAxis if label else nib.cifti2.cifti2_axes.ScalarAxis
    )
    if not isinstance(img.header.get_axis(0), expected):
        raise ValueError(f"Unexpected CIFTI map type: {path}")
    return img


def load_map(path):
    img = load_image(path)
    return cortex_array(np.asarray(img.dataobj)[0], img.header.get_axis(1))


def load_cifti(path, logger):
    try:
        data = load_map(path)
    except Exception:
        logger.exception("Cannot load required cortical map: %s", path)
        raise
    logger.info(
        "Cortical validity: %s | finite=%d zero=%d negative=%d absent_or_nonfinite=%d",
        path,
        np.isfinite(data).sum(),
        (data == 0).sum(),
        (data < 0).sum(),
        (~np.isfinite(data)).sum(),
    )
    return data
