import os
import uuid
import logging
import subprocess
from datetime import datetime

import numpy as np
from scipy import stats


# =========================================================
# 0. Configuration
# =========================================================
SUBJ_LIST = ["sub-001", "sub-002", "sub-003", "sub-004", "sub-005", "sub-006", "sub-007", "sub-008", "sub-009", "sub-010"]

CONDITIONS = ["LogHybrid", "LogStrip", "FS6", "FS7", "FastSurfer"]

ROOTS = {
    "FS6": "/path/to/processed_data/FS6",
    "FS7": "/path/to/processed_data/FS7",
    "FastSurfer": "/path/to/processed_data/FastSurfer",
    "LogStrip": "/path/to/processed_data/t2log-strip",
    "LogHybrid": "/path/to/processed_data/t2log-hybrid",
}

# Output directory for Figure 4 source maps.
WORK_DIR = os.path.abspath("./Figure4_maps")
os.makedirs(WORK_DIR, exist_ok=True)

# Logs are written to the current directory.
RUN_LOG = "figure4_run.log"
ERROR_LOG = "figure4_error.log"
SUMMARY_CSV = os.path.join(WORK_DIR, "figure4_map_summary.csv")

# Reference CIFTI used to restore CIFTI axis information.
REFERENCE_CIFTI = (
    "/path/to/processed_data/t2log-hybrid/GroupAverage_t2log-hybrid/"
    "MNINonLinear/fsaverage_LR32k/"
    "GroupAverage_t2log-hybrid.thickness.32k_fs_LR.dscalar.nii"
)

# Main and supplementary comparisons.
# Figure 4 core:
# A: LogHybrid vs FS6
# B: LogStrip vs FS6
# C: LogHybrid vs LogStrip
PRIMARY_PAIRS = [
    ("LogHybrid", "FS6"),
    ("LogStrip", "FS6"),
    ("LogHybrid", "LogStrip"),
    ("LogHybrid", "FastSurfer"),
    ("LogHybrid", "FS7"),
    ("FastSurfer", "FS6"),
    ("FS7", "FS6"),
]

RUN_ALL_PAIRS = False


# =========================================================
# 1. Logging
# =========================================================
def setup_logger():
    """Set up run and error loggers."""
    logger = logging.getLogger("figure4_logger")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()

    run_handler = logging.FileHandler(RUN_LOG, mode="w")
    run_handler.setLevel(logging.INFO)
    run_handler.setFormatter(logging.Formatter("[%(asctime)s] %(message)s"))

    error_handler = logging.FileHandler(ERROR_LOG, mode="w")
    error_handler.setLevel(logging.WARNING)
    error_handler.setFormatter(logging.Formatter("[%(asctime)s] [%(levelname)s] %(message)s"))

    logger.addHandler(run_handler)
    logger.addHandler(error_handler)

    return logger


logger = setup_logger()


def log_info(message):
    """Write an informational message to the run log and stdout."""
    logger.info(message)
    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{now}] {message}", flush=True)


def log_warning(message):
    """Write a warning message to the error log and stdout."""
    logger.warning(message)
    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{now}] [WARN] {message}", flush=True)


# =========================================================
# 2. Utility functions
# =========================================================
def run_cmd(cmd_list, label):
    """Run an external command and log stdout/stderr on failure."""
    log_info("CMD: " + " ".join(cmd_list))

    try:
        subprocess.run(cmd_list, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    except subprocess.CalledProcessError as exc:
        log_warning(f"Command failed: {label}")
        log_warning(f"Return code: {exc.returncode}")
        log_warning(f"STDOUT: {exc.stdout}")
        log_warning(f"STDERR: {exc.stderr}")
        raise


def make_tmp_txt(prefix):
    """Create a unique temporary text file path."""
    return os.path.join(WORK_DIR, f"{prefix}_{os.getpid()}_{uuid.uuid4().hex}.txt")


def get_values(file_path):
    """Load a CIFTI dscalar file as a one-dimensional array."""
    if not os.path.exists(file_path):
        log_warning(f"Missing CIFTI file: {file_path}")
        raise FileNotFoundError(file_path)

    tmp_txt = make_tmp_txt("tmp_values")

    run_cmd(
        ["wb_command", "-cifti-convert", "-to-text", file_path, tmp_txt],
        label=f"cifti-to-text: {file_path}",
    )

    try:
        data = np.loadtxt(tmp_txt)
        data = np.asarray(data).squeeze()

        if data.ndim != 1:
            raise ValueError(f"Unexpected data shape after squeeze: {data.shape} for file {file_path}")

        return data

    finally:
        if os.path.exists(tmp_txt):
            os.remove(tmp_txt)


def save_cifti_map(values, out_path, tmp_prefix):
    """Save a one-dimensional array as a CIFTI dscalar file."""
    values = np.asarray(values).squeeze()

    if values.ndim != 1:
        raise ValueError(f"save_cifti_map expects a 1D array, got shape {values.shape}")

    tmp_txt = make_tmp_txt(tmp_prefix)
    np.savetxt(tmp_txt, values)

    try:
        run_cmd(
            [
                "wb_command",
                "-cifti-convert",
                "-from-text",
                tmp_txt,
                REFERENCE_CIFTI,
                out_path,
                "-reset-scalars",
            ],
            label=f"text-to-cifti: {out_path}",
        )

    finally:
        if os.path.exists(tmp_txt):
            os.remove(tmp_txt)


def sanitize_array(values, name, file_path):
    """Convert non-finite values to NaN."""
    values = np.asarray(values, dtype=np.float32).squeeze()

    if values.ndim != 1:
        raise ValueError(f"{name} array is not 1D: shape={values.shape}, file={file_path}")

    nonfinite_count = int(np.sum(~np.isfinite(values)))

    if nonfinite_count > 0:
        log_warning(f"{nonfinite_count} non-finite values found in {name}: {file_path}")
        values[~np.isfinite(values)] = np.nan

    return values


def summarize_values(values):
    """Return summary statistics for finite map values."""
    values = np.asarray(values)
    finite = values[np.isfinite(values)]

    if finite.size == 0:
        return {
            "finite_n": 0,
            "mean": np.nan,
            "sd": np.nan,
            "min": np.nan,
            "max": np.nan,
        }

    return {
        "finite_n": int(finite.size),
        "mean": float(np.mean(finite)),
        "sd": float(np.std(finite)),
        "min": float(np.min(finite)),
        "max": float(np.max(finite)),
    }


def append_summary(rows, map_type, comparison, values):
    """Append map summary statistics to a list of rows."""
    summary = summarize_values(values)

    rows.append(
        {
            "Map": map_type,
            "Comparison": comparison,
            "Finite_N": summary["finite_n"],
            "Mean": summary["mean"],
            "SD": summary["sd"],
            "Min": summary["min"],
            "Max": summary["max"],
        }
    )

    log_info(
        f"{map_type}_{comparison}: "
        f"finite_n={summary['finite_n']}, "
        f"mean={summary['mean']:.6f}, "
        f"sd={summary['sd']:.6f}, "
        f"min={summary['min']:.6f}, "
        f"max={summary['max']:.6f}"
    )


def write_summary_csv(rows):
    """Write map summary statistics to CSV."""
    header = ["Map", "Comparison", "Finite_N", "Mean", "SD", "Min", "Max"]

    with open(SUMMARY_CSV, "w") as f:
        f.write(",".join(header) + "\n")

        for row in rows:
            f.write(
                f"{row['Map']},"
                f"{row['Comparison']},"
                f"{row['Finite_N']},"
                f"{row['Mean']},"
                f"{row['SD']},"
                f"{row['Min']},"
                f"{row['Max']}\n"
            )


def compute_paired_maps(A, B, label):
    """Compute paired t, p, mean difference, dz, and signed log-p."""
    if A.shape != B.shape:
        raise ValueError(f"Shape mismatch for {label}: A={A.shape}, B={B.shape}")

    valid_pair_count = np.sum(np.isfinite(A) & np.isfinite(B), axis=0)
    too_few = int(np.sum(valid_pair_count < 2))

    if too_few > 0:
        log_warning(f"{too_few} vertices have fewer than 2 valid paired observations for {label}")

    t_map, p_map = stats.ttest_rel(A, B, axis=0, nan_policy="omit")

    t_map = np.nan_to_num(t_map, nan=0.0, posinf=0.0, neginf=0.0).astype(np.float32)
    p_map = np.nan_to_num(p_map, nan=1.0, posinf=1.0, neginf=1.0).astype(np.float32)

    diff = A - B
    mean_diff = np.nanmean(diff, axis=0).astype(np.float32)

    diff_std = np.nanstd(diff, axis=0, ddof=1)
    valid_std = np.isfinite(diff_std) & (diff_std > 0)

    dz_map = np.zeros_like(mean_diff, dtype=np.float32)
    dz_map[valid_std] = (mean_diff[valid_std] / diff_std[valid_std]).astype(np.float32)
    dz_map = np.nan_to_num(dz_map, nan=0.0, posinf=0.0, neginf=0.0).astype(np.float32)

    p_safe = np.clip(p_map.astype(np.float64), 1e-300, 1.0)
    logp_map = -np.log10(p_safe)

    sign_map = np.sign(mean_diff).astype(np.float32)
    signed_logp_map = (sign_map * logp_map).astype(np.float32)
    signed_logp_map = np.nan_to_num(signed_logp_map, nan=0.0, posinf=0.0, neginf=0.0).astype(np.float32)

    return {
        "Tstat": t_map,
        "Pval": p_map,
        "MeanDiff": mean_diff,
        "Dz": dz_map,
        "SignedLogP": signed_logp_map,
    }


# =========================================================
# 3. Main procedure
# =========================================================
def main():
    """Generate Figure 4 source maps."""
    log_info("Started Figure 4 source-map generation")
    log_info(f"Work directory: {WORK_DIR}")

    if not os.path.exists(REFERENCE_CIFTI):
        log_warning(f"Reference CIFTI not found: {REFERENCE_CIFTI}")
        raise FileNotFoundError(REFERENCE_CIFTI)

    log_info("Loading reference template")
    reference_values = get_values(REFERENCE_CIFTI)
    num_verts = len(reference_values)

    log_info(f"Reference template vertices: {num_verts}")
    log_info("Assumption: all input CIFTI maps share the same fsaverage_LR32k brain model as the reference template.")

    data_store = {
        cond: np.full((len(SUBJ_LIST), num_verts), np.nan, dtype=np.float32)
        for cond in CONDITIONS
    }

    log_info("Pre-loading vertex-wise interaction data (thickness x bias-corrected T1w/T2w-derived myelin)")

    for cond in CONDITIONS:
        log_info(f"Condition started: {cond}")

        for subj_idx, subj in enumerate(SUBJ_LIST):
            base = f"{ROOTS[cond]}/{subj}/MNINonLinear/fsaverage_LR32k"
            myelin_file = f"{base}/{subj}.MyelinMap_BC_s4.32k_fs_LR.dscalar.nii"
            thickness_file = f"{base}/{subj}.thickness_s4.32k_fs_LR.dscalar.nii"

            if not os.path.exists(myelin_file):
                log_warning(f"Missing myelin file: {myelin_file}")
                raise FileNotFoundError(myelin_file)

            if not os.path.exists(thickness_file):
                log_warning(f"Missing thickness file: {thickness_file}")
                raise FileNotFoundError(thickness_file)

            log_info(f"Loading subject {subj} | {cond}")

            myelin = get_values(myelin_file)
            thickness = get_values(thickness_file)

            if len(myelin) != num_verts:
                raise ValueError(f"Vertex count mismatch in myelin file: {myelin_file} ({len(myelin)} != {num_verts})")

            if len(thickness) != num_verts:
                raise ValueError(f"Vertex count mismatch in thickness file: {thickness_file} ({len(thickness)} != {num_verts})")

            myelin = sanitize_array(myelin, "Myelin", myelin_file)
            thickness = sanitize_array(thickness, "Thickness", thickness_file)

            interaction = myelin * thickness
            data_store[cond][subj_idx] = interaction.astype(np.float32)

        log_info(f"Condition completed: {cond}")

    summary_rows = []

    log_info("Saving group-average interaction maps")

    for cond in CONDITIONS:
        data = data_store[cond]
        mean_map = np.nanmean(data, axis=0).astype(np.float32)

        mean_out = os.path.join(WORK_DIR, f"MeanInteraction_{cond}.dscalar.nii")
        save_cifti_map(mean_map, mean_out, f"tmp_mean_{cond}")

        append_summary(summary_rows, "MeanInteraction", cond, mean_map)
        log_info(f"Saved mean interaction map: {mean_out}")

    if RUN_ALL_PAIRS:
        pairs = list(itertools.combinations(CONDITIONS, 2))
        log_info(f"Running all pairwise comparisons: n={len(pairs)}")
    else:
        pairs = PRIMARY_PAIRS
        log_info(f"Running primary manuscript comparisons: n={len(pairs)}")

    log_info("Starting paired tests and effect-size mapping")

    for idx, (cond_a, cond_b) in enumerate(pairs, start=1):
        comparison = f"{cond_a}_vs_{cond_b}"

        log_info(f"[{idx}/{len(pairs)}] Comparing: {cond_a} vs {cond_b}")

        if cond_a not in data_store:
            raise KeyError(f"Undefined condition: {cond_a}")

        if cond_b not in data_store:
            raise KeyError(f"Undefined condition: {cond_b}")

        A = data_store[cond_a]
        B = data_store[cond_b]

        maps = compute_paired_maps(A, B, comparison)

        for map_type, values in maps.items():
            out_path = os.path.join(WORK_DIR, f"{map_type}_{comparison}.dscalar.nii")
            save_cifti_map(values, out_path, f"tmp_{map_type}_{comparison}")
            append_summary(summary_rows, map_type, comparison, values)
            log_info(f"Saved {map_type} map: {out_path}")

    write_summary_csv(summary_rows)

    log_info(f"Saved summary CSV: {SUMMARY_CSV}")
    log_info("Finished Figure 4 source-map generation")

    print("\n[Completed] Figure 4 source maps generated successfully.")
    print(f"Work directory: {WORK_DIR}")
    print(f"Run log: {RUN_LOG}")
    print(f"Error log: {ERROR_LOG}")
    print(f"Summary CSV: {SUMMARY_CSV}")


if __name__ == "__main__":
    main()
