"""Read local study codes for the analysis scripts and Bash wrappers."""

import os
import re
import sys
from pathlib import Path


def load_subjects(cohort):
    """Return the original order, preserving leading zeros."""
    folder = Path(os.environ.get("MASKING_ID_DIR", Path(__file__).resolve().parent / ".private"))
    path = folder / f"{cohort}.txt"
    if not path.is_file():
        raise FileNotFoundError(f"Missing {path}. See Participant lists in README.md.")
    with path.open(encoding="utf-8-sig") as stream:
        ids = stream.read().split()
    expected = {"C1": 10, "C2": 20}[cohort]
    if (len(ids) != expected
            or not all(re.fullmatch(r"[0-9]+", code) for code in ids)
            or len(set(ids)) != expected):
        raise ValueError(f"{cohort} requires {expected} distinct numeric strings.")
    return ids


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in ("C1", "C2"):
        sys.exit("Usage: python3.10 subject_ids.py C1|C2")
    print(" ".join(load_subjects(sys.argv[1])))
