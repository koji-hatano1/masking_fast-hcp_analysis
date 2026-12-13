"""Validate Figure 4 run completion, subjects and conditions."""

import json
from pathlib import Path


def require_complete(directory, cohort, n, conditions):
    path = Path(directory) / cohort / "MyelinMap_BC" / "run_metadata.json"
    info = json.loads(path.read_text(encoding="utf-8"))
    subjects = info.get("subjects", [])
    if (
        info.get("status") != "complete"
        or info.get("cohort") != cohort
        or info.get("measure") != "MyelinMap_BC"
        or info.get("expected_subjects") != n
        or len(set(subjects)) != n
        or info.get("successful_subjects") != subjects
        or set(info.get("conditions", [])) != set(conditions)
    ):
        raise ValueError(f"Incomplete or incompatible Figure 4 run: {path}")
    return info
