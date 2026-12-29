#!/usr/bin/env python3
"""Merge the six B cooling-run metric segments into final_analysis/metrics_merged.csv."""
from __future__ import annotations

import csv
import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[4]
RUN_ROOT = Path(os.environ.get("B_RESTART_RUN", REPO_ROOT.parent / "B" / "restart_run")).expanduser().resolve()
OUT = RUN_ROOT / "final_analysis" / "metrics_merged.csv"

# The time windows follow the saved B run segments and are disjoint.
SEGMENTS = [
    ("enhanced", None, 17.0),
    ("enhanced_cooling_dynamic_batched", 17.0, 231.0),
    ("enhanced_cooling_dynamic_vacuum4000", 231.0, 291.0),
    ("enhanced_cooling_dynamic_vacuum4000_resumed", 291.0, 311.0),
    ("enhanced_cooling_dynamic_vacuum4000_resumed2", 311.0, 321.0),
    ("enhanced_cooling_dynamic_vacuum4000_autoresume_004", 321.0, None),
]


def main() -> None:
    by_step = {}
    fieldnames = None
    base_fields = None
    for segment, low, high in SEGMENTS:
        path = RUN_ROOT / segment / "metrics.csv"
        if not path.is_file():
            raise FileNotFoundError(f"Missing run segment metrics: {path}")
        with path.open(newline="", encoding="utf-8") as stream:
            reader = csv.DictReader(stream)
            if reader.fieldnames is None:
                raise ValueError(f"Missing CSV header: {path}")
            current_fields = list(reader.fieldnames)
            current_base_fields = [x for x in current_fields if x != "source_run"]
            if fieldnames is None:
                base_fields = current_base_fields
                fieldnames = base_fields + ["source_run"]
            elif current_base_fields != base_fields:
                raise ValueError(f"Metric columns differ in {path}")
            for row in reader:
                time_ps = float(row["time_ps"])
                if low is not None and time_ps < low:
                    continue
                if high is not None and time_ps >= high:
                    continue
                step = int(row["step"])
                if step in by_step:
                    raise ValueError(f"Duplicate MD step {step} from {segment} and {by_step[step]['source_run']}")
                row["source_run"] = segment
                by_step[step] = row
    if not by_step:
        raise RuntimeError("No metric rows matched the configured run segments")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(by_step[step] for step in sorted(by_step))
    print(f"Wrote {len(by_step)} rows to {OUT}")


if __name__ == "__main__":
    main()
