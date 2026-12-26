#!/usr/bin/env python3
"""Refresh interval and aggregate reports from stored bootstrap draws.

This is a reporting-only operation: it does not rerun the bootstrap, baseline,
or sensitivity calculations. It is useful when report conventions change but
the previously saved replicate-level estimates remain unchanged.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from pathlib import Path
from typing import Any

try:
    from .run_primary_association_analysis import (
        _bootstrap_rows,
        _main_report,
        _submission_summary,
        _write_csv,
    )
except ImportError:  # pragma: no cover
    from run_primary_association_analysis import (
        _bootstrap_rows,
        _main_report,
        _submission_summary,
        _write_csv,
    )


def _number(value: str) -> Any:
    if value == "":
        return math.nan
    if value == "UNDEFINED":
        return math.nan
    if value == "INF":
        return math.inf
    if value == "-INF":
        return -math.inf
    try:
        return float(value)
    except ValueError:
        return value


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def refresh(output_dir: Path) -> None:
    pair_text = _read(output_dir / "primary_pair_results.csv")
    pairs = [(row["gene_a"], row["gene_b"]) for row in pair_text]
    pair_rows: list[dict[str, Any]] = []
    for source in pair_text:
        row: dict[str, Any] = {}
        for key, value in source.items():
            if key.startswith("e2_estimable_"):
                row[key] = value.lower() == "true"
            elif key in {"pair_index", "pair_evaluable_records", "contributing_clusters"}:
                row[key] = int(value)
            elif key in {"gene_a", "gene_b", "e2_threshold_5_failing_cells"}:
                row[key] = value
            else:
                row[key] = _number(value)
        pair_rows.append(row)

    replicates = 2_000
    e1 = [[math.nan] * len(pairs) for _ in range(replicates)]
    e2 = [[math.nan] * len(pairs) for _ in range(replicates)]
    delta = [[math.nan] * len(pairs) for _ in range(replicates)]
    with (output_dir / "primary_bootstrap_draws.csv").open(newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            pair_i = int(row["pair_index"]) - 1
            draw_i = int(row["replicate"]) - 1
            e1[draw_i][pair_i] = _number(row["e1_log_or"])
            e2[draw_i][pair_i] = _number(row["e2_log_or"])
            delta[draw_i][pair_i] = _number(row["delta_log_or"])
    import numpy as np
    e1_array = np.asarray(e1, dtype=np.float64)
    e2_array = np.asarray(e2, dtype=np.float64)
    delta_array = np.asarray(delta, dtype=np.float64)
    bootstrap_rows, _ = _bootstrap_rows(pairs, e1_array, e2_array, delta_array)
    _write_csv(output_dir / "primary_bootstrap_summary.csv", list(bootstrap_rows[0]), bootstrap_rows)

    baseline_summary: list[dict[str, Any]] = []
    for source in _read(output_dir / "primary_baseline_pair_summary.csv"):
        row = {key: _number(value) for key, value in source.items()}
        row["baseline"] = source["baseline"]
        row["target_status"] = source["target_status"]
        row["target_capped_at_Np_minus_1"] = source["target_capped_at_Np_minus_1"].lower() == "true"
        if row["target_status"] != "valid":
            row["u_p"] = math.nan
            row["baseline_draws_abs_shift_ge_abs_observed_delta"] = math.nan
            row["attempted_draws"] = 0
        baseline_summary.append(row)
    _write_csv(output_dir / "primary_baseline_pair_summary.csv", list(baseline_summary[0]), baseline_summary)

    baseline_draws = _read(output_dir / "primary_baseline_results.csv")
    for row in baseline_draws:
        estimate = _number(row["log_or"])
        row["status"] = "undefined" if math.isnan(float(estimate)) else "infinite" if math.isinf(float(estimate)) else "finite"
        row["any_cell_below_5"] = row["any_cell_below_5"].lower() == "true"
        row["sample_size_capped"] = row["sample_size_capped"].lower() == "true"
    _write_csv(output_dir / "primary_baseline_results.csv", list(baseline_draws[0]), baseline_draws)

    sensitivity_rows = []
    for source in _read(output_dir / "primary_sensitivity_results.csv"):
        row = {key: _number(value) for key, value in source.items()}
        row["scenario"] = source["scenario"]
        row["gene_a"] = source["gene_a"]
        row["gene_b"] = source["gene_b"]
        if source["e2_estimable_threshold_5"] in {"true", "false"}:
            row["e2_estimable_threshold_5"] = source["e2_estimable_threshold_5"] == "true"
        else:
            row["e2_estimable_threshold_5"] = ""
        sensitivity_rows.append(row)

    existing = (output_dir / "primary_association_analysis_report.md").read_text(encoding="utf-8")
    match = re.search(r"Runtime: ([0-9.]+) seconds", existing)
    runtime = float(match.group(1)) if match else math.nan
    report, metrics = _main_report(
        pair_rows, bootstrap_rows, baseline_summary, sensitivity_rows,
        83_023, 57_668, 25_355, 9_922, runtime,
    )
    (output_dir / "primary_association_analysis_report.md").write_text(report, encoding="utf-8")
    (output_dir / "association_submission_summary.md").write_text(
        _submission_summary(metrics, pair_rows, "primary_association_analysis_report.md"),
        encoding="utf-8",
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("outputs"))
    args = parser.parse_args()
    refresh(args.output_dir)
    print(f"Refreshed bootstrap and aggregate reports from saved replicates in {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
