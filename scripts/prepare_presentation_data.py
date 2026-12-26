#!/usr/bin/env python3
"""Prepare small, presentation-only JSON from finalized BioDiscovery outputs.

This script does not read raw isolate data, recalculate association estimates,
or publish replicate/draw-level files. It selects finalized result columns and
checks headline values against the existing analysis report.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import statistics
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "outputs"
DESTINATION = ROOT / "docs" / "data"
EXPECTED_SAMPLES = 83_023
EXPECTED_CLUSTERED = 57_668
EXPECTED_CLUSTERS = 9_922
EXPECTED_UNCLUSTERED = 25_355
EXPECTED_GENES = 48
EXPECTED_PAIRS = 1_128


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def number(value: str | None) -> float | None:
    if value is None or value == "" or value == "UNDEFINED":
        return None
    if value == "INF":
        return math.inf
    if value == "-INF":
        return -math.inf
    parsed = float(value)
    return parsed if math.isfinite(parsed) else None


def finite_or_none(value: str | None) -> float | None:
    parsed = number(value)
    return parsed if parsed is not None and math.isfinite(parsed) else None


def interval_endpoint(value: str) -> dict[str, Any]:
    parsed = number(value)
    if parsed is None:
        return {"value": None, "kind": "undefined"}
    if math.isinf(parsed):
        return {"value": None, "kind": "positive-infinity" if parsed > 0 else "negative-infinity"}
    return {"value": parsed, "kind": "finite"}


def as_bool(value: str) -> bool:
    return value.strip().lower() == "true"


def write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, ensure_ascii=False, separators=(",", ":")) + "\n", encoding="utf-8")


def report_metric(report: str, pattern: str, label: str) -> float:
    match = re.search(pattern, report)
    if not match:
        raise ValueError(f"analysis report is missing the expected {label} headline")
    return float(match.group(1))


def report_count(report: str, label: str) -> int:
    pattern = rf"\| {re.escape(label)} \| ([0-9,]+) \|"
    match = re.search(pattern, report)
    if not match:
        raise ValueError(f"preprocessing report is missing the expected {label} count")
    return int(match.group(1).replace(",", ""))


def prepare(source: Path = SOURCE, destination: Path = DESTINATION) -> dict[str, Any]:
    pairs = read_csv(source / "primary_pair_results.csv")
    intervals = read_csv(source / "primary_bootstrap_summary.csv")
    baselines = read_csv(source / "primary_baseline_pair_summary.csv")
    sensitivities = read_csv(source / "primary_sensitivity_results.csv")
    prevalence = read_csv(source / "record_level_gene_prevalence.csv")
    cluster_weight = read_csv(source / "e2_small_cluster_weight_by_pair.csv")
    eligible = read_csv(source / "preprocessed_gene_eligibility.csv")
    fixed_pairs = read_csv(source / "preprocessed_gene_pairs.csv")
    report = (source / "primary_association_analysis_report.md").read_text(encoding="utf-8")
    preprocessing_report = (source / "preprocessing_report.md").read_text(encoding="utf-8")

    cohort_counts = {
        "sampleCount": report_count(preprocessing_report, "BioSample records"),
        "clusteredSamples": report_count(preprocessing_report, "Clustered BioSamples"),
        "clusterCount": report_count(preprocessing_report, "Distinct non-empty `erd_group` clusters"),
        "unclusteredSamples": report_count(preprocessing_report, "Unclustered BioSamples"),
        "eligibleGenes": report_count(preprocessing_report, "Eligible genes"),
        "pairCount": report_count(preprocessing_report, "Eligible unordered gene pairs"),
    }
    expected_cohort_counts = {
        "sampleCount": EXPECTED_SAMPLES,
        "clusteredSamples": EXPECTED_CLUSTERED,
        "clusterCount": EXPECTED_CLUSTERS,
        "unclusteredSamples": EXPECTED_UNCLUSTERED,
        "eligibleGenes": EXPECTED_GENES,
        "pairCount": EXPECTED_PAIRS,
    }
    if cohort_counts != expected_cohort_counts:
        raise ValueError(f"preprocessing report cohort counts differ from the frozen presentation scope: {cohort_counts}")

    if len(pairs) != EXPECTED_PAIRS or len(intervals) != EXPECTED_PAIRS or len(fixed_pairs) != EXPECTED_PAIRS:
        raise ValueError("final pair outputs do not contain exactly 1,128 records")
    if sum(as_bool(row["eligible"]) for row in eligible) != EXPECTED_GENES:
        raise ValueError("the preprocessing eligibility output does not contain exactly 48 eligible genes")
    for index, (result, fixed) in enumerate(zip(pairs, fixed_pairs), start=1):
        if (result["gene_a"], result["gene_b"]) != (fixed["gene_a"], fixed["gene_b"]):
            raise ValueError(f"analysis pair {index} differs from the fixed preprocessing pair set")
    interval_by_index = {int(row["pair_index"]): row for row in intervals}
    if len(interval_by_index) != EXPECTED_PAIRS:
        raise ValueError("bootstrap summary pair indexes are not unique")

    pair_json: list[dict[str, Any]] = []
    for row in pairs:
        index = int(row["pair_index"])
        boot = interval_by_index[index]
        pair_json.append({
            "pairIndex": index,
            "geneA": row["gene_a"],
            "geneB": row["gene_b"],
            "pairEvaluableRecords": int(row["pair_evaluable_records"]),
            "contributingClusters": int(row["contributing_clusters"]),
            "e1": finite_or_none(row["e1_log_or"]),
            "e2": finite_or_none(row["e2_log_or"]),
            "delta": finite_or_none(row["delta_e2_minus_e1"]),
            "e1Cells": [int(row[f"e1_cell_{cell}"]) for cell in ("11", "10", "01", "00")],
            "e2Cells": [finite_or_none(row[f"e2_cell_{cell}"]) for cell in ("11", "10", "01", "00")],
            "estimable5": as_bool(row["e2_estimable_threshold_5"]),
            "estimable10": as_bool(row["e2_estimable_threshold_10"]),
            "failingCells": [cell for cell in row["e2_threshold_5_failing_cells"].split(";") if cell],
            "e1MaxClusterShare": [finite_or_none(row[f"e1_max_cluster_share_cell_{cell}"]) for cell in ("11", "10", "01", "00")],
            "iidE1": {
                "lower": interval_endpoint(row["e1_iid_interval_lower"]),
                "upper": interval_endpoint(row["e1_iid_interval_upper"]),
                "status": row["e1_iid_interval_status"],
            },
            "bootstrap": {
                estimator: {
                    "lower": interval_endpoint(boot[f"{estimator}_interval_lower"]),
                    "upper": interval_endpoint(boot[f"{estimator}_interval_upper"]),
                    "status": boot[f"{estimator}_interval_status"],
                    "unstable": as_bool(boot[f"{estimator}_interval_unstable"]),
                    "attempted": int(boot[f"{estimator}_attempted_replicates"]),
                    "finite": int(boot[f"{estimator}_finite_successful_replicates"]),
                    "infinite": int(boot[f"{estimator}_infinite_replicates"]),
                    "undefined": int(boot[f"{estimator}_undefined_replicates"]),
                }
                for estimator in ("e1", "e2", "delta")
            },
            "intervalUnstable": as_bool(boot["pair_interval_unstable"]),
        })

    estimable = [row for row in pair_json if row["estimable5"]]
    delta_values = [abs(row["delta"]) for row in estimable if row["delta"] is not None]
    sign_flips = sum(row["e1"] * row["e2"] < 0 for row in estimable if row["e1"] is not None and row["e2"] is not None)
    spearman = report_metric(report, r"Spearman rank correlation E1 vs E2: \*\*([0-9.]+)\*\*", "Spearman")
    e1_width_ratio = report_metric(report, r"Median E1 bootstrap / E1 iid interval-width ratio .*?: ([0-9.]+)", "E1 interval-width ratio")
    e2_width_ratio = report_metric(report, r"Median E2 bootstrap / E1 bootstrap interval-width ratio: ([0-9.]+)", "E2 interval-width ratio")
    bootstrap_reps_match = re.search(r"bootstrap attempted exactly ([0-9,]+) replicates", report)
    if not bootstrap_reps_match:
        raise ValueError("analysis report is missing its bootstrap replicate count")
    bootstrap_replicates = int(bootstrap_reps_match.group(1).replace(",", ""))

    baseline_json: list[dict[str, Any]] = []
    for method in ("precision_matched", "kish_matched"):
        rows = [row for row in baselines if row["baseline"] == method and row["target_status"] == "valid"]
        u_values = [finite_or_none(row["u_p"]) for row in rows]
        valid_u = [value for value in u_values if value is not None]
        attempted = sum(int(row["attempted_draws"]) for row in rows)
        failures = sum(int(row["infinite_logor_draws"]) + int(row["undefined_logor_draws"]) for row in rows)
        baseline_json.append({
            "method": method,
            "label": "Precision-matched" if method == "precision_matched" else "Kish-matched (optimistic)",
            "optimistic": method == "kish_matched",
            "validPairs": len(rows),
            "draws": attempted,
            "failureCount": failures,
            "failureRate": failures / attempted if attempted else None,
            "uAtMost005": sum(value <= 0.05 for value in valid_u),
            "uValues": valid_u,
            "pairs": [{
                "pairIndex": int(row["pair_index"]),
                "geneA": row["gene_a"],
                "geneB": row["gene_b"],
                "targetSampleSize": int(row["target_sample_size"]),
                "u": finite_or_none(row["u_p"]),
                "failureRate": finite_or_none(row["failure_rate"]),
                "medianBaselineShift": finite_or_none(row["baseline_shift_median"]),
            } for row in rows],
        })

    scenario_json = []
    for scenario in dict.fromkeys(row["scenario"] for row in sensitivities):
        rows = [row for row in sensitivities if row["scenario"] == scenario]
        e1_values = [abs(value) for row in rows if (value := finite_or_none(row["e1_log_or"])) is not None]
        e2_values = [abs(value) for row in rows if (value := finite_or_none(row["e2_log_or"])) is not None]
        scenario_json.append({
            "scenario": scenario,
            "finiteE1Pairs": len(e1_values),
            "medianAbsE1": statistics.median(e1_values) if e1_values else None,
            "finiteE2Pairs": len(e2_values),
            "medianAbsE2": statistics.median(e2_values) if e2_values else None,
        })

    prevalence_json = [{
        "gene": row["gene_id"],
        "stratum": row["stratum"],
        "positive": int(row["complete_positive_biosamples"]),
        "evaluable": int(row["evaluable_biosamples"]),
        "unevaluable": int(row["unevaluable_biosamples"]),
        "prevalence": finite_or_none(row["prevalence"]),
    } for row in prevalence]

    small = [float(row["e2_weight_percent_from_clusters_1or2"]) for row in cluster_weight]
    cluster_summary = {
        "pairCount": len(cluster_weight),
        "oneSampleClusterPairs": sum(int(row["clusters_1_evaluable_biosample"]) for row in cluster_weight),
        "twoSampleClusterPairs": sum(int(row["clusters_2_evaluable_biosamples"]) for row in cluster_weight),
        "threePlusSampleClusterPairs": sum(int(row["clusters_3plus_evaluable_biosamples"]) for row in cluster_weight),
        "pooledWeightPercentOneOrTwo": 100 * sum(int(row["clusters_1or2_evaluable_biosamples"]) for row in cluster_weight) / sum(int(row["total_pair_evaluable_clusters"]) for row in cluster_weight),
        "perPairPercentMin": min(small),
        "perPairPercentMedian": statistics.median(small),
        "perPairPercentMax": max(small),
    }

    report_delta = report_metric(report, r"Median \|E2-E1\| .*?: \*\*([0-9.]+)\*\*", "median absolute Delta")
    if round(statistics.median(delta_values), 6) != round(report_delta, 6):
        raise ValueError("calculated median absolute Delta does not match the saved report")
    report_flip_match = re.search(r"raw strict sign flips are ([0-9,]+)/([0-9,]+)", report)
    if not report_flip_match or int(report_flip_match.group(1).replace(",", "")) != sign_flips or int(report_flip_match.group(2).replace(",", "")) != len(estimable):
        raise ValueError("sign-flip counts do not match the saved report")

    overview = {
        "sampleCount": EXPECTED_SAMPLES,
        "clusteredSamples": EXPECTED_CLUSTERED,
        "clusterCount": EXPECTED_CLUSTERS,
        "unclusteredSamples": EXPECTED_UNCLUSTERED,
        "eligibleGenes": sum(as_bool(row["eligible"]) for row in eligible),
        "pairCount": len(pair_json),
        "estimablePairs": len(estimable),
        "nonEstimablePairs": len(pair_json) - len(estimable),
        "threshold10Pairs": sum(row["estimable10"] for row in pair_json),
        "medianAbsDelta": statistics.median(delta_values),
        "strictSignFlips": sign_flips,
        "spearmanE1E2": spearman,
        "bootstrapReplicates": bootstrap_replicates,
        "e1BootstrapIidWidthRatio": e1_width_ratio,
        "e2E1BootstrapWidthRatio": e2_width_ratio,
        "precisionBaselineUAtMost005": baseline_json[0]["uAtMost005"],
        "kishBaselineUAtMost005": baseline_json[1]["uAtMost005"],
        "baselineValidPairs": baseline_json[0]["validPairs"],
        "smallClusterWeightPercent": cluster_summary["pooledWeightPercentOneOrTwo"],
        "deltaUnavailableIntervals": sum(row["bootstrap"]["delta"]["status"] == "unavailable_undefined_replicate" for row in pair_json),
    }

    destination.mkdir(parents=True, exist_ok=True)
    write_json(destination / "overview.json", overview)
    write_json(destination / "pairs.json", pair_json)
    write_json(destination / "baselines.json", baseline_json)
    write_json(destination / "sensitivities.json", scenario_json)
    write_json(destination / "prevalence.json", prevalence_json)
    write_json(destination / "cluster-weight.json", cluster_summary)
    return overview


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--destination", type=Path, default=DESTINATION)
    args = parser.parse_args()
    overview = prepare(args.source, args.destination)
    print(f"Prepared site data for {overview['pairCount']:,} pairs, {overview['eligibleGenes']:,} genes; no replicate-level data copied.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
