#!/usr/bin/env python3
"""Validate the exported BioDiscovery primary dataset without changing it."""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import Counter
from pathlib import Path
from typing import Any


EXPECTED_COLUMNS = [
    "extraction_timestamp_utc",
    "biosample_acc",
    "asm_acc",
    "erd_group",
    "collection_date",
    "geo_loc_name",
    "isolation_source",
    "epi_type",
    "number_amr_genes",
    "number_core_amr_genes",
    "amrfinderplus_version",
    "refgene_db_version",
    "amrfinderplus_analysis_type",
    "core_genes_json",
]
EXPECTED_ROW_COUNT = 83_023
CORE_DETECTION_METHODS = {
    "COMPLETE",
    "POINT",
    "PARTIAL",
    "PARTIAL_END_OF_CONTIG",
    "MISTRANSLATION",
    "HMM",
}


def parse_core_genes_json(raw: str) -> tuple[list[tuple[str, str]], list[str]]:
    """Parse core calls as (gene, method) pairs and return entry-level errors."""
    try:
        value = json.loads(raw)
    except (json.JSONDecodeError, TypeError) as exc:
        return [], [f"invalid JSON: {exc}"]

    if not isinstance(value, list):
        return [], [f"expected a JSON array, got {type(value).__name__}"]

    calls: list[tuple[str, str]] = []
    errors: list[str] = []
    for index, item in enumerate(value):
        if not isinstance(item, str):
            errors.append(f"entry {index}: expected string, got {type(item).__name__}")
            continue
        if "=" not in item:
            errors.append(f"entry {index}: missing '=' separator")
            continue
        gene, method = item.rsplit("=", 1)
        gene, method = gene.strip(), method.strip()
        if not gene or not method:
            errors.append(f"entry {index}: gene and method must both be non-empty")
            continue
        calls.append((gene, method))
    return calls, errors


def _quantile(sorted_values: list[int], fraction: float) -> int | None:
    if not sorted_values:
        return None
    index = math.ceil(fraction * len(sorted_values)) - 1
    return sorted_values[max(0, min(index, len(sorted_values) - 1))]


def validate_csv(input_path: Path, expected_rows: int = EXPECTED_ROW_COUNT) -> dict[str, Any]:
    """Stream the CSV and return a JSON-serializable validation report."""
    biosamples: Counter[str] = Counter()
    clusters: Counter[str] = Counter()
    method_calls: Counter[str] = Counter()
    method_genes: dict[str, set[str]] = {}
    gene_calls: Counter[str] = Counter()
    malformed_examples: list[dict[str, Any]] = []
    unexpected_method_calls: Counter[str] = Counter()
    invalid_json_rows = 0
    json_array_rows = 0
    empty_call_arrays = 0
    malformed_entry_count = 0
    missing_assembly_count = 0
    missing_biosample_count = 0
    count_mismatch_rows = 0
    count_unparseable_rows = 0
    core_count_sum = 0
    rows = 0
    csv_extra_field_rows = 0

    try:
        handle = input_path.open("r", newline="", encoding="utf-8-sig")
    except OSError as exc:
        raise ValueError(f"cannot open input CSV '{input_path}': {exc}") from exc

    with handle:
        reader = csv.DictReader(handle)
        columns = reader.fieldnames or []
        if not columns:
            raise ValueError(f"input CSV '{input_path}' is empty or has no header")

        for row_number, row in enumerate(reader, start=2):
            rows += 1
            if None in row:
                csv_extra_field_rows += 1
            biosample = (row.get("biosample_acc") or "").strip()
            if biosample:
                biosamples[biosample] += 1
            else:
                missing_biosample_count += 1
            if not (row.get("asm_acc") or "").strip():
                missing_assembly_count += 1
            cluster = (row.get("erd_group") or "").strip()
            if cluster:
                clusters[cluster] += 1

            raw_calls = row.get("core_genes_json")
            calls, errors = parse_core_genes_json(raw_calls or "")
            if errors and errors[0].startswith("invalid JSON:"):
                invalid_json_rows += 1
            if raw_calls is not None:
                try:
                    parsed = json.loads(raw_calls)
                    if isinstance(parsed, list):
                        json_array_rows += 1
                        if not parsed:
                            empty_call_arrays += 1
                except (json.JSONDecodeError, TypeError):
                    pass
            for error in errors:
                malformed_entry_count += 1
                if len(malformed_examples) < 20:
                    malformed_examples.append({"csv_row": row_number, "error": error})

            for gene, method in calls:
                method_calls[method] += 1
                gene_calls[gene] += 1
                method_genes.setdefault(method, set()).add(gene)
                if method not in CORE_DETECTION_METHODS:
                    unexpected_method_calls[method] += 1

            claimed = (row.get("number_core_amr_genes") or "").strip()
            if claimed:
                try:
                    claimed_count = int(claimed)
                    core_count_sum += claimed_count
                    if claimed_count != len(calls):
                        count_mismatch_rows += 1
                except ValueError:
                    count_unparseable_rows += 1
            else:
                count_unparseable_rows += 1

    cluster_sizes = sorted(clusters.values())
    duplicate_ids = {key: count for key, count in biosamples.items() if count > 1}
    actual_columns_match = columns == EXPECTED_COLUMNS
    checks = {
        "expected_columns": {
            "passed": actual_columns_match,
            "expected": EXPECTED_COLUMNS,
            "observed": columns,
        },
        "expected_row_count": {
            "passed": rows == expected_rows,
            "expected": expected_rows,
            "observed": rows,
        },
        "biosample_ids": {
            "unique_nonempty_ids": len(biosamples),
            "missing_or_empty_ids": missing_biosample_count,
            "duplicate_id_count": len(duplicate_ids),
            "duplicate_extra_rows": sum(count - 1 for count in duplicate_ids.values()),
        },
        "assembly_accessions": {"missing_or_empty": missing_assembly_count},
        "cluster_assignment": {
            "clustered_records": sum(clusters.values()),
            "unclustered_records": rows - sum(clusters.values()),
            "unique_genomic_clusters": len(clusters),
            "cluster_size_distribution": {
                "min": min(cluster_sizes) if cluster_sizes else None,
                "q25_nearest_rank": _quantile(cluster_sizes, 0.25),
                "median_nearest_rank": _quantile(cluster_sizes, 0.50),
                "q75_nearest_rank": _quantile(cluster_sizes, 0.75),
                "max": max(cluster_sizes) if cluster_sizes else None,
                "top_10_clusters": [
                    {"erd_group": group, "records": size}
                    for group, size in sorted(clusters.items(), key=lambda x: (-x[1], x[0]))[:10]
                ],
            },
        },
        "core_genes_json": {
            "valid_json_array_rows": json_array_rows,
            "invalid_json_rows": invalid_json_rows,
            "empty_arrays": empty_call_arrays,
            "malformed_entry_count": malformed_entry_count,
            "malformed_examples": malformed_examples,
            "core_gene_count_mismatched_rows": count_mismatch_rows,
            "core_gene_count_unparseable_rows": count_unparseable_rows,
            "sum_reported_number_core_amr_genes": core_count_sum,
            "observed_call_entries": sum(method_calls.values()),
        },
        "detection_methods": {
            "expected_methods": sorted(CORE_DETECTION_METHODS),
            "call_counts": dict(sorted(method_calls.items())),
            "unique_gene_counts": {key: len(value) for key, value in sorted(method_genes.items())},
            "unexpected_method_call_counts": dict(sorted(unexpected_method_calls.items())),
            "gene_call_counts": dict(sorted(gene_calls.items())),
        },
        "csv_shape": {"rows_with_extra_fields": csv_extra_field_rows},
    }
    failures = []
    if not actual_columns_match:
        failures.append("CSV columns do not match the expected schema")
    if rows != expected_rows:
        failures.append(f"row count {rows} does not match expected {expected_rows}")
    if csv_extra_field_rows:
        failures.append(f"{csv_extra_field_rows} row(s) contain extra CSV fields")
    if invalid_json_rows:
        failures.append(f"{invalid_json_rows} row(s) contain invalid JSON")
    if malformed_entry_count:
        failures.append(f"{malformed_entry_count} malformed gene-call entry/entries")
    if unexpected_method_calls:
        failures.append("unexpected core gene-call detection method(s) found")
    if count_mismatch_rows:
        failures.append(f"{count_mismatch_rows} row(s) disagree with number_core_amr_genes")
    if count_unparseable_rows:
        failures.append(f"{count_unparseable_rows} row(s) have unparseable number_core_amr_genes")

    return {
        "input_file": str(input_path),
        "expected_row_count": expected_rows,
        "status": "passed" if not failures else "failed",
        "failures": failures,
        "checks": checks,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("data/raw/kp_amr_primary.csv"))
    parser.add_argument("--output", type=Path, default=Path("outputs/primary_data_validation.json"))
    parser.add_argument("--expected-rows", type=int, default=EXPECTED_ROW_COUNT)
    args = parser.parse_args(argv)

    try:
        report = validate_csv(args.input, args.expected_rows)
    except ValueError as exc:
        print(f"Validation error: {exc}", file=sys.stderr)
        return 2
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Validation {report['status']}: {args.input} -> {args.output}")
    for failure in report["failures"]:
        print(f"ERROR: {failure}", file=sys.stderr)
    return 0 if report["status"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
