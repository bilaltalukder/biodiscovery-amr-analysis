#!/usr/bin/env python3
"""Summarize gene prevalence and E2 small-cluster weights from fixed outputs.

This script reads existing preprocessing outputs only. It does not alter the
preprocessing outputs, gene eligibility, pair set, or calculate associations.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import statistics
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable


EXPECTED_SAMPLE_COUNT = 83_023
EXPECTED_ELIGIBLE_GENE_COUNT = 48
EXPECTED_PAIR_COUNT = 1_128


@dataclass(frozen=True)
class SampleCall:
    biosample_acc: str
    erd_group: str | None
    complete_gene_ids: frozenset[str]
    unevaluable_gene_ids: frozenset[str]


def calculate_record_level_prevalence(
    samples: Iterable[SampleCall], eligible_gene_ids: Iterable[str]
) -> list[dict[str, Any]]:
    """Return complete-positive prevalence by gene and cluster stratum.

    Only COMPLETE-positive BioSamples enter the numerator. Calls listed as
    unevaluable are omitted from the denominator. A sample-gene call in
    neither sparse list is counted as no reported detection, not as proven
    biological absence.
    """
    sample_rows = list(samples)
    genes = sorted(set(eligible_gene_ids))
    strata = {
        "clustered": [sample for sample in sample_rows if sample.erd_group],
        "unclustered": [sample for sample in sample_rows if not sample.erd_group],
        "all": sample_rows,
    }
    results: list[dict[str, Any]] = []
    for gene in genes:
        for stratum, stratum_samples in strata.items():
            total = len(stratum_samples)
            positive = sum(gene in sample.complete_gene_ids for sample in stratum_samples)
            unevaluable = sum(
                gene in sample.unevaluable_gene_ids for sample in stratum_samples
            )
            if any(
                gene in sample.complete_gene_ids
                and gene in sample.unevaluable_gene_ids
                for sample in stratum_samples
            ):
                raise ValueError(
                    f"gene {gene!r} is both COMPLETE and unevaluable in a BioSample"
                )
            evaluable = total - unevaluable
            if positive > evaluable:
                raise ValueError(
                    f"gene {gene!r} has more COMPLETE-positive than evaluable BioSamples"
                )
            results.append(
                {
                    "gene_id": gene,
                    "stratum": stratum,
                    "total_biosamples": total,
                    "complete_positive_biosamples": positive,
                    "unevaluable_biosamples": unevaluable,
                    "evaluable_biosamples": evaluable,
                    "no_reported_detection_biosamples": evaluable - positive,
                    "prevalence": positive / evaluable if evaluable else None,
                }
            )
    return results


def calculate_pair_cluster_weight_diagnostic(
    samples: Iterable[SampleCall],
    pairs: Iterable[tuple[str, str]],
    eligible_gene_ids: Iterable[str],
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Count pair-evaluable clusters by n and summarize E2 cluster weights.

    Each pair-evaluable cluster contributes one cluster-equivalent of total
    E2 weight, regardless of whether one, two, or more BioSamples are
    evaluable for that pair. No gene co-detection or association quantity is
    calculated.
    """
    genes = set(eligible_gene_ids)
    pair_rows = list(pairs)
    by_cluster: dict[str, list[SampleCall]] = defaultdict(list)
    for sample in samples:
        if sample.erd_group:
            by_cluster[sample.erd_group].append(sample)

    results: list[dict[str, Any]] = []
    for gene_a, gene_b in pair_rows:
        if gene_a not in genes or gene_b not in genes or gene_a == gene_b:
            raise ValueError(f"invalid eligible pair: {gene_a!r}, {gene_b!r}")
        n_one = n_two = n_three_plus = 0
        for cluster_samples in by_cluster.values():
            evaluable_count = sum(
                gene_a not in sample.unevaluable_gene_ids
                and gene_b not in sample.unevaluable_gene_ids
                for sample in cluster_samples
            )
            if evaluable_count == 1:
                n_one += 1
            elif evaluable_count == 2:
                n_two += 1
            elif evaluable_count >= 3:
                n_three_plus += 1
        total = n_one + n_two + n_three_plus
        small = n_one + n_two
        results.append(
            {
                "gene_a": gene_a,
                "gene_b": gene_b,
                "clusters_1_evaluable_biosample": n_one,
                "clusters_2_evaluable_biosamples": n_two,
                "clusters_3plus_evaluable_biosamples": n_three_plus,
                "total_pair_evaluable_clusters": total,
                "clusters_1or2_evaluable_biosamples": small,
                "e2_weight_percent_from_clusters_1or2": (
                    100 * small / total if total else None
                ),
            }
        )

    pooled_one = sum(row["clusters_1_evaluable_biosample"] for row in results)
    pooled_two = sum(row["clusters_2_evaluable_biosamples"] for row in results)
    pooled_three_plus = sum(
        row["clusters_3plus_evaluable_biosamples"] for row in results
    )
    pooled_total = pooled_one + pooled_two + pooled_three_plus
    per_pair_percentages = [
        row["e2_weight_percent_from_clusters_1or2"]
        for row in results
        if row["e2_weight_percent_from_clusters_1or2"] is not None
    ]
    summary = {
        "pair_count": len(results),
        "pair_cluster_cells_n1": pooled_one,
        "pair_cluster_cells_n2": pooled_two,
        "pair_cluster_cells_n3plus": pooled_three_plus,
        "total_pair_cluster_cells": pooled_total,
        "pair_cluster_cells_n1or2": pooled_one + pooled_two,
        "pooled_e2_weight_percent_from_clusters_1or2": (
            100 * (pooled_one + pooled_two) / pooled_total if pooled_total else None
        ),
        "per_pair_percent_min": min(per_pair_percentages),
        "per_pair_percent_median": statistics.median(per_pair_percentages),
        "per_pair_percent_max": max(per_pair_percentages),
    }
    return results, summary


def _read_json_id_array(value: str, column: str, biosample: str) -> frozenset[str]:
    try:
        parsed = json.loads(value)
    except json.JSONDecodeError as exc:
        raise ValueError(f"BioSample {biosample}: invalid {column} JSON: {exc}") from exc
    if not isinstance(parsed, list) or any(not isinstance(item, str) for item in parsed):
        raise ValueError(f"BioSample {biosample}: {column} must be a JSON string array")
    return frozenset(parsed)


def load_preprocessing_outputs(
    sample_calls_path: Path, eligibility_path: Path, pairs_path: Path
) -> tuple[list[SampleCall], list[str], list[tuple[str, str]]]:
    """Read and validate the existing fixed preprocessing outputs."""
    with sample_calls_path.open(newline="", encoding="utf-8-sig") as handle:
        sample_rows = list(csv.DictReader(handle))
    samples: list[SampleCall] = []
    seen: set[str] = set()
    for row in sample_rows:
        biosample = row["biosample_acc"]
        if biosample in seen:
            raise ValueError(f"duplicate BioSample in preprocessing output: {biosample}")
        seen.add(biosample)
        complete = _read_json_id_array(
            row["complete_gene_ids"], "complete_gene_ids", biosample
        )
        unevaluable = _read_json_id_array(
            row["unevaluable_gene_ids"], "unevaluable_gene_ids", biosample
        )
        if complete.intersection(unevaluable):
            raise ValueError(f"BioSample {biosample}: COMPLETE and unevaluable IDs overlap")
        samples.append(
            SampleCall(
                biosample_acc=biosample,
                erd_group=row["erd_group"].strip() or None,
                complete_gene_ids=complete,
                unevaluable_gene_ids=unevaluable,
            )
        )
    if len(samples) != EXPECTED_SAMPLE_COUNT:
        raise ValueError(
            f"expected {EXPECTED_SAMPLE_COUNT:,} sample rows, observed {len(samples):,}"
        )

    with eligibility_path.open(newline="", encoding="utf-8-sig") as handle:
        eligibility_rows = list(csv.DictReader(handle))
    genes = sorted(
        row["gene_id"] for row in eligibility_rows if row["eligible"].lower() == "true"
    )
    if len(genes) != EXPECTED_ELIGIBLE_GENE_COUNT or len(set(genes)) != len(genes):
        raise ValueError(
            f"expected {EXPECTED_ELIGIBLE_GENE_COUNT} unique eligible genes, observed {len(genes)}"
        )

    with pairs_path.open(newline="", encoding="utf-8-sig") as handle:
        pairs = [(row["gene_a"], row["gene_b"]) for row in csv.DictReader(handle)]
    expected_pairs = list(itertools.combinations(genes, 2))
    if len(pairs) != EXPECTED_PAIR_COUNT or pairs != expected_pairs:
        raise ValueError(
            "eligible pair output is not exactly the fixed unordered pair set "
            f"({EXPECTED_PAIR_COUNT:,} expected pairs)"
        )
    return samples, genes, pairs


def _write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            output = dict(row)
            if output.get("prevalence") is not None:
                output["prevalence"] = f"{output['prevalence']:.12g}"
            if output.get("e2_weight_percent_from_clusters_1or2") is not None:
                output["e2_weight_percent_from_clusters_1or2"] = (
                    f"{output['e2_weight_percent_from_clusters_1or2']:.8f}"
                )
            writer.writerow(output)


def _prevalence_report(rows: list[dict[str, Any]]) -> str:
    by_gene: dict[str, dict[str, dict[str, Any]]] = defaultdict(dict)
    for row in rows:
        by_gene[row["gene_id"]][row["stratum"]] = row
    lines = [
        "# Record-Level COMPLETE Gene Prevalence",
        "",
        "Calculated from the existing sparse preprocessing output; no source or preprocessing data were changed.",
        "",
        "For each gene and stratum, prevalence is COMPLETE-positive BioSamples divided by evaluable BioSamples. Calls listed in `unevaluable_gene_ids` are excluded from the denominator. A gene in neither sparse list is a no-reported-detection call under the operational definition, not confirmed biological absence.",
        "",
        "| Gene ID | Clustered: positive / evaluable (prevalence) | Unclustered: positive / evaluable (prevalence) | All: positive / evaluable (prevalence) |",
        "|---|---:|---:|---:|",
    ]
    for gene in sorted(by_gene):
        cells = []
        for stratum in ("clustered", "unclustered", "all"):
            row = by_gene[gene][stratum]
            percent = "NA" if row["prevalence"] is None else f"{row['prevalence']:.4%}"
            cells.append(
                f"{row['complete_positive_biosamples']:,} / "
                f"{row['evaluable_biosamples']:,} ({percent})"
            )
        lines.append(f"| `{gene}` | {cells[0]} | {cells[1]} | {cells[2]} |")
    lines.extend(
        [
            "",
            "The accompanying CSV also reports total BioSamples, unevaluable BioSamples, and evaluable no-reported-detection counts for each stratum.",
            "",
        ]
    )
    return "\n".join(lines)


def _weight_report(summary: dict[str, Any]) -> str:
    return "\n".join(
        [
            "# E2 Small-Cluster Weight Diagnostic",
            "",
            "This is a pair-specific evaluability and weight-concentration diagnostic only. It does not calculate gene-pair associations or change E2 weights.",
            "",
            "For each fixed eligible gene pair and each NCBI-defined genomic cluster, the number of BioSamples evaluable for both genes was counted. A pair-evaluable cluster contributes total E2 weight 1 whether it contains one, two, or more evaluable BioSamples.",
            "",
            f"The fixed set contains {summary['pair_count']:,} pairs. Across all pair–cluster combinations with at least one pair-evaluable BioSample, {summary['pair_cluster_cells_n1']:,} have one evaluable BioSample, {summary['pair_cluster_cells_n2']:,} have two, and {summary['pair_cluster_cells_n3plus']:,} have three or more.",
            "",
            f"Pooled E2 cluster-equivalent weight from one- or two-sample strata: {summary['pair_cluster_cells_n1or2']:,} / {summary['total_pair_cluster_cells']:,} = **{summary['pooled_e2_weight_percent_from_clusters_1or2']:.2f}%**.",
            "",
            f"Per-pair percentage of E2 weight from one- or two-sample strata: minimum **{summary['per_pair_percent_min']:.2f}%**, median **{summary['per_pair_percent_median']:.2f}%**, maximum **{summary['per_pair_percent_max']:.2f}%**.",
            "",
            "This concentration is a diagnostic and limitation to report; it does not by itself show that E2 is invalid. Small clusters were retained and E2 weights were not altered. The per-pair counts are in `e2_small_cluster_weight_by_pair.csv`.",
            "",
        ]
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sample-calls",
        type=Path,
        default=Path("outputs/preprocessed_sample_gene_calls.csv"),
    )
    parser.add_argument(
        "--eligibility",
        type=Path,
        default=Path("outputs/preprocessed_gene_eligibility.csv"),
    )
    parser.add_argument(
        "--pairs", type=Path, default=Path("outputs/preprocessed_gene_pairs.csv")
    )
    parser.add_argument("--output-dir", type=Path, default=Path("outputs"))
    args = parser.parse_args(argv)
    try:
        samples, genes, pairs = load_preprocessing_outputs(
            args.sample_calls, args.eligibility, args.pairs
        )
        prevalence_rows = calculate_record_level_prevalence(samples, genes)
        pair_rows, weight_summary = calculate_pair_cluster_weight_diagnostic(
            samples, pairs, genes
        )
    except (OSError, KeyError, ValueError) as exc:
        print(f"Diagnostic error: {exc}", file=sys.stderr)
        return 2

    args.output_dir.mkdir(parents=True, exist_ok=True)
    prevalence_csv = args.output_dir / "record_level_gene_prevalence.csv"
    _write_csv(
        prevalence_csv,
        prevalence_rows,
        [
            "gene_id",
            "stratum",
            "total_biosamples",
            "complete_positive_biosamples",
            "unevaluable_biosamples",
            "evaluable_biosamples",
            "no_reported_detection_biosamples",
            "prevalence",
        ],
    )
    prevalence_md = args.output_dir / "record_level_gene_prevalence.md"
    prevalence_md.write_text(_prevalence_report(prevalence_rows), encoding="utf-8")

    pair_csv = args.output_dir / "e2_small_cluster_weight_by_pair.csv"
    _write_csv(
        pair_csv,
        pair_rows,
        [
            "gene_a",
            "gene_b",
            "clusters_1_evaluable_biosample",
            "clusters_2_evaluable_biosamples",
            "clusters_3plus_evaluable_biosamples",
            "total_pair_evaluable_clusters",
            "clusters_1or2_evaluable_biosamples",
            "e2_weight_percent_from_clusters_1or2",
        ],
    )
    weight_md = args.output_dir / "e2_small_cluster_weight_diagnostic.md"
    weight_md.write_text(_weight_report(weight_summary), encoding="utf-8")
    print(
        f"Wrote prevalence for {len(genes)} eligible genes and E2 diagnostics "
        f"for {len(pairs)} fixed pairs; pooled small-cluster E2 weight "
        f"{weight_summary['pooled_e2_weight_percent_from_clusters_1or2']:.2f}%"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
