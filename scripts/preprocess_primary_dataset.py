#!/usr/bin/env python3
"""Preprocess the frozen primary export into sparse gene-call data products."""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

try:  # Support both direct execution and import from the test suite.
    from .validate_primary_dataset import (
        CORE_DETECTION_METHODS,
        EXPECTED_ROW_COUNT,
        parse_core_genes_json,
    )
except ImportError:  # pragma: no cover - used by `python scripts/...py`
    from validate_primary_dataset import (
        CORE_DETECTION_METHODS,
        EXPECTED_ROW_COUNT,
        parse_core_genes_json,
    )


EXCLUDED_METHODS = CORE_DETECTION_METHODS - {"COMPLETE"}
MIN_EVALUABLE_CLUSTERS = 30
MIN_CLUSTER_WEIGHTED_PREVALENCE = 0.05
MAX_CLUSTER_WEIGHTED_PREVALENCE = 0.95


@dataclass
class SampleCalls:
    biosample_acc: str
    erd_group: str | None
    complete_genes: set[str]
    excluded_genes: set[str]


def parse_core_gene_calls(raw_json: str) -> tuple[set[str], set[str], Counter[str]]:
    """Return COMPLETE gene IDs, excluded-call IDs, and method call counts.

    Gene identifiers are preserved exactly as provided. The second set is
    unevaluable evidence and must not be interpreted as confirmed absence.
    """
    calls, errors = parse_core_genes_json(raw_json)
    if errors:
        raise ValueError("; ".join(errors))
    complete: set[str] = set()
    excluded: set[str] = set()
    method_counts: Counter[str] = Counter()
    for gene, method in calls:
        if method not in CORE_DETECTION_METHODS:
            raise ValueError(f"unexpected detection method {method!r}")
        method_counts[method] += 1
        if method == "COMPLETE":
            complete.add(gene)
        else:
            excluded.add(gene)
    return complete, excluded, method_counts


def build_gene_eligibility(
    samples: Iterable[SampleCalls],
    gene_ids: Iterable[str],
    min_evaluable_clusters: int = MIN_EVALUABLE_CLUSTERS,
    min_prevalence: float = MIN_CLUSTER_WEIGHTED_PREVALENCE,
    max_prevalence: float = MAX_CLUSTER_WEIGHTED_PREVALENCE,
) -> list[dict[str, Any]]:
    """Apply protocol thresholds using an equal-weight mean across clusters.

    Within each cluster, prevalence is COMPLETE-positive BioSamples divided by
    evaluable BioSamples for that gene. A cluster with no evaluable BioSamples
    for a gene is omitted from that gene's prevalence denominator.
    """
    genes = sorted(set(gene_ids))
    cluster_sizes: Counter[str] = Counter()
    cluster_present: Counter[tuple[str, str]] = Counter()
    cluster_unevaluable: Counter[tuple[str, str]] = Counter()
    clustered_positive: Counter[str] = Counter()
    clustered_unevaluable: Counter[str] = Counter()

    for sample in samples:
        cluster = sample.erd_group
        if not cluster:
            continue
        cluster_sizes[cluster] += 1
        present = sample.complete_genes.intersection(genes)
        unevaluable = sample.excluded_genes.intersection(genes).difference(present)
        for gene in present:
            cluster_present[(gene, cluster)] += 1
            clustered_positive[gene] += 1
        for gene in unevaluable:
            cluster_unevaluable[(gene, cluster)] += 1
            clustered_unevaluable[gene] += 1

    results: list[dict[str, Any]] = []
    for gene in genes:
        evaluable_clusters = 0
        evaluable_samples = 0
        cluster_prevalence_sum = 0.0
        for cluster, cluster_size in cluster_sizes.items():
            n_unevaluable = cluster_unevaluable[(gene, cluster)]
            n_evaluable = cluster_size - n_unevaluable
            if n_evaluable <= 0:
                continue
            evaluable_clusters += 1
            evaluable_samples += n_evaluable
            cluster_prevalence_sum += cluster_present[(gene, cluster)] / n_evaluable

        prevalence = (
            cluster_prevalence_sum / evaluable_clusters if evaluable_clusters else None
        )
        reasons: list[str] = []
        if evaluable_clusters < min_evaluable_clusters:
            reasons.append("fewer_than_minimum_evaluable_clusters")
        if prevalence is None or prevalence < min_prevalence:
            reasons.append("cluster_weighted_prevalence_below_minimum")
        if prevalence is None or prevalence > max_prevalence:
            reasons.append("cluster_weighted_prevalence_above_maximum")
        results.append(
            {
                "gene_id": gene,
                "complete_positive_biosamples_clustered": clustered_positive[gene],
                "unevaluable_biosamples_clustered": clustered_unevaluable[gene],
                "evaluable_biosamples_clustered": evaluable_samples,
                "evaluable_cluster_count": evaluable_clusters,
                "cluster_weighted_prevalence": prevalence,
                "eligible": not reasons,
                "exclusion_reasons": ";".join(reasons),
            }
        )
    return results


def eligible_gene_pairs(gene_ids: Iterable[str]) -> list[tuple[str, str]]:
    """Return every unordered pair from the fixed eligible gene set."""
    return list(itertools.combinations(sorted(set(gene_ids)), 2))


def load_samples(input_path: Path, expected_rows: int = EXPECTED_ROW_COUNT) -> tuple[list[SampleCalls], Counter[str]]:
    samples: list[SampleCalls] = []
    methods: Counter[str] = Counter()
    seen_biosamples: set[str] = set()
    try:
        handle = input_path.open("r", newline="", encoding="utf-8-sig")
    except OSError as exc:
        raise ValueError(f"cannot open input CSV '{input_path}': {exc}") from exc

    with handle:
        reader = csv.DictReader(handle)
        required = {"biosample_acc", "erd_group", "core_genes_json"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(f"input CSV is missing required column(s): {', '.join(sorted(missing))}")
        for row_number, row in enumerate(reader, start=2):
            biosample = (row.get("biosample_acc") or "").strip()
            if not biosample:
                raise ValueError(f"CSV row {row_number}: biosample_acc is empty")
            if biosample in seen_biosamples:
                raise ValueError(
                    f"CSV row {row_number}: duplicate biosample_acc {biosample!r}; "
                    "preprocessing will not select or merge assemblies"
                )
            seen_biosamples.add(biosample)
            try:
                complete, excluded, row_methods = parse_core_gene_calls(
                    row.get("core_genes_json") or ""
                )
            except ValueError as exc:
                raise ValueError(f"CSV row {row_number} ({biosample}): {exc}") from exc
            methods.update(row_methods)
            cluster_value = (row.get("erd_group") or "").strip()
            samples.append(
                SampleCalls(
                    biosample_acc=biosample,
                    erd_group=cluster_value or None,
                    complete_genes=complete,
                    excluded_genes=excluded,
                )
            )

    if len(samples) != expected_rows:
        raise ValueError(
            f"input row count is {len(samples)}, expected {expected_rows}; "
            "use the frozen primary export or explicitly set --expected-rows"
        )
    return samples, methods


def _write_csv(path: Path, fieldnames: list[str], rows: Iterable[dict[str, Any]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def write_outputs(samples: list[SampleCalls], method_counts: Counter[str], output_dir: Path) -> dict[str, Any]:
    output_dir.mkdir(parents=True, exist_ok=True)
    gene_ids = sorted({gene for sample in samples for gene in sample.complete_genes})
    gene_id_set = set(gene_ids)
    registry = build_gene_eligibility(samples, gene_ids)
    eligible = [row["gene_id"] for row in registry if row["eligible"]]
    pairs = eligible_gene_pairs(eligible)

    sample_rows: list[dict[str, Any]] = []
    clustered_sample_count = 0
    unevaluable_clustered_calls = 0
    complete_clustered_calls = 0
    for sample in samples:
        present = sample.complete_genes.intersection(gene_id_set)
        unevaluable = sample.excluded_genes.intersection(gene_id_set).difference(present)
        clustered = sample.erd_group is not None
        if clustered:
            clustered_sample_count += 1
            complete_clustered_calls += len(present)
            unevaluable_clustered_calls += len(unevaluable)
        sample_rows.append(
            {
                "biosample_acc": sample.biosample_acc,
                "erd_group": sample.erd_group or "",
                "complete_gene_ids": json.dumps(sorted(present), separators=(",", ":")),
                "unevaluable_gene_ids": json.dumps(sorted(unevaluable), separators=(",", ":")),
            }
        )

    _write_csv(
        output_dir / "preprocessed_sample_gene_calls.csv",
        ["biosample_acc", "erd_group", "complete_gene_ids", "unevaluable_gene_ids"],
        sample_rows,
    )
    registry_rows = []
    for row in registry:
        registry_rows.append(
            {
                **row,
                "cluster_weighted_prevalence": (
                    "" if row["cluster_weighted_prevalence"] is None
                    else f"{row['cluster_weighted_prevalence']:.12g}"
                ),
            }
        )
    _write_csv(
        output_dir / "preprocessed_gene_eligibility.csv",
        [
            "gene_id",
            "complete_positive_biosamples_clustered",
            "unevaluable_biosamples_clustered",
            "evaluable_biosamples_clustered",
            "evaluable_cluster_count",
            "cluster_weighted_prevalence",
            "eligible",
            "exclusion_reasons",
        ],
        registry_rows,
    )
    _write_csv(
        output_dir / "preprocessed_gene_pairs.csv",
        ["gene_a", "gene_b"],
        ({"gene_a": first, "gene_b": second} for first, second in pairs),
    )

    clusters = {sample.erd_group for sample in samples if sample.erd_group is not None}
    unclustered = len(samples) - clustered_sample_count
    target_cells = clustered_sample_count * len(gene_ids)
    evaluable_cells = target_cells - unevaluable_clustered_calls
    no_report_cells = evaluable_cells - complete_clustered_calls
    metrics = {
        "sample_count": len(samples),
        "unique_biosample_count": len({sample.biosample_acc for sample in samples}),
        "clustered_sample_count": clustered_sample_count,
        "unclustered_sample_count": unclustered,
        "unique_cluster_count": len(clusters),
        "complete_gene_identifier_count": len(gene_ids),
        "eligible_gene_count": len(eligible),
        "eligible_gene_pair_count": len(pairs),
        "clustered_gene_sample_cells": target_cells,
        "evaluable_clustered_gene_calls": evaluable_cells,
        "unevaluable_clustered_gene_calls": unevaluable_clustered_calls,
        "complete_positive_clustered_gene_calls": complete_clustered_calls,
        "no_report_clustered_gene_calls": no_report_cells,
        "detection_method_call_counts": dict(sorted(method_counts.items())),
        "excluded_method_call_counts": {
            method: method_counts.get(method, 0) for method in sorted(EXCLUDED_METHODS)
        },
        "min_evaluable_clusters": MIN_EVALUABLE_CLUSTERS,
        "min_cluster_weighted_prevalence": MIN_CLUSTER_WEIGHTED_PREVALENCE,
        "max_cluster_weighted_prevalence": MAX_CLUSTER_WEIGHTED_PREVALENCE,
    }
    report_path = output_dir / "preprocessing_report.md"
    excluded_text = "\n".join(
        f"| `{method}` | {count:,} |" for method, count in metrics["excluded_method_call_counts"].items()
    )
    report_path.write_text(
        "\n".join(
            [
                "# Primary Dataset Preprocessing Report",
                "",
                "## Scope",
                "",
                "This stage parses the frozen primary export and prepares a sparse gene-call representation. It does not calculate association statistics.",
                "",
                "The analysis includes `COMPLETE` core AMR detections, which may be acquired or intrinsic. `COMPLETE` describes detection status, not determinant origin. POINT and incomplete calls without a `COMPLETE` call for the same gene are excluded from primary presence/absence analysis and treated as unevaluable. `COMPLETE` takes precedence if both complete and excluded calls for the same ID occur in a sample.",
                "",
                "The sample output stores JSON arrays of `complete_gene_ids` and `unevaluable_gene_ids`; a candidate gene in neither array has no reported detection under this operational definition, not proven biological absence. All exact gene IDs are retained from the source strings; no name normalization is applied.",
                "",
                "## Dataset counts",
                "",
                "| Measure | Count |",
                "|---|---:|",
                f"| BioSample records | {metrics['sample_count']:,} |",
                f"| Unique BioSamples | {metrics['unique_biosample_count']:,} |",
                f"| Clustered BioSamples | {clustered_sample_count:,} |",
                f"| Unclustered BioSamples | {unclustered:,} |",
                f"| Distinct non-empty `erd_group` clusters | {len(clusters):,} |",
                f"| Gene identifiers with at least one `COMPLETE` call | {len(gene_ids):,} |",
                f"| Eligible genes | {len(eligible):,} |",
                f"| Eligible unordered gene pairs | {len(pairs):,} |",
                f"| Clustered sample-gene cells in candidate gene universe | {target_cells:,} |",
                f"| Evaluable clustered sample-gene calls | {evaluable_cells:,} |",
                f"| Unevaluable clustered sample-gene calls | {unevaluable_clustered_calls:,} |",
                f"| `COMPLETE` positive clustered calls | {complete_clustered_calls:,} |",
                f"| Evaluable no-reported-detection calls in clustered sample-gene cells | {no_report_cells:,} |",
                "",
                "## Excluded call entries",
                "",
                "These are entry counts from `core_genes_json`; excluded calls are not converted to gene absence.",
                "",
                "| Method | Call entries |",
                "|---|---:|",
                excluded_text,
                "",
                "## Eligibility rule",
                "",
                f"Eligibility requires at least {MIN_EVALUABLE_CLUSTERS} distinct clusters with evaluable calls and equal-cluster-weighted prevalence between {MIN_CLUSTER_WEIGHTED_PREVALENCE:.0%} and {MAX_CLUSTER_WEIGHTED_PREVALENCE:.0%}, inclusive. Within each cluster, prevalence is the fraction of evaluable BioSamples with a `COMPLETE` call; the gene prevalence is the arithmetic mean across clusters with at least one evaluable BioSample. Unclustered BioSamples are retained in the sample output but are excluded from gene eligibility and pair construction.",
                "",
                "## Outputs",
                "",
                "- `preprocessed_sample_gene_calls.csv`: one sparse row per BioSample with `erd_group`, COMPLETE presence IDs, and unevaluable IDs.",
                "- `preprocessed_gene_eligibility.csv`: cluster-level evaluability, prevalence, eligibility, and exclusion reasons for each candidate gene.",
                "- `preprocessed_gene_pairs.csv`: every unordered pair among eligible genes; no association estimates are calculated.",
                "",
                "## Interpretation and limitations",
                "",
                "The candidate gene universe is derived from IDs with at least one `COMPLETE` call anywhere in the export. Excluded-method IDs without any `COMPLETE` call are counted in the method summary but do not become candidate gene columns. Eligible genes include COMPLETE core detections regardless of acquired or intrinsic origin; origin is not classified. Gene co-detection does not establish phenotypic resistance, physical linkage, horizontal transfer, or causation. The protocol specifies cluster-weighted prevalence but not its single-gene computation in a separate formula; the equal-cluster average described above operationalizes that requirement and should be reviewed before confirmatory association analysis.",
                "",
            ]
        ),
        encoding="utf-8",
    )
    return metrics


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("data/raw/kp_amr_primary.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("outputs"))
    parser.add_argument("--expected-rows", type=int, default=EXPECTED_ROW_COUNT)
    args = parser.parse_args(argv)
    try:
        samples, methods = load_samples(args.input, expected_rows=args.expected_rows)
        metrics = write_outputs(samples, methods, args.output_dir)
    except ValueError as exc:
        print(f"Preprocessing error: {exc}", file=sys.stderr)
        return 2
    print(
        "Preprocessing complete: "
        f"{metrics['sample_count']:,} BioSamples, "
        f"{metrics['unique_cluster_count']:,} clusters, "
        f"{metrics['complete_gene_identifier_count']:,} candidate genes, "
        f"{metrics['eligible_gene_pair_count']:,} eligible pairs"
    )
    print(f"Outputs: {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
