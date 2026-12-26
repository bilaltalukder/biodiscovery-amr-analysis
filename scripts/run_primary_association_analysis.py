#!/usr/bin/env python3
"""Run the pre-specified BioDiscovery pairwise association analysis.

The script reads the fixed sparse preprocessing outputs and never edits them.
NumPy is the only third-party runtime dependency. All random procedures use
documented fixed seeds. No p-values or significance tests are calculated.
"""

from __future__ import annotations

import argparse
import csv
import math
import statistics
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np

try:
    from .summarize_preassociation_diagnostics import (
        EXPECTED_ELIGIBLE_GENE_COUNT,
        EXPECTED_PAIR_COUNT,
        EXPECTED_SAMPLE_COUNT,
        SampleCall,
        load_preprocessing_outputs,
    )
except ImportError:  # pragma: no cover - direct script execution
    from summarize_preassociation_diagnostics import (
        EXPECTED_ELIGIBLE_GENE_COUNT,
        EXPECTED_PAIR_COUNT,
        EXPECTED_SAMPLE_COUNT,
        SampleCall,
        load_preprocessing_outputs,
    )


BOOTSTRAP_REPLICATES = 2_000
BOOTSTRAP_SEED = 20_261_226
BASELINE_DRAWS = 200
BASELINE_SEED = 20_261_227
PRIMARY_CELL_THRESHOLD = 5.0
SENSITIVITY_CELL_THRESHOLD = 10.0
INTERVAL_INSTABILITY_RATE = 0.01
BASELINE_MINIMUM_N = 2
Z_975 = 1.959963984540054
CELL_NAMES = ("11", "10", "01", "00")


def log_odds_ratio(cells: Sequence[float]) -> float:
    """Return the uncorrected log OR, with extended-real zero-cell handling."""
    if len(cells) != 4:
        raise ValueError("a 2x2 table must contain cells in 11, 10, 01, 00 order")
    c11, c10, c01, c00 = (float(value) for value in cells)
    if any(not math.isfinite(value) or value < 0 for value in (c11, c10, c01, c00)):
        raise ValueError("2x2 cells must be finite and non-negative")
    numerator_positive = c11 > 0 and c00 > 0
    denominator_positive = c10 > 0 and c01 > 0
    if numerator_positive and denominator_positive:
        return math.log(c11) + math.log(c00) - math.log(c10) - math.log(c01)
    if numerator_positive:
        return math.inf
    if denominator_positive:
        return -math.inf
    return math.nan


def delta_log_odds_ratio(e1: float, e2: float) -> float:
    """Return E2-E1, preserving undefined infinity-minus-infinity cases."""
    if math.isnan(e1) or math.isnan(e2):
        return math.nan
    with np.errstate(invalid="ignore"):
        result = float(np.subtract(e2, e1))
    return result


def round_half_up(value: float) -> int:
    """Round a non-negative value to nearest integer, ties upward."""
    if not math.isfinite(value) or value < 0:
        raise ValueError("round-half-up input must be finite and non-negative")
    return math.floor(value + 0.5)


def e2_cells_estimable(cells: Sequence[float], threshold: float = PRIMARY_CELL_THRESHOLD) -> bool:
    """Whether all four E2 weighted cells meet the specified threshold."""
    return len(cells) == 4 and all(float(value) >= threshold for value in cells)


def select_from_shared_order(
    shared_order: np.ndarray, pair_evaluable_indices: np.ndarray, target_n: int
) -> np.ndarray:
    """Take the first pair-evaluable indices from one shared record ordering."""
    eligible = np.zeros(len(shared_order), dtype=np.bool_)
    eligible[pair_evaluable_indices] = True
    return shared_order[eligible[shared_order]][:target_n]


def baseline_sample_size(target: float, pair_n: int) -> tuple[int | None, str, bool]:
    """Round-half-up, require 2, cap at Np-1; return n/status/capped."""
    if pair_n < 3:
        return None, "invalid_pair_n_below_3", False
    if not math.isfinite(target) or target < 0:
        return None, "invalid_target", False
    rounded = round_half_up(target)
    at_least_two = max(BASELINE_MINIMUM_N, rounded)
    capped = at_least_two > pair_n - 1
    return min(at_least_two, pair_n - 1), "valid", capped


def nearest_rank_interval(values: Sequence[float]) -> tuple[float, float, str]:
    """Nearest-rank 2.5/97.5% interval over all defined extended-real values.

    Undefined values are never removed: any undefined value makes this
    interval unavailable. Infinities remain valid sorted order statistics.
    """
    array = np.asarray(values, dtype=np.float64)
    if array.size == 0:
        return math.nan, math.nan, "unavailable_no_replicates"
    if np.isnan(array).any():
        return math.nan, math.nan, "unavailable_undefined_replicate"
    if np.isneginf(array).any() or np.isposinf(array).any():
        if np.isinf(array).any() and int(np.isinf(array).sum()) / array.size > INTERVAL_INSTABILITY_RATE:
            unstable = True
        else:
            unstable = False
    else:
        unstable = False
    ordered = np.sort(array)
    lower_rank = max(1, math.ceil(0.025 * array.size))
    upper_rank = max(1, math.ceil(0.975 * array.size))
    status = "unstable_infinite_rate" if unstable else "available"
    return float(ordered[lower_rank - 1]), float(ordered[upper_rank - 1]), status


def _classify_vectorized(cells: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized uncorrected logOR and status code (0 finite, 1 inf, 2 undef)."""
    values = np.asarray(cells, dtype=np.float64)
    if values.shape[-1] != 4:
        raise ValueError("last dimension of cells must have size four")
    c11, c10, c01, c00 = (values[..., i] for i in range(4))
    numerator_positive = (c11 > 0) & (c00 > 0)
    denominator_positive = (c10 > 0) & (c01 > 0)
    finite = numerator_positive & denominator_positive
    plus_inf = numerator_positive & ~denominator_positive
    minus_inf = ~numerator_positive & denominator_positive
    out = np.full(c11.shape, np.nan, dtype=np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        out[finite] = (
            np.log(c11[finite]) + np.log(c00[finite])
            - np.log(c10[finite]) - np.log(c01[finite])
        )
    out[plus_inf] = np.inf
    out[minus_inf] = -np.inf
    status = np.full(c11.shape, 2, dtype=np.uint8)
    status[finite] = 0
    status[plus_inf | minus_inf] = 1
    return out, status


def _cell_index(first_positive: np.ndarray, second_positive: np.ndarray) -> np.ndarray:
    """Encode 11, 10, 01, 00 as integer indices 0, 1, 2, 3."""
    return np.where(
        first_positive,
        np.where(second_positive, 0, 1),
        np.where(second_positive, 2, 3),
    ).astype(np.int8)


def _sample_arrays(
    samples: Sequence[SampleCall], genes: Sequence[str]
) -> tuple[np.ndarray, np.ndarray, list[str], np.ndarray, np.ndarray]:
    gene_index = {gene: index for index, gene in enumerate(genes)}
    n = len(samples)
    positive = np.zeros((n, len(genes)), dtype=np.bool_)
    unevaluable = np.zeros((n, len(genes)), dtype=np.bool_)
    for sample_index, sample in enumerate(samples):
        for gene in sample.complete_gene_ids:
            if gene in gene_index:
                positive[sample_index, gene_index[gene]] = True
        for gene in sample.unevaluable_gene_ids:
            if gene in gene_index:
                unevaluable[sample_index, gene_index[gene]] = True
    if np.any(positive & unevaluable):
        raise ValueError("a sample-gene call is both COMPLETE and unevaluable")
    cluster_names = sorted({sample.erd_group for sample in samples if sample.erd_group})
    cluster_lookup = {name: index for index, name in enumerate(cluster_names)}
    cluster_index = np.full(n, -1, dtype=np.int32)
    for index, sample in enumerate(samples):
        if sample.erd_group:
            cluster_index[index] = cluster_lookup[sample.erd_group]
    cluster_sizes = np.bincount(cluster_index[cluster_index >= 0], minlength=len(cluster_names))
    return positive, unevaluable, cluster_names, cluster_index, cluster_sizes


def _pair_indices(pairs: Sequence[tuple[str, str]], genes: Sequence[str]) -> tuple[np.ndarray, np.ndarray]:
    gene_index = {gene: index for index, gene in enumerate(genes)}
    return (
        np.asarray([gene_index[a] for a, _ in pairs], dtype=np.int16),
        np.asarray([gene_index[b] for _, b in pairs], dtype=np.int16),
    )


def construct_pair_cluster_cells(
    positive: np.ndarray,
    unevaluable: np.ndarray,
    cluster_index: np.ndarray,
    pair_a: np.ndarray,
    pair_b: np.ndarray,
    cluster_count: int,
    include_samples: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]:
    """Build per-cluster E1 record counts, E2 cluster weights, and pair indices.

    Output cell order is 11, 10, 01, 00. For E2, each cluster's four cell
    contributions are its pair-evaluable record proportions and sum to 1.
    """
    pair_count = len(pair_a)
    record_cells = np.zeros((cluster_count, pair_count, 4), dtype=np.int32)
    pair_record_indices: list[np.ndarray] = []
    active = (cluster_index >= 0)
    if include_samples is not None:
        active &= include_samples
    for pair_i, (a_i, b_i) in enumerate(zip(pair_a, pair_b)):
        evaluable = active & ~unevaluable[:, a_i] & ~unevaluable[:, b_i]
        indices = np.flatnonzero(evaluable)
        pair_record_indices.append(indices)
        if indices.size == 0:
            continue
        cell = _cell_index(positive[indices, a_i], positive[indices, b_i])
        encoded = cluster_index[indices] * 4 + cell
        record_cells[:, pair_i, :] = np.bincount(
            encoded, minlength=cluster_count * 4
        ).reshape(cluster_count, 4)
    pair_ns = record_cells.sum(axis=2)
    weighted = np.zeros(record_cells.shape, dtype=np.float32)
    np.divide(
        record_cells,
        pair_ns[:, :, None],
        out=weighted,
        where=pair_ns[:, :, None] > 0,
        casting="unsafe",
    )
    return record_cells, weighted, pair_record_indices


def cells_for_record_indices(
    positive: np.ndarray,
    unevaluable: np.ndarray,
    pair_a: np.ndarray,
    pair_b: np.ndarray,
    selected: np.ndarray,
) -> np.ndarray:
    """Construct a record-level 2x2 table for every pair on selected rows."""
    output = np.zeros((len(pair_a), 4), dtype=np.int64)
    for pair_i, (a_i, b_i) in enumerate(zip(pair_a, pair_b)):
        valid = selected & ~unevaluable[:, a_i] & ~unevaluable[:, b_i]
        indices = np.flatnonzero(valid)
        if indices.size:
            cell = _cell_index(positive[indices, a_i], positive[indices, b_i])
            output[pair_i] = np.bincount(cell, minlength=4)
    return output


def _sample_logor_cells(cells: Sequence[float]) -> float:
    return log_odds_ratio(cells)


def _iid_interval(cells: Sequence[float], estimate: float) -> tuple[float, float, str]:
    if not math.isfinite(estimate) or any(float(value) <= 0 for value in cells):
        return math.nan, math.nan, "unavailable_zero_or_nonfinite_cell"
    standard_error = math.sqrt(sum(1.0 / float(value) for value in cells))
    return (
        estimate - Z_975 * standard_error,
        estimate + Z_975 * standard_error,
        "available",
    )


def _float_text(value: Any) -> Any:
    if value is None:
        return ""
    if isinstance(value, (bool, np.bool_)):
        return "true" if bool(value) else "false"
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    try:
        value = float(value)
    except (TypeError, ValueError):
        return value
    if math.isnan(value):
        return "UNDEFINED"
    if math.isinf(value):
        return "INF" if value > 0 else "-INF"
    return f"{value:.12g}"


def _write_csv(path: Path, fieldnames: Sequence[str], rows: Iterable[dict[str, Any]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: _float_text(value) for key, value in row.items()})


def _bootstrap_cells(
    record_cells: np.ndarray,
    weighted_cells: np.ndarray,
    seed: int,
    replicates: int = BOOTSTRAP_REPLICATES,
    pair_chunk_size: int = 96,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """One shared cluster multiplicity vector per replicate, for all pairs."""
    cluster_count, pair_count, _ = record_cells.shape
    rng = np.random.default_rng(seed)
    multiplicities = np.empty((replicates, cluster_count), dtype=np.float32)
    for replicate in range(replicates):
        draw = rng.integers(0, cluster_count, size=cluster_count, endpoint=False)
        multiplicities[replicate] = np.bincount(draw, minlength=cluster_count)
    e1_logs = np.full((replicates, pair_count), np.nan, dtype=np.float64)
    e2_logs = np.full_like(e1_logs, np.nan)
    delta_logs = np.full_like(e1_logs, np.nan)
    for start in range(0, pair_count, pair_chunk_size):
        stop = min(pair_count, start + pair_chunk_size)
        e1_flat = record_cells[:, start:stop, :].reshape(cluster_count, -1)
        e2_flat = weighted_cells[:, start:stop, :].reshape(cluster_count, -1)
        e1_resampled = multiplicities @ e1_flat
        e2_resampled = multiplicities @ e2_flat
        e1_cells = e1_resampled.reshape(replicates, stop - start, 4)
        e2_cells = e2_resampled.reshape(replicates, stop - start, 4)
        e1_chunk, _ = _classify_vectorized(e1_cells)
        e2_chunk, _ = _classify_vectorized(e2_cells)
        with np.errstate(invalid="ignore"):
            delta_chunk = e2_chunk - e1_chunk
        e1_logs[:, start:stop] = e1_chunk
        e2_logs[:, start:stop] = e2_chunk
        delta_logs[:, start:stop] = delta_chunk
    return e1_logs, e2_logs, delta_logs


def _summarize_bootstrap_vector(values: np.ndarray) -> dict[str, Any]:
    finite_count = int(np.isfinite(values).sum())
    infinite_count = int(np.isinf(values).sum())
    undefined_count = int(np.isnan(values).sum())
    lower, upper, interval_status = nearest_rank_interval(values)
    if undefined_count:
        interval_status = "unavailable_undefined_replicate"
        lower = upper = math.nan
    infinite_rate = infinite_count / values.size if values.size else math.nan
    undefined_rate = undefined_count / values.size if values.size else math.nan
    nonfinite_rate = (infinite_count + undefined_count) / values.size if values.size else math.nan
    infinite_rate_unstable = infinite_rate > INTERVAL_INSTABILITY_RATE
    unstable = nonfinite_rate > INTERVAL_INSTABILITY_RATE
    if infinite_rate_unstable and undefined_count == 0:
        interval_status = "unstable_infinite_rate"
    return {
        "attempted_replicates": int(values.size),
        "defined_replicates": finite_count + infinite_count,
        "finite_successful_replicates": finite_count,
        "infinite_replicates": infinite_count,
        "undefined_replicates": undefined_count,
        "infinite_rate": infinite_rate,
        "undefined_rate": undefined_rate,
        "combined_nonfinite_rate": nonfinite_rate,
        "infinite_rate_unstable": infinite_rate_unstable,
        "interval_lower": lower,
        "interval_upper": upper,
        "interval_status": interval_status,
        "interval_unstable": unstable,
    }


def _expected_independence(cells: Sequence[float]) -> list[float]:
    c11, c10, c01, c00 = (float(value) for value in cells)
    total = c11 + c10 + c01 + c00
    if total <= 0:
        return [math.nan] * 4
    row1 = c11 + c10
    row0 = c01 + c00
    col1 = c11 + c01
    col0 = c10 + c00
    return [row1 * col1 / total, row1 * col0 / total, row0 * col1 / total, row0 * col0 / total]


def _mean_rank(values: np.ndarray) -> np.ndarray:
    """Average ranks (1-based) with deterministic exact-tie handling."""
    order = np.argsort(values, kind="mergesort")
    sorted_values = values[order]
    ranks = np.empty(values.size, dtype=np.float64)
    start = 0
    while start < values.size:
        end = start + 1
        while end < values.size and sorted_values[end] == sorted_values[start]:
            end += 1
        ranks[order[start:end]] = ((start + 1) + end) / 2.0
        start = end
    return ranks


def spearman_rank_correlation(x: Sequence[float], y: Sequence[float]) -> float:
    left = np.asarray(x, dtype=np.float64)
    right = np.asarray(y, dtype=np.float64)
    valid = np.isfinite(left) & np.isfinite(right)
    left, right = left[valid], right[valid]
    if left.size < 2:
        return math.nan
    rank_left = _mean_rank(left)
    rank_right = _mean_rank(right)
    if np.std(rank_left) == 0 or np.std(rank_right) == 0:
        return math.nan
    return float(np.corrcoef(rank_left, rank_right)[0, 1])


def _distribution(values: Sequence[float]) -> dict[str, Any]:
    array = np.asarray(values, dtype=np.float64)
    array = array[~np.isnan(array)]
    if not array.size:
        return {"n": 0, "min": math.nan, "q25": math.nan, "median": math.nan, "q75": math.nan, "max": math.nan}
    ordered = np.sort(array)
    return {
        "n": int(array.size),
        "min": float(ordered[0]),
        "q25": float(ordered[max(0, math.ceil(0.25 * len(ordered)) - 1)]),
        "median": float(ordered[max(0, math.ceil(0.50 * len(ordered)) - 1)]),
        "q75": float(ordered[max(0, math.ceil(0.75 * len(ordered)) - 1)]),
        "max": float(ordered[-1]),
    }


def _pair_result_rows(
    pairs: Sequence[tuple[str, str]],
    record_cells: np.ndarray,
    weighted_cells: np.ndarray,
    pair_record_indices: Sequence[np.ndarray],
    cluster_names: Sequence[str],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    results: list[dict[str, Any]] = []
    nonestimable: list[dict[str, Any]] = []
    for pair_i, (gene_a, gene_b) in enumerate(pairs):
        e1 = record_cells[:, pair_i, :].sum(axis=0, dtype=np.int64).astype(np.float64)
        e2 = weighted_cells[:, pair_i, :].sum(axis=0, dtype=np.float64)
        e1_or, e2_or = log_odds_ratio(e1), log_odds_ratio(e2)
        delta = delta_log_odds_ratio(e1_or, e2_or)
        contributing = np.flatnonzero(record_cells[:, pair_i, :].sum(axis=1) > 0)
        failing = [CELL_NAMES[i] for i, value in enumerate(e2) if value < PRIMARY_CELL_THRESHOLD]
        expected = _expected_independence(e2)
        row: dict[str, Any] = {
            "pair_index": pair_i + 1,
            "gene_a": gene_a,
            "gene_b": gene_b,
            "pair_evaluable_records": int(e1.sum()),
            "contributing_clusters": int(len(contributing)),
            "e1_cell_11": e1[0], "e1_cell_10": e1[1], "e1_cell_01": e1[2], "e1_cell_00": e1[3],
            "e2_cell_11": e2[0], "e2_cell_10": e2[1], "e2_cell_01": e2[2], "e2_cell_00": e2[3],
            "e1_log_or": e1_or,
            "e2_log_or": e2_or,
            "delta_e2_minus_e1": delta,
            "e2_estimable_threshold_5": not failing,
            "e2_threshold_5_failing_cells": ";".join(failing),
            "e2_estimable_threshold_10": bool(np.all(e2 >= SENSITIVITY_CELL_THRESHOLD)),
        }
        for cell_i, cell_name in enumerate(CELL_NAMES):
            cell_total = e1[cell_i]
            row[f"e1_max_cluster_share_cell_{cell_name}"] = (
                float(record_cells[:, pair_i, cell_i].max() / cell_total) if cell_total else math.nan
            )
            row[f"e2_expected_independence_cell_{cell_name}"] = expected[cell_i]
        results.append(row)
        if failing:
            for cell_name in failing:
                cell_i = CELL_NAMES.index(cell_name)
                nonestimable.append({
                    "pair_index": pair_i + 1,
                    "gene_a": gene_a,
                    "gene_b": gene_b,
                    "failing_cell": cell_name,
                    "observed_e2_weight": e2[cell_i],
                    "observed_weight_is_zero": bool(e2[cell_i] == 0),
                    "expected_e2_weight_under_independence": expected[cell_i],
                    "pair_evaluable_records": int(e1.sum()),
                    "contributing_clusters": int(len(contributing)),
                })
    return results, nonestimable


def _bootstrap_rows(
    pairs: Sequence[tuple[str, str]],
    e1_boot: np.ndarray,
    e2_boot: np.ndarray,
    delta_boot: np.ndarray,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    rows: list[dict[str, Any]] = []
    summaries: list[dict[str, Any]] = []
    for pair_i, (gene_a, gene_b) in enumerate(pairs):
        metrics = {
            "e1": _summarize_bootstrap_vector(e1_boot[:, pair_i]),
            "e2": _summarize_bootstrap_vector(e2_boot[:, pair_i]),
            "delta": _summarize_bootstrap_vector(delta_boot[:, pair_i]),
        }
        unstable_any = any(item["interval_unstable"] for item in metrics.values())
        summaries.append({"pair_index": pair_i + 1, "gene_a": gene_a, "gene_b": gene_b, "pair_interval_unstable": unstable_any})
        row: dict[str, Any] = {"pair_index": pair_i + 1, "gene_a": gene_a, "gene_b": gene_b}
        for estimator, info in metrics.items():
            for key, value in info.items():
                row[f"{estimator}_{key}"] = value
        row["pair_interval_unstable"] = unstable_any
        rows.append(row)
    return rows, summaries


def _bootstrap_array_rows(pairs: Sequence[tuple[str, str]], *arrays: np.ndarray) -> Iterable[dict[str, Any]]:
    names = ("e1", "e2", "delta")
    for pair_i, (gene_a, gene_b) in enumerate(pairs):
        for draw in range(arrays[0].shape[0]):
            row: dict[str, Any] = {"pair_index": pair_i + 1, "gene_a": gene_a, "gene_b": gene_b, "replicate": draw + 1}
            for name, values in zip(names, arrays):
                value = float(values[draw, pair_i])
                row[f"{name}_log_or"] = value
            yield row


def row_cells(row: dict[str, Any], prefix: str) -> list[float]:
    return [float(row[f"{prefix}_cell_{name}"]) for name in CELL_NAMES]


def _baseline_analysis(
    pairs: Sequence[tuple[str, str]],
    pair_rows: Sequence[dict[str, Any]],
    positive: np.ndarray,
    unevaluable: np.ndarray,
    cluster_index: np.ndarray,
    pair_a: np.ndarray,
    pair_b: np.ndarray,
    pair_record_indices: Sequence[np.ndarray],
    e2_boot: np.ndarray,
    draws: int = BASELINE_DRAWS,
    seed: int = BASELINE_SEED,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Run shared-order precision- and Kish-matched random record baselines."""
    # Add cluster evaluability counts for exact Kish ESS.
    targets: dict[str, dict[str, tuple[int | None, str, bool, float | None, int | None]]] = {
        "precision_matched": {}, "kish_matched": {}
    }
    for pair_i, row in enumerate(pair_rows):
        key = f"{row['gene_a']}\t{row['gene_b']}"
        indices = pair_record_indices[pair_i]
        cluster_ns = Counter(int(cluster_index[i]) for i in indices)
        n_pair = len(indices)
        if not row["e2_estimable_threshold_5"]:
            precision_info = (None, "pair_not_primary_estimable", False, None, None)
        else:
            boot = e2_boot[:, pair_i]
            nonfinite_rate = float((np.isinf(boot).sum() + np.isnan(boot).sum()) / len(boot))
            finite = boot[np.isfinite(boot)]
            if nonfinite_rate > INTERVAL_INSTABILITY_RATE:
                precision_info = (None, "bootstrap_nonfinite_rate_over_1_percent", False, None, int(finite.size))
            elif finite.size < 2:
                precision_info = (None, "fewer_than_two_finite_bootstrap_replicates", False, None, int(finite.size))
            else:
                se = float(np.std(finite, ddof=1))
                cells = np.asarray(row_cells(row, "e2"), dtype=np.float64)
                probabilities = cells / cells.sum()
                target = float(np.sum(1.0 / probabilities) / (se * se)) if se > 0 and np.all(probabilities > 0) else math.nan
                m, status, capped = baseline_sample_size(target, n_pair) if math.isfinite(target) else (None, "invalid_precision_formula", False)
                precision_info = (m, status, capped, target if math.isfinite(target) else None, int(finite.size))
        targets["precision_matched"][key] = precision_info
        if not row["e2_estimable_threshold_5"]:
            ess = math.nan
            km, kstatus, kcapped = None, "pair_not_primary_estimable", False
        else:
            ess = (len(cluster_ns) ** 2 / sum(1.0 / n for n in cluster_ns.values())) if cluster_ns else math.nan
            km, kstatus, kcapped = baseline_sample_size(ess, n_pair) if math.isfinite(ess) else (None, "invalid_kish_ess", False)
        targets["kish_matched"][key] = (km, kstatus, kcapped, ess if math.isfinite(ess) else None, None)

    eval_matrix = np.zeros((len(pairs), positive.shape[0]), dtype=np.bool_)
    for pair_i, indices in enumerate(pair_record_indices):
        eval_matrix[pair_i, indices] = True
    rng = np.random.default_rng(seed)
    draw_rows: list[dict[str, Any]] = []
    pair_summaries: list[dict[str, Any]] = []
    per_pair_values: dict[tuple[str, int], list[dict[str, Any]]] = defaultdict(list)
    cluster_order = np.flatnonzero(cluster_index >= 0)
    for draw in range(1, draws + 1):
        order = rng.permutation(cluster_order)
        ordered_eval = eval_matrix[:, order]
        for pair_i, (gene_a, gene_b) in enumerate(pairs):
            key = f"{gene_a}\t{gene_b}"
            if all(targets[method][key][0] is None for method in ("precision_matched", "kish_matched")):
                continue
            available = np.flatnonzero(ordered_eval[pair_i])
            if not available.size:
                continue
            ordered_indices = order[available]
            for method in ("precision_matched", "kish_matched"):
                target_n, target_status, capped, raw_target, finite_boot_count = targets[method][key]
                if target_n is None:
                    per_pair_values[(method, pair_i)].append({"status": target_status, "draw": draw})
                    continue
                selected = ordered_indices[:target_n]
                cells = np.zeros(4, dtype=np.int64)
                cell = _cell_index(positive[selected, pair_a[pair_i]], positive[selected, pair_b[pair_i]])
                cells = np.bincount(cell, minlength=4)
                estimate = log_odds_ratio(cells)
                full_e1 = float(pair_rows[pair_i]["e1_log_or"])
                shift = delta_log_odds_ratio(full_e1, estimate)
                distinct = int(np.count_nonzero(np.bincount(cluster_index[selected], minlength=int(cluster_index.max()) + 1)))
                any_cell_under5 = bool(np.any(cells < 5))
                row = {
                    "pair_index": pair_i + 1, "gene_a": gene_a, "gene_b": gene_b,
                    "baseline": method, "draw": draw, "target_sample_size": target_n,
                    "raw_target_sample_size": raw_target, "sample_size_capped": capped,
                    "sampled_records": int(len(selected)), "distinct_clusters": distinct,
                    "cell_11": cells[0], "cell_10": cells[1], "cell_01": cells[2], "cell_00": cells[3],
                    "log_or": estimate, "shift_from_full_e1": shift,
                    "any_cell_below_5": any_cell_under5,
                    "status": ("undefined" if math.isnan(estimate) else "infinite" if math.isinf(estimate) else "finite"),
                }
                draw_rows.append(row)
                per_pair_values[(method, pair_i)].append(row)
    for pair_i, (gene_a, gene_b) in enumerate(pairs):
        for method in ("precision_matched", "kish_matched"):
            key = f"{gene_a}\t{gene_b}"
            target_n, target_status, capped, raw_target, finite_boot_count = targets[method][key]
            observations = [v for v in per_pair_values[(method, pair_i)] if "log_or" in v]
            estimates = np.asarray([v["log_or"] for v in observations], dtype=np.float64)
            shifts = np.asarray([v["shift_from_full_e1"] for v in observations], dtype=np.float64)
            defined_shifts = shifts[~np.isnan(shifts)]
            observed_delta = float(pair_rows[pair_i]["delta_e2_minus_e1"])
            u_count = (
                int(np.sum(np.abs(defined_shifts) >= abs(observed_delta)))
                if target_n is not None and math.isfinite(observed_delta)
                else None
            )
            u_value = (1 + u_count) / (draws + 1) if u_count is not None else math.nan
            if observations:
                failure_count = int(np.isnan(estimates).sum() + np.isinf(estimates).sum())
                below5_fraction = float(np.mean([v["any_cell_below_5"] for v in observations]))
                logor_dist = _distribution(estimates)
                shift_dist = _distribution(shifts)
                mean_n = float(np.mean([v["sampled_records"] for v in observations]))
                mean_clusters = float(np.mean([v["distinct_clusters"] for v in observations]))
            else:
                failure_count = 0
                below5_fraction = math.nan
                logor_dist = _distribution([])
                shift_dist = _distribution([])
                mean_n = mean_clusters = math.nan
            pair_summaries.append({
                "pair_index": pair_i + 1, "gene_a": gene_a, "gene_b": gene_b,
                "baseline": method, "target_status": target_status, "target_sample_size": target_n,
                "raw_target_sample_size": raw_target, "target_capped_at_Np_minus_1": capped,
                "pair_evaluable_records_Np": pair_rows[pair_i]["pair_evaluable_records"],
                "precision_finite_bootstrap_count": finite_boot_count,
                "attempted_draws": draws if target_n is not None else 0, "successful_defined_logor_draws": int(np.isfinite(estimates).sum()),
                "infinite_logor_draws": int(np.isinf(estimates).sum()), "undefined_logor_draws": int(np.isnan(estimates).sum()),
                "failure_rate": failure_count / draws if target_n is not None else math.nan,
                "fraction_draws_any_cell_below_5": below5_fraction,
                "mean_sampled_records": mean_n, "mean_distinct_clusters": mean_clusters,
                "baseline_logor_min": logor_dist["min"], "baseline_logor_median": logor_dist["median"], "baseline_logor_max": logor_dist["max"],
                "baseline_shift_min": shift_dist["min"], "baseline_shift_median": shift_dist["median"], "baseline_shift_max": shift_dist["max"],
                "u_p": u_value, "baseline_draws_abs_shift_ge_abs_observed_delta": u_count,
            })
    return draw_rows, pair_summaries


def _sensitivity_rows(
    samples: Sequence[SampleCall],
    pairs: Sequence[tuple[str, str]],
    positive: np.ndarray,
    unevaluable: np.ndarray,
    cluster_names: Sequence[str],
    cluster_index: np.ndarray,
    cluster_sizes: np.ndarray,
    pair_a: np.ndarray,
    pair_b: np.ndarray,
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    cluster_order = sorted(range(len(cluster_names)), key=lambda i: (-int(cluster_sizes[i]), cluster_names[i]))
    scenarios: list[tuple[str, np.ndarray, bool]] = []
    clustered = cluster_index >= 0
    for n in (1, 5, 10, 20):
        removed = set(cluster_order[:n])
        mask = clustered & ~np.isin(cluster_index, list(removed))
        scenarios.append((f"leave_top_{n}_clusters_out", mask, True))
    small_removed = np.isin(cluster_index, np.flatnonzero(cluster_sizes <= 2))
    scenarios.append(("exclude_overall_cluster_size_1_2", clustered & ~small_removed, True))
    class_for_cluster = np.where(cluster_sizes <= 2, 0, np.where(cluster_sizes <= 9, 1, 2))
    for class_i, label in enumerate(("1_2", "3_9", "10_plus")):
        selected_clusters = np.flatnonzero(class_for_cluster == class_i)
        scenarios.append((f"overall_cluster_size_class_{label}", clustered & np.isin(cluster_index, selected_clusters), True))
    unclustered = cluster_index < 0
    scenarios.append(("unclustered_descriptive", unclustered, False))
    for scenario, include, has_e2 in scenarios:
        if has_e2:
            record_cells, weighted_cells, pair_record_indices = construct_pair_cluster_cells(
                positive, unevaluable, cluster_index, pair_a, pair_b,
                len(cluster_names), include_samples=include,
            )
            e1_tables = record_cells.sum(axis=0, dtype=np.int64).astype(np.float64)
            e2_tables = weighted_cells.sum(axis=0, dtype=np.float64)
            cluster_counts = np.count_nonzero(record_cells.sum(axis=2) > 0, axis=0)
            record_counts = record_cells.sum(axis=(0, 2), dtype=np.int64)
        else:
            e1_tables = cells_for_record_indices(positive, unevaluable, pair_a, pair_b, include).astype(np.float64)
            e2_tables = np.full_like(e1_tables, np.nan)
            cluster_counts = np.zeros(len(pairs), dtype=np.int64)
            record_counts = e1_tables.sum(axis=1).astype(np.int64)
        for pair_i, (gene_a, gene_b) in enumerate(pairs):
            e1cells = e1_tables[pair_i]
            e1or = log_odds_ratio(e1cells)
            e2cells = e2_tables[pair_i]
            e2or = log_odds_ratio(e2cells) if has_e2 else math.nan
            nclusters = int(cluster_counts[pair_i])
            rows.append({
                "scenario": scenario, "pair_index": pair_i + 1, "gene_a": gene_a, "gene_b": gene_b,
                "evaluable_records": int(record_counts[pair_i]), "contributing_clusters": nclusters,
                "e1_cell_11": e1cells[0], "e1_cell_10": e1cells[1], "e1_cell_01": e1cells[2], "e1_cell_00": e1cells[3],
                "e1_log_or": e1or,
                "e2_cell_11": e2cells[0], "e2_cell_10": e2cells[1], "e2_cell_01": e2cells[2], "e2_cell_00": e2cells[3],
                "e2_log_or": e2or,
                "e2_estimable_threshold_5": bool(np.all(e2cells >= PRIMARY_CELL_THRESHOLD)) if has_e2 else "",
            })
    return rows


def _main_report(
    pair_rows: Sequence[dict[str, Any]],
    bootstrap_rows: Sequence[dict[str, Any]],
    baseline_summary: Sequence[dict[str, Any]],
    sensitivity_rows: Sequence[dict[str, Any]],
    n_samples: int,
    clustered_n: int,
    unclustered_n: int,
    cluster_count: int,
    runtime_seconds: float,
) -> tuple[str, dict[str, Any]]:
    estimable = [row for row in pair_rows if row["e2_estimable_threshold_5"]]
    nonestimable_count = len(pair_rows) - len(estimable)
    finite_delta_rows = [row for row in estimable if math.isfinite(float(row["delta_e2_minus_e1"]))]
    deltas = np.asarray([float(row["delta_e2_minus_e1"]) for row in finite_delta_rows])
    e1_values = np.asarray([float(row["e1_log_or"]) for row in estimable])
    e2_values = np.asarray([float(row["e2_log_or"]) for row in estimable])
    sign_agreement = sum(np.sign(float(row["e1_log_or"])) == np.sign(float(row["e2_log_or"])) for row in estimable)
    flips = sum(float(row["e1_log_or"]) * float(row["e2_log_or"]) < 0 for row in estimable)
    zero_transitions = len(estimable) - sign_agreement - flips
    rho = spearman_rank_correlation(e1_values, e2_values)
    pair_boot = {row["pair_index"]: row for row in bootstrap_rows}
    usable_width_e1_iid: list[float] = []
    usable_width_boot: list[float] = []
    usable_width_e2: list[float] = []
    ratio_boot_iid: list[float] = []
    ratio_e2_e1: list[float] = []
    for row in estimable:
        boot = pair_boot[row["pair_index"]]
        if boot["pair_interval_unstable"]:
            continue
        if boot["e1_interval_status"] == "available" and boot["e2_interval_status"] == "available":
            w1 = float(boot["e1_interval_upper"]) - float(boot["e1_interval_lower"])
            w2 = float(boot["e2_interval_upper"]) - float(boot["e2_interval_lower"])
            if math.isfinite(w1) and math.isfinite(w2) and w1 > 0:
                usable_width_boot.append(w1)
                usable_width_e2.append(w2)
                ratio_e2_e1.append(w2 / w1)
        # The E1 iid interval is in the full pair table, added by caller.
        if row.get("e1_iid_interval_status") == "available":
            iid_width = float(row["e1_iid_interval_upper"]) - float(row["e1_iid_interval_lower"])
            if iid_width > 0 and boot["e1_interval_status"] == "available":
                boot_width = float(boot["e1_interval_upper"]) - float(boot["e1_interval_lower"])
                if math.isfinite(boot_width):
                    ratio_boot_iid.append(boot_width / iid_width)
    u_values = [float(row["u_p"]) for row in baseline_summary if row["baseline"] == "precision_matched" and math.isfinite(float(row["u_p"]))]
    u_low = sum(value <= 0.05 for value in u_values)
    primary_valid_baselines = [row for row in baseline_summary if row["baseline"] == "precision_matched" and row["target_status"] == "valid"]
    kish_valid_baselines = [row for row in baseline_summary if row["baseline"] == "kish_matched" and row["target_status"] == "valid"]
    absolute_baseline_median_shifts = [abs(float(row["baseline_shift_median"])) for row in primary_valid_baselines if math.isfinite(float(row["baseline_shift_median"]))]
    u_distribution = _distribution(u_values)
    absolute_baseline_distribution = _distribution(absolute_baseline_median_shifts)
    baseline_aggregate: dict[str, dict[str, Any]] = {}
    for method in ("precision_matched", "kish_matched"):
        valid = [row for row in baseline_summary if row["baseline"] == method and row["target_status"] == "valid"]
        attempts = sum(int(row["attempted_draws"]) for row in valid)
        infinite = sum(int(row["infinite_logor_draws"]) for row in valid)
        undefined = sum(int(row["undefined_logor_draws"]) for row in valid)
        below5 = sum(round(float(row["fraction_draws_any_cell_below_5"]) * int(row["attempted_draws"])) for row in valid)
        target_sizes = [float(row["target_sample_size"]) for row in valid]
        sampled_sizes = [float(row["mean_sampled_records"]) for row in valid]
        distinct_clusters = [float(row["mean_distinct_clusters"]) for row in valid]
        baseline_aggregate[method] = {
            "valid_pairs": len(valid), "attempts": attempts, "infinite": infinite,
            "undefined": undefined, "below5": below5,
            "capped": sum(bool(row["target_capped_at_Np_minus_1"]) for row in valid),
            "target_median": statistics.median(target_sizes) if target_sizes else math.nan,
            "mean_sampled_records": statistics.mean(sampled_sizes) if sampled_sizes else math.nan,
            "mean_distinct_clusters": statistics.mean(distinct_clusters) if distinct_clusters else math.nan,
        }
    bootstrap_totals = {}
    for estimator in ("e1", "e2", "delta"):
        bootstrap_totals[estimator] = {
            key: sum(int(row[f"{estimator}_{key}"]) for row in bootstrap_rows)
            for key in ("attempted_replicates", "finite_successful_replicates", "infinite_replicates", "undefined_replicates")
        }
    pair_unstable_count = sum(bool(row["pair_interval_unstable"]) for row in bootstrap_rows)
    estimator_unstable_counts = {
        estimator: sum(bool(row[f"{estimator}_interval_unstable"]) for row in bootstrap_rows)
        for estimator in ("e1", "e2", "delta")
    }
    by_scenario: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in sensitivity_rows:
        by_scenario[row["scenario"]].append(row)
    sensitivity_order = (
        "leave_top_1_clusters_out", "leave_top_5_clusters_out", "leave_top_10_clusters_out",
        "leave_top_20_clusters_out", "exclude_overall_cluster_size_1_2",
        "overall_cluster_size_class_1_2", "overall_cluster_size_class_3_9",
        "overall_cluster_size_class_10_plus", "unclustered_descriptive",
    )
    lines = [
        "# Primary BioDiscovery Association Analysis",
        "",
        "## Scope and cohort",
        "",
        "This analysis uses the frozen one-record-per-BioSample preprocessing outputs. The cohort was selected using NCBI `taxgroup_name = 'Klebsiella pneumoniae'`; this does not establish species-level specificity. COMPLETE core calls include acquired and intrinsic determinants. COMPLETE is a detection category, not an acquired/intrinsic classification. POINT and incomplete calls are unevaluable. No reported detection is an operational state, not proven biological absence.",
        "",
        f"The analysis includes {n_samples:,} BioSamples: {clustered_n:,} clustered across {cluster_count:,} NCBI-defined genomic clusters and {unclustered_n:,} unclustered. The fixed 48 genes and all 1,128 unordered pairs were preserved. `erd_group` is treated as a proxy for genomic relatedness. The extraction timestamp is 2026-12-25 09:00:55.021135 UTC.",
        "",
        "The 78-duplicate-ID exclusion sensitivity is unavailable because those historical IDs are not present in the repository. They were not reconstructed from the changed live source.",
        "",
        "## Estimability and point estimates",
        "",
        f"Primary E2 estimability requires all four weighted cells to be at least {PRIMARY_CELL_THRESHOLD:g}. {len(estimable):,} pairs are estimable and {nonestimable_count:,} are non-estimable under this rule. The separate non-estimable report lists each failing cell, observed E2 weight, whether it is zero, and its expected weight under independence. The threshold-10 sensitivity identifies {sum(bool(row['e2_estimable_threshold_10']) for row in pair_rows):,} pairs meeting all four >=10 cells.",
        "",
        "E1 is the unweighted record-level logOR. E2 uses pair-specific weights 1/n(c,p), so each contributing cluster has total weight 1. Both use logOR = ln((cell11 * cell00)/(cell10 * cell01)) without a pseudocount. E2 cells are weighted sums. Pair-specific evaluability requires both gene calls to be evaluable. Tables and maximum single-cluster shares of each E1 cell are in the full pair results CSV.",
        "",
        "The existing pair-specific E2 diagnostic found 65.56% of pooled pair-cluster weight in clusters with one or two pair-evaluable BioSamples. This is a weight-concentration limitation and diagnostic, not proof that E2 is invalid; small clusters remain included.",
        "",
        "No-reported-detection cells do not establish biological absence. Co-detection does not establish phenotype, physical linkage, horizontal transfer, or causation. Exact AMRFinderPlus 2026-01-21.1 family/allele reference files were unavailable, so no pair is biologically reclassified or removed.",
        "",
        "## Primary estimable-pair summaries",
        "",
        f"Median |E2-E1| among the {len(finite_delta_rows):,} primary-estimable pairs with finite point deltas: **{(float(np.median(np.abs(deltas))) if deltas.size else math.nan):.6g}**. Spearman rank correlation E1 vs E2: **{rho:.6g}**.",
        "",
        f"Sign agreement is {sign_agreement:,}/{len(estimable):,}; raw strict sign flips are {flips:,}/{len(estimable):,}; the remaining {zero_transitions:,} have a zero-sign transition. Sign flips are descriptive and may include near-zero values; no post hoc effect-size threshold was applied.",
        "",
        f"Median E1 bootstrap / E1 iid interval-width ratio among pairs with available stable finite intervals: {statistics.median(ratio_boot_iid) if ratio_boot_iid else math.nan:.6g} (n={len(ratio_boot_iid):,}). Median E2 bootstrap / E1 bootstrap interval-width ratio: {statistics.median(ratio_e2_e1) if ratio_e2_e1 else math.nan:.6g} (n={len(ratio_e2_e1):,}). Pairs flagged interval-unstable or with non-finite width are excluded from these interval-based summaries.",
        "",
        "## Cluster bootstrap",
        "",
        f"The bootstrap attempted exactly {BOOTSTRAP_REPLICATES:,} replicates using seed {BOOTSTRAP_SEED}. Each replicate draws one shared cluster-multiplicity vector and applies it to all pairs and both estimators. A resampled copy contributes separately; each copy's E2 total weight is 1, with its pair-specific n(c,p) fixed. Percentile endpoints use nearest rank (ceil(q*B), 1-based; ranks 50 and 1,950), retaining -infinity and +infinity as ordered values with no interpolation.",
        "",
        "For E1, E2, and Delta separately, the bootstrap summary reports attempted, finite, infinite, and undefined replicate counts. If any replicate for that measure is undefined, its interval is UNAVAILABLE; no undefined replicate is removed. Otherwise limits are calculated from all 2,000 values. An infinite rate strictly greater than 1% flags that measure as interval-unstable even if limits are calculable. Pair-level instability is flagged if combined infinite/undefined rate exceeds 1% for any measure. Point estimates remain available. E1 iid intervals are secondary analytical Wald intervals using sqrt(sum(1/cell)) and are unavailable for zero cells.",
        "",
        f"Pooled pair-replicate diagnostics: E1 {bootstrap_totals['e1']['attempted_replicates']:,} attempted, {bootstrap_totals['e1']['finite_successful_replicates']:,} finite, {bootstrap_totals['e1']['infinite_replicates']:,} infinite, {bootstrap_totals['e1']['undefined_replicates']:,} undefined; E2 {bootstrap_totals['e2']['attempted_replicates']:,} attempted, {bootstrap_totals['e2']['finite_successful_replicates']:,} finite, {bootstrap_totals['e2']['infinite_replicates']:,} infinite, {bootstrap_totals['e2']['undefined_replicates']:,} undefined; Delta {bootstrap_totals['delta']['attempted_replicates']:,} attempted, {bootstrap_totals['delta']['finite_successful_replicates']:,} finite, {bootstrap_totals['delta']['infinite_replicates']:,} infinite, {bootstrap_totals['delta']['undefined_replicates']:,} undefined. Unstable interval counts are E1 {estimator_unstable_counts['e1']:,}, E2 {estimator_unstable_counts['e2']:,}, Delta {estimator_unstable_counts['delta']:,}; {pair_unstable_count:,} pairs are interval-unstable under the combined rule.",
        "",
        "## Random-record baselines",
        "",
        "Both baselines use 200 draws (seed 20261227). Each draw uses one shared random BioSample ordering across pairs; for each pair, the first m pair-evaluable clustered records in that ordering are selected. No pseudocounts are used. Each draw reports sampled n, distinct clusters, cells, logOR, shift from full-data E1, cell-below-5 status, and estimator failure.",
        "",
        "The primary precision-matched target is m*=sum_k(1/pi_k)/SE_boot(E2)^2, where pi_k is the full-data E2 cell divided by the sum of E2 cells. SE is sample SD (ddof=1) of finite successful E2 bootstrap logORs only when the combined infinite/undefined rate is <=1%; the finite count is reported. m uses Python round-half-up, minimum 2, then cap at Np-1; Np<3 is invalid. Invalid and capped targets are explicit. The secondary target is pair-specific Kish ESS from weights 1/n(c,p), processed with the same rounding/minimum/cap. Kish is optimistic because it does not account for within-cluster dependence.",
        "",
        "| Baseline | Valid pair targets | Draws | Infinite/undefined failures | Any cell <5 | Median target m | Mean records | Mean distinct clusters | Capped targets |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        *[
            f"| {method} | {baseline_aggregate[method]['valid_pairs']:,} | {baseline_aggregate[method]['attempts']:,} | {baseline_aggregate[method]['infinite'] + baseline_aggregate[method]['undefined']:,} ({(baseline_aggregate[method]['infinite'] + baseline_aggregate[method]['undefined']) / baseline_aggregate[method]['attempts']:.4%}) | {baseline_aggregate[method]['below5']:,} ({baseline_aggregate[method]['below5'] / baseline_aggregate[method]['attempts']:.4%}) | {baseline_aggregate[method]['target_median']:.6g} | {baseline_aggregate[method]['mean_sampled_records']:.2f} | {baseline_aggregate[method]['mean_distinct_clusters']:.2f} | {baseline_aggregate[method]['capped']:,} |"
            for method in ("precision_matched", "kish_matched")
        ],
        "",
        f"Among valid precision-matched pairs, {u_low:,}/{len(u_values):,} have u_p <= 0.05. The valid-pair u_p distribution has nearest-rank min/median/max {u_distribution['min']:.6g}/{u_distribution['median']:.6g}/{u_distribution['max']:.6g}. The distribution of per-pair median absolute baseline shifts has min/median/max {absolute_baseline_distribution['min']:.6g}/{absolute_baseline_distribution['median']:.6g}/{absolute_baseline_distribution['max']:.6g}. This is descriptive, not a formal hypothesis test. (u_p=(1 + number of 200 draws with |baseline shift| >= |observed Delta|)/201.)",
        "",
        "## Sensitivity and descriptive analyses",
        "",
        "Sensitivity outputs include leaving out the largest 1, 5, 10, and 20 overall clusters; excluding clusters with overall cohort size <=2; and separate estimates within fixed overall cluster-size classes 1-2, 3-9, and >=10. The top-cluster ranking uses overall cohort size, with cluster accession as a deterministic tie-break. Unclustered records are reported separately as descriptive E1 estimates only and are not treated as independent validation.",
        "",
        "The threshold-10 pair counts are included without changing the original pair set. Small clusters remain in the primary analysis. Duplicate-exclusion results remain unavailable.",
        "",
        "The following sensitivity medians use finite pair logOR estimates in each scenario; they are descriptive and do not reapply a four-cell eligibility filter:",
        "",
        "| Scenario | Finite E1 pairs | Median |E1| | Finite E2 pairs | Median |E2| |",
        "|---|---:|---:|---:|---:|",
    ]
    for scenario in sensitivity_order:
        scenario_rows = by_scenario.get(scenario, [])
        e1_finite = [abs(float(row["e1_log_or"])) for row in scenario_rows if math.isfinite(float(row["e1_log_or"]))]
        e2_finite = [abs(float(row["e2_log_or"])) for row in scenario_rows if math.isfinite(float(row["e2_log_or"]))]
        lines.append(
            f"| `{scenario}` | {len(e1_finite):,} | {statistics.median(e1_finite) if e1_finite else math.nan:.6g} | {len(e2_finite):,} | {statistics.median(e2_finite) if e2_finite else math.nan:.6g} |"
        )
    lines.extend([
        "",
        "## Limitations and reproducibility",
        "",
        "The archived AMRFinderPlus 2026-01-21.1 ReferenceGeneCatalog.txt and ReferenceGeneHierarchy.txt could not be retrieved and verified. Gene-family and allele relationships remain unavailable and may affect interpretation of aggregate results. The export does not retain full historical taxonomic or clustering configuration. Public surveillance records are not a random population sample.",
        "",
        f"Runtime: {runtime_seconds:.1f} seconds. Python is the specified temporary Python 3.12 interpreter; NumPy is pinned to 2.3.5 in `requirements-analysis.txt`. Fixed seeds: cluster bootstrap {BOOTSTRAP_SEED}; baselines {BASELINE_SEED}. No p-values, z-tests, formal significance claims, or multiple-testing corrections were calculated.",
        "",
        "## Outputs",
        "",
        "- `primary_pair_results.csv`: all 1,128 pairs, E1/E2 cells, point estimates, E2 estimability, expected independence cells, and E1 cell concentration.",
        "- `primary_bootstrap_summary.csv`: E1, E2, and paired Delta interval/status/counts for every pair.",
        "- `primary_bootstrap_draws.csv`: all 2,000 shared-resampling replicate estimates for each pair.",
        "- `primary_baseline_results.csv`: draw-level results for both random-record baselines.",
        "- `primary_baseline_pair_summary.csv`: per-pair baseline distributions, failure rates, u_p, and target diagnostics.",
        "- `primary_sensitivity_results.csv`: leave-cluster-out, small-cluster, cluster-size-class, and unclustered descriptive results.",
        "- `primary_non_estimable_pairs.md`: all failing E2 cells and expected weights.",
        "- `association_submission_summary.md`: concise submission summary.",
        "- `refresh_primary_analysis_summaries.py`: reporting-only refresh from saved bootstrap draws.",
        "",
    ])
    metrics = {
        "estimable_pairs": len(estimable),
        "nonestimable_pairs": nonestimable_count,
        "median_absolute_delta": float(np.median(np.abs(deltas))) if deltas.size else math.nan,
        "spearman_e1_e2": rho,
        "sign_agreement": sign_agreement,
        "sign_flips": flips,
        "zero_transitions": zero_transitions,
        "precision_u_le_005": u_low,
        "precision_u_denominator": len(u_values),
        "precision_valid_pairs": len(primary_valid_baselines),
        "kish_valid_pairs": len(kish_valid_baselines),
        "sensitivity_scenarios": {key: len(value) for key, value in by_scenario.items()},
    }
    return "\n".join(lines), metrics


def _nonestimable_report(rows: Sequence[dict[str, Any]], pair_rows: Sequence[dict[str, Any]]) -> str:
    pair_count = len({row["pair_index"] for row in rows})
    lines = [
        "# Non-estimable Pairs Under the E2 Four-Cell Threshold",
        "",
        f"Primary inference requires each E2 weighted cell to be >= {PRIMARY_CELL_THRESHOLD:g}. {pair_count:,} of {len(pair_rows):,} pairs fail this rule, with {len(rows):,} failing pair-cell entries.",
        "",
        "Expected weights are row-margin x column-margin / total from the observed E2 table, under independence. A zero observed cell is explicitly flagged. No pair was removed from the fixed 1,128-pair set.",
        "",
        "| Pair | Failing cell | Observed E2 weight | Zero? | Expected under independence |",
        "|---|---:|---:|---|---:|",
    ]
    for row in rows:
        lines.append(f"| `{row['gene_a']}` / `{row['gene_b']}` | {row['failing_cell']} | {row['observed_e2_weight']:.8g} | {row['observed_weight_is_zero']} | {row['expected_e2_weight_under_independence']:.8g} |")
    if not rows:
        lines.append("| None | — | — | — | — |")
    lines.append("")
    return "\n".join(lines)


def _submission_summary(metrics: dict[str, Any], pair_rows: Sequence[dict[str, Any]], report_path: str) -> str:
    return "\n".join([
        "# Hackathon Analysis Summary",
        "",
        "The frozen analysis compares record-weighted E1 with equal-total-cluster-weight E2 for all 1,128 fixed unordered pairs among 48 eligible COMPLETE core AMR genes. The cohort is based on NCBI's Klebsiella pneumoniae organism-group field and is not asserted to be species-specific.",
        "",
        f"E2's four-cell >=5 rule supports primary inference for {metrics['estimable_pairs']:,} pairs; {metrics['nonestimable_pairs']:,} remain reported as non-estimable. Median absolute E2-E1 among estimable finite pairs is {metrics['median_absolute_delta']:.6g}. E1/E2 Spearman rank correlation is {metrics['spearman_e1_e2']:.6g}. Raw sign flips are {metrics['sign_flips']:,} of {metrics['estimable_pairs']:,}; these are descriptive and may be near zero.",
        "",
        f"The fixed cluster bootstrap used {BOOTSTRAP_REPLICATES:,} shared cluster resamples. The precision-matched baseline has {metrics['precision_valid_pairs']:,} valid pair targets; {metrics['precision_u_le_005']:,}/{metrics['precision_u_denominator']:,} valid pairs have descriptive u_p <=0.05. No p-values or formal significance claims were calculated.",
        "",
        "The 78-duplicate exclusion sensitivity is unavailable because the historical duplicate IDs are absent. Archived AMRFinderPlus family/allele reference files could not be verified. COMPLETE includes acquired and intrinsic calls; gene-family interpretation, physical linkage, phenotype, transfer, and causation are not inferred.",
        "",
        f"See `{report_path}` for methods, per-pair outputs, bootstrap and baseline failure handling, sensitivities, and limitations.",
        "",
    ])


def run_analysis(
    sample_calls_path: Path,
    eligibility_path: Path,
    pairs_path: Path,
    output_dir: Path,
    bootstrap_replicates: int = BOOTSTRAP_REPLICATES,
    baseline_draws: int = BASELINE_DRAWS,
) -> dict[str, Any]:
    start_time = time.perf_counter()
    samples, genes, pairs = load_preprocessing_outputs(sample_calls_path, eligibility_path, pairs_path)
    if len(samples) != EXPECTED_SAMPLE_COUNT or len(genes) != EXPECTED_ELIGIBLE_GENE_COUNT or len(pairs) != EXPECTED_PAIR_COUNT:
        raise ValueError("frozen sample, gene, or pair counts differ from the authorized analysis scope")
    positive, unevaluable, cluster_names, cluster_index, cluster_sizes = _sample_arrays(samples, genes)
    clustered_n = int(np.sum(cluster_index >= 0))
    unclustered_n = len(samples) - clustered_n
    pair_a, pair_b = _pair_indices(pairs, genes)
    record_cells, weighted_cells, pair_record_indices = construct_pair_cluster_cells(
        positive, unevaluable, cluster_index, pair_a, pair_b, len(cluster_names)
    )
    pair_rows, nonestimable_rows = _pair_result_rows(
        pairs, record_cells, weighted_cells, pair_record_indices, cluster_names
    )
    for i, row in enumerate(pair_rows):
        lo, hi, status = _iid_interval(row_cells(row, "e1"), float(row["e1_log_or"]))
        row["e1_iid_interval_lower"] = lo
        row["e1_iid_interval_upper"] = hi
        row["e1_iid_interval_status"] = status
    e1_boot, e2_boot, delta_boot = _bootstrap_cells(
        record_cells, weighted_cells, BOOTSTRAP_SEED, bootstrap_replicates
    )
    print("Bootstrap complete; starting random-record baselines.", flush=True)
    bootstrap_rows, _ = _bootstrap_rows(pairs, e1_boot, e2_boot, delta_boot)
    baseline_draw_rows, baseline_summary = _baseline_analysis(
        pairs, pair_rows, positive, unevaluable, cluster_index, pair_a, pair_b,
        pair_record_indices, e2_boot, baseline_draws, BASELINE_SEED
    )
    print("Baselines complete; starting cluster sensitivities.", flush=True)
    sensitivity_rows = _sensitivity_rows(
        samples, pairs, positive, unevaluable, cluster_names, cluster_index,
        cluster_sizes, pair_a, pair_b
    )
    print("Sensitivities complete; writing analysis outputs.", flush=True)
    output_dir.mkdir(parents=True, exist_ok=True)
    _write_csv(output_dir / "primary_pair_results.csv", list(pair_rows[0]), pair_rows)
    _write_csv(output_dir / "primary_bootstrap_summary.csv", list(bootstrap_rows[0]), bootstrap_rows)
    _write_csv(
        output_dir / "primary_bootstrap_draws.csv",
        ["pair_index", "gene_a", "gene_b", "replicate", "e1_log_or", "e2_log_or", "delta_log_or"],
        _bootstrap_array_rows(pairs, e1_boot, e2_boot, delta_boot),
    )
    if baseline_draw_rows:
        _write_csv(output_dir / "primary_baseline_results.csv", list(baseline_draw_rows[0]), baseline_draw_rows)
    else:
        _write_csv(output_dir / "primary_baseline_results.csv", ["pair_index", "gene_a", "gene_b", "baseline", "draw", "status"], [])
    _write_csv(output_dir / "primary_baseline_pair_summary.csv", list(baseline_summary[0]), baseline_summary)
    _write_csv(output_dir / "primary_sensitivity_results.csv", list(sensitivity_rows[0]), sensitivity_rows)
    nonestimable_report = _nonestimable_report(nonestimable_rows, pair_rows)
    (output_dir / "primary_non_estimable_pairs.md").write_text(nonestimable_report, encoding="utf-8")
    runtime_seconds = time.perf_counter() - start_time
    main_report, metrics = _main_report(
        pair_rows, bootstrap_rows, baseline_summary, sensitivity_rows,
        len(samples), clustered_n, unclustered_n, len(cluster_names), runtime_seconds
    )
    (output_dir / "primary_association_analysis_report.md").write_text(main_report, encoding="utf-8")
    (output_dir / "association_submission_summary.md").write_text(
        _submission_summary(metrics, pair_rows, "primary_association_analysis_report.md"), encoding="utf-8"
    )
    metrics.update({
        "sample_count": len(samples), "clustered_sample_count": clustered_n,
        "unclustered_sample_count": unclustered_n, "cluster_count": len(cluster_names),
        "pair_count": len(pairs), "bootstrap_replicates": bootstrap_replicates,
        "baseline_draws": baseline_draws, "runtime_seconds": runtime_seconds,
    })
    return metrics


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample-calls", type=Path, default=Path("outputs/preprocessed_sample_gene_calls.csv"))
    parser.add_argument("--eligibility", type=Path, default=Path("outputs/preprocessed_gene_eligibility.csv"))
    parser.add_argument("--pairs", type=Path, default=Path("outputs/preprocessed_gene_pairs.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("outputs"))
    args = parser.parse_args(argv)
    try:
        metrics = run_analysis(args.sample_calls, args.eligibility, args.pairs, args.output_dir)
    except (OSError, KeyError, ValueError) as exc:
        print(f"Association analysis error: {exc}", file=sys.stderr)
        return 2
    print(
        f"Analysis complete: {metrics['estimable_pairs']:,} estimable and "
        f"{metrics['nonestimable_pairs']:,} non-estimable pairs; "
        f"{metrics['bootstrap_replicates']:,} bootstrap replicates; "
        f"runtime {metrics['runtime_seconds']:.1f}s"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
