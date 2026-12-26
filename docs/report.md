# Primary BioDiscovery Association Analysis

## Scope and cohort

This analysis uses the frozen one-record-per-BioSample preprocessing outputs. The cohort was selected using NCBI `taxgroup_name = 'Klebsiella pneumoniae'`; this does not establish species-level specificity. COMPLETE core calls include acquired and intrinsic determinants. COMPLETE is a detection category, not an acquired/intrinsic classification. POINT and incomplete calls are unevaluable. No reported detection is an operational state, not proven biological absence.

The analysis includes 83,023 BioSamples: 57,668 clustered across 9,922 NCBI-defined genomic clusters and 25,355 unclustered. The fixed 48 genes and all 1,128 unordered pairs were preserved. `erd_group` is treated as a proxy for genomic relatedness. The extraction timestamp is 2026-12-25 09:00:55.021135 UTC.

The 78-duplicate-ID exclusion sensitivity is unavailable because those historical IDs are not present in the repository. They were not reconstructed from the changed live source.

## Estimability and point estimates

Primary E2 estimability requires all four weighted cells to be at least 5. 1,121 pairs are estimable and 7 are non-estimable under this rule. The separate non-estimable report lists each failing cell, observed E2 weight, whether it is zero, and its expected weight under independence. The threshold-10 sensitivity identifies 1,109 pairs meeting all four >=10 cells.

E1 is the unweighted record-level logOR. E2 uses pair-specific weights 1/n(c,p), so each contributing cluster has total weight 1. Both use logOR = ln((cell11 * cell00)/(cell10 * cell01)) without a pseudocount. E2 cells are weighted sums. Pair-specific evaluability requires both gene calls to be evaluable. Tables and maximum single-cluster shares of each E1 cell are in the full pair results CSV.

The existing pair-specific E2 diagnostic found 65.56% of pooled pair-cluster weight in clusters with one or two pair-evaluable BioSamples. This is a weight-concentration limitation and diagnostic, not proof that E2 is invalid; small clusters remain included.

No-reported-detection cells do not establish biological absence. Co-detection does not establish phenotype, physical linkage, horizontal transfer, or causation. Exact AMRFinderPlus 2026-01-21.1 family/allele reference files were unavailable, so no pair is biologically reclassified or removed.

## Primary estimable-pair summaries

Median |E2-E1| among the 1,121 primary-estimable pairs with finite point deltas: **0.343918**. Spearman rank correlation E1 vs E2: **0.87188**.

Sign agreement is 927/1,121; raw strict sign flips are 194/1,121; the remaining 0 have a zero-sign transition. Sign flips are descriptive and may include near-zero values; no post hoc effect-size threshold was applied.

Median E1 bootstrap / E1 iid interval-width ratio among pairs with available stable finite intervals: 6.50314 (n=1,121). Median E2 bootstrap / E1 bootstrap interval-width ratio: 0.366096 (n=1,121). Pairs flagged interval-unstable or with non-finite width are excluded from these interval-based summaries.

## Cluster bootstrap

The bootstrap attempted exactly 2,000 replicates using seed 20261226. Each replicate draws one shared cluster-multiplicity vector and applies it to all pairs and both estimators. A resampled copy contributes separately; each copy's E2 total weight is 1, with its pair-specific n(c,p) fixed. Percentile endpoints use nearest rank (ceil(q*B), 1-based; ranks 50 and 1,950), retaining -infinity and +infinity as ordered values with no interpolation.

For E1, E2, and Delta separately, the bootstrap summary reports attempted, finite, infinite, and undefined replicate counts. If any replicate for that measure is undefined, its interval is UNAVAILABLE; no undefined replicate is removed. Otherwise limits are calculated from all 2,000 values. An infinite rate strictly greater than 1% flags that measure as interval-unstable even if limits are calculable. Pair-level instability is flagged if combined infinite/undefined rate exceeds 1% for any measure. Point estimates remain available. E1 iid intervals are secondary analytical Wald intervals using sqrt(sum(1/cell)) and are unavailable for zero cells.

Pooled pair-replicate diagnostics: E1 2,256,000 attempted, 2,255,850 finite, 150 infinite, 0 undefined; E2 2,256,000 attempted, 2,255,850 finite, 150 infinite, 0 undefined; Delta 2,256,000 attempted, 2,255,850 finite, 0 infinite, 150 undefined. Unstable interval counts are E1 1, E2 1, Delta 1; 1 pairs are interval-unstable under the combined rule.

## Random-record baselines

Both baselines use 200 draws (seed 20261227). Each draw uses one shared random BioSample ordering across pairs; for each pair, the first m pair-evaluable clustered records in that ordering are selected. No pseudocounts are used. Each draw reports sampled n, distinct clusters, cells, logOR, shift from full-data E1, cell-below-5 status, and estimator failure.

The primary precision-matched target is m*=sum_k(1/pi_k)/SE_boot(E2)^2, where pi_k is the full-data E2 cell divided by the sum of E2 cells. SE is sample SD (ddof=1) of finite successful E2 bootstrap logORs only when the combined infinite/undefined rate is <=1%; the finite count is reported. m uses Python round-half-up, minimum 2, then cap at Np-1; Np<3 is invalid. Invalid and capped targets are explicit. The secondary target is pair-specific Kish ESS from weights 1/n(c,p), processed with the same rounding/minimum/cap. Kish is optimistic because it does not account for within-cluster dependence.

| Baseline | Valid pair targets | Draws | Infinite/undefined failures | Any cell <5 | Median target m | Mean records | Mean distinct clusters | Capped targets |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| precision_matched | 1,121 | 224,200 | 123 (0.0549%) | 1,186 (0.5290%) | 11172 | 11221.56 | 4167.50 | 0 |
| kish_matched | 1,121 | 224,200 | 3 (0.0013%) | 451 (0.2012%) | 18252 | 18182.04 | 5687.78 | 0 |

Among valid precision-matched pairs, 846/1,121 have u_p <= 0.05. The valid-pair u_p distribution has nearest-rank min/median/max 0.00497512/0.00497512/0.99005. The distribution of per-pair median absolute baseline shifts has min/median/max 6.17523e-06/0.00401875/0.146453. This is descriptive, not a formal hypothesis test. (u_p=(1 + number of 200 draws with |baseline shift| >= |observed Delta|)/201.)

## Sensitivity and descriptive analyses

Sensitivity outputs include leaving out the largest 1, 5, 10, and 20 overall clusters; excluding clusters with overall cohort size <=2; and separate estimates within fixed overall cluster-size classes 1-2, 3-9, and >=10. The top-cluster ranking uses overall cohort size, with cluster accession as a deterministic tie-break. Unclustered records are reported separately as descriptive E1 estimates only and are not treated as independent validation.

The threshold-10 pair counts are included without changing the original pair set. Small clusters remain in the primary analysis. Duplicate-exclusion results remain unavailable.

The following sensitivity medians use finite pair logOR estimates in each scenario; they are descriptive and do not reapply a four-cell eligibility filter:

| Scenario | Finite E1 pairs | Median |E1| | Finite E2 pairs | Median |E2| |
|---|---:|---:|---:|---:|
| `leave_top_1_clusters_out` | 1,128 | 0.660661 | 1,128 | 0.554659 |
| `leave_top_5_clusters_out` | 1,128 | 0.632676 | 1,128 | 0.554356 |
| `leave_top_10_clusters_out` | 1,128 | 0.614487 | 1,128 | 0.55703 |
| `leave_top_20_clusters_out` | 1,128 | 0.576066 | 1,128 | 0.55451 |
| `exclude_overall_cluster_size_1_2` | 1,128 | 0.691276 | 1,128 | 0.513892 |
| `overall_cluster_size_class_1_2` | 1,125 | 0.595931 | 1,125 | 0.605842 |
| `overall_cluster_size_class_3_9` | 1,126 | 0.498224 | 1,126 | 0.493261 |
| `overall_cluster_size_class_10_plus` | 1,124 | 0.77316 | 1,124 | 0.572488 |
| `unclustered_descriptive` | 1,127 | 0.768242 | 0 | nan |

## Limitations and reproducibility

The archived AMRFinderPlus 2026-01-21.1 ReferenceGeneCatalog.txt and ReferenceGeneHierarchy.txt could not be retrieved and verified. Gene-family and allele relationships remain unavailable and may affect interpretation of aggregate results. The export does not retain full historical taxonomic or clustering configuration. Public surveillance records are not a random population sample.

Runtime: 1261.2 seconds. Verified analysis environment: Python 3.12.10, 64-bit Windows AMD64, NumPy 2.3.5 (pinned in `requirements-analysis.txt`). The temporary interpreter path used for this run is machine-specific and is not presented as portable. Fixed seeds: cluster bootstrap 20261226; baselines 20261227. Per-cluster E2 cell shares use `float32` storage; independent `float64` verification found a maximum logOR difference of 3.15e-8 and no E2 estimability-threshold disagreements. No p-values, z-tests, formal significance claims, or multiple-testing corrections were calculated.

## Outputs

- `primary_pair_results.csv`: all 1,128 pairs, E1/E2 cells, point estimates, E2 estimability, expected independence cells, and E1 cell concentration.
- `primary_bootstrap_summary.csv`: E1, E2, and paired Delta interval/status/counts for every pair.
- `primary_bootstrap_draws.csv`: all 2,000 shared-resampling replicate estimates for each pair.
- `primary_baseline_results.csv`: draw-level results for both random-record baselines.
- `primary_baseline_pair_summary.csv`: per-pair baseline distributions, failure rates, u_p, and target diagnostics.
- `primary_sensitivity_results.csv`: leave-cluster-out, small-cluster, cluster-size-class, and unclustered descriptive results.
- `primary_non_estimable_pairs.md`: all failing E2 cells and expected weights.
- `association_submission_summary.md`: concise submission summary.
- `refresh_primary_analysis_summaries.py`: reporting-only refresh from saved bootstrap draws.
