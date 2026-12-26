# Research Protocol — Clone-Aware AMR Associations

**Project:** BioDiscovery 2026  
**Organism:** *Klebsiella pneumoniae*  
**Status:** Final pre-association protocol
**Primary objective:** Audit how accounting for genomic relatedness changes estimated pairwise AMR gene associations in public surveillance records.

---

## 1. Research Question

To what extent do pairwise co-detection associations among COMPLETE core antimicrobial resistance (AMR) gene calls in NCBI Pathogen Detection *Klebsiella pneumoniae* records change when recent genomic relatedness is accounted for, beyond what reduced sample size alone would cause?

## 2. Research Motivation and Contribution

Public bacterial surveillance datasets can contain many closely related isolates. If those records are treated as independent observations, heavily represented genomic groups can exert disproportionate influence on estimated gene associations.

This project investigates whether and how pairwise co-detection associations among COMPLETE core AMR gene calls change when each genomic cluster is given equal total influence.

The contribution is an applied audit of a public genomic surveillance resource. It is not a claim of a new statistical method or a confirmed biological discovery.

## 3. Data Source and Primary Dataset

**Source table:**

`ncbi-pathogen-detect.pdbrowser.isolates`

**Organism filter:**

`taxgroup_name = 'Klebsiella pneumoniae'`

This is the NCBI organism-group field used to select the cohort. It does not establish that all selected records are *K. pneumoniae* sensu stricto. The frozen export does not include the separate `scientific_name` field or a taxonomic identifier, so species-level composition is not verified.

**Primary processing subset:**

- AMRFinderPlus version: `4.2.7`
- Reference gene database: `2026-01-21.1`
- Analysis type: `COMBINED`

The frozen export records `extraction_timestamp_utc` as `2026-12-25 09:00:55.021135 UTC`. It does not preserve the historical NCBI organism-group edition or full clustering configuration associated with that snapshot.

The exploratory query identified:

| Measure | Count |
|---|---:|
| Records in selected subset | 83,101 |
| Unique BioSamples | 83,023 |
| Duplicated BioSamples | 78 |
| Extra records from duplicated BioSamples | 78 |
| BioSamples with conflicting core profiles | 54 |
| BioSamples with multiple assemblies | 78 |
| BioSamples assigned to multiple clusters | 0 |
| Records without cluster assignment | 25,358 |
| Records with cluster assignment before deduplication | 57,743 |

These are exploratory counts before applying the final one-record-per-BioSample rule. Final analysis counts must be recalculated after deduplication.

This version window is chosen to reduce variation in AMR calling and reference databases. It is not assumed to represent the full surveillance population.

The extraction timestamp, SQL query, and final exported dataset must be recorded before analysis.

## 4. Unit of Analysis and Duplicate BioSamples

The biological sampling unit is the **BioSample**, not the assembly record.

The selected subset contains 78 BioSamples with multiple assemblies. Of these, 54 have conflicting core AMR profiles.

### Primary rule

Retain exactly one assembly record per BioSample using a deterministic, content-blind rule:

1. Prefer a non-null assembly accession.
2. Select the lexicographically lowest `asm_acc`.
3. Never choose an assembly based on its AMR profile, number of detected genes, resistance markers, or the desired analysis outcome.

This rule avoids treating multiple assemblies from the same BioSample as independent biological observations.

The selected assembly is not necessarily the highest-quality assembly. This limitation must be disclosed.

Report the 54 BioSamples with conflicting profiles as an assembly-level data-quality observation. Do not infer why their profiles differ.

### Sensitivity check

Repeat the primary analysis after excluding all 78 duplicated BioSamples.

This is a single sensitivity check, not a separate research objective.

If a duplicate group cannot be resolved by the accession rule, flag it rather than selecting an assembly using AMR content.

## 5. AMR Gene Variables

Primary data field:

`AMR_genotypes_core`

Core entries encode an element and detection method. The first 20 inspected core entries were validated against `AMR_genotypes` by matching element, method, and core/plus status.

### Primary COMPLETE core AMR detection analysis

Include COMPLETE detections in `AMR_genotypes_core`. This core set includes acquired and intrinsic AMR determinants. The field does not classify a detection as acquired or intrinsic, and `COMPLETE` describes detection status rather than determinant origin. The analysis therefore covers both types and makes no acquired-only claim.

For each target gene in each selected assembly:

- `1`: at least one `COMPLETE` detection.
- `NA`: a `POINT`, `HMM`, partial, partial-end-of-contig, or mistranslation call without a `COMPLETE` detection for that target gene.
- `0`: no reported detection of that target gene in the core field, provided the record is otherwise eligible for the analysis. This is an operational no-reported-detection state, not proof of biological absence.

Do not convert `POINT` or incomplete calls into absence. They are excluded from primary presence/absence analysis and indicate that presence/absence is unevaluable for the relevant target. If a `COMPLETE` and an excluded call occur for the same target in one record, `COMPLETE` establishes presence.

The analysis must document how missing calls are handled and report the number of evaluable records for each gene.

`POINT` mutations and `HMM` detections are excluded from the primary presence/absence analysis. They may be summarized separately only if separately justified and documented.

The `plus` designation is not a confidence score. Core and plus categories must not be treated as interchangeable.

## 6. Cluster Assignment and Analysis Population

Use `erd_group` as the NCBI-defined genomic-cluster identifier, which NCBI documents as a Pathogen SNP-cluster accession. Treat it as a proxy for genomic relatedness. NCBI documentation states that the *K. pneumoniae* organism group uses wgMLST clustering; do not interpret these cluster identifiers as groups made by a fixed SNP-distance threshold. The frozen export retains versioned cluster accessions and the extraction timestamp above, but not the historical organism-group edition or complete clustering configuration.

Describe these groups as proxies for recent genomic relatedness, not confirmed clones, transmission chains, or outbreaks.

After BioSample deduplication, divide the data into:

**Clustered stratum:** records with a valid `erd_group` assignment. This is the primary analysis population.

**Unclustered stratum:** records without a valid cluster assignment. Analyze separately and describe as a comparison stratum, not a validation set.

An unclustered record is not necessarily biologically independent. Lack of a cluster assignment does not rule out deeper shared ancestry or relatedness beyond the clustering threshold.

Do not pool clustered and unclustered records for the primary comparison.

Before interpreting differences between strata, compare available metadata and record characteristics where practical.

## 7. Gene and Pair Selection

Fix the eligible gene list and gene-pair set before calculating confirmatory association results.

Use the clustered stratum to establish eligibility.

Proposed pre-specified gene eligibility criteria:

- At least 30 distinct genomic clusters with evaluable calls.
- Cluster-weighted gene prevalence of at least 5%.
- Cluster-weighted gene prevalence no greater than 95%.

Apply the same eligible gene list and pair set to the naive, cluster-aware, size-matched, and unclustered comparisons.

Do not silently change the pair set between estimators.

For individual pairs, report insufficient evaluable observations or sparse weighted cells rather than forcing an estimate. A minimum weighted cell count of 5 cluster-equivalents is the proposed reporting threshold.

Pairs with zero cells must not be assigned artificial odds ratios using an arbitrary pseudo-count. Report them separately as non-estimable or apparent mutual exclusion, as appropriate.

Record the final thresholds and pair counts before examining association changes.

## 8. Primary Statistical Comparison

### E1 — Naive isolate-level estimator

Each eligible BioSample receives weight:

\[
w_i=1
\]

Estimate pairwise gene associations using all eligible clustered BioSamples.

This represents the association pattern in the selected database records without correcting for unequal cluster representation.

### E2 — Cluster-aware estimator

For each gene pair, calculate the number of evaluable BioSamples in each cluster:

\[
n_{c,p}=\text{evaluable BioSamples in cluster }c
\]

For each evaluable BioSample in that cluster, assign:

\[
w_{i,p}=\frac{1}{n_{c,p}}
\]

This gives each cluster total weight 1 for that gene pair, while retaining individual gene calls and within-cluster variation.

Weights must be calculated separately for each gene pair because missing calls can change the number of evaluable records in a cluster.

This estimates a cluster-averaged association, not the ordinary database prevalence or population-level association.

In the implemented analysis, per-cluster E2 cell shares are stored as `float32`. An independent `float64` verification found a maximum logOR difference of 3.15e-8 and no disagreements in the E2 estimability-threshold classifications.

### E2 cluster-size diagnostic

The existing pair-specific evaluability diagnostic finds that 7,304,167 of 11,141,189 pooled pair–cluster combinations with at least one evaluable BioSample (65.56%) have only one or two pair-evaluable BioSamples. Each pair-evaluable cluster contributes total E2 weight 1 regardless of its number of evaluable BioSamples. This is a weight-concentration limitation to report and investigate; it does not by itself show that E2 is invalid. Small clusters remain in E2 and their weights are not altered by this diagnostic.

### Association measure

Use the weighted and unweighted 2×2 contingency tables to calculate pairwise log odds ratios.

For genes A and B:

\[
\log(OR)=
\log\left(\frac{n_{11}n_{00}}{n_{10}n_{01}}\right)
\]

For E2, the contingency cells are weighted sums.

Do not use arbitrary pseudo-counts to conceal zero cells.

## 9. Uncertainty and Statistical Testing

Use 2,000 cluster-bootstrap replicates (seed 20261226) to estimate uncertainty for E1, E2, and paired \(\Delta=E2-E1\). Each replicate draws one shared vector of cluster-resampling multiplicities and applies it across all pairs and both estimators. A resampled copy of a cluster counts as a separate copy; each copy contributes E2 total weight 1 for each pair. Pair-specific evaluability and \(n_{c,p}\) remain fixed.

For E1, also calculate conventional iid analytical 95% intervals as a secondary diagnostic. No p-values, z-tests, formal significance claims, or multiple-testing correction are part of this analysis. The primary inference is effect sizes and uncertainty intervals.

Use nearest-rank 95% bootstrap percentile limits: the 1-based ranks are \(\lceil0.025B\rceil\) and \(\lceil0.975B\rceil\), which are 50 and 1,950 for \(B=2,000\). Retain positive and negative infinity as ordered values; do not interpolate across them. For E1, E2, and Delta separately, report attempted, finite, infinite, and undefined replicate counts. If any replicate for a measure is undefined, that measure's interval is UNAVAILABLE; do not omit undefined replicates and calculate limits from the remainder. If no replicate is undefined, calculate limits from all 2,000 values. Flag a measure's interval as unstable when its infinite-replicate rate is strictly greater than 1%, even if percentile limits can be calculated. Flag a pair as interval-unstable when the combined infinite/undefined rate is strictly greater than 1% for any of E1, E2, or Delta. An interval for one measure may remain available when another measure, including Delta, is undefined.

Report confidence intervals and effect sizes. Do not calculate p-values or claim statistical significance.

## 10. Effective Sample Size and Size-Matched Baseline

For each gene pair, calculate the Kish effective sample size of the cluster-aware weights:

\[
n_{\mathrm{eff}}=
\frac{(\sum_i w_i)^2}{\sum_i w_i^2}
\]

### Primary precision-matched baseline

For each pair estimable under the full-data E2 four-cell >=5 rule, let \(\pi_k\) be E2 weighted cell \(k\) divided by the sum of the four E2 cells. The precision-matched target is \(m_p=\sum_k(1/\pi_k)/SE_{boot}(E2)^2\). Calculate \(SE_{boot}(E2)\) as sample standard deviation (ddof=1) of finite successful E2 bootstrap logOR replicates only when the combined infinite/undefined rate is <=1%; otherwise precision matching is invalid. Report the finite-replicate count.

Use 200 random record-level subsamples (seed 20261227) sampled without regard to cluster membership, from pair-evaluable clustered BioSamples only. Use one shared random BioSample ordering per draw across pairs; for each pair take the first \(m_p\) pair-evaluable records in that ordering. Round a fractional target using Python's round-half-up rule, require a minimum of 2, then cap at \(N_p-1\), where \(N_p\) is the pair-evaluable record count. If \(N_p<3\), the target is invalid. Report invalid and capped targets, sampled record count, distinct cluster count, cell counts, estimability failures, and baseline failure rate. No pseudocount is used.

For each pair, report \(u_p=(1+\#\{|baseline\ shift|\geq|observed\ Delta|\})/201\). The fraction of pairs with \(u_p\leq0.05\) is descriptive, not a formal hypothesis test.

### Secondary Kish-matched baseline

Repeat random-record subsampling using pair-specific Kish effective sample size calculated from E2 weights. Process target sizes with the same round-half-up, minimum-2, and \(N_p-1\) cap. Label this baseline optimistic because Kish effective sample size does not account for within-cluster dependence.

## 11. Comparison Metrics

Prioritize continuous effect-size changes.

For each eligible pair, calculate:

\[
\Delta\log(OR)=E2-E1
\]

Summarize:

- Median absolute log-odds-ratio change.
- Distribution of effect-size changes.
- Association sign agreement and sign flips.
- Spearman rank correlation between E1 and E2 estimates.
- Naive versus cluster-bootstrap interval-width ratios.
- Difference between E2 shifts and the size-matched baseline shifts.

Any categories such as "robust" or "lost" must have explicitly stated thresholds chosen before examining final results. Treat them as descriptive labels, not biological classifications.

## 12. Unclustered Comparison

Use the unclustered stratum for a separate descriptive analysis.

Calculate naive pairwise associations using the same fixed gene-pair set where sufficient observations exist.

Compare these estimates with E1 and E2 from the clustered stratum.

Do not call this a validation set or assume unclustered observations are independent of one another.

## 13. Essential Sensitivity Analyses

Prioritize:

1. Exclude all 78 duplicated BioSamples and repeat the primary analysis. This sensitivity is unavailable when the historical duplicate BioSample IDs are not present; do not reconstruct them from a changed live source.
2. Leave the largest cluster out and, where computationally feasible, leave the top 5, 10, and 20 clusters out. Rank clusters by overall cohort size, not pair-specific evaluability.
3. Exclude clusters whose overall cohort size is <=2 as a small-cluster sensitivity; retain them in the primary analysis.
4. Report E1 and E2 separately in overall cluster-size classes 1-2, 3-9, and >=10.
5. Repeat E2 estimability using a four-cell threshold >=10 without changing the fixed pair set.

Do not add majority-rule or any-presence cluster binarization to the primary analysis. These change the estimand and discard within-cluster variation.

Avoid GEE, mixed models, within-cluster CMH, and complex permutation analyses unless a clear scientific need emerges.

## 14. Limitations and Interpretation

The dataset is a public surveillance resource, not a random sample of all *K. pneumoniae* infections or circulating populations.

The analysis can identify statistical gene co-detection patterns among COMPLETE core calls, including acquired and intrinsic determinants. Co-detection cannot establish:

- Physical linkage on the same plasmid or other DNA element.
- Causation or co-selection.
- Horizontal gene transfer.
- Phenotypic antibiotic resistance.
- Outbreak transmission or direct epidemiological relationships.

No gene pair is described as physically linked or as representing alternative alleles unless that relationship is verified using appropriate version-matched reference or sample-level location evidence. Co-detection alone is not such evidence.

An unlisted gene means no reported detection under the operational definition, not proven biological absence.

NCBI-defined genomic clusters are proxies for recent relatedness and depend on the underlying clustering method and threshold.

The selected AMRFinderPlus and reference database window improves processing consistency but limits generalizability to other snapshots and versions.

Only 2,645 records in the initial full-dataset exploration had drug-testing data. Phenotypic resistance is not a primary outcome.

## 15. Reproducibility and Deliverables

Record and preserve:

- BigQuery extraction timestamp.
- Exact SQL query and filters.
- Exported working dataset or reproducible extraction instructions.
- Duplicate-selection decisions.
- Final inclusion and exclusion counts.
- AMR gene parsing and missing-call rules.
- Gene prevalence thresholds and fixed pair set.
- Random seeds and subsampling settings.
- Bootstrap settings.
- Software and dependency versions.
- Generated tables, figures, and analysis outputs.

The final repository should contain reproducible analysis code, tests for key data transformations, a concise results report, and figures that accurately reflect the computed results.

## 16. Scientific Integrity and AI Disclosure

All findings must be calculated from the actual extracted dataset.

Do not invent results, citations, biological explanations, or statistical significance.

Clearly distinguish observations, statistical interpretations, and biological hypotheses.

AI tools may assist with research, implementation, and review, but their contributions must be disclosed in the final submission according to hackathon requirements.
