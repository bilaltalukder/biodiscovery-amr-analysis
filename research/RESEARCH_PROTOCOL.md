# Research Protocol — Clone-Aware AMR Associations

**Project:** BioDiscovery 2026  
**Organism:** *Klebsiella pneumoniae*  
**Status:** Final pre-implementation protocol  
**Primary objective:** Audit how accounting for genomic relatedness changes estimated pairwise AMR gene associations in public surveillance records.

---

## 1. Research Question

To what extent do pairwise AMR gene associations estimated from isolate-level records in NCBI Pathogen Detection change when recent genomic relatedness is accounted for, beyond what reduced sample size alone would cause?

## 2. Research Motivation and Contribution

Public bacterial surveillance datasets can contain many closely related isolates. If those records are treated as independent observations, heavily represented genomic groups can exert disproportionate influence on estimated gene associations.

This project investigates whether and how pairwise AMR gene co-occurrence estimates change when each genomic cluster is given equal total influence.

The contribution is an applied audit of a public genomic surveillance resource. It is not a claim of a new statistical method or a confirmed biological discovery.

## 3. Data Source and Primary Dataset

**Source table:**

`ncbi-pathogen-detect.pdbrowser.isolates`

**Organism filter:**

`taxgroup_name = 'Klebsiella pneumoniae'`

**Primary processing subset:**

- AMRFinderPlus version: `4.2.7`
- Reference gene database: `2026-01-21.1`
- Analysis type: `COMBINED`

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

### Primary acquired-gene analysis

Include COMPLETE core gene detections.

For each target gene in each selected assembly:

- `1`: COMPLETE detection.
- `NA`: a partial, partial-end-of-contig, or mistranslation call for that target gene.
- `0`: no reported detection of that target gene, provided the record is otherwise eligible for the analysis.

Do not convert partial or mistranslated calls into absence. They indicate uncertainty in the relevant call.

The analysis must document how missing calls are handled and report the number of evaluable records for each gene.

POINT mutations are excluded from the primary acquired-gene analysis. They may be summarized separately for a small number of prevalent mutations if time permits.

HMM detections are excluded from the primary analysis.

The `plus` designation is not a confidence score. Core and plus categories must not be treated as interchangeable.

## 6. Cluster Assignment and Analysis Population

Use `erd_group` as the NCBI genomic cluster identifier.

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

Use a cluster bootstrap, resampling whole genomic clusters, to estimate uncertainty for both E1 and E2.

For E1, also calculate a conventional independent-observation interval. Comparing it with the cluster-bootstrap interval helps quantify how much uncertainty may be understated when genomic clustering is ignored.

Use bootstrap standard errors to calculate Wald statistics for eligible associations. Apply Benjamini–Hochberg correction separately within each estimator.

The bootstrap replicate count should be at least 500 for the final analysis if computationally feasible.

Report confidence intervals and effect sizes, not just p-values.

## 10. Effective Sample Size and Size-Matched Baseline

For each gene pair, calculate the Kish effective sample size of the cluster-aware weights:

\[
n_{\mathrm{eff}}=
\frac{(\sum_i w_i)^2}{\sum_i w_i^2}
\]

### Primary baseline

Generate 200 random subsamples of the clustered BioSamples, sampling without regard to cluster membership.

Use the corresponding pair-specific effective sample size as the primary target sample size, rounded to a valid integer.

Calculate each subsample's log odds ratio and its shift from the full-data E1 estimate.

### Secondary baseline

Repeat the comparison using the number of distinct genomic clusters as the target sample size.

This helps distinguish changes associated with reduced sample size from changes associated with equalizing cluster influence.

For each gene pair, compare:

- E1 full-data log odds ratio.
- E2 cluster-aware log odds ratio.
- Distribution of random-subsample log odds ratios.

Report the difference in magnitude and direction of the E2 shift relative to the random-subsampling shifts.

Do not interpret a loss of statistical significance alone as evidence of clonal inflation.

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

1. Exclude all 78 duplicated BioSamples and repeat the primary analysis.
2. Leave the largest genomic cluster out and repeat E1 and E2.
3. Vary the cluster-weighting exponent as an optional robustness analysis:

\[
w_i=\frac{1}{n_c^\alpha},\quad 0\leq\alpha\leq1
\]

4. Compare strict COMPLETE-only calls with a clearly documented alternative treatment of uncertain calls, if scientifically justified.

Do not add majority-rule or any-presence cluster binarization to the primary analysis. These change the estimand and discard within-cluster variation.

Avoid GEE, mixed models, within-cluster CMH, and complex permutation analyses unless a clear scientific need emerges.

## 14. Limitations and Interpretation

The dataset is a public surveillance resource, not a random sample of all *K. pneumoniae* infections or circulating populations.

The analysis can identify statistical co-occurrence patterns. It cannot establish:

- Physical linkage on the same plasmid or other DNA element.
- Causation or co-selection.
- Horizontal gene transfer.
- Phenotypic antibiotic resistance.
- Outbreak transmission or direct epidemiological relationships.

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
