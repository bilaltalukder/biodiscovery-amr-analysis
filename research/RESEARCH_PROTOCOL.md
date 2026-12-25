# Research Protocol — Clone-Aware AMR Associations

**Project:** BioDiscovery  
**Organism:** *Klebsiella pneumoniae*  
**Status:** Revised protocol — pending final statistical review

## 1. Research Question

To what extent do pairwise AMR gene associations estimated from isolate-level records change when recent genomic relatedness is accounted for, beyond what reduced sample size alone would cause?

## 2. Research Motivation

Public bacterial surveillance datasets may contain many closely related isolates. Treating all records as independent can give heavily represented genomic groups disproportionate influence over observed gene associations.

This project audits how accounting for genomic relatedness changes observed AMR gene co-occurrence patterns.

It is an applied analysis of an existing public resource, not a claim to have invented a new statistical method.

## 3. Data Source and Primary Subset

Source:

`ncbi-pathogen-detect.pdbrowser.isolates`

Organism:

`Klebsiella pneumoniae`

Proposed primary processing subset:

- AMRFinderPlus version: `4.2.7`
- Reference database: `2026-01-21.1`
- Analysis type: `COMBINED`

Exploratory query identified 83,101 records in this subset.

This subset is selected for processing consistency, not because it is necessarily representative of the entire surveillance dataset.

## 4. Unit of Analysis and Duplicate Handling

The biological sampling unit will be the BioSample, not an assembly record.

In the proposed subset:
- 83,101 records.
- 83,023 unique BioSamples.
- 78 BioSamples with multiple assemblies.
- 54 of these have conflicting core AMR profiles.
- No duplicated BioSamples were assigned to multiple genomic clusters.

**Primary rule:** exclude all 78 duplicated BioSamples from the primary analysis to avoid treating multiple assemblies from one sample as independent observations.

**Sensitivity analysis:** retain the 24 duplicated BioSamples whose core profiles agree, collapsing each to one BioSample-level profile. Conflicting profiles remain excluded.

Document the number of records and samples removed at every stage.

## 5. AMR Gene Processing

Primary data field:

`AMR_genotypes_core`

A validation query confirmed that the first 20 inspected core entries matched their corresponding entries in `AMR_genotypes` when gene names and detection methods were parsed separately.

Primary acquired-gene analysis:
- Include COMPLETE core gene detections.
- Exclude POINT mutations from the acquired-gene matrix.
- Analyze POINT mutations separately as genetic markers.

Additional detection categories:
- PARTIAL
- PARTIAL_END_OF_CONTIG
- MISTRANSLATION
- HMM

Exclude these from the primary analysis. Preserve their counts and investigate alternative inclusion rules in sensitivity analyses where scientifically appropriate.

The `plus` field is not a confidence score. Core and plus elements must not be conflated.

## 6. Genomic Clusters and Unclustered Records

Use `erd_group` as the NCBI-defined genomic cluster identifier.

Describe these clusters as proxies for genomic relatedness, not confirmed clones or outbreaks.

Analyze records with cluster assignments separately from records without assignments.

Missing cluster assignment does not establish biological independence.

The primary comparison will use the clustered subset. The unclustered subset will be described and analyzed separately where appropriate.

## 7. Primary Statistical Comparison

Compare:

**A. Naive isolate-level analysis**

Estimate pairwise AMR gene associations across eligible clustered BioSamples, treating each BioSample as an independent observation.

**B. Cluster-aware analysis**

Reduce the influence of heavily represented genomic clusters. Candidate approaches include inverse cluster-size weighting and repeated representative sampling.

The final estimator must account for unequal cluster sizes and be documented before confirmatory analysis.

**C. Size-matched baseline**

Repeatedly draw random isolate-level samples with approximately the same number of observations as the cluster-aware analysis, without accounting for cluster membership.

This estimates how much apparent association loss could result from reduced sample size alone.

## 8. Statistical Measures

Candidate measures:
- Log odds ratios.
- Confidence intervals.
- Association sign agreement.
- Association rank correlation.
- Fisher's exact tests where appropriate.
- Benjamini–Hochberg correction for multiple testing.
- Cluster bootstrap intervals.

Statistical significance alone will not determine whether an association is robust.

## 9. Sensitivity Analyses

Prioritize:
1. Size-matched random-sampling baseline.
2. Exclusion of the largest clusters.
3. Alternative cluster weighting strengths.
4. Alternative treatment of duplicate BioSamples.
5. Alternative gene prevalence thresholds.
6. Strict versus inclusive AMR detection definitions.
7. Separate comparison of clustered and unclustered records.
8. AMR reference-database and analysis-type restrictions.

## 10. Interpretation and Limitations

Gene co-occurrence does not establish:
- Physical linkage on the same DNA element.
- Causation or co-selection.
- Horizontal gene transfer.
- Phenotypic antibiotic resistance.
- Outbreak transmission.

The public surveillance dataset is not a random population sample. Results apply to the selected database snapshot and analysis definitions.

Only 2,645 records in the initial full-dataset exploration had drug-testing data. Phenotypic resistance will not be a primary outcome.

## 11. Reproducibility

Record:
- Extraction timestamp.
- SQL query and filtering logic.
- Software and dependency versions.
- Random seeds.
- Inclusion and exclusion rules.
- Statistical methods.
- Sensitivity-analysis settings.
- All generated results and figures.

## 12. Independent Review

Claude will independently review the revised protocol, particularly the duplicate handling, gene definitions, cluster-aware estimators, and size-matched baseline.

No confirmatory analysis should begin until the statistical design has been finalized and its limitations documented.
**No confirmatory analysis should begin until the protocol has been reviewed and the major methodological decisions have been documented.**
