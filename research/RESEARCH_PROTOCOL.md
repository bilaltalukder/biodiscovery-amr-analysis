# Research Protocol — Clone-Aware AMR Associations

**Project:** BioDiscovery  
**Organism:** *Klebsiella pneumoniae*  
**Data source:** NCBI Pathogen Detection public isolate dataset  
**Status:** Proposed protocol — pending independent review

## 1. Research Question

How do apparent AMR gene co-occurrence patterns change when genomic relatedness is accounted for in publicly reported *K. pneumoniae* isolates?

## 2. Scientific Motivation

Bacterial surveillance datasets can contain many closely related isolates. If related isolates share resistance genes, treating every record as independent may overstate the apparent strength or generality of gene associations.

This project investigates how accounting for genomic relatedness changes the observed patterns.

Population structure and clonal relatedness are already recognized challenges in bacterial genomic analysis. This project is an applied investigation using a large public surveillance resource, not a claim to have invented a new statistical method.

## 3. Dataset

The exploratory source is:

`ncbi-pathogen-detect.pdbrowser.isolates`

Filtered organism:

`Klebsiella pneumoniae`

Relevant fields include:

- `biosample_acc`
- `asm_acc`
- `erd_group`
- `AMR_genotypes`
- `AMR_genotypes_core`
- `collection_date`
- `geo_loc_name`
- `host`
- `AST_phenotypes`
- `amrfinderplus_version`
- `refgene_db_version`

Preliminary inspection found 186,029 records, 129,125 records with cluster assignments, 56,904 without assignments, and 2,645 with drug-testing data.

## 4. Unit of Analysis

The record, BioSample, and assembly are not automatically interchangeable.

Repeated BioSample IDs were observed, with multiple assemblies and sometimes different AMR profiles.

Before the primary analysis, investigate:
- Whether repeated records represent distinct assemblies or other database-level duplication.
- Whether AMR profiles differ between assemblies from the same BioSample.
- Whether a defensible BioSample-level aggregation or assembly-selection rule exists.

Do not silently discard records or merge conflicting profiles.

## 5. AMR Gene Processing

Extract gene detections from `AMR_genotypes`.

Inspect detection methods and decide how to handle:
- Complete detections.
- Partial detections.
- Point mutations.
- Mistranslations or uncertain calls.

Define gene inclusion thresholds before testing associations. Rare genes and near-universal genes may need filtering because they provide limited information for pairwise association testing.

## 6. Primary Comparison

Compare AMR gene co-occurrence patterns using:

**A. Isolate-level analysis**

Calculate pairwise gene associations across eligible records.

**B. Cluster-aware analysis**

Account for the fact that records within the same NCBI-defined genomic cluster may not represent independent observations.

The precise cluster-aware statistical method must be selected after reviewing alternatives. It must account for unequal cluster sizes and must not simply count any gene detected in a cluster as equally informative regardless of cluster size.

## 7. Statistical Analysis

Candidate approaches include:
- Pairwise contingency tables.
- Odds ratios and confidence intervals.
- Phi coefficients.
- Fisher's exact tests where appropriate.
- Benjamini–Hochberg correction for multiple comparisons.
- Cluster-aware resampling or permutation methods.

These are candidate methods, not yet a finalized statistical protocol.

## 8. Sensitivity Analyses

Evaluate:
- Excluding the largest genomic clusters.
- Alternative gene prevalence thresholds.
- Different treatments of repeated BioSample IDs.
- Excluding records without genomic cluster assignments.
- Alternative handling of uncertain AMR detection methods.

## 9. Interpretation

A gene association indicates statistical co-occurrence, not necessarily:
- Physical linkage on the same DNA element.
- Causation.
- Horizontal gene transfer.
- Phenotypic antibiotic resistance.
- Outbreak transmission.

NCBI-defined genomic clusters will be described as proxies for genomic relatedness, not confirmed clones or outbreaks.

## 10. Reproducibility

Record:
- Dataset extraction date.
- Query and filtering logic.
- Software and dependency versions.
- Random seeds.
- Statistical tests and correction procedures.
- Exclusion criteria.
- Sensitivity-analysis settings.

## 11. Independent Review

Before implementation, request an independent review of the research question, data quality, statistical design, potential biases, and feasibility.

**No confirmatory analysis should begin until the protocol has been reviewed and the major methodological decisions have been documented.**
