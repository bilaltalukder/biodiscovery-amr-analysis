# BioDiscovery — Clone-Aware AMR Analysis

## Overview

An investigation into how genomic relatedness influences apparent antimicrobial resistance (AMR) gene co-occurrence patterns in *Klebsiella pneumoniae*.

This project uses publicly available bacterial surveillance data from NCBI Pathogen Detection to compare isolate-level gene associations with analyses that account for NCBI-defined genomic clusters.

## Research Question

**How do apparent AMR gene co-occurrence patterns change when genomic relatedness is accounted for in publicly reported *Klebsiella pneumoniae* isolates?**

## Objectives

1. Characterize AMR gene frequencies and co-occurrence patterns.
2. Compare associations calculated at the isolate level and genomic-cluster level.
3. Investigate how large clusters influence observed associations.
4. Evaluate the impact of isolates without cluster assignments.
5. Assess the robustness and limitations of the findings.

## Preliminary Dataset Assessment

Exploratory inspection of the NCBI Pathogen Detection BigQuery dataset identified:

| Metric | Preliminary count |
|---|---:|
| Total records | 186,029 |
| Unique BioSample IDs | 185,889 |
| Records with genomic cluster assignments | 129,125 |
| Records without cluster assignments | 56,904 |
| Records with AMR gene data | 186,029 |
| Records with drug-testing data | 2,645 |

These are preliminary counts from the exploratory data snapshot, not final analytical results.

## Planned Methodology

- Extract and standardize AMR gene detections.
- Investigate repeated BioSample IDs and multiple assemblies.
- Define appropriate gene prevalence filters.
- Calculate isolate-level gene associations.
- Develop a cluster-aware comparison that accounts for unequal cluster sizes.
- Apply multiple-testing correction.
- Perform sensitivity analyses, including the influence of large clusters and unclustered records.
- Compare effect sizes, association rankings, and statistical support.

The final statistical protocol will be documented before confirmatory analysis.

## Data Source

NCBI Pathogen Detection public isolate data:

- [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/)
- [NCBI Pathogen Detection BigQuery documentation](https://www.ncbi.nlm.nih.gov/pathogens/docs/bigquery/)

## Scientific Limitations

- Genomic clusters are proxies for genomic relatedness, not proof of transmission or outbreaks.
- Detected resistance genes do not necessarily establish phenotypic resistance.
- Public surveillance datasets may contain sampling and geographic biases.
- Association does not establish causation or physical genetic linkage.
- Missing cluster assignments and repeated assemblies require explicit handling.

## Reproducibility

Analysis code, dependencies, methodology, and generated outputs will be documented in this repository. Raw datasets and credentials will not be committed.

## Project Status

**Phase:** Dataset exploration and research protocol development.

## AI Assistance

AI tools are used for research assistance, methodology review, coding, debugging, and documentation. Their contributions will be disclosed in the final submission.
