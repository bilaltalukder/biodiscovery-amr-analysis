# BioDiscovery — Clone-Aware AMR Analysis

## Overview

An investigation into how genomic relatedness influences pairwise co-detection associations among COMPLETE core antimicrobial resistance (AMR) gene calls in *Klebsiella pneumoniae*.

This project uses publicly available bacterial surveillance data from NCBI Pathogen Detection to compare isolate-level gene associations with analyses that account for NCBI-defined genomic clusters.

## Research Question

**To what extent do pairwise co-detection associations among COMPLETE core antimicrobial resistance (AMR) gene calls in NCBI Pathogen Detection *Klebsiella pneumoniae* records change when recent genomic relatedness is accounted for, beyond what reduced sample size alone would cause?**

The cohort was selected using NCBI's `taxgroup_name = 'Klebsiella pneumoniae'` organism-group field. This does not establish that every record is *K. pneumoniae* sensu stricto. The frozen export does not include the separate `scientific_name` field or preserve the historical organism-group edition.

The frozen export records extraction time as **2026-12-25 09:00:55.021135 UTC**. `erd_group` is an NCBI-defined genomic-cluster identifier (the Pathogen SNP-cluster accession) used as a proxy for genomic relatedness. NCBI documentation says the *K. pneumoniae* organism group uses wgMLST clustering; do not interpret `erd_group` as a fixed SNP-distance threshold. The export does not preserve the historical organism-group edition or full clustering configuration.

The analysis includes COMPLETE core AMR detections, which may be acquired or intrinsic; COMPLETE is a detection category, not an acquired/intrinsic classification. POINT and incomplete calls are excluded from primary presence/absence analysis. A gene not listed in a sample means no reported detection under this operational definition, not proven biological absence. Gene co-detection does not establish phenotypic resistance, physical linkage, horizontal transfer, or causation. No eligible gene pair is labeled physically linked or as alternative alleles without appropriate reference or sample-location evidence.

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
- Use a shared-cluster bootstrap and precision-matched random-record baselines to compare effect sizes and uncertainty.
- Perform sensitivity analyses, including the influence of large clusters and unclustered records.
- Do not calculate formal p-values or make statistical-significance claims; report effect sizes and intervals.

The final statistical protocol will be documented before confirmatory analysis.

## Data Source

NCBI Pathogen Detection public isolate data:

- [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/)
- [NCBI Pathogen Detection BigQuery documentation](https://www.ncbi.nlm.nih.gov/pathogens/docs/bigquery/)

## Scientific Limitations

- Genomic clusters are proxies for genomic relatedness, not proof of transmission or outbreaks.
- Gene co-detection does not establish phenotypic resistance, physical linkage, horizontal transfer, or causation.
- Public surveillance datasets may contain sampling and geographic biases.
- Missing cluster assignments and repeated assemblies require explicit handling.
- The existing E2 diagnostic finds 65.56% of pooled pair–cluster weight in clusters with one or two pair-evaluable BioSamples. This is a weight-concentration limitation to report, not proof that E2 is invalid.

## Reproducibility

The completed analysis was run with **Python 3.12.10, 64-bit Windows AMD64**, and **NumPy 2.3.5**. The exact executable path used locally was in a temporary environment and is not portable; select a Python 3.12.10 AMD64 installation on your machine and verify it before running.

From PowerShell at the repository root, create the environment and install the pinned dependency:

```powershell
py -3.12 --version
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements-analysis.txt
.\.venv\Scripts\python.exe -c "import platform, sys, numpy; print(sys.version); print(platform.architecture()[0], platform.machine()); print(numpy.__version__)"
```

Confirm that the interpreter reports Python 3.12.10, `64bit AMD64`, and NumPy 2.3.5. Then run the analysis and complete test suite with that virtual-environment interpreter:

```powershell
.\.venv\Scripts\python.exe scripts/run_primary_association_analysis.py
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

The analysis script reads the three fixed preprocessing files under `outputs/` and writes the `primary_*` analysis results there. The bootstrap and baseline seeds are documented in the analysis report and script. Raw datasets and credentials will not be committed.

## Project Status

**Phase:** Primary association analysis completed using the frozen dataset and fixed preprocessing outputs.

## AI Assistance

AI tools are used for research assistance, methodology review, coding, debugging, and documentation. Their contributions will be disclosed in the final submission.
