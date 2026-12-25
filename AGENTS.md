# BioDiscovery — Agent Instructions

## Project
**Clone-aware analysis of antimicrobial resistance (AMR) gene associations in *Klebsiella pneumoniae*.**

Research question:

How do apparent AMR gene co-occurrence patterns change when genomic relatedness is accounted for in publicly reported *K. pneumoniae* isolates?

## Team Workflow
- GPT-6: Research coordination, scientific reasoning, architecture, and quality control.
- Claude: Independent literature research, critical methodology review, and scientific verification.
- Codex: Implementation, debugging, testing, and documentation support.
- The human project owner makes final decisions and must understand the work.

## Scientific Integrity
- Never fabricate data, results, citations, or experimental findings.
- Clearly distinguish observed results, hypotheses, and interpretations.
- Cite external datasets, publications, and software.
- Do not claim correlation proves causation, physical linkage, or horizontal gene transfer.
- Do not describe NCBI genomic clusters as confirmed clones or outbreaks. Use "NCBI-defined genomic clusters as proxies for genomic relatedness."
- Public surveillance isolates are not necessarily representative of the entire bacterial population.
- Document limitations and uncertainty.

## Data Handling
- Primary source: NCBI Pathogen Detection public isolate dataset.
- Organism: *Klebsiella pneumoniae*.
- The exploratory dataset contained 186,029 records.
- 56,904 records lacked genomic cluster assignments.
- 140 BioSample IDs appeared more than once, each with two assemblies.
- Do not blindly deduplicate or merge records with different AMR profiles.
- Only 2,645 records had drug-testing data in the exploratory snapshot. Do not treat detected AMR genes as equivalent to experimentally measured resistance.
- Never commit large raw datasets, credentials, or private information.

## Analysis Requirements
- Compare isolate-level and cluster-aware AMR gene association patterns.
- Account for unequal cluster sizes.
- Investigate the effect of large clusters.
- Handle records without cluster assignments explicitly.
- Investigate repeated BioSample IDs and multiple assemblies.
- Apply appropriate multiple-testing correction.
- Include sensitivity analyses.
- Report effect sizes and uncertainty, not just statistical significance.
- Do not finalize analytical methods without documenting and reviewing their rationale.

## Engineering Requirements
- Keep code modular and reproducible.
- Use fixed random seeds where randomness is involved.
- Document dependencies and execution instructions.
- Add tests for important analytical functions.
- Never overwrite source data.
- Keep generated results separate from raw inputs.
- Do not silently change the research protocol.

## Agent Rules
Before major implementation:
1. Read README.md and this file.
2. Inspect the existing repository.
3. Explain the intended changes.
4. Do not invent missing scientific decisions.
5. Flag methodological concerns instead of hiding them.
6. Report files changed, commands run, and test results.

## Deliverable
Produce a reproducible, scientifically defensible analysis with clear visualizations, documented methodology, limitations, and a polished hackathon presentation.
