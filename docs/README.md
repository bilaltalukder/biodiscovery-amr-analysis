# BioDiscovery research presentation

This is a static GitHub Pages site served from `/docs`. It uses plain HTML, CSS, and browser JavaScript; it has no build step, frontend framework, or CDN dependency.

## Preview locally

From the repository root, start Python's local static server:

```powershell
py -3.12 -m http.server 8000 --directory docs
```

Open <http://localhost:8000/>. Use an HTTP server because browsers restrict `fetch()` when the page is opened directly with a `file:` URL.

## Refresh the compact site data

The presentation data can be rebuilt from the finalized CSVs under `outputs/` without rerunning statistical analysis:

```powershell
py -3.12 scripts/prepare_presentation_data.py
```

The standard-library-only script validates the fixed 48-gene/1,128-pair set and selected report headlines, then writes `docs/data/*.json`. It deliberately does not read or copy the raw dataset, bootstrap replicate CSV, or baseline draw-level CSV. The JSON files retain pair estimates and interval status/count metadata, baseline pair summaries, sensitivity summaries, gene prevalence, and the small-cluster E2 diagnostic.

## Data notes

- [`report.md`](./report.md) is the complete copy of `outputs/primary_association_analysis_report.md` published with the site; the original output remains unchanged.
- Pair identifiers and all displayed numerical values come from the saved analysis outputs. The website does not calculate new association estimates.
- Non-estimable pairs remain in the explorer and carry their primary threshold status. Unavailable bootstrap intervals are labeled explicitly.
- The prevalence view shows all 48 eligible genes within the selected stratum, ranked by observed COMPLETE-call prevalence. It uses positive BioSamples / evaluable BioSamples and excludes unevaluable calls from the denominator.
- The source analysis includes all COMPLETE core AMR detections (acquired and intrinsic). It does not establish biological absence, phenotype, linkage, transfer, causation, or species-level specificity.
