-- Read-only audit of whether the protocol's accession rule resolves each
-- BioSample to exactly one candidate record. The filters match the primary
-- extraction query exactly.
--
-- The result contains one row per BioSample. Summary columns are repeated on
-- each row so the same result provides both per-BioSample diagnostics and
-- dataset-level counts.

WITH filtered AS (
  SELECT
    biosample_acc,
    asm_acc
  FROM `ncbi-pathogen-detect.pdbrowser.isolates`
  WHERE taxgroup_name = 'Klebsiella pneumoniae'
    AND amrfinderplus_version = '4.2.7'
    AND refgene_db_version = '2026-01-21.1'
    AND amrfinderplus_analysis_type = 'COMBINED'
    AND biosample_acc IS NOT NULL
),

per_biosample AS (
  SELECT
    biosample_acc,
    COUNT(*) AS candidate_record_count,
    MIN(asm_acc) AS minimum_nonnull_asm_acc
  FROM filtered
  GROUP BY biosample_acc
),

selection_audit AS (
  SELECT
    p.biosample_acc,
    p.candidate_record_count,
    p.minimum_nonnull_asm_acc,
    COUNTIF(f.asm_acc = p.minimum_nonnull_asm_acc)
      AS minimum_accession_record_count,
    p.minimum_nonnull_asm_acc IS NULL AS all_assembly_accessions_null,
    p.minimum_nonnull_asm_acc IS NOT NULL
      AND COUNTIF(f.asm_acc = p.minimum_nonnull_asm_acc) > 1
      AS tied_minimum_nonnull_accession,
    p.minimum_nonnull_asm_acc IS NOT NULL
      AND COUNTIF(f.asm_acc = p.minimum_nonnull_asm_acc) = 1
      AS has_unambiguous_selection
  FROM per_biosample AS p
  JOIN filtered AS f USING (biosample_acc)
  GROUP BY
    p.biosample_acc,
    p.candidate_record_count,
    p.minimum_nonnull_asm_acc
)

SELECT
  biosample_acc,
  candidate_record_count,
  minimum_nonnull_asm_acc,
  minimum_accession_record_count,
  all_assembly_accessions_null,
  tied_minimum_nonnull_accession,
  has_unambiguous_selection,
  COUNTIF(candidate_record_count > 1) OVER ()
    AS biosamples_with_multiple_candidate_records,
  COUNTIF(all_assembly_accessions_null) OVER ()
    AS biosamples_with_all_null_assembly_accessions,
  COUNTIF(tied_minimum_nonnull_accession) OVER ()
    AS biosamples_with_tied_minimum_nonnull_accessions,
  COUNTIF(has_unambiguous_selection) OVER ()
    AS biosamples_with_unambiguous_selection
FROM selection_audit
ORDER BY biosample_acc;
