-- Read-only comparison of the current filtered source with the exported CSV.
-- Before running, upload data/raw/kp_amr_primary.csv to BigQuery as a table
-- and replace `biodiscovery-2026.biodiscovery_audit.kp_amr_primary_export` below with
-- that table's fully qualified name.
--
-- The source table and all source filters below match
-- sql/extract_primary_dataset.sql exactly. This returns one summary row,
-- including arrays of BioSample IDs present on only one side.

WITH filtered_source AS (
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

exported_ids AS (
  SELECT DISTINCT biosample_acc
  FROM `biodiscovery-2026.biodiscovery_audit.kp_amr_primary_export`
  WHERE biosample_acc IS NOT NULL
),

source_by_biosample AS (
  SELECT
    biosample_acc,
    COUNT(*) AS candidate_record_count,
    MIN(asm_acc) AS minimum_nonnull_asm_acc
  FROM filtered_source
  GROUP BY biosample_acc
),

source_selection AS (
  SELECT
    b.biosample_acc,
    b.candidate_record_count,
    b.minimum_nonnull_asm_acc,
    COUNTIF(s.asm_acc = b.minimum_nonnull_asm_acc)
      AS minimum_accession_record_count
  FROM source_by_biosample AS b
  JOIN filtered_source AS s USING (biosample_acc)
  GROUP BY
    b.biosample_acc,
    b.candidate_record_count,
    b.minimum_nonnull_asm_acc
),

source_ids AS (
  SELECT biosample_acc
  FROM source_by_biosample
),

source_summary AS (
  SELECT
    (SELECT COUNT(*) FROM filtered_source) AS current_source_record_count,
    COUNT(*) AS current_distinct_biosample_count,
    COUNTIF(candidate_record_count > 1)
      AS source_biosamples_with_multiple_candidate_records,
    COUNTIF(minimum_nonnull_asm_acc IS NULL)
      AS source_biosamples_with_all_null_assembly_accessions,
    COUNTIF(minimum_nonnull_asm_acc IS NOT NULL
      AND minimum_accession_record_count > 1)
      AS source_biosamples_with_tied_minimum_nonnull_accessions,
    COUNTIF(minimum_nonnull_asm_acc IS NOT NULL
      AND minimum_accession_record_count = 1)
      AS source_biosamples_with_unambiguous_selection
  FROM source_selection
),

export_summary AS (
  SELECT COUNT(*) AS exported_distinct_biosample_count
  FROM exported_ids
),

comparison AS (
  SELECT
    COUNTIF(s.biosample_acc IS NULL)
      AS exported_biosamples_absent_from_current_source,
    COUNTIF(e.biosample_acc IS NULL)
      AS current_source_biosamples_absent_from_export,
    ARRAY_AGG(IF(s.biosample_acc IS NULL, e.biosample_acc, NULL)
      IGNORE NULLS ORDER BY e.biosample_acc)
      AS exported_biosample_ids_absent_from_current_source,
    ARRAY_AGG(IF(e.biosample_acc IS NULL, s.biosample_acc, NULL)
      IGNORE NULLS ORDER BY s.biosample_acc)
      AS current_source_biosample_ids_absent_from_export
  FROM exported_ids AS e
  FULL OUTER JOIN source_ids AS s USING (biosample_acc)
)

SELECT
  source_summary.current_source_record_count,
  source_summary.current_distinct_biosample_count,
  export_summary.exported_distinct_biosample_count,
  comparison.exported_biosamples_absent_from_current_source,
  comparison.current_source_biosamples_absent_from_export,
  comparison.exported_biosample_ids_absent_from_current_source,
  comparison.current_source_biosample_ids_absent_from_export,
  source_summary.source_biosamples_with_multiple_candidate_records,
  source_summary.source_biosamples_with_all_null_assembly_accessions,
  source_summary.source_biosamples_with_tied_minimum_nonnull_accessions,
  source_summary.source_biosamples_with_unambiguous_selection
FROM source_summary
CROSS JOIN export_summary
CROSS JOIN comparison;
