-- BioDiscovery 2026
-- Primary K. pneumoniae extraction
-- One assembly record per BioSample.
-- Selection is content-blind: lowest non-null assembly accession.

WITH filtered AS (
  SELECT
    CURRENT_TIMESTAMP() AS extraction_timestamp_utc,
    biosample_acc,
    asm_acc,
    erd_group,
    collection_date,
    geo_loc_name,
    isolation_source,
    epi_type,
    number_amr_genes,
    number_core_amr_genes,
    amrfinderplus_version,
    refgene_db_version,
    amrfinderplus_analysis_type,
    TO_JSON_STRING(AMR_genotypes_core) AS core_genes_json

  FROM `ncbi-pathogen-detect.pdbrowser.isolates`

  WHERE taxgroup_name = 'Klebsiella pneumoniae'
    AND amrfinderplus_version = '4.2.7'
    AND refgene_db_version = '2026-01-21.1'
    AND amrfinderplus_analysis_type = 'COMBINED'
    AND biosample_acc IS NOT NULL
),

ranked AS (
  SELECT
    *,
    ROW_NUMBER() OVER (
      PARTITION BY biosample_acc
      ORDER BY
        IF(asm_acc IS NULL, 1, 0),
        asm_acc ASC
    ) AS assembly_rank
  FROM filtered
)

SELECT
  extraction_timestamp_utc,
  biosample_acc,
  asm_acc,
  erd_group,
  collection_date,
  geo_loc_name,
  isolation_source,
  epi_type,
  number_amr_genes,
  number_core_amr_genes,
  amrfinderplus_version,
  refgene_db_version,
  amrfinderplus_analysis_type,
  core_genes_json

FROM ranked
WHERE assembly_rank = 1;
