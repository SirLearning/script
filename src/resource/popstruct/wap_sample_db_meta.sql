-- Sample metadata export for the WAP population-structure cohort.
--
-- Source of truth is the dbone germplasm database; the sequencing map
-- (WAP.taxaBamMap.txt) only carries Taxa and depth. Run this query once and
-- keep the TSV next to the other frozen inputs, then pass it to
-- `partial_router.nf --partial_task popstruct_meta --popstruct_db_meta <tsv>`.
--
--   psql -d dbone -c "\copy (<query below>) TO 'wap_sample_db_meta.tsv' WITH (FORMAT csv, HEADER true, DELIMITER E'\t')"
--
-- or paste the query into DBeaver and export the result set as TSV.
--
-- One row per sample_unit_name. The studies below are the three that hold the
-- WAP `P*` accession names; filtering on the name prefix keeps the export at
-- the sequenced WAP naming space (~4,000 rows) instead of the full 28k field
-- sample units those studies also contain. Rows are de-duplicated by name,
-- preferring a row that carries a biological status.
select distinct on (s.sample_unit_name)
    s.sample_unit_name                          as sample,
    g.id                                        as germplasm_id,
    g.germplasm_name                            as germplasm_name,
    g.germplasm_name_cn                         as germplasm_name_cn,
    bs.biological_status_name                   as biological_status,
    l.country_name                              as country_name,
    l.country_code                              as country_code,
    l.location_name                             as location_name,
    t.genus                                     as genus,
    t.species                                   as species,
    t.subtaxa                                   as subtaxa
from dbone.sample_unit s
join dbone.germplasm g
    on g.id = s.target_germplasm_id
left join dbone.biological_status bs
    on bs.id = g.biological_status_id
left join dbone.location l
    on l.id = g.origin_location_id
left join dbone.taxonomy t
    on t.id = g.taxonomy_id
where s.record_type = 'canonical_record'
  and s.sample_unit_name like 'P%'
  and s.study_id in (
      select id from dbone.study
      where study_code in ('WAP_PQ', 'WAP_add', 'WAP_SHW_12')
  )
order by s.sample_unit_name,
         (bs.biological_status_name is not null) desc;
