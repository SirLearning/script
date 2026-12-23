#!/usr/bin/env nextflow
// Reconcile merged v1 genotypes to original cohort labels and v2 phenotypes.
nextflow.enable.dsl=2

process prepare_cohorts {
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '4 GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sample", mode: 'copy', overwrite: false
    input:
    path groups
    path maps
    path psams
    path phenotype
    output:
    path 'assoc.keep'
    path 'assoc.common.keep'
    path 'wgs_core.keep'
    path 'wap_v2.pheno.tsv'
    path 'cohort.audit.tsv'
    path 'phenotype.excluded.tsv'
    path 'phenotype.audit.tsv'
    script:
    """
    set -euo pipefail
    python - <<'PY'
    import csv
    from pathlib import Path
    import pandas as pd

    group_map = {}
    with open('${groups}') as handle:
        for line in handle:
            parts = line.split()
            if not parts or parts[0].startswith('#'):
                continue
            assert len(parts) == 2 and parts[0] not in group_map
            group_map[parts[0]] = parts[1]
    core_groups = {'A', 'AB', 'ABD', 'WAP', 'HZNU', 'Nature'}
    panel_maps = {}
    for filename in '${maps.join(' ')}'.split():
        panel = Path(filename).name.split('.')[1]
        panel = 'Others' if panel == 'ALL' else panel
        entries = {}
        with open(filename) as handle:
            for line in handle:
                if line.startswith('#'):
                    continue
                fields = line.rstrip().split(chr(9))
                assert len(fields) >= 3 and fields[0] not in entries
                entries[fields[0]] = fields[2:]
        panel_maps[panel] = entries
    representatives = {'chr000':'Others', 'chr001':'A', 'chr003':'B', 'chr005':'D'}
    cohort_ids = {'assoc': set(), 'wgs_core': set()}
    panel_assoc = {}
    classifications = {}
    audit = []
    for filename in '${psams.join(' ')}'.split():
        panel = representatives[Path(filename).name[:6]]
        sample_ids = pd.read_table(filename)['#IID'].astype(str).tolist()
        assert len(sample_ids) == len(set(sample_ids))
        panel_assoc[panel] = set()
        for iid in sample_ids:
            members = panel_maps[panel][iid]
            missing = sorted(set(members) - set(group_map))
            groups_found = {group_map[member] for member in members if member in group_map}
            assoc = 'WAP' in groups_found and not missing
            core = bool(groups_found & core_groups) and not missing
            if iid in classifications:
                assert classifications[iid] == (assoc, core), (iid, panel, 'inconsistent cohort membership')
            classifications[iid] = (assoc, core)
            if assoc:
                cohort_ids['assoc'].add(iid)
                panel_assoc[panel].add(iid)
            if core: cohort_ids['wgs_core'].add(iid)
            audit.append([panel, iid, '|'.join(members), '|'.join(sorted(groups_found)), '|'.join(missing), assoc, core])
    with open('cohort.audit.tsv', 'x') as handle:
        writer = csv.writer(handle, delimiter=chr(9), lineterminator=chr(10))
        writer.writerow(['panel', 'IID', 'sources', 'groups', 'unresolved_sources', 'assoc', 'wgs_core'])
        writer.writerows(audit)
    for cohort, ids in cohort_ids.items():
        assert ids
        with open(cohort + '.keep', 'x') as handle:
            print('#IID', *sorted(ids), sep=chr(10), file=handle)
    assert set(panel_assoc) == {'A', 'B', 'D', 'Others'}
    common = set.intersection(*panel_assoc.values())
    phenos, excluded, trait_audit, all_duplicates = [], [], [], set()
    for filename in '${phenotype.join(' ')}'.split():
        trait = Path(filename).name.replace('.accession.tsv', '')
        rows = pd.read_table(filename, dtype=str, keep_default_na=False)
        rows = rows.loc[(rows['trait'] == trait) & (rows['record_level'] == 'accession_mean') & (rows['include_candidate'] == 'YES')].copy()
        rows['value_numeric'] = pd.to_numeric(rows['value_numeric'], errors='coerce')
        rows = rows.dropna(subset=['value_numeric'])
        duplicates = set(rows.loc[rows.duplicated('sequencing_id', keep=False), 'sequencing_id'])
        all_duplicates.update(duplicates)
        excluded.append(rows.loc[rows['sequencing_id'].isin(duplicates)])
        keep = rows.loc[~rows['sequencing_id'].isin(duplicates) & rows['sequencing_id'].isin(common)]
        assert not keep['sequencing_id'].duplicated().any() and len(keep) > 0
        trait_audit.append([trait, len(rows), len(duplicates), len(keep)])
        phenos.append(keep[['sequencing_id','value_numeric']].rename(columns={'sequencing_id':'IID', 'value_numeric':trait + '_mean'}))
    common -= all_duplicates
    with open('assoc.common.keep', 'x') as handle:
        print('#IID', *sorted(common), sep=chr(10), file=handle)
    pd.concat(excluded).to_csv('phenotype.excluded.tsv', sep=chr(9), index=False)
    pd.DataFrame(trait_audit, columns=['trait','numeric_rows','ambiguous_IDs','matched_before_global_exclusion']).to_csv('phenotype.audit.tsv', sep=chr(9), index=False)
    from functools import reduce
    pheno = reduce(lambda left, right: left.merge(right, on='IID', how='outer', validate='one_to_one'), phenos)
    pheno.loc[pheno['IID'].isin(common)].sort_values('IID').to_csv('wap_v2.pheno.tsv', sep=chr(9), index=False, na_rep='NA')
    PY
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    def source = "${params.output_dir}/${params.job}/process/v1_check_mac"
    def merge = "${params.home_dir}/00data/05taxaBamMap"
    def maps = ['A','B','D','ALL'].collect { file("${merge}/final.${it}.taxaMergeMap.txt", checkIfExists:true) }
    def psams = ['000','001','003','005'].collect { file("${source}/chr${it}.plink2.psam", checkIfExists:true) }
    def traits = ['DTA','DTH','DTM','DTSG','FE_Ct_1Plnt','IE_Ct_1Plnt','TN_Ct_1Plnt','FLeafLLng_M_cm','FLeafLWid_M_cm','GW_M_g1000grn','I_SplN_Ct_MSpk','MSpkGW_M_g1000grn','MSpkL_M_cm','MSpkW_M_g','PH_M_cm','PW_M_g','SLUE_M_cm','S_SpkN_Ct_SP','TAwnL_M_cmMSpk','T_SpkN_Ct_SP','T_SplN_Ct_MSpk']
    def phenotypes = traits.collect { file("${params.home_dir}/00data/13phenotype/v2/wap/${it}.accession.tsv", checkIfExists:true) }
    prepare_cohorts(file("${params.output_dir}/meta_data/sample_group.txt", checkIfExists:true), maps, psams, phenotypes)
}
