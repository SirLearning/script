#!/usr/bin/env nextflow
// Genomewide LD-pruned common SNP GRM for the matched 1993 WAP association panel.
//
// Marker source: the v4 (ploidy-clean) common, physically LD-pruned marker set
// from 22popstruct.genome/19run_v4_admixture (MAF >= 0.05, --indep-pairwise
// 1000kb 1 0.2).  This workflow restricts that set to the current WAP cohort,
// re-applies WAP MAF/missingness filters and WAP LD pruning, and builds the
// GCTA-format GRM with PLINK2.  It deliberately does not use the v1_1_exon
// rare-variant exon extracts as genotype input; final markers are checked to
// have zero overlap with the rare tested sets.
nextflow.enable.dsl=2

process build_wap_grm {
    tag 'wap 1993 GRM'
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '64 GB'
    maxForks 1
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/grm", mode: 'copy', overwrite: false, pattern: 'wap.grm.{bin,N.bin,id,build.tsv}'

    input:
    path a_bed
    path a_bim
    path a_fam
    path b_bed
    path b_bim
    path b_fam
    path d_bed
    path d_bim
    path d_fam
    path keep

    output:
    path 'wap.grm.bin', emit: grm_bin
    path 'wap.grm.N.bin', emit: grm_n_bin
    path 'wap.grm.id', emit: grm_id
    path 'wap.grm.markers.bim', emit: markers_bim
    path 'wap.grm.markers.qc.afreq', emit: markers_afreq
    path 'wap.grm.markers.qc.vmiss', emit: markers_vmiss
    path 'wap.grm.build.tsv', emit: build_tsv

    script:
    def a_prefix = a_bed.name.replaceAll(/\.bed$/, '')
    def b_prefix = b_bed.name.replaceAll(/\.bed$/, '')
    def d_prefix = d_bed.name.replaceAll(/\.bed$/, '')
    """
    set -euo pipefail

    # 1. Matched WAP samples only; common, adequately called markers in WAP.
    plink2 --bfile ${a_prefix} --keep ${keep} --allow-extra-chr \\
        --maf 0.05 --geno 0.2 --indiv-sort natural --threads ${task.cpus} \\
        --make-bed --out A.wap
    plink2 --bfile ${b_prefix} --keep ${keep} --allow-extra-chr \\
        --maf 0.05 --geno 0.2 --indiv-sort natural --threads ${task.cpus} \\
        --make-bed --out B.wap
    plink2 --bfile ${d_prefix} --keep ${keep} --allow-extra-chr \\
        --maf 0.05 --geno 0.2 --indiv-sort natural --threads ${task.cpus} \\
        --make-bed --out D.wap
    test "\$(wc -l < A.wap.bim)" -gt 0
    test "\$(wc -l < B.wap.bim)" -gt 0
    test "\$(wc -l < D.wap.bim)" -gt 0

    # 2. Merge A/B/D marker sets.  All three filesets share the same 1993
    #    WAP samples, in the same natural-sort order.
    echo "\$PWD/A.wap.bed \$PWD/A.wap.bim \$PWD/A.wap.fam" > merge_list.txt
    echo "\$PWD/B.wap.bed \$PWD/B.wap.bim \$PWD/B.wap.fam" >> merge_list.txt
    echo "\$PWD/D.wap.bed \$PWD/D.wap.bim \$PWD/D.wap.fam" >> merge_list.txt
    plink --merge-list merge_list.txt --allow-extra-chr --make-bed --out merged

    # 3. WAP-specific common/missing QC and physical LD pruning.
    plink2 --bfile merged --allow-extra-chr --maf 0.05 --geno 0.2 \\
        --indep-pairwise 1000kb 1 0.2 --threads ${task.cpus} --out wap.ld
    plink2 --bfile merged --allow-extra-chr --extract wap.ld.prune.in \\
        --make-bed --threads ${task.cpus} --out wap.grm.markers

    # 4. GCTA-format GRM.  meanimpute makes missing calls explicit and keeps
    #    the pairwise N identical to the final marker count.
    plink2 --bfile wap.grm.markers --allow-extra-chr \\
        --make-grm-bin meanimpute --threads ${task.cpus} --out wap

    # 5. Marker-level QC inputs and an independent LD-prune recheck.
    plink2 --bfile wap.grm.markers --allow-extra-chr --freq --missing \\
        --threads ${task.cpus} --out wap.grm.markers.qc
    plink2 --bfile wap.grm.markers --allow-extra-chr \\
        --indep-pairwise 1000kb 1 0.2 --threads ${task.cpus} --out wap.grm.ldcheck

    final_markers="\$(wc -l < wap.grm.markers.bim)"
    n_samples="\$(wc -l < wap.grm.id)"
    grm_bytes="\$(stat -c %s wap.grm.bin)"
    test "\$final_markers" -gt 0
    test "\$n_samples" -eq 1993
    test "\$grm_bytes" -eq \$(( n_samples * (n_samples + 1) / 2 * 4 ))
    test "\$(wc -l < wap.grm.ldcheck.prune.in)" -eq "\$final_markers"
    test ! -s wap.grm.ldcheck.prune.out

    {
        printf 'metric\tvalue\n'
        printf 'marker_source\tv4_filtered_19run_v4_admixture_common_1000kb\n'
        printf 'maf_min\t0.05\n'
        printf 'missing_max\t0.2\n'
        printf 'ld_window\t1000kb\n'
        printf 'ld_step\t1\n'
        printf 'ld_r2\t0.2\n'
        printf 'grm_estimator\tmeanimpute\n'
        printf 'candidate_markers_A\t%s\n' "\$(wc -l < ${a_bim})"
        printf 'candidate_markers_B\t%s\n' "\$(wc -l < ${b_bim})"
        printf 'candidate_markers_D\t%s\n' "\$(wc -l < ${d_bim})"
        printf 'wap_markers_A\t%s\n' "\$(wc -l < A.wap.bim)"
        printf 'wap_markers_B\t%s\n' "\$(wc -l < B.wap.bim)"
        printf 'wap_markers_D\t%s\n' "\$(wc -l < D.wap.bim)"
        printf 'merged_markers\t%s\n' "\$(wc -l < merged.bim)"
        printf 'ld_prune_in\t%s\n' "\$(wc -l < wap.ld.prune.in)"
        printf 'ld_prune_out\t%s\n' "\$(wc -l < wap.ld.prune.out)"
        printf 'final_markers\t%s\n' "\$final_markers"
        printf 'grm_samples\t%s\n' "\$n_samples"
        printf 'grm_entries\t%s\n' "\$(( n_samples * (n_samples + 1) / 2 ))"
        printf 'grm_bytes\t%s\n' "\$grm_bytes"
        printf 'ld_recheck_in\t%s\n' "\$(wc -l < wap.grm.ldcheck.prune.in)"
        printf 'ld_recheck_out\t%s\n' "\$(wc -l < wap.grm.ldcheck.prune.out)"
    } > wap.grm.build.tsv
    """
}

process check_wap_grm {
    tag 'wap GRM checks'
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '64 GB'
    maxForks 1
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/grm", mode: 'copy', overwrite: false, pattern: 'wap.grm.{check.tsv,markers.tsv,matrix.tsv,sha256}'

    input:
    path grm_bin
    path grm_n_bin
    path grm_id
    path markers_bim
    path markers_afreq
    path markers_vmiss
    path build_tsv
    path a_bim
    path b_bim
    path d_bim
    path rare_a_protein
    path rare_a_plof
    path rare_b_protein
    path rare_b_plof
    path rare_d_protein
    path rare_d_plof
    path a_analysis_bim
    path b_analysis_bim
    path d_analysis_bim
    path a_variant_sets
    path b_variant_sets
    path d_variant_sets
    path a_wap_counts
    path b_wap_counts
    path d_wap_counts
    path a_wgs_counts
    path b_wgs_counts
    path d_wgs_counts
    path exclude_rows
    path keep
    val expected_samples
    val expected_candidates
    val maf_min
    val miss_max
    val eig_tolerance

    output:
    path 'wap.grm.check.tsv'
    path 'wap.grm.markers.tsv'
    path 'wap.grm.matrix.tsv'
    path 'wap.grm.sha256'

    script:
    """
    set -euo pipefail
    export NUMBA_CACHE_DIR="\${PWD}/.numba_cache"
    export MPLCONFIGDIR="\${PWD}/.mplconfig"
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python - <<'PY'
import sys
if "${params.src_dir}" and "${params.src_dir}" != "null":
    sys.path.insert(0, "${params.src_dir}/python")
from genetics.genomics.sample.grm import run_grm_checks

failed = run_grm_checks(
    'wap',
    '${keep}',
    '${markers_bim}',
    '${markers_afreq}',
    '${markers_vmiss}',
    {'A': '${a_bim}', 'B': '${b_bim}', 'D': '${d_bim}'},
    {
        'A': ['${rare_a_protein}', '${rare_a_plof}'],
        'B': ['${rare_b_protein}', '${rare_b_plof}'],
        'D': ['${rare_d_protein}', '${rare_d_plof}'],
    },
    'wap.grm.check.tsv',
    'wap.grm.markers.tsv',
    'wap.grm.matrix.tsv',
    expected_sample_count=${expected_samples},
    expected_candidate_markers=${expected_candidates},
    maf_min=${maf_min},
    miss_max=${miss_max},
    eig_tolerance=${eig_tolerance},
    rare_allele_bims={
        'A': '${a_analysis_bim}',
        'B': '${b_analysis_bim}',
        'D': '${d_analysis_bim}',
    },
    rare_exact_variant_sets={
        'A': '${a_variant_sets}',
        'B': '${b_variant_sets}',
        'D': '${d_variant_sets}',
    },
    rare_exact_wap_counts={
        'A': '${a_wap_counts}',
        'B': '${b_wap_counts}',
        'D': '${d_wap_counts}',
    },
    rare_exact_wgs_counts={
        'A': '${a_wgs_counts}',
        'B': '${b_wgs_counts}',
        'D': '${d_wgs_counts}',
    },
    rare_exact_exclude_path='${exclude_rows}',
)
if failed:
    raise SystemExit(f'{failed} GRM checks failed; see wap.grm.check.tsv')
PY
    sha256sum wap.grm.bin wap.grm.N.bin wap.grm.id wap.grm.build.tsv \\
        wap.grm.markers.tsv wap.grm.matrix.tsv wap.grm.check.tsv > wap.grm.sha256
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    def base = "${params.output_dir}/${params.job}/process/${params.mod}"
    def stats_info = "${params.output_dir}/${params.job}/stats/${params.mod}/info"
    def beds = "${params.home_dir}/22popstruct.genome/19run_v4_admixture/beds"
    def keep = file("${base}/sample/assoc.common.keep", checkIfExists: true)
    def a_bim = file("${beds}/A.1000kb.common.bim", checkIfExists: true)
    def b_bim = file("${beds}/B.1000kb.common.bim", checkIfExists: true)
    def d_bim = file("${beds}/D.1000kb.common.bim", checkIfExists: true)
    def a_analysis_bim = file("${base}/analysis_input/A.analysis.bim", checkIfExists: true)
    def b_analysis_bim = file("${base}/analysis_input/B.analysis.bim", checkIfExists: true)
    def d_analysis_bim = file("${base}/analysis_input/D.analysis.bim", checkIfExists: true)
    def a_variant_sets = file("${stats_info}/A.variant_sets.tsv", checkIfExists: true)
    def b_variant_sets = file("${stats_info}/B.variant_sets.tsv", checkIfExists: true)
    def d_variant_sets = file("${stats_info}/D.variant_sets.tsv", checkIfExists: true)
    def a_wap_counts = file("${base}/variant/A.assoc.acount", checkIfExists: true)
    def b_wap_counts = file("${base}/variant/B.assoc.acount", checkIfExists: true)
    def d_wap_counts = file("${base}/variant/D.assoc.acount", checkIfExists: true)
    def a_wgs_counts = file("${base}/variant/A.wgs_core.acount", checkIfExists: true)
    def b_wgs_counts = file("${base}/variant/B.wgs_core.acount", checkIfExists: true)
    def d_wgs_counts = file("${base}/variant/D.wgs_core.acount", checkIfExists: true)
    def exclude_rows = file("${params.home_dir}/20stats.genome/46run_v1_1_exon_vep_qc/N_codon_rows.tsv", checkIfExists: true)

    build_wap_grm(
        file("${beds}/A.1000kb.common.bed", checkIfExists: true), a_bim,
        file("${beds}/A.1000kb.common.fam", checkIfExists: true),
        file("${beds}/B.1000kb.common.bed", checkIfExists: true), b_bim,
        file("${beds}/B.1000kb.common.fam", checkIfExists: true),
        file("${beds}/D.1000kb.common.bed", checkIfExists: true), d_bim,
        file("${beds}/D.1000kb.common.fam", checkIfExists: true),
        keep,
    )

    check_wap_grm(
        build_wap_grm.out.grm_bin,
        build_wap_grm.out.grm_n_bin,
        build_wap_grm.out.grm_id,
        build_wap_grm.out.markers_bim,
        build_wap_grm.out.markers_afreq,
        build_wap_grm.out.markers_vmiss,
        build_wap_grm.out.build_tsv,
        a_bim, b_bim, d_bim,
        file("${base}/variant/A.protein_altering_rare_both.extract", checkIfExists: true),
        file("${base}/variant/A.plof_rare_wap.extract", checkIfExists: true),
        file("${base}/variant/B.protein_altering_rare_both.extract", checkIfExists: true),
        file("${base}/variant/B.plof_rare_wap.extract", checkIfExists: true),
        file("${base}/variant/D.protein_altering_rare_both.extract", checkIfExists: true),
        file("${base}/variant/D.plof_rare_wap.extract", checkIfExists: true),
        a_analysis_bim, b_analysis_bim, d_analysis_bim,
        a_variant_sets, b_variant_sets, d_variant_sets,
        a_wap_counts, b_wap_counts, d_wap_counts,
        a_wgs_counts, b_wgs_counts, d_wgs_counts,
        exclude_rows,
        keep,
        params.grm_expected_samples ?: 1993,
        params.grm_expected_candidates ?: 75234,
        params.grm_maf_min ?: 0.05,
        params.grm_miss_max ?: 0.2,
        params.grm_eig_tolerance ?: 1e-5,
    )
}
