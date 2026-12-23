#!/usr/bin/env nextflow
/*
 * f3 refchr: panel-filtered, recoded per-subgenome pfiles from main_raw.
 *
 * Same all-sample panel (MAC >= 5, PopDep keep80, excess-het P > 1e-6) for every
 * launch; only `--wap_keep` and `--refchr_mod` change. Two published sets:
 *   test_wap_f3_refchr  --wap_keep test_wap/test_wap.keep   (2,012 WAP samples)
 *   test_hex_f3_refchr  --wap_keep test_hex/test_hex.keep   (7,138 hexaploid
 *                       samples: WAP, Watkins, IPK/Nature, HZNU, ABD)
 *
 * Each chromosome is one plink2 read of main_raw. Panel F is recomputed first
 * from chr002/chr004/chr006/chr000 and published under process/v1_filtered/sample.
 * The panel keep-list stays in the task work dir. plink2 then applies --keep,
 * --mac 1, and --thin. The 0.003564 rate targeted about 5 million sites on the
 * previous panel (1,402,700,672 pass sites) and should be refit after the new
 * VCF filter finishes. Sites are merged by subgenome and recoded onto linear
 * chromosomes.
 *
 * Does not publish into test_wap_f3_common_refchr, test_wap_refchr, or test_wap.
 */

nextflow.enable.dsl=2

include { estimate_f_panel; panelFChromosomes } from './wap_f3_f_panel.nf'

params.job = 'test_plink'
params.main_raw_dir = '/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/main_raw'
params.popdep_keep80_dir = '/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_popdep/keep80'
params.wap_keep = '/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/test_wap/test_wap.keep'
params.refchr_mod = 'test_wap_f3_refchr'
params.panel_mod = 'v1_filtered'
// 5e6 / panel n_pass (1,402,700,672). WAP --mac 1 can drop a few of these.
params.refchr_thin_rate = 0.003564
params.refchr_target_n = 5000000
// Optional extra MAF filter applied with the panel extract, e.g. the
// `test_common_only` rule. null keeps every panel-pass site.
params.extra_maf = null

def subgenomeOf(n) {
    def a = [1, 2, 7, 8, 13, 14, 19, 20, 25, 26, 31, 32, 37, 38]
    def b = [3, 4, 9, 10, 15, 16, 21, 22, 27, 28, 33, 34, 39, 40]
    def d = [5, 6, 11, 12, 17, 18, 23, 24, 29, 30, 35, 36, 41, 42]
    if (a.contains(n)) return 'A'
    if (b.contains(n)) return 'B'
    if (d.contains(n)) return 'D'
    return 'Others'
}

process extract_f3_refchr_chr {
    tag "f3 refchr: ${id}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '64.GB'
    maxForks 8
    errorStrategy 'terminate'

    input:
    path keep_file
    tuple val(sg), val(id), val(chr), path(pvar), path(popdep_bed), path(pgen), path(psam), path(f_panel)

    output:
    tuple val(id), val(chr), val("${id}.refchr"), path("${id}.refchr.pgen"), path("${id}.refchr.psam"), path("${id}.refchr.pvar"), optional: true, emit: pfile
    path "${id}.counts.tsv", emit: counts

    script:
    """
    set -euo pipefail
    exec > ${id}.f3_refchr.log 2>&1

    python - <<'PY'
import sys
sys.path.insert(0, "${params.src_dir}/python")
from genetics.genomics.variant.panel_site_filter import filter_pvar_panel
f_panel = float(open("${f_panel}", encoding="utf-8").read().strip())
filter_pvar_panel(
    "${pvar}",
    "${popdep_bed}",
    f_panel=f_panel,
    output_ids="${id}.pass.ids",
    output_counts="${id}.counts.tsv",
    min_mac=5,
    alpha=1e-6,
)
PY

    if [ ! -s ${id}.pass.ids ]; then
        echo "no panel sites for ${id}"
        exit 0
    fi
    maf_arg=""
    if [ -n "${params.extra_maf}" ] && [ "${params.extra_maf}" != "null" ]; then
        maf_arg="--maf ${params.extra_maf}"
    fi
    set +e
    plink2 --pfile ${pgen.baseName} \\
        --keep ${keep_file} \\
        --extract ${id}.pass.ids \\
        --mac 1 \\
        \${maf_arg} \\
        --thin ${params.refchr_thin_rate} \\
        --seed ${params.ld_decay_random_seed} \\
        --allow-extra-chr \\
        --make-pgen \\
        --threads ${task.cpus} \\
        --out ${id}.refchr
    status=\$?
    set -e
    if [ "\$status" -ne 0 ]; then
        if grep -q "No variants remaining" ${id}.refchr.log; then
            rm -f ${id}.refchr.pgen ${id}.refchr.psam ${id}.refchr.pvar
            echo "no variants remaining for ${id}"
            exit 0
        fi
        exit "\$status"
    fi
    """
}

process merge_into_mod {
    tag "merge ${publish_mod}: ${subgenome}"
    publishDir "${params.output_dir}/${params.job}/process/${publish_mod}/logs", mode: 'copy', pattern: "*.log"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '64.GB'
    maxForks 2
    errorStrategy 'terminate'

    input:
    tuple val(publish_mod), val(subgenome), val(ids), val(chrs), val(prefixes), path(pgens), path(psams), path(pvars)

    output:
    tuple val(subgenome), val("${subgenome}_test.plink2"), path("${subgenome}_test.plink2.pgen"), path("${subgenome}_test.plink2.psam"), path("${subgenome}_test.plink2.pvar"), emit: pfile
    path "*.log", emit: logs

    script:
    def has_multiple = prefixes.size() > 1
    def merge_block = has_multiple
        ? """echo "${prefixes[1..-1].join('\n')}" > ${subgenome}.merge_list.txt
    plink2 --pfile ${prefixes[0]} \\
        --pmerge-list ${subgenome}.merge_list.txt \\
        --make-pgen \\
        --threads ${task.cpus} \\
        --out ${subgenome}_test.plink2"""
        : """plink2 --pfile ${prefixes[0]} \\
        --make-pgen \\
        --threads ${task.cpus} \\
        --out ${subgenome}_test.plink2"""
    """
    set -euo pipefail
    exec > merge.${publish_mod}.${subgenome}.log 2>&1
    ${merge_block}
    """
}

process recode_refchr {
    tag "refchr: ${id}"
    publishDir "${params.output_dir}/${params.job}/process/${params.refchr_mod}", mode: 'copy', pattern: "*.{pgen,psam,pvar,bed,bim,fam}"
    publishDir "${params.output_dir}/${params.job}/process/${params.refchr_mod}/logs", mode: 'copy', pattern: "*.log"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '64.GB'
    maxForks 2
    errorStrategy 'terminate'

    input:
    tuple val(id), val(prefix), path(pgen), path(psam), path(pvar)

    output:
    tuple val(id), path("${id}_test.plink2.pgen"), path("${id}_test.plink2.psam"), path("${id}_test.plink2.pvar"), emit: pfile
    path "*.log", emit: logs

    script:
    """
    set -euo pipefail
    exec > recode_refchr.${id}.log 2>&1

    python - <<'PY'
import sys
sys.path.insert(0, "${params.src_dir}/python")
from genetics.genomics.variant.ld_along_chr import write_all_ref_merge_update_maps
write_all_ref_merge_update_maps("${pvar}", "update.chr", "update.map")
PY

    if [ -s update.chr ]; then
        plink2 --pfile ${prefix} \\
            --allow-extra-chr \\
            --update-chr update.chr \\
            --update-map update.map \\
            --sort-vars \\
            --make-pgen \\
            --threads ${task.cpus} \\
            --out recoded
    else
        plink2 --pfile ${prefix} \\
            --allow-extra-chr \\
            --make-pgen \\
            --threads ${task.cpus} \\
            --out recoded
    fi
    mv recoded.pgen ${id}_test.plink2.pgen
    mv recoded.psam ${id}_test.plink2.psam
    mv recoded.pvar ${id}_test.plink2.pvar
    plink2 --pfile ${id}_test.plink2 \\
        --allow-extra-chr \\
        --make-bed \\
        --threads ${task.cpus} \\
        --out ${id}_test.plink
    """
}

workflow {
    if (!params.output_dir || !params.user_dir || !params.src_dir) {
        error 'wap_f3_refchr_extract: --output_dir, --user_dir and --src_dir are required.'
    }
    def keep = file(params.wap_keep, checkIfExists: true)
    def main_raw = params.main_raw_dir ?: '/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/main_raw'
    def popdep80 = params.popdep_keep80_dir ?: '/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_popdep/keep80'

    ch_f = estimate_f_panel(
        Channel.fromList(panelFChromosomes().collect { sg, n ->
            def id = String.format('chr%03d', n)
            def prefix = "${main_raw}/${id}.plink2"
            tuple(
                sg,
                id,
                file("${prefix}.pgen", checkIfExists: true),
                file("${prefix}.psam", checkIfExists: true),
                file("${prefix}.pvar", checkIfExists: true),
            )
        })
    ).f
    ch_src = Channel
        .from(0..44)
        .map { n ->
            def id = String.format('chr%03d', n)
            def prefix = "${main_raw}/${id}.plink2"
            tuple(
                subgenomeOf(n),
                id,
                n.toString(),
                file("${prefix}.pvar", checkIfExists: true),
                file("${popdep80}/${id}.popdep.cv_reliable.keep80.bed.gz", checkIfExists: true),
                file("${prefix}.pgen", checkIfExists: true),
                file("${prefix}.psam", checkIfExists: true),
            )
        }
    extracted = extract_f3_refchr_chr(keep, ch_src.combine(ch_f, by: 0))
    merge_into_mod(
        extracted.pfile
            .map { id, chr, prefix, pgen, psam, pvar ->
                tuple(params.refchr_mod, subgenomeOf(chr.toInteger()), id, chr, prefix, pgen, psam, pvar)
            }
            .groupTuple(by: [0, 1])
    ).pfile
        .map { sg, prefix, pgen, psam, pvar -> tuple(sg, prefix, pgen, psam, pvar) }
        .set { merged }
    recode_refchr(merged)
}
