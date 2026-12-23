#!/usr/bin/env nextflow
/*
 * Ref-chr test library from `main_raw` with no panel (f3) filter.
 *
 * Same plink2 stage as `wap_f3_refchr_extract.nf` -- `--keep <group>`, `--mac 1`,
 * `--thin` -- but it skips the all-sample panel keep-list (MAC >= 5, PopDep
 * keep80, excess-het P > 1e-6) that the f3 sets apply first. Sites are merged by
 * subgenome and recoded onto linear chromosomes.
 *
 * The thin rate is the only knob that decides the final size, because the base
 * set here is every `main_raw` variant. Calibrated rates for a ~5 M library:
 *   WAP (2,012 samples):    0.0022546   # 11,088,494 MAC>=1 sites at thin 0.005
 *   hexaploid (7,138):      0.0017750   # 2.817e9 MAC>=1 sites (6-chr probe)
 *
 * Writes `process/<publish_mod>/{<sg>_test.plink2.*,<sg>_test.plink.*}` and the
 * recode logs. `--mod` must equal `--publish_mod`, because the recode process
 * publishes on `--mod`. Launch from a vmap4 run folder and log the command in
 * doc/progress/YYYY-MM-DD.md (#### NF replay):
 *   nextflow run .../subworkflows/tmp/nof3_refchr_extract.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod test_wap_refchr \
 *     --king_group_keep /data1/.../test_wap/test_wap.keep \
 *     --publish_mod test_wap_refchr --thin_rate 0.0022546
 */

nextflow.enable.dsl=2

include {
    recode_subgenome_pfile_ref_chromosomes
} from '../../modules/local/genotype/processor/processor_plink2.nf'

params.job = 'test_plink'
// `conf/base.config` also declares `main_raw_dir = null`; that value wins over a
// script default, so pass this explicitly or the guard below fails fast.
params.main_raw_dir = null
params.king_group_keep = null
params.publish_mod = null
params.thin_rate = null
params.min_mac = 1

def subgenomeOf(n) {
    def a = [1, 2, 7, 8, 13, 14, 19, 20, 25, 26, 31, 32, 37, 38]
    def b = [3, 4, 9, 10, 15, 16, 21, 22, 27, 28, 33, 34, 39, 40]
    def d = [5, 6, 11, 12, 17, 18, 23, 24, 29, 30, 35, 36, 41, 42]
    if (a.contains(n)) return 'A'
    if (b.contains(n)) return 'B'
    if (d.contains(n)) return 'D'
    return 'Others'
}

process thin_keep_mac1_chr {
    tag "nof3 thin: ${id}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '64.GB'
    maxForks 8
    errorStrategy 'terminate'

    input:
    path keep_file
    tuple val(sg), val(id), val(chr), path(pgen), path(psam), path(pvar)

    output:
    tuple val(sg), val(id), val(chr), val("${id}.nof3"), path("${id}.nof3.pgen"), path("${id}.nof3.psam"), path("${id}.nof3.pvar"), optional: true, emit: pfile
    path "${id}.nof3.log", emit: logs

    script:
    """
    set -euo pipefail
    set +e
    plink2 --pfile ${pgen.baseName} \\
        --keep ${keep_file} \\
        --mac ${params.min_mac} \\
        --thin ${params.thin_rate} \\
        --seed ${params.ld_decay_random_seed} \\
        --allow-extra-chr \\
        --make-pgen \\
        --threads ${task.cpus} \\
        --out ${id}.nof3 \\
        > ${id}.nof3.log 2>&1
    status=\$?
    set -e
    if [ "\$status" -ne 0 ]; then
        if grep -q "No variants remaining" ${id}.nof3.log; then
            rm -f ${id}.nof3.pgen ${id}.nof3.psam ${id}.nof3.pvar
            echo "no variants remaining for ${id}"
            exit 0
        fi
        exit "\$status"
    fi
    """
}

process merge_by_subgenome {
    tag "merge nof3: ${subgenome}"
    publishDir "${params.output_dir}/${params.job}/process/${params.publish_mod}/logs", mode: 'copy', pattern: "*.log"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '64.GB'
    maxForks 2
    errorStrategy 'terminate'

    input:
    tuple val(subgenome), val(ids), val(chrs), val(prefixes), path(pgens), path(psams), path(pvars)

    output:
    // Shape must match `recode_subgenome_pfile_ref_chromosomes`:
    // (id, chr, prefix, pgen, psam, pvar) -- six elements, three of them values.
    tuple val(subgenome), val('refchr'), val("${subgenome}_test.plink2"), path("${subgenome}_test.plink2.pgen"), path("${subgenome}_test.plink2.psam"), path("${subgenome}_test.plink2.pvar"), emit: pfile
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
    exec > merge.${subgenome}.log 2>&1
    ${merge_block}
    """
}

workflow {
    if (!params.output_dir || !params.user_dir || !params.src_dir) {
        error 'nof3_refchr_extract: --output_dir, --user_dir and --src_dir are required.'
    }
    if (!params.king_group_keep || !params.publish_mod || !params.thin_rate) {
        error 'nof3_refchr_extract: --king_group_keep, --publish_mod and --thin_rate are required.'
    }
    if (!params.main_raw_dir) {
        error 'nof3_refchr_extract: --main_raw_dir is required (base.config defaults it to null).'
    }
    if (params.mod != params.publish_mod) {
        error 'nof3_refchr_extract: --mod must equal --publish_mod (the recode process publishes on --mod).'
    }
    def keep = file(params.king_group_keep, checkIfExists: true)

    def ch_src = Channel
        .from(0..44)
        .map { n ->
            def id = String.format('chr%03d', n)
            def prefix = "${params.main_raw_dir}/${id}.plink2"
            tuple(
                subgenomeOf(n),
                id,
                n.toString(),
                file("${prefix}.pgen", checkIfExists: true),
                file("${prefix}.psam", checkIfExists: true),
                file("${prefix}.pvar", checkIfExists: true),
            )
        }

    def thinned = thin_keep_mac1_chr(keep, ch_src)

    def merged = merge_by_subgenome(
        thinned.pfile
            .groupTuple(by: 0)
    )

    recode_subgenome_pfile_ref_chromosomes(merged.pfile)
}
