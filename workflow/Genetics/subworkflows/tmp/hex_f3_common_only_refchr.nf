#!/usr/bin/env nextflow
/*
 * Hexaploid test library: f3 panel filter (from test_hex_f3_refchr) + the
 * MAF-only thinning that `test_common_only` applies, targeting ~2 M sites.
 *
 * Why this set exists: `test_hex_f3_refchr` keeps every panel-pass site
 * (4.75 M), and `test_common_only` keeps low-MAF sites that
 * `test_common_inter` removes. A genotype-duplicate decision on hexaploid
 * samples needs the low-MAF sites (they carry the duplicate signal) but at a
 * tractable size, so this set = hex panel + `--maf` + `--thin`.
 *
 * Source is the already published `test_hex_f3_refchr` pfiles: panel filter
 * (MAC >= 5, PopDep keep80, excess-het P > 1e-6), hexaploid `--keep`,
 * `--mac 1`, thin 0.003564 and the linear-chromosome recode have been applied
 * there, so only the MAF filter and a second thinning remain. Applying MAF
 * after that thin is equivalent to MAF-before-thin on the full panel set,
 * because both are independent site-level filters.
 *
 * Two stages, because the thin rate depends on how many sites survive MAF:
 *   1. `maf_only`      per subgenome, `--maf` -> count kept variants
 *   2. `thin_to_target` per subgenome, one global rate = target_n / total
 *
 * Publishes `process/<publish_mod>/{A,B,D}_test.plink2.*` and
 * `process/<publish_mod>/{A,B,D}_test.plink.*`. Launch from a vmap4 run folder
 * and log the command in doc/progress/YYYY-MM-DD.md (#### NF replay):
 *   nextflow run .../subworkflows/tmp/hex_f3_common_only_refchr.nf \
 *     -c .../nextflow.config \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.src_mod = 'test_hex_f3_refchr'
params.publish_mod = 'test_hex_f3_common_only_refchr'
params.subgenomes = 'A,B,D'
params.maf = 0.05
params.target_n = 2000000
params.seed = 42

process maf_only {
    tag "hex f3 maf: ${sg}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '64.GB'
    maxForks 3
    errorStrategy 'terminate'

    input:
    tuple val(sg), path(pgen), path(psam), path(pvar)

    output:
    tuple val(sg), val(n_variants), path("${sg}.maf.pgen"), path("${sg}.maf.psam"), path("${sg}.maf.pvar"), emit: pfile
    path "${sg}.maf.log", emit: logs

    script:
    """
    set -euo pipefail

    plink2 --pfile ${sg}_test.plink2 \\
        --allow-extra-chr \\
        --maf ${params.maf} \\
        --make-pgen \\
        --threads ${task.cpus} \\
        --out ${sg}.maf > ${sg}.maf.log 2>&1

    n=\$(grep -vc '^#' ${sg}.maf.pvar)
    echo "maf-pass variants in ${sg}: \${n}"
    echo "\${n}" > ${sg}.maf.n.txt
    """
}

process thin_to_target {
    tag "hex f3 thin: ${sg}"
    publishDir "${params.output_dir}/${params.job}/process/${params.publish_mod}", mode: 'copy', pattern: "*.{pgen,psam,pvar,bed,bim,fam}"
    publishDir "${params.output_dir}/${params.job}/process/${params.publish_mod}/logs", mode: 'copy', pattern: "*.log"
    publishDir "${params.output_dir}/${params.job}/process/${params.publish_mod}/logs", mode: 'copy', pattern: "*.info.tsv"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '64.GB'
    maxForks 3
    errorStrategy 'terminate'

    input:
    tuple val(sg), val(n_variants), path(pgen), path(psam), path(pvar), val(rate)

    output:
    tuple val(sg), path("${sg}_test.plink2.pgen"), path("${sg}_test.plink2.psam"), path("${sg}_test.plink2.pvar"), path("${sg}_test.plink.bed"), path("${sg}_test.plink.bim"), path("${sg}_test.plink.fam"), emit: pfiles
    path "*.log", emit: logs
    path "*.info.tsv", emit: info

    script:
    """
    set -euo pipefail

    plink2 --pfile ${sg}.maf \\
        --allow-extra-chr \\
        --thin ${rate} \\
        --seed ${params.seed} \\
        --make-pgen \\
        --threads ${task.cpus} \\
        --out ${sg}_test.plink2 > ${sg}.thin.log 2>&1

    plink2 --pfile ${sg}_test.plink2 \\
        --allow-extra-chr \\
        --make-bed \\
        --threads ${task.cpus} \\
        --out ${sg}_test.plink > ${sg}.plink1.log 2>&1

    kept=\$(grep -vc '^#' ${sg}_test.plink2.pvar)
    printf "subgenome\tmaf_pass\tthin_rate\tkept\n${sg}\t${n_variants}\t${rate}\t\${kept}\n" > ${sg}.thin.info.tsv
    echo "kept \${kept} sites in ${sg}"
    """
}

workflow {
    if (!params.output_dir || !params.user_dir || !params.src_dir || !params.job) {
        error 'hex_f3_common_only_refchr: --output_dir, --job, --user_dir and --src_dir are required'
    }
    def src_dir = "${params.output_dir}/${params.job}/process/${params.src_mod}"
    def sgs = params.subgenomes.split(',').collect { it.trim() }.findAll { it }

    Channel.fromList(sgs)
        .map { sg ->
            tuple(
                sg,
                file("${src_dir}/${sg}_test.plink2.pgen", checkIfExists: true),
                file("${src_dir}/${sg}_test.plink2.psam", checkIfExists: true),
                file("${src_dir}/${sg}_test.plink2.pvar", checkIfExists: true),
            )
        }
        .set { ch_src }

    maf_out = maf_only(ch_src)

    // One global rate so A/B/D stay proportional, exactly like the other sets.
    ch_rate = maf_out.pfile
        .map { sg, n, _pgen, _psam, _pvar -> n.toLong() }
        .collect()
        .map { counts ->
            def total = counts.sum(0L)
            def target = params.target_n.toLong()
            def rate = total > 0 ? Math.min(1.0d, target / (double) total) : 1.0d
            log.info "hex f3 common-only: ${total} maf-pass sites -> target ${target}, thin rate ${rate}"
            return rate
        }

    ch_thin = maf_out.pfile
        .map { sg, n, pgen, psam, pvar -> tuple(sg, n, pgen, psam, pvar) }
        .join(ch_rate)

    thin_to_target(ch_thin)
}
