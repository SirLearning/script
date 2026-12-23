#!/usr/bin/env nextflow
/*
 * Compare the MAC >= 1 library share of two site sets in one figure.
 * This is the live saturation publish tree. stats/saturation_uncertainty
 * was removed 2026-12-02.
 *
 * Both sets are scored with the same rarefaction (see
 * `genetics.genomics.variant.site_saturation`), so the only difference between
 * the two curves is how each set was built -- for example the panel-filtered
 * `test_wap_f3_refchr` against the panel-filter-free `test_wap_refchr`. Because
 * the y axis is the share of each set's own sites, sets of different size are
 * comparable, which is the point of this figure.
 *
 * Per-site genotype counts come from `plink2 --geno-counts`. Publishes
 * `stats/<mod>/{plots,info,logs}` as `<stem>.{png,tsv}`; inputs are only read.
 *
 * Launch from a vmap4 run folder and log the command in
 * doc/progress/YYYY-MM-DD.md (#### NF replay):
 *   nextflow run .../subworkflows/tmp/site_saturation_compare.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod site_saturation_compare \
 *     --label_a test_wap_f3_refchr --prefixes_a /data1/.../A_test.plink2,... \
 *     --label_b test_wap_refchr    --prefixes_b /data1/.../A_test.plink2,... \
 *     --total_samples 2012 --sample_size_max 2000 \
 *     --stem wap_library_mac1_f3_vs_nof3 --annotate_sample_size 2000
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'site_saturation_compare'
params.label_a = null
params.label_b = null
params.prefixes_a = null
params.prefixes_b = null
params.total_samples = null
params.sample_size_step = 50
params.sample_size_max = null
params.stem = null
params.title = null
params.x_label = 'Samples'
params.annotate_sample_size = null

process library_genotype_counts {
    tag "library genotype counts (${set_tag}): ${tag}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 8
    memory '16.GB'
    errorStrategy 'terminate'

    input:
    tuple val(set_tag), val(tag), val(prefix), path(pgen), path(psam), path(pvar)

    output:
    tuple val(set_tag), val(tag), path("${tag}.gcount"), emit: gcount
    path "${tag}.gcount.log", emit: logs

    script:
    """
    set -euo pipefail
    plink2 --pgen ${pgen} \\
        --pvar ${pvar} \\
        --psam ${psam} \\
        --allow-extra-chr \\
        --geno-counts cols=chrom,pos,ref,alt1,homref,refalt1,homalt1,missing \\
        --threads ${task.cpus} \\
        --out ${tag} \\
        > ${tag}.gcount.log 2>&1
    """
}

process plot_library_comparison {
    tag "library MAC>=1 comparison: ${params.stem}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '16.GB'
    errorStrategy 'terminate'

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/info", mode: 'copy', pattern: "*.tsv"
    publishDir "${publish_base}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(set_labels_csv), val(sample_sizes_csv), val(total_samples), val(annotate_n)
    // The plotting/rarefaction code itself is an input, so editing the module
    // invalidates the cached task (Nextflow only hashes declared inputs).
    path site_saturation_module
    path label_a_counts, stageAs: 'a/*'
    path label_b_counts, stageAs: 'b/*'

    output:
    path "*.tsv", emit: info
    path "*.png", emit: plots
    path "*.log", emit: logs

    script:
    """
    #!/usr/bin/env python
    import glob
    import sys

    sys.stdout = open("${params.stem}.log", "w", buffering=1)
    sys.stderr = sys.stdout

    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.site_saturation import run_library_comparison

    labels = [name for name in "${set_labels_csv}".split(",") if name.strip()]
    a_paths = sorted(glob.glob("a/*.gcount"))
    b_paths = sorted(glob.glob("b/*.gcount"))
    print(f"{labels[0]} gcount files: {len(a_paths)}")
    print(f"{labels[1]} gcount files: {len(b_paths)}")

    run_library_comparison(
        [(labels[0], a_paths), (labels[1], b_paths)],
        ".",
        sample_sizes=[
            int(value)
            for value in "${sample_sizes_csv}".split(",")
            if value.strip()
        ],
        total_samples=${total_samples},
        stem="${params.stem}",
        title="${params.title}",
        x_label="${params.x_label}",
        annotate_sample_size=${annotate_n},
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'site_saturation_compare: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'site_saturation_compare: --user_dir and --src_dir are required'
    }
    if (!params.label_a || !params.label_b || !params.prefixes_a || !params.prefixes_b) {
        error 'site_saturation_compare: --label_a/--prefixes_a/--label_b/--prefixes_b are required'
    }
    if (!params.total_samples || !params.stem) {
        error 'site_saturation_compare: --total_samples and --stem are required'
    }

    def total_samples = params.total_samples as int
    def sample_size_max = (params.sample_size_max ?: total_samples) as int
    def sample_size_step = params.sample_size_step as int
    def sample_sizes = (sample_size_step..sample_size_max).step(sample_size_step).collect()
    if (!sample_sizes.contains(total_samples)) {
        sample_sizes << total_samples
    }
    def sample_sizes_csv = sample_sizes.join(',')
    def annotate_n = params.annotate_sample_size ? (params.annotate_sample_size as int) : 0

    def make_channel = { String set_label, String prefixes ->
        def entries = prefixes.split(',').collect { it.trim() }.findAll { it }
        Channel.fromList(entries).map { prefix ->
            tuple(
                set_label,
                prefix.tokenize('/')[-1],
                prefix,
                file("${prefix}.pgen", checkIfExists: true),
                file("${prefix}.psam", checkIfExists: true),
                file("${prefix}.pvar", checkIfExists: true),
            )
        }
    }
    def ch_a = make_channel(params.label_a, params.prefixes_a)
    def ch_b = make_channel(params.label_b, params.prefixes_b)

    def counts = library_genotype_counts(ch_a.mix(ch_b)).gcount.branch { set_tag, _tag, _gcount ->
        a: set_tag == params.label_a
        b: set_tag == params.label_b
    }

    plot_library_comparison(
        Channel.value([
            "${params.label_a},${params.label_b}",
            sample_sizes_csv,
            total_samples,
            annotate_n,
        ]),
        file("${params.src_dir}/python/genetics/genomics/variant/site_saturation.py", checkIfExists: true),
        counts.a.map { _set, _tag, gcount -> gcount }.collect(),
        counts.b.map { _set, _tag, gcount -> gcount }.collect(),
    )
}
