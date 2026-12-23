#!/usr/bin/env nextflow
/*
 * Sample-size saturation of a variant site library, published to stats/<mod>.
 *
 * Answers "how many variant sites can N samples carry?" for a library set and,
 * optionally, how many new sites a discovery set yields. Two published PLINK2
 * site sets drive it:
 *
 *   - `--library_prefixes`: an already restricted + thinned library, so the
 *     only question is how many of its sites stay polymorphic in N samples;
 *   - `--discovery_pgen_glob`: a thinned per-chromosome set whose counts are
 *     multiplied by `--discovery_scale` (1 / thin rate) to estimate the
 *     unthinned variable-site total.
 *
 * Per-site genotype counts come from `plink2 --geno-counts`; the rarefaction is
 * `genetics.genomics.variant.site_saturation`. Publishes
 * `stats/<mod>/{plots,info,logs}` -- inputs are only read.
 *
 * Launch from a vmap4 run folder and log the command in
 * doc/progress/YYYY-MM-DD.md (#### NF replay). WAP example:
 *   nextflow run .../subworkflows/tmp/wap_site_saturation.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod test_wap_f3_refchr \
 *     --total_samples 2012 --sample_size_max 2000 \
 *     --library_label test_wap_f3_refchr --discovery_label test_wap \
 *     --library_prefixes /data1/.../test_wap_f3_refchr/A_test.plink2,... \
 *     --discovery_pgen_glob '/data1/.../test_wap/chr*.wap.pgen'
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = null
params.library_prefixes = null
params.discovery_pgen_glob = null
params.total_samples = null
params.sample_size_step = 50
params.sample_size_max = null
params.discovery_thin_rate = 0.005
params.library_label = null
params.discovery_label = null
params.library_title = null
params.discovery_title = null
params.x_label = 'Samples'
// Optional vertical marker with per-series percentages at this sample size.
params.annotate_sample_size = null

process site_genotype_counts {
    tag "site genotype counts (${set_name}): ${tag}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 8
    memory '16.GB'
    errorStrategy 'terminate'

    input:
    tuple val(set_name), val(tag), val(prefix), path(pgen), path(psam), path(pvar)

    output:
    tuple val(set_name), val(tag), path("${tag}.gcount"), emit: gcount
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

process plot_site_saturation {
    tag "site saturation ${params.mod}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '32.GB'
    errorStrategy 'terminate'

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/info", mode: 'copy', pattern: "*.tsv"
    publishDir "${publish_base}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(library_label), val(discovery_label), val(sample_sizes_csv), val(total_samples), val(discovery_scale)
    path library_gcounts, stageAs: 'library/*'
    path discovery_gcounts, stageAs: 'discovery/*'

    output:
    path "*.tsv", emit: info
    path "*.png", emit: plots
    path "site_saturation.log", emit: logs

    script:
    """
    #!/usr/bin/env python
    import glob
    import sys

    sys.stdout = open("site_saturation.log", "w", buffering=1)
    sys.stderr = sys.stdout

    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.site_saturation import run_site_saturation

    library_paths = sorted(glob.glob("library/*.gcount"))
    discovery_paths = sorted(glob.glob("discovery/*.gcount"))
    print(f"library gcount files: {len(library_paths)}")
    print(f"discovery gcount files: {len(discovery_paths)}")

    run_site_saturation(
        library_paths,
        discovery_paths,
        ".",
        sample_sizes=[
            int(value)
            for value in "${sample_sizes_csv}".split(",")
            if value.strip()
        ],
        total_samples=${total_samples},
        library_label="${library_label}",
        discovery_label="${discovery_label}",
        discovery_scale=${discovery_scale},
        library_title="${params.library_title}",
        discovery_title="${params.discovery_title}",
        x_label="${params.x_label}",
        annotate_sample_size=${params.annotate_sample_size ?: 0},
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'wap_site_saturation: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'wap_site_saturation: --user_dir and --src_dir are required'
    }
    if (!params.library_prefixes || !params.discovery_pgen_glob) {
        error 'wap_site_saturation: --library_prefixes and --discovery_pgen_glob are required'
    }
    if (!params.total_samples) {
        error 'wap_site_saturation: --total_samples is required'
    }
    def library_label = params.library_label ?: "${params.mod}"
    def discovery_label = params.discovery_label ?: "${params.mod}.discovery"
    def discovery_scale = 1.0d / (params.discovery_thin_rate as double)
    def total_samples = params.total_samples as int
    def sample_size_max = (params.sample_size_max ?: total_samples) as int
    def sample_size_step = params.sample_size_step as int
    def sample_sizes = (sample_size_step..sample_size_max)
        .step(sample_size_step)
        .collect()
    if (!sample_sizes.contains(total_samples)) {
        sample_sizes << total_samples
    }
    def sample_sizes_csv = sample_sizes.join(',')

    def library = Channel
        .fromList(params.library_prefixes.split(',').collect { it.trim() }.findAll { it })
        .map { prefix ->
            tuple(
                'library',
                prefix.tokenize('/')[-1],
                prefix,
                file("${prefix}.pgen", checkIfExists: true),
                file("${prefix}.psam", checkIfExists: true),
                file("${prefix}.pvar", checkIfExists: true),
            )
        }

    def discovery = Channel
        .fromPath(params.discovery_pgen_glob)
        .map { pgen ->
            def prefix = pgen.toString() - ~/\.pgen$/
            tuple(
                'discovery',
                pgen.baseName,
                prefix,
                pgen,
                file("${prefix}.psam", checkIfExists: true),
                file("${prefix}.pvar", checkIfExists: true),
            )
        }

    def counts = site_genotype_counts(library.mix(discovery)).gcount.branch { set_name, _tag, _gcount ->
        library: set_name == 'library'
        discovery: set_name == 'discovery'
    }

    plot_site_saturation(
        Channel.value([library_label, discovery_label, sample_sizes_csv, total_samples, discovery_scale]),
        counts.library.map { _set, _tag, gcount -> gcount }.collect(),
        counts.discovery.map { _set, _tag, gcount -> gcount }.collect(),
    )
}
