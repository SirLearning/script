#!/usr/bin/env nextflow
/*
 * Alignment-free taxonomic screen of sequencing libraries with sourmash.
 *
 * Answers "which organism is this library" without aligning to any reference and
 * without reusing the reference the library was originally processed against -
 * which is what makes it usable exactly when the original alignment looks wrong.
 *
 * Steps:
 *   1. sketch   reads -> MinHash signature (k=51, scaled=1000)      [optional]
 *   2. screen   signature vs each reference database -> search + gather CSVs
 *   3. report   manifests -> tables and figures
 *
 * `search` ranks references by k-mer containment; `gather` decomposes the sample
 * into the genomes that explain it, which is what separates "one organism" from
 * "contaminated library". The nominated reference is screened separately, because
 * containment in one fixed genome is the only number that does not depend on
 * which other genomes the database happens to contain.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/kmer_taxonomy_screen.nf \
 *     -c .../nextflow.config \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job benchmark --mod kmer_taxonomy \
 *     --signatures "p0255=/path/p0255.sig.zip,ctrl=/path/ctrl.sig.zip" \
 *     --databases "plants=/path/euk-plants.k51.sig.zip" \
 *     --database_groups "fungi=fungi,other=other eukaryotes" \
 *     --reference_sig /path/wheat.sig.zip \
 *     --reference_name "Triticum aestivum (abd_iwgscV1)"
 *
 * Sketch reads instead of reusing signatures: --fastq "label=R1.fq.gz|R2.fq.gz".
 * --reference_sig is required: the nominated-reference containment is the finding.
 */

nextflow.enable.dsl=2

params.job = 'benchmark'
params.mod = 'kmer_taxonomy'
params.signatures = null
params.fastq = null
params.databases = null
params.database_groups = null
params.reference_sig = null
params.reference_name = 'reference'
params.k = 51
params.scale = 1000
params.top_n = 10
params.threads = 4
params.gather_threshold_bp = 5000

process kmer_sketch {
    tag "sketch ${label}"
    label 'cpus_4'
    errorStrategy 'retry'
    maxRetries 1
    conda "${params.user_dir}/miniconda3/envs/kmer"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sketch", mode: 'copy', pattern: "*.sig.zip"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "sketch_${label}.log"

    input:
    tuple val(label), path(r1), path(r2)

    output:
    tuple val(label), path("${label}.sig.zip"), emit: sig
    path "sketch_${label}.log", emit: log

    script:
    """
    set -euo pipefail
    exec > sketch_${label}.log 2>&1
    echo "sketching ${label}: k=${params.k} scaled=${params.scale}"
    sourmash sketch dna -p k=${params.k},scaled=${params.scale},abund \\
        -o ${label}.sig.zip ${r1} ${r2}
    sourmash sig describe ${label}.sig.zip | head -20
    """
}

process kmer_screen {
    tag "screen ${label} vs ${db_tag}"
    label 'cpus_4'
    errorStrategy 'retry'
    maxRetries 1
    // reference databases are GB-scale, so symlink instead of staging a copy
    stageInMode 'symlink'
    conda "${params.user_dir}/miniconda3/envs/kmer"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info/raw", mode: 'copy', pattern: "*.{search,gather}.csv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "screen_${label}.${db_tag}.log"

    input:
    tuple val(label), path(sig), val(db_tag), path(db)

    output:
    tuple val(label), val(db_tag), path("${label}.${db_tag}.search.csv"), path("${label}.${db_tag}.gather.csv"), emit: hits
    path "screen_${label}.${db_tag}.log", emit: log

    script:
    """
    set -euo pipefail
    exec > screen_${label}.${db_tag}.log 2>&1

    echo "== search (ranked containment) ${label} vs ${db_tag}"
    # --ignore-abundance is mandatory: containment search refuses abundance sketches
    sourmash search ${sig} ${db} --ignore-abundance --containment \\
        -n 25 -k ${params.k} -o ${label}.${db_tag}.search.csv

    echo "== gather (greedy decomposition) ${label} vs ${db_tag}"
    sourmash gather ${sig} ${db} -k ${params.k} \\
        --threshold-bp ${params.gather_threshold_bp} -n 0 \\
        -o ${label}.${db_tag}.gather.csv

    echo "search rows: \$(wc -l < ${label}.${db_tag}.search.csv)"
    echo "gather rows: \$(wc -l < ${label}.${db_tag}.gather.csv)"
    """
}

process kmer_reference_screen {
    tag "reference containment ${label}"
    label 'cpus_4'
    errorStrategy 'retry'
    maxRetries 1
    stageInMode 'symlink'
    conda "${params.user_dir}/miniconda3/envs/kmer"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info/raw", mode: 'copy', pattern: "*.ref.search.csv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "refscreen_${label}.log"

    input:
    tuple val(label), path(sig)
    path reference_sig

    output:
    tuple val(label), path("${label}.ref.search.csv"), emit: hits
    path "refscreen_${label}.log", emit: log

    script:
    """
    set -euo pipefail
    exec > refscreen_${label}.log 2>&1
    # -t 0 keeps hits of any magnitude: a near-zero value is the finding here
    sourmash search ${sig} ${reference_sig} --ignore-abundance --containment \\
        -t 0 -k ${params.k} -o ${label}.ref.search.csv
    cat ${label}.ref.search.csv
    """
}

process kmer_report {
    tag "k-mer taxonomy report"
    label 'cpus_4'
    errorStrategy 'terminate'
    // reporting needs pandas/matplotlib/graph infra, which live in the stats env;
    // only the sourmash steps above use the kmer env
    conda "${params.user_dir}/miniconda3/envs/stats"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', pattern: "kmer_taxonomy.*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "kmer_taxonomy.*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "kmer_taxonomy.report.log"

    input:
    path search_manifest
    path gather_manifest
    path reference_manifest

    output:
    path "kmer_taxonomy.*.png", emit: plots
    path "kmer_taxonomy.*.tsv", emit: tables
    path "kmer_taxonomy.report.log", emit: log

    script:
    """
    #!/usr/bin/env python
    import os
    import sys

    sys.path.insert(0, "${params.src_dir}/python")
    os.environ.setdefault("MPLBACKEND", "Agg")
    sys.stdout = open("kmer_taxonomy.report.log", "w", buffering=1)
    sys.stderr = sys.stdout

    from genetics.genomics.sample.kmer_taxonomy import run_kmer_taxonomy_report

    groups = {}
    for entry in "${params.database_groups ?: ''}".strip().split(","):
        if "=" in entry:
            key, value = entry.split("=", 1)
            groups[key.strip()] = value.strip()

    result = run_kmer_taxonomy_report(
        "${search_manifest}",
        "${gather_manifest}",
        "kmer_taxonomy",
        reference_manifest="${reference_manifest}",
        database_groups=groups or None,
        top_n=${params.top_n},
    )
    print("Result:", result)
    """
}

// "label=/path,label=/path" -> [[label, path], ...]
def parsePairs(spec, what) {
    if (!spec) {
        return []
    }
    def items = []
    spec.toString().split(',').each { entry ->
        def parts = entry.split('=', 2)
        if (parts.length != 2) {
            error "${what}: expected label=path, got '${entry}'"
        }
        items << [parts[0].trim(), parts[1].trim()]
    }
    return items
}

workflow {
    if (!params.output_dir || !params.job) {
        error 'kmer_taxonomy_screen: --output_dir and --job are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'kmer_taxonomy_screen: --user_dir and --src_dir are required'
    }
    if (!params.databases) {
        error 'kmer_taxonomy_screen: --databases "label=/path/db.sig.zip" is required'
    }
    if (!params.reference_sig) {
        error 'kmer_taxonomy_screen: --reference_sig is required (nominated reference containment)'
    }
    if (!params.signatures && !params.fastq) {
        error 'kmer_taxonomy_screen: give --signatures or --fastq'
    }

    def sig_items = parsePairs(params.signatures ?: '', 'signatures')
    def fastq_items = parsePairs(params.fastq ?: '', 'fastq')
    def db_items = parsePairs(params.databases, 'databases')

    def ch_sketched = channel.empty()
    if (fastq_items) {
        def ch_fastq = channel.fromList(fastq_items).map { label, paths ->
            def mates = paths.split('\\|')
            if (mates.length != 2) {
                error "fastq: expected label=R1|R2, got '${paths}'"
            }
            tuple(label, file(mates[0], checkIfExists: true), file(mates[1], checkIfExists: true))
        }
        ch_sketched = kmer_sketch(ch_fastq).sig
    }
    if (fastq_items && sig_items) {
        log.warn 'Both --fastq and --signatures given; screening the union'
    }
    def ch_given = channel.fromList(sig_items).map { label, path ->
        tuple(label, file(path, checkIfExists: true))
    }
    def ch_sigs = ch_sketched.mix(ch_given)

    def ch_dbs = channel.fromList(db_items).map { tag, path ->
        tuple(tag, file(path, checkIfExists: true))
    }
    def ch_pairs = ch_sigs.combine(ch_dbs)

    def ch_hits = kmer_screen(ch_pairs).hits

    // One manifest per verb. Absolute paths let the report read the CSVs that the
    // screen processes wrote into their own work directories, which keeps the
    // dynamic number of (sample x database) results out of the process signature.
    def search_manifest = ch_hits
        .map { label, db, s, g -> "${label}\t${db}\t${s.toAbsolutePath()}\n".toString() }
        .collectFile(name: 'search.manifest.tsv', seed: 'label\tdatabase\tpath\n')
    def gather_manifest = ch_hits
        .map { label, db, s, g -> "${label}\t${db}\t${g.toAbsolutePath()}\n".toString() }
        .collectFile(name: 'gather.manifest.tsv', seed: 'label\tdatabase\tpath\n')

    def reference = file(params.reference_sig, checkIfExists: true)
    def reference_manifest = kmer_reference_screen(ch_sigs, reference).hits
        .map { label, s -> "${label}\t${params.reference_name}\t${s.toAbsolutePath()}\n".toString() }
        .collectFile(name: 'reference.manifest.tsv', seed: 'label\treference\tpath\n')

    kmer_report(search_manifest, gather_manifest, reference_manifest)
}
