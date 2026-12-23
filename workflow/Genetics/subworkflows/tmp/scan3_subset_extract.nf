#!/usr/bin/env nextflow
/*
 * Cohort subset of the FastCall3 scan3 VCFs.
 *
 * scan3 writes one column per merged germplasm and the merged names carry no
 * cohort prefix (ABD_0451_1063_1180_P0361 is a VMap3 accession merged with its
 * WAP duplicate), so the subset is selected through the source taxa of each
 * sub-genome taxaMergeMap (see genetics.genomics.sample.scan3_subset).
 *
 * Two steps:
 *   buildScan3SubsetKeep  writes keep.{A,B,D,ALL}.tsv, the headerless
 *                         "<sample>\t<reported_name>" lists read by
 *                         "bcftools view -S".
 *   extractScan3Subset    one task per chromosome: patches the missing ##contig
 *                         line, drops the cohort-wide INFO aggregates that no
 *                         longer describe the subset, recomputes them on the
 *                         subset, and writes a bgzip VCF.
 *
 * INFO policy of the delivered VCF:
 *   dropped   DP, NZ, AD, GN, HT, MAF   cohort-wide values of the 6196-column
 *                                       scan3 VCF, wrong after subsetting
 *   recomputed AC, AN, AF, NS, MAF, AC_Het, AC_Hom, DP
 *                                       (+fill-tags on the subset; DP is the
 *                                       cross-sample sum of FORMAT/AD)
 *   kept      IS                        allele-level, independent of samples
 *   INFO/AD   not reproducible: it is a Number=R cross-sample sum per allele,
 *             which the fill-tags expression language cannot emit as a
 *             variable-length vector (13-18% of sites are multi-allelic).
 *             Per-sample FORMAT/AD is preserved.
 *   Sites with no ALT allele left in the subset are dropped (--min-ac).
 *
 * Publishes under {output_dir}:
 *   info/keep.<sub>.tsv, info/keep.summary.info.tsv, info/keep.rename.info.tsv
 *   vcf/chrNNN.vcf.gz
 *   logs/chrNNN.vcf.gz.extract.log, logs/build_keep.log
 *
 * --subset_rule sample_group (default) keeps --keep_groups from --sample_group.
 * --subset_rule vmap3_hzau_watkins keeps the release list instead:
 *   VMap3 columns with an ABD_ / AB_ / D_ member, D_ members only when
 *   dd_lineage is L2, L2E, or L2W, plus every HZAU and Watkins column.
 *   A merged column that also carries another prefix stays. Needs
 *   --curation_dir and --taxonomy; --sample_group is not used.
 * --subset_rule sample_list keeps the merged taxa in --sample_list. The VCF
 *   columns are the reported names in --name_map_dir/keep.<sub>.tsv, so this
 *   pass subsets an already-extracted VCF and does not rename again.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/scan3_subset_extract.nf \
 *     -c .../nextflow.config \
 *     --home_dir /data/home/tusr1/01projects/vmap4 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --input_vcf_dir <home_dir>/04runScreens/final/VCF \
 *     --output_dir <home_dir>/04runScreens/final/VCF_vmap3_hzau_watkins \
 *     --merge_map_dir <home_dir>/00data/05taxaBamMap \
 *     --subset_rule vmap3_hzau_watkins \
 *     --curation_dir <src>/resource/sample_combine \
 *     --taxonomy <DBone>/curation_dict/curation_d_token_taxonomy.tsv
 */

nextflow.enable.dsl=2

include { getSubGenome } from '../../modules/local/infra/infra_job_config.nf'

params.home_dir = null
params.user_dir = null
params.src_dir = null
params.input_vcf_dir = null
params.output_dir = null
params.merge_map_dir = null
params.sample_group = null
params.subset_rule = 'sample_group'
params.curation_dir = null
params.taxonomy = null
params.sample_list = null
params.name_map_dir = null
params.keep_groups = 'ABD,AB,D,HZNU,Watkins'
params.rename_groups = 'WAP'
params.chromosomes = null
params.sub_genomes = 'A,B,D,ALL'
params.extract_cpus = 2
// Sites without a non-reference allele in the subset carry no information for
// the delivered panel; 0 keeps every site of the scan3 VCF.
params.min_ac = 1

process buildScan3SubsetKeep {
    tag "scan3 subset keep lists"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '4.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/info", mode: 'copy', overwrite: true, pattern: "*.tsv"
    publishDir "${params.output_dir}/logs", mode: 'copy', overwrite: true, pattern: "build_keep.log"

    input:
    path(cohort_file)
    val subset_rule
    val keep_groups
    val rename_groups
    val sub_genomes

    output:
    path("keep.*.tsv"), emit: keep
    path("*.info.tsv"), emit: info
    path("build_keep.log"), emit: log

    script:
    """
    #!/usr/bin/env python
    import logging
    import sys

    sys.stdout = open("build_keep.log", "w", buffering=1)
    sys.stderr = sys.stdout
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.sample.scan3_subset import (
        build_keep_tables,
        build_listed_keep_tables,
        build_release_keep_tables,
        load_sample_groups,
        write_keep_tables,
    )

    if "${subset_rule}" == "vmap3_hzau_watkins":
        tables = build_release_keep_tables(
            "${params.merge_map_dir}",
            "${params.curation_dir}",
            "${cohort_file}",
            sub_genomes=tuple("${sub_genomes}".split(",")),
        )
    elif "${subset_rule}" == "sample_list":
        tables = build_listed_keep_tables(
            "${params.name_map_dir}",
            "${cohort_file}",
            sub_genomes=tuple("${sub_genomes}".split(",")),
        )
    else:
        groups = load_sample_groups("${cohort_file}")
        tables = build_keep_tables(
            "${params.merge_map_dir}",
            groups,
            sub_genomes=tuple("${sub_genomes}".split(",")),
            keep_groups=tuple("${keep_groups}".split(",")),
            rename_groups=tuple("${rename_groups}".split(",")),
        )
    write_keep_tables(tables, ".")
    """
}

process extractScan3Subset {
    tag "scan3 subset chr${chromosome}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus { params.extract_cpus ?: 2 }
    memory '8.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/vcf", mode: 'move', overwrite: true, pattern: "*.vcf.gz"
    publishDir "${params.output_dir}/logs", mode: 'copy', overwrite: true, pattern: "*.log"

    input:
    // Stage the input under a name of its own: the delivered file keeps the
    // chromosome name, and writing over a staged symlink would truncate the
    // published scan3 VCF it points to.
    tuple val(chromosome), path(vcf, stageAs: 'input.vcf.gz'), path(keep)

    output:
    path("chr*.vcf.gz"), emit: subset
    path("chr*.vcf.gz.extract.log"), emit: log

    script:
    def vcf_name = "chr${chromosome.toString().padLeft(3, '0')}.vcf.gz"
    def log_name = "${vcf_name}.extract.log"
    // Cohort-wide aggregates of the full scan3 panel; every one is either
    // recomputed below or, for INFO/AD, dropped (see the barrel comment above).
    def drop_tags = 'INFO/DP,INFO/NZ,INFO/AD,INFO/GN,INFO/HT,INFO/MAF'
    def drop_ids = drop_tags.split(',').collect { it.replace('INFO/', '') }.join('|')
    def recompute = 'AC,AN,AF,NS,MAF,AC_Het,AC_Hom,DP:1=int(sum(AD))'
    """
    set -euo pipefail

    echo "Input VCF : ${vcf}" > ${log_name}
    echo "Keep list : ${keep}" >> ${log_name}
    echo "Output    : ${vcf_name}" >> ${log_name}
    echo "Drop INFO : ${drop_tags}" >> ${log_name}
    echo "Recompute : ${recompute}" >> ${log_name}
    echo "Min AC    : ${params.min_ac}" >> ${log_name}

    # scan3 writes a minimal header without ##contig lines, and bcftools refuses
    # sample subsetting until the contig is declared. Reading a fixed-size chunk
    # is enough for the header of either sub-genome map.
    # The dropped INFO declarations must not be re-added here: INFO/AD would make
    # the DP expression ambiguous ("both INFO/AD and FORMAT/AD are defined").
    zcat "${vcf}" 2>/dev/null | head -c 5000000 > raw.hdr || true
    awk '{print} /^#CHROM/{exit}' raw.hdr > header.orig
    {
        grep -v '^#CHROM' header.orig | grep -vE '^##INFO=<ID=(${drop_ids}),'
        echo '##contig=<ID=${chromosome}>'
    } > header.patch

    # bcftools view -S takes one sample name per line; the second keep column is
    # the reported name and is written into the header below.
    cut -f1 "${keep}" > keep.names.txt

    # The header cannot be taken from the input: --fill-tags adds the INFO
    # declarations of the recomputed tags and -x removes the dropped ones. It is
    # produced by running the same chain header-only, which stops after the
    # header (the upstream stages get SIGPIPE, harmless because pipefail is off
    # for this block only).
    set +o pipefail
    {
        bcftools annotate -h header.patch -x ${drop_tags} "${vcf}" -Ou 2>/dev/null \
          | bcftools view -S keep.names.txt -I -Ou 2>/dev/null \
          | bcftools +fill-tags -Ou -- -t "${recompute}" 2>/dev/null \
          | bcftools view -h 2>/dev/null
    } > header.chain || true
    set -o pipefail
    if ! grep -q '^#CHROM' header.chain; then
        echo "ERROR: could not build the output header" | tee -a ${log_name}
        exit 1
    fi

    # The subset sample order follows the keep list, so the reported names are
    # written in that order. Renaming in the header avoids a second pass over
    # the whole VCF (bcftools reheader cannot read a stream and view -S does not
    # rename).
    # Drop the provenance lines of the header-only pass: they would record
    # "view -h", not the command that produced the records.
    grep -v '^#CHROM' header.chain | grep -v '^##bcftools_' > header.final
    {
        printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT'
        cut -f2 "${keep}" | awk '{printf "\t%s", \$0}'
        printf '\n'
    } >> header.final
    bgzip -c header.final > header.bgz
    head -c \$(( \$(stat -c%s header.bgz) - 28 )) header.bgz > header.noblock.gz

    # Header block first, then the bgzipped records: the file is written in one
    # stream so no intermediate record copy stays in the work directory.
    # Filtering runs after +fill-tags because view filters before subsetting,
    # i.e. -c would otherwise test the cohort-wide AC of the input.
    {
        cat header.noblock.gz
        bcftools annotate -h header.patch -x ${drop_tags} "${vcf}" -Ou 2>> ${log_name} \
          | bcftools view -S keep.names.txt -I -Ou --threads ${task.cpus} 2>> ${log_name} \
          | bcftools +fill-tags -Ou -- -t "${recompute}" 2>> ${log_name} \
          | bcftools view -c ${params.min_ac ?: 0} -H 2>> ${log_name} \
          | bgzip -@ ${task.cpus} -c
    } > "${vcf_name}.tmp"
    mv "${vcf_name}.tmp" "${vcf_name}"

    n_samples=\$(bcftools query -l "${vcf_name}" 2>/dev/null | grep -c .)
    n_expected=\$(wc -l < "${keep}")
    echo "Samples written: \${n_samples} (keep list: \${n_expected})" | tee -a ${log_name}
    if [ "\${n_samples}" -ne "\${n_expected}" ]; then
        echo "ERROR: sample count differs from the keep list" | tee -a ${log_name}
        exit 1
    fi

    # BGZF EOF marker: a truncated scan3 VCF must not be published as a subset.
    eof_marker=\$(tail -c 28 "${vcf_name}" | od -An -tx1 | tr -d ' \\n')
    if [ "\${eof_marker}" != "1f8b08040000000000ff0600424302001b0003000000000000000000" ]; then
        echo "ERROR: missing BGZF EOF marker in ${vcf_name}" | tee -a ${log_name}
        exit 1
    fi
    echo "BGZF EOF check passed." >> ${log_name}

    # Every INFO tag used by the records must be declared: the header is built
    # separately from the record stream, so a missing declaration would otherwise
    # only surface when another tool reads the file.
    first_info=\$(bcftools view -H "${vcf_name}" 2>/dev/null | head -1 | cut -f8 || true)
    for tag in \$(printf '%s' "\${first_info}" | tr ';' '\\n' | cut -d= -f1); do
        if ! grep -q "^##INFO=<ID=\${tag}," header.final; then
            echo "ERROR: INFO/\${tag} is used but not declared in the header" | tee -a ${log_name}
            exit 1
        fi
    done
    echo "INFO declarations checked: \${first_info}" >> ${log_name}

    # No record count here on purpose: counting would re-read the whole output,
    # which is hours of I/O on the large chromosomes. The BGZF EOF marker plus a
    # zero exit status of the record pass is the completeness check.
    ls -l "${vcf_name}" >> ${log_name}
    """
}

workflow {
    if (!params.home_dir || !params.user_dir || !params.src_dir) {
        error 'scan3_subset_extract: --home_dir, --user_dir, and --src_dir are required'
    }
    if (!params.input_vcf_dir || !params.output_dir) {
        error 'scan3_subset_extract: --input_vcf_dir and --output_dir are required'
    }
    if (params.subset_rule != 'sample_list' && !params.merge_map_dir) {
        error 'scan3_subset_extract: --merge_map_dir is required'
    }
    if (params.subset_rule == 'vmap3_hzau_watkins') {
        if (!params.curation_dir || !params.taxonomy) {
            error 'scan3_subset_extract: --curation_dir and --taxonomy are required for vmap3_hzau_watkins'
        }
    } else if (params.subset_rule == 'sample_list') {
        if (!params.sample_list || !params.name_map_dir) {
            error 'scan3_subset_extract: --sample_list and --name_map_dir are required for sample_list'
        }
    } else if (!params.sample_group) {
        error 'scan3_subset_extract: --sample_group is required unless --subset_rule vmap3_hzau_watkins or sample_list'
    }

    def chromosomes = params.chromosomes
        ? params.chromosomes.toString().tokenize(',')
        : (0..44).collect { it.toString() }

    def cohort_file = params.subset_rule == 'vmap3_hzau_watkins'
        ? file(params.taxonomy, checkIfExists: true)
        : params.subset_rule == 'sample_list'
            ? file(params.sample_list, checkIfExists: true)
            : file(params.sample_group, checkIfExists: true)

    buildScan3SubsetKeep(
        cohort_file,
        params.subset_rule,
        params.keep_groups,
        params.rename_groups,
        params.sub_genomes,
    )

    keep_files = buildScan3SubsetKeep.out.keep.flatten()
        .map { keep_file -> tuple(keep_file.baseName.replaceFirst(/^keep\./, ''), keep_file) }

    Channel.fromList(chromosomes)
        .map { chr -> tuple(chr, getSubGenome(chr)) }
        .map { chr, sub ->
            tuple(chr, sub, file("${params.input_vcf_dir}/chr${chr.toString().padLeft(3, '0')}.vcf.gz", checkIfExists: true))
        }
        .combine(keep_files)
        .filter { _chr, sub, _vcf, keep_sub, _keep -> sub == keep_sub }
        .map { chr, _sub, vcf, _keep_sub, keep -> tuple(chr, vcf, keep) }
        .set { extract_ch }

    extractScan3Subset(extract_ch)
}
