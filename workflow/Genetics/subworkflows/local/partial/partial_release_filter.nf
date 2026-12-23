nextflow.enable.dsl=2

/*
 * Release filter: full-site, merged-sample pfiles of the release panel.
 *
 * Source: per-chromosome pfiles of the merged-sample scan3 call
 * (process/main_v1/chrNNN.plink2.*); every column is a merged taxon of
 * final.{A,B,D,ALL}.taxaMergeMap.txt.
 *
 *   1. Sample filter (per sub-genome map; Others = chr000/043/044 uses ALL):
 *        drop --release_filter_exclude sources (CS_mp_2018_8X),
 *        drop merged coverage < --release_filter_min_depth (1x),
 *        keep hexaploids (VMap3 ABD_/IDE/CS_/wj_, WAP, Watkins, IPK, HZAU),
 *        VMap3 tetraploids (AB_/DE/Du/WE) and Strangulata (D_ with an
 *        L2* dd_lineage); drop A_, S_ and the other D_ lineages.
 *   2. Site filter on the kept samples, in order: MAC >= 5, PopDep keep80.
 *      No thinning: every passing site is kept.
 *   3. Optional (--release_filter_het_filter, off for v1_filtered): F per
 *      sub-genome from plink2 --het on one chromosome, then excess-het
 *      P > --release_filter_het_alpha. Het and missingness filters belong to
 *      the later population-analysis step.
 *   4. Stats: sites kept/removed per step, chromosome and sub-genome, plus
 *      the sample filter breakdown, under stats/{mod}/{plots,info,logs}.
 *
 * Publishes process/{mod}/chrNNN.plink2.{pgen,psam,pvar} (+ chrNNN.plink.*),
 * process/{mod}/sample/{A,B,D,Others}.{keep,sample_filter.tsv} (+ f_panel.txt, het with the het step),
 * process/{mod}/variant/chrNNN.f3_filter.counts.tsv.
 *
 * Chromosomes whose pfiles are already published are not recomputed; their
 * published counts still feed the stats step.
 *
 * Launch: partial_router.nf --partial_task release_filter --job test_plink --mod v1_filtered
 */

include {
    release_sample_keep
    release_f_panel
    release_site_filter_chr
    release_drop_indels_chr
    release_indel_zero_counts
    release_het_filter_chr
    release_het_zero_counts
    release_refchr_chr
    v4_ploidy_remove_lists
    release_v4_filter_chr
} from '../../../modules/local/genotype/processor/processor_filter.nf'
include { release_filter_stats; release_v4_filter_stats } from '../../../modules/local/genotype/stats/stats_variant.nf'
include { getSubGenome } from '../../../modules/local/infra/infra_job_config.nf'

def releaseSubGenome(n) {
    def sg = getSubGenome(n.toString())
    return sg == 'ALL' ? 'Others' : sg
}

// Subgenome of a whole-chromosome ref name: chr1A -> A, chrUn/Mit/Chl -> Others.
def refchrSubGenome(id) {
    def name = id.toString()
    if (name in ['chrUn', 'Mit', 'Chl']) {
        return 'Others'
    }
    return name[-1]
}

def releaseChromosomes(raw) {
    if (!raw) {
        return (0..44).toList()
    }
    return raw.toString().tokenize(',').collect { it.trim().replaceFirst(/^chr/, '').toInteger() }
}

// A chromosome where no site passes publishes counts but no pfile.
def releaseCountsPassZero(counts) {
    def lines = counts.readLines().findAll { it }
    if (lines.size() < 2) {
        return false
    }
    def header = lines[0].split('\t') as List
    def col = header.indexOf('n_pass')
    return col >= 0 && lines[1].split('\t')[col].toLong() == 0L
}

// A finished excess-het chromosome has its pfile, or n_het 0 and counts only.
def releaseHetPublished(counts, publishDir, id) {
    if (!counts.exists()) {
        return false
    }
    def lines = counts.readLines().findAll { it }
    if (lines.size() < 2) {
        return false
    }
    def header = lines[0].split('\t') as List
    def col = header.indexOf('n_het')
    if (col < 0) {
        return false
    }
    def published = ['pgen', 'psam', 'pvar'].every { ext -> file("${publishDir}/${id}.plink2.${ext}").exists() }
    return published || lines[1].split('\t')[col].toLong() == 0L
}

def releaseFPanelChromosomes(raw) {
    return raw.toString().tokenize(',').collectEntries { pair ->
        def (sg, n) = pair.tokenize(':')
        [(sg.trim()): n.trim().toInteger()]
    }
}

workflow RUN_RELEASE_FILTER {
    main:
    if (!params.output_dir || !params.job || !params.mod) {
        error 'RUN_RELEASE_FILTER: params.output_dir, params.job and params.mod are required.'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'RUN_RELEASE_FILTER: params.user_dir and params.src_dir are required.'
    }
    if (params.mod == params.release_filter_source_mod) {
        error "RUN_RELEASE_FILTER: --mod must differ from the source mod ${params.release_filter_source_mod}."
    }
    def source_dir = params.release_filter_source_dir ?:
        "${params.output_dir}/${params.job}/process/${params.release_filter_source_mod}"
    def merge_map_dir = params.release_filter_merge_map_dir ?:
        (params.home_dir ? "${params.home_dir}/00data/05taxaBamMap" : null)
    if (!merge_map_dir) {
        error 'RUN_RELEASE_FILTER: give --release_filter_merge_map_dir or --home_dir.'
    }
    def popdep_dir = params.popdep_keep80_dir
    def publish_dir = "${params.output_dir}/${params.job}/process/${params.mod}"
    def taxonomy = file(params.release_filter_taxonomy, checkIfExists: true)
    def f_chr = releaseFPanelChromosomes(params.release_filter_f_panel_chr)

    def pending = []
    def finished_counts = []
    releaseChromosomes(params.release_filter_chromosomes).each { n ->
        def id = String.format('chr%03d', n)
        def published = ['pgen', 'psam', 'pvar'].every { ext -> file("${publish_dir}/${id}.plink2.${ext}").exists() }
        def counts = file("${publish_dir}/variant/${id}.f3_filter.counts.tsv")
        if (counts.exists() && (published || releaseCountsPassZero(counts))) {
            finished_counts << counts
            return
        }
        def prefix = "${source_dir}/${id}.plink2"
        pending << tuple(
            releaseSubGenome(n),
            id,
            file("${prefix}.pgen", checkIfExists: true),
            file("${prefix}.psam", checkIfExists: true),
            file("${prefix}.pvar", checkIfExists: true),
            file("${popdep_dir}/${id}.popdep.cv_reliable.keep80.bed.gz", checkIfExists: true),
        )
    }
    log.info "${params.c_green}release_filter ${params.release_filter_source_mod} -> ${params.mod}: " +
        "${pending.size()} chromosomes to filter, ${finished_counts.size()} already published${params.c_reset}"

    release_sample_keep(channel.value(merge_map_dir.toString()), taxonomy)
    def ch_keep = release_sample_keep.out.keep
        .flatten()
        .map { keep -> tuple(keep.baseName, keep) }

    def ch_counts = channel.fromList(finished_counts)
    def het_filter = params.release_filter_het_filter.toString() == 'true'
    def no_f_panel = file("${moduleDir}/../../../assets/NO_F_PANEL", checkIfExists: true)
    if (pending) {
        def pending_sg = pending.collect { row -> row[0] }.unique()
        def f_inputs = !het_filter ? [] : f_chr.findAll { sg, _n -> sg in pending_sg }.collect { sg, n ->
            def id = String.format('chr%03d', n)
            def prefix = "${source_dir}/${id}.plink2"
            tuple(
                sg,
                id,
                file("${prefix}.pgen", checkIfExists: true),
                file("${prefix}.psam", checkIfExists: true),
                file("${prefix}.pvar", checkIfExists: true),
            )
        }
        if (het_filter && f_inputs.size() != pending_sg.size()) {
            error "RUN_RELEASE_FILTER: --release_filter_f_panel_chr lacks a chromosome for ${pending_sg - f_inputs.collect { it[0] }}"
        }
        def f_panel = het_filter
            ? release_f_panel(channel.fromList(f_inputs).combine(ch_keep, by: 0)).f
            : channel.fromList(pending_sg.collect { sg -> tuple(sg, no_f_panel) })

        def filtered = release_site_filter_chr(
            channel.fromList(pending)
                .combine(ch_keep, by: 0)
                .combine(f_panel, by: 0)
                .map { sg, id, pgen, psam, pvar, bed, keep, f -> tuple(sg, id, pgen, psam, pvar, keep, bed, f) }
        )
        ch_counts = ch_counts.mix(filtered.counts)
    }

    release_filter_stats(
        ch_counts.collect(),
        release_sample_keep.out.steps,
        release_sample_keep.out.composition,
    )
}

/*
 * Drop indels from a finished release set (v1_filtered -> v2_filtered).
 *
 * Reads process/{release_indel_source_mod}/chrNNN.plink2.* and its
 * variant/chrNNN.f3_filter.counts.tsv. plink2 --snps-only just-acgt removes
 * I/D alleles; sample, MAC and PopDep steps are not repeated. The published
 * counts copy the source columns and append n_snp, so the step figure adds
 * "Indels removed" after PopDep keep80. Sample figures are redrawn from the
 * source sample tables.
 *
 * Launch: partial_router.nf --partial_task release_indel_filter --job test_plink --mod v2_filtered
 */
workflow RUN_RELEASE_INDEL_FILTER {
    main:
    if (!params.output_dir || !params.job || !params.mod) {
        error 'RUN_RELEASE_INDEL_FILTER: params.output_dir, params.job and params.mod are required.'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'RUN_RELEASE_INDEL_FILTER: params.user_dir and params.src_dir are required.'
    }
    if (params.mod == params.release_indel_source_mod) {
        error "RUN_RELEASE_INDEL_FILTER: --mod must differ from the source mod ${params.release_indel_source_mod}."
    }
    def source_dir = params.release_indel_source_dir ?:
        "${params.output_dir}/${params.job}/process/${params.release_indel_source_mod}"
    def publish_dir = "${params.output_dir}/${params.job}/process/${params.mod}"
    def sample_steps = file("${source_dir}/sample/all.sample_filter.steps.tsv", checkIfExists: true)
    def sample_composition = file("${source_dir}/sample/all.sample_filter.kept_composition.tsv", checkIfExists: true)

    def pending = []
    def zero = []
    def finished_counts = []
    releaseChromosomes(params.release_filter_chromosomes).each { n ->
        def id = String.format('chr%03d', n)
        def src_counts = file("${source_dir}/variant/${id}.f3_filter.counts.tsv", checkIfExists: true)
        def out_counts = file("${publish_dir}/variant/${id}.f3_filter.counts.tsv")
        def published = ['pgen', 'psam', 'pvar'].every { ext -> file("${publish_dir}/${id}.plink2.${ext}").exists() }
        if (out_counts.exists() && (published || releaseCountsPassZero(out_counts))) {
            finished_counts << out_counts
            return
        }
        if (releaseCountsPassZero(src_counts)) {
            zero << tuple(id, src_counts)
            return
        }
        def prefix = "${source_dir}/${id}.plink2"
        pending << tuple(
            id,
            file("${prefix}.pgen", checkIfExists: true),
            file("${prefix}.psam", checkIfExists: true),
            file("${prefix}.pvar", checkIfExists: true),
            src_counts,
        )
    }
    log.info "${params.c_green}release_indel_filter ${params.release_indel_source_mod} -> ${params.mod}: " +
        "${pending.size()} chromosomes, ${zero.size()} with no sites, ${finished_counts.size()} already published${params.c_reset}"

    def ch_counts = channel.fromList(finished_counts)
    if (pending) {
        ch_counts = ch_counts.mix(release_drop_indels_chr(channel.fromList(pending)).counts)
    }
    if (zero) {
        ch_counts = ch_counts.mix(release_indel_zero_counts(channel.fromList(zero)).counts)
    }
    release_filter_stats(ch_counts.collect(), sample_steps, sample_composition)
}

/*
 * Excess-het filter on a finished SNP release (v2_filtered -> v3_filtered).
 *
 * Reads process/{release_het_source_mod}/chrNNN.plink2.* and its counts.
 * plink2 --geno-counts, then keep sites whose excess-het tail at the fixed
 * --release_het_f is strictly greater than --release_het_alpha. Sample, MAC,
 * PopDep and indel steps are not repeated. Counts append n_het. The sample
 * figures are redrawn from the v1 sample tables, which this step does not change.
 *
 * Launch: partial_router.nf --partial_task release_het_filter --job test_plink --mod v3_filtered
 *         --release_het_f 0.6 --release_het_alpha 1e-6
 */
workflow RUN_RELEASE_HET_FILTER {
    main:
    if (!params.output_dir || !params.job || !params.mod) {
        error 'RUN_RELEASE_HET_FILTER: params.output_dir, params.job and params.mod are required.'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'RUN_RELEASE_HET_FILTER: params.user_dir and params.src_dir are required.'
    }
    if (params.mod == params.release_het_source_mod) {
        error "RUN_RELEASE_HET_FILTER: --mod must differ from the source mod ${params.release_het_source_mod}."
    }
    def source_dir = params.release_het_source_dir ?:
        "${params.output_dir}/${params.job}/process/${params.release_het_source_mod}"
    def publish_dir = "${params.output_dir}/${params.job}/process/${params.mod}"
    def sample_dir = params.release_het_sample_dir ?:
        "${params.output_dir}/${params.job}/process/v1_filtered/sample"
    def sample_steps = file("${sample_dir}/all.sample_filter.steps.tsv", checkIfExists: true)
    def sample_composition = file("${sample_dir}/all.sample_filter.kept_composition.tsv", checkIfExists: true)

    def pending = []
    def zero = []
    def finished_counts = []
    releaseChromosomes(params.release_filter_chromosomes).each { n ->
        def id = String.format('chr%03d', n)
        def src_counts = file("${source_dir}/variant/${id}.f3_filter.counts.tsv", checkIfExists: true)
        def out_counts = file("${publish_dir}/variant/${id}.f3_filter.counts.tsv")
        if (releaseHetPublished(out_counts, publish_dir, id)) {
            finished_counts << out_counts
            return
        }
        def prefix = "${source_dir}/${id}.plink2"
        def pgen = file("${prefix}.pgen")
        if (!pgen.exists()) {
            if (releaseCountsPassZero(src_counts)) {
                zero << tuple(id, src_counts)
                return
            }
            error "RUN_RELEASE_HET_FILTER: ${id} has passing sites but no pfile under ${source_dir}."
        }
        pending << tuple(
            id,
            pgen,
            file("${prefix}.psam", checkIfExists: true),
            file("${prefix}.pvar", checkIfExists: true),
            src_counts,
        )
    }
    log.info "${params.c_green}release_het_filter ${params.release_het_source_mod} -> ${params.mod}: " +
        "F=${params.release_het_f}, P>${params.release_het_alpha}, " +
        "${pending.size()} chromosomes, ${zero.size()} with no sites, ${finished_counts.size()} already published${params.c_reset}"

    def ch_counts = channel.fromList(finished_counts)
    if (pending) {
        ch_counts = ch_counts.mix(release_het_filter_chr(channel.fromList(pending)).counts)
    }
    if (zero) {
        ch_counts = ch_counts.mix(release_het_zero_counts(channel.fromList(zero)).counts)
    }
    release_filter_stats(ch_counts.collect(), sample_steps, sample_composition)
}

// Arm pairs in reference order. An arm with no pfile and n_pass 0 is left out.
def releaseRefchrGroups() {
    return [
        ['chr1A', [1, 2]], ['chr1B', [3, 4]], ['chr1D', [5, 6]],
        ['chr2A', [7, 8]], ['chr2B', [9, 10]], ['chr2D', [11, 12]],
        ['chr3A', [13, 14]], ['chr3B', [15, 16]], ['chr3D', [17, 18]],
        ['chr4A', [19, 20]], ['chr4B', [21, 22]], ['chr4D', [23, 24]],
        ['chr5A', [25, 26]], ['chr5B', [27, 28]], ['chr5D', [29, 30]],
        ['chr6A', [31, 32]], ['chr6B', [33, 34]], ['chr6D', [35, 36]],
        ['chr7A', [37, 38]], ['chr7B', [39, 40]], ['chr7D', [41, 42]],
        ['chrUn', [0]], ['Mit', [43]], ['Chl', [44]],
    ]
}

def releaseRefchrPublished(publishDir, id) {
    def pfile = ['pgen', 'psam', 'pvar'].every { ext ->
        file("${publishDir}/${id}.plink2.${ext}").exists()
    }
    if (!pfile) {
        return false
    }
    if (params.release_filter_make_bed.toString() != 'true') {
        return true
    }
    return ['bed', 'bim', 'fam'].every { ext -> file("${publishDir}/${id}.plink.${ext}").exists() }
}

/*
 * Recode a finished per-arm release onto linear vmap4 chromosomes.
 *
 * v3_filtered keeps one pfile per arm (chr001 + chr002 are the two arms of
 * chr1A). This merges each pair, writes whole-chromosome names and linear
 * POS, and publishes process/{mod}/chr1A.plink2.* (and chrUn, Mit). Chl is
 * omitted when its source arm has no pfile. Sample, MAC, PopDep, indel and
 * excess-het filters are not repeated.
 *
 * Launch: partial_router.nf --partial_task release_refchr --job test_plink --mod v3_refchr
 *         --release_refchr_source_mod v3_filtered
 */
workflow RUN_RELEASE_REFCHR {
    main:
    if (!params.output_dir || !params.job || !params.mod) {
        error 'RUN_RELEASE_REFCHR: params.output_dir, params.job and params.mod are required.'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'RUN_RELEASE_REFCHR: params.user_dir and params.src_dir are required.'
    }
    if (params.mod == params.release_refchr_source_mod) {
        error "RUN_RELEASE_REFCHR: --mod must differ from the source mod ${params.release_refchr_source_mod}."
    }
    def source_dir = params.release_refchr_source_dir ?:
        "${params.output_dir}/${params.job}/process/${params.release_refchr_source_mod}"
    def publish_dir = "${params.output_dir}/${params.job}/process/${params.mod}"
    def pending = []
    def skipped = 0
    def finished = 0
    releaseRefchrGroups().each { group ->
        def out_id = group[0]
        def arm_ids = group[1]
        if (releaseRefchrPublished(publish_dir, out_id)) {
            finished++
            return
        }
        def pgens = []
        def psams = []
        def pvars = []
        arm_ids.each { n ->
            def arm = String.format('chr%03d', n)
            def pgen = file("${source_dir}/${arm}.plink2.pgen")
            if (!pgen.exists()) {
                def counts = file("${source_dir}/variant/${arm}.f3_filter.counts.tsv", checkIfExists: true)
                if (!releaseCountsPassZero(counts)) {
                    error "RUN_RELEASE_REFCHR: ${arm} has passing sites but no pfile under ${source_dir}."
                }
                return
            }
            pgens << pgen
            psams << file("${source_dir}/${arm}.plink2.psam", checkIfExists: true)
            pvars << file("${source_dir}/${arm}.plink2.pvar", checkIfExists: true)
        }
        if (!pgens) {
            skipped++
            return
        }
        pending << tuple(out_id, pgens, psams, pvars)
    }
    log.info "${params.c_green}release_refchr ${params.release_refchr_source_mod} -> ${params.mod}: " +
        "${pending.size()} chromosomes, ${skipped} with no sites, ${finished} already published${params.c_reset}"
    if (pending) {
        release_refchr_chr(channel.fromList(pending))
    }
}

// Whole-chromosome names of the linear release, in reference order.
// ``toString()`` matters: a GString would never match a plain String in ``in``/``==``.
def releaseV4ChromosomeNames() {
    def names = []
    (1..7).each { n -> ['A', 'B', 'D'].each { arm -> names << "chr${n}${arm}".toString() } }
    names.addAll(['chrUn', 'Mit', 'Chl'])
    return names
}

// A finished v4 chromosome has its pfiles, or a counts row with 0 passing sites.
def releaseV4CountsPassZero(counts) {
    if (!counts.exists()) {
        return false
    }
    def lines = counts.readLines().findAll { it }
    if (lines.size() < 2) {
        return false
    }
    def header = lines[0].split('\t') as List
    def col = header.indexOf('n_sites_pass')
    return col >= 0 && lines[1].split('\t')[col].toLong() == 0L
}

/*
 * v4_filtered: ploidy-clean release panel.
 *
 * Reads the linear whole-chromosome pfiles of process/{release_v4_source_mod}
 * (default v3_refchr: chr1A .. chr7D, chrUn, Mit) and applies two steps:
 *
 *   1. Ploidy-absent sample removal, per subgenome, from the operator-corrected
 *      ploidy in --release_v4_ploidy_json (layer-2 germplasm annotation; never
 *      from the BAM name prefix). AABB->AABB corrected samples leave the D
 *      panel, AABB->AA corrected samples leave the B panel. A and Others keep
 *      every sample.
 *   2. Site missing rate: keep F_MISS strictly below --release_v4_max_missing
 *      (default 0.5), recomputed on the reduced sample set.
 *
 * No MAF/MAC/PopDep/het step is repeated; genotypes are unchanged. Publishes
 * process/{mod}/chr*.plink2.* (+ optional .plink.*), variant/chr*.v4_filter.counts.tsv,
 * sample/{A,B,D,Others}.v4_ploidy_absent.{remove.txt,info.tsv} and the step
 * summary under stats/{mod}.
 *
 * Launch: partial_router.nf --partial_task release_v4_filter --job test_plink --mod v4_filtered
 */
workflow RUN_RELEASE_V4_FILTER {
    main:
    if (!params.output_dir || !params.job || !params.mod) {
        error 'RUN_RELEASE_V4_FILTER: params.output_dir, params.job and params.mod are required.'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'RUN_RELEASE_V4_FILTER: params.user_dir and params.src_dir are required.'
    }
    if (params.mod == params.release_v4_source_mod) {
        error "RUN_RELEASE_V4_FILTER: --mod must differ from the source mod ${params.release_v4_source_mod}."
    }
    def source_dir = params.release_v4_source_dir ?:
        "${params.output_dir}/${params.job}/process/${params.release_v4_source_mod}"
    def publish_dir = "${params.output_dir}/${params.job}/process/${params.mod}"

    def study_json_path = params.release_v4_ploidy_json ?:
        (params.home_dir ? "${params.home_dir}/00data/07germplasm/anno_merged_layer2_germplasm.json" : null)
    if (!study_json_path) {
        error 'RUN_RELEASE_V4_FILTER: give --release_v4_ploidy_json or --home_dir for the ploidy annotation.'
    }
    def study_json = file(study_json_path, checkIfExists: true)
    def make_bed = params.release_v4_make_bed.toString() == 'true'

    def pending = []
    def finished_counts = []
    def psam_by_sg = [:]
    def wanted = params.release_v4_chromosomes ?
        params.release_v4_chromosomes.toString().tokenize(',').collect { it.trim() }.findAll { it } : null
    releaseV4ChromosomeNames().each { id ->
        if (wanted && !(id in wanted)) {
            return
        }
        def prefix = "${source_dir}/${id}.plink2"
        def pgen = file("${prefix}.pgen")
        if (!pgen.exists()) {
            return
        }
        def sg = refchrSubGenome(id)
        if (!psam_by_sg.containsKey(sg)) {
            psam_by_sg[sg] = file("${prefix}.psam", checkIfExists: true)
        }
        def out_counts = file("${publish_dir}/variant/${id}.v4_filter.counts.tsv")
        def pfile_done = ['pgen', 'psam', 'pvar'].every { ext -> file("${publish_dir}/${id}.plink2.${ext}").exists() }
        def bed_done = !make_bed || ['bed', 'bim', 'fam'].every { ext -> file("${publish_dir}/${id}.plink.${ext}").exists() }
        if (out_counts.exists() && ((pfile_done && bed_done) || releaseV4CountsPassZero(out_counts))) {
            finished_counts << out_counts
            return
        }
        pending << tuple(
            id,
            sg,
            pgen,
            file("${prefix}.psam", checkIfExists: true),
            file("${prefix}.pvar", checkIfExists: true),
        )
    }
    log.info "${params.c_green}release_v4_filter ${params.release_v4_source_mod} -> ${params.mod}: " +
        "F_MISS < ${params.release_v4_max_missing}, ${pending.size()} chromosomes to filter, " +
        "${finished_counts.size()} already published${params.c_reset}"

    def ch_counts = channel.fromList(finished_counts)
    // When everything is already published, the removed-sample tables come from
    // the publish tree; an empty channel here would leave the stats step waiting.
    def ch_removed = channel.empty()
    if (pending) {
        def sg_psams = psam_by_sg.collect { sg, psam -> tuple(sg, psam, study_json) }
        def drop_ploidies = params.release_v4_drop_ploidies ?: ''
        def lists = v4_ploidy_remove_lists(
            channel.fromList(sg_psams),
            channel.value(drop_ploidies.toString()),
        )
        // Nextflow has no many-to-one keyed join, so take the cartesian product of
        // the chromosome channel and the subgenome lists, then keep the row whose
        // list belongs to that chromosome's subgenome.
        def min_mac = params.release_v4_min_mac
        def ch_filtered = release_v4_filter_chr(
            channel.fromList(pending)
                .combine(lists.remove)
                .filter { row -> row[1] == row[5] }
                .map { row -> tuple(row[0], row[1], row[2], row[3], row[4], row[6]) },
            channel.value(min_mac.toString()),
        )
        ch_counts = ch_counts.mix(ch_filtered.counts)
        ch_removed = lists.info
    } else {
        ch_removed = channel.fromPath("${publish_dir}/sample/*.v4_ploidy_absent.info.tsv")
    }

    release_v4_filter_stats(ch_counts.collect(), ch_removed.collect())
}
