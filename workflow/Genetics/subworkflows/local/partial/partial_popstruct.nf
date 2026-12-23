nextflow.enable.dsl=2

/*
 * Population-structure track.
 *
 *   popstruct_meta       cohort metadata table (no genotypes)
 *   popstruct_structure  merge subgenome pfiles -> LD prune -> PCA -> panels
 *   popstruct_sites      degeneracy site list (4DTv by default) for the trees
 *   popstruct_admixture  K sweep with CV and multiple seeds, aligned components
 *   popstruct_tree       NJ on IBS distances + block-bootstrap support
 *
 * All stages reuse the published WAP pfiles rather than re-reading main_raw, and
 * admixture/tree reuse the merged pfile and prune list that structure publishes.
 * Diversity and Fst stages are added here as they land.
 *
 * Launch: partial_router.nf --partial_task popstruct_meta --mod popstruct_wap
 *         partial_router.nf --partial_task popstruct_structure --mod popstruct_wap
 *         partial_router.nf --partial_task popstruct_sites --mod popstruct_wap
 *         partial_router.nf --partial_task popstruct_admixture --mod popstruct_wap
 *         partial_router.nf --partial_task popstruct_tree --mod popstruct_wap
 *
 * Germplasm metadata defaults to the JSON export under
 * 00data/13phenotype/anno_wap_layer2_germplasm.json; override with
 * --popstruct_db_meta to use a different export (JSON or the flat TSV described
 * by src/resource/popstruct/wap_sample_db_meta.sql).
 */

include {
    prepare_popstruct_meta
    merge_popstruct_pfile
    prune_popstruct_pfile
    pca_popstruct_pfile
} from '../../../modules/local/genotype/processor/processor_popstruct.nf'
include {
    prep_admixture_bed
    run_admixture
    collect_admixture
} from '../../../modules/local/genotype/processor/processor_popstruct_admixture.nf'
include {
    ibs_distance_popstruct
    select_tree_sites
    select_degeneracy_sites
    nj_tree_popstruct
    bootstrap_site_lists
    nj_bootstrap_tree
    annotate_nj_support
    plot_popstruct_tree
} from '../../../modules/local/genotype/processor/processor_popstruct_tree.nf'
include { plot_popstruct_pca; report_popstruct_clusters; report_popstruct_composite } from '../../../modules/local/genotype/stats/stats_popstruct.nf'

/*
 * Write a PLINK 1.9 --merge-list file (bed, bim, fam triplets) for the
 * published per-subgenome sets. plink2 --pmerge-list cannot merge them: it
 * requires a common chromosome order across filesets, which different
 * subgenomes can never satisfy.
 */
def writeMergeList(String pfileDir, List<String> prefixes, String outFile) {
    def lines = []
    prefixes.each { sub ->
        def stem = "${pfileDir}/${sub}_test.plink"
        def bed = new File("${stem}.bed")
        if (bed.exists()) {
            lines << "${stem}.bed ${stem}.bim ${stem}.fam"
        } else {
            log.warn "popstruct: no plink1 fileset for subgenome ${sub} at ${stem}.bed"
        }
    }
    if (!lines) {
        error "popstruct: found no published plink1 filesets under ${pfileDir} (looked for ${prefixes.join('/')}_test.plink.{bed,bim,fam})"
    }
    new File(outFile).text = lines.join('\n') + '\n'
    return outFile
}

/*
 * The cohort genotype keep list: every sample the metadata table marks
 * in_structure. Reading it from the meta table instead of the sequencing map
 * keeps the genotype steps and the figures on one cohort. Aneuploidy samples
 * are in this list by design.
 *
 * Takes a path rather than a File: Nextflow's file() returns a Path, and a
 * File-typed Groovy signature will not dispatch on it.
 */
def writeKeepList(def metaTsv, String outFile) {
    def metaFile = new File(metaTsv.toString())
    if (!metaFile.exists()) {
        error "popstruct: metadata table not found: ${metaTsv}"
    }
    def header = metaFile.readLines().first().split('\t') as List
    def sampleIdx = header.indexOf('sample')
    def flagIdx = header.indexOf('in_structure')
    if (sampleIdx < 0 || flagIdx < 0) {
        error "popstruct: ${metaTsv} lacks sample/in_structure columns"
    }
    def kept = metaFile.readLines().drop(1)
        .findAll { line -> line.split('\t', -1)[flagIdx] in ['True', 'true', '1'] }
        .collect { line -> line.split('\t', -1)[sampleIdx] }
    if (!kept) {
        error "popstruct: no samples marked in_structure in ${metaTsv}"
    }
    new File(outFile).text = kept.join('\n') + '\n'
    return kept.size()
}

def popstructCohortId() {
    def cohort = params.popstruct_cohort ?: 'WAP'
    return params.popstruct_run_id ?: "${cohort.toString().toLowerCase()}.wholegenome"
}

def popstructMetaFile() {
    def cohort = params.popstruct_cohort ?: 'WAP'
    def metaPrefix = "${cohort.toString().toLowerCase()}.sample.popstruct"
    return file(
        params.popstruct_meta_tsv ?:
            "${params.output_dir}/${params.job}/stats/${params.mod}/info/${metaPrefix}.meta.tsv",
        checkIfExists: true,
    )
}

/*
 * Published genotype artefacts from the structure stage: the merged whole-genome
 * pfile and the LD-pruned site list. Admixture and tree reuse them so a stage
 * never recomputes the 2-minute merge.
 */
def popstructGenotypePaths(String id, boolean requirePrune = true) {
    def base = "${params.output_dir}/${params.job}/process/${params.mod}"
    def merged = "${base}/merge/${id}"
    def prune = "${base}/prune/${id}.prune.prune.in"
    def paths = [:]
    ['pgen', 'psam', 'pvar'].each { ext ->
        def path = new File("${merged}.${ext}")
        if (!path.exists()) {
            error "popstruct: ${path} is missing; run --partial_task popstruct_structure first"
        }
    }
    if (requirePrune && !new File(prune).exists()) {
        error "popstruct: ${prune} is missing; run --partial_task popstruct_structure first"
    }
    paths.merged = merged
    paths.prune = prune
    return paths
}

workflow RUN_POPSTRUCT_META {
    main:
    if (!params.output_dir || !params.job) {
        error 'RUN_POPSTRUCT_META: params.output_dir and params.job are required.'
    }
    if (!params.user_dir) {
        error 'RUN_POPSTRUCT_META: params.user_dir is required (Conda popstruct env).'
    }
    if (!params.mod) {
        error 'RUN_POPSTRUCT_META: params.mod is required (publish folder, e.g. popstruct_wap).'
    }

    def cohort = params.popstruct_cohort ?: 'WAP'
    def min_depth = params.popstruct_min_depth != null ? params.popstruct_min_depth : 2.0
    def prefix = "${cohort.toString().toLowerCase()}.sample.popstruct"

    def wap_map = file(
        params.popstruct_wap_map ?: "${params.home_dir}/00data/05taxaBamMap/WAP.taxaBamMap.txt",
        checkIfExists: true,
    )
    // Germplasm metadata: the nested JSON export written by the germplasm
    // service, or the flat TSV described by src/resource/popstruct/wap_sample_db_meta.sql.
    // The JSON names accessions as P#### while the sequencing map uses P####A;
    // the module normalises the library suffix when joining.
    //
    // The export moved into the versioned 00data/13phenotype/v1|v2 layout, so the
    // old flat path no longer exists; point at the WAP panel export under v1.
    def db_meta = file(
        params.popstruct_db_meta ?: "${params.home_dir}/00data/13phenotype/v1/wap/anno_wap_layer2_germplasm.json",
        checkIfExists: true,
    )
    // The curated evolution class and the source population are not in the WAP
    // phenotype export at all, only in the merged germplasm export, so both are
    // attached from there.
    def annotation_json = params.popstruct_annotation_json != null
        ? file(params.popstruct_annotation_json, checkIfExists: true)
        : file(
            "${params.home_dir}/00data/07germplasm/anno_merged_layer2_germplasm.json",
            checkIfExists: true,
        )
    def bam_qc = file(
        params.popstruct_bam_qc ?: "${params.output_dir}/benchmark/stats/popdep_bench/info/bam_quality_screen.all_samples.tsv",
        checkIfExists: true,
    )
    def flagged = file(
        params.popstruct_flagged ?: "${params.output_dir}/benchmark/stats/popdep_bench/info/bam_quality_screen.flagged_only.tsv",
        checkIfExists: true,
    )
    def combine_map = file(
        params.popstruct_combine_map ?: "${params.src_dir}/resource/sample_combine/combine_map.tsv",
        checkIfExists: true,
    )

    log.info "${params.c_green}popstruct meta: ${cohort} from ${wap_map.name}" +
        " + ${db_meta.name} (min depth ${min_depth}x)${params.c_reset}"
    prepare_popstruct_meta(
        wap_map, db_meta, bam_qc, flagged, combine_map, annotation_json, cohort, min_depth, prefix,
        params.popstruct_panel_members_only != null ? params.popstruct_panel_members_only : true,
        params.popstruct_exclude_flagged != null ? params.popstruct_exclude_flagged : false,
    )
}

workflow RUN_POPSTRUCT_STRUCTURE {
    main:
    if (!params.output_dir || !params.job || !params.mod) {
        error 'RUN_POPSTRUCT_STRUCTURE: --output_dir, --job and --mod are required.'
    }
    if (!params.user_dir) {
        error 'RUN_POPSTRUCT_STRUCTURE: --user_dir is required (Conda popstruct env).'
    }
    if (!params.src_dir) {
        error 'RUN_POPSTRUCT_STRUCTURE: --src_dir is required (Python package path).'
    }

    def id = popstructCohortId()
    def pc_num = params.popstruct_pc_num != null ? params.popstruct_pc_num : 20
    def max_categories = params.popstruct_max_categories != null ? params.popstruct_max_categories : 8
    def color_dimensions = params.popstruct_color_dimensions ?: 'country_name,biological_status,evolution_classified,dup_group_size,depth_tier'

    // Structure genotypes: the panel-filtered f3 set by default (MAC>=5 over the
    // whole panel), because PCA is sensitive to singleton noise. The pfiles were
    // published under the test_plink job, not this track's job.
    def pfile_mod = params.popstruct_structure_pfile_mod ?: 'test_wap_f3_refchr'
    def pfile_job = params.popstruct_pfile_job ?: 'test_plink'
    def pfile_dir = params.popstruct_pfile_dir ?:
        "${params.output_dir}/${pfile_job}/process/${pfile_mod}"
    def subgenomes = (params.popstruct_subgenomes ?: 'A,B,D,Others').toString()
        .split(',').collect { it.trim() }.findAll { it }
    def merge_list = writeMergeList(pfile_dir, subgenomes, "${workflow.workDir}/merge_list.txt")

    def meta_tsv = popstructMetaFile()
    def keep_iid = "${workflow.workDir}/${id}.keep.txt"
    def n_kept = writeKeepList(meta_tsv, keep_iid)

    log.info "${params.c_green}popstruct structure: ${id} from ${pfile_dir}" +
        " (${subgenomes.join('/')}), ${n_kept} samples from ${meta_tsv.name}${params.c_reset}"

    def merged = merge_popstruct_pfile(id, file(merge_list))
    def pruned = prune_popstruct_pfile(
        merged.pfile,
        file(keep_iid),
        params.popstruct_prune_maf != null ? params.popstruct_prune_maf : 0.05,
        params.popstruct_prune_geno != null ? params.popstruct_prune_geno : 0.2,
        params.popstruct_prune_window != null ? params.popstruct_prune_window : 50,
        params.popstruct_prune_step != null ? params.popstruct_prune_step : 10,
        params.popstruct_prune_r2 != null ? params.popstruct_prune_r2 : 0.2,
    )
    def pca = pca_popstruct_pfile(
        merged.pfile.join(pruned.pruned), file(keep_iid), pc_num
    ).pca
    plot_popstruct_pca(pca, meta_tsv, id, color_dimensions, max_categories)
}

/*
 * Degeneracy site list for the two trees.
 *
 * Four-fold degenerate (4DTv) sites are the near-neutral marker set Cheng et al.
 * 2024 used for their neighbour-joining and maximum-likelihood trees. The list is
 * derived from the published VEP coding masks, restricted to variants the merged
 * whole-genome pfile already carries, and written in the merged pfile's
 * ``chr1A:523587`` id form so ``--popstruct_tree_sitelist`` can extract it.
 */
workflow RUN_POPSTRUCT_SITES {
    main:
    if (!params.output_dir || !params.job || !params.mod) {
        error 'RUN_POPSTRUCT_SITES: --output_dir, --job and --mod are required.'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'RUN_POPSTRUCT_SITES: --user_dir and --src_dir are required.'
    }

    def id = popstructCohortId()
    def pfile_job = params.popstruct_pfile_job ?: 'test_plink'
    def exon_mod = params.popstruct_exon_pfile_mod
    if (!exon_mod) {
        error 'RUN_POPSTRUCT_SITES: --popstruct_exon_pfile_mod is required (VEP-annotated exon pfile, e.g. test_wap_f3_exon).'
    }
    def exon_dir = "${params.output_dir}/${pfile_job}/process/${exon_mod}"
    def mask_dir = "${params.output_dir}/${pfile_job}/stats/${exon_mod}/info"
    def subgenomes = ['A', 'B', 'D']
    def pvars = subgenomes.collect { sub ->
        file("${exon_dir}/${sub}_test.plink2.pvar", checkIfExists: true)
    }
    def masks = subgenomes.collect { sub ->
        file("${mask_dir}/${sub}.coding_mask.tsv", checkIfExists: true)
    }
    def merged_pvar = file(
        "${params.output_dir}/${params.job}/process/${params.mod}/merge/${id}.pvar",
        checkIfExists: true,
    )

    def tag = (params.popstruct_site_tag ?: '4fold').toString()
    def fold = (params.popstruct_site_fold ?: '4fold').toString()
    def maf = params.popstruct_site_maf != null ? params.popstruct_site_maf : 0.05

    log.info "${params.c_green}popstruct sites: ${id}.${tag} from ${exon_mod}" +
        " (${subgenomes.join('/')}), fold=${fold}, maf>=${maf}${params.c_reset}"

    select_degeneracy_sites(
        id,
        tag,
        channel.fromList(pvars),
        channel.fromList(masks),
        merged_pvar,
        fold,
        maf,
    )
}

workflow RUN_POPSTRUCT_ADMIXTURE {
    main:
    if (!params.output_dir || !params.job || !params.mod) {
        error 'RUN_POPSTRUCT_ADMIXTURE: --output_dir, --job and --mod are required.'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'RUN_POPSTRUCT_ADMIXTURE: --user_dir and --src_dir are required.'
    }

    def id = popstructCohortId()
    def meta_tsv = popstructMetaFile()
    // ADMIXTURE normally reuses the structure stage's LD-pruned list. An explicit
    // --popstruct_admixture_sites replaces it, so an alternative matrix (for
    // example the introgression-filtered sites) can be tested without rerunning
    // the structure stage.
    def override_sites = params.popstruct_admixture_sites
        ? file(params.popstruct_admixture_sites, checkIfExists: true)
        : null
    def geno = popstructGenotypePaths(id, override_sites == null)
    def keep_iid = "${workflow.workDir}/${id}.keep.txt"
    def n_kept = writeKeepList(meta_tsv, keep_iid)

    def kList = (params.popstruct_admixture_k ?: '2,3,4,5,6,7,8').toString()
        .split(',').collect { it.trim() }.findAll { it }.collect { it as Integer }
    def seedList = (params.popstruct_admixture_seeds ?: '1,2,3,4,5').toString()
        .split(',').collect { it.trim() }.findAll { it }.collect { it as Integer }
    def cv = params.popstruct_admixture_cv != null ? params.popstruct_admixture_cv : 5

    def combos = []
    kList.each { k -> seedList.each { s -> combos << [k, s] } }

    log.info "${params.c_green}popstruct admixture: ${id}, ${n_kept} samples," +
        " K=${kList.join(',')} x ${seedList.size()} seeds (CV ${cv})" +
        ", sites=${override_sites ?: geno.prune}${params.c_reset}"

    def bed = prep_admixture_bed(
        tuple(
            id,
            file("${geno.merged}.pgen"),
            file("${geno.merged}.psam"),
            file("${geno.merged}.pvar"),
            override_sites ?: file(geno.prune),
        ),
        file(keep_iid),
    )

    // One (K, seed) pair per task, so the whole sweep runs in parallel.
    def specs = channel.fromList(combos)
    def runs = run_admixture(
        bed.bed.combine(specs).map { idv, bedv, famv, bimv, k, s ->
            tuple(idv, bedv, famv, bimv, k as Integer, s as Integer, cv as Integer)
        },
    )

    def fam_channel = bed.fam.map { famv -> famv }
    collect_admixture(
        id,
        meta_tsv,
        fam_channel,
        runs.q.map { k, s, qf, pf -> qf }.collect(),
        runs.logs.collect(),
        params.popstruct_admixture_group_col ?: 'country_name',
    )
}

workflow RUN_POPSTRUCT_TREE {
    main:
    if (!params.output_dir || !params.job || !params.mod) {
        error 'RUN_POPSTRUCT_TREE: --output_dir, --job and --mod are required.'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'RUN_POPSTRUCT_TREE: --user_dir and --src_dir are required.'
    }

    def id = popstructCohortId()
    def meta_tsv = popstructMetaFile()
    def geno = popstructGenotypePaths(id)
    def keep_iid = "${workflow.workDir}/${id}.keep.txt"
    def n_kept = writeKeepList(meta_tsv, keep_iid)

    def block_bp = params.popstruct_bootstrap_block_bp != null ? params.popstruct_bootstrap_block_bp : 5000000
    def replicates = params.popstruct_bootstrap_replicates != null ? params.popstruct_bootstrap_replicates : 40
    def boot_seed = params.popstruct_bootstrap_seed != null ? params.popstruct_bootstrap_seed : 20261117
    def min_support = params.popstruct_tree_min_support != null ? params.popstruct_tree_min_support : 0

    // Site source for the distance matrix. 'prune' reuses the LD-pruned list from
    // the structure stage (the historical behaviour); 'maf' filters on MAF and
    // genotype only; 'all' takes every site in the merged pfile; 'window' applies
    // the same MAF and genotype filters, then keeps one SNP per physical window.
    // The non-default modes tag the output names so the pruned tree is never overwritten.
    def sites_mode = (params.popstruct_tree_sites ?: 'prune').toString()
    if (!(sites_mode in ['prune', 'maf', 'all', 'window', 'list'])) {
        error "RUN_POPSTRUCT_TREE: --popstruct_tree_sites must be prune, maf, all, window or list (got '${sites_mode}')"
    }
    def list_path = null
    if (sites_mode == 'list') {
        if (!params.popstruct_tree_sitelist) {
            error 'RUN_POPSTRUCT_TREE: --popstruct_tree_sites list requires --popstruct_tree_sitelist'
        }
        list_path = file(params.popstruct_tree_sitelist, checkIfExists: true)
    }
    def window_seed = params.popstruct_tree_window_seed != null ? params.popstruct_tree_window_seed : 20261127
    def window_bp = 0
    if (sites_mode == 'window') {
        window_bp = params.popstruct_tree_window_bp != null ? params.popstruct_tree_window_bp : 100000
        if ((window_bp as long) <= 0) {
            error "RUN_POPSTRUCT_TREE: --popstruct_tree_window_bp must be positive in window mode"
        }
    }
    def auto_tag = sites_mode == 'window'
        ? ".window${(window_bp as long).intdiv(1000)}kb"
        : ".${sites_mode}"
    def tree_tag = params.popstruct_tree_tag != null
        ? params.popstruct_tree_tag.toString()
        : (sites_mode == 'prune' ? '' : auto_tag)
    def tree_id = "${id}${tree_tag}"
    def tree_maf = params.popstruct_tree_maf != null ? params.popstruct_tree_maf : 0.05
    def tree_geno = params.popstruct_tree_geno != null ? params.popstruct_tree_geno : 0.2
    // MAF 0 means "no MAF filter"; the plink2 flag is then omitted. An empty
    // string, not null, because a `val` process input cannot be null.
    def maf_flag = (sites_mode in ['all', 'list'] || "${tree_maf}" == '0') ? '' : tree_maf
    def geno_flag = (sites_mode in ['all', 'list'] || "${tree_geno}" == '0') ? '' : tree_geno

    log.info "${params.c_green}popstruct tree: ${tree_id}, ${n_kept} samples," +
        " sites=${sites_mode}${list_path ? " (${list_path})" : ''}" +
        "${maf_flag ? " (maf ${maf_flag}, geno ${geno_flag})" : ''}" +
        "${window_bp ? ", one site per ${window_bp} bp (seed ${window_seed}), no LD pruning" : ''}," +
        " ${replicates} bootstrap replicates over ${block_bp} bp blocks${params.c_reset}"

    def merged = channel.value(
        tuple(id, file("${geno.merged}.pgen"), file("${geno.merged}.psam"), file("${geno.merged}.pvar"))
    )

    // One site list, two consumers: the distance matrix and the bootstrap
    // resampler. A queue channel yields each item to a single reader, so the list
    // is collapsed to a value channel (re-readable) and combined twice. `.into` is
    // DSL1 only and does not resolve in this Nextflow version.
    def site_list = sites_mode == 'prune'
        ? merged.map { idv, pgen, psam, pvar -> tuple(file(geno.prune)) }
        : (sites_mode == 'list'
            ? merged.map { idv, pgen, psam, pvar -> tuple(list_path) }
            : select_tree_sites(
                merged.map { idv, pgen, psam, pvar -> tuple(tree_id, pgen, psam, pvar) },
                file(keep_iid), maf_flag, geno_flag, window_bp as Integer, window_seed as Integer,
            ).sites.map { idv, snplist -> tuple(snplist) })

    def site_value = site_list.first()

    def mibs = ibs_distance_popstruct(
        merged.combine(site_value)
            .map { idv, pgen, psam, pvar, sites -> tuple(tree_id, pgen, psam, pvar, sites) },
        file(keep_iid),
    )
    def main_tree = nj_tree_popstruct(mibs.mibs, "${tree_id}.nj", min_support)

    def boot_lists = bootstrap_site_lists(
        merged.combine(site_value)
            .map { idv, pgen, psam, pvar, sites -> tuple(tree_id, pvar, sites) },
        block_bp as Long, replicates as Integer, boot_seed as Integer,
    )
    def boot_trees = nj_bootstrap_tree(
        merged
            .combine(boot_lists.lists.flatten().map { snplist -> tuple(snplist) })
            .map { idv, pgen, psam, pvar, snplist ->
                tuple(tree_id, pgen, psam, pvar, file(keep_iid), snplist)
            },
    )
    def support = annotate_nj_support(tree_id, main_tree.nwk, boot_trees.nwk.collect(), min_support)

    // Tip colours come from the ADMIXTURE Q table when it exists; the tree must
    // still render when the ancestry stage has not been run, so fall back to a
    // sentinel rather than failing the parse.
    def q_candidate = params.popstruct_tree_component_q
        ? file(params.popstruct_tree_component_q)
        : file("${params.output_dir}/${params.job}/stats/${params.mod}/info/${id}.admixture.k${params.popstruct_tree_component_k ?: 8}.Q.tsv")
    def component_q
    if (q_candidate.exists()) {
        component_q = q_candidate
    } else {
        component_q = file("${workflow.workDir}/NO_Q")
        if (!component_q.exists()) {
            component_q.text = "no admixture q table"
        }
        log.warn "popstruct tree: ${q_candidate} not found; tips will be drawn grey"
    }

    plot_popstruct_tree(
        tree_id,
        support.tree,
        support.support,
        component_q,
        params.popstruct_tree_title ?: 'WAP neighbour-joining tree (IBS, 5 Mb block bootstrap)',
    )
}

/*
 * Cluster report from an existing ADMIXTURE K.
 *
 * Plot-only: it reads the published Q table, PCA eigenvec and NJ tree, derives
 * clusters (hard assignment + a confident/admixed split) and paints them onto
 * both figures. Nothing genotype-level is recomputed, so this can be pointed at
 * a different K and re-run in seconds.
 *
 * Launch: partial_router.nf --partial_task popstruct_clusters --mod popstruct_wap
 *         --popstruct_cluster_k 8
 */
workflow RUN_POPSTRUCT_CLUSTERS {
    main:
    if (!params.output_dir || !params.job || !params.mod) {
        error 'RUN_POPSTRUCT_CLUSTERS: --output_dir, --job and --mod are required.'
    }
    if (!params.src_dir) {
        error 'RUN_POPSTRUCT_CLUSTERS: --src_dir is required (Python package path).'
    }

    def id = popstructCohortId()
    def k = params.popstruct_cluster_k != null ? params.popstruct_cluster_k : 8
    def threshold = params.popstruct_cluster_confident != null ? params.popstruct_cluster_confident : 0.7
    def info = "${params.output_dir}/${params.job}/stats/${params.mod}/info"
    def proc = "${params.output_dir}/${params.job}/process/${params.mod}"
    // The cohort metadata table is cohort-level, not run-id-level: it is written
    // once by popstruct_meta as <cohort>.sample.popstruct.meta.tsv whatever
    // --popstruct_run_id says. Deriving it from the run id would look for
    // wap.sample.popstruct.allmaf.meta.tsv, which never exists.
    def cohort = params.popstruct_cohort ?: 'WAP'
    def meta_path = "${info}/${cohort.toString().toLowerCase()}.sample.popstruct.meta.tsv"

    def required = [
        "q"     : "${info}/${id}.admixture.k${k}.Q.tsv",
        "meta"  : meta_path,
        "vec"   : "${proc}/pca/${id}.pca.eigenvec",
        "val"   : "${proc}/pca/${id}.pca.eigenval",
        "tree"  : "${info}/${id}.nj.support.nwk",
    ]
    def missing = required.findAll { key, path -> !new File(path).exists() }.collect { key, path -> "${key}=${path}" }
    if (missing) {
        error """RUN_POPSTRUCT_CLUSTERS: missing prerequisite(s):
          ${missing.join('\n          ')}
          Run --partial_task popstruct_structure, popstruct_admixture and popstruct_tree first."""
    }

    log.info "${params.c_green}popstruct clusters: ${id} K=${k}," +
        " confident threshold max-Q >= ${threshold}${params.c_reset}"

    report_popstruct_clusters(
        id,
        file(required.q),
        file(required.meta),
        file(required.vec),
        file(required.val),
        file(required.tree),
        k as Integer,
        threshold as Double,
    )
}

/*
 * Composite panel: ancestry bars + dendrogram + annotation strips.
 *
 * Sansaloni et al. 2020 (Fig 1b) layout. Plot-only; reads the published K table,
 * cluster table, metadata and newick, so it can be pointed at another K for the
 * cost of one render.
 *
 * Launch: partial_router.nf --partial_task popstruct_composite --mod popstruct_wap
 *         --popstruct_cluster_k 3
 */
workflow RUN_POPSTRUCT_COMPOSITE {
    main:
    if (!params.output_dir || !params.job || !params.mod) {
        error 'RUN_POPSTRUCT_COMPOSITE: --output_dir, --job and --mod are required.'
    }
    if (!params.src_dir) {
        error 'RUN_POPSTRUCT_COMPOSITE: --src_dir is required (Python package path).'
    }

    def id = popstructCohortId()
    def k = params.popstruct_cluster_k != null ? params.popstruct_cluster_k : 3
    def cohort = params.popstruct_cohort ?: 'WAP'
    def meta_name = "${cohort.toString().toLowerCase()}.sample.popstruct.meta.tsv"
    def info = "${params.output_dir}/${params.job}/stats/${params.mod}/info"

    def required = [
        // Each input can be pointed at another mod's published table. This keeps
        // a tree built on one site set (e.g. the unpruned 5 M set) drawable with
        // the ancestry and cluster tables of the cohort's ADMIXTURE run, which was
        // computed on a different, much smaller site set.
        "q"      : params.popstruct_composite_q ?: "${info}/${id}.admixture.k${k}.Q.tsv",
        "clusters": params.popstruct_composite_clusters ?: "${info}/${id}.clusters.k${k}.tsv",
        "meta"   : params.popstruct_composite_meta ?: "${info}/${meta_name}",
        "tree"   : params.popstruct_composite_tree ?: "${info}/${id}.nj.support.nwk",
    ]
    def missing = required.findAll { key, path -> !new File(path).exists() }
        .collect { key, path -> "${key}=${path}" }
    if (missing) {
        error """RUN_POPSTRUCT_COMPOSITE: missing prerequisite(s):
          ${missing.join('\n          ')}
          Run popstruct_structure, popstruct_admixture, popstruct_tree and popstruct_clusters first."""
    }

    def fields = params.popstruct_composite_fields ?:
        'biological_status,area_coarse,evolution_classified,population'
    def area_fields = ['area', 'area_coarse']
    def requested_area = fields.toString().split(',').collect { it.trim() }
        .findAll { it in area_fields }
    def with_area = !requested_area.isEmpty()
    def area_table = "${params.src_dir}/resource/popstruct/area_classification.tsv"
    if (with_area && !new File(area_table).exists()) {
        log.warn "popstruct composite: ${area_table} missing; dropping the area row(s)"
        with_area = false
        fields = fields.toString().split(',').collect { it.trim() }
            .findAll { !(it in area_fields) }.join(',')
    }
    def with_map = params.popstruct_composite_map != null ? params.popstruct_composite_map : true
    def map_level = params.popstruct_composite_map_level ?: 'country'
    def resource_dir = "${params.src_dir}/resource/popstruct"

    // A map that cannot be drawn should not fail the whole panel, but it must not
    // be silent either: warn and skip the layer.
    def map_files = [:]
    if (with_map) {
        map_files = [
            centroids    : "${resource_dir}/geo_centroids.tsv",
            aliases      : "${resource_dir}/geo_aliases.tsv",
            polygons     : "${resource_dir}/ne_110m_admin_0_countries.geojson",
            // Natural Earth spells some countries differently from the germplasm
            // export; this table resolves those for land colouring.
            polygon_names: "${resource_dir}/ne_polygon_names.tsv",
            // Land colouring needs every basemap country, not just the cohort, so
            // the map has no neutral land.
            world_areas  : "${resource_dir}/world_area_classification.tsv",
        ]
        def absent = map_files.findAll { key, path -> !new File(path).exists() }
        if (absent) {
            log.warn "popstruct composite: map resources missing (${absent.values().join(', ')}); drawing without the map"
            with_map = false
        }
    }

    log.info "${params.c_green}popstruct composite: ${id} K=${k}," +
        " strips ${fields}${with_map ? ", map ${map_level}" : ', no map'}${params.c_reset}"

    report_popstruct_composite(
        id,
        file(required.q),
        file(required.clusters),
        file(required.meta),
        file(required.tree),
        with_map ? file(map_files.centroids) : file("${workflow.workDir}/NO_GEO"),
        with_map ? file(map_files.aliases) : file("${workflow.workDir}/NO_GEO"),
        with_map ? file(map_files.polygons) : file("${workflow.workDir}/NO_GEO"),
        with_map ? file(map_files.polygon_names) : file("${workflow.workDir}/NO_GEO"),
        with_map ? file(map_files.world_areas) : file("${workflow.workDir}/NO_GEO"),
        with_area ? file(area_table) : file("${workflow.workDir}/NO_AREA"),
        k as Integer,
        fields,
        (params.popstruct_composite_max_levels ?: 10) as Integer,
        (params.popstruct_composite_min_count ?: 5) as Integer,
        map_level,
        with_map as Boolean,
        with_area as Boolean,
        params.popstruct_composite_branch_scale ?: 'length',
        (params.popstruct_composite_tree_aspect ?: 0.5) as Double,
    )
}
