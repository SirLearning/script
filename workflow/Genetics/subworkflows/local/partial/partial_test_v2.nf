nextflow.enable.dsl=2

/*
 * test_v2: 2,000,000 random sites from v2_filtered, with no MAF filter.
 *
 * Chromosome shares come from the published n_snp column, then plink2
 * --thin-count keeps that many sites (seed --ld_decay_random_seed). Merge to
 * {A,B,D,Others}_test.plink2. MAF windows and the carrier-het heatmap run on
 * this draw. The excess-het line uses the median F already estimated on
 * test_v2_common, not on this draw.
 *
 * Launch: partial_router.nf --partial_task test_v2
 *   --job test_plink --mod test_v2
 *   --maf_plot_ranges 0.01,0.1,0.5 --carrier_het_bin_width 0.01
 */

include { mk_plink_basic_info } from '../../../modules/local/genotype/processor/processor_plink2.nf'
include { merge_subgenome_test_pfile } from '../../../modules/local/genotype/processor/processor_test.nf'
include { variant_maf_stats; variant_mac_carrier_het_heatmap; variant_mac_het_drop_curves } from '../../../modules/local/genotype/stats/stats_variant.nf'
include { getSubGenome } from '../../../modules/local/infra/infra_job_config.nf'

process test_v2_thin_plan {
    tag "test_v2 thin plan"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '2.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/info", mode: 'copy', pattern: "*.tsv"

    input:
    path counts, stageAs: 'counts/*'

    output:
    path 'v2_thin.tsv', emit: plan

    script:
    """
    python - <<'PY'
import math
from pathlib import Path

target_n = int("${params.test_v2_target_n}")
rows = []
for path in sorted(Path("counts").glob("*.f3_filter.counts.tsv")):
    lines = [line for line in path.read_text(encoding="utf-8").splitlines() if line]
    header = lines[0].split("\\t")
    fields = lines[1].split("\\t")
    n_sites = int(fields[header.index("n_snp")] or 0)
    rows.append((fields[0], n_sites))
total = sum(n for _chrom, n in rows)
if total <= 0:
    raise SystemExit("v2_filtered n_snp sum is 0")
target = total if total < target_n else target_n
raw = [n * target / total for _chrom, n in rows]
floors = [math.floor(value) for value in raw]
remainder = target - sum(floors)
order = sorted(range(len(rows)), key=lambda i: (-(raw[i] - floors[i]), -rows[i][1]))
keeps = floors[:]
for i in order[:remainder]:
    keeps[i] += 1
out = ["id\\tn_sites\\tn_keep"]
for (chrom, n_sites), n_keep in zip(rows, keeps):
    if n_keep > n_sites:
        raise SystemExit(f"{chrom} keep {n_keep} exceeds {n_sites} sites")
    out.append(f"{chrom}\\t{n_sites}\\t{n_keep}")
Path("v2_thin.tsv").write_text("\\n".join(out) + "\\n")
print(f"v2_filtered sites {total}; keeping {sum(keeps)} (target {target})")
PY
    """
}

process extract_test_v2_chr {
    tag "extract test_v2 ${id}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus params.test_v2_threads
    memory '32.GB'
    maxForks params.test_v2_max_forks
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/chr", mode: 'copy', overwrite: true, pattern: "*.{pgen,psam,pvar}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(id), path(pgen, stageAs: 'src/*'), path(psam, stageAs: 'src/*'), path(pvar, stageAs: 'src/*'), val(n_keep)

    output:
    tuple val(id), val("${id}.plink2"), path("${id}.plink2.pgen"), path("${id}.plink2.psam"), path("${id}.plink2.pvar"), emit: pfile
    path "*.log", emit: logs

    script:
    def src = "src/${pgen.baseName}"
    """
    set -euo pipefail
    exec > ${id}.v2_extract.log 2>&1

    plink2 --pfile ${src} \\
        --thin-count ${n_keep} \\
        --seed ${params.ld_decay_random_seed} \\
        --allow-extra-chr \\
        --make-pgen \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${id}.plink2
    """
}

workflow RUN_TEST_V2 {
    main:
    if (!params.output_dir || !params.job || !params.mod) {
        error 'RUN_TEST_V2: params.output_dir, params.job and params.mod are required.'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'RUN_TEST_V2: params.user_dir and params.src_dir are required.'
    }
    if (params.mod == params.test_v2_draw_source_mod) {
        error "RUN_TEST_V2: --mod must differ from the source mod ${params.test_v2_draw_source_mod}."
    }

    def source_dir = params.test_v2_draw_source_dir ?:
        "${params.output_dir}/${params.job}/process/${params.test_v2_draw_source_mod}"
    def f_dir = params.test_v2_f_dir ?:
        "${params.output_dir}/${params.job}/process/test_v2_common/sample"
    def pending = []
    def count_files = []
    (0..44).each { n ->
        def id = String.format('chr%03d', n)
        def counts = file("${source_dir}/variant/${id}.f3_filter.counts.tsv")
        def pgen = file("${source_dir}/${id}.plink2.pgen")
        if (!counts.exists() || !pgen.exists()) {
            return
        }
        count_files << counts
        pending << tuple(
            id,
            pgen,
            file("${source_dir}/${id}.plink2.psam", checkIfExists: true),
            file("${source_dir}/${id}.plink2.pvar", checkIfExists: true),
        )
    }
    if (!pending) {
        error "RUN_TEST_V2: no chrNNN.plink2.pgen with counts under ${source_dir}"
    }
    log.info "${params.c_green}test_v2 draw ${params.test_v2_draw_source_mod} -> ${params.mod}: " +
        "${pending.size()} chromosomes, target ${params.test_v2_target_n} sites, no MAF filter. " +
        "Excess-het line uses F from ${f_dir}${params.c_reset}"

    def plan = test_v2_thin_plan(channel.fromList(count_files).collect())
    def keep_n = plan.plan
        .splitCsv(header: true, sep: '\t')
        .map { row -> tuple(row.id, row.n_keep.toLong()) }
    def extracted = extract_test_v2_chr(
        channel.fromList(pending).join(keep_n).filter { id, pgen, psam, pvar, n_keep -> n_keep > 0 }
    )
    def grouped = extracted.pfile.map { id, prefix, pgen, psam, pvar ->
        def chrom = Integer.parseInt(id.replaceFirst(/^chr/, '')).toString()
        def sg = getSubGenome(chrom)
        if (sg == 'ALL') {
            sg = 'Others'
        }
        tuple(sg, id, chrom, prefix, pgen, psam, pvar)
    }.groupTuple(by: 0)

    def merged = merge_subgenome_test_pfile(grouped)
    def basic = mk_plink_basic_info(merged.pfile)
    variant_maf_stats(basic.afreq)
    variant_mac_carrier_het_heatmap(
        basic.gcount.map { id, chr, gcount ->
            tuple(id, chr, gcount, file("${f_dir}/${id}.info.het", checkIfExists: true))
        }
    )
}

workflow RUN_TEST_V2_CARRIER_HET {
    main:
    if (!params.output_dir || !params.job || !params.mod) {
        error 'RUN_TEST_V2_CARRIER_HET: params.output_dir, params.job and params.mod are required.'
    }
    def variant_dir = "${params.output_dir}/${params.job}/process/${params.mod}/variant"
    def f_dir = params.test_v2_f_dir ?:
        "${params.output_dir}/${params.job}/process/test_v2_common/sample"
    def jobs = []
    ['A', 'B', 'D', 'Others'].each { sg ->
        jobs << tuple(
            sg,
            "sub_${sg}",
            file("${variant_dir}/${sg}.info.gcount", checkIfExists: true),
            file("${f_dir}/${sg}.info.het", checkIfExists: true),
        )
    }
    log.info "${params.c_green}Redraw carrier-het, H-count and MAF-het heatmaps for ${params.mod} " +
        "at F=${params.carrier_het_fs ?: params.carrier_het_f}, P=${params.carrier_het_alphas ?: params.mac_het_retain_alpha}, " +
        "bin ${params.carrier_het_bin_width}${params.c_reset}"
    variant_mac_carrier_het_heatmap(channel.fromList(jobs))
}

workflow RUN_TEST_V2_DROP_CURVES {
    main:
    if (!params.output_dir || !params.job || !params.mod) {
        error 'RUN_TEST_V2_DROP_CURVES: params.output_dir, params.job and params.mod are required.'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'RUN_TEST_V2_DROP_CURVES: params.user_dir and params.src_dir are required.'
    }
    def variant_dir = "${params.output_dir}/${params.job}/process/${params.mod}/variant"
    log.info "${params.c_green}Drop-share curves versus F (P<${params.mac_het_retain_alpha}) " +
        "and versus P at F=${params.mac_het_drop_f_panel ?: 0.95} on the published " +
        "${params.mod} gcount tables${params.c_reset}"
    variant_mac_het_drop_curves(
        channel.fromPath("${variant_dir}/{A,B,D,Others}.info.gcount", checkIfExists: true).collect()
    )
}
