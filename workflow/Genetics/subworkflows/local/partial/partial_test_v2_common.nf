nextflow.enable.dsl=2

/*
 * test_v2_common: about 2 million random sites with MAF >= --test_v2_common_maf
 * drawn from a finished SNP release (default v2_filtered).
 *
 * Per chromosome, count sites that pass --maf, then keep an exact share with
 * plink2 --thin-count so the chromosome counts sum to --test_v2_common_target_n
 * (2_000_000). Merge to {A,B,D,Others}_test.plink2.
 *
 * Per subgenome, reuse mk_plink_basic_info, plink2_het_inbreeding,
 * variant_maf_stats and variant_mac_carrier_het_heatmap. The heatmap y-axis is
 * P(heterozygous | the sample carries the minor allele). The line is the
 * excess-het cutoff at the median plink2 --het F of that subgenome.
 *
 * Launch: partial_router.nf --partial_task test_v2_common
 *   --job test_plink --mod test_v2_common --het_source_mod test_v2_common
 *   --maf_plot_ranges 0.01,0.1,0.5
 */

include { mk_plink_basic_info; plink2_het_inbreeding } from '../../../modules/local/genotype/processor/processor_plink2.nf'
include { merge_subgenome_test_pfile } from '../../../modules/local/genotype/processor/processor_test.nf'
include { variant_maf_stats; variant_mac_carrier_het_heatmap } from '../../../modules/local/genotype/stats/stats_variant.nf'
include { getSubGenome } from '../../../modules/local/infra/infra_job_config.nf'

process count_v2_common_maf {
    tag "count MAF ${id}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus params.test_v2_common_threads
    memory '32.GB'
    maxForks params.test_v2_common_max_forks
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(id), path(pgen, stageAs: 'src/*'), path(psam, stageAs: 'src/*'), path(pvar, stageAs: 'src/*')

    output:
    tuple val(id), path("${id}.maf_count.tsv"), emit: count
    path "*.log", emit: logs

    script:
    def src = "src/${pgen.baseName}"
    """
    set -euo pipefail
    exec > ${id}.v2_common_count.log 2>&1

    set +e
    plink2 --pfile ${src} \\
        --maf ${params.test_v2_common_maf} \\
        --allow-extra-chr \\
        --make-just-pvar \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${id}.maf
    plink_status=\$?
    set -e
    export PLINK_STATUS="\$plink_status"

    python - <<'PY'
import os
import re
from pathlib import Path

status = int(os.environ.get("PLINK_STATUS", "1"))
log = Path("${id}.maf.log").read_text(encoding="utf-8", errors="replace")
remaining = [int(n) for n in re.findall(r"(\\d+) variants remaining after main filters", log)]
pvar = Path("${id}.maf.pvar")
if remaining:
    n_maf = remaining[-1]
elif "No variants remaining" in log:
    n_maf = 0
elif pvar.exists():
    with pvar.open(encoding="utf-8", errors="replace") as handle:
        n_maf = sum(1 for line in handle if line and not line.startswith("#"))
else:
    raise SystemExit(f"plink2 count failed (status {status})")
if status != 0 and n_maf > 0:
    raise SystemExit(f"plink2 count failed (status {status})")
Path("${id}.maf_count.tsv").write_text("id\\tn_maf\\n${id}\\t%d\\n" % n_maf)
print("${id}", n_maf)
PY
    rm -f ${id}.maf.pvar ${id}.maf.pvar.zst
    """
}

process v2_common_thin_plan {
    tag "v2 common thin plan"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '2.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/info", mode: 'copy', pattern: "*.tsv"

    input:
    path counts, stageAs: 'counts/*'

    output:
    path 'v2_common_thin.tsv', emit: plan

    script:
    """
    python - <<'PY'
import math
from pathlib import Path

target_n = int("${params.test_v2_common_target_n}")
rows = []
for path in sorted(Path("counts").glob("*.maf_count.tsv")):
    lines = [line for line in path.read_text(encoding="utf-8").splitlines() if line]
    chrom, n_text = lines[1].split("\\t")
    rows.append((chrom, int(n_text)))
total = sum(n for _chrom, n in rows)
if total <= 0:
    raise SystemExit("no sites passed the MAF filter")
target = total if total < target_n else target_n
raw = [n * target / total for _chrom, n in rows]
floors = [math.floor(value) for value in raw]
remainder = target - sum(floors)
order = sorted(range(len(rows)), key=lambda i: (-(raw[i] - floors[i]), -rows[i][1]))
keeps = floors[:]
for i in order[:remainder]:
    keeps[i] += 1
out = ["id\\tn_maf\\tn_keep"]
for (chrom, n_maf), n_keep in zip(rows, keeps):
    if n_keep > n_maf:
        raise SystemExit(f"{chrom} keep {n_keep} exceeds MAF sites {n_maf}")
    out.append(f"{chrom}\\t{n_maf}\\t{n_keep}")
Path("v2_common_thin.tsv").write_text("\\n".join(out) + "\\n")
print(f"MAF sites {total}; keeping {sum(keeps)} (target {target})")
PY
    """
}

process extract_v2_common_chr {
    tag "extract common ${id}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus params.test_v2_common_threads
    memory '32.GB'
    maxForks params.test_v2_common_max_forks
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
    exec > ${id}.v2_common_extract.log 2>&1

    # plink2 applies --thin-count before --maf, so a site kept at random can
    # then fail the frequency filter and leave the chromosome empty.
    # Write the MAF-passing IDs first, then thin that list.
    plink2 --pfile ${src} \\
        --maf ${params.test_v2_common_maf} \\
        --write-snplist \\
        --allow-extra-chr \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${id}.maf
    plink2 --pfile ${src} \\
        --extract ${id}.maf.snplist \\
        --thin-count ${n_keep} \\
        --seed ${params.ld_decay_random_seed} \\
        --allow-extra-chr \\
        --make-pgen \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${id}.plink2
    rm -f ${id}.maf.snplist
    """
}

workflow RUN_TEST_V2_COMMON {
    main:
    if (!params.output_dir || !params.job || !params.mod) {
        error 'RUN_TEST_V2_COMMON: params.output_dir, params.job and params.mod are required.'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'RUN_TEST_V2_COMMON: params.user_dir and params.src_dir are required.'
    }
    if (params.mod == params.test_v2_common_source_mod) {
        error "RUN_TEST_V2_COMMON: --mod must differ from the source mod ${params.test_v2_common_source_mod}."
    }
    if ((params.het_source_mod ?: '') != params.mod) {
        error "RUN_TEST_V2_COMMON: pass --het_source_mod ${params.mod} so per-subgenome F is published under process/${params.mod}/sample."
    }

    def source_dir = params.test_v2_common_source_dir ?:
        "${params.output_dir}/${params.job}/process/${params.test_v2_common_source_mod}"
    def pending = []
    (0..43).each { n ->
        def id = String.format('chr%03d', n)
        def pgen = file("${source_dir}/${id}.plink2.pgen")
        if (!pgen.exists()) {
            return
        }
        pending << tuple(
            id,
            pgen,
            file("${source_dir}/${id}.plink2.psam", checkIfExists: true),
            file("${source_dir}/${id}.plink2.pvar", checkIfExists: true),
        )
    }
    if (!pending) {
        error "RUN_TEST_V2_COMMON: no chrNNN.plink2.pgen under ${source_dir}"
    }
    log.info "${params.c_green}test_v2_common ${params.test_v2_common_source_mod} -> ${params.mod}: " +
        "${pending.size()} chromosomes, target ${params.test_v2_common_target_n} sites at MAF >= ${params.test_v2_common_maf}${params.c_reset}"

    def counted = count_v2_common_maf(channel.fromList(pending))
    def plan = v2_common_thin_plan(counted.count.map { id, tsv -> tsv }.collect())
    def keep_n = plan.plan
        .splitCsv(header: true, sep: '\t')
        .map { row -> tuple(row.id, row.n_keep.toLong()) }
    def extracted = extract_v2_common_chr(
        channel.fromList(pending).join(keep_n).filter { id, pgen, psam, pvar, n_keep -> n_keep > 0 }
    )
    def grouped = extracted.pfile.map { id, prefix, pgen, psam, pvar ->
        def n = Integer.parseInt(id.replaceFirst(/^chr/, '')).toString()
        def sg = getSubGenome(n)
        if (sg == 'ALL') {
            sg = 'Others'
        }
        tuple(sg, id, n, prefix, pgen, psam, pvar)
    }.groupTuple(by: 0)

    def merged = merge_subgenome_test_pfile(grouped)
    def basic = mk_plink_basic_info(merged.pfile)
    def het = plink2_het_inbreeding(merged.pfile)
    variant_maf_stats(basic.afreq)
    variant_mac_carrier_het_heatmap(basic.gcount.join(het.het, by: [0, 1]))
}
