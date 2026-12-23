#!/usr/bin/env nextflow
/*
 * Rebuild two WAP test sets after an all-sample filter of main_raw.
 *
 * Each chromosome is one plink2 read of main_raw. The panel keep-list (MAC >= 5,
 * PopDep keep80, excess-het P > 1e-6) is a temp file in that task, not a
 * published pgen. The same command then keeps WAP and requires MAC >= 1:
 *   test_wap_f3_exon            exon BED, A/B/D, no --thin
 *   test_wap_f3_common_refchr   --maf 0.01, --thin test_wap_common_thin_rate,
 *                               then recode onto linear chromosomes
 * Also writes mean and year+replicate BLUE for plant height and days to heading.
 *
 * Panel F is recomputed first (chr002/chr004/chr006/chr000) and published
 * under process/v1_filtered/sample. Per-chromosome pass counts go to
 * process/v1_filtered/variant.
 *
 * Does not publish into test_wap_exon or test_wap_common_refchr.
 */

nextflow.enable.dsl=2

include { gff_feature_bed } from '../../modules/local/genotype/processor/processor_test.nf'
include { estimate_f_panel; panelFChromosomes } from './wap_f3_f_panel.nf'

params.job = 'test_plink'
params.mod = 'test_wap_f3_exon'
params.main_raw_dir = '/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/main_raw'
params.popdep_keep80_dir = '/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_popdep/keep80'
params.wap_keep = '/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/test_wap/test_wap.keep'
params.panel_mod = 'v1_filtered'
params.exon_mod = 'test_wap_f3_exon'
params.common_mod = 'test_wap_f3_common_refchr'
params.pheno_mod = 'wap_f3_pheno'
params.height_plot = '/data/home/tusr1/01projects/vmap4/00data/13phenotype/wap_plant_height.plot.tsv'
params.heading_plot = '/data/home/tusr1/01projects/vmap4/00data/13phenotype/wap_days_to_heading.plot.tsv'
params.common_maf = 0.01

def subgenomeOf(n) {
    def a = [1, 2, 7, 8, 13, 14, 19, 20, 25, 26, 31, 32, 37, 38]
    def b = [3, 4, 9, 10, 15, 16, 21, 22, 27, 28, 33, 34, 39, 40]
    def d = [5, 6, 11, 12, 17, 18, 23, 24, 29, 30, 35, 36, 41, 42]
    if (a.contains(n)) return 'A'
    if (b.contains(n)) return 'B'
    if (d.contains(n)) return 'D'
    return 'Others'
}

process sum_panel_counts {
    tag "panel count sum"
    publishDir "${params.output_dir}/${params.job}/process/${params.panel_mod}/variant", mode: 'copy', pattern: "*.tsv"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '4.GB'
    errorStrategy 'terminate'

    input:
    path counts

    output:
    path "panel.counts.tsv", emit: counts

    script:
    """
    python - <<'PY'
import pandas as pd
from pathlib import Path
frames = [pd.read_csv(path, sep="\\t") for path in sorted(Path(".").glob("*.counts.tsv"))]
all_rows = pd.concat(frames, ignore_index=True)
totals = {col: all_rows[col].sum() for col in ("n_rows", "n_bad_info", "n_mac", "n_mac_popdep", "n_pass", "n_exon")}
totals["chromosome"] = "ALL"
per = all_rows.copy()
per.insert(0, "chromosome", [path.name.replace(".counts.tsv", "") for path in sorted(Path(".").glob("*.counts.tsv"))])
out = pd.concat([per, pd.DataFrame([totals])], ignore_index=True)
out.to_csv("panel.counts.tsv", sep="\\t", index=False)
print(totals)
PY
    """
}

process extract_f3_chr {
    tag "f3 extract: ${id}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '64.GB'
    maxForks 8
    errorStrategy 'terminate'

    input:
    path keep_file
    path exon_bed
    tuple val(sg), val(id), val(chr), path(pvar), path(popdep_bed), path(pgen), path(psam), path(f_panel)

    output:
    tuple val(id), val(chr), val("${id}.exon"), path("${id}.exon.pgen"), path("${id}.exon.psam"), path("${id}.exon.pvar"), optional: true, emit: exon
    tuple val(id), val(chr), val("${id}.common"), path("${id}.common.pgen"), path("${id}.common.psam"), path("${id}.common.pvar"), optional: true, emit: common
    path "${id}.counts.tsv", emit: counts

    script:
    """
    set -euo pipefail
    exec > ${id}.f3_extract.log 2>&1

    python - <<'PY'
import sys
sys.path.insert(0, "${params.src_dir}/python")
from genetics.genomics.variant.panel_site_filter import filter_pvar_panel
f_panel = float(open("${f_panel}", encoding="utf-8").read().strip())
filter_pvar_panel(
    "${pvar}",
    "${popdep_bed}",
    f_panel=f_panel,
    output_ids="${id}.pass.ids",
    output_counts="${id}.counts.tsv",
    output_exon_ids="${id}.exon.ids",
    exon_bed_path="${exon_bed}",
    chrom="${chr}",
    min_mac=5,
    alpha=1e-6,
)
PY

    extract_one() {
        local ids="\$1" out="\$2" thin="\$3" extra="\$4"
        if [ ! -s "\$ids" ]; then
            echo "no sites for \$out"
            return 0
        fi
        set +e
        local thin_flag=""
        if [ -n "\$thin" ]; then
            thin_flag="--thin \$thin --seed ${params.ld_decay_random_seed}"
        fi
        plink2 --pfile ${pgen.baseName} \\
            --keep ${keep_file} \\
            --extract "\$ids" \\
            --mac 1 \\
            \$extra \\
            \$thin_flag \\
            --allow-extra-chr \\
            --make-pgen \\
            --threads ${task.cpus} \\
            --out "\$out"
        local status=\$?
        set -e
        if [ "\$status" -ne 0 ]; then
            if grep -q "No variants remaining" "\$out.log"; then
                rm -f "\$out.pgen" "\$out.psam" "\$out.pvar"
                echo "no variants remaining for \$out"
                return 0
            fi
            exit "\$status"
        fi
    }

    chr_n=${chr}
    if [ "\$chr_n" -ge 1 ] && [ "\$chr_n" -le 42 ]; then
        extract_one ${id}.exon.ids ${id}.exon "" ""
    fi
    extract_one ${id}.pass.ids ${id}.common ${params.test_wap_common_thin_rate} "--maf ${params.common_maf}"
    """
}

process merge_into_mod {
    tag "merge ${publish_mod}: ${subgenome}"
    publishDir "${params.output_dir}/${params.job}/process/${publish_mod}", mode: 'copy', pattern: "*.{pgen,psam,pvar,bed,bim,fam}"
    publishDir "${params.output_dir}/${params.job}/process/${publish_mod}/logs", mode: 'copy', pattern: "*.log"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '64.GB'
    maxForks 2
    errorStrategy 'terminate'

    input:
    tuple val(publish_mod), val(subgenome), val(ids), val(chrs), val(prefixes), path(pgens), path(psams), path(pvars)

    output:
    tuple val(publish_mod), val(subgenome), val("sub_${subgenome}"), val("${subgenome}_test.plink2"), path("${subgenome}_test.plink2.pgen"), path("${subgenome}_test.plink2.psam"), path("${subgenome}_test.plink2.pvar"), emit: pfile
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
    exec > merge.${publish_mod}.${subgenome}.log 2>&1
    ${merge_block}
    plink2 --pfile ${subgenome}_test.plink2 \\
        --make-bed \\
        --threads ${task.cpus} \\
        --out ${subgenome}_test.plink
    """
}

process recode_common_refchr {
    tag "refchr: ${id}"
    publishDir "${params.output_dir}/${params.job}/process/${params.common_mod}", mode: 'copy', pattern: "*.{pgen,psam,pvar,bed,bim,fam}"
    publishDir "${params.output_dir}/${params.job}/process/${params.common_mod}/logs", mode: 'copy', pattern: "*.log"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '64.GB'
    maxForks 2
    errorStrategy 'terminate'

    input:
    tuple val(id), val(chr), val(prefix), path(pgen), path(psam), path(pvar)

    output:
    tuple val(id), val(chr), val("${id}_test.plink2"), path("${id}_test.plink2.pgen"), path("${id}_test.plink2.psam"), path("${id}_test.plink2.pvar"), emit: pfile
    path "*.log", emit: logs

    script:
    """
    set -euo pipefail
    exec > recode_refchr.${id}.log 2>&1

    python - <<'PY'
import sys
sys.path.insert(0, "${params.src_dir}/python")
from genetics.genomics.variant.ld_along_chr import write_all_ref_merge_update_maps
write_all_ref_merge_update_maps("${pvar}", "update.chr", "update.map")
PY

    if [ -s update.chr ]; then
        plink2 --pfile ${prefix} \\
            --allow-extra-chr \\
            --update-chr update.chr \\
            --update-map update.map \\
            --sort-vars \\
            --make-pgen \\
            --threads ${task.cpus} \\
            --out recoded
    else
        plink2 --pfile ${prefix} \\
            --allow-extra-chr \\
            --make-pgen \\
            --threads ${task.cpus} \\
            --out recoded
    fi
    mv recoded.pgen ${id}_test.plink2.pgen
    mv recoded.psam ${id}_test.plink2.psam
    mv recoded.pvar ${id}_test.plink2.pvar
    plink2 --pfile ${id}_test.plink2 \\
        --allow-extra-chr \\
        --make-bed \\
        --threads ${task.cpus} \\
        --out ${id}_test.plink
    """
}

process exon_wap_afreq {
    tag "exon afreq: ${id}"
    publishDir "${params.output_dir}/${params.job}/process/${params.exon_mod}/variant", mode: 'copy', pattern: "*.afreq"
    publishDir "${params.output_dir}/${params.job}/process/${params.exon_mod}/logs", mode: 'copy', pattern: "*.log"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '64.GB'
    maxForks 3
    errorStrategy 'terminate'

    input:
    path keep_file
    tuple val(id), val(chr), val(prefix), path(pgen), path(psam), path(pvar)

    output:
    tuple val(id), path("${id}.assoc.afreq"), path("${id}.wgs_core.afreq"), emit: afreq
    path "*.log", emit: logs

    script:
    // The exon pfile is already the WAP extract, so both cohort files are the
    // WAP frequency. variant_sets still expects the pair of names.
    """
    set -euo pipefail
    exec > ${id}.exon_afreq.log 2>&1
    plink2 --pfile ${prefix} \\
        --keep ${keep_file} \\
        --allow-extra-chr \\
        --freq \\
        --threads ${task.cpus} \\
        --out ${id}.assoc
    cp ${id}.assoc.afreq ${id}.wgs_core.afreq
    """
}

process write_mean_blue_pheno {
    tag "mean and BLUE"
    publishDir "${params.output_dir}/${params.job}/process/${params.pheno_mod}/phenotype", mode: 'copy', pattern: "*.pheno.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.pheno_mod}/thresholds", mode: 'copy', pattern: "*.th.tsv"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8.GB'
    errorStrategy 'terminate'

    input:
    path height_plot
    path heading_plot

    output:
    path "wap_f3.pheno.tsv", emit: pheno
    path "wap_f3.pheno.th.tsv", emit: thresholds

    script:
    """
    python - <<'PY'
import sys
sys.path.insert(0, "${params.src_dir}/python")
from genetics.phenotype.blue import write_mean_and_blue_pheno
write_mean_and_blue_pheno(
    ["${height_plot}", "${heading_plot}"],
    "wap_f3.pheno.tsv",
    "wap_f3.pheno.th.tsv",
)
PY
    """
}

workflow {
    if (!params.output_dir || !params.user_dir || !params.src_dir) {
        error 'wap_f3_panel_extract: --output_dir, --user_dir and --src_dir are required.'
    }
    def keep = file(params.wap_keep, checkIfExists: true)
    def gff = file(params.test_wap_exon_gff ?: params.ref_v1_gff, checkIfExists: true)
    // base.config sets main_raw_dir = null, and that config value wins over a script default.
    def main_raw = params.main_raw_dir ?: '/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/main_raw'
    def popdep80 = params.popdep_keep80_dir ?: '/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_popdep/keep80'

    ch_f = estimate_f_panel(
        Channel.fromList(panelFChromosomes().collect { sg, n ->
            def id = String.format('chr%03d', n)
            def prefix = "${main_raw}/${id}.plink2"
            tuple(
                sg,
                id,
                file("${prefix}.pgen", checkIfExists: true),
                file("${prefix}.psam", checkIfExists: true),
                file("${prefix}.pvar", checkIfExists: true),
            )
        })
    ).f

    write_mean_blue_pheno(
        file(params.height_plot, checkIfExists: true),
        file(params.heading_plot, checkIfExists: true),
    )
    bed = gff_feature_bed(gff)

    ch_src = Channel
        .from(0..44)
        .map { n ->
            def id = String.format('chr%03d', n)
            def prefix = "${main_raw}/${id}.plink2"
            tuple(
                subgenomeOf(n),
                id,
                n.toString(),
                file("${prefix}.pvar", checkIfExists: true),
                file("${popdep80}/${id}.popdep.cv_reliable.keep80.bed.gz", checkIfExists: true),
                file("${prefix}.pgen", checkIfExists: true),
                file("${prefix}.psam", checkIfExists: true),
            )
        }
    extracted = extract_f3_chr(keep, bed.bed, ch_src.combine(ch_f, by: 0))
    sum_panel_counts(extracted.counts.collect())
    ch_exon = extracted.exon
    ch_common = extracted.common

    ch_merged = merge_into_mod(
        ch_exon
            .map { id, chr, prefix, pgen, psam, pvar ->
                tuple(params.exon_mod, subgenomeOf(chr.toInteger()), id, chr, prefix, pgen, psam, pvar)
            }
            .mix(
                ch_common.map { id, chr, prefix, pgen, psam, pvar ->
                    tuple(params.common_mod, subgenomeOf(chr.toInteger()), id, chr, prefix, pgen, psam, pvar)
                }
            )
            .groupTuple(by: [0, 1])
            .map { publish_mod, sg, ids, chrs, prefixes, pgens, psams, pvars ->
                tuple(publish_mod, sg, ids, chrs, prefixes, pgens, psams, pvars)
            }
    ).pfile
    ch_merged
        .branch { publish_mod, _sg, _chr, _prefix, _pgen, _psam, _pvar ->
            exon: publish_mod == params.exon_mod
            common: publish_mod == params.common_mod
        }
        .set { merged }

    exon_wap_afreq(
        keep,
        merged.exon.map { _mod, sg, chr, prefix, pgen, psam, pvar ->
            tuple(sg, chr, prefix, pgen, psam, pvar)
        }
    )
    recode_common_refchr(
        merged.common.map { _mod, sg, chr, prefix, pgen, psam, pvar ->
            tuple(sg, chr, prefix, pgen, psam, pvar)
        }
    )
}
