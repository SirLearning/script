nextflow.enable.dsl=2

process filter_sample_plink {
    tag "plink sample filter ${id}"
    publishDir "${params.output_dir}/${params.job}/process/logs", mode: 'copy', pattern: "*.log"
    publishDir "${params.output_dir}/${params.job}/process/filters", mode: 'copy', pattern: "*.{id}"

    input:
    tuple val(id), val(chr), path(prefix), path(pgen), path(psam), path(pvar)
    tuple val(id2), val(chr2), val(mind_th), path(dedup_id)

    output:
    tuple val(id), val(chr), val("${id}.filter.s"), path("${id}.filter.s.id"), emit: filter_s
    tuple val(id), val(chr), path("*.log"), emit: log

    script:
    """
    set -euo pipefail
    exec > plink_sample_filter.${chr}.log 2>&1

    echo "Filtering PLINK samples..."
    echo "Threshold: duplicate germplasm samples, F_MISSING<=${mind_th}"

    prefix_out="${id}.filter.s"

    plink2 --pfile ${prefix} \\
        --mind ${mind_th} \\
        --remove ${dedup_id} \\
        --threads ${task.cpus} \\
        --out "\${prefix_out}"
    
    if [ -f "\${prefix_out}.mindrem.id" ]; then
        cat "\${prefix_out}.mindrem.id" > "\${prefix_out}.id"
    fi

    cat ${dedup_id} >> "\${prefix_out}.id"

    echo "PLINK sample filtering completed for ${id}."
    """
}

process filter_sample_after_variant_plink {
    tag "plink sample filter after variant ${id}"
    publishDir "${params.output_dir}/${params.job}/process/logs", mode: 'copy', pattern: "*.log"
    publishDir "${params.output_dir}/${params.job}/process/filters", mode: 'copy', pattern: "*.{id}"

    input:
    tuple val(id), val(chr), path(prefix), path(pgen), path(psam), path(pvar)
    tuple val(id2), val(chr2), val(filter_v_prefix), path(filter_in), path(filter_out)
    tuple val(mind_th), path(dedup_id)

    output:
    tuple val(id), val(chr), val("${id}.filter.v.s"), path("${id}.filter.v.s.id"), emit: filter_v_s
    tuple val(id), val(chr), path("*.log"), emit: log

    script:
    """
    set -euo pipefail
    exec > plink_sample_filter_after_variant.${chr}.log 2>&1

    echo "Filtering PLINK samples after variant filtering..."
    echo "Removing samples in ${filter_v_prefix}"

    prefix_out="${id}.filter.v.s"

    plink2 --pfile ${prefix} \\
        --mind ${mind_th} \\
        --remove ${dedup_id} \\
        --extract ${filter_in} \\
        --threads ${task.cpus} \\
        --out "\${prefix_out}"

    if [ -f "\${prefix_out}.mindrem.id" ]; then
        cat "\${prefix_out}.mindrem.id" > "\${prefix_out}.id"
    fi

    cat ${dedup_id} >> "\${prefix_out}.id"

    echo "PLINK sample filtering after variant filtering completed for ${chr}."
    """
}

process filter_variant_plink {
    tag "plink filter ${id}"
    publishDir "${params.output_dir}/${params.job}/process/logs", mode: 'copy', pattern: "*.log"
    publishDir "${params.output_dir}/${params.job}/process/filters", mode: 'copy', pattern: "*.{in,out}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    label 'cpus_32'

    input:
    tuple val(maf_th), val(mac_th), val(geno_th), val(ld_th)
    tuple val(id), val(chr), val(prefix), path(pgen), path(psam), path(pvar)

    output:
    tuple val(id), val(chr), val("${id}.filter.v"), path("${id}.filter.v.in"), path("${id}.filter.v.out"), emit: filter_v
    tuple val(id), val(chr), path("*.log"), emit: log

    script:
    """
    set -euo pipefail
    exec > ${chr}.plink_filter.log 2>&1

    echo "Filtering PLINK files..."
    echo "Thresholds: MAF>=${maf_th}, MAC>=${mac_th}, F_GENO>=${geno_th}, LD r2<=${ld_th}"

    prefix_out="${id}.filter.v"

    plink2 --pfile ${prefix} \\
        --maf ${maf_th} \\
        --mac ${mac_th} \\
        --geno ${geno_th} \\
        --indep-pairwise 50 5 ${ld_th} \\
        --threads ${task.cpus} \\
        --out "\${prefix_out}"

    cp "\${prefix_out}.prune.in" "\${prefix_out}.in"
    cp "\${prefix_out}.prune.out" "\${prefix_out}.out"

    echo "PLINK filtering completed for ${chr}."
    """
}

process filter_variant_after_sample_plink {
    tag "plink var filter after sample ${id}"
    publishDir "${params.output_dir}/${params.job}/process/logs", mode: 'copy', pattern: "*.log"
    publishDir "${params.output_dir}/${params.job}/process/filters", mode: 'copy', pattern: "*.{in,out}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    label 'cpus_32'

    input:
    tuple val(maf_th), val(mac_th), val(geno_th), val(ld_th)
    tuple val(id), val(chr), val(prefix), path(pgen), path(psam), path(pvar)
    tuple val(id2), val(chr2), val(filter_s_prefix), path(filter_id)

    output:
    tuple val(id), val(chr), val("${id}.filter.s.v"), path("${id}.filter.s.v.in"), path("${id}.filter.s.v.out"), emit: filter_s_v
    tuple val(id), val(chr), path("*.log"), emit: log

    script:
    """
    set -euo pipefail
    exec > ${chr}.plink_var_filter_after_sample.log 2>&1

    echo "Filtering PLINK variants after sample filtering..."
    echo "Thresholds: remove samples in ${filter_s_prefix}, MAF>=${maf_th}, MAC>=${mac_th}, F_GENO>=${geno_th}, LD r2<=${ld_th}"

    prefix_out="${id}.filter.s.v"

    plink2 --pfile ${prefix} \\
        --remove ${filter_id} \\
        --maf ${maf_th} \\
        --mac ${mac_th} \\
        --geno ${geno_th} \\
        --indep-pairwise 50 5 ${ld_th} \\
        --threads ${task.cpus} \\
        --out "\${prefix_out}"

    cp "\${prefix_out}.prune.in" "\${prefix_out}.in"
    cp "\${prefix_out}.prune.out" "\${prefix_out}.out"

    echo "PLINK variant filtering after sample filtering completed for ${chr}."
    """
}

// v0 is rigid threshold filtering
process filter_vcf_v0_vcftools {
    tag "${id}" ? "vcftools filter ${id}" : 'vcftools filter'
    publishDir "${params.output_dir}/${params.job}/process", mode: 'copy'

    input:
    tuple val(id), val(chr), path(vcf)

    output:
    tuple val(id), val(chr), val("${id}.vcftools.flt.v0"), path("${id}.vcftools.flt.v0.vcf"), emit: vcf

    script:
    """
    set -euo pipefail
    exec > vcftools_filter.${chr}.log 2>&1

    in="${vcf}"
    out="${id}.vcftools.flt.v0"

    echo "Filtering VCF with vcftools... Thresholds are:"
    echo "removing indels"
    echo "MAF>=${params.maf}, MAC>=${params.mac}"
    echo "F_MISSING<=${params.max_missing}"
    echo "Min alleles: ${params.min_alleles}, Max alleles: ${params.max_alleles}"

    echo "run with vcftools..."
    vcftools --gzvcf \${in} \\
        --max-missing ${params.max_missing} \\
        --remove-indels \\
        --maf ${params.maf} \\
        --min-alleles ${params.min_alleles} \\
        --max-alleles ${params.max_alleles} \\
        --mac ${params.mac} \\
        --recode \\
        --recode-INFO-all \\
        --out "\${out}"

    echo "VCF filtering completed for ${chr}."
    mv "\${out}.recode.vcf" "\${out}.vcf"
    echo "Filtered and recoded VCF saved to \${out}.vcf"
    """
}

process filter_vcf_v0_bcftools {
    tag "${id}" ? "bcftools filter ${id}" : 'bcftools filter'
    publishDir "${params.output_dir}/${params.job}/process", mode: 'copy'

    input:
    tuple val(id), val(chr), path(vcf)

    output:
    tuple val(id), val(chr), val("${id}.bcftools.flt.v0"), path("${id}.bcftools.flt.v0.vcf"), emit: vcf

    script:
    """
    set -euo pipefail
    exec > bcftools_filter.${chr}.log 2>&1

    in="${vcf}"
    out="${id}.bcftools.flt.v0"

    echo "Filtering VCF with bcftools..."
    echo "thresholds: MAF>=${params.maf}, MAC>=${params.mac}, F_MISSING<=${params.max_missing}"

    echo "run with bcftools..."
    bcftools view \\
        -m2 -M2 -v snps \\
        -i 'MAF>=${params.maf} && AC>=${params.mac} && F_MISSING<=${params.max_missing}' \\
        -o ${id}.bcftools.flt.v0.vcf \\
        ${vcf}
    
    echo "VCF filtering completed for ${chr}."
    echo "Filtered VCF saved to ${id}.bcftools.flt.v0.vcf"
    """
}

/*
 * Release filter (partial_task release_filter). Inputs are merged-sample scan3
 * pfiles whose columns are the merged taxa of final.{A,B,D,ALL}.taxaMergeMap.txt.
 */

process release_sample_keep {
    tag "release sample keep: ${params.mod}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '8.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sample", mode: 'copy', pattern: "*.{keep,tsv}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    val merge_map_dir
    path taxonomy

    output:
    path("*.keep"), emit: keep
    path("*.sample_filter.tsv"), emit: tables
    path("all.sample_filter.steps.tsv"), emit: steps
    path("all.sample_filter.kept_composition.tsv"), emit: composition
    path("release_sample_keep.log"), emit: log

    script:
    def exclude = (params.release_filter_exclude ?: '').toString()
    """
    #!/usr/bin/env python
    import logging
    import sys

    sys.stdout = open("release_sample_keep.log", "w", buffering=1)
    sys.stderr = sys.stdout
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.sample.release_sample_filter import (
        build_sample_filter_tables,
        write_sample_filter_outputs,
    )

    tables = build_sample_filter_tables(
        "${merge_map_dir}",
        "${taxonomy}",
        min_depth=float("${params.release_filter_min_depth}"),
        exclude=tuple(name for name in "${exclude}".split(",") if name),
    )
    write_sample_filter_outputs(tables, ".")
    """
}

process release_f_panel {
    tag "release F: ${sg}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '64.GB'
    maxForks 4
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sample", mode: 'copy', pattern: "*.{f_panel.txt,het}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(sg), val(id), path(pgen), path(psam), path(pvar), path(keep)

    output:
    tuple val(sg), path("${sg}.f_panel.txt"), emit: f
    path("${sg}.het"), emit: het
    path("*.log"), emit: logs

    script:
    // Same recipe as the earlier all-sample panel F (MAF >= 0.05, MAC >= 5,
    // 2% thin, seed 42), restricted to the kept samples.
    """
    set -euo pipefail
    plink2 --pfile ${pgen.baseName} \\
        --keep ${keep} \\
        --maf 0.05 \\
        --mac 5 \\
        --thin 0.02 \\
        --seed 42 \\
        --het \\
        --allow-extra-chr \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${sg}.f_panel_het
    mv ${sg}.f_panel_het.het ${sg}.het

    python - <<'PY'
import sys
sys.path.insert(0, "${params.src_dir}/python")
from genetics.genomics.variant.mac_het_excess import load_median_inbreeding_from_het
f_panel = load_median_inbreeding_from_het("${sg}.het")
with open("${sg}.f_panel.txt", "w", encoding="utf-8") as handle:
    handle.write(f"{f_panel}\\n")
print(f"${sg} ${id} F_panel={f_panel}")
PY
    """
}

process release_site_filter_chr {
    tag "release f3: ${id}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '64.GB'
    maxForks params.release_filter_max_forks
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}",
        mode: params.release_filter_publish_mode,
        overwrite: false,
        pattern: "*.{pgen,psam,pvar,bed,bim,fam}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/variant", mode: 'copy', pattern: "*.f3_filter.counts.tsv"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    // Inputs are staged under src/: the outputs reuse the chrNNN.plink2.* names.
    tuple val(sg), val(id), path(pgen, stageAs: 'src/*'), path(psam, stageAs: 'src/*'), path(pvar, stageAs: 'src/*'),
        path(keep), path(popdep_bed), path(f_panel)

    output:
    tuple val(id), path("${id}.plink2.pgen"), path("${id}.plink2.psam"), path("${id}.plink2.pvar"), optional: true, emit: pfile
    path("${id}.plink.{bed,bim,fam}"), optional: true, emit: bfile
    path("${id}.f3_filter.counts.tsv"), emit: counts
    path("*.log"), emit: logs

    script:
    def src = "src/${pgen.baseName}"
    def make_bed = params.release_filter_make_bed.toString() == 'true'
    """
    set -euo pipefail
    exec > ${id}.release_filter.log 2>&1

    # Counts on the kept samples only: the INFO AC/HT/NZ of the source pvar
    # describe every column and are wrong once samples are removed.
    # A NO_F_PANEL f_panel skips the excess-het step.
    plink2 --pfile ${src} \\
        --keep ${keep} \\
        --geno-counts cols=chrom,pos,homref,refalt,altxy \\
        --allow-extra-chr \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${id}.kept

    python - <<'PY'
import sys
sys.path.insert(0, "${params.src_dir}/python")
from genetics.genomics.variant.panel_site_filter import filter_gcount_panel
f_panel = None if "${f_panel.name}" == "NO_F_PANEL" else float(open("${f_panel}", encoding="utf-8").read().strip())
filter_gcount_panel(
    "${id}.kept.gcount",
    "${popdep_bed}",
    f_panel=f_panel,
    output_ids="${id}.pass.ids",
    output_counts="${id}.f3_filter.counts.tsv",
    min_mac=int("${params.release_filter_min_mac}"),
    alpha=float("${params.release_filter_het_alpha}"),
    labels={"chrom": "${id}", "sub_genome": "${sg}"},
)
PY
    # Task scratch: the per-site count table is as large as the pvar.
    rm -f ${id}.kept.gcount

    if [ ! -s ${id}.pass.ids ]; then
        echo "no sites pass the f3 filter on ${id}"
        exit 0
    fi
    plink2 --pfile ${src} \\
        --keep ${keep} \\
        --extract ${id}.pass.ids \\
        --allow-extra-chr \\
        --make-pgen \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${id}.plink2
    if [ "${make_bed}" = "true" ]; then
        plink2 --pfile ${id}.plink2 \\
            --allow-extra-chr \\
            --make-bed \\
            --threads ${task.cpus} \\
            --memory ${task.memory.toMega()} \\
            --out ${id}.plink
    fi
    """
}

// Drop I/D indels from an already filtered release pfile (v1_filtered -> v2_filtered).
// --snps-only alone keeps single-character I/D; just-acgt keeps A/C/G/T only.
process release_drop_indels_chr {
    tag "drop indels: ${id}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus params.release_indel_threads
    memory '32.GB'
    maxForks params.release_indel_max_forks
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}",
        mode: params.release_filter_publish_mode,
        overwrite: false,
        pattern: "*.{pgen,psam,pvar,bed,bim,fam}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/variant", mode: 'copy', pattern: "*.f3_filter.counts.tsv"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(id), path(pgen, stageAs: 'src/*'), path(psam, stageAs: 'src/*'), path(pvar, stageAs: 'src/*'),
        path(counts, stageAs: 'in.counts.tsv')

    output:
    tuple val(id), path("${id}.plink2.pgen"), path("${id}.plink2.psam"), path("${id}.plink2.pvar"), emit: pfile
    path("${id}.plink.{bed,bim,fam}"), optional: true, emit: bfile
    path("${id}.f3_filter.counts.tsv"), emit: counts
    path("*.log"), emit: logs

    script:
    def src = "src/${pgen.baseName}"
    def make_bed = params.release_filter_make_bed.toString() == 'true'
    """
    set -euo pipefail
    exec > ${id}.release_indel.log 2>&1

    plink2 --pfile ${src} \\
        --snps-only just-acgt \\
        --allow-extra-chr \\
        --make-pgen \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${id}.plink2
    if [ "${make_bed}" = "true" ]; then
        plink2 --pfile ${id}.plink2 \\
            --allow-extra-chr \\
            --make-bed \\
            --threads ${task.cpus} \\
            --memory ${task.memory.toMega()} \\
            --out ${id}.plink
    fi

    python - <<'PY'
import csv
import re
from pathlib import Path

log = Path("${id}.plink2.log").read_text(encoding="utf-8", errors="replace")
remaining = [int(n) for n in re.findall(r"(\\d+) variants remaining after main filters", log)]
if not remaining:
    raise SystemExit("plink2 log has no remaining-variant count")
n_snp = remaining[-1]
with open("in.counts.tsv", newline="", encoding="utf-8") as handle:
    reader = csv.DictReader(handle, delimiter="\\t")
    rows = list(reader)
    fieldnames = list(reader.fieldnames or [])
if len(rows) != 1:
    raise SystemExit(f"expected one counts row, got {len(rows)}")
if "n_snp" not in fieldnames:
    fieldnames.append("n_snp")
rows[0]["n_snp"] = str(n_snp)
with open("${id}.f3_filter.counts.tsv", "w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\\t", lineterminator="\\n")
    writer.writeheader()
    writer.writerows(rows)
PY
    """
}

// A chromosome where the source release kept no sites has no pfile to read.
process release_indel_zero_counts {
    tag "drop indels: ${id} (0 sites)"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '1.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/variant", mode: 'copy', pattern: "*.f3_filter.counts.tsv"

    input:
    tuple val(id), path(counts, stageAs: 'in.counts.tsv')

    output:
    path("${id}.f3_filter.counts.tsv"), emit: counts

    script:
    """
    python - <<'PY'
import csv

with open("in.counts.tsv", newline="", encoding="utf-8") as handle:
    reader = csv.DictReader(handle, delimiter="\\t")
    rows = list(reader)
    fieldnames = list(reader.fieldnames or [])
if len(rows) != 1:
    raise SystemExit(f"expected one counts row, got {len(rows)}")
if "n_snp" not in fieldnames:
    fieldnames.append("n_snp")
rows[0]["n_snp"] = "0"
with open("${id}.f3_filter.counts.tsv", "w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\\t", lineterminator="\\n")
    writer.writeheader()
    writer.writerows(rows)
PY
    """
}

// Excess-het filter on a finished SNP release (v2_filtered -> v3_filtered).
// F is fixed. A site is kept when its tail P is strictly greater than alpha.
process release_het_filter_chr {
    tag "excess het: ${id}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus params.release_het_threads
    memory '64.GB'
    maxForks params.release_het_max_forks
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}",
        mode: params.release_filter_publish_mode,
        overwrite: false,
        pattern: "*.{pgen,psam,pvar,bed,bim,fam}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/variant", mode: 'copy', pattern: "*.f3_filter.counts.tsv"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(id), path(pgen, stageAs: 'src/*'), path(psam, stageAs: 'src/*'), path(pvar, stageAs: 'src/*'),
        path(counts, stageAs: 'in.counts.tsv')

    output:
    tuple val(id), path("${id}.plink2.pgen"), path("${id}.plink2.psam"), path("${id}.plink2.pvar"), optional: true, emit: pfile
    path("${id}.plink.{bed,bim,fam}"), optional: true, emit: bfile
    path("${id}.f3_filter.counts.tsv"), emit: counts
    path("*.log"), emit: logs

    script:
    def src = "src/${pgen.baseName}"
    def make_bed = params.release_filter_make_bed.toString() == 'true'
    """
    set -euo pipefail
    exec > ${id}.release_het.log 2>&1

    plink2 --pfile ${src} \\
        --geno-counts cols=chrom,pos,homref,refalt,altxy \\
        --allow-extra-chr \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${id}.kept

    python - <<'PY'
import csv
import sys
sys.path.insert(0, "${params.src_dir}/python")
from genetics.genomics.variant.panel_site_filter import write_excess_het_keep_ids

f_panel = float("${params.release_het_f}")
alpha = float("${params.release_het_alpha}")
n_het = write_excess_het_keep_ids(
    "${id}.kept.gcount",
    "${id}.pass.ids",
    f_panel=f_panel,
    alpha=alpha,
)
with open("in.counts.tsv", newline="", encoding="utf-8") as handle:
    reader = csv.DictReader(handle, delimiter="\\t")
    rows = list(reader)
    fieldnames = list(reader.fieldnames or [])
if len(rows) != 1:
    raise SystemExit(f"expected one counts row, got {len(rows)}")
for column in ("n_het",):
    if column not in fieldnames:
        fieldnames.append(column)
rows[0]["n_het"] = str(n_het)
rows[0]["f_panel"] = f"{f_panel:g}"
rows[0]["alpha"] = f"{alpha:g}"
with open("${id}.f3_filter.counts.tsv", "w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\\t", lineterminator="\\n")
    writer.writeheader()
    writer.writerows(rows)
print(f"${id} kept {n_het} sites at F={f_panel:g}, P>{alpha:g}")
PY
    rm -f ${id}.kept.gcount

    if [ ! -s ${id}.pass.ids ]; then
        echo "no sites pass the excess-het filter on ${id}"
        exit 0
    fi
    plink2 --pfile ${src} \\
        --extract ${id}.pass.ids \\
        --allow-extra-chr \\
        --make-pgen \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${id}.plink2
    if [ "${make_bed}" = "true" ]; then
        plink2 --pfile ${id}.plink2 \\
            --allow-extra-chr \\
            --make-bed \\
            --threads ${task.cpus} \\
            --memory ${task.memory.toMega()} \\
            --out ${id}.plink
    fi
    """
}

// A source chromosome with no pfile publishes counts and n_het 0.
process release_het_zero_counts {
    tag "excess het: ${id} (0 sites)"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '1.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/variant", mode: 'copy', pattern: "*.f3_filter.counts.tsv"

    input:
    tuple val(id), path(counts, stageAs: 'in.counts.tsv')

    output:
    path("${id}.f3_filter.counts.tsv"), emit: counts

    script:
    """
    python - <<'PY'
import csv

f_panel = float("${params.release_het_f}")
alpha = float("${params.release_het_alpha}")
with open("in.counts.tsv", newline="", encoding="utf-8") as handle:
    reader = csv.DictReader(handle, delimiter="\\t")
    rows = list(reader)
    fieldnames = list(reader.fieldnames or [])
if len(rows) != 1:
    raise SystemExit(f"expected one counts row, got {len(rows)}")
if "n_het" not in fieldnames:
    fieldnames.append("n_het")
rows[0]["n_het"] = "0"
rows[0]["f_panel"] = f"{f_panel:g}"
rows[0]["alpha"] = f"{alpha:g}"
with open("${id}.f3_filter.counts.tsv", "w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\\t", lineterminator="\\n")
    writer.writeheader()
    writer.writerows(rows)
PY
    """
}

// Merge the two arms of one vmap4 chromosome and recode them onto the linear
// reference name (chr1A .. chr7D, chrUn, Mit, Chl). Genotypes are unchanged.
process release_refchr_chr {
    tag "refchr: ${id}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus params.release_refchr_threads
    memory '64.GB'
    maxForks params.release_refchr_max_forks
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}",
        mode: params.release_filter_publish_mode,
        overwrite: false,
        pattern: "*.{pgen,psam,pvar,bed,bim,fam}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(id), path(pgens, stageAs: 'arms/*'), path(psams, stageAs: 'arms/*'), path(pvars, stageAs: 'arms/*')

    output:
    tuple val(id), path("${id}.plink2.pgen"), path("${id}.plink2.psam"), path("${id}.plink2.pvar"), emit: pfile
    path("${id}.plink.{bed,bim,fam}"), optional: true, emit: bfile
    path("*.log"), emit: logs

    script:
    def make_bed = params.release_filter_make_bed.toString() == 'true'
    """
    set -euo pipefail
    exec > ${id}.release_refchr.log 2>&1

    python - <<'PY'
import sys
from pathlib import Path
sys.path.insert(0, "${params.src_dir}/python")
from genetics.genomics.variant.ld_along_chr import write_pvar_refchr_update_maps
pvars = sorted(Path("arms").glob("*.plink2.pvar"))
if not pvars:
    raise SystemExit("no staged pvar under arms/")
n = write_pvar_refchr_update_maps([str(path) for path in pvars], "update.chr", "update.map")
print(f"${id}: {n} sites from {len(pvars)} arm(s)", flush=True)
PY

    mapfile -t prefixes < <(find arms -name '*.plink2.pgen' | sed 's/\\.pgen\$//' | sort)
    if [ "\${#prefixes[@]}" -eq 0 ]; then
        echo "no staged pgen" >&2
        exit 1
    fi
    if [ "\${#prefixes[@]}" -gt 1 ]; then
        printf '%s\\n' "\${prefixes[@]:1}" > merge_list.txt
        plink2 --pfile "\${prefixes[0]}" \\
            --pmerge-list merge_list.txt \\
            --allow-extra-chr \\
            --make-pgen \\
            --threads ${task.cpus} \\
            --memory ${task.memory.toMega()} \\
            --out merged
        src=merged
    else
        src="\${prefixes[0]}"
    fi
    plink2 --pfile "\${src}" \\
        --update-chr update.chr \\
        --update-map update.map \\
        --sort-vars \\
        --allow-extra-chr \\
        --make-pgen \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${id}.plink2
    rm -f merged.pgen merged.psam merged.pvar update.chr update.map
    if [ "${make_bed}" = "true" ]; then
        plink2 --pfile ${id}.plink2 \\
            --allow-extra-chr \\
            --make-bed \\
            --threads ${task.cpus} \\
            --memory ${task.memory.toMega()} \\
            --out ${id}.plink
    fi
    """
}

/*
 * Ploidy-clean remove lists for v4_filtered.
 *
 * Two reasons put a sample on the list, and the audit table records which one:
 *
 *   - ``subgenome_absent_by_ploidy``: the corrected ploidy has no copy of this
 *     subgenome (AA in B, AABB in D), so the sample only entered the panel because
 *     of its BAM name prefix.
 *   - ``dropped_ploidy``: the corrected ploidy is in --release_v4_drop_ploidies
 *     (default AA), so the sample is dropped from every panel, not just the one
 *     where the per-subgenome rule would catch it.
 *
 * ``Others`` (chrUn/Mit) is only subject to the second rule.
 */
process v4_ploidy_remove_lists {
    tag "v4 ploidy remove list: ${sg}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '8.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sample", mode: 'copy', pattern: "*.tsv"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sample", mode: 'copy', pattern: "*.remove.txt"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(sg), path(psam), path(study_json)
    val drop_ploidies

    output:
    tuple val(sg), path("${sg}.v4_ploidy_absent.remove.txt"), emit: remove
    path("${sg}.v4_ploidy_absent.info.tsv"), emit: info
    path("*.log"), emit: logs

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.stdout = open("${sg}.v4_ploidy.log", "w")
    sys.stderr = sys.stdout

    from genetics.germplasm.sample.study_anno import (
        load_germplasm_study_table,
        ploidy_absent_samples,
        samples_with_ploidy,
    )
    from infra.utils.io import save_df_to_tsv

    panel = [
        line.split()[0]
        for line in open("${psam}", encoding="utf-8")
        if line.strip() and not line.startswith("#")
    ]
    table = load_germplasm_study_table("${study_json}")
    drop = "${drop_ploidies ?: ''}"

    absent = set(ploidy_absent_samples(table, "${sg}", panel))
    dropped = set(samples_with_ploidy(table, drop.split(",") if drop else [], panel))
    remove = sorted(absent | dropped)
    print(f"${sg}: {len(panel)} panel samples; removing {len(remove)} "
          f"(subgenome-absent {len(absent)}, dropped ploidy [{drop}] {len(dropped)})")
    print("  " + ", ".join(remove))

    with open("${sg}.v4_ploidy_absent.remove.txt", "w", encoding="utf-8") as handle:
        for sample in remove:
            handle.write(f"0\\t{sample}\\n")

    annotated = table.loc[table["Sample"].isin(remove), [
        "Sample", "Study", "Study_detail", "Population", "Ploidy_group", "Evolution_class",
    ]].copy()
    annotated.insert(1, "Subgenome", "${sg}")
    annotated["Reason"] = [
        "|".join(
            [r for r, hit in (("subgenome_absent_by_ploidy", sample in absent),
                              ("dropped_ploidy", sample in dropped)) if hit]
        )
        for sample in annotated["Sample"]
    ]
    save_df_to_tsv(
        annotated.sort_values("Sample"),
        "${sg}.v4_ploidy_absent.info.tsv",
    )
    """
}

/*
 * v4_filtered: drop the ploidy-absent samples from this subgenome panel, then
 * keep sites with F_MISS below ``--release_v4_max_missing``.
 *
 * Reads a whole-chromosome pfile of the linear release (chr1A .. chr7D, chrUn,
 * Mit) and writes the same layout under process/{mod}. --geno is inclusive in
 * PLINK (it removes missing rate > threshold), so an epsilon is subtracted to
 * honour the strict "<" in the specification. Missingness is recomputed on the
 * reduced sample set, which is the point of the step.
 */
process release_v4_filter_chr {
    tag "v4 filter: ${id}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus params.release_v4_threads
    memory '64.GB'
    maxForks params.release_v4_max_forks
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}",
        mode: 'copy',
        overwrite: false,
        pattern: "*.{pgen,psam,pvar,bed,bim,fam}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/variant", mode: 'copy', pattern: "*.counts.tsv"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(id), val(sg), path(pgen), path(psam), path(pvar), path(remove_list)
    val min_mac

    output:
    path("${id}.plink2.pgen"), optional: true, emit: pgen
    path("${id}.plink2.psam"), optional: true, emit: psam
    path("${id}.plink2.pvar"), optional: true, emit: pvar
    path("${id}.plink.{bed,bim,fam}"), optional: true, emit: bfile
    path("${id}.v4_filter.counts.tsv"), emit: counts
    path("*.log"), emit: logs

    script:
    def make_bed = params.release_v4_make_bed.toString() == 'true'
    def max_missing = params.release_v4_max_missing as double
    def mac = params.release_v4_min_mac as int
    // plink2 --pfile takes the prefix without the .pgen suffix.
    def pfile_prefix = pgen.toString().replaceAll(/\.pgen$/, '')
    """
    set -euo pipefail
    exec > ${id}.v4_filter.log 2>&1

    # Count data rows only: a pvar carries 12 header lines (11 ## plus #CHROM),
    # so "wc -l minus one" overcounts every chromosome by 11. Counting the header
    # with head keeps this cheap; awk over a 4 GB pvar takes ~40x longer.
    count_sites() {
        local total hdr
        total=\$(wc -l < "\$1")
        hdr=\$(head -20 "\$1" | grep -c '^#' || true)
        echo \$(( total - hdr ))
    }
    n_sites_before=\$(count_sites ${pvar})
    n_samples_before=\$(awk '!/^#/{n++} END{print n+0}' ${psam})
    removed=\$(awk 'END{print NR+0}' ${remove_list})
    remove_flag=""
    if [ "\${removed}" -gt 0 ]; then
        remove_flag="--remove ${remove_list}"
    fi

    # --geno keeps F_MISS <= threshold; subtract a hair to keep strictly less.
    geno_thr=\$(python -c "print(f'{${max_missing} - 1e-9:.12g}')")
    echo "removing \${removed} samples from ${sg}; --geno \${geno_thr}; --mac ${mac}"

    # Attribution pass: F_MISS only, pvar written (cheap), so the MAC step can be
    # separated from the missing-rate step in the counts table.
    plink2 --pfile ${pfile_prefix} \\
        \${remove_flag} \\
        --allow-extra-chr \\
        --geno \${geno_thr} \\
        --make-just-pvar \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${id}.genoonly > ${id}.genoonly.hidden.log 2>&1 || true
    if [ -s ${id}.genoonly.pvar ]; then
        n_sites_geno=\$(count_sites ${id}.genoonly.pvar)
    else
        n_sites_geno=0
    fi
    echo "${id}: \${n_sites_geno} sites pass F_MISS only"

    status=0
    plink2 --pfile ${pfile_prefix} \\
        \${remove_flag} \\
        --allow-extra-chr \\
        --geno \${geno_thr} \\
        --mac ${mac} \\
        --make-pgen \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${id}.plink2 || status=\$?

    # A chromosome where every site is filtered out has nothing to write.
    if [ "\${status}" -ne 0 ]; then
        if grep -q "No variants remaining after main filters" ${id}.plink2.log; then
            echo "${id}: no sites pass F_MISS < ${max_missing} and MAC >= ${mac}"
            rm -f ${id}.plink2.pgen ${id}.plink2.psam ${id}.plink2.pvar
            n_sites_pass=0
            n_samples_after=\${n_samples_before}
        else
            exit "\${status}"
        fi
    else
        n_sites_pass=\$(count_sites ${id}.plink2.pvar)
        n_samples_after=\$(awk '!/^#/{n++} END{print n+0}' ${id}.plink2.psam)
    fi
    rm -f ${id}.genoonly.pvar ${id}.genoonly.log ${id}.genoonly.hidden.log
    printf 'chrom\\tsub_genome\\tn_sites_before\\tn_sites_geno_pass\\tn_sites_pass\\tn_sites_monomorphic\\tn_samples_before\\tn_samples_after\\tn_removed_samples\\tmax_missing\\tmin_mac\\n' > ${id}.v4_filter.counts.tsv
    printf '${id}\\t${sg}\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' \\
        "\${n_sites_before}" "\${n_sites_geno}" "\${n_sites_pass}" \\
        "\$(( n_sites_geno - n_sites_pass ))" \\
        "\${n_samples_before}" "\${n_samples_after}" "\${removed}" \\
        "${max_missing}" "${mac}" >> ${id}.v4_filter.counts.tsv
    echo "${id}: \${n_sites_before} -> \${n_sites_geno} (F_MISS) -> \${n_sites_pass} (MAC>=${mac}); samples \${n_samples_before} -> \${n_samples_after}"

    if [ "\${status}" -eq 0 ] && [ "${make_bed}" = "true" ]; then
        plink2 --pfile ${id}.plink2 \\
            --allow-extra-chr \\
            --make-bed \\
            --threads ${task.cpus} \\
            --memory ${task.memory.toMega()} \\
            --out ${id}.plink
    fi
    """
}
