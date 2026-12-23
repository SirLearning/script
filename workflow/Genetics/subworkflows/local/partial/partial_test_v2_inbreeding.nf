nextflow.enable.dsl=2

/*
 * Inbreeding figures on the MAF >= 0.05 panel in process/test_v2_common.
 *
 * Per subgenome the pooled plink2 --het F is compared with the median of
 * per-chromosome F and with leave-one-chromosome-out F. Residual
 * heterozygosity is 1-F. Publish with --mod test_v2_common.
 *
 * With --inbreeding_het_f (and --inbreeding_het_alpha, default 1e-6) the
 * plink2 --het calls use only sites that pass the excess-het filter at that
 * fixed F (MAC>0 and P >= alpha). Those tables and figures use a hetf prefix
 * and sample/het_filter/, so the unfiltered panel is left in place.
 *
 * With --inbreeding_ploidy_class (hexaploid) every --het, and the gcount
 * behind the excess-het filter, uses only that class from the v1_filtered
 * sample tables. Outputs use a .<class> prefix and sample/<class>/, so the
 * full-panel tables stay.
 *
 * Launch: partial_router.nf --partial_task test_v2_inbreeding
 *   --job test_plink --mod test_v2_common
 */

process list_test_v2_chromosomes {
    tag "${sg}"
    cpus 1
    memory '2.GB'
    errorStrategy 'terminate'
    stageInMode 'symlink'

    input:
    tuple val(sg), path(pgen), path(psam), path(pvar)

    output:
    tuple val(sg), path("${sg}.chromosomes.txt"), emit: chroms

    script:
    """
    awk '\$1 !~ /^#/ {print \$1}' ${pvar} | sort -n | uniq > ${sg}.chromosomes.txt
    """
}

process plink2_het_chr_and_loco {
    tag "${sg} chr${chrom}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8.GB'
    maxForks 12
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sample${params.inbreeding_ploidy_class ? "/${params.inbreeding_ploidy_class}" : ''}/by_chr", mode: 'copy', pattern: "*.chr.het"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sample${params.inbreeding_ploidy_class ? "/${params.inbreeding_ploidy_class}" : ''}/loco", mode: 'copy', pattern: "*.loco.het"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(sg), val(prefix), path(pgen, stageAs: 'src/*'), path(psam, stageAs: 'src/*'), path(pvar, stageAs: 'src/*'), path(keep), val(chrom)

    output:
    tuple val(sg), val(chrom), path("${sg}.${chrom}.chr.het"), emit: chr
    tuple val(sg), val(chrom), path("${sg}.${chrom}.loco.het"), emit: loco
    path "*.log", emit: logs

    script:
    def src = "src/${pgen.baseName}"
    """
    set -euo pipefail
    exec > ${sg}.${chrom}.het.log 2>&1
    keep_opt=()
    if [[ "\$(basename ${keep})" != NO_KEEP ]]; then
        keep_opt+=(--keep ${keep})
    fi

    plink2 --pfile ${src} \\
        "\${keep_opt[@]}" \\
        --chr ${chrom} \\
        --allow-extra-chr \\
        --het \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${sg}.${chrom}.chr
    plink2 --pfile ${src} \\
        "\${keep_opt[@]}" \\
        --not-chr ${chrom} \\
        --allow-extra-chr \\
        --het \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${sg}.${chrom}.loco
    """
}

process write_het_filter_extract {
    tag "het filter extract ${sg}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8.GB'
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/variant${params.inbreeding_ploidy_class ? "/${params.inbreeding_ploidy_class}" : ''}/het_filter", mode: 'copy', pattern: "*.extract"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.counts.tsv"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(sg), path(gcount)

    output:
    tuple val(sg), path("${sg}.hetf.extract"), emit: extract
    path "${params.inbreeding_ploidy_class ? "${sg}.${params.inbreeding_ploidy_class}.hetf.counts.tsv" : "${sg}.hetf.counts.tsv"}", emit: counts
    path "*.log", emit: logs

    script:
    def f_panel = params.inbreeding_het_f
    def alpha = params.inbreeding_het_alpha
    def count_name = params.inbreeding_ploidy_class
        ? "${sg}.${params.inbreeding_ploidy_class}.hetf.counts.tsv"
        : "${sg}.hetf.counts.tsv"
    """
    #!/usr/bin/env python
    import sys
    sys.stdout = open("${sg}.hetf.extract.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    import pandas as pd
    from genetics.genomics.variant.mac_het_excess import (
        retain_sites_by_p_excess,
        site_excess_het_table,
    )
    from genetics.genomics.variant.variant_utils import load_df_from_plink_gcount
    from infra.utils.io import save_df_to_tsv

    f_panel = float("${f_panel}")
    alpha = float("${alpha}")
    label = "${sg}"
    sites = site_excess_het_table(load_df_from_plink_gcount("${gcount}"), f_panel)
    mac = pd.to_numeric(sites["MAC"], errors="coerce")
    n_mac = int((mac > 0).sum())
    kept = retain_sites_by_p_excess(sites, alpha)
    ids = kept["ID"].astype(str)
    ids = ids[ids.notna() & ~ids.isin(["", "nan"])]
    open("${sg}.hetf.extract", "w", encoding="utf-8").write(
        "".join(f"{variant_id}\\n" for variant_id in ids)
    )
    if ids.empty:
        raise SystemExit(f"{label}: het filter kept 0 sites at F={f_panel}, P>={alpha}")
    save_df_to_tsv(
        pd.DataFrame([{
            "subgenome": "${sg}",
            "f_panel": f_panel,
            "p_threshold": alpha,
            "rule": "MAC>0 and p_excess >= p_threshold",
            "n_sites": int(len(sites)),
            "n_mac": n_mac,
            "n_pass": int(len(ids)),
            "n_drop": n_mac - int(len(ids)),
        }]),
        "${count_name}",
        float_format="%.6g",
    )
    print(f"{label}: pass {len(ids)} of {n_mac} MAC>0 sites at F={f_panel}, P>={alpha}")
    """
}

process plink2_het_filtered {
    tag "plink2 het filtered ${sg}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '16.GB'
    maxForks 4
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sample${params.inbreeding_ploidy_class ? "/${params.inbreeding_ploidy_class}" : ''}/het_filter", mode: 'copy', pattern: "*.het"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(sg), path(pgen, stageAs: 'src/*'), path(psam, stageAs: 'src/*'), path(pvar, stageAs: 'src/*'), path(keep), path(extract)

    output:
    tuple val(sg), path("${sg}.info.het"), emit: het
    path "*.log", emit: logs

    script:
    def src = "src/${pgen.baseName}"
    """
    set -euo pipefail
    exec > ${sg}.hetf.info.het.log 2>&1
    keep_opt=()
    if [[ "\$(basename ${keep})" != NO_KEEP ]]; then
        keep_opt+=(--keep ${keep})
    fi

    plink2 --pfile ${src} \\
        "\${keep_opt[@]}" \\
        --extract ${extract} \\
        --allow-extra-chr \\
        --het \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${sg}.info
    """
}

process plink2_het_chr_and_loco_extract {
    tag "${sg} chr${chrom} het filter"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8.GB'
    maxForks 12
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sample${params.inbreeding_ploidy_class ? "/${params.inbreeding_ploidy_class}" : ''}/het_filter/by_chr", mode: 'copy', pattern: "*.chr.het"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sample${params.inbreeding_ploidy_class ? "/${params.inbreeding_ploidy_class}" : ''}/het_filter/loco", mode: 'copy', pattern: "*.loco.het"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(sg), val(prefix), path(pgen, stageAs: 'src/*'), path(psam, stageAs: 'src/*'), path(pvar, stageAs: 'src/*'), path(keep), path(extract), val(chrom)

    output:
    tuple val(sg), val(chrom), path("${sg}.${chrom}.chr.het"), emit: chr
    tuple val(sg), val(chrom), path("${sg}.${chrom}.loco.het"), emit: loco
    path "*.log", emit: logs

    script:
    def src = "src/${pgen.baseName}"
    """
    set -euo pipefail
    exec > ${sg}.${chrom}.hetf.het.log 2>&1
    keep_opt=()
    if [[ "\$(basename ${keep})" != NO_KEEP ]]; then
        keep_opt+=(--keep ${keep})
    fi
    # A chromosome with no extracted sites makes plink2 exit 13. Write the
    # header only; the plot step ignores a header-only table.
    n_on_chr=\$(awk -v chrom='${chrom}' 'NR==FNR { ids[\$1]=1; next } \$1 ~ /^#/ { next } \$1==chrom && (\$3 in ids) { c++ } END { print c+0 }' ${extract} ${src}.pvar)
    n_off_chr=\$(awk -v chrom='${chrom}' 'NR==FNR { ids[\$1]=1; next } \$1 ~ /^#/ { next } \$1!=chrom && (\$3 in ids) { c++ } END { print c+0 }' ${extract} ${src}.pvar)
    if [[ "\${n_on_chr}" -eq 0 ]]; then
        printf '#IID\\tO(HOM)\\tE(HOM)\\tOBS_CT\\tF\\n' > ${sg}.${chrom}.chr.het
    else
        plink2 --pfile ${src} \\
            "\${keep_opt[@]}" \\
            --extract ${extract} \\
            --chr ${chrom} \\
            --allow-extra-chr \\
            --het \\
            --threads ${task.cpus} \\
            --memory ${task.memory.toMega()} \\
            --out ${sg}.${chrom}.chr
    fi
    if [[ "\${n_off_chr}" -eq 0 ]]; then
        printf '#IID\\tO(HOM)\\tE(HOM)\\tOBS_CT\\tF\\n' > ${sg}.${chrom}.loco.het
    else
        plink2 --pfile ${src} \\
            "\${keep_opt[@]}" \\
            --extract ${extract} \\
            --not-chr ${chrom} \\
            --allow-extra-chr \\
            --het \\
            --threads ${task.cpus} \\
            --memory ${task.memory.toMega()} \\
            --out ${sg}.${chrom}.loco
    fi
    """
}

process inbreeding_panel_plots {
    tag "inbreeding panel"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/thresholds", mode: 'copy', pattern: "*.th.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    path panel_hets
    path chr_hets
    path loco_hets

    output:
    path "*.png", emit: plots
    path "*.info.tsv", emit: info
    path "*.th.tsv", emit: th
    path "*.log", emit: logs

    script:
    def min_obs = params.inbreeding_min_obs ?: 100
    def het_f = params.inbreeding_het_f
    def het_alpha = params.inbreeding_het_alpha
    def sample_class = params.inbreeding_ploidy_class
    def class_tag = sample_class ? ".${sample_class}" : ""
    def prefix = het_f
        ? "test_v2_common${class_tag}.hetf.f${het_f}.p${het_alpha}.inbreeding"
        : "test_v2_common${class_tag}.inbreeding"
    def note_parts = []
    if (sample_class) {
        note_parts << "${sample_class} samples"
    }
    if (het_f) {
        note_parts << "sites passing het filter, F=${het_f}, P>=${het_alpha}"
    }
    def note = note_parts.join("; ")
    """
    #!/usr/bin/env python
    import sys
    from pathlib import Path
    sys.stdout = open("inbreeding_panel.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.sample.inbreeding_panel import ana_inbreeding_panel

    def listed(pattern):
        kept = []
        for path in sorted(Path('.').glob(pattern)):
            lines = path.read_text(encoding='utf-8', errors='replace').splitlines()
            if len(lines) > 1:
                kept.append(str(path))
        return kept

    note = "${note}"
    print("Inbreeding comparison on the test_v2 panel...")
    ana_inbreeding_panel(
        listed("*.info.het"),
        listed("*.chr.het"),
        listed("*.loco.het"),
        "${prefix}",
        min_obs=float("${min_obs}"),
        panel_note=note or None,
    )
    """
}

process write_ploidy_class_keep {
    tag "keep ${params.inbreeding_ploidy_class} ${sg}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '2.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sample/${params.inbreeding_ploidy_class}", mode: 'copy', pattern: "*.keep"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(sg), path(psam), path(sample_filter)

    output:
    tuple val(sg), path("${sg}.${params.inbreeding_ploidy_class}.keep"), emit: keep
    path "*.log", emit: logs

    script:
    def sample_class = params.inbreeding_ploidy_class
    """
    #!/usr/bin/env python
    import sys
    sys.stdout = open("${sg}.${sample_class}.keep.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    import pandas as pd
    from genetics.genomics.sample.release_sample_filter import ploidy_class_ids
    from infra.utils.io import load_df_from_tsv

    label = "${sg}"
    sample_class = "${sample_class}"
    psam = pd.read_csv("${psam}", sep="\\t", dtype=str)
    psam.columns = [column.replace("#", "") for column in psam.columns]
    ids = ploidy_class_ids(
        load_df_from_tsv("${sample_filter}"),
        sample_class,
        set(psam["IID"].astype(str)),
    )
    with open("${sg}.%s.keep" % sample_class, "w", encoding="utf-8") as handle:
        handle.write("#IID\\n")
        for sample in ids:
            handle.write(sample + "\\n")
    print("%s: keep %d %s samples" % (label, len(ids), sample_class))
    """
}

process plink2_gcount_keep {
    tag "gcount ${params.inbreeding_ploidy_class} ${sg}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '16.GB'
    maxForks 4
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/variant/${params.inbreeding_ploidy_class}", mode: 'copy', pattern: "*.gcount"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(sg), path(pgen, stageAs: 'src/*'), path(psam, stageAs: 'src/*'), path(pvar, stageAs: 'src/*'), path(keep)

    output:
    tuple val(sg), path("${sg}.info.gcount"), emit: gcount
    path "*.log", emit: logs

    script:
    def src = "src/${pgen.baseName}"
    """
    set -euo pipefail
    exec > ${sg}.gcount.log 2>&1
    plink2 --pfile ${src} \\
        --keep ${keep} \\
        --geno-counts \\
        --allow-extra-chr \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${sg}.info
    """
}

process plink2_het_pooled {
    tag "plink2 het ${params.inbreeding_ploidy_class} ${sg}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '16.GB'
    maxForks 4
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sample/${params.inbreeding_ploidy_class}", mode: 'copy', pattern: "*.het"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(sg), path(pgen, stageAs: 'src/*'), path(psam, stageAs: 'src/*'), path(pvar, stageAs: 'src/*'), path(keep)

    output:
    tuple val(sg), path("${sg}.info.het"), emit: het
    path "*.log", emit: logs

    script:
    def src = "src/${pgen.baseName}"
    """
    set -euo pipefail
    exec > ${sg}.info.het.log 2>&1
    plink2 --pfile ${src} \\
        --keep ${keep} \\
        --allow-extra-chr \\
        --het \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${sg}.info
    """
}

workflow RUN_TEST_V2_INBREEDING {
    main:
    if (!params.output_dir || !params.job || !params.mod) {
        error 'RUN_TEST_V2_INBREEDING: params.output_dir, params.job and params.mod are required.'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'RUN_TEST_V2_INBREEDING: params.user_dir and params.src_dir are required.'
    }
    def source_dir = params.test_v2_source_dir ?:
        "${params.output_dir}/${params.job}/process/test_v2_common"
    def pfiles = []
    def panels = []
    ['A', 'B', 'D', 'Others'].each { sg ->
        def pgen = file("${source_dir}/${sg}_test.plink2.pgen")
        if (!pgen.exists()) {
            return
        }
        pfiles << tuple(
            sg,
            pgen,
            file("${source_dir}/${sg}_test.plink2.psam", checkIfExists: true),
            file("${source_dir}/${sg}_test.plink2.pvar", checkIfExists: true),
        )
        if (!params.inbreeding_ploidy_class) {
            panels << file("${source_dir}/sample/${sg}.info.het", checkIfExists: true)
        }
    }
    if (!pfiles) {
        error "RUN_TEST_V2_INBREEDING: no {A,B,D,Others}_test.plink2.pgen under ${source_dir}"
    }
    def sample_class = params.inbreeding_ploidy_class
    log.info "${params.c_green}Inbreeding on test_v2_common from ${source_dir}: ${pfiles.size()} subgenomes${sample_class ? ', ' + sample_class + ' samples' : ''} -> stats/${params.mod}${params.c_reset}"

    def no_keep = file("${moduleDir}/../../../assets/NO_KEEP", checkIfExists: true)
    def keep_ch
    if (sample_class) {
        def filter_dir = params.inbreeding_sample_filter_dir ?:
            "${params.output_dir}/${params.job}/process/v1_filtered/sample"
        def filter_in = []
        pfiles.each { sg, pgen, psam, pvar ->
            filter_in << tuple(
                sg,
                psam,
                file("${filter_dir}/${sg}.sample_filter.tsv", checkIfExists: true),
            )
        }
        keep_ch = write_ploidy_class_keep(channel.fromList(filter_in)).keep
    } else {
        def plain = []
        pfiles.each { sg, pgen, psam, pvar ->
            plain << tuple(sg, no_keep)
        }
        keep_ch = channel.fromList(plain)
    }

    def listed = list_test_v2_chromosomes(channel.fromList(pfiles))
    def chr_pairs = listed.chroms.flatMap { sg, txt ->
        txt.readLines().findAll { it?.trim() }.collect { chrom -> tuple(sg, chrom.trim()) }
    }
    if (params.inbreeding_het_f) {
        def gcount_ch
        def keep_for_panel
        def keep_for_chrom
        if (sample_class) {
            def keep_split = keep_ch.multiMap { sg, keep ->
                gcount: tuple(sg, keep)
                panel: tuple(sg, keep)
                chrom: tuple(sg, keep)
            }
            gcount_ch = plink2_gcount_keep(channel.fromList(pfiles).join(keep_split.gcount)).gcount
            keep_for_panel = keep_split.panel
            keep_for_chrom = keep_split.chrom
        } else {
            def keep_split = keep_ch.multiMap { sg, keep ->
                panel: tuple(sg, keep)
                chrom: tuple(sg, keep)
            }
            def gcounts = []
            pfiles.each { sg, pgen, psam, pvar ->
                gcounts << tuple(
                    sg,
                    file("${source_dir}/variant/${sg}.info.gcount", checkIfExists: true),
                )
            }
            gcount_ch = channel.fromList(gcounts)
            keep_for_panel = keep_split.panel
            keep_for_chrom = keep_split.chrom
        }
        def extracts = write_het_filter_extract(gcount_ch)
        def split_extract = extracts.extract.multiMap { sg, extract ->
            panel: tuple(sg, extract)
            chrom: tuple(sg, extract)
        }
        def panel_in = channel.fromList(pfiles).join(keep_for_panel).join(split_extract.panel)
        def panel_het = plink2_het_filtered(panel_in)
        def named = channel.fromList(pfiles).map { sg, pgen, psam, pvar ->
            tuple(sg, "${sg}_test.plink2", pgen, psam, pvar)
        }.join(keep_for_chrom).join(split_extract.chrom)
        def het = plink2_het_chr_and_loco_extract(named.combine(chr_pairs, by: 0))
        inbreeding_panel_plots(
            panel_het.het.map { sg, path -> path }.collect(),
            het.chr.map { sg, chrom, path -> path }.collect(),
            het.loco.map { sg, chrom, path -> path }.collect(),
        )
    } else if (sample_class) {
        def keep_split = keep_ch.multiMap { sg, keep ->
            panel: tuple(sg, keep)
            chrom: tuple(sg, keep)
        }
        def panel_het = plink2_het_pooled(channel.fromList(pfiles).join(keep_split.panel))
        def named = channel.fromList(pfiles).map { sg, pgen, psam, pvar ->
            tuple(sg, "${sg}_test.plink2", pgen, psam, pvar)
        }.join(keep_split.chrom)
        def het = plink2_het_chr_and_loco(named.combine(chr_pairs, by: 0))
        inbreeding_panel_plots(
            panel_het.het.map { sg, path -> path }.collect(),
            het.chr.map { sg, chrom, path -> path }.collect(),
            het.loco.map { sg, chrom, path -> path }.collect(),
        )
    } else {
        def named = channel.fromList(pfiles).map { sg, pgen, psam, pvar ->
            tuple(sg, "${sg}_test.plink2", pgen, psam, pvar)
        }.join(keep_ch)
        def het = plink2_het_chr_and_loco(named.combine(chr_pairs, by: 0))
        inbreeding_panel_plots(
            channel.fromList(panels).collect(),
            het.chr.map { sg, chrom, path -> path }.collect(),
            het.loco.map { sg, chrom, path -> path }.collect(),
        )
    }
}
