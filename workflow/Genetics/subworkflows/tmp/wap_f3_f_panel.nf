nextflow.enable.dsl=2

/*
 * Median inbreeding for the all-sample panel filter.
 *
 * One chromosome per subgenome (chr002 A, chr004 B, chr006 D, chr000 Others).
 * plink2 --het on MAF>=0.05, MAC>=5, and a 2% site thin (seed 42). The
 * published value is the median sample F, one float per subgenome.
 */

params.panel_mod = 'v1_filtered'

def panelFChromosomes() {
    return [A: 2, B: 4, D: 6, Others: 0]
}

process estimate_f_panel {
    tag "panel F: ${sg}"
    publishDir "${params.output_dir}/${params.job}/process/${params.panel_mod}/sample", mode: 'copy', pattern: "*.f_panel.txt"
    publishDir "${params.output_dir}/${params.job}/process/${params.panel_mod}/logs", mode: 'copy', pattern: "*.log"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '32.GB'
    maxForks 2
    errorStrategy 'terminate'

    input:
    tuple val(sg), val(id), path(pgen), path(psam), path(pvar)

    output:
    tuple val(sg), path("${sg}.f_panel.txt"), emit: f
    path "${sg}.f_panel.log", emit: log

    script:
    """
    set -euo pipefail
    exec > ${sg}.f_panel.log 2>&1

    plink2 --pfile ${id}.plink2 \\
        --maf 0.05 \\
        --mac 5 \\
        --thin 0.02 \\
        --seed 42 \\
        --het \\
        --allow-extra-chr \\
        --threads ${task.cpus} \\
        --out ${sg}.het

    python - <<'PY'
import sys
sys.path.insert(0, "${params.src_dir}/python")
from genetics.genomics.variant.mac_het_excess import load_median_inbreeding_from_het
f_panel = load_median_inbreeding_from_het("${sg}.het.het")
with open("${sg}.f_panel.txt", "w", encoding="utf-8") as handle:
    handle.write(f"{f_panel}\\n")
print(f"${sg} F_panel={f_panel}")
PY
    """
}
