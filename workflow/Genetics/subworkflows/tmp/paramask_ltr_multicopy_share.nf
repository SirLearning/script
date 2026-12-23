#!/usr/bin/env nextflow
/*
 * Single-line LTR multicopy-share figure.
 *
 * The two-line composition plot (paramask_multicopy.profile.ltr.png) draws the
 * multicopy and single-copy shares, which are complementary and so always move
 * in opposite directions. This entry draws only the multicopy share, which is
 * the quantity that says whether multicopy sites concentrate in a block.
 *
 * It reads the finished profile table instead of re-deriving the LTR copies,
 * because those come from a genome-wide lag scan and are expensive.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run workflow/Genetics/subworkflows/tmp/paramask_ltr_multicopy_share.nf \
 *     -c workflow/Genetics/nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod paramask500 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --ltr_table <.../stats/paramask500/info/test_v2.paramask_multicopy.profile.ltr.tsv>
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'paramask500'
params.ltr_table = null
params.stem = 'test_v2.paramask_multicopy.profile'
params.flank_bp = 2000
params.ltr_width = 1000
params.internal_width = 4000
// Bump when the library behaviour changes; Nextflow keys the task on this script text.
params.script_revision = 'ltr-share-1'

process plot_ltr_multicopy_share {
    tag "${params.stem}"

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/plots", mode: 'copy', pattern: "*.png"

    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8.GB'
    errorStrategy 'terminate'

    input:
    path ltr_table

    output:
    path "${params.stem}.ltr.multicopy_share.png", emit: plot

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.paramask_multicopy_profile import (
        draw_ltr_multicopy_share_from_table,
    )

    draw_ltr_multicopy_share_from_table(
        "${ltr_table}",
        "${params.stem}",
        flank_bp=int("${params.flank_bp}"),
        ltr_width=int("${params.ltr_width}"),
        internal_width=int("${params.internal_width}"),
    )
    print("revision ${params.script_revision}")
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'paramask_ltr_multicopy_share: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'paramask_ltr_multicopy_share: --user_dir and --src_dir are required'
    }
    if (!params.ltr_table) {
        error 'paramask_ltr_multicopy_share: --ltr_table is required'
    }
    plot_ltr_multicopy_share(file(params.ltr_table, checkIfExists: true))
}
