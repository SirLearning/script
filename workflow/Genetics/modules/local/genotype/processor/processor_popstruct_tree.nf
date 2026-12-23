nextflow.enable.dsl=2

/*
 * Neighbour-joining phylogeny from IBS distances, with block-bootstrap support.
 *
 * ibs_distance_popstruct      plink2 --distance ibs square on the tree site set
 * select_tree_sites           MAF/genotype filtered site list (no LD pruning)
 * nj_tree_popstruct           PLINK2 matrix -> PHYLIP -> rapidnj -> newick
 * bootstrap_site_lists        block resampling, written as --extract lists
 * nj_bootstrap_tree           one NJ tree per resampled site set
 * annotate_nj_support         count how often each split of the main tree recurs
 *
 * Which sites feed the distance matrix is a parameter (`popstruct_tree_sites`):
 * the LD-pruned list from the structure stage, a MAF/genotype-only list, every
 * site in the merged pfile, or one MAF/genotype-filtered SNP per physical window.
 * The window mode does not estimate linkage disequilibrium. Resampling correlated
 * sites inflates bootstrap support, so the pruned list remains the default; the
 * other modes exist for the comparison and name their outputs with the mode tag.
 *
 * rapidnj's own -b bootstrap only applies to alignment input, not to a distance
 * matrix, so support comes from re-running NJ on resampled site sets here.
 *
 * The WAP panel has no outgroup, so the tree is midpoint rooted; the figure
 * legend must say so rather than implying an outgroup.
 *
 * Launch: partial_router.nf --partial_task popstruct_tree --mod popstruct_wap
 */

process ibs_distance_popstruct {
    tag "ibs distance: ${id}"
    label 'cpus_8'
    memory '48.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/ibs", mode: 'copy', pattern: "*.{mdist,mdist.id,log}"

    input:
    tuple val(id), path(pgen), path(psam), path(pvar), path(prune_in)
    path keep_file

    output:
    tuple val(id), path("${id}.ibs.mdist"), path("${id}.ibs.mdist.id"), emit: mibs
    path("${id}.ibs.log"), emit: logs

    script:
    // id carries the tree tag and is not a file prefix, so derive the pfile prefix
    // from the input path (plink2 appends .psam/.pvar itself).
    def pfile_prefix = pgen.toString().replaceAll(/\.pgen$/, '')
    """
    set -euo pipefail
    exec > ${id}.ibs.log 2>&1

    # --distance is a PLINK 1.9 flag: plink2 does not implement it. Convert the
    # tree's site set to a bed fileset first.
    #
    # '1-ibs' (writes .mdist), NOT 'ibs' (writes .mibs). 'ibs' is a *similarity*
    # matrix with 1 on the diagonal; using it as a distance places the most
    # similar samples furthest apart and silently inverts the tree.
    plink2 --pfile ${pfile_prefix} \\
        --extract ${prune_in} \\
        --keep ${keep_file} \\
        --make-bed \\
        --allow-extra-chr \\
        --threads ${task.cpus} \\
        --out ibs_input

    plink --bfile ibs_input \\
        --distance 1-ibs square \\
        --allow-extra-chr \\
        --out ${id}.ibs

    echo "matrix rows:\$(( \$(wc -l < ${id}.ibs.mdist) ))"
    """
}

process nj_tree_popstruct {
    tag "nj tree: ${id}"
    label 'cpus_4'
    cpus 4
    memory '32.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.nwk"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(id), path(mibs), path(mibs_id)
    val stem
    val min_support

    output:
    path "${stem}.nwk", emit: nwk
    path("${stem}.log"), emit: logs

    script:
    """
    #!/usr/bin/env python
    import subprocess
    import sys
    from pathlib import Path

    sys.stdout = open("${stem}.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.population.tree import (
        leaf_names,
        load_mibs,
        parse_newick,
        to_newick,
        write_phylip,
    )

    ids, matrix = load_mibs("${mibs}", "${mibs_id}")
    print(f"distance matrix: {len(ids)} samples")
    write_phylip(ids, matrix, "${stem}.phylip")

    # rapidnj: -i pd = PHYLIP distance matrix, -o t = newick, -x output file.
    subprocess.run(
        ["rapidnj", "${stem}.phylip", "-i", "pd", "-o", "t", "-x", "${stem}.nwk"],
        check=True,
    )

    text = Path("${stem}.nwk").read_text()
    print(f"leaves in tree: {len(leaf_names(parse_newick(text)))}")
    print(f"newick length: {len(text)}")
    """
}

process select_tree_sites {
    tag "tree sites: ${tree_id}"
    label 'cpus_4'
    cpus 4
    memory '32.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sites", mode: 'copy', pattern: "*.snplist"

    input:
    tuple val(tree_id), path(pgen), path(psam), path(pvar)
    path keep_file
    val maf
    val geno
    val window_bp
    val window_seed

    output:
    tuple val(tree_id), path("${tree_id}.sites.snplist"), emit: sites
    path "${tree_id}.sites.log", emit: logs

    script:
    // plink2 appends .psam/.pvar to the --pfile prefix, so the .pgen suffix has to
    // be dropped. An empty value means the filter is omitted entirely ('all' mode).
    // window_bp 0 keeps every site that passed the filters. A positive width keeps
    // one site per physical window after those filters, with no LD pruning.
    def pfile_prefix = pgen.toString().replaceAll(/\.pgen$/, '')
    def maf_opt = (maf == null || maf.toString().trim() in ['', 'none']) ? '' : "--maf ${maf} "
    def geno_opt = (geno == null || geno.toString().trim() in ['', 'none']) ? '' : "--geno ${geno} "
    def window_block = (window_bp.toString() == '0') ? """
    mv ${tree_id}.hq.snplist ${tree_id}.sites.snplist
    """ : """
    python - <<'PY'
import sys
from pathlib import Path

sys.path.insert(0, "${params.src_dir}/python")
from genetics.genomics.population.tree import read_pvar_positions, sample_one_per_window

keep = {line.strip() for line in open("${tree_id}.hq.snplist") if line.strip()}
variants = read_pvar_positions("${pvar}")
variants = variants[variants["id"].isin(keep)].reset_index(drop=True)
chosen = sample_one_per_window(variants, window_bp=int("${window_bp}"), seed=int("${window_seed}"))
Path("${tree_id}.sites.snplist").write_text("\\n".join(chosen) + "\\n", encoding="utf-8")
print(f"high-quality sites before the window draw: {len(keep)}")
PY
    """
    """
    set -euo pipefail
    exec > ${tree_id}.sites.log 2>&1

    # Site list for a tree that skips LD pruning. The cohort --keep is applied here
    # so the count matches the samples in the tree, and the filters are optional so
    # the 'all' mode can pass the merged pfile through untouched.
    plink2 --pfile ${pfile_prefix} \\
        --keep ${keep_file} \\
        ${maf_opt}${geno_opt}\\
        --write-snplist \\
        --allow-extra-chr \\
        --threads ${task.cpus} \\
        --out ${tree_id}.hq

    ${window_block}
    echo "sites for the tree: \$(wc -l < ${tree_id}.sites.snplist)"
    """
}

process bootstrap_site_lists {
    tag "bootstrap sites: ${id}"
    label 'cpus_1'
    conda "${params.user_dir}/miniconda3/envs/popstruct"

    input:
    tuple val(id), path(pvar), path(prune_in)
    val block_bp
    val replicates
    val seed

    output:
    path "bootstrap_*.snplist", emit: lists
    path "${id}.bootstrap_sites.log", emit: logs

    script:
    """
    #!/usr/bin/env python
    import sys

    sys.stdout = open("${id}.bootstrap_sites.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.population.tree import (
        block_bootstrap_sites,
        read_pvar_positions,
    )

    variants = read_pvar_positions("${pvar}")
    pruned = set(line.strip() for line in open("${prune_in}") if line.strip())
    variants = variants[variants["id"].isin(pruned)].reset_index(drop=True)
    print(f"pruned variants: {len(variants)}")

    block_bootstrap_sites(
        variants,
        block_bp=int("${block_bp}"),
        replicates=int("${replicates}"),
        seed=int("${seed}"),
        out_dir=".",
    )
    """
}

process nj_bootstrap_tree {
    tag "nj bootstrap: ${snplist.baseName}"
    label 'cpus_2'
    cpus 2
    memory '16.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"

    input:
    tuple val(id), path(pgen), path(psam), path(pvar), path(keep_file), path(snplist)

    output:
    path "${snplist.baseName}.nwk", emit: nwk

    script:
    // The tuple id is the tree tag, not a file prefix; take the prefix from the path.
    def pfile_prefix = pgen.toString().replaceAll(/\.pgen$/, '')
    """
    #!/usr/bin/env python
    import subprocess
    import sys

    sys.path.insert(0, "${params.src_dir}/python")
    from genetics.genomics.population.tree import load_mibs, write_phylip

    stem = "${snplist.baseName}"

    # --distance is PLINK 1.9 only, so convert this replicate's site subset to a
    # bed fileset first.
    subprocess.run(
        [
            "plink2", "--pfile", "${pfile_prefix}",
            "--extract", "${snplist}",
            "--keep", "${keep_file}",
            "--make-bed",
            "--allow-extra-chr", "--threads", "${task.cpus}",
            "--out", stem + ".input",
        ],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    subprocess.run(
        [
            "plink", "--bfile", stem + ".input",
            # '1-ibs' for distance; 'ibs' would write similarity and invert the tree.
            "--distance", "1-ibs", "square",
            "--allow-extra-chr",
            "--out", stem + ".ibs",
        ],
        check=True,
        stdout=subprocess.DEVNULL,
    )

    ids, matrix = load_mibs(stem + ".ibs.mdist", stem + ".ibs.mdist.id")
    write_phylip(ids, matrix, stem + ".phylip")
    subprocess.run(
        ["rapidnj", stem + ".phylip", "-i", "pd", "-o", "t", "-x", stem + ".nwk"],
        check=True,
    )
    """
}

process plot_popstruct_tree {
    tag "popstruct radial tree: ${id}"
    label 'cpus_2'
    cpus 2
    memory '32.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots/tree", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.summary.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    val id
    path tree_nwk
    path support_tsv
    path component_q   // may be the NO_Q sentinel when ADMIXTURE has not run
    val title

    output:
    path "${id}.nj.radial.png", emit: plots
    path "${id}.nj.support.summary.tsv", emit: info
    path "${id}.nj.plot.log", emit: logs

    script:
    """
    #!/usr/bin/env python
    import sys
    from pathlib import Path

    sys.stdout = open("${id}.nj.plot.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.population.tree_plot import (
        plot_radial_tree,
        summarize_support,
    )

    component = "${component_q}"
    if Path(component).name == "NO_Q":
        component = None
        print("no ADMIXTURE Q table; tips are drawn grey")
    else:
        print(f"tip colours from {component}")

    plot_radial_tree(
        "${tree_nwk}",
        "${id}.nj.radial.png",
        component_table=component,
        title="${title}",
        tip_style="${params.popstruct_tree_tip_style}",
        tip_length_frac=float("${params.popstruct_tree_tip_length}"),
        tip_linewidth=float("${params.popstruct_tree_tip_linewidth}"),
        ring_linewidth=float("${params.popstruct_tree_ring_linewidth}"),
    )
    summarize_support("${support_tsv}", "${id}")
    """
}

process annotate_nj_support {
    tag "nj support: ${id}"
    label 'cpus_2'
    cpus 2
    memory '32.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.{nwk,tsv}"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    val id
    path main_tree
    path replicate_trees
    val min_support

    output:
    path "${id}.nj.support.nwk", emit: tree
    path "${id}.nj.support.tsv", emit: support
    path "${id}.nj.support.log", emit: logs

    script:
    """
    #!/usr/bin/env python
    import sys
    from pathlib import Path

    sys.stdout = open("${id}.nj.support.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.population.tree import run_tree_summary

    replicates = sorted(str(path) for path in Path(".").glob("bootstrap_*.nwk"))
    run_tree_summary(
        "${main_tree}",
        replicates,
        "${id}",
        min_support=float("${min_support}"),
    )
    """
}

/*
 * Degeneracy site list for the trees.
 *
 * Reads the VEP coding masks and the matching exon pfiles, scores each Codons
 * row against the genetic code, applies a MAF floor, and writes ids in the
 * merged-pfile form (chr1A:523587). Only ids the merged pfile already carries
 * are kept, so plink2 --extract cannot miss. Four-fold degenerate sites are the
 * near-neutral set Cheng et al. 2024 used for both trees; 0fold is available
 * for the selected-site contrast.
 */
process select_degeneracy_sites {
    tag "degeneracy sites: ${id}.${tag}"
    label 'cpus_4'
    cpus 4
    memory '32.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sites", mode: 'copy', pattern: "*.snplist"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sites", mode: 'copy', pattern: "*.info.tsv"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    val id
    val tag
    path pvars, arity: '*'
    path masks, arity: '*'
    path pvar_merged
    val fold
    val maf_min

    output:
    tuple val(id), path("${id}.${tag}.snplist"), emit: sites
    path "${id}.${tag}.info.tsv", emit: info
    path "${id}.${tag}.sites.log", emit: logs

    script:
    def pvar_args = pvars.collect { it.toString() }.join(' ')
    def mask_args = masks.collect { it.toString() }.join(' ')
    """
    set -euo pipefail
    exec > ${id}.${tag}.sites.log 2>&1

    # Arguments carry the file lists; the heredoc body stays free of Groovy
    # interpolation so Python code and f-strings cannot collide with it.
    python3 - "${pvar_args}" "${mask_args}" "${pvar_merged}" "${id}.${tag}" "${fold}" "${maf_min}" <<'PY'
import sys

sys.path.insert(0, "${params.src_dir}/python")
from genetics.genomics.population.degeneracy import write_degeneracy_sitelist

pvar_paths = sys.argv[1].split()
mask_paths = sys.argv[2].split()
merged_pvar = sys.argv[3]
prefix = sys.argv[4]
fold = sys.argv[5]
maf_min = float(sys.argv[6])

universe = set()
with open(merged_pvar, encoding="utf-8") as handle:
    for line in handle:
        if line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 3:
            universe.add(parts[2])

print(f"merged pfile universe: {len(universe)} ids")
counts = write_degeneracy_sitelist(
    pvar_paths,
    mask_paths,
    prefix + ".snplist",
    fold=fold,
    maf_min=maf_min,
    universe_ids=universe,
    log=print,
)
print(f"site list: {counts}")
PY
    """
}
