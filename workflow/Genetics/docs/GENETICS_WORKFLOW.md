# Genetics Nextflow workflow (`workflow/Genetics/`)

**Documentation:** This file (`docs/GENETICS_WORKFLOW.md`) is the **only** narrative operator guide for this tree. Previous theme trees may live under `old/` for reference; **active** process libraries are **`modules/local/{genotype,dynamic,static,integrated}/`**.

This directory holds the **Genotype** branch of the pipeline: PLINK/PLINK2 preprocessing, per-mod processors, stats (Python/R via `src/`), **composed subworkflows** under `subworkflows/local/`, ops scripts under `subworkflows/tmp/ops/`, and **wheat** table/matrix analytics.

---

## Entry point and config

| Item | Role |
| --- | --- |
| `main.nf` | Anonymous top-level `workflow { }`: for non-`wheat_*` mods, builds `ch_vcf` via `check_input` from `subworkflows/local/entry/genetics_helpers.nf`, then dispatches on `params.mod`. For `params.mod` starting with `wheat_`, skips VCF input and runs `RUN_WHEAT_INTEGRATED` (`subworkflows/local/ref_study/watkins_ana.nf`). |
| `subworkflows/local/entry/genetics_helpers.nf` | `header()`, `helpMessage()`, and `workflow check_input` (VCF channel + summaries). |
| `subworkflows/local/plink/plink_genotype_modes.nf` | Composed workflows `RUN_V1_PLINK`, `RUN_TEST_PLINK`, `RUN_TEST_PLINK_CAMP`, `RUN_TEST_COMMON_THIN` (processor + stats only). Router-gap modules: `plink/analysis_extensions.nf`. |
| `subworkflows/local/entry/partial_router.nf` | Partial reruns via `--partial_task` (assess, stats redraw, wheat-from-plink). |
| `nextflow.config` | Default `params`, resource labels, conda hints. Pass with **absolute** `-c` when launching auxiliary scripts from arbitrary cwd. |

Typical invocation shape (full examples in **`doc/progress/`** — search `#### NF replay`):

```text
nextflow run <path-to>/workflow/Genetics/main.nf \
  -c <absolute-path-to>/workflow/Genetics/nextflow.config \
  --home_dir … --user_dir … --src_dir … --output_dir … --mod <mod> --job <job> [optional flags]
```

---

## Active `params.mod` values (`main.nf` router)

These branches are wired in the **anonymous** top-level workflow in `main.nf`. PLINK tracks below run end-to-end genotype processors plus stats; `wheat_*` modes run the integrated table/matrix workflow only (no VCF channel). Details: **Wheat integrated workflows** (section below).

| `params.mod` | Processor workflow | Stats |
| --- | --- | --- |
| `v1_plink` | `PLINK_PROCESSOR` (`plink_processor`) | `PLINK_STATS` (`plink_stats`) |
| `test_thin` | `TEST_PLINK_PROCESSOR` (`test_plink_processor`) | `TEST_PLINK_STATS` (`test_plink_stats`) |
| `test_camp` | `TEST_PLINK_CAMP_PROCESSOR` + **`params.camp`** TSV | `TEST_PLINK_STATS` |
| `test_common_thin` | `TEST_COMMON_THIN_PROCESSOR` (hard-filter + thin from `hf_*` params) | `TEST_PLINK_STATS` |
| `test_common_inter` | `TEST_COMMON_INTER_PROCESSOR` (exclude all-group-rare then thin; reuse merged pfiles when present) | `TEST_PLINK_STATS` |
| `test_common_inter_refchr` | Recode `test_common_inter` subgenome pfiles onto linear vmap4 chromosomes (chr3A = PLINK 13+14, …), republish `{A,B,D,Others}_test.plink2`, then full stats + along-chr r2=0.2 for `ld_along_chr_chromosomes` (default chr1–chr7 × A/B/D, one stacked PNG per subgenome). Source `--process_dir` defaults to `process/test_common_inter` (read-only). | `TEST_PLINK_STATS` + `variant_ld_r2_decay_along_subgenome_plot` |
| `test_wap_refchr` | Recode mixed-MAF `test_wap` subgenome pfiles onto linear vmap4 chromosomes (same maps as `test_common_inter_refchr`). Republish `{A,B,D,Others}_test.plink2` under `process/test_wap_refchr` — does not overwrite `test_wap` or `test_wap_common_refchr`. Rebuilds basic info + windowed unphased LD, then overall LD decay plus rare-rare / rare-common / common-common class plots. Source `--process_dir` defaults to `process/test_wap` (read-only). | `variant_ld_decay_plot` + `variant_ld_decay_rare_common_plot` |
| `test_wap_thin_refchr` | Random `--thin` of existing `test_wap_refchr` pfiles to **2–3M ABD sites** (`test_set_target_n` / `test_set_max_n`). One keep rate from the A+B+D total, applied to every chromosome (A/B stay larger, ~1M each; D smaller). Does not overwrite `test_wap` or `test_wap_refchr`. Then basic info + windowed LD + overall / class LD plots. Source `--process_dir` defaults to `process/test_wap_refchr`. | `variant_ld_decay_plot` + `variant_ld_decay_rare_common_plot` |
| `test_hex_thin` | Same 2–3M ABD target and one global keep rate on existing `test_hex` pfiles. Does not overwrite `test_hex`. Source `--process_dir` defaults to `process/test_hex`. | `variant_ld_decay_plot` + `variant_ld_decay_rare_common_plot` |
| `test_wap_common_refchr` | From `main_raw`: `--keep` WAP, `--maf test_wap_common_maf` (default 0.05), `--thin test_wap_common_thin_rate` (default 0.01895, ~2M sites), merge subgenomes, recode onto linear vmap4 chromosomes. Does not overwrite `test_wap`. Source `--process_dir` defaults to `process/main_raw`. Along-chr r2=0.2 for `ld_along_chr_chromosomes` (default chr1–chr7 × A/B/D; one stacked PNG per subgenome). | `variant_ld_r2_decay_along_subgenome_plot` (no full `TEST_PLINK_STATS`) |
| `test_wap` | `TEST_WAP_PROCESSOR` (`--keep` WAP sample_group, `--mac 2`, `--thin test_wap_thin_rate`; input `--process_dir` = `main_raw`) | `TEST_PLINK_STATS` |
| `test_wap_exon` | From `main_raw`: `--keep` WAP, `--extract bed0` of merged Lulab GFF **exon** intervals (`test_wap_exon_gff_type`), `--mac 2`, **no thin**. Merge A/B/D only (no organelle/unplaced exons). Basic info, no LD/MQ/popdep. Does not overwrite `test_wap`. Source `--process_dir` defaults to being required (`process/main_raw`). | none (VEP / SnpEff / burden via partials) |
| `wheat_*` | *(none — table/matrix integrated track)* | `integrated_wheat` (`modules/local/integrated/integrated_wheat.nf`) |

Single-table wheat modes use `wheat_table_input`; `wheat_gwas` / `wheat_kgwas` use dedicated genotype or k-mer + phenotype params (see **Wheat integrated workflows** below).

Any other `params.mod` causes `main.nf` to **exit 1** with a list of supported mods (no silent no-op).

### Included but not routed (known gap)

`analysis_extensions.nf` collects router-gap modules (`database`, `kinship`, `ps`, `GWAS`, `HAIL`) for future `main.nf` branches — they are **not** loaded by the active PLINK router. Track router-gap work in GitHub Issues.

### Process libraries (`modules/local/`)

**Active** Nextflow process definitions live under **`workflow/Genetics/modules/local/genotype/`**, **`.../dynamic/`**, **`.../static/`**, and **`.../integrated/`**. Shared DSL helpers live under **`.../infra/`**. Earlier copies or experiments may remain under **`workflow/Genetics/old/`**; new work should `include` from **`modules/local/...`** only. Cross-theme imports (e.g. GWAS pulling `format_vcf_plink` from genotype) use paths relative to the importing file under `modules/local/`.

**Infra library** (`modules/local/infra/`) — cross-cutting Groovy helpers (no `process` blocks):

| File | Contents |
| --- | --- |
| `infra/utils.nf` | Index / compose-only barrel (do not `include { def }` from here; use `infra_*.nf` directly) |
| `infra/infra_tools.nf` | Java setup, software/TIGER/samtools paths, `validatePaths` |
| `infra/infra_job_config.nf` | `getJobConfig`, calling/pop/chr config, `getVcfIdFromPath` |
| `infra/infra_tiger.nf` | TIGER JAR config, FastCall server population lists |
| `infra/infra_ref_v1.nf` | vmap4 IWGSC v1 chr maps, offsets, lengths, taxaBam paths |
| `infra/infra_plink_reuse.nf` | Merged test pfile reuse tuples (`hasMergedSubgenomeTestPfiles`, …) |

**Genotype processor library** (`modules/local/genotype/processor/`) — heavy `plink2` / TIGER / bcftools compute; workflows only in the barrel file:

| File | Contents |
| --- | --- |
| `processor/processor.nf` | Composed workflows `test_plink_processor`, `test_plink_camp`, `test_common_thin_processor`, `plink_processor`, `plink_preprocess`, `vcf_arrange_merge`, `vcf_bcftools_filter` |
| `processor/processor_vcf.nf` | VCF format, arrange, merge, `format_vcf_plink` |
| `processor/processor_test.nf` | Test subsampling and subgenome merge |
| `processor/processor_plink2.nf` | PLINK2 basic info, PCA, tag-SNP prune, CNV awk, LD matrices |
| `processor/processor_legacy.nf` | Legacy vcftools basic info |
| `processor/processor_depth.nf` | Population depth (TIGER): `calc_population_depth` (PopDepFull, per chr), `calc_population_depth_crosschr` (PopDepCrossChr), shared `popdep_tiger_gz_to_bgzip_tabix` (gzip → BGZF + tabix, label `popdep_bgz_tabix`) |
| `processor/processor_filter.nf` | Sample/variant PLINK filters; VCF v0 filters |
| `processor/processor_assess.nf` | Assess compute (`plink2_assess_debug_slice`, `quick_count`, `bcftools_qc_assess`) |

**Genotype stats library** (`modules/local/genotype/stats/`) — plotting and summarization only; no heavy `plink2` compute:

| File | Contents |
| --- | --- |
| `stats/stats.nf` | Composed workflows `test_plink_stats`, `plink_stats` (includes all sub-libraries below) |
| `stats/stats_variant.nf` | Variant QC, MAC, popdep, LD plot processes |
| `stats/stats_sample.nf` | Sample QC, kinship/IBS, PCA helper processes |
| `stats/stats_assess.nf` | Assess debug plot processes (`assess_plink_debug_plots`, `dumpnice_vcf_qc_assess`) |
| `stats/stats_integrated.nf` | Wheat integrated PLINK2 plot/report processes |
| `stats/stats_chr_report.nf` | Chr variant count tables and thin vs common-thin compare plots |

**Upstream genotype libraries** (not routed from `main.nf` yet — standalone entry scripts; composed in `subworkflows/local/upstream/raw_data_upstream.nf`):

| Path | Entry | Contents |
| --- | --- | --- |
| `genotype/calling/` | `calling/caller.nf` | FastCall3 workflows (`run_FastCall3`, `load_lib_files`) + `caller_prep.nf` / `caller_fastcall.nf`. Default jar **`TIGER_F3_20261028.jar`**. Logs on stderr; scan/scan2/scan3/scan4 VCF on stdout. Mods: `disc` → `blib` → `scan`; optional `vlib` / `clib`. `--mod scan_iac` starts from an existing `.lib.gz` (same entry as `scan_only`) and runs Java `-mod scan_iac`: same pileup parameters as `scan`, writes `{gen}/indiCounts/<taxon>/<chrom>_<binStart>_<binEnd>.iac.gz`, then stops (no genotype call, no VCF). Those `.iac.gz` files feed `scan2`, `scan3`, and `scan4`. `scan2` rewrites VCF from existing `.iac` (whole bin in RAM); `scan4` same job in 256-site windows; `scan3` sums source-taxa `.iac` AD. VCF filter: `--scan_midr` (default 0.2). This jar has no MaDR (`-n` is unrecognized) and no absolute MDC. Scan/scan2/scan3/scan4 pipe Java stdout through `bgzip -c` to `{gen}/VCF/chrNNN.vcf.gz`. `scan_iac` uses the same resources as `fastcall3_scan`. scan2/scan3: 32 CPUs, 640 GB + 128 GB/retry. scan4: 8 CPUs, 32 GB + 16 GB/retry (local executor 128 CPUs → up to 16 concurrent scan4). |
| `genotype/align/` | `align/align.nf` | `RUN_ALIGN_USB_TRANSFER` workflow; BAM USB transfer + MD5 (`align_transfer.nf`, `align_md5.nf`); BWA-MEM2 (`align_bwa.nf`) |

`caller.nf --tbm_set <name>` reads a prebuilt `<name>.{A,B,D,ALL}.taxaBamMap.txt`
set under `00data/05taxaBamMap` instead of concatenating per-population maps.
Jobs `all` and `rebuild` default to `final`; `--gen_tbm 1` overrides that default.

**Hail library** (`genotype/hail/`) — included as `HAIL` workflow (router gap; not wired in `main.nf`):

| File | Contents |
| --- | --- |
| `hail/hail.nf` | Composed workflow `HAIL` |
| `hail/hail_io.nf` | `vcf_to_mt_hail`, `filter_hail` |
| `hail/hail_stats.nf` | QC, kinship, PCA processes |
| `hail/hail_gwas.nf` | `hail_normal_gwas` |

**Genotype database library** (`genotype/database/`) — VCF → Hail MT + bcftools annotation helpers:

| File | Contents |
| --- | --- |
| `database/database.nf` | Composed workflow `database` |
| `database/database_build.nf` | `build_hail_from_vcf` |
| `database/database_annotate.nf` | bcftools annotate / tab / BED helpers |

**Static GWAS library** (`modules/local/static/gwas/`):

| File | Contents |
| --- | --- |
| `gwas/gwas.nf` | Composed workflow `GWAS` (legacy PLINK1 track) |
| `gwas/gwas_legacy.nf` | PCA, pheno/covar prep, PLINK1 / GAPIT / rMVP processes |
| `gwas/gwas_plink2.nf` | `plink2_gwas_glm`; `gcta_gwas` builds a dense GRM (`--bfile --make-grm`) then `--grm --pca` (default 3 PCs, `wheat_gcta_n_pcs`) |
| `gwas/gwas_plot.nf` | `plot_gwas_association`, `plot_gwas` |

**Include paths:** from `subworkflows/local/*/` use `../../../modules/local/...`; from `modules/local/genotype/*` use `../../infra/<file>.nf`. Partial reruns: launch `subworkflows/local/entry/partial_router.nf` with `--partial_task`, or `include` the smallest `partial/*.nf` / module sub-file.

---

## Important `params` (from `nextflow.config`)

| Parameter | When to set | Notes |
| --- | --- | --- |
| `process_dir` | Reuse prebuilt per-chromosome or merged test pfiles | When merged `A_test.plink2` … `Others_test.plink2` exist under `{process_dir}`, most test processors **skip** thin/merge and rebuild basic info + LD only. **`test_common_inter_refchr`** reads merged pfiles as source (default `process/test_common_inter`). **`test_wap_refchr`** recodes mixed-MAF `test_wap` (default `process/test_wap`) onto linear chroms and publishes under `process/test_wap_refchr`. **`test_wap_thin_refchr`** thins `test_wap_refchr` to 2–3M ABD sites with one keep rate (default source `process/test_wap_refchr`). **`test_hex_thin`** does the same from `process/test_hex`. **`test_wap_common_refchr`** extracts from per-chr `main_raw` pfiles (default `process/main_raw`; `--keep` WAP, `--maf`, `--thin`) and publishes recoded pfiles under `process/test_wap_common_refchr` — it does not overwrite `test_wap` or `main_raw`. See **`doc/project_knowledge/domain/data_publish_tree.yaml`**. |
| `mq_dir` | Site MQ reference (partial only) | Frozen **`chrNNN.site_mq.{ref,calls}.*`** at the root of `/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_pileup_mq`. Built once via **`--partial_task abstract_mq_50_bams --job test_plink`**; skipped when refs exist (`mq_force_rerun=false`). Downstream Python: `genetics.genomics.variant.mq.site_mq_ref_path()`. |
| `popdep_dir` | Population depth reference (partial + test annotate) | Frozen grids **`v1_popdep/site/chrNNN.popdep.txt.bgz`** (+ `.tbi`) under `/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_popdep`. keep60/keep80 BEDs and `checkpoint.bin` sit in that same directory. `popdep_dir` remains `process/main_raw` for the VCF gate. Readers use `popdep_density_dir` and `popdep_publish_dir` (both default to `v1_popdep`); a `site/` directory is preferred over legacy `variant/`. Legacy plain `*.popdep.txt` is still accepted for reuse/skip. Built once via **`--partial_task main_raw_popdepth --mod main_raw_popdepth --job test_plink`** (default **`PopDepCrossChr`** in **`TIGER_PD_20260619.jar`**: one pass over **`all.ALL.taxaBamMap.txt`** (FastCall-style 3-column map; per-chr **`all.{A,B,D,ALL}.taxaBamMap.txt`** for PopDepFull); length file **`Chr\\tLength\\tnTaxa`**; **`popdep_crosschr_threads`** default 16, **`popdep_crosschr_memory_gb`** default **640** (relativeDepth in 20260619); **`popdep_tiger_memory_gb`** default **640** for PopDepFull; **`popdep_crosschr_taxa_order`** (`interleave` \| `shuffle` \| `sorted`, TIGER `-o`); optional **`popdep_min_mapq`** (TIGER `-g` / samtools `depth -q`, default **0**; **`TIGER_PD_20260818.jar`**); optional **`popdep_crosschr_checkpoint_dir`** + **`popdep_crosschr_checkpoint_interval`** (TIGER `-k` / `-ci`, resume with same paths); override **`--popdep_tiger_app PopDepFull`** for per-chr scans); skipped when refs exist (`popdep_force_rerun=false`). Test modes extract **`process/{mod}/variant/{A,B,D,Others}.popdep.info.tsv`** via `annotate_subgenome_variant_popdep` (tabix lookup). Python: `genetics.genomics.variant.popdep.popdep_chr_ref_path()`. Bench: **`popdep_taxa_bam_file`**, **`popdep_chr_list`**, **`popdep_tiger_max_forks`** — see **`10stats.genome/10run_popdep_head2head/`**. |
| `test_site_target_bp` | **`test_site` mod** (tmp build) | Random genome site panel size (default **10_000_000** bp). Build via **`subworkflows/tmp/test_site_build.nf`**; popdep-only stats via **`test_site_popdep_stats.nf`**. Panel + popdep sidecar under **`process/test_site/sites/`**; variant pfiles under **`process/test_site/variant/chrNNN.site.plink2`**. Stats plots highlight **`Is_Variant`** sites (grey vs red). |
| `test_popdep_target_bp` | **`test_popdep` mod** (tmp build) | Random **100_000_000** popdep sites (not variants). Build + class-coloured popdep plots via **`subworkflows/tmp/test_popdep_build.nf`** only — no pfile extract, no variant stats. Classes: **gap** (AGP BED), **repeat** (IWGSC v1.0 CLARITE TE GFF), **gc** (extreme-GC 1 kb windows from the v1.0 FASTA; IWGSC does not ship a GC track), **cnv** (1 Mb mapq_bin_popdep bins with `cnv_frac ≥ 0.2`; IWGSC v1.0 has no CS CNV track), else **normal**. Publish **`process/test_popdep/{annotation,sites}/`** and **`stats/test_popdep/`**. Plots: mean-depth + relative-mean histograms; Depth and RelativeDepth SD/CV vs mean JointGrids. To invert June CrossChr **zero-padded nTaxa** on those site tables (44 chr → n=500; chr032 unchanged) and redraw plots, use **`subworkflows/tmp/test_popdep_ntaxa_rescale.nf`**. Plot-only redraw from existing sites: **`subworkflows/tmp/test_popdep_class_replot.nf`**. |
| `sample_ploidy_plots` | Ploidy-coloured sample plots | Extra `*.ploidy.png` versions of the per-subgenome PCA, LD-pruned PCA, IBS MDS and reference-IBS plots, coloured by genome formula (`AA`, `SS`, `DD`, `AABB`, `AABBDD`) instead of `Group` — `ABD`, `HZNU`, `Nature`, `WAP` and `Watkins` share the `AABBDD` colour. Default `null` → on for `test_common_inter` and `test_common_only` only; set `true` to add them to any other mod. Written by `plot_population_structure`, `plot_ibs_matrix_mds` and `safe_ref_ibs_stats` (`sample_plink1_pca_plot`, `sample_plink1_pca_ld_plot`, `sample_ibs_mds_plot`, `sample_ref_ibs_stats`). |
| `camp` | **`test_camp` only** | Path to cohort map TSV (e.g. `camp_vmap4_map.tsv`). Required for that mod. |
| `chr` | Optional | Comma-separated chromosome filter after job config builds the VCF channel. |
| `wheat_table_input`, `wheat_gwas_*`, `wheat_kgwas_*` | **`params.mod` starts with `wheat_`** | See **Wheat integrated workflows** below. Requires `user_dir` for the `stats` Conda env (same as genotype stats processes). |

Hard-filter / common-thin tuning for `test_common_thin` uses `params.hf_maf`, `params.hf_geno`, `params.hf_thin_rate` (see `nextflow.config`; retune and log when cohort policy changes).

---

## Output layout (test jobs)

For test modes (e.g. `params.job` = `test_plink` while `params.mod` is `test_thin` / `test_camp` / `test_common_thin`), **`params.job`** is the **top-level** folder under `params.output_dir`. Genotype outputs go under **`{output_dir}/{job}/process/{mod}/`** (sample, variant, info, logs, etc.). Stats outputs go under **`{output_dir}/{job}/stats/{mod}/`** (plots, thresholds, info, logs). Assess debug (`partial_router.nf --partial_task assess_plink`) uses the same trees: compute artefacts under **`process/{mod}/`**, plots and summary tables under **`stats/{mod}/`**. Wheat plots/tables from merged PLINK2 (`partial_router.nf --partial_task wheat_from_plink` / `WHEAT_STUDY_FROM_PLINK`) publish under **`{output_dir}/{job}/stats/{plink_source_mod}/{wheat_task_mod}/`** (e.g. `stats/test_thin/wheat_pca_tsne/{info,plots}`). Table-only `wheat_*` modes from **`main.nf`** use **`{output_dir}/{job}/stats/{params.mod}/{info,plots}`**. Tool products (GLM, GRM, CNV calls) go under **`{output_dir}/{job}/process/{mod}/compute/`**. There is no `{job}/integrated/` publish tree. Do not encode `mod` by changing `params.job` alone—the pipeline uses **`params.mod`** under those trees where applicable.

---

## Composed subworkflows (`subworkflows/local/`)

| Folder | Files | Role |
| --- | --- | --- |
| `entry/` | `genetics_helpers.nf`, `partial_router.nf` | `main.nf` helpers; partial rerun router (`--partial_task`) |
| `plink/` | `plink_genotype_modes.nf`, `analysis_extensions.nf` | PLINK router workflows; router-gap module index |
| `ref_study/` | `watkins_ana.nf` | `RUN_WHEAT_INTEGRATED`, `WHEAT_STUDY_FROM_PLINK`, `RUN_WHEAT_FROM_PLINK` |
| `upstream/` | `raw_data_upstream.nf` | `RUN_ALIGN_USB_TRANSFER`, `run_FastCall3` |
| `partial/` | `partial_assess.nf`, `partial_stats.nf` | Assess + stats partial workflow bodies |

---

## Auxiliary scripts (`subworkflows/tmp/`)

**Partial reruns** — one entry, no per-task duplicate scripts under `workflow/Genetics/tmp/` (removed 2026-06-09):

```bash
nextflow run /data/home/tusr1/git/script/workflow/Genetics/subworkflows/local/entry/partial_router.nf \
  -c /data/home/tusr1/git/script/workflow/Genetics/nextflow.config \
  --partial_task ld_redraw --mod test_thin --output_dir … --job test_plink …
```

**VCF tabix** (`subworkflows/tmp/vcf_tabix.nf`): `tabix -p vcf` on existing bgzipped `chrNNN.vcf.gz` under `--vcf_dir`. Publishes each `.tbi` beside the source VCF and skips a chromosome that already has a non-empty index. One chromosome at a time (`--tabix_max_forks`, default 1). This is the index-only launch; `format_vcf_bgzip_idx` is not wired as an entry and re-bgzips the VCF when tabix fails.

**WAP panel rebuild** (`subworkflows/tmp/wap_f3_panel_extract.nf`, chained by `wap_f3_chain.sh`): panel F is the median `plink2 --het` F on one chromosome per subgenome (chr002 A, chr004 B, chr006 D, chr000 Others; MAF ≥ 0.05, MAC ≥ 5, `--thin 0.02`, seed 42) and is written to `process/v1_filtered/sample/{A,B,D,Others}.f_panel.txt`. One plink2 read of each `main_raw` chromosome then applies the all-sample MAC ≥ 5 / PopDep keep80 / excess-het P > 1e-6 keep-list, then `--keep` WAP and `--mac 1`. Exon (`test_wap_f3_exon`, A/B/D) is not thinned. Common (`test_wap_f3_common_refchr`) uses `--maf 0.01` and `--thin` `test_wap_common_thin_rate`, then linear chromosomes. Pass counts go to `process/v1_filtered/variant`. The chain then runs mean and year+replicate BLUE GWAS for plant height and days to heading. It does not rewrite `test_wap_exon` or `test_wap_common_refchr`.

**`test_wap_f3_refchr`** (`subworkflows/tmp/wap_f3_refchr_extract.nf`) is that common extract without `--maf 0.01`. It recomputes the same four F values into `process/v1_filtered/sample`. `--thin 0.003564` targeted about 5 million panel-pass sites on the previous panel (1,402,700,672 × 0.003564) and needs refitting after the new VCF filter. Then the same WAP `--mac 1` and linear-chromosome recode. It does not rewrite `test_wap_f3_common_refchr` or `test_wap_refchr`.

**`test_hex_f3_refchr`** reuses the same entry with `--wap_keep test_hex/test_hex.keep --refchr_mod test_hex_f3_refchr`, so the panel filter, `--mac 1` and thin rate stay identical and only the sample set changes (7,138 hexaploid samples: WAP, Watkins, IPK/Nature, HZNU, ABD). Published A/B/D/Others total 4,799,038 sites.

**Library saturation** (`subworkflows/tmp/wap_site_saturation.nf`): `plink2 --geno-counts` on a published library set plus a thinned discovery set, then `genetics.genomics.variant.site_saturation` computes the expected polymorphic site count for N = step..max samples. Publishes `stats/<mod>/{plots,info,logs}` as `<label>.saturation.{tsv,png}`. Launched once per set: `--mod test_wap_f3_refchr --total_samples 2012` (library `test_wap_f3_refchr`, discovery `test_wap`), `--mod test_hex_f3_refchr --total_samples 7138` (library `test_hex_f3_refchr`, discovery `test_hex`, `--sample_size_max 7100`), and the same two commands with `--mod test_wap_refchr` / `--mod test_hex_refchr` for the sets without the panel filter. `--annotate_sample_size N` adds a vertical reference line with each series' percentage of the full library (and, on the discovery figure, the share of the all-sites total); the hexaploid pair is published with `--annotate_sample_size 2000`.

**Library comparison** (`subworkflows/tmp/site_saturation_compare.nf`): overlays the MAC ≥ 1 share of two library sets on one axis, so panel-filtered and unfiltered builds of the same cohort are comparable regardless of their differing site counts. `--label_a/--prefixes_a` and `--label_b/--prefixes_b` name the two sets (also the TSV column suffix), `--stem` names the outputs; publishes `stats/<mod>/{plots,info,logs}` as `<stem>.{png,tsv}` (the TSV holds `n_sites_<label>` and `pct_mac1_<label>` per N). Both series are point-line plots with one marker per computed sample size (50-sample steps): the first set (blue circles) is semi-transparent and drawn on top, the second (red squares) a solid line underneath, so overlap blends into one tinted stroke and a stretch of pure blue or pure red marks where the two disagree. Current pair: `--mod site_saturation_compare`, labels `wap_f3`/`wap` and `hex_f3`/`hex`, stems `wap_library_mac1_f3_vs_nof3` and `hex_library_mac1_f3_vs_nof3`. `stats/saturation_uncertainty` was removed 2026-12-02; `saturation_uncertainty_publish.nf` no longer publishes.

**Combine merge-gate design** (`subworkflows/tmp/combine_gate_design.nf`): turns the published per-pair 1 Mb window scan (`stats/<mod>/plots/pair_plots*/bins.<sg>.tsv`) into the figures and tables that fix the two combine gates. The window `low` (the 1 Mb hom-SNP IBS at or below which a window is "low IBS") is read off the duplicate noise floor and its informative-site strata; the genome bar is read off the trade-off curve against random pairs (null), the released merge/keep-apart pairs (reference overlay only) and Watkins (independent positive set). Per mod it publishes grouped-bar distributions in the same style as the published `*.combine_ibs.homsnp.by_ploidy.*.vs_random.hist.png` figures — `stats/<mod>/plots/all.sample.combine_gate.window_ibs.{hist,vs_keep,near_one.hist,density_ratio,tail.hist,by_ncomp}.png` (the tail frames use log density, because a duplicate's windows pile up at 1.0), `...genome_ibs.<label>.<ploidy>{,.zoom}.png` (zoom = the decision band, default 0.98-1.0), `...genome_ibs.<label>.watkins.png` (Watkins as its own panel as well as its own colour), `...bar_tradeoff.png` and `...segment_rate.<label>.<N>Mb.png` — plus the matching `info/*.tsv`. The window threshold is read off `window_ibs.near_one.hist.png` and its companion `window_ibs.density_ratio.png`: the ratio is `fail_share / dup_share` per 0.0005-wide band near 1.0 (shares over every tested window, with IBS exactly 1.0 left out of the bins because identical windows carry no information), and the band where that ratio crosses parity going down from 1.0 is the window crossover recorded in `info/*.window_ibs.crossover.tsv`; A fourth stage drops the `low` threshold entirely (`...ibs1_runs.*`): hom-SNP IBS is quantised by 1 / n_comp, and a 1 Mb window holds a median of ~130 informative sites (quantile step 0.0077, and no window reaches the 500 sites needed to resolve 0.998), so nothing lies between ~0.998 and 1.0. Instead a window whose IBS is exactly 1.0 is trusted whatever its site count, identical windows are chained across one tolerated gap that must still reach `--gate_bridge_mins` (the genome bar, one value per test set), and only the longest stretch left over is judged. The window rule is `--gate_mismatch_caps` (default `0,1,2`), a ceiling on mismatched homozygous sites per window, which is the resolution-free form because the ~4e-4 site error rate is a per-site quantity; `--gate_good_floors` is kept as the IBS-floor form but is not resolution-free - at 1000 informative sites an IBS floor of 0.995 still admits 5 mismatches, about 12x the error rate - and both lists feed one table tagged by a `rule` column: exactly 1.0 is too strict because a duplicate's non-identical windows sit at mean 0.990 with p10 0.983 - a few mismatched homozygous calls, not a different genome - and `test_common_only` has 21.6 % such windows against 6.1 % on `test_common_inter`, so at floor 1.0 it retains only 11 of 364 duplicates while 0.985 retains 219. `--gate_close_bad_gap_windows` (default 0) closes the bad side symmetrically; it is measured to work the other way and shorten nothing, so it stays off. Note that a raw count of leftover stretches is dominated by single-window noise (a duplicate still has a median of ~67 stretches over 2 Mb), so a count gate is only meaningful above ~5 Mb. The cross-test-set comparison used to go to `stats/combine_gate_design/{plots,info}`; that directory was removed 2026-12-02 and `combine_gate_compare` is no longer called. The two gates are also published together (`plots/*.<rule>.ibs1_runs.{total,longest}_bad_mb.stacked.png`): a stacked histogram of the bad-stretch length over all 891 combine pairs, released merge against keep-apart. `total_bad_mb` spans three decades, so it ships in five axis/binning combinations - log x log (the default), `.linear`, `.xlog`, `.ylog`, and `.linear.1_1000mb` (an explicit 1-1000 Mb linear band where both populations still overlap; values outside the band are pooled into the edge bins and the label reports how much) - because each answers a different question: the log frames show the separation, the linear one shows where the absolute mass sits. A linear frame ends at the 99.5th percentile of the plotted values with everything above pooled into the final bin (stated in the axis label), because a ceiling wide enough for the longest tail leaves every bar in the first two slots. The figure exists because the two gates are strongly correlated - `longest_bad_mb` alone reaches an AUC of 0.94-0.97 as a ceiling - so they must be combined as `genome >= high OR (genome >= low AND longest bad <= X)`, not as an AND: an AND stacks two monotone filters and costs two thirds of the duplicates for no precision gain, while the OR lets the loose bar plus a clean structure rescue pairs whose genome-wide mean was dragged down by one block (13 extra duplicates on `only`, 16 on `inter`). `--gate_three_genome_metric` (`pooled` default, or `mean` / `worst`) selects which genome-wide reduction the bar is read on. The identical-run stage publishes all three per pair (`genome_worst`, `genome_mean`, `genome_pooled`, plus `worst_subgenome`), because the choice is a gate policy rather than a computation. `pooled` is `sum(n_match) / sum(n_comp)` over every shared subgenome, i.e. the site-weighted genome-wide identity, and it is the default because the `worst` reduction - a minimum over three noisy per-subgenome numbers - is supplied by whichever subgenome happens to be worst: on `test_common_only` that is B for 59 % of hexaploid pairs, on `test_common_inter` it is A for 64 %, and splitting the chromosomes in half names a different worst subgenome for ~45 % of pairs (argmin stability 54.6 % / 64.3 %). Split-half reproducibility is 2.3x worse for `worst` (median |delta| 0.0023 vs 0.0010 on `only`), and cross-test-set consistency is r = 0.998 for `pooled` against 0.82 for `worst`, so a pooled bar is close to a property of the pair rather than of pair x site set. At `pooled >= 0.996` with the caps the gate retains 281 released hexaploid merges and admits 8 keep-apart pairs, against 272 (271 + 1) for the earlier `worst >= 0.996`. The pooled bar's floor is set from the segment-cap band rather than from the raw cliff: the hexaploid pairs that clear `total <= 400 AND longest <= 5` have `pooled >= 0.99614` (p1 0.9965), so a bar at 0.997 cuts through their own distribution and costs 28 merges to remove 8 borderline keep-apart pairs, while 0.996 costs none and still rejects 478 of the 489 keep-apart pairs by itself. Below that the bar is inert: 0.980-0.995 all return the same 281 merges because the caps have already taken everything the bar would. The division of labour is worth stating - on the keep side the bar does almost all the rejecting (478 of 489 at 0.996, with the caps adding only 3), while on the merge side the caps do most of the discarding (57 of the 73 lost). Note one circularity: `mean` scores AUC 1.0000 against the v1 labels on `inter`, i.e. the v1 release is itself a mean-subgenome cut on that set, so label-referenced comparisons structurally favour `mean`/`pooled` and the label-free evidence (split-half, argmin stability, Watkins retention) is what should carry the decision. AA and DD have a single subgenome, where all three reductions coincide. **Diploid policy (deliberate, not incidental): AA does not merge.** The AA maximum over all 4 560 AA pairs is 0.9952 on `test_common_inter`, so the pooled bar of 0.996 excludes AA structurally - and v1's own cut (`inter` mean > 0.999) could never have merged an AA pair either, which means v1's `zero AA merges` was a threshold artefact rather than a result. The two AA candidates do look duplicate-like on structure (28 / 25 Mb bad out of 4 937 Mb tested, longest 1-2 Mb, top two of 4 560 with a 0.0024 gap to the third), but with no AA positive control a bar that admits them cannot be validated, so they stay unmerged. The corollary matters operationally: **lowering the global bar below 0.9952 would silently start merging those two pairs**, at which point the decision has to be retaken rather than inherited. DD is kept at the same bar even though its identity null reaches 0.9997 (89 of 179 700 null pairs sit above the DD positives) - what carries the three DD merges is structure (`total <= 2 Mb`), not the bar, and `0.9993 / total<=10 / longest<=3` returns the same 3 / 0 with more margin. For both diploids `longest <= 5` and `total <= 400` are inert: every diploid pair is at `longest <= 2 Mb` and `total <= 35 Mb`, so relaxing either changes nothing. The bar is also published per ploidy (`info/*.genome_bar_sweep.by_ploidy.tsv`, `plots/*.bar_by_ploidy.{dup,fail}.png`), because the pooled sweep hides that each class sits at its own IBS level: on `test_common_only` an AABBDD bar of 0.996 keeps 302 of 354 released duplicates and admits 1 of 489 keep-apart pairs, while on `test_common_inter` the same bar keeps 354 and still admits 132, so the bar only discriminates AABBDD on `only`. `--gate_mods/--gate_labels` pair each test set with a short label, `--gate_lows/--gate_min_runs/--gate_bars` set the grids, and `--gate_cache_dir` keeps one bin pickle per stage so a rerun skips the 12 M-row reload. The released `merges` column is never used as ground truth: AUCs computed on the scale that produced the release are circular and are reported as such.

**Three-gate view** (`combine_gate_three`, `--gate_three_only`): the last stage plots the three quantities that would have to be gated together - `total_bad_mb`, `longest_bad_mb` and `genome_worst` - on one set of axes, because each is a summary of the same bad-stretch list and the pairwise 2-D panels cannot show that they are largely redundant. It publishes `stats/<mod>/plots/all.sample.combine_gate.<label>.<rule>.three_gate.<ploidy>.view{1,2,3}.png` (the same cloud from three camera angles, with the candidate ceilings drawn as translucent planes), the three pairwise projections `...{total_bad_mb_vs_longest_bad_mb,total_bad_mb_vs_genome_worst,longest_bad_mb_vs_genome_worst}.png` plus a `.final_gate.png` copy of each coloured by the decision instead of by the v1 release (passing pairs blue, failing muted grey and drawn underneath; the title carries the pass count), and two tables in `stats/<mod>/info/`: `...three_gate.<ploidy>.grid.tsv` (how many of each reference population clear every combination of caps) and `...three_gate.<ploidy>.bins.tsv` (each metric binned with its released merge/keep split, which is how the natural cliff is read without trusting the label). `--gate_three_ploidies`, `--gate_three_rules`, `--gate_three_total_caps`, `--gate_three_longest_caps` and `--gate_three_bars` set the verdict grid; `--gate_three_candidate_total` / `--gate_candidate_longest_by_ploidy` / `--gate_three_candidate_bar` (defaults `400` Mb / `AABBDD=8,AABB=5,DD=5,AA=5` / `0.996`) are the one candidate gate drawn on every panel (the longest ceiling is per ploidy, because the same megabase count does not mean the same thing at 2x, 4x and 6x; `--gate_three_candidate_longest` is the fallback for a ploidy missing from the map): as translucent cutting planes in the 3-D views (the cloud has to be judged against which side of all three planes it sits on, which a grid line cannot show) and as labelled guide lines in the three 2-D projections, so all four panels cut at the same place. Both length axes are **linear**, not logarithmic: the decision band is 0-400 Mb on the total and 8 Mb on the longest block, and a log axis gives two decades of width to the keep-apart tail that is not ambiguous while squeezing that band into a sliver. Each axis is windowed instead (`--gate_three_display_total` 1000 Mb, `--gate_three_display_longest` 100 Mb; `0` draws the full data range), pairs past the window are pooled at its edge so they stay visible, and the axis label states how many were pooled. The longest window is not a preference: on `only`/AABBDD it reaches 652 Mb, which on a full linear axis would flatten the 8 Mb ceiling against the frame. `--gate_three_display_genome_min` (default 0.9) floors the genome axis on the same terms: the bar is read in the 0.99-1.0 band and everything below ~0.95 is unambiguously keep-apart, so the full 0.17-1.0 span spends most of the axis on a region that never carries the decision (`0` draws the full range). Each cutoff is bound to the axis it is actually drawn on in each panel — the candidate gate is keyed by metric, not by the 3-D axis — so in the `longest vs genome` projection the longest ceiling is a vertical line, not a horizontal one. `--gate_three_only` skips the design stages and redraws from the already-published `*.ibs1_runs.per_pair.tsv`. On `test_common_only` AABBDD at `mismatch<=2` the three caps are **not** additive: `genome >= 0.996` alone keeps 302/354 released duplicates and admits 1/489 keep-apart pairs, `total <= 300` does the same (301/1), but the AND of all three keeps only 261/354 for the same 1 admitted pair, because a tight `longest <= 5` is satisfied by distributed noise - the keep-apart pairs between genome 0.994 and 0.996 have a 3-8 Mb longest block and a 238-621 Mb total, so the length cap buys nothing and discards the duplicates whose bad windows are clustered into one 10-20 Mb assembly block. The cap that does carry information is the total, and only as a rescue branch: `genome >= 0.996 OR (genome >= 0.994 AND total <= 300)` keeps 313/354 and still admits that same single pair.

**Threshold relaxation** (`combine_gate_relax`, `--gate_relax`): asks whether the longest-block and genome-bar caps can be loosened, one knob at a time. Each sweep holds the other two caps at their candidate values, so the swept quantity is the only thing deciding a pair's outcome; holding all three free instead would confound the reading, because `total` and `longest` are summaries of the same bad-stretch list. Per ploidy it publishes `stats/<mod>/info/all.sample.combine_gate.<label>.<rule>.relaxation.<ploidy>.sweep.tsv` (pass / released-merge / released-keep counts per cap) and `stats/<mod>/plots/...relaxation.<ploidy>.{longest_bad_mb,genome_pooled}.{zoom,wide,is_deciding}.png`. Three figure kinds per metric because they answer three different questions: `wide` shows where the whole population sits, `zoom` is the band the cap is chosen in (0-15 Mb on the longest block, 0.99-1.000 on the bar), and `is_deciding` plots only the pairs that already clear the other two caps - that subset, not the full population, is what the cap actually decides on, so it reads directly as "move this line and these pairs change side". The candidate and the next looser alternatives are drawn as guide lines, picked from the sweep's own distinct outcomes rather than as round numbers. Every bar frame is published twice, log-count and `.linear_y`: the keep-apart population has a tall spike just under 1.0, so only a log count axis shows the merge bars at all, while only a linear one shows where the mass actually sits. The two frames disagree about out-of-frame pairs on purpose - `wide` pools them into the edge bins so the bars stay additive (and says how many), while `zoom` drops them and states the count, because 385 of the 843 hexaploid pairs sit below 0.99 and piling them into the 0.99-1.000 frame's first bar would draw a spike that is not a mode. Result on `mismatch<=2`: **the longest cap is the one worth relaxing, and only for hexaploids.** On `only`/AABBDD at `total <= 400` and `pooled >= 0.996`, moving `longest` from 5 Mb to 10 / 20 / 30 Mb takes the verdict from 281 duplicates + 8 keep-apart pairs to 316+8 / 326+8 / 329+8, i.e. **+45 duplicates and no extra keep-apart pair at 20 Mb**, and dropping the cap entirely adds three more; `longest <= 5` was discarding duplicates whose only non-identical region is a single 6-20 Mb assembly or mapping block. The bar cannot be relaxed: at 0.9955 (or anything down to 0.980) the verdict is the same 281 + 8 on the tight caps and 281 + **10** on a loose longest cap - loosening it recovers no duplicate and admits keep-apart pairs, while *raising* it to 0.997 costs 28 duplicates to remove those 8. Tetraploids are the opposite case: on `only`/AABB a 5 -> 6 Mb longest cap gains 1 duplicate and 2 keep-apart pairs, so it stays at 5 Mb, and the bar is likewise pinned (0.996 gives 6+11, and every looser bar gives 6+13). Diploids never merge: at `inter` DD is 3+0 at both candidate caps, and AA has no released merge at all, so its sweep table is header-only and no figure is drawn (the stage emits its plots as `optional`). Operationally: `--gate_candidate_longest_by_ploidy = AABBDD=8,AABB=5,DD=5,AA=5` (8 Mb takes 304 duplicates + 8 keep-apart pairs, i.e. +23 duplicates over 5 Mb for no extra keep-apart pair; 20 Mb would add 22 more and still no keep-apart pair, but 8 Mb sits at the shoulder of the merge distribution rather than out in its tail, so it keeps margin for a future test set), and `total <= 400` / `pooled >= 0.996` everywhere.

**Judged bad share** (`combine_gate_judged`, `--gate_judged`): `total_bad_mb` is a geometric length, so a window that carries too few informative sites to be scored still lands in it - inside a stretch it is counted as bad, and at 0-2 mismatches out of very few sites it can even count as continuous. Neither is evidence of anything, and the bias runs with coverage rather than with relatedness. The identical-run stage therefore also publishes a **judged** accounting next to the span-based one: `judged_mb` (windows whose own site count cleared the threshold), `bad_judged_mb` (judged windows that no chained run covers), `longest_bad_judged_mb`, and `bad_frac_judged = bad_judged_mb / judged_mb`, i.e. exactly `bad / (bad + continuous)` over what could be scored. The previously published `tested_mb` is renamed `span_mb` because it never meant tested-only: it is the geometric span of every window the pair has, and the misleading name is what made the span-based length look like a coverage-corrected quantity. This stage publishes the distribution of that share per ploidy and rule - `stats/<mod>/plots/...judged_bad_share.<ploidy>.ibs1_runs.bad_pct_judged.stacked.png` (0-100 %, 1 % bins), `...stacked.zoom.png` (0-`--gate_judged_display_pct`, log count axis), `...stacked.zoom.linear_y.png` (0-`--gate_judged_zoom_pct`, default 10 %, counts drawn as they are; with `--gate_judged_zoom_drop_outside` (default on) the pairs above that ceiling are left out of the histogram instead of pooled into the last bar, and the axis label and title state how many - a share has a long right tail, 350 of the 843 hexaploid pairs on `only` sit above 10 % at `mismatch<=2`, so a pooled bar fits the count axis to the tail and squeezes the band the frame exists for into a few pixels; `--gate_judged_only` re-renders this stage alone from the published `*.ibs1_runs.per_pair.tsv`). Both zooms bin at `--gate_judged_zoom_bin_pct` (default 0.1 %) rather than the full frame's 0.5 %, because the share is quantised by the window count: a pair's value moves in steps of 1 / n_tested, about 0.011 % at 12 400 hexaploid windows, so a 0.5 % bar spans ~45 quanta and merges values that are genuinely different. At 0.1 % the distribution resolves into clear local maxima (roughly 0.5 %, 1.4 %, 2.0 %, 2.6 %, 3.2 % on `only`/AABBDD) that the coarse frame showed as one smooth ramp and `...vs_span_share.png` (the span share on x against the judged share on y, with `y = x` drawn) - plus `stats/<mod>/info/...judged_bad_share.<ploidy>.sweep.tsv` (`--gate_judged_caps`, the other two caps held at their candidates). `--gate_judged_candidate_share` (fraction, e.g. `0.03`) adds the candidate line; empty draws only the caps where the verdict changes. The comparison panel is the point of the stage: a point on the diagonal means the extra denominator did not move that pair, and vertical distance is exactly how much the unscored windows mattered. On `test_common_only` the answer is **the normalisation barely matters**: judged windows are 88.1 % of the span for hexaploids (86.0 % for tetraploids, 97.9 % for diploids), so the duplicate medians move from 1.16 % to 1.25 % and the keep-apart medians from 30.7 % to 31.3 %, with the ordering essentially unchanged (the `vs_span_share` cloud hugs the diagonal). What does change is that the quantity is now defensible: on `only`/AABBDD, holding `total <= 400`, `longest <= 8` and `pooled >= 0.996`, the judged share takes 304 duplicates + 8 keep-apart pairs at 4 %, 303 + 6 at 3 %, 284 + 2 at 2.5 % and 248 + 1 at 2 % - so 2.5 % is the last cap that keeps most of the duplicates without admitting more than a couple of keep-apart pairs, and everything between 2.5 % and 4 % is the same 8 borderline pairs. Tetraploids are the opposite: their duplicates sit at 2.4 % median against keeps at 4.6 %, so any cap that keeps them admits keep-apart pairs (4 % gives 6 + 11) and the share is not a usable handle there. Diploids are far below (DD duplicates 0.03 %), so the cap is inert.

**Adopted gate** (`--gate_candidate_share_by_ploidy`, `--gate_candidate_longest_by_ploidy`): `judged_bad_share <= share_cap AND longest_bad <= longest_cap AND genome_bar >= bar`, for all three mergeable ploidies. The share replaces the **total** ceiling, which it makes redundant - the share is the same bad length on a fairer denominator, and on `only`/AABBDD no duplicate with a passing share has `total > 600 Mb` - but the **longest block** is kept everywhere, because it measures a different thing: one contiguous stretch rather than a sum. A pair can clear a 3 % share and still carry a single 30-186 Mb block, which is a structural anomaly (mis-assigned subgenome, translocation, a badly assembled region) rather than the scattered noise the share averages over. The block cap is also what makes the gate safe to loosen: on `only`/AABBDD at `share <= 3 %` and `pooled >= 0.996`, moving the block ceiling from 30 Mb to 5 Mb costs 47 duplicates and admits no fewer keep-apart pairs (281 + 6 against 328 + 6), so 30 Mb is the free setting, while the five duplicates with a 99-186 Mb block (three of them the `CS_sg_2014_3X` group) are held out by the share anyway.

The caps, and what each is worth on `test_common_only`:

| ploidy | share | longest | pooled | merge | keep-apart | old gate |
|---|---|---|---|---|---|---|
| AABBDD | 3.0 % | 30 Mb | 0.996 | **328** | **6** | 304 + 8 (`total<=400 & longest<=8`) |
| AABB | 3.5 % | 5 Mb | 0.996 | **6** | **10** | 6 + 11 (`total<=400 & longest<=5`) |
| DD | 0.5 % | 2 Mb | 0.996 | **3** | **1** | 3 + 2 |

AA is absent from the map and never merges. The share values were chosen from the marginal trade-off, not read off a cliff - there is none: the hexaploid keep-apart shares run 1.91, 2.23, 2.49, 2.61, 2.63, 2.77, 2.80, 2.84, 2.97, 3.02, 3.03, 3.06 ... and the first gap above 0.6 % is at 13.83 -> 14.43. On `only`/AABBDD the sweep reads 214 + 0 at 1.5 %, 265 + 1 at 2 %, 293 + 1 at 2.25 %, 307 + 2 at 2.5 %, 318 + 3 at 2.75 %, **328 + 6 at 3 %**, 330 + 10 at 3.25 %, 333 + 11 at 4 %, so the marginal cost per admitted keep-apart pair inverts after 3 %: below it at least 3 duplicates buy each keep, above it 2 duplicates cost 4 keeps. AABB needed the loose share because its keep-apart pairs start at 1.47 % while its duplicates start at 1.59 % - the two interleave, so no share cut separates them and only `share <= 3.5 %` plus `longest <= 5` reaches 6 + 10 (3.1-3.5 % all give that same verdict, which is why the looser end was taken).

Two caveats are load-bearing. **The share is test-set specific**: the same 843 hexaploid pairs sit at a 1.25 % median on `only` and 0.025 % on `inter` (a 50x difference, even though the rank correlation is r = 0.979), so applying `only`'s 3 % to `inter` admits 121 keep-apart pairs; the cap has to be re-derived per test set, exactly like the length caps it replaced. **The block ceiling is doing real work on tetraploids**: AABB has only seven duplicates and their longest blocks reach 6 Mb, so `longest <= 5` is what holds out the 3.07 % keep-apart pair whose block is also 6 Mb; the margin there (3.050 % duplicate against 3.072 % keep) is thin and should be revisited if the tetraploid cohort grows.

When a ploidy is on the share, `three_gate` draws the total axis as "reference, not gated" at low opacity while the longest ceiling keeps its normal styling (it is still part of the gate), and both the `final_gate` title and the gate's own panel state the full rule. The gate's own panel is `judged_bad_share.<ploidy>.share_vs_pooled.png`: share and bar on the axes, both cutoffs drawn, points coloured by the complete three-part gate, with the title reporting how many pairs the block ceiling removes beyond the other two.

**Bad breadth** (`combine_gate_breadth`, `--gate_breadth`): how widely a pair's bad windows are spread, as the share of fixed-size genome regions containing at least one. Added because `bad_pct` counts *how much* of the scored genome is bad and `longest_bad_mb` measures the worst single block, while neither says how many places are touched - a pair with one bad window per region everywhere and a pair with the same total in one block score identically on the share. Definitions, kept simple so the number is auditable: a window is bad when it fails the mismatch rule on its own (`n_comp - n_match > --gate_breadth_max_mismatch`, the per-window form rather than the chained-run complement); a region is `bin_start // region_mb` **within one chromosome and subgenome**, so regions never straddle a boundary and the same coordinates on the A and D genomes are different regions; breadth is regions with a bad window over regions with an at-least-tested window, so a subgenome absent from a chromosome is not penalised. It publishes `stats/<mod>/info/...bad_breadth.per_pair.tsv` (one row per pair and region size, `--gate_breadth_regions` default 5/10/20/50 Mb), `...bad_breadth.<ploidies>.sweep.tsv` (pass / merge / keep counts per breadth cap, for the full set and the residual set) and, per ploidy, `stats/<mod>/plots/...bad_breadth.<ploidy>.<N>Mb{.residual}.stacked.png` plus `...<N>Mb.residual.vs_share.png`. The **residual** frames restrict to pairs the adopted v2 gate already accepts (`--gate_breadth_bar` / `_longest_mb` / `_total_mb`), because on the full population every candidate is dominated by pairs the other ceilings reject and a cap fitted there would look far better than it is. `--gate_breadth_plot_regions` (default `10`) limits which sizes are drawn; all are tabulated. Breadth **grows with the region size** - each bad window touches exactly one region and the region count falls as width grows - so a number is only comparable within one region size, which is why several are tabulated rather than one chosen. Verdict on `only`/AABBDD: breadth is **not an independent axis**. Spearman against `bad_pct_judged` is 0.984 at 10 Mb (0.991 / 0.976 / 0.965 at 5 / 20 / 50 Mb); AUC against the v1 label on all 843 hexaploid pairs is 0.0175 for breadth against 0.0053 for `bad_pct`, i.e. it separates worse on the full population and only ties inside the residual set (0.0444 vs 0.0491). Inside narrow `bad_pct` bands the merged and keep-apart breadth medians coincide (1.5-2.0 % band: 15.8 vs 18.2; 2.5-3.0 %: 21.9 vs 23.4), so no conditional information is added. Merged max breadth exceeds keep-apart min at every region size (10 Mb: 27.7 vs 18.2), so no cap separates the classes; the residual sweep confirms it - at 10 Mb a 20 % cap admits 273 merges with 1 keep-apart, and 25 % admits 304 with 8, while the adopted `pct <= 3 %` gives 304 + 8 for the same residual set. A cap low enough to reject the "spread bad" pairs therefore rejects most of the pairs v2 newly merges, and a cap high enough to keep them is inert.

**Bar drilldown** (`combine_gate_drill`, `--gate_drill`): a sweep says the verdict moves by two pairs; it does not say whether those pairs are duplicates. This stage answers that pair by pair from the per-window hom-SNP IBS the identical-run stage already published, so it costs no new computation. `--gate_drill_bar_from` / `--gate_drill_bar_to` (default 0.996 / 0.994) set the interval being probed; `--gate_drill_ploidies` and `--gate_drill_rule` pick the class; `--gate_drill_pair_folders` (`dup=pair_plots_negctrl,fail=pair_plots`) maps each reference population to the published bundle folder, which the per-pair table cannot express. It publishes `stats/<mod>/info/...bar_relax.<bar>.pairs.tsv` (every pair admitted at the lower bar, with `passes_current_bar` so the new arrivals stand out), `...bar_relax.<bar>.window_ibs.tsv` (per pair and subgenome: window count, identical fraction, median/p05, site-pooled IBS) and, for the new arrivals only, `stats/<mod>/plots/...pair_ibs.<pair>.{A,B,D,genome}{,.full}.png`. Two frames per panel on purpose: the zoom frame (0.95-1.0) is where the decision lives and states how many windows fell outside it, while the full frame (0-1) is the only place a genuinely broken region - as opposed to a scattered noise band - is visible. On `only`/AABBDD at `total <= 400` and `longest <= 8`, dropping the bar from 0.996 to 0.994 admits exactly three pairs, and they split the way a marginal bar cut usually does: one released merge (`ABD_1059__P0491`, pooled 0.99589) and two keep-apart pairs (`ABD_0444__P0246` 0.99599, `ABD_0458__P0145` 0.99597). Their window structure does not separate them. The new merge has 68.4 % identical windows and 12148 tested windows, the two keep-apart pairs 63.2 % / 63.8 %, and the admitted-merge population's p05 is 97.6 % identical - i.e. the new merge sits at the low end of the merge family while the two keeps sit just below it, overlapping. The whole 0.990-0.996 band is one plateau in the sweep (315 pairs at 0.990 through 0.9945, 312 at 0.996), so the bar is being read inside a region where the total cap has already removed the low-identity pairs: the cost of 0.994 is exactly `+1 merge, +2 keep-apart pairs`, and the figures are the evidence for whether that trade is acceptable rather than a threshold that separates the populations.

**`test_hex_refchr`** was first built as a pure recode of `test_hex` (`subworkflows/tmp/refchr_recode_from_mod.nf`), but that set is 13.03 M sites because `test_hex` uses `--mac 2 --thin 0.005`. Both non-f3 refchr sets were therefore rebuilt on 2026-11-16 as the panel-filter-free counterparts of the f3 sets, via **`subworkflows/tmp/nof3_refchr_extract.nf`**: `main_raw` + `--keep <group>` + `--mac 1` + `--thin`, then subgenome merge and linear-chromosome recode. Calibrated thin rates for ~5 M: WAP `0.0022546` (4,989,183 sites), hexaploid `0.0017750` (4,826,776). `--main_raw_dir` must be passed explicitly because `conf/base.config` declares it as `null`.

| `--partial_task` | Workflow | Typical `params.mod` / notes |
| --- | --- | --- |
| `assess_plink` | `RUN_ASSESS_PLINK_DEBUG` | `test_thin` / `test_common_thin` |
| `assess_vcf` | `RUN_ASSESS_VCF_DEBUG` | any mod with `export/*.debug.vcf.gz` |
| `ld_redraw` | `RUN_LD_PLOTS_REDRAW` | e.g. `test_thin` |
| `ld_rare_common` | `RUN_LD_RARE_COMMON` | mixed-MAF mods (`test_thin`, `test_wap_refchr`, `test_wap_thin_refchr`, `test_hex_thin`) — rare-rare / rare-common / common-common LD r2 |
| `mac_stats` | `RUN_MAC_STATS_FROM_GCOUNT` | test mods or `test_rebulld_lib` |
| `mac_het_excess` | `RUN_MAC_HET_EXCESS` | `test_rare_only` (gcount) + `het_source_mod` common pfiles for `--het` |
| `mac_dist_redraw` | `RUN_MAC_DIST_LOG_REDRAW` | multi-mod batch |
| `chr_counts` | `RUN_CHR_VARIANT_COUNTS` | per `params.mod` |
| `chr_compare` | `RUN_CHR_VARIANT_COMPARE` | thin vs common-thin |
| `rebuild_lib_stats` | `RUN_REBUILLD_LIB_STATS` | `test_rebulld_lib` only |
| `mq_missing_reg` | `RUN_MQ_MISSING_REG` | `test_thin` / `test_common_thin`; needs `*.mq.info.tsv` |
| `popdep_missing_reg` | `RUN_POPDEP_MISSING_REG` | `test_thin` / `test_common_thin`; needs `*.popdep.info.tsv` |
| `abstract_mq_50_bams` | `RUN_ABSTRACT_MQ_50_BAMS` | `--mod abstract_mq_50_bams`; one-off site MQ build |
| `main_raw_popdepth` | `RUN_MAIN_RAW_POPDEPTH` | `--mod main_raw_popdepth`; one-off TIGER popdepth per chr → `main_raw/variant/` |
| `aneuploidy_mapq` | `RUN_ANEUPLOIDY_MAPQ` | `--mod aneuploidy_check`; full-cohort BAM MAPQ + 1 Mb bin depth TSVs |
| `aneuploidy_breachr` | `RUN_BREACHR_FLAGGED` | `--mod aneuploidy_check`; breachr segment calls on flagged samples with existing MAPQ TSVs + mosdepth reconciliation |
| `wheat_from_plink` | `RUN_WHEAT_FROM_PLINK` | `test_thin` / `test_common_thin` + `wheat_integrated_mod` |
| `sample_manifest` | `RUN_SAMPLE_MANIFEST` | `--mod sample_manifest`; publishes `process/sample_manifest/{assoc,wgs_core}.keep`. QC plots under `stats/sample_manifest` were removed 2026-12-02. |
| `cohort_freq` | `RUN_COHORT_FREQ` | merged test pfile mods; PLINK2 `--freq` per cohort keep list |
| `annotate_vep` | `RUN_ANNOTATE_VEP` | `--vep_from_mod <mod>` (sites VCFs from pfile IDs) or `--vep_vcf <one VCF>`; conda env **`anno`**, local GFF, no Ensembl cache |
| `annotate_snpeff` | `RUN_ANNOTATE_SNPEFF` | Same sites VCFs as VEP; reuses `{home_dir}/00data/03ref/07snpeff` (`wheat_lulab_v1.1`, SnpEff **4.3t** jar) when present; otherwise builds from GFF+FASTA. Conda **`anno`** supplies Java/bgzip |
| `site_anno` | `RUN_SITE_ANNO` | `--site_anno_from_mod <mod>`; streams `00data/11epi_anno/chr*_featHighRes.bed.gz` for conservation / epigenome features per variant |
| `gene_expr` | `RUN_GENE_EXPR` | `--gene_expr_from_dir <dir>` or `--gene_expr_tpm <files>`; TPM atlases normalized onto v1.1 gene IDs |
| `variant_sets` | `RUN_VARIANT_SETS` | `--variant_sets_from_mod <mod>` (per-subgenome fan-out) or a published `*.coding_mask.tsv` + `*.dual_af.tsv` pair; optional `site_anno` / `gene_expr` tables add more sets |
| `assoc_wap` | `RUN_ASSOC_WAP` | merged test pfile mods + WAP phenotype; `--assoc_wap_burden` switches to the gene burden track |
| `phenotype_wap` | `RUN_PHENOTYPE_WAP` | `--phenotype_wap_input <wide table>`; aligns traits to `assoc.keep` |
| `release_filter` | `RUN_RELEASE_FILTER` | `--mod v1_filtered`; merged-sample `main_v1` pfiles → sample filter → MAC + PopDep keep80 on the kept samples → full-site `chrNNN.plink2.*` (see **Release filter** below) |
| `release_indel_filter` | `RUN_RELEASE_INDEL_FILTER` | `--mod v2_filtered`; `v1_filtered` pfiles → `plink2 --snps-only just-acgt` → SNP-only `chrNNN.plink2.*`, with indels removed as the last step of the same site-filter figure |
| `release_het_filter` | `RUN_RELEASE_HET_FILTER` | `--mod v3_filtered --release_het_f 0.6 --release_het_alpha 1e-6`; `v2_filtered` pfiles → drop sites with excess-het P ≤ alpha at that fixed F |
| `release_refchr` | `RUN_RELEASE_REFCHR` | `--mod v3_refchr --release_refchr_source_mod v3_filtered`; merge each arm pair onto linear `chr1A`…`chr7D` (`chrUn`, `Mit`) |
| `release_v4_filter` | `RUN_RELEASE_V4_FILTER` | `--mod v4_filtered --release_v4_source_mod v3_refchr --release_v4_max_missing 0.5`; drop ploidy-absent samples per sub-genome, then keep F_MISS < 0.5 |
| `test_v2_common` | `RUN_TEST_V2_COMMON` | `--mod test_v2_common --het_source_mod test_v2_common`; 2e6 random MAF ≥ 0.05 sites from `v2_filtered` |
| `test_v2` | `RUN_TEST_V2` | `--mod test_v2 --maf_plot_ranges 0.01,0.1,0.5 --carrier_het_bin_width 0.01`; 2e6 random sites from `v2_filtered` with no MAF filter, then MAF windows and the carrier-het heatmap |
| `test_v3` | `RUN_TEST_V3` | `--mod test_v3 --maf_plot_ranges 0.01,0.1,0.5 --carrier_het_bin_width 0.01`; 2e6 random sites from `v3_filtered` with no MAF filter, then the same MAF windows and het heatmaps |
| `test_v2_carrier_het` | `RUN_TEST_V2_CARRIER_HET` | `--mod test_v2 --carrier_het_f 0.9 --carrier_het_alphas 0.1,1e-3,1e-6,1e-8,1e-10,1e-12 --carrier_het_bin_width 0.01`; redraw the carrier-het lines on the published gcount |
| `test_v2_drop_curves` | `RUN_TEST_V2_DROP_CURVES` | `--mod test_v2`; `{mod}.f_drop_curve.*` (F 0–0.99 at `--mac_het_retain_alpha`) and `{mod}.p_drop_curve.f<F>.*` (P 1e-1…1e-12 at `--mac_het_drop_f_panel`) from the published `{A,B,D,Others}.info.gcount` |
| `test_v2_inbreeding` | `RUN_TEST_V2_INBREEDING` | `--mod test_v2_common`; pooled, per-chromosome, and leave-one-chromosome-out F on the MAF ≥ 0.05 panel. `--inbreeding_het_f` keeps sites with P ≥ `--inbreeding_het_alpha` at that F before the same estimates. `--inbreeding_ploidy_class hexaploid` limits the samples |

### Release filter (`release_filter` → `v1_filtered`)

`subworkflows/local/partial/partial_release_filter.nf` builds the full-site release set from the merged-sample scan3 pfiles (`--release_filter_source_mod main_v1`). Every column there is a merged taxon of `final.{A,B,D,ALL}.taxaMergeMap.txt` (`--release_filter_merge_map_dir`, default `{home_dir}/00data/05taxaBamMap`), and each sub-genome has its own column set, so every step runs per sub-genome (A, B, D; `Others` = chr000/043/044 uses the `ALL` map).

1. **Sample filter** (`release_sample_keep`, `genetics.genomics.sample.release_sample_filter`). Columns are classified through their source taxa, not the merged name. In reporting order: drop any column holding a `--release_filter_exclude` source (`CS_mp_2018_8X`); drop merged coverage (`Coverage-Of-All-Bams` of `final.<sg>.taxaBamMap.txt`) below `--release_filter_min_depth` (1); keep only hexaploids (VMap3 `ABD_` / `IDE` / `CS_` / `wj_`, WAP `P`, Watkins `CRR`, IPK `SAMEA`, HZAU `JZ`), VMap3 tetraploids (`AB_`, `DE`, `Du`, `WE`) and Strangulata (`D_` sources whose `dd_lineage` in `--release_filter_taxonomy` starts with `L2`). `A_`, `S_` and the L1* / L3 `D_` lineages are dropped. An unknown source prefix or a column mixing ploidy classes fails the run.
2. **Site filter** (`release_site_filter_chr`, `panel_site_filter.filter_gcount_panel`): `plink2 --keep <sg>.keep --geno-counts`, then in order MAC ≥ `--release_filter_min_mac` (5) and inside `popdep_keep80_dir/chrNNN.popdep.cv_reliable.keep80.bed.gz`. The source INFO `AC/HT/NZ` describe every column and are not used. No thinning.
3. **Optional excess-het step** (`--release_filter_het_filter`, default false; off for `v1_filtered`, where het and missingness are left to the later population-analysis filter). When on, `release_f_panel` takes the median `plink2 --het` F on one chromosome per sub-genome (`--release_filter_f_panel_chr`, kept samples, MAF ≥ 0.05, MAC ≥ 5, `--thin 0.02`, seed 42) and sites with excess-het P ≤ `--release_filter_het_alpha` (1e-6) are dropped. When off, the `NO_F_PANEL` asset is staged instead. On `main_v1` this F is low (D 0.25 on all sites, 0.57 on keep80 sites), because hexaploid columns carry about 15% heterozygous calls at common sites. `plink2 --keep --extract` writes `chrNNN.plink2.*` and, with `--release_filter_make_bed`, `chrNNN.plink.*`.
4. **Stats** (`release_filter_stats`, `genetics.genomics.variant.panel_filter_stats`): `stats/<mod>/{plots,info}/all.variant.f3_filter.{steps,by_chr,by_subgenome}.*` (sites remaining after each step; kept vs removed by step per chromosome and sub-genome; monomorphic-after-sample-filter is its own segment; the het step appears only when it ran) and `all.sample.release_filter.{steps,kept_by_class}.*`.

Publishes `process/<mod>/chrNNN.plink2.*`, `process/<mod>/sample/{A,B,D,Others}.{keep,sample_filter.tsv}` (plus `.f_panel.txt` / `.het` with the het step) and `all.sample_filter.{steps,kept_composition}.tsv`, and `process/<mod>/variant/chrNNN.f3_filter.counts.tsv`. Pfiles use `--release_filter_publish_mode` (default `move`, so pass a `-work-dir` on `/data1`). A chromosome whose pfiles (or zero-pass counts) are already published is skipped on relaunch, and its published counts still feed the stats step. `--release_filter_chromosomes 43,44` limits a smoke run; point `--job` at `benchmark` and a scratch `--mod` so the smoke does not seed `v1_filtered`.

`release_indel_filter` reads that published set (`--release_indel_source_mod v1_filtered`) and writes `--mod v2_filtered`. It does not repeat the sample, MAC or PopDep filters. Each chromosome runs `plink2 --snps-only just-acgt` (`--release_indel_threads` 8, `--release_indel_max_forks` 16). Plain `--snps-only` would keep the single-character `I`/`D` indel codes. The counts table copies the source step columns and appends `n_snp`, and the step figure adds **Indels removed** after PopDep keep80. Sample figures are redrawn from the source sample tables. A chromosome with `n_pass` 0 publishes counts only.

`release_het_filter` reads `v2_filtered` (`--release_het_source_mod`) and writes `--mod v3_filtered`. It does not repeat the sample, MAC, PopDep or indel filters. Each chromosome runs `plink2 --geno-counts`, then keeps a site only when the excess-het tail at the fixed `--release_het_f` (0.6) is strictly greater than `--release_het_alpha` (1e-6). The binomial frequency is MAC / (2N) on the called samples. Counts append `n_het`, and the step figure adds **Excess het F=0.6, P > 1e-6** after Indels removed. Sample figures are redrawn from `process/v1_filtered/sample` (`--release_het_sample_dir`). A chromosome with no source pfile publishes counts and `n_het` 0. `--release_het_threads` is 8 and `--release_het_max_forks` is 4, with 64 GB per chromosome.

`release_refchr` reads that per-arm set (`--release_refchr_source_mod v3_filtered`) and writes `--mod v3_refchr`. It does not repeat the sample, MAC, PopDep, indel or excess-het filters. Each reference chromosome merges its two arms (`chr001`+`chr002` → `chr1A`, through `chr7D`), then `plink2 --update-chr` / `--update-map` / `--sort-vars` writes the whole-chromosome name and the linear reference position. Variant IDs stay `{arm}-{local pos}`. `chr000` becomes `chrUn` and `chr043` becomes `Mit`. `chr044` has no pfile, so `Chl` is not published. `--release_refchr_threads` is 8 and `--release_refchr_max_forks` is 4, with 64 GB per chromosome. A chromosome whose pgen, pvar and bed are already published is skipped on relaunch.

`release_v4_filter` (`partial_release_filter.nf`, `RUN_RELEASE_V4_FILTER`) turns `--release_v4_source_mod` (default `v3_refchr`) into `--mod v4_filtered` in three steps. First it drops samples, per sub-genome, whose operator-corrected ploidy has no copy of that sub-genome: the layer-2 germplasm JSON (`--release_v4_ploidy_json`, default `{home_dir}/00data/07germplasm/anno_merged_layer2_germplasm.json`) supplies `ploidy_classified`, so the 13 AABBDD→AABB BAMs leave the D panel and the 5 AABB→AA BAMs leave B. This is deliberately not the BAM name prefix, which is what the release sample filter used. Second, every sample whose corrected ploidy is listed in `--release_v4_drop_ploidies` (default `AA`) is dropped from **all** panels, so the 5 AABB→AA BAMs leave A and the unplaced-contig panel too instead of only leaving B; an empty string keeps them. Third, sites are filtered: F_MISS strictly below `--release_v4_max_missing` (0.5) recomputed on the reduced sample set, then minor allele count at least `--release_v4_min_mac` (1, i.e. MAC > 0, so a site that became monomorphic after the sample removal is dropped). `--geno` is inclusive, so a 1e-9 epsilon is subtracted. The removed samples are written with their study, class and reason (`subgenome_absent_by_ploidy` / `dropped_ploidy`) to `process/v4_filtered/sample/{A,B,D,Others}.v4_ploidy_absent.{remove.txt,info.tsv}`. Each chromosome is filtered twice — once writing only the pvar to count the F_MISS-only set, once writing the pfile — so the counts table separates the missing-rate and MAC steps in `n_sites_geno_pass` / `n_sites_monomorphic`. A chromosome where nothing passes publishes counts only. Genotypes, MAF/MAC, PopDep and the excess-het step are untouched. `--release_v4_threads` is 8, `--release_v4_max_forks` 4, `--release_v4_make_bed` false (a full bed copy would add about 1.6 TB), and `--release_v4_chromosomes` restricts a test run to named whole chromosomes.

`test_v2_common` (`partial_test_v2_common.nf`) draws `--test_v2_common_target_n` (2,000,000) random sites with MAF ≥ `--test_v2_common_maf` (0.05) from `--test_v2_common_source_mod` (`v2_filtered`). Each chromosome is counted with `plink2 --maf`, then `plink2 --thin-count` keeps an exact share (seed `--ld_decay_random_seed`) so the shares sum to the target. Per-chromosome pfiles publish under `process/<mod>/chr/`; `merge_subgenome_test_pfile` writes `{A,B,D,Others}_test.plink2`. `mk_plink_basic_info` and `plink2_het_inbreeding` then run on the merged pfiles. Pass `--het_source_mod` equal to `--mod` so the per-subgenome F table lands in `process/<mod>/sample`. `--maf_plot_ranges 0.01,0.1,0.5` draws those three linear MAF windows (`variant_maf_stats`; a window below the MAF floor is empty). `variant_mac_carrier_het_heatmap` draws MAC vs P(heterozygous | the sample carries the minor allele) at `--carrier_het_mac_maxes` (100, 200, 500, 1000) and overlays the excess-het cutoff from that subgenome's median F (`--mac_het_retain_alpha`, 1e-6). The line is drawn only; sites are not dropped. On this sample size MAF 0.05 is already about MAC 530, so the 0–100, 0–200 and 0–500 windows are below the common-site floor.

`test_v2_inbreeding` (`partial_test_v2_inbreeding.nf`) reads the merged panel already under `process/test_v2_common` (`--test_v2_source_dir` overrides that folder). Launch it with `--mod test_v2_common`. For each chromosome it runs `plink2 --het` and `plink2 --not-chr --het`. `genetics.genomics.sample.inbreeding_panel` then writes, per sample and subgenome, the pooled F, the median of per-chromosome F, and the median leave-one-chromosome-out F, plus `(1-F_alt)/(1-F_panel)`. A chromosome whose median `OBS_CT` is below `--inbreeding_min_obs` (100) is left out of the median. Figures go to `stats/test_v2_common/plots/test_v2_common.inbreeding.*`. This estimates F on the MAF ≥ 0.05 draw only. `--inbreeding_het_f` with `--inbreeding_het_alpha` (default 1e-6) first keeps sites with MAC > 0 and excess-het P ≥ alpha at that fixed F, then runs the same three `--het` estimates on the kept sites only. Those outputs use the prefix `test_v2_common.hetf.f<F>.p<alpha>.inbreeding` and `process/test_v2_common/sample/het_filter/`, and do not replace the unfiltered tables. `--inbreeding_ploidy_class hexaploid` restricts every `--het` to that `ploidy_class` in `process/v1_filtered/sample/<sg>.sample_filter.tsv` (override the directory with `--inbreeding_sample_filter_dir`). With the het filter it also recomputes `--geno-counts` on those samples before the P threshold, because MAC and H change with the sample set. Outputs use the prefix `test_v2_common.hexaploid` and `sample/hexaploid/`, and do not replace the full-panel tables.

`test_v3` (`partial_test_v3.nf`) keeps `--test_v3_target_n` (2,000,000) random sites from `--test_v3_source_mod` (`v3_filtered`) with no MAF filter. Shares come from the published `n_het` column (sites kept in each pfile), then `plink2 --thin-count` (seed `--ld_decay_random_seed`) keeps that many sites on each `chrNNN` pfile. Per-chromosome pfiles go to `process/<mod>/chr/`; `merge_subgenome_test_pfile` writes `{A,B,D,Others}_test.plink2`. `variant_maf_stats` and `variant_mac_carrier_het_heatmap` then draw MAF windows `--maf_plot_ranges 0.01,0.1,0.5`, including `heatmap_maf_het.0_{0.01,0.1,0.5}.png`. `variant_missing_stats` draws the per-site missing-rate distribution (`{sg}.variant.miss.dist{,.logy}.png`, `.dist.zoom0.2.png`, `.ecdf.png`) and writes `{sg}.variant.miss.th.tsv` with n, mean/median/p95/p99/max and the site counts above 0.01/0.05/0.1/0.2/0.5/0.6/0.8. `variant_missing_ploidy_clean` then removes the samples whose corrected ploidy has no copy of the subgenome (AA from B, AABB from D, read from `--coverage_study_json`, never from the BAM prefix), reruns `plink2 --missing` and publishes the overlaid all-samples vs ploidy-clean comparison as `{sg}.variant.miss.ploidy_clean.{ecdf,dist}.png`, `.th.tsv`, `.info.tsv` and `.removed_samples.info.tsv`. The excess-het line uses the median F in `--test_v2_f_dir` (default `process/test_v2_common/sample`), the same source as `test_v2`. `variant_maf_miss_scatter` adds per-subgenome MAF vs F_MISS scatters (raw cloud plus per-MAF-bin mean/median curves, `{sg}.variant.maf_miss.*`). `sample_coverage_missing_scatter` adds the sample-level check: coverage is the merged-sample sum of member BAM depths from `--coverage_merged_tbm` (default `{home_dir}/00data/05taxaBamMap/final.ALL.taxaBamMap.txt`, its `Coverage-Of-All-Bams` column; `all.*` maps carry single-BAM depth only) plotted against each subgenome's `{sg}.info.smiss` F_MISS (`{sg}.sample.covmiss.*`, with a high-missing table at `--coverage_high_miss_thresholds`, default 0.5 and 0.8). Points are coloured by study: `--coverage_study_json` (default `{home_dir}/00data/07germplasm/anno_merged_layer2_germplasm.json` when present) supplies `Study`/`Study_detail`/`Ploidy_group` per merged sample, so `{sg}.sample.covmiss.by_study.info.tsv` gives per-study coverage and missing-rate summaries and `by_study_detail.logdepth.png` splits VMap3 by sub-project. Without that file the plot keeps the sample `Group` colouring. `--coverage_study_json` also carries the operator-corrected `Ploidy_group`, so `Subgenome_status` marks samples whose corrected ploidy lacks the panel's subgenome (`absent_by_ploidy`, e.g. AABB in the D panel); `by_study.info.tsv` and `th.tsv` count them and `ploidy_absent.logdepth.png` shades them. The release sample filter still classes ploidy from the BAM name prefix, so these samples stay in the panel until that is changed.

`test_v2` (`partial_test_v2.nf`) is a separate draw. It keeps `--test_v2_target_n` (2,000,000) random sites from `--test_v2_draw_source_mod` (`v2_filtered`) with no MAF filter. Shares are taken from the published `n_snp` column, then `plink2 --thin-count` (seed `--ld_decay_random_seed`) keeps that many sites on each chromosome. `variant_maf_stats` draws `--maf_plot_ranges 0.01,0.1,0.5`. `variant_mac_carrier_het_heatmap` draws MAC vs P(heterozygous | the sample carries the minor allele) at y-bin `--carrier_het_bin_width` 0.01. By default the excess-het line uses the median F in `--test_v2_f_dir` (default `process/test_v2_common/sample`). `--carrier_het_f 0.95` with `--carrier_het_alphas 0.1,1e-3,1e-6,1e-8,1e-10,1e-12` redraws the same heatmaps (`partial_task test_v2_carrier_het`) with that fixed F and one line per P threshold. A fixed `--carrier_het_f` publishes under `{sg}.variant.mac.f<F>.*`, so a second F does not replace an earlier set. The same run also writes MAC vs heterozygous sample count (`heatmap_mac_h.0_{100,200,500,1000}.png`) and MAF vs heterozygosity frequency (`heatmap_maf_het.0_{0.01,0.1,0.5}.png`, y = heterozygous samples / called samples). The MAF lines use MAF = MAC/AN with the median allele number. `--carrier_het_fs` draws one line per F at the single P in `--mac_het_retain_alpha` on the carrier, H-count and MAF heatmaps. The lines are drawn only; sites are not dropped.

### Cohort-to-association chain

The five tasks above form one ordered chain; each consumes the previous step's
published artefacts, so a rerun starts wherever inputs changed.

```text
sample_manifest ──> cohort_freq ──> (dual_af)  ─┐
                                                ├──> variant_sets ──> assoc_wap
annotate_vep ──> (coding_mask) ─────────────────┤                        ▲
annotate_snpeff ─ (comparison table; not burden)┤                        │
site_anno ──────────────────────────────────────┤                        │
gene_expr ──────────────────────────────────────┘                        │
phenotype_wap ───────────────────────────────────────────────────────────┘
```

`annotate_vep` is the only task in Conda env **`anno`** (`environment_anno.yml`).
Its GFF run yields no SIFT/PolyPhen columns — wheat has no Ensembl cache — so
`coding_mask` resolves missense rows to `protein_altering` until a deleteriousness
predictor is added.

`site_anno` and `gene_expr` are optional: `variant_sets` runs without them and
simply skips the sets that need them, logging which ones it dropped.

### Ref-chr chromosome naming

The ref-chr recode merges each chromosome's two published arms into one linear
chromosome. Until 2026-09-03 it labelled the result with the **first arm's numeric
id** — chr2A appeared as `7` — which is unambiguous but reads as "chromosome 7" on
every plot axis. It now writes **chromosome names**: `chr1A`…`chr7D`, plus `chrUn`,
`Mit`, `Chl` for the `Others` subgenome.

The variant `ID` column is untouched by the recode and keeps its
`{original arm}-{local pos on that arm}` form, so VEP, `coding_mask`, `dual_af`,
`site_anno` and `variant_sets` tables join across the change.

Both codings still exist on disk, and readers accept either:
`load_pvar_ref_variants` detects names versus arm numbers, and `site_anno_extract`
matches a pvar row on either token. `test_wap_refchr`, `test_wap_common_refchr` and
`test_wap_thin_refchr` are renamed; `test_common_inter_refchr` is still numeric.

To rename an already-merged mod without rebuilding it — important for the common and
thin mods, whose random subsamples a rebuild would redraw — use
**`subworkflows/tmp/refchr_rename.nf`**, which republishes over the same mod with POS
and IDs unchanged.

June 2026 `PopDepCrossChr` grids for the N500 GAM-credible panel wrote FastCall map
sizes into `chromosomeLength` nTaxa (A=7675, B=7594, D=7738, Others=8285) while
scanning 500 BAMs, so 44 chromosomes were diluted by zero-padded taxa. chr032 used
`PopDepFull` with nTaxa=500. **`subworkflows/tmp/test_popdep_ntaxa_rescale.nf`**
inverts mean/SD (population second-moment identity) on published
`process/test_popdep/sites` tables to n=500 and redraws `stats/test_popdep` plots.
Class histograms are pre-binned (default mean-depth 0–40 / relative 0–5, 100 bins)
and scatter JointGrids (Depth and RelativeDepth SD/CV vs mean) use a 2M stratified
subsample; the 100M-row panel is not concatenated. Plot-only redraw:
**`subworkflows/tmp/test_popdep_class_replot.nf`**.

### Rare-variant gene burden

`--partial_task assoc_wap --assoc_wap_burden --assoc_wap_burden_set <set>` collapses
every variant a gene carries in one `variant_sets` set into a single per-sample score
and regresses the trait on it. Single-variant GLM has no power on a variant three
accessions carry; aggregating the gene's variants is the standard answer.

The four design choices the track had left open are settled as follows.

* **Grouping** is the VEP `Gene` column of `stats/{mod}/info/{id}.variant_sets.tsv`.
  The `*.extract` lists carry variant IDs only, so the gene map has to come from the
  set table — both are resolved per subgenome, and a run fans out over A/B/D/Others.
* **Homoeologs are not collapsed.** A/B/D live in separate pfiles and no triad map is
  wired in, so a triad's three copies are three independent genes.
* **Collapsing** is `--assoc_wap_burden_collapse count` (sum of minor alleles across
  the gene, the default) or `carrier` (0/1 indicator).
* **No frequency weighting.** Madsen-Browning or beta(1,25) weights only pay off when
  a gene holds many variants across a range of frequencies.

plink2 applies the keep list and the extract list and writes a variant-major
additive `.traw` (`--export Av`); the collapsing and the regression run in
`genetics.gwas.burden`, because plink2 has no gene-collapsing test. Each `.traw`
row is one site, so frequency, the major-ALT flip, and the per-gene sum happen
in a single scan — a set like `protein_altering_rare_both` (~2.6M sites × the
WAP panel) never loads the full dosage matrix. Covariates are the same shared structure PCs the
single-variant track uses. Output is
`process/{mod}/assoc/{id}.{trait}.{set}.burden.tsv`. Gene-level Manhattan and QQ
go to `stats/{mod}/plots/{id}.{trait}.{set}.{manhattan,qq}.png`; the dashed line
is Bonferroni `0.05 / n_genes`, not single-variant `5e-8`. Coordinates come from
`params.ref_v1_gff_hc` (or `--assoc_wap_burden_gff`). To redraw existing tables
without re-exporting genotypes, use `subworkflows/tmp/burden_replot.nf`.

Two properties of the score are worth knowing when reading that table. plink2
`--export A` counts the ALT allele, which for a rare pLoF site is usually the
*major* one, so those columns are flipped to count minor alleles — and the flip
happens before missing calls are zero-filled, since `2 - NaN` must stay missing
rather than become a homozygote. Missing calls then score as non-carrier, which
biases a poorly called gene toward the null; `mean_missing_rate` is reported per
gene so that bias is visible.

**Check the aggregation factor before trusting a burden run.** The test only buys
power when genes hold several variants. On `test_wap_refchr` / `plof_rare_wap` the
sets average **1.01 variants per gene**, so the run is a single-variant scan wearing
a burden coat. Widening the mask (`protein_altering_rare_both`) only reaches 1.34.
The `[Info] collapsed …` log line reports this figure per run.

**Ops** (`subworkflows/tmp/ops/`) — self-contained FTP upload helpers (not genetics analysis):

| Script | Purpose |
| --- | --- |
| `ops/gsa_ftp_upload.nf` | GSA FTP upload (`submit.big.ac.cn`); set `GSA_FTP_PASSWORD`. |
| `ops/gwh_ftp_upload.nf` | GWH FTP upload; optional `--verify_md5` / `--verify_only`. Set `GSA_FTP_PASSWORD`. |

**Plot-only replots** (read published TSVs; no processor rerun):

| Script | Purpose |
| --- | --- |
| `breachr_reconcile_replot.nf` | Replot breachr mosdepth reconciliation summary charts from `info/breachr_check/breachr_reconcile_all.tsv`. |
| `mosdepth_aneuploidy_replot.nf` | Replot mosdepth rel_depth distributions from `info/chr_depth/*.depth.tsv`. |
| `aneuploidy_chromosome_plot.nf` | Stacked bar of confirmed whole-chromosome aneuploidy (nullisomy / monosomy / trisomy / tetrasomy) per chromosome from `info/breachr_check/breachr_reconcile_all.tsv`. Params: `--aneuploidy_breachr_input_dir`, `--aneuploidy_plot_id`, `--aneuploidy_plot_title`. |
| `ld_rare_common_decay_replot.nf` | Replot `*.variant.ld_decay.rare_common.png` from published `*.variant.ld_decay.rare_common.info.tsv` (no vcor). Rare-common line uses alpha so overlap with opaque rare-rare is visible. |
| `ld_pplus_vs_q_overall_replot.nf` | Overall \(P(D'\approx +1 \mid |D'|=1)\) vs background MAF \(q\) from `*.maf_scatter.info.tsv`, restricted to `--pplus_vs_q_max_kb` (default 1000 = 1 Mb). Writes `*.dprime.signed_pplus_vs_q.{suffix}.png` (default suffix `1mb`). Does not recompute dosages or overwrite the default wider-window P+ vs q figure. |
| `ld_maf_scatter_r2max_replot.nf` | Replot `*.maf_scatter.png` / `*.maf_scatter_0.2.png` plus rare (both MAF < 0.05) and ultra-rare (both MAF < 0.01) zooms from `*.maf_scatter.info.tsv` with \(r_{\max}^2=0.8,0.6,0.2\) contour pairs. Recomputes sign-aware `|D'|=\|D\|/D_{\mathrm{den}}\) from pairwise-complete pfile dosages (`D` / `D_PRIME` / `DISTANCE_KB`) when `D_PRIME` is absent, and writes `*.dprime.png` / `*.dprime.scatter.png` / `*.dprime.dist.png` / `*.dprime.dist.log.png` / `*.dprime.info.tsv`. Density lines are fine-bin frequency polygons (400 bins on [0, 1]), one curve per pair class. The log panel plots \(\log_{10}(\mathrm{density}+1)\) (empty bins stay at 0). Signed \(D'=D/D_{\mathrm{den}}\) (minor-allele coding, not recovered from \(|D'|\)) is classified with \(\varepsilon=10^{-6}\) into \(\pm 1\), interior \(+/-\), and 0. Figures: `*.dprime.signed_prop.png` (\(P_{+1},P_{-1},P_{\mathrm{other}}\) vs distance, rare-rare / rare-common facets), `*.dprime.signed_boundary_stack.png` (100% stack of \(+1\) vs \(-1\) among \(|D'|=1\)), `*.dprime.signed_interior_dist.png` (signed \(D'\) density excluding the \(\pm 1\) boundary). Do **not** recover |D'| from r2. |
| `mapq_bin_popdep.nf` | Cohort 1 Mb popdep grid from the frozen per-sample tables in `params.mapq_1mb_dir` (`test_plink/process/v1_mapq_1mb/*.mapq_depth_bin.tsv`). `--mapq_check_dir` overrides that directory. Default **unfiltered** depth (`bin_mean_depth`, `-c conf/mapq_bin_popdep_all.config`, prefix `allmapq_1mb`); legacy MQ30+ approx via `-c conf/mapq_bin_popdep.config`. Publishes `info/mapq_popdep/` and `plots/mapq_popdep/`. `--mapq_popdep_plot_only true` replots from existing grid TSV. |
| `lof_vs_gene_length_replot.nf` | Per-gene LoF count vs Lulab CDS / gene span from a LoF site table (`--lof_table`) plus `--lof_ancestry_png`. Writes `stats/<mod>/plots/all.gene.lof_vs_{cds,cds.nonzero,span.nonzero,cds.joint}.png` and `all.gene.lof_ancestry.class.png`. |
| `rare_vs_gene_length_replot.nf` | Per-gene `rare_wap` (WAP MAF<1%) count vs Lulab CDS / gene span from published `{A,B,D}.variant_sets.tsv`. Writes `stats/<mod>/plots/all.gene.rare_{vs_cds,per_kb_vs_cds,vs_cds.nonzero,vs_span.nonzero,vs_cds.joint}.png`. Optional `--variant_sets_dir`. |

**Compute tmp** (processor-style annotation from a vmap4 run folder):

| Script | Purpose |
| --- | --- |
| `popdep_annotate.nf` | Tabix-annotate merged `*_test.plink2` variants from frozen `chrNNN.popdep.txt.bgz` grids (`--popdep_dir`, typically `_popdep_n500_gam_credible`) into `process/<mod>/variant/*.popdep.info.tsv`. |
| `main_v1_from_vcf.nf` | Per-chromosome pfile and bfile from finished scan3 VCFs. Same plink2 flags as `format_vcf_plink` (`--chr-set 44 --allow-extra-chr --make-pgen --max-alleles 2`, then `--make-bed`). Publishes `process/main_v1/chrNNN.plink{,2}.*` with `publishDir` mode `move`. Default `--exclude chr035`. `--only` overrides that exclude for a single later chromosome. `-work-dir` must be on the same filesystem as `--output_dir`. |
| `mosdepth_single_bam.nf` | Per-BAM `mosdepth -n` (optional `--mosdepth_mapq`, `--mosdepth_cpus`, `--mosdepth_max_forks`). Publish under `--depth_publish_dir` in `00data/04depth/` (new tree for MAPQ-filtered runs; do not overwrite unfiltered `{cohort}/`). Analysis plots stay on data1. |
| `ld_r2_decay_along_chr.nf` | In each `ld_along_chr_spatial_bin_mb` (default 5 Mb) window, sample `ld_along_chr_n_focal_per_bin` (default 100) focals. Compute unphased r2 against partners in the full `ld_along_chr_max_kb` window (not limited to the 5 Mb bin). Plot the *mean* distance where mean r2 falls to `ld_along_chr_r2` (default 0.2). Non-default r2 writes `*.ld_r2_decay_along.r2_*` (plus `*.chr_summary.info.tsv`) so default 0.2 artefacts stay. Default chromosomes are chr1–chr7 × A/B/D; one stacked PNG per subgenome (chr1 at the top through chr7). Unreached bins are drawn at the window cap in crimson with dashed connectors. `--ld_along_chr_plot_only true` replots from existing `variant/*.focal.ld.vcor`. Split-arm pfiles are merged in the work dir; `test_common_inter_refchr` / `test_wap_common_refchr` pfiles are already linear. |
| `ld_decay_from_pfile.nf` | From merged `*_test.plink2`, run `calc_plink_ld_unphased` + `calc_plink_ld_crosschr_random`, then `variant_ld_decay_plot` / `variant_ld_crosschr_plot`. For mods that skipped all-pairs LD (e.g. `test_wap_common_refchr`). Decay PNG: one coloured mean-r2 curve per reference chromosome (chr1A…chr7A) plus the overall mean as a thick dashed line. `--ld_decay_plot_only true` replots from existing `variant/*.info.ld.vcor`. |
| `ld_decay_r2_threshold.nf` | Fine-bin (default 1 kb, 0–100 kb) all-pairs mean r2 from existing `variant/{A,B,D}.info.ld.vcor` and the per-chromosome distance where that mean first falls to `ld_decay_r2_threshold` (default 0.5). Writes `*.ld_decay.r2_0p5.1kb.{png,by_chr.info.tsv,chr_summary.info.tsv}` — does not overwrite the default 50 kb `*.ld_decay.*` artefacts. |
| `combine_gate_design.nf` | Publish the combine gate-design figures and tables from `stats/<mod>/plots/pair_plots*/bins.<sg>.tsv` into `stats/<mod>/{plots,info}`: window `low` noise/strata, genome bar trade-off, segment rate per `low`/`min_run`. `stats/combine_gate_design` (the cross-test-set AUC comparison) was removed 2026-12-02 and is not republished. `--gate_mods/--gate_labels` pair each test set with a label; `--gate_cache_dir` caches the per-stage bin pickle. |
| `ld_homoeolog_compare.nf` | From published `*.variant.ld_decay.by_chr.info.tsv`, plot A/B/D parallel-coordinate compare (one colour per homoeolog number) of pair-weighted mean r2 and of within-subgenome rank. |
| `ld_maf_bin_decay.nf` | Within-bin MAF LD decay from `process/<mod>/variant/{A,B,D}.info.ld.vcor` + `*.info.afreq`. Each curve uses only pairs whose two sites share one interval: (0, 0.01], (0.01, 0.05], (0.05, 0.1], (0.1, 0.2], (0.2, 0.5]. Writes `stats/<mod>/plots/{A,B,D}.variant.ld_decay.maf_bin.png` plus pooled A+B+D `all.variant.ld_decay.maf_bin.png` (does not overwrite `*.rare_common.png`). `--ld_maf_bin_plot_only true` replots from published `*.maf_bin.info.tsv`. |
| `circos_ld_map.nf` | Three-ring Circos: inner rare and middle common density from `--mod` (default `test_wap_thin_refchr`); outer LD blocks from `--circos_ld_mod` (e.g. `test_wap_common_refchr`; defaults to `--mod`). Blocks are adjacent-r2 ≥ 0.8 runs, then merged when junction Q1(\|D′\|) > 0.98. Uses PLINK 1.9 `--r2 dprime` on the LD-mod A/B/D bfiles (not the 40+ GB vcor). Plot step scans each `*.info.ld_block.ld` in chunks and processes A/B/D in parallel (`task.cpus`, label `cpus_16`). The outer ring paints `circos_bin_bp` (1 Mb) windows whose unioned block coverage is ≥ `circos_ld_block_coverage_frac` (default 0.5) and merges adjacent passing windows. Writes `stats/<mod>/plots/all.variant.circos_ld_map.png` plus `info/all.variant.circos_ld_map.{density,blocks,blocks_1mb}.info.tsv`. `--circos_ld_map_plot_only true` replots from the published density/blocks tables (no PLINK, no `.ld` scan). |
| `vep_atlas_plots.nf` | Unique-site VEP atlas from published `{A,B,D}.vep.tsv`. Genome-wide `--mod` (default `test_wap_refchr`) supplies common (MAF≥5%) and rare (MAC≥2 and MAF<1%) window counts. Rare predicted LoF uses `--vep_atlas_exon_mod` (`test_wap_exon`; GFF exon including UTR) plus that mod's afreq/acount/pvar. Collapses multi-transcript rows to the most severe consequence. Writes `stats/<mod>/plots/all.variant.vep_atlas.{composition,freq_function,circos_windows,mirror,enrichment,windows.violin}.png`. Counts are per reference window, not per callable Mb. |
| `vep_atlas_circos_replot.nf` | Replot `all.variant.vep_atlas.circos_windows.png` from published `windows.tsv`. Thin outer ideogram (no cytoband legend). Next: LD blocks, gene counts (yellow), predicted LoF (purple), common (red), rare (blue). Centre legend; chromosome names sit just outside the Mb ticks. |
| `filter_cascade_popdep_density.nf` | Stream all n500 (`_popdep_n500_gam_credible_ntaxa500`) RelativeDepth mean-vs-SD cells (250×150 on [0,5]×[0,5]). Trust the densest 60% and 80% of non-empty cells. Keep `test_thin` variants in the 80% cells (re-annotate in the work dir; does not overwrite `process/test_thin` popdep TSVs), then wheat excess-het (`heatmap_mac_h.filter` / `P_excess>=1e-6`), MAC≥5, WAP MAC≥2. Writes step counts and a genome estimate scaled by `thin_rate`. |
| `popdep_cv_reliable_lib.nf` | Stream all `process/v1_popdep/site` 1 bp RelMean vs RelCV cells. Linear **[0, 6] × [0, 25]**, **500×500 = 250_000** cells. Keep densest non-empty cells until **60% and 80% of in-range sites** remain. `--mod v1_popdep` writes BED libraries to `process/v1_popdep/keep{60,80}/` plus genome `all.site.popdep.cv_reliable.keep{60,80}.bed.gz` (Chrom is the PopDep chr_id). Heatmap, site-coverage curve, and per-chr counts go to `stats/v1_popdep/`. |
| `filter_cascade_cv_reliable.nf` | Intersect `test_thin` variants with those keep-80 and keep-60 BEDs, each as its own cascade: PopDep → excess het (`P>=1e-6`) → MAC≥5 → WAP MAC≥2. Writes per-step counts and a full-library estimate (`n / thin_rate`) to `stats/test_thin/info/all.variant.cv_reliable.keep{60,80}.filter_steps_*.tsv`. |
| `wap_cv_reliable_vep_atlas.nf` | PopDep keep 80% and keep 60% on `--mod` (default `test_wap_refchr`) and `--vep_atlas_exon_mod` (`test_wap_exon`), then excess het from that mod's own `plink2 --het`, then MAC≥`--filter_cascade_min_mac` (default 5). Arm ID in the pvar, not linear `#CHROM`/`POS`. Does not rewrite pfiles. Step counts, MAF histograms, and the kept-site table go to `stats/<mod>/`. The VEP atlas is redrawn from those IDs as `stats/<mod>/plots/all.variant.vep_atlas.cv_reliable.keep{60,80}.*` (existing `all.variant.vep_atlas.*` stay). |
| `wap_mac1_testsets.nf` | Rebuild WAP pfiles at `--test_wap_min_mac 1` into new mods. `--wap_mac1_stage arm` writes `process/test_wap_mac1` (`--keep` WAP, `--mac 1`, `--thin` `test_wap_thin_rate`, seed `ld_decay_random_seed`). `refchr` recodes that merge onto linear chroms (`test_wap_mac1_refchr`) plus basic info and `*.assoc.acount`, no LD. `exon` extracts GFF exons from `main_raw` with `--mac 1` and no thin (`test_wap_mac1_exon`). Does not overwrite `test_wap`, `test_wap_refchr`, or `test_wap_exon`. |
| `vep_atlas_rare_common_share.nf` | From published `all.variant.vep_atlas.cv_reliable.keep{60,80}.counts.tsv`, one 100% stacked bar per subgenome (common under rare). Denominator is `n_common + n_rare` on that subgenome. Writes `*.rare_common_share.png`. |
| `test_popdep_density_keep_replot.nf` | Colour published `test_popdep` scatter (~2M) by those genome 60%/80% cells. Kept blue, dropped grey. Depth and RelativeDepth mean-vs-SD JointGrids, linear and log, stacked x/y marginals. Writes `stats/test_popdep/plots/test_popdep.popdep.density.keep{60,80}.scatter_*.png`. |
| `test_popdep_log_density.nf` | log10 RelativeDepth mean-vs-SD histogram on all `test_popdep` sites (~100M). 90_000 equal-log cells (300×300); axis range is the observed min/max (no `[0,5]` clip). Keep densest non-empty cells until **60%/80%/90% of sites** remain; write the implied cell-top fraction. Also writes retained-site % vs nonempty-cell top % (linear and log-y). Heatmap counts every site; keep/drop JointGrids use the published scatter (point alpha 0.2). Linear RelDepth keep 60/80/90 scatters use axes [0, 10]; log JointGrids keep the observed log10 range. `--popdep_log_counts_npz` reuses a previous histogram. `--popdep_log_plot_keep_drop false` skips JointGrids. Does not scan n500 grids. |
| `test_popdep_linear_density.nf` | Linear RelativeDepth mean-vs-SD histogram on all `test_popdep` sites (~100M). Range **[0.02, 6]×[0.02, 6]** (no log). 90_000 equal-linear cells (300×300). Keep densest non-empty cells until **60/80/90/95/97/98/99% of in-range sites** remain. Heatmap and keep/drop JointGrids (axes 0.02–6, point alpha 0.2). `--popdep_lin_counts_npz` reuses a previous histogram. `--popdep_lin_plot_keep_drop false` skips JointGrids. Does not overwrite `log_density` artefacts. |
| `test_popdep_cv_density.nf` | Linear RelativeDepth mean-vs-CV histogram on all `test_popdep` sites (~100M). RelMean **[0, 6]**; CV is the observed min/max among in-range positive-mean sites (no CV clip). 90_000 equal-linear cells (300×300). Keep densest non-empty cells until **60/70/80/85/90/95/97/98/99% of in-range sites** remain. Heatmap and keep/drop JointGrids (mean 0–6, CV free, point alpha 0.2) plus RelDepth `cv_vs_mean_by_class` (mean 0–6). `--popdep_cv_counts_npz` reuses a previous histogram. `--popdep_cv_plot_keep_drop false` skips keep/drop JointGrids. Does not overwrite `log_density` / `lin_density` artefacts. |
| `species_ld_plot.nf` | Comparative LD decay distance vs genome size from `00data/10meta_data/species_LD.csv`. Canvas 2:1; log genome-size y-axis. Writes log-x and linear-x pairs (`species_ld_vs_genome{,.labeled}.png` and `species_ld_vs_genome.linear_x{,.labeled}.png`), including *Homo sapiens*. |
| `subgenome_maf_tajima.nf` | Stacked A/B/D MAF histograms (linear y and log y) from `process/<mod>/variant/{A,B,D}.info.afreq`, plus stacked Tajima's D histograms. Tajima's D: PLINK2 `--export vcf-4.2 bgz` (SNPs only, work dir only) then `vcftools --TajimaD` (`tajima_d_window_bp`, default 100 kb). Publishes `stats/<mod>/plots/all.variant.{maf,tajima_d}.subgenome.dist*.png` and per-subgenome `*.Tajima.D`. `--tajima_d_plot_only true` replots from published Tajima tables. |
| `coding_mask_chr_pilot.nf` | Classify a VEP-like TSV into project masks (`plof_high`, `mis_severe`, `mis_consensus`, `protein_altering`). Does not run VEP. `--coding_vep_table` required. |
| `dual_af_from_afreq.nf` | Join existing WGS-core and WAP `*.afreq` tables on variant ID; rare/discordant flags. `--wgs_afreq` and `--wap_afreq`. |
| `singer_arg_common_inter.nf` | WAP China subset (~1300; `r1_id` plus `PxxxxA` aliases) of `test_common_inter_refchr`: 64 spread 2 Mb windows (A/B/D, skip 0–2 Mb and centromeres), rewrite GT `/` to `\|`, Beagle-impute, SINGER ARG per window. Publishes under `process/test_common_inter_2mb_wap_china_refchr/` (`WAP_China.keep`, `singer_windows.tsv`, `export/`, `singer/`). Does not overwrite `test_common_inter` or `test_common_inter_refchr`. `--singer_from_beagle true` reruns only windows missing `singer_*_nodes_0.txt`, from published Beagle VCFs, with our random `-seed` values (not `singer_master -debug`, not 42). |
| `singer_arg_preview.nf` | Tables and plots from published SINGER texts (no new ARG sampling). Writes `stats/<mod>/info/all.variant.singer_arg.window.info.tsv` plus status / Ne / TMRCA / recombination figures. Default `--mod test_common_inter_2mb_wap_china_refchr`. |
| `singer_arg_relatedness.nf` | Local relatedness ranking from published SINGER ARGs: mean of four haplotype TMCRAs per sample pair, averaged over successful windows and a grid of positions (default 11). Writes per-sample top-K neighbors and the closest pairs (`*.neighbor.info.tsv`, `*.pair_rank.info.tsv`). Not a pedigree. |
| `sample_identity_hom_snp_ibs.nf` | Extra IBS on merged A/B/D bfiles: biallelic SNPs only, score a site only when both samples are homozygous. Publishes `process/{mod}/ibs_hom_snp/{A,B,D}.ibs_hom_snp.mibs` beside the existing PLINK `process/{mod}/ibs/*.ibs.mibs` (does not overwrite). Pair/neighbor compare tables and PLINK-vs-hom scatter go to `stats/{mod}/`. `--mods` default `test_thin,test_common_inter`. |
| `sample_identity_hom_eq1.nf` | From existing hom-SNP and PLINK square IBS matrices, extract pairs with hom-SNP IBS = 1 and plot the PLINK IBS of those pairs (`*.eq1.pairs.tsv`, `*.eq1.plink.dist.png`, `*.eq1.slope.png`). |
| `sample_identity_ibs_pair_dist.nf` | Full-range PLINK and hom-SNP IBS histograms from the published 200k proportional pair sample (`*.hom_snp.vs_plink.pairs.tsv`). Writes `*.ibs_pair.{plink,hom}.dist.png` plus log-count versions. Does not reuse the hom-SNP `*.dist.png` that only shows pairs above 0.99. |
| `sample_identity_ploidy_ibs_dist.nf` | Within-ploidy PLINK and hom-SNP IBS pair histograms. Previous genome formula from `sample_group.txt`; breachr full-cohort `breachr_segments_all.tsv` drops a claimed subgenome when all 7 homoeologues are `subgenome_absent` or `subgenome_reference_mismatch` (hexaploid-labeled D mismatch → AABB; AB B mismatch → AA). Expected nulls (AB D-null, diploid off-subgenomes) are not corrections. Subgenome matrices: A → AA/AABB/AABBDD; B → SS/AABB/AABBDD; D → DD/AABBDD. Faceted histograms (linear + log count) and overlay density. `--mods` default `test_thin,test_common_inter`. |
| `sample_identity_ploidy_group_ibs_dist.nf` | Within-class IBS using each ploidy's own subgenomes together: AA on A, SS on B, DD on D; AABB = mean of A+B; AABBDD = mean of A+B+D. Two IBS types (PLINK and hom-SNP). Breachr-corrected labels as in `sample_identity_ploidy_ibs_dist.nf`. Publishes `all.sample.identity.ploidy_group_ibs.*` (does not overwrite per-subgenome `*.ploidy_ibs.*`). `--mods` default `test_thin,test_common_inter`. |

**Partial task notes** (workflow bodies in `subworkflows/local/partial/`):

| `--partial_task` | Deliverables / behaviour |
| --- | --- |
| `ld_redraw` | Re-run LD decay + cross-chr plots from existing `process/<mod>/variant/*.vcor` (no full processor). |
| `ld_rare_common` | Re-run three-colour LD decay / stacked r2 dist / scatter from existing `*.info.ld.vcor` + `*.info.afreq` on mixed-MAF mods (e.g. `test_thin`, `test_wap_refchr`, `test_wap_thin_refchr`). Rare = MAF < `hf_maf` (0.05). Class plots include rare-rare, rare-common, and common-common. Sampled MAF-vs-MAF scatter uses **pairwise-complete MAF** from `{mod}/{id}_test.plink2`. Pair table: `*.maf_scatter.info.tsv` (adds signed `D`, dosage-based `D_PRIME`, `DISTANCE_KB`). `|D'|` uses the sign-aware Lewontin denominator from dosages, not \(r^2/r_{\max}^2\). Decay / scatter / density: `*.dprime.png` + `*.dprime.scatter.png` + `*.dprime.dist.png` + `*.dprime.dist.log.png` (`log_{10}(density+1)`) + signed-D' `*.dprime.signed_prop.png` / `*.dprime.signed_boundary_stack.png` / `*.dprime.signed_interior_dist.png` + `*.dprime.info.tsv`. r2 decay bins remain `*.info.tsv`. Prefix `*.variant.ld_decay.rare_common.*`. |
| `assess_plink` | `plink2_assess_debug_slice` → `process/<mod>/`; `assess_plink_debug_plots` → `stats/<mod>/` via `assess_slice.py`. |
| `assess_vcf` | Legacy VCF assess on `process/<mod>/export/*.debug.vcf.gz`; prefer PLINK2 when pfiles exist. |
| `chr_counts` | `process/<mod>/info/<mod>.chr_variant_counts.tsv` + `.by_ref.tsv`. |
| `chr_compare` | Genome-wide density panels + thin/common fraction bars under `stats/thin_common_compare/`. |
| `rebuild_lib_stats` | `TEST_PLINK_STATS` on `process/test_rebulld_lib/` chr002 tables; LD plots skipped. |
| `mac_stats` | MAC bar (0–100) + het-fraction heatmap; `*.variant.mac.mac0.info.tsv` audit for MAC=0. |
| `mac_het_excess` | Wheat selfing-model excess-het sweep: PLINK2 `--het` median F on `het_source_mod` (default `test_common_only`), then `P(H>=H_obs\|MAC,F)` retain/drop counts on gcount under `mac_het_variant_mod` or `params.mod` (e.g. `test_rare_only`). Does **not** write a filtered pfile. Heatmaps: MAC vs H and MAC vs H/MAC for unfiltered / retained / dropped sites at MAC 0-100 / 0-200 / 0-500 / 0-1000, plus `heatmap_mac_h.filter.0_{100,200,500}.png` (white-to-red PowerNorm scale, excess-het H cutoff, MAC=5 line). Popdep JointGrid scatters (`*.variant.popdep.het_filter.scatter_{Depth,RelativeDepth}_{SD,CV}_vs_*_Mean.png` plus `*.log.png` log-log axes): mean vs SD / CV and relative mean vs relative SD / CV, coloured by pass/fail at `mac_het_retain_alpha`, with 100% fill x/y marginals (within-bin pass/fail count fraction; fail on top; 250×150 bins) (needs filled `*.popdep.info.tsv` under `process/{mod}/variant`; MAPQ30 grids: annotate with `popdep_annotate.nf --mod test_rare_only_mapq30 --popdep_dir …/_popdep_n500_gam_credible_mapq30` and `--mac_het_variant_mod test_rare_only` so plots do not overwrite MAPQ0 artefacts). `--mac_het_rh_diag` classifies `R_H=H/MAC` into bottom / middle / diagonal bands, re-estimates site-moment F after dropping `H=MAC` (`MAC>=5`) sites, and joins unfiltered plus optional `--mac_het_popdep_mapq30_mod test_rare_only_mapq30` depth, site MQ, and missingness. `--mac_het_rh_sample` (default on with rh_diag) runs PLINK2 `--het` on the all-het extract to test whether the diagonal is concentrated in few samples. Flags: `mac_het_sweep`, `mac_het_heatmap`, `mac_het_popdep_scatter`, `mac_het_rh_diag`, `mac_het_rh_sample`. |
| `mac_dist_redraw` | Re-draw MAC distribution log plots from existing gcount tables. |
| `mq_missing_reg` | MQ vs missing regression plots from `*.mq.info.tsv` + vmiss. |
| `popdep_missing_reg` | Depth vs missing regression plots from `*.popdep.info.tsv` + vmiss. |
| `abstract_mq_50_bams` | Full-chr bcftools mpileup site MQ → `process/v1_pileup_mq/`. |
| `main_raw_popdepth` | Full-chr TIGER popdepth → `{popdep_dir}/variant/chrNNN.popdep.txt.bgz` (+ tabix `.tbi`). |
| `aneuploidy_mapq` | Per-sample `samtools view -F 1796` scan → `{output_dir}/{job}/stats/aneuploidy_check/info/mapq_check/{sample}.mapq_depth_bin.tsv` (1 Mb bins: MAPQ histogram + `bin_mean_depth`). That directory is the scan archive. Analysis reads `params.mapq_1mb_dir` (`test_plink/process/v1_mapq_1mb`, 8288 tables; D_0565–D_0601 are the new_D rescan, P0255 is the 2026-11-16 rescan). A rescan does not update the frozen directory until the new tables are copied in. Skips samples whose archive TSV already exists when `mapq_skip_existing=true`. Optional `-c conf/mosdepth_aneuploidy_mapq.config` sets `mapq_max_forks=16`, `mapq_plot=false`. Sample list default: `{home_dir}/00data/05taxaBamMap/final.ALL.taxaBamMap.txt`. |
| `aneuploidy_breachr` | Reads `info/flagged_samples.tsv` (`aneuploid_flag=true`) and the 1 Mb tables in `params.mapq_1mb_dir` (`--mapq_check_dir` overrides). Publishes `info/breachr_check/` (`breachr_segments_all.tsv`, `cnv_misclassified_as_aneuploidy.tsv`, `breachr_reconcile_summary.tsv`). Optional `-c conf/breachr_flagged.config`. `aneuploidy_breachr_cohort` reads the same frozen directory. |
| `wheat_from_plink` | `RUN_WHEAT_FROM_PLINK` on existing merged test pfiles (`wheat_integrated_mod` required). |
| `sample_manifest` | Join `sample_group.txt` to taxaBamMap coverage; write `assoc.keep` (WAP) and `wgs_core.keep` (A,AB,ABD,WAP,HZNU,Nature) under `process/{mod}/`. QC plots are not published (`stats/sample_manifest` removed 2026-12-02). RefSeq v1.0 inventory still runs in the process work directory. |
| `cohort_freq` | PLINK2 `--freq` / `--freq counts` / `--missing` per (subgenome, cohort) → `process/{mod}/variant/{sg}.{cohort}.{afreq,acount,vmiss}`. Cohorts from `cohort_freq_cohorts`; keep files from `cohort_keep_dir` (default the `sample_manifest` mod). |
| `annotate_vep` | Sort/bgzip/tabix the IWGSC v1.1 GFF, then `vep --gff --fasta --tab` → `process/{mod}/variant/{id}.vep.tsv`. With `--vep_from_mod` it first builds one sites VCF per subgenome from the pvar **ID** column, which carries `<segment>-<segment_pos>` coordinates matching the GFF and FASTA even when `#CHROM`/`POS` are linear (`*_refchr` mods). Segments missing from the GFF are dropped, and segment 0 is renamed (`vep_unplaced_name`) because VEP reads the chromosome name `"0"` as Perl false and aborts. Narrow a rerun with `--vep_subgenomes`; skip the GFF sort with `--vep_prepared_gff`. |
| `annotate_snpeff` | Annotate the same sites VCFs as VEP. Default genome is the prebuilt 4.3 Lulab DB at `{home_dir}/00data/03ref/07snpeff` (numeric chroms 0–42, longest transcript; conda `anno` is 5.4c and cannot load that bin). Builds from GFF+FASTA only when that tree is missing. Reuses `process/{mod}/annotate/*.sites.vcf.gz` when present. FastCall ALT `I`/`D` are recoded for SnpEff 4.3 (`REF+N` / `<DEL>`) and restored in the published VCF. Writes `{id}.snpeff.vcf.gz` and a VEP-shaped `{id}.snpeff.tsv`. Burden still uses the VEP coding_mask. |
| `site_anno` | Stream one `00data/11epi_anno/chr*_featHighRes.bed.gz` per pfile chromosome and keep the rows a variant sits on → `stats/{mod}/info/{sg}.site_anno.tsv` with degeneracy, sequence element, conserved and regulatory classes. Those BEDs use RefSeq v1.0 **linear** coordinates, the same as `*_refchr` `#CHROM`/`POS`, so this join needs no lift-over — unlike `annotate_vep`, which must parse segment coordinates out of the variant ID. They cover chr1A–chr7D only, so `Others` is skipped. The `degeneration` code is **2 = 0-fold, 1 = 4-fold, 0 = 2/3-fold** (verified against reference codons, see `site_anno.py`); 4-fold sites are the neutral reference. |
| `gene_expr` | Normalize a TPM atlas onto v1.1 gene IDs → `stats/{mod}/info/*.gene_expr.tsv` with peak/mean TPM, per-group means, expression breadth and tau. v1.0 IDs map through the `previous_id` attribute on the GFF gene rows; LC genes are dropped rather than suffix-stripped, because HC and LC are numbered independently in v1.0. |
| `variant_sets` | Join coding masks to WGS-core/WAP frequencies → `stats/{mod}/info/*.variant_sets.tsv` plus one `process/{mod}/variant/*.{set}.extract` list per set for `plink2 --extract`. `--variant_sets_from_mod` derives coding masks and dual AF per subgenome from that mod's `{id}.vep.tsv` and `{id}.{cohort}.afreq` files, and picks up `{id}.site_anno.tsv` from the same mod's stats tree when present. With site annotation it adds `neutral_4fold`, `conserved_noncoding_rare_wap`, `regulatory_rare_wap` and `plof_conserved_rare_wap`; with `--variant_sets_gene_expr` it adds `plof_expressed_rare_wap`. On a WAP-only mod the two cohorts resolve to the same samples, so the dual-AF axis is degenerate — use an all-sample mod for a real WGS-core frequency. |
| `assoc_wap` | `plink2 --glm` on WAP only (`assoc.keep`), optionally restricted by a `variant_sets` extract list → `process/{mod}/assoc/`, Manhattan/QQ under `stats/{mod}/plots`. Structure PCs are computed once (`--assoc_wap_pca_source`, default `A`) and shared by every subgenome, since structure is a property of the individual; `--assoc_wap_covar` overrides them. `--assoc_wap_gcta` adds `gcta64 --make-grm --sparse-cutoff` (default 0.05) and `--fastGWA-mlm` on the same keep, trait, and PCs; chromosome names are recoded for GCTA and restored in `*.gcta.fastGWA`. `--assoc_wap_glm false` skips the GLM. `--assoc_wap_burden --assoc_wap_burden_set <set>` switches to the gene burden track (see below). |
| `phenotype_wap` | Align a wide phenotype table to `assoc.keep` → `process/{mod}/phenotype/*.pheno.tsv` (plink2 `--pheno`) plus per-trait coverage QC. No BLUE/BLUP; adjust replicates upstream. |

Historic runs in **`doc/progress/`** may still reference removed `workflow/Genetics/tmp/*.nf` paths; use `partial_router.nf` for new runs.

---

## Wheat integrated workflows (`modules/local/integrated/`)

Wheat integrated modes are run from **`main.nf`** when **`params.mod`** starts with **`wheat_`** (VCF `check_input` is skipped). PLINK2 compute lives in **`processor/processor_plink2.nf`**; plots/reports in **`stats/stats_integrated.nf`**; study wiring in **`subworkflows/local/ref_study/watkins_ana.nf`**.

Python matches genotype stats style: inline `#!/usr/bin/env python` imports from **`genetics.genomics.*`** and **`genetics.gwas.association_plot`** (no `python -m` CLI). **`genetics.wheat`** is a deprecated shim only — do not add new imports there.

### Routing summary

When `params.mod` starts with `wheat_`, the workflow runs `modules/local/integrated/integrated_wheat.nf`.

### Active `params.mod` values (wheat)

| `params.mod` | Input params | Python entry |
| --- | --- | --- |
| `wheat_snp_qc` | `wheat_table_input` | `genetics.wheat.snp_qc.run_snp_qc` |
| `wheat_pca_tsne` | `wheat_table_input` | `genetics.wheat.population_structure.run_population_structure` |
| `wheat_tagsnp` | `wheat_table_input` | `genetics.wheat.tagsnp.run_tagsnp_selection` |
| `wheat_hapmap` | `wheat_table_input` | `genetics.wheat.hapmap.run_hapmap_build` |
| `wheat_cnv` | `wheat_table_input` | `genetics.wheat.cnv.run_cnv_calling` |
| `wheat_genetic_map` | `wheat_table_input` | `genetics.wheat.genetic_map.run_genetic_map` |
| `wheat_gwas` | `wheat_gwas_genotype`, `wheat_gwas_phenotype` | `genetics.wheat.wheat_gwas.run_gwas` |
| `wheat_kgwas` | `wheat_kgwas_kmer_matrix`, `wheat_kgwas_phenotype` | `genetics.wheat.kgwas.run_kgwas` |

Tuning knobs (defaults in `conf/base.config`): `wheat_snp_qc_*`, `wheat_pca_*`, `wheat_tsne_*` (t-SNE on PLINK PCs in `wheat_pca_tsne`), `wheat_tagsnp_*`, `wheat_hapmap_window_size`, `wheat_cnv_*`, `wheat_gwas_trait`, `wheat_kgwas_trait`, `wheat_gcta_n_pcs` (default 3).

`wheat_gwas_tool=gcta` follows the GCTA 1.94.1 WEGA run: `plink2 --make-bed`, then `gcta64 --bfile --make-grm --thread-num`, then `gcta64 --grm --pca`. It publishes the dense GRM (`*.grm.bin`, `*.grm.N.bin`, `*.grm.id`) and the eigenvectors. This `gcta64` build does not launch `--mlma`, and `--fastGWA` is obsolete (`--fastGWA-mlm` needs a sparse GRM). Association plots stay on `plink2`, or on an existing file via `--wheat_gwas_association`.

### Required launch params (wheat)

- `output_dir`, `job`, `user_dir` (Conda `stats` env, same pattern as `modules/local/genotype/stats/stats.nf`)
- `mod` as one of the table rows above
- Paths per mod (e.g. `--wheat_table_input` for single-table tasks)

`home_dir` / `src_dir` are not used by wheat processes but may still be set for a uniform CLI with other mods.

### Wheat output layout

Artifacts publish under **`{output_dir}/{job}/stats/{mod}/info`** (TSV) and **`.../plots`** (PNG when figures exist). Compute products publish under **`{output_dir}/{job}/process/{mod}/compute`**. For per–subgenome **`wheat_pca_tsne`** from PLINK2, expect **`*.pca.tsv`**, **`*.eigen.tsv`**, **`*.tsne.tsv`**, **`*.pca.png`**, **`*.variance.png`**, **`*.tsne.png`** (prefix = subgenome id). Table-only entry modes use **`{mod}`** as the prefix (e.g. `wheat_gwas.gwas.tsv`).

Topic folders under `modules/local/integrated/` (`gwas/`, `snp_qc/`, …) are organizational only; the executable surface is **`integrated_wheat.nf`** plus **`main.nf`** routing.

### Example (`wheat_snp_qc`)

```text
nextflow run /data/home/tusr1/git/script/workflow/Genetics/main.nf \
  -c /data/home/tusr1/git/script/workflow/Genetics/nextflow.config \
  --user_dir /data/home/tusr1 \
  --output_dir /path/to/out \
  --job demo_wheat \
  --mod wheat_snp_qc \
  --wheat_table_input /path/to/snp_summary.tsv
```

Log production runs in today's **`doc/progress/YYYY-MM-DD.md`** per **`progress-logging.mdc`**.

---

## Where and how to run (workstation policy)

**Do not run from the git repo.** Use the vmap4 project workspace with a **two-level** folder layout:

| Level | Path pattern | Example |
| --- | --- | --- |
| Project root | `/data/home/tusr1/01projects/vmap4/` | All runtime work lives here |
| Task module | `<NN><area>.<topic>/` | `12stats.genome/` — current stats (10stats.genome ended at 99) |
| Run attempt | `<NN>run` or `<NN>run_<slug>/` | `57run_mac_stats_test_thin`, `23run_assess_plink2_debug_stub` |

**Before each new run:**

1. `cd /data/home/tusr1/01projects/vmap4/<module>/`
2. List existing `*run*` folders; set `NN` to max + 1 (zero-padded: `01`, `02`, … `63`, …).
3. `mkdir -p <NN>run_<descriptive_slug>` and `cd` into it.
4. Launch with absolute repo paths, e.g.:
   - Full router: `…/workflow/Genetics/main.nf`
   - Partial: `…/subworkflows/local/entry/partial_router.nf --partial_task <name>`
   - Always: `-c /data/home/tusr1/git/script/workflow/Genetics/nextflow.config`
5. Append **cwd + full command** to today's **`doc/progress/YYYY-MM-DD.md`** (`#### NF replay`).

**Conventions**

- **Do not reuse** an old run folder for a fresh attempt — create the next `NNrun_…`. When a module's highest `NNrun_*` is **99**, open successor **`NN+2<name>/`** (e.g. `10stats.genome` → `12stats.genome`); do not create `100run_*`.
- **Conda `run`** for Nextflow and **`screen`** (use `screen` from env `run` via `conda activate run`; not system `/usr/bin/screen`); **`stats`** for Python stats processes inside NF.
- **Conda `popstruct`** (`environment_popstruct.yml`) for the population-structure track: `admixture`, `rapidnj`, `FastTree`, `plink`/`plink2`, `vcftools`, `bcftools`/`samtools`/`htslib`, and the Python plotting/analysis stack **without** Hail or the JDK pin. Processes in `modules/local/genotype/processor/processor_popstruct.nf` declare it explicitly; pytest/ruff still run from `stats`.
- **`screen`** for long production runs (`conda activate run` before `screen`; re-activate inside the session); `-preview` / small debug exempt.
- **Read-only inputs:** `/data1/dazheng_tusr1/vmap4.VCF.v1` (prepared `test_plink/process` paths in **`doc/KNOWLEDGE_README.md`** / **`doc/project_knowledge/`**).
- **Ephemeral preview dirs** (`00nf_preview*`) under `vmap4/` are OK for syntax smoke tests.

**Partial-task → typical slug examples**

| `--partial_task` | Example run folder under `08stats.genome/` |
| --- | --- |
| `assess_plink` | `24run_assess_plink2_full_test_thin` |
| `ld_redraw` | `16run_ld_plots_redraw_test_thin` |
| `ld_rare_common` | `80run_ld_rare_common_test_thin` under `10stats.genome/` |
| `mac_stats` | `57run_mac_stats_test_thin` |
| `mac_het_excess` | `01run_popdep_het_filter_fill_test_rare_only` under `12stats.genome/` (earlier `79run_*` under `10stats.genome/`) |
| `chr_compare` | `51run_chr_variant_compare_plots` |
| `wheat_from_plink` | `43run_wheat_pca_grp_test_thin` |
| `sample_manifest` | `57run_sample_manifest` under `12stats.genome/` |
| `cohort_freq` / `annotate_vep` / `variant_sets` / `assoc_wap` / `phenotype_wap` | `59run_wap_ph_gwas_chain`, `60run_wap_ph_assoc_final`, `61run_wap_annotate_vep`, `62run_wap_variant_sets` under `12stats.genome/` (first full plant-height run on `test_wap_refchr`) |
| `site_anno` / `gene_expr` | `63run_wap_site_anno`, `64run_wap_gene_expr` under `12stats.genome/` |
| `aneuploidy_mapq` | `15run_mapq_full_cohort` under `11aneuploidy/` |
| `aneuploidy_breachr` | `16run_breachr_flagged_test` under `11aneuploidy/` |

Authoritative guardrails: **`.cursor/rules/workstation-core.mdc`** and **`.cursor/rules/workstation-nextflow.mdc`**.

---

## Downstream tools

Processes invoke **`src/python`**, **`src/r`**, and **`src/java`** as configured in each `process` block (typically conda `stats` under `params.user_dir` for Python stats). Keep processor vs stats boundaries as in **`workstation-nextflow.mdc`** (heavy `plink2` in `modules/local/genotype/processor/`; plotting / summarization under `modules/local/genotype/stats/`).

---

## Further reading

- **`doc/progress/`** — daily engineering narrative and **`#### NF replay`** command blocks.
- **`doc/PROGRESS_README.md`** — index to recent daily files.
- **`doc/KNOWLEDGE_README.md`** — structured project registry (paths, runs, layout).
- **`.cursor/rules/workstation-*.mdc`** — workstation and pipeline policy.
