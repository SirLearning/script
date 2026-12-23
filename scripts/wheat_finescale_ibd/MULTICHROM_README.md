# Cross-chromosome engineering checkpoint

Run: `/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom`.
Key outputs: [window extraction inventory](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/extraction_inventory.tsv),
[painting marker inventory](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/painting/multichrom_inventory_v2.tsv),
[window quality summary](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/painting/multichrom_window_summary_v2.tsv),
[subgenome quality summary](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/painting/multichrom_sg_summary_v2.tsv),
[caller comparison and gates](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/reports_v2/windows.tsv),
[same-window overlap](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/reports_v2/colocalization.tsv),
[passing overlap coordinates](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/reports_v2/overlap_spacing_pass.tsv),
[excluded 7B overlap coordinates](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/reports_v2/overlap_spacing_excluded.tsv),
[85-line first-window benchmark](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/benchmark85/benchmark_summary.json),
[85-line 20-window status](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/projection85_multichrom_v1/summary_v1/windows.tsv),
[85-line pair exposure](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/projection85_multichrom_v1/summary_v1/pair_by_sg.tsv),
[85-line recipient support](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/projection85_multichrom_v1/summary_v1/target_by_sg.tsv),
[pooled proxy coverage](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/projection85_multichrom_v1/pool_proxy_v1/coverage_confusion.tsv),
[pooled proxy audit](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/projection85_multichrom_v1/pool_proxy_v1/audit.json),
[coverage and limitation manifest](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/projection85_multichrom_v1/pool_proxy_v1/limitations_manifest.json),
[32-line candidate-sharing sensitivity report](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/region_sharing_v1/README.md),
[candidate-sharing overview figure](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/region_sharing_v1/candidate_sharing_overview_v3.png),
[1A full-target release report](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/painting/projection_full_v3/README.md),
[1A sample results](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/painting/projection_full_v3/projection_summary.tsv),
[1A coverage](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/painting/projection_full_v3/coverage.tsv),
[1A diagnostic baselines](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/painting/projection_full_v3/diagnostic_baselines.tsv),
and [EM and regional-block diagnostics](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/painting/em_k_v1/sg_k_diagnostics.tsv).

This is a 32-line method diagnostic, not a population-wide result or evidence
of historical IBD, ancestry, admixture, or region of origin. The 32 fixed LR/CL
lines are not established unrelated; they are a selected training panel. The
21 short distal windows were chosen on the CsRe genetic map, not to represent
the genome. All 21 raw inputs contain the fixed panel; sites used for the
comparisons are complete, homozygous, polymorphic SNPs, so 0/0 and 1/1 can be
written as 0|0 and 1|1 without assigning heterozygote phase. This stringent
selection and the prior all-sample ascertainment limit applicability.

The frozen selection plan is `map_window_plan_v2.json`, SHA-256
`b590e1512033290b8715d29057b3f2e9688c307b3d5d18415f5d3744af4b997d`.
Twenty-one unique chromosome windows were extracted (19,535,250 raw records;
`extraction_inventory.tsv`); total PLINK extraction and export log times were
391 and 32 seconds, respectively, excluding orchestration and later analysis.
The first window was run manually and independently validated; the remaining
20 have per-window `genotypes/chr*_extraction.json` with commands and hashes.
These timings do not establish full-cohort runtime. A 5,704-ID all-pairs panel,
if present in the same subgenome, would have 16,264,956 pairs versus 496 here;
that combinatorial ratio is not an algorithmic runtime forecast.

`painting/multichrom_inventory_v2.tsv`, `painting/multichrom_summary_v2.json`,
`painting/multichrom_window_summary_v2.tsv` and
`painting/multichrom_sg_summary_v2.tsv` are the authoritative independent
marker-loss and CP summaries. Earlier unversioned summaries are superseded.
All 21 CP linked and
unlinked jobs and matrix checks exited successfully. Source-map gate success
is not sufficient after filtering: 7B retained-marker gaps reach 5,854,163 bp
and 3.6441 cM, so it is diagnostic and excluded from the 20-window aggregate.
2A has only 571 retained SNPs; 2A and 7D additionally have published
introgression context. For every window, report retained marker count, genetic
span and both maximum physical and genetic steps; even passing these thresholds
does not validate the genetic map or detect all map errors.

Original UW IBDseq r1206 and official hap-IBD ran on identical selected sites
and 32 samples in all 21 windows, each exit 0. IBDseq performs its own LD
filtering; its retained counts are in `ibd/reports_v2/windows.tsv`. For 1A,
33,726 sites became 1,744 after IBDseq LD filtering. Hap-IBD's four homolog
copies are collapsed per individual pair; HBD is excluded. The report checks
IDs, chromosome, endpoints, source marker membership, field count, finite
method-specific LOD/cM, cM against the map, four distinct homolog copies, and
logged denominators. Empty candidate output is a valid observed no-call, not
proof of no shared ancestry. In particular, 2A has 0 IBDseq and 61 hap-IBD
candidate pairs; the 571-site panel is too sparse to interpret this difference
as biological absence. 3D has 8 versus 343 candidate pairs and 5B 17 versus
181; these are post-hoc method-discordance flags.

`ibd/reports_v2/` contains per-window `windows.tsv`, individual-pair
`pairwise.tsv`, non-bridged within-window `segments.tsv`, 32-by-32 physical-bp
`matrices.json`, and matched descriptive CP comparisons. Unreported pairs have
zero candidate bp, not a confirmed negative. The passing-window aggregate has
7 A, 6 B, 7 D windows and is in `aggregate_by_subgenome.tsv`; the earlier
177-pair intersection is an *any-window pair-set* intersection, not a
co-localization count. `colocalization.tsv` computes same-pair same-window
intersection: over 9,920 eligible pair-window exposures, 223 have candidates
from both methods and 195 have positive overlap, with summed intersection
632,496,673 bp and union 2,983,114,900 bp (bp Jaccard 0.2120). These sums
are pair-window observations, not unique genome coverage. A/B/D bp Jaccards
are 0.2472/0.3431/0.1020; 7B is shown separately. Per-segment marker and local
map-step resolution are in `segment_resolution.tsv`. Exact same-pair,
same-window intersection coordinates are in `overlap_spacing_pass.tsv` and
`overlap_spacing_excluded.tsv`; method-specific candidate unions are likewise
split in `segments_spacing_pass.tsv` and `segments_spacing_excluded.tsv`.
The excluded files contain 7B and are diagnostic only.

Post-hoc `leave_one_window_out.tsv` preserves the unchanged 20-window main
set. Omitting 3D changes hap-IBD any-window positive pairs from 461 to 375;
omitting 5B changes 461 to 444; omitting sparse 2A changes 461 to 459. These
are sensitivity diagnostics, not criteria for dropping discordant windows.
IBD-only NNLS has no regional LR labels in the fixed 32-line train manifest;
zero LR-donor candidate vectors also occur by subgenome (IBDseq A/B/D 3/2/11
of 32; hap-IBD 0/0/1). No geographic inference follows from these outputs.

Exact commands, exit status and output prefixes are in the 2026-12-19 daily
replay entries and the per-window extraction/caller and painting status logs.
Replay needs a new run and new prefixes; current scripts deliberately reject
existing outputs. `test_multichrom_reports.py` independently recomputes
same-window intersections from segment outputs and checks all 10,416 pair
rows, raw line counts, spacing gates, matrices and zero-denominator behavior.
The dated daily replay contains the actual batch invocations. A separate 1A
85-line projection and IBDseq engineering benchmark, a full-target 1A
projection, and 20-window EM diagnostics exist. A calibrated 20-window
analysis and whole-genome projection remain incomplete. Aggregated
fineSTRUCTURE diagnostics use unestimated c and have pronounced sensitivity;
they are not definitive population clusters.

The audited 1A projection has reached its engineering terminal state: 2,555
eligible targets were processed, 2,547 scored and eight abstained for low
callability, after excluding 16 references and 229 screened reference-component
members from the 2,800 representatives. It uses fixed uncalibrated CP
parameters and one selected window, with no imputation and no genome-wide
interpretation. The 23 unused diagnostic component representatives included
only two East Asian lines; 18/23 matched the proxy label versus 21/23 for a
fixed always-Europe baseline. These data are too sparse and confounded for
geographic generalization. K10 and cohort-wide PCA baselines have differing
denominators and use transductive information. Full details and artifacts are
in the linked release report.

Calibration remains unresolved: 7B failed retained-marker spacing; 2D EM
returned mutation zero and 5A/6A produced NaN failures, which were retained.
A and D lack complete valid EM windows and B failed the prespecified regional
block gate at k=5, 10 and 20. No subgenome has an accepted c. An earlier 1A
training-marker selection used an incorrect virtual-memory limit because the
`ulimit -v` value was supplied in KiB; it was manually stopped with exit 130,
its partial files retained, and the corrected v2 basis used for the terminal
projection. Earlier full-scale v1/v2 plans were dry runs and are superseded by
the audited v3 run. The terminal engineering checkpoint does not complete the
biological or whole-genome goals.

The 85-LR 1A benchmark is in `ibd/benchmark85/`: eight training backbone
donors, eight training surrogates and 69 previously evaluated targets, using
38,227 training-defined sites with original unphased GT fields retained.
All-sample source ascertainment and previous target use remain limitations.
Selection exited 0 in 21.56 seconds, peak RSS 103,124 KiB; original IBDseq
exited 0 in 23.02 seconds on two threads, peak RSS 643,720 KiB, and retained
773 sites after LD filtering. These measurements do not justify a large-panel
runtime projection. At a descriptive >=50% pair-callability floor and with
recorded same-component donor pairs excluded, all 69 targets had eight eligible
donors but 28 had no candidate against any eligible donor; six of eight
surrogates also had all-zero vectors. No candidate is not proof of no sharing.
The 41 nonzero complete target-by-eight-donor candidate-bp rows have numerical
rank 7. Rank does not establish regional identifiability or accuracy; no NNLS
was fitted at this first-window checkpoint. `pair_callability.tsv`, `pair_candidates.tsv`, `target_summary.tsv`,
`role_region_support.tsv`, `donor_support.tsv` and `rank_diagnostics.json`
preserve denominators and diagnostic results. Independent tests compared all
38,227 selected records byte-for-byte to original VCF and recomputed a pair's
callability; these passed, but the previously evaluated 69 are not an
independent validation cohort.

The same frozen 85 LR lines were subsequently evaluated on 19 additional
windows under `ibd/projection85_multichrom_v1/`; 7B was excluded in advance.
Each window's SNP basis is defined by the same eight backbone and eight
surrogates, with no target-driven site choice; original recipient GTs remain
unchanged. All 19 passed their own retained-marker and map-spacing gates and
completed official IBDseq and pair audits. With existing 1A, the per-window
status, selected/LD-retained marker counts and raw candidate lines are in
`summary_v1/windows.tsv`. Across the 69 previously evaluated targets, each of
their eight donor pairs has 7/7 eligible A windows, 5–6/6 B windows and 6–7/7
D windows under the >=50% jointly called and recorded-component exclusion
rule. The numbers of targets with all-zero eligible donor candidate vectors
are A 10, B 1, D 44 and all 20 windows combined 0; for the eight surrogate
lines these counts are 4, 0, 7 and 0. Pair/SG denominators and absent-window
status are explicit; no-call is not evidence of no sharing.

The eight-surrogate by eight-donor complete-exposure candidate-bp matrix has
rank 6 for B and 7 for all 20 windows; leave-one-window-out ranks range 5–6
for B and remain 7 for the combined matrix. This numerical rank neither
establishes nor disproves a two-region model. The surrogates participated in
site selection and the 69 targets were used in previous assessments, so
neither is independent cross-validation. No ancestry claim is warranted from
these results. The 19 added windows' 95 timed stages total
1,530.94 seconds, maximum stage RSS 5,422,132 KiB, and about 805 MB logical
output; this excludes orchestration and cannot predict full-cohort scaling.
Independent tests checked 20-window pair exposure and compared all selected
1B VCF records against raw input. A roughly seven-second single-core regression
test overlapped the two-core batch; if the separate two-core EM job was fully
active, the shared four-core target may briefly have been exceeded.

### Frozen post-exploration pooled proxy diagnostic

`pool_proxy_v1/` contains a separately preregistered, descriptive two-reference
NNLS diagnostic on the same 85 lines; it is not an ancestry estimator or an
independent prediction or OOD validation. For each recipient, all eight donors
and all 64 reference/donor pairs must be eligible in a window. Each donor's
candidate bp is divided by its selected-marker observed span; windows are
averaged within SG and the three SG equally. The observed span is not a
callable-genome denominator. The fixed rules require two common windows per SG
and abstain for zero vector, poor reference conditioning, residual exceeding a
training-only leave-one-surrogate 90th percentile, unavailable leave-one-out
refits or >0.25 fraction variation. Input/fit hashes were frozen before the
post-fit scoring code joined previously used target labels. A column-format
inspection inadvertently displayed four target labels before fitting; these
were not used to choose a threshold, but the procedure was not fully blinded.

Among all 69 previously evaluated targets, 22 received a score and 47
abstained. Among 48 labeled East Asian or European, 16 were scored and 15
matched their existing label; counting abstentions in the denominator gives
15/48. A fixed Europe tie-break majority baseline matched 11 of those same 16.
European coverage was 11/24 with 11 matches; East Asian coverage was 5/24 with
4 matches. Six of 21 out-of-reference or unassigned targets received a forced
two-class score, so this residual rule does not reliably reject such samples.
The nominal 15/16 Wilson interval assumes independent targets, an assumption
not established here, and the scored subset is selected by abstention.
Abstention reasons overlap: reference sensitivity 27, window sensitivity 22,
training-residual rule 14, missing window refits 7 and missing reference
refits 1. `coverage_confusion.tsv`, `reference_loo_summary.tsv`,
`sensitivity_unlabeled.tsv` and `audit.json` preserve denominators, internal
folds and failures. The surrogate folds are not independent of site
selection. The low- and high-training-marker-density sensitivities were both
unavailable for all 69 targets because at least one SG had no window in each
subset; this limitation was reported, not added as an unregistered abstention
rule. The pooled-bp and equal-SG fraction estimates differed by a median
absolute 0.0051 and maximum 0.1554 across 69 comparable fits. Seven of 1,377
leave-window refits had zero vectors; one of 552 leave-reference refits had
zero coefficients. These unavailable refits contributed to abstention.
An independent audit recalculated 2,136 sensitivity support sets;
three tests passed. Matching 1A CP and 20-window IBD gave 17 same threshold
classes among 22 jointly scored IDs, but CP chunk copying and IBD candidate
bp are different features, with different window exposure; this is not an
interchangeability test. Study and region confounding, incomplete pedigree,
all-sample source ascertainment and cohort-dependent LD filtering remain.

## Prospective larger-panel regional IBD candidate pilot

Before any new calling, freeze an auditable, component-separated, stratified
LR reference and CL/holdout panel from `44run/panel/inventory_v2/inventory.tsv`,
`relationship_v2/splits.tsv`, and `39run_global_history/samples.tsv`; join
unique IDs and region labels explicitly, report unavailable regions, ancestry
metadata, studies and SG-specific missingness. Geographic labels are proxies,
not true ancestry. The 2,800 provisional representatives include unassessed
relationships; group and study confounding persists. Exclude same accession
and donors sharing an assessed component with a recipient; explicitly report
unassessed relationships. Freeze discovery/tuning/held-out components and
references before computing labels or thresholds, with no recipient as its
own reference. Retain 7B only as a separately marked sensitivity, and retain
2A/7D caveats.

Start with a prespecified small balanced LR/CL panel and a few of the accepted
windows, using original unphased GTs with explicit callability and missingness
denominators, frozen per-window filtering and IBDseq parameters. Record input
and post-LD marker counts, empty outputs, and pair-callable exposure; avoid
requiring every sample complete at each site. Test reproducible engineered
positive copies, untouched controls, LD-preserving and ancestry/study-matched
negative controls, and threshold/density sensitivity. A blinded, held-out
regional proxy comparison must beat a frozen simple baseline with adequate
coverage and prespecified abstention; unavailable family pedigrees or natural
phase truth prevent a claim of validated IBD. Report study/region imbalance and
the limits of marker ascertainment. The 32-line timing and sparse, discordant
windows cannot justify projecting 2,800 or 5,704 lines: a resource-capped
larger pilot with measured peak memory, wall time, disk and non-linear pair
scaling is required before any all-pairs estimate or expansion. This paragraph
is a proposed design, not authorization to launch a job.
