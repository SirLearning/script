# Exploratory wheat panel and painting pilot

This is a 32-line training-only engineering pilot, not a population-wide
ancestry estimate, validated clustering, IBD call set, or held-out prediction.
Run outputs live under
`/data/home/tusr1/01projects/vmap4/22popstruct.genome/44run_finescale_ibd_pilot/panel/`.
Original inputs and prior outputs must be retained; every script uses fresh
output names. Scripts are run with `python -B` in the `stats` environment.

## Panel and safeguards

`inventory_v2/inventory.tsv` accounts for 5,704 metadata IDs. Primary LR/CL
QC uses at least 10,000 total and called sampled variants in each subgenome,
missingness <= 0.20 and called heterozygosity <= 0.05. `relationship_v3/`
screens 3,540 LR/CL against LD-pruned sites from all-source-sample-ascertained
random variant panels. Pairwise joint-call floors are 1,000 and 50% of the
selected sites for each subgenome. 24,938 of 6,264,030 pairs were not
assessed; all samples have at least one such pair. At each of the three
discordance thresholds and seeds, no eligible representative pairs across
splits failed this floor. This does not establish unrelatedness. Same-ID
accessions and detected near-copy edges are held in connected components.
`verify_splits.py` verifies hashes, nine primary and alternate splits and
component/edge consistency; `relationships/plink_pair_chr1A.check.json`
records a 872-site PLINK cross-check (826 joint, 25 discordant).

`cp_train32/train32.tsv` contains 16 LR and 16 CL training IDs from distinct
detected components. Ranking was minimum worst chromosome missingness, then
minimum sum and sample-ID tie break; this selects on quality and is not a
representative population sample. Strict observed homozygous polymorphic
sites from the 17–33 Mb full 128-sample filtered inputs give 34,143/15,165/
27,502 A/B/D sites. No heterozygous call was assigned an arbitrary phase.
The 128-sample input was originally filtered using all samples; neither that
ascertainment nor this quality selection is an independent validation.

## ChromoPainter and fineSTRUCTURE

The official noncommercial-use CP/fineSTRUCTURE source was fetched from
`danjlawson/finestructure4` commit `8b307598144e532f822c2d8dbf86d6de3fd5d3a9`
into sibling run directory `finestructure_official_8b30759/`. Source manifest
lists 113 Git blobs: 111 byte-exact, with one appended newline in each licence
text. The local GCC 16.2/GSL build is `build/fs`; no upstream install script
was run. Licences restrict use to noncommercial purposes, consistent with
the confirmed lab research context; no redistribution is authorized here.

`cp_prepare.py` requires 32 unique samples, a matching chromosome and map,
strictly complete homozygous biallelic ACGT calls, finite monotone map values,
and map bracketing. It linearly interpolates the unchanged empirical map into
CP rates. Current phase and recombination inputs were regenerated after the
checks were added and were byte-identical to those used. The map has long
plateaus and abrupt steps; CP internally floors rates <= 1e-15 Morgans/bp to
1e-15. Added map distances are approximately 1.02e-6, 1.53e-6 and 0.80e-6 cM
for A/B/D, respectively. Such map structure limits interpretation regardless
of the small integrated floor. The first one-recipient run was interrupted
after its OpenMP thread count was found unset; partial outputs are retained.

Six all-versus-all matrices under `cp_train32/all_chr1{A,B,D}_{linked,unlinked}`
completed using `fs cp -j -a 0 0`, `-n 100 -M 0.01 -s 0`, no EM and four
OpenMP threads. These are fixed engineering settings, not calibrated values.
`summarize_cp.py` checks all diagonals are zero and records raw proportions,
equal-per-donor references (15/31 within class, 16/31 between class), and
donor-normalized sensitivity in `copy_summary_v2.tsv`. Distinct detected
components do not exclude more distant relatives.

Directional `lr_to_cl_chr1{A,B,D}` matrices use `-f directional.donors`:
16 LR individual donors and 16 distinct CL recipients from the same training
panel. `check_directional.py` validates class separation and matrix hashes.
These are not held-out results. A held-out NNLS pilot has not been run because
comparable out-of-sample recipient/reference inputs have not been verified.

For each linked SG matrix, two exploratory fineSTRUCTURE chains used seeds
4101/4102, initial K=1/32, `-c 1 -x 5000 -y 5000 -z 100`. The likelihood
correction c=1 is an unestimated assumption, not a calibrated estimate.
ChromoCombine reported zero usable regions and c=0 with an explicit invalid
estimate warning for each SG; those c=0 matrices were not used. Chain
coassignment matrices and pairwise differences are in `fs_chains/`; short
chains and their agreement do not establish convergence or valid clusters.
The masked Beagle and LR regional proxy diagnostics below have since been
completed; no statistical phasing validation is complete.

## Masked Beagle diagnostic (SynOpRIL map)

`beagle_mask_v2/` holds three 10,000-site inputs and fixed SHA256 masks of 2%
of originally observed genotypes, seed 20261219. Input checks require 128
unique samples, one matching map chromosome, increasing unique positions,
valid biallelic ACGT alleles and finite monotone map anchors. Original INFO
fields were removed before inference. `beagle_score.py` joins the unmasked,
masked and predicted VCFs by exact chromosome, position, ID, REF, ALT and
sample order, checks every truth call is absent from the masked input, and
checks other input calls were unchanged. It compares unordered GTs. Focused
malformed-input checks are in `test_beagle_mask.py`.

Mask counts A/B/D were 23,498/21,951/24,406, all scorable. In the held-out
subset, recovery was 5,580/5,804 (96.1%), 4,394/5,237 (83.9%) and
5,824/5,967 (97.6%). The training-majority baselines were 82.0%, 90.1% and
81.4%. Heterozygote recovery was 32/74, 40/76 and 47/86 respectively. The B
result is worse than its majority baseline. `chr1{A,B,D}.scores.tsv` reports
denominators by split, class, area, sample, genotype, training MAF and site and
sample missingness. Wilson bounds assume independent calls; linkage and
repeated samples mean these are nominal, not calibrated uncertainty. The
output was GT-only despite `gp=true`, so genotype posterior confidence is not
available. Evaluation masks only originally called data; it does not measure
recovery of naturally missing genotypes. All-sample site ascertainment and
joint transductive phasing limit the holdout interpretation. Genotype recovery
does not validate phase, and these outputs are not accepted for IBD inference.

## Held-out LR regional proxy pilot (SynOpRIL map)

`regional_lr_v1/` contains a training-only LR backbone (four European and four
East Asian donors), eight disjoint LR surrogates (four from each region), and
held-out recipients. IDs were selected lexicographically within the training
regions before examining held-out calls; all have distinct detected component
IDs, which does not prove unrelatedness. Markers had to be observed homozygous
in all 16 training samples and polymorphic in the donor backbone, resulting in
2,298/1,124/2,268 A/B/D markers. Held-out heterozygotes and missing calls use
CP recipient code 9. Source inspection and a four-site controlled comparison
in `cp_missing_check/` show recipient code 9 has donor-neutral emission; this
does not validate missing donor calls, which are not used. At least 50% of the
training-defined markers must be observed homozygous per recipient. Held-out
retention was 32/32, 28/32 and 31/32 for A/B/D.

Copy-count donor vectors were normalized to sum one. NNLS used the two LR
surrogate-region mean vectors as its fixed reference; target labels were not
used in fitting. `heldout_proxy.tsv` contains model rank/condition, residuals,
per-recipient callability and leave-one-surrogate sensitivity ranges. These
ranges are not confidence intervals. Among represented held-out LR, there
were eight European and only one East Asian line: selecting the larger weight
gave 6/9, 6/9 and 8/9 for A/B/D, versus 8/9 for an always-Europe baseline.
Small sample size and study/relatedness confounding prohibit generalization.
Recipients from other or missing regions are outside the reference, and CL
weights are descriptive only. Weights are not ancestry proportions. This is
not a validated production prediction.

## Additional LR held-out diagnostic

`regional_lr_v2/` freezes the previous eight LR donors, eight LR surrogates,
training-only ordered SNP alleles, CP reference matrices, SynOpRIL maps and
fixed parameters. `freeze.json` records SHA-256 hashes of 24 inputs; all
matched after fitting. `regional_select_new.py` selected unused LR holdout
representatives in deterministic ID order, excluding the prior 128 samples
and their detected components and selecting at most one per remaining
component: 24 East Asian, 24 European and 21 out-of-reference or unknown
controls. The selected IDs were not ranked by genotype or outcome. Distinct
detected components do not prove unrelatedness. Original variant ascertainment
included all source samples.

PLINK extracted frozen marker IDs from the original v4 genotypes. Exact
chromosome, position, ID, REF and ALT checks matched all 2,298/1,124/2,268
A/B/D markers; no allele flip was accepted. All 69 selected samples were
present; the 50% observed-homozygote floor retained 69/67/67. Per-sample
status is in `chr1{A,B,D}_new.manifest.tsv`. The fixed CP donor vectors and
training-surrogate means were used without holdout labels for fitting;
`predictions.tsv` includes residuals and leave-one-surrogate ranges, not
calibrated uncertainty. No residual-based out-of-distribution threshold was
validated, so predictions for out-of-reference controls are not region calls.

Among represented scored LR, A was correct 29/48, B 35/47 and D 34/46.
The frozen always-Europe baseline was 24/48, 23/47 and 23/46; after B's one
European abstention the observed-majority East Asian baseline is 24/47.
Watkins-only descriptive sensitivity was 16/30, 22/30 and 21/29, versus
always-Europe 20/30, 20/30 and 19/29. `confusion.tsv` and
`summary_sensitivity.tsv` give per-region counts and nominal Wilson intervals;
these do not address study clustering or nonrandom sampling. In the selected
holdouts, Europe was 20/24 Watkins and East Asia 10/24 Watkins, with additional
studies in East Asia. The models and thresholds were not tuned on these labels.
The results describe this selected cohort, not population-wide accuracy or
ancestry. `study_coverage.tsv` retains the per-study breakdown.

The matched-mask CsRe Beagle sensitivity is in `csre_compare_v1/`; all three
use exactly the `beagle_mask_v2/` truth and the same Beagle seed. The CsRe 1A
map passed the stated 2 Mb/2 cM interval gap gate; 1B and 1D did not and are
strictly ungated diagnostics. Held-out genotype recovery A/B/D was
5,718/5,804, 5,122/5,237 and 5,886/5,967. Heterozygote recovery was
38/74, 36/76 and 58/86. Despite stronger overall B recovery than the
SynOpRIL run, neither this diagnostic nor the output phase validates the B/D
maps or supports production IBD calls. The CsRe CP sensitivity is not run.

## Replay and checks

Use fresh output directories/prefixes. The analysis commands below show the
interfaces; resolve `RUN` to the run directory named above and use the conda
`stats` Python and `popstruct` PLINK/Java installations.

```bash
python -B /data/home/tusr1/git/script/scripts/wheat_panel/verify_splits.py \
  "$RUN/panel/inventory_v2/inventory.tsv" "$RUN/panel/relationship_v3"
python -B /data/home/tusr1/git/script/scripts/wheat_panel/select_training.py \
  "$RUN/compare_17_33/panel.tsv" "$NEW_WORK"
python -B /data/home/tusr1/git/script/scripts/wheat_panel/cp_sites.py \
  "$NEW_WORK/train_chr1A.gcount" "$NEW_WORK/chr1A.snplist"
python -B /data/home/tusr1/git/script/scripts/wheat_panel/cp_prepare.py \
  "$NEW_WORK/cp_chr1A.vcf.gz" "$RUN/map_synopril/17_33Mb/chr1A_33Mb.map" \
  "$NEW_WORK/new_cp_chr1A"
OMP_NUM_THREADS=4 "$RUN/finestructure_official_8b30759/build/fs" cp -j -a 0 0 \
  -g "$NEW_WORK/new_cp_chr1A.phase" -t "$NEW_WORK/new_cp_chr1A.ids" \
  -r "$NEW_WORK/new_cp_chr1A.rec" -n 100 -M 0.01 -s 0 -o "$NEW_WORK/new_linked"
```

The selection command needs PLINK sample-missingness files `chr1{A,B,D}.smiss`
in `NEW_WORK`; the CP input steps need PLINK `--geno-counts` on the selected
32 samples and a VCF exported for the selected SNP list. The full invocations,
parameters, exit status and source input paths are preserved in the run-local
PLINK logs and CP/fineSTRUCTURE stdout files. Run the focused tests from the
repo root with `python -B scripts/wheat_panel/test_inventory.py` and
`python -B scripts/wheat_panel/test_relationships.py`.

For the masked Beagle diagnostic, with fresh `NEW_MASK_PREFIX`, use the fixed
input `"$RUN/compare_17_33/chr1A_10k.vcf.gz"`, panel
`"$RUN/compare_17_33/panel.tsv"`, and map
`"$RUN/map_synopril/17_33Mb/chr1A_33Mb.map"`:

```bash
python -B /data/home/tusr1/git/script/scripts/wheat_panel/beagle_mask.py \
  "$RUN/compare_17_33/chr1A_10k.vcf.gz" "$RUN/compare_17_33/panel.tsv" \
  "$NEW_MASK_PREFIX" --map "$RUN/map_synopril/17_33Mb/chr1A_33Mb.map"
/data/home/tusr1/miniconda3/envs/popstruct/bin/java -Xmx8g -jar \
  /data/home/tusr1/miniconda3/envs/popstruct/share/beagle-5.4_22Jul22.46e-0/beagle.jar \
  "gt=$NEW_MASK_PREFIX.masked.vcf.gz" "map=$RUN/map_synopril/17_33Mb/chr1A_33Mb.map" \
  "out=$NEW_BEAGLE_PREFIX" gp=true seed=20261219 nthreads=4
python -B /data/home/tusr1/git/script/scripts/wheat_panel/beagle_score.py \
  "$NEW_MASK_PREFIX" "$NEW_BEAGLE_PREFIX.vcf.gz" "$RUN/compare_17_33/panel.tsv" \
  "$RUN/panel/inventory_v2/inventory.tsv" "$RUN/panel/cp_train32/chr1A.smiss" \
  "$NEW_SCORE_TSV"
```

Repeat with B and D source paths, keeping each map matched to its chromosome.
The actual logs, masks, truth, phased GT output and scores reside in
`$RUN/panel/beagle_mask_v2/`. Beagle defaults were used except for the explicit
options above. The earlier `beagle_mask_v1/` is superseded and retained.

For the regional pilot, `regional_prepare.py` takes, in order, the 10k VCF,
matched map, `panel.tsv`, `inventory.tsv` and a fresh output prefix. Its
phase/ID/donor/recombination files are the inputs to `fs cp -j -f`, using
the same fixed `-n 100 -M 0.01 -s 0` settings as above. `regional_fit.py`
reads the three complete CP matrices and manifests from a fresh output
directory. Actual files and per-recipient attrition are in
`$RUN/panel/regional_lr_v1/`; the additional held-out validation and matched
CsRe Beagle diagnostic are described above.

For the additional cohort, `regional_freeze.py RUN NEW_DIR` writes the
preselection reference hashes and ordered markers; `regional_select_new.py
RUN NEW_DIR` verifies those hashes and selects samples. Extract each
`chr1{A,B,D}.snplist` and `new_holdout.keep` from the corresponding v4 PLINK2
file with `--export vcf bgz`, then run `regional_new_prepare.py RUN NEW_DIR SG`.
Run `fs cp -j -f NEW_DIR/chr1SG_new.donors -g NEW_DIR/chr1SG_new.phase -t
NEW_DIR/chr1SG_new.ids -r RUN/panel/regional_lr_v1/chr1SG.rec -n 100 -M 0.01
-s 0 -o NEW_DIR/chr1SG_new_cp` with four OpenMP threads for each SG. Finally,
`regional_new_fit.py RUN NEW_DIR` and `regional_report.py NEW_DIR` create
predictions and descriptive baseline summaries. Use fresh outputs throughout.
Actual inputs, PLINK logs, CP logs and results are in `regional_lr_v2/`.

The CsRe Beagle comparison reruns the exact masked VCFs and Beagle command
above with `map=RUN/official_sources/csre_qc/chr1SG_17_33.map` and a fresh
output prefix, then runs the same `beagle_score.py` against the unchanged
mask truth. Actual logs and outputs are in `csre_compare_v1/`.
