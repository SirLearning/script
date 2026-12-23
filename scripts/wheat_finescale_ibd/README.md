# Fine-scale and IBD engineering smoke

This is a bounded method-development pilot, including 32-line ChromoPainter
and fineSTRUCTURE runs; it is not a validated IBD, ancestry or biological
result. The working run is
`/data/home/tusr1/01projects/vmap4/22popstruct.genome/44run_finescale_ibd_pilot`.
Inputs are `../39run_global_history/samples.tsv` and the chromosome PGEN sets
under `/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v4_filtered`.
The reference registry identifies IWGSC Chinese Spring RefSeq v1.0 coordinates.

## Current release and limitations

The main comparison is under `compare_17_33/`. `panel.tsv` records 128
distinct component representatives selected from the 5% candidate-relationship
split at seed 20261219: 32 LR + 32 CL training and 16 LR + 16 CL in each of
tuning and holdout. Every selected sample has unassessed relationships, so
component separation is not proof of unrelatedness. A subsequent panel-v3
audit found no eligible representative across-split pairs below the joint-call
floor, but this does not resolve unassessed pairs. The `chr1{A,B,D}_filtered`
PGENs retain 150,395 / 94,532 / 88,822 SNPs after the specified cohort-level
missingness and MAF filters. `chr1{A,B,D}_10k.vcf.gz` are deterministic
10,000-site, unphased subsets of those filtered files. Cohort-wide site
ascertainment included holdouts. This is one 16 Mb interval per subgenome,
not a genome-wide analysis.

Original UW IBDseq r1206 is in `official_sources/ibdseq.r1206.jar`: published
Bioconda MD5 `3963b1c810b2fe71082b0a1d44805cd9` matched, and SHA-256 is
`6b750f46f5557e8c5e2f612449d34510c14392d427632ee850de5e96e5d0c2e1`.
`ibdseq_mod_33cd504/` contains a separately identified modified fork at commit
`33cd504990ec499b9636932a3852b3f3300b1696`, with Apache and embedded MIT
notices. `upstream_hashes.tsv` and `upstream_eol.tsv` allow reconstruction and
verification of original Git blob identities despite newline normalization.
For 12 identical inputs (three chromosomes, untouched, short/long controls and
32-line panel), the two callers' IBD, HBD and LD-filtered multisets matched.
That is a bounded check, not proof of general equivalence.

The 128-line untouched candidate outputs are `chr1{A,B,D}_official_baseline.*`
and `chr1{A,B,D}_ibdseq_baseline.*`; `official_fork_comparison.json` records
the matched-input checks. The fork's internal LD filter retained A/B/D
450/529/616 of 10,000 markers, and reported 356/203/363 candidate segment rows
respectively. The `chr1{A,B,D}_plant_{short,long}*` files copy only jointly
called holdout GTs, retain missing calls and have independently verified
truth records. `ibdseq_control_summary.json` compares them with untouched
matched pairs. Sixteen heldout pairs per chromosome are engineered positives,
not pedigree validation or biological IBD truth. At the longer synthetic
intervals, pairs with any overlapping candidate rose from 2/1/1 to 16/12/13
(A/B/D); baseline overlap, altered-marker counts and internal filtering changes
are retained in that file. The shorter 24–25 Mb interval is only
0.258/0/0.825 cM on SynOpRIL A/B/D; long intervals are 3.991/2.307/3.961 cM.
These results cannot establish a false-positive rate or an unbiased recall.

Official hap-IBD 1.0 `15Jun23.92f` was built from pinned upstream commit
`a3fdd2d6294903387ee29d2f67ce6260593b681f` in `hap_ibd_official_a3fdd2d/`.
Its 76 Git blob identities were verified; six source files gained only a
terminal LF, accounted for in `upstream_hashes.tsv`. A generated 4-sample,
201-marker test returned only the two expected matched individual pairs; it
is not the unavailable upstream compressed fixture. The 32-line comparison
uses `panel/cp_train32/` complete homozygous, polymorphic sites only. GT
separators were changed from `/` to `|` solely for `0/0` and `1/1`, never for
heterozygotes; all three outputs were checked field by field against input.
They have A/B/D 34,143/15,165/27,502 SNPs. This restrictive panel is not
representative of the full cohort. Original PGEN headers report no explicitly
phased hardcalls; statistical phasing and imputation are not accepted for
production. The `panel/beagle_mask_v2/chr1{A,B,D}.scores.tsv` files report a
demonstrative 2%-masked-call test on all 128 jointly inferred samples. Heldout
recovery was A 5,580/5,804 (96.14%), B 4,394/5,237 (83.90%), D 5,824/5,967
(97.60%), versus training-majority baselines of 82.05%, 90.11% and 81.45%.
Heldout heterozygote recovery was 32/74, 40/76 and 47/86. Sites were
ascertained using all samples, and there was no phase-switch or natural-
missingness validation. These scores do not establish reliable phase.

`compare_17_33/train32_results_v2/` contains raw candidate segments,
individual-pair interval unions, complete-marker denominators and matrices.
Hap-IBD homolog rows were unioned by individual pair; HBD was not used. Matrix
diagonals are null and off-diagonal zero means no candidate on this fully
called marker panel. `method_comparison.json` compares caller pair sets with
symmetrized ChromoPainter chunk counts and both fineSTRUCTURE coassignment
chains, by chromosome and LR/LR, LR/CL, CL/CL group. Pair-call Jaccard across
all 496 pairs is A 0.126, B 0.151, D 0.103; these are method diagnostics, not
accuracy. `leiden_summary.tsv` and `leiden_membership.tsv` describe 72 graphs
at union-bp thresholds >0 and >=1 Mb, resolutions 0.5/1/2 and seeds 4101/4102.
Pairs touching a >2 cM map step are removed completely; isolates are reported
as NA membership. This is not an ancestry network. fineSTRUCTURE chains are
short and use unestimated `c=1`; ChromoPainter linked runs use an explicit
1e-15 M/bp floor and can be affected by coarse map jumps. See
`scripts/wheat_panel/README.md` for their source, commands and detailed limits.

SynOpRIL source map is `map_synopril/MareyMap_Triticum_aestivum_GutierrezGonzalez2019.txt`
at Git blob `ffee3a799cb4fa071f2afc30075d2d9afe02c228`; the 17–33 Mb
bracketed slices and resolution report are under `map_synopril/17_33Mb_resolution/`.
Large >2 cM jumps and long plateaus affect all three intervals. Pairwise
results flag these jumps and also report post-call clipping; clipping is not a
re-call. The checksum-verified CsRe S3 rates and RIL genotypes are in
`official_sources/`, and `official_sources/csre_qc/` contains 21 block-aware
relative-coordinate anchor tables and pilot map slices. S3 and RIL endpoint
names/positions matched exactly. The author scripts at commit
`0dc9751f3a54255f08b45328454a9512e41d503f` define CsRe `cbay` as a meiotic
rate in cM/Mb; the map integrates that rate across each contiguous interval,
resets at gaps and never uses historical LD rates. For 17–33 Mb, A passed the
2 Mb/2 cM resolution gates; B has two >2 cM steps and D has a 2.974 Mb gap
and 4.962 cM step. On the same 32-line 1A panel, CsRe versus SynOpRIL gave
155 versus 232 hap-IBD candidate pairs, 100 shared (Jaccard 0.348). Explicitly
ungated CsRe sensitivities gave B 193 versus 122, 51 shared (Jaccard 0.193),
and D 18 versus 224, 15 shared (Jaccard 0.066). Their resolution failures
remain and these runs do not qualify either map for inference. Further heldout/pedigree controls,
validated phase and map sensitivity are required before biological inference.

All 5,470 A/B and 5,270 D samples match metadata. The three-way intersection
has 5,036 IDs. The `common_LR_CL.keep` list contains the intersection's 1,964
LR and 1,576 CL IDs, all classified AABBDD. No inherited `keep` flag was used.
It was generated from the three PSAM IID columns and metadata `sample`/`type`
columns; sample ID uniqueness and intersection must be rechecked when rebuilding.
True family/kinship independence is unknown. The 5 Mb interval was chosen for
an engineering pilot, not as a representative genomic sample.

For 1A, 1B and 1D at 20,000,000–25,000,000 bp, PLINK 2 filtered the matched
samples at `--geno 0.2 --maf 0.01 --snps-only just-acgt --max-alleles 2`,
yielding 41,801, 10,772 and 33,290 markers. Missingness removed 114,410,
252,058 and 12,695 respectively. Marker filtering used all 3,540 samples,
including the eventual held-out lines; this is not a fully independent
evaluation. A separate second PLINK invocation used `--thin-count 10000 --seed
20261219` for each filtered panel. Thinning in the same PLINK invocation
occurs before missingness/MAF filtering and yielded only 353 1B markers; that
first diagnostic is retained and must not be substituted for the two-pass panel.

To reproduce into **fresh output prefixes**, with the existing keep file:

```bash
cd /data/home/tusr1/01projects/vmap4/22popstruct.genome/44run_finescale_ibd_pilot
PLINK=/data/home/tusr1/miniconda3/envs/popstruct/bin/plink2
INPUT=/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v4_filtered
for SG in A B D; do
  "$PLINK" --pfile "$INPUT/chr1${SG}.plink2" --allow-extra-chr \
    --keep common_LR_CL.keep --chr "chr1${SG}" --from-bp 20000000 --to-bp 25000000 \
    --geno 0.2 --maf 0.01 --snps-only just-acgt --max-alleles 2 \
    --threads 4 --memory 12000 --make-pgen --out "new_chr1${SG}_filtered"
  "$PLINK" --pfile "new_chr1${SG}_filtered" --allow-extra-chr --thin-count 10000 \
    --seed 20261219 --threads 1 --memory 3000 --export vcf bgz --out "new_chr1${SG}_10k"
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /data/home/tusr1/miniconda3/envs/popstruct/bin/python -B \
    /data/home/tusr1/git/script/scripts/wheat_finescale_ibd/smoke.py \
    "new_chr1${SG}_10k.vcf.gz" ../39run_global_history/samples.tsv "new_chr1${SG}_smoke.json" --markers 10000
done
```

PLINK output prefixes are not protected by the Python exclusive-create checks;
inspect each target before running. `qc_vcf.py INPUT.vcf.gz NEW_PREFIX` writes
per-sample and per-site categories, then JSON and a `.complete` marker; all
four paths must be absent and partial outputs should be retained on failure.
Run the small checks with:

```bash
python3 -B scripts/wheat_finescale_ibd/test_qc_vcf.py
/data/home/tusr1/miniconda3/envs/popstruct/bin/python -B scripts/wheat_finescale_ibd/test_smoke.py
```

The smoke uses a seeded, sorted-ID stratified draw of 64 LR and 64 CL, split
32+32 donors, 16+16 tuning, and 16+16 holdout. Missing and heterozygous calls
are masked. A two-state model uses a 500 kb physical transition scale, prior
0.98/0.02, class-specific training frequencies with pseudocount 1, and 0.99/
0.01 match/mismatch sharing emissions. The tuning set determines the 95th
percentile floor of longest called tracts among tuning pairs jointly callable
at >=50% of both the whole interval and the planted interval. The same gate
applies to holdout pairs. A fixed 1 Mb central region is
copied only at jointly called markers in held-out pairs. A separate synthetic
two-donor mosaic tests a uniform 64-donor conditional posterior. No map,
dating, pedigree truth, or proven unrelatedness is assumed. Top-1 ties resolve
to the first donor. Equal and half marker density use the same truth bounds.
Outputs include sample IDs, joint-callable counts, marker gaps, calls, overlap,
and donor top-1 denominators. Untouched-pair calls are background calls, not
an established false-positive rate.

The initial 1,000/500-marker runs in `chr1{A,B,D}_smoke.json` predate the
callability gate and are retained as preliminary diagnostics, not as results
from the current script. A post-observation 10,000/5,000-marker sensitivity
run, `chr1{A,B,D}_dense_audited.json`, used the gate and the same partitions;
each pair's eligibility numerator, denominator and exclusion reasons are recorded.
Eligible tuning/holdout pairs out of 16 each were A 11/12, B 13/10 and D
15/16 at both densities, with identical eligible pair IDs within each
chromosome. Median implanted overlap before the tuning floor was
A 998,292/996,307.5 bp, B 1,000,000/1,000,000 bp and D 978,476.5/912,169 bp;
after the floor it was A 498,874/0, B 0/0 and D 0/0. Untouched background
call counts before the floor were A 49/41, B 29/26 and D 45/38; after the
floor, A 3/2, B 1/1 and D 3/2. The tuning floors all exceeded the planted
tract length. These are model diagnostics, not detection accuracy estimates.

Median pairwise-complete adjacent-marker r² in the 64 training lines was A
0.272/0.259 (8,307/4,030 usable pairs), B 1/1 (6,155/2,882), D 1/1
(6,258/3,049). Corresponding median separations in bp were A 124/339,
B 11/28 and D 156/432. Pairs with fewer than 20 jointly homozygous calls or
zero variance were excluded. The high linkage, ascertainment and nonrandom
sample selection limit interpretation. Synthetic donor top-1 values are
conditional on training donors that generated the mosaics, not ancestry
accuracy. The initial runs were repeated byte-for-byte; the audited dense rerun
preserved scored pairs and floors. The dense sensitivity is exploratory and has
not been verified by an independent implementation.

PLINK, Beagle, Java, R igraph Leiden, official IBDseq and built official
hap-IBD and fineSTRUCTURE/ChromoPainter are available for this run. Initial
TLS failures were later resolved; the IWGSC archive endpoint still returned
HTTP 503. Run-local official and fork sources and map checks are described above.

Candidate map sources for follow-up: [Danguy des Déserts et al. (2021),
Genome Biology and Evolution](https://doi.org/10.1093/gbe/evab152),
[Zenodo 4486586 supplementary mapping data](https://doi.org/10.5281/zenodo.4486586),
[Zenodo 4486612 recombinant inbred lines](https://doi.org/10.5281/zenodo.4486612),
and [Zenodo 4518374 landraces](https://doi.org/10.5281/zenodo.4518374).
The [IWGSC RefSeq v1.0 resource README](https://urgi.versailles.inrae.fr/download/iwgsc/IWGSC_RefSeq_Annotations/v1.0/iwgsc_refseqv1.0_README.pdf)
describes a separate mapping-data resource; that IWGSC archive was not
available. The verified CsRe Zenodo archives were obtained and audited as
described above. A population LD rate is not a linkage map.

## Genome-wide sampled-input preflight

All 21 `../33run_v4_k10_diversity/chr*.random.{bed,bim,fam}` trios were
confirmed to be regular files, with source logs showing the corresponding
v4_filtered PGEN, `--thin 0.001`, and seed 20261215. Source completion and
sample/marker counts, BED SNP-major header and exact length, FID/IID order,
and sorted BIM positions were verified. This sample is of previously filtered
variant sites, not all genomic bases. Reported spans and internal marker gaps
describe sampled markers only; they do not measure genome coverage or callable
length. `genomeqc_manifest.json` is a preflight manifest, while
`genomeqc_v2_complete.json` marks the validated report set.

The `genomeqc_v2_samples_sg.tsv` file sums hardcalls and their denominators
across seven chromosomes for each native sample and subgenome.
`genomeqc_v2_chromosomes.tsv` supplies the corresponding chromosome/type
counts, missingness, heterozygosity among called genotypes, sampled marker
density over the observed span, and maximum internal gaps. Descriptive flags
are missing fraction >0.2 or heterozygosity among called >0.05; they trigger no
automatic exclusions. Among LR/CL respectively, the missingness flag counts
were A 134/1,964 and 173/1,576, B 142/1,964 and 249/1,576, D 119/1,964 and
152/1,576. No LR/CL sample exceeded the heterozygosity flag. Sampling,
sequencing quality and group composition may all contribute to these differences.

`genomeqc_duplicate_all_v2.tsv` checks all 450 independent-IID pairs sharing
a nonempty germplasm ID within the matched LR/CL set; these are candidate
replicates, not proven duplicates. For each subgenome it records joint calls,
discordance, one/both missing and the denominator. Median discordance was A
0.0121, B 0.0157 and D 0.00569. An author-run PLINK VCF export of one 1A
pair agreed with the BED decoder: 50,374 jointly called, 878 discordant, 4,581
one missing and 637 both missing. `genomeqc_verify_pair_chr1A.check.json`
records this check. It is a cross-tool check, not independent biological
validation. All 21 original PGEN header probes reported no explicitly phased
hardcalls; these flags do not establish that statistical phase is available or
accurate. No known pedigree or phenotype validation was performed.
