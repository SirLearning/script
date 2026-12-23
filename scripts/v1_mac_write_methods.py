"""Write the methods and replay index for the v1 MAC run."""

import argparse
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    text = r'''# Methods, provenance, and replay

All outputs in this study belong under a new, empty run directory. Treat the input PGENs, sample lists, and final VCF directory as read-only. The paths below refer to the observed environment; PLINK was v2.0.0-a.7.13 (15 Oct 2026), and Python was the `stats` environment. Full data files are not duplicated here.

## Input and count definitions

Input: `/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_check_mac`. Its per-arm PGEN contains the corrected keep samples and native biallelic ACGT SNPs in frozen PopDep keep80 intervals, before MAC filtering. `keep80` is a PopDep interval criterion, not a GT call-rate threshold. Count final hardcalls: AN = 2 × called diploid genotypes, MAC = min(REF copies, ALT copies), H = heterozygous individuals, R = minor-allele homozygous individuals, and C = H + R. Missing calls do not count as reference; all-missing and exact allele ties are separate. A/B/D/Others keep lists and each PSAM were compared for ID set equality and uniqueness.

## Full-site recount

The first 2 GiB PLINK workspace attempt failed on several large chromosomes; its `full/status.tsv` and logs are retained. `chr000` and `chr002` completed successfully. The largest `chr013` completed in `large_pilot` with 16 GiB. The other 41 were completed in `full_retry`, using the snapshot and `--exclude chr000 --exclude chr002 --exclude chr013`. The exact first and retry command lines are in the daily progress replay. All counting is through FIFO; full per-site gcount output is not persisted. `summary/manifest.tsv` records the selected successful source for each arm and the empty chr044.

To reproduce in a new empty directory, run the `full_retry/v1_mac_launch.py` snapshot with `--jobs 4 --memory-mb 16384`, `--summarizer` pointing to its `v1_mac_recount_fast.py` snapshot, and a new `--status` path. Run without `--exclude` to recount all nonempty arms. Set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`. Each PLINK process uses two threads. The reducer verifies record count and genotype totals. `scripts/v1_mac_merge.py` verifies success, MAC partitions and per-window sums, but its source mapping is fixed to this run's `full`/`large_pilot`/`full_retry` layout; a fresh single-batch run requires a new merger or explicit source mapping. `v1_mac_export_1mb.py`, `v1_mac_threshold_table.py`, `v1_mac_window_compare.py`, and `v1_mac_carrier_window_compare.py` create the tables. Their required command-line paths are available through `--help`.

## Per-sample burdens and tie audit

The initial `sample_counts_batch1` is invalid and retained solely as failure evidence: PLINK DIPSINGLE missed minor-REF singletons and oriented some ties. The corrected snapshots in `sample_corrected_validation` and `sample_corrected_full` combine MAC1 heterozygote counts, MAC2 DIPSINGLE, independently selected strict minor-REF homozygotes, and separate MAC1/MAC2 ties. Each sample vector is reconciled to genotype counts. chr000 was checked against independent BED decoding of 2,574 selected sites, and chr036 sample vectors were checked against the low-MAC BED. `sample_corrected_validation/parity_report.json` records this validation.

For a fresh repeat use only the stdin-based `sample_corrected_chr043_retry/v1_mac_sample_corrected.py` and its companion `v1_mac_minor_ref.py`, placed together in a new empty directory. Set `--input` to the PGEN input, `--run` to the original completed full-site run, `--output` to the new directory and `--jobs 4`. A fresh complete scan needs no `--exclude`. The observed run used the earlier snapshot for validated chr000 and chr036 and excluded them from the 42-arm batch; its first chr043 attempt timed out because the selector reopened a FIFO after the tiny writer had already exited, so chr043 was rerun using the stdin snapshots. The selector streams a second full GT count, records MAC1–4 tie counts, independently checks call ≥98%, and never writes full gcount. The current `v1_mac_sample_merge.py` explicitly supports the observed 41+2+chr043-retry layout; a fresh one-batch run requires an appropriate new merger or input mapping and cannot be passed to it unchanged. It checks all PSAM/keep identities, sample and chromosome coverage, ties, and class sums. `v1_mac_burden_summary.py` computes quantiles and the highest ceil(1%) sample share, without callable-base adjustment.

## MAC4 genotype composition

The full `mac4_full` scan uses the `v1_mac_launch.py` and `v1_mac4_recount.py` snapshots, `--jobs 4 --memory-mb 16384`, and the corresponding summarizer path. It separates oriented and tied H0/R2, H2/R1, H4/R0 and call-rate intersections at ≥80/90/95/98%. `v1_mac4_merge.py` checks each arm against first-pass totals, independent tie counts and every 1 Mb window metric. The candidate union is MAC≥5 OR (oriented MAC4, H=0, R=2, call≥80%); the call gate is not applied to MAC≥5. The separate uniform-call comparison applies call≥80% to both branches.

## Sample and region pilots

`v1_mac_sample_audit.py` joins chr036 PSAM IDs to `/data/home/tusr1/01projects/vmap4/00data/07germplasm/anno_merged_layer2_germplasm.json`. `v1_mac_cohort_lists.py` derives the intersection of chr001/003/005 PSAMs restricted to `ploidy_classified=AABBDD` and `species=aestivum`. It sorts IDs and keeps the first ID per canonical group for the separate compression sensitivity. For equal-size landrace/improved sampling, it uses the full 4,967-sample common cohort without prior canonical-group compression and Python random seed 20261219. Regeneration was byte-identical for all four lists. `v1_mac_cohort_pilot.py` recounts each group at positions 1–1,000,000 on chr001/003/005; `v1_mac_pilot_audit.py` compares all ordered CHROM/POS/ID/REF/ALT keys with source PVAR. These are convenience intervals, not random genomic samples, and the landrace/improved draw is not matched for depth, geography or batch.

`v1_mac_carriers.py` decodes a PLINK variant-major low-MAC BED using both allele directions and reports per-sample and per-carrier records. It validates MAC1/2 composition. `v1_mac_carrier_regions.py` applies this to the three native-panel first-1 Mb regions; chr036 was decoded in full. The dotted-prefix regression and minor-REF/tie BED cases are tested. No callable-base normalization is available.

`v1_mac_sample_profile.py` reports ABD_0305 by arm. A separate chr036 recount removed that ID from the D keep list (5,270 to 5,269 samples), preserved 2,136,732 ordered site keys, and reran PLINK genotype counts. `v1_mac_drop_compare.py` records the real recount and fixed-original-allocation subtraction side by side. The latter is not a post-exclusion recount. `v1_mac_format_sensitivity.py` separately removes sampled sites involving that sample from the fixed 800-site evidence; it does not recalculate site MAC or C.

## FORMAT evidence

Only `/data/home/tusr1/01projects/vmap4/04runScreens/final/VCF/chr036.vcf.gz` was used for reported FORMAT evidence, through its existing `.tbi`. The 34run scan3 path resolves to that same VCF and index. The observed operations opened these files for reading only; metadata inventories under `format_sample` were first recorded after the initial queries. A later recheck matched that baseline. There is no historical byte hash or claim about access-time metadata.

`v1_mac_format_sample.py` uses seed 20261219 and uniform reservoir sampling of 100 sites in each chr036 class MAC1 single-het, MAC2 one-hom and MAC2 two-het; both carriers of a two-het site are queried. `v1_mac_higher_frame.py` uses the same seed on the full chr036 gcount frame to sample 100 sites each from MAC3, MAC4 H0/R2, H2/R1, H4/R0 and MAC5–9. The selected IDs were extracted with PLINK, decoded and checked against allele keys and genotype composition by `v1_mac_higher_evidence.py`. Per-stratum frame sizes and probabilities are preserved. `v1_mac_format_summary.py` produces site- and carrier-level summaries. Same-source GT/AD/GL support is not independent technical validation, and neither genotype agreement nor low AD defines a false-positive rate.

## Testing and known gaps

Focused tests cover minor REF/ALT, missing/padding, MAC2 classes, ties through MAC4, malformed rows, duplicate selected IDs, count truncation, dotted prefixes, and 80/90% inclusive boundaries. Chromosome 36 fast and reference reducers matched exactly on summary and 1 Mb windows; full chromosome 000 correction vectors matched independent BED decoding. PLINK 2 GiB and uncorrected DIPSINGLE attempts failed and were not accepted. Technical validation rate and independent recall remain NA. Whole-genome callable masks, matched independent replicates, and π/FST/Tajima’s D sensitivity were not produced.
'''
    with args.output.open('x') as f:
        f.write(text)


if __name__ == '__main__':
    main()
