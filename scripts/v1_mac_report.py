"""Write a research-facing report and tentative decision configuration."""

import argparse
import csv
import json
from pathlib import Path


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def pct(n, d):
    return f'{100 * n / d:.3f}%'


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--run', type=Path, required=True)
    args = parser.parse_args()
    run = args.run
    groups = {r['subgenome']: r for r in read(run / 'summary/subgenome.tsv')}
    ties = {r['subgenome']: r for r in read(run / 'summary/tie_by_subgenome.tsv')}
    mac4 = {r['subgenome']: r for r in read(run / 'summary/mac4_by_subgenome.tsv')}
    windows = {r['subgenome']: r for r in read(run / 'summary/carrier_vs_mac_10mb.tsv')}
    low = read(run / 'format_sample/summary_v2.tsv')
    high = read(run / 'format_higher_mac/summary_v2.tsv')
    drop = {r['metric']: r for r in read(run / 'chr036_drop_abd0305/comparison.tsv')}
    sensitivity = {r['stratum']: r for r in read(run / 'format_sample/ABD_0305_site_sensitivity.tsv')}
    counts = groups['all']
    total = int(counts['sites'])
    c1 = int(counts['c1_het']) + int(counts['c1_hom'])
    tie14 = sum(int(ties['all'][f'tie_mac{k}']) for k in range(1, 5))
    removed_poly = sum(int(counts[f'mac_{k}']) for k in range(1, 5))
    removed_c2 = removed_poly - c1 - tie14
    if removed_c2 < 0:
        raise ValueError('Invalid strict carrier difference')
    config = {
        'status': 'candidates_only_not_validated',
        'input': 'v1_check_mac corrected panel, native ACGT biallelic SNPs within PopDep keep80',
        'technical_validation_rate': None,
        'rules': [
            {'use': 'technical_master', 'retain': 'no frequency filter', 'interpretation': 'retain genotype evidence including monomorphic sites'},
            {'use': 'frequency_spectrum', 'retain': 'MAC >= 1', 'interpretation': 'recount within fixed cohort; preserve singleton evidence'},
            {'use': 'exclude_single_material', 'retain': 'C >= 2 and minor allele is not tied', 'interpretation': 'carrier rule; not equivalent to MAC >= 2'},
            {'use': 'marker_candidate', 'retain': 'MAC >= 5', 'interpretation': 'candidate only; validate against the intended downstream task'},
            {'use': 'marker_candidate_sensitivity', 'retain': 'MAC >= 5 OR (MAC = 4 AND H = 0 AND R = 2 AND call_rate >= 0.80 AND minor allele is not tied)',
             'interpretation': 'exploratory sensitivity; retained MAC >= 5 sites have no additional call-rate gate'},
        ],
        'not_established': ['independent precision or recall', 'per-sample callable Mb',
                            'a universally optimal threshold', 'causal explanation of low read support'],
    }
    with (run / 'decision_candidates.json').open('x') as f:
        json.dump(config, f, indent=2)
        f.write('\n')
    lines = [
        '# Singleton and MAC analysis: v1_check_mac', '',
        '## Scope and evidence', '',
        f'The denominator is {total:,} biallelic ACGT SNP records in the corrected native panels after the frozen PopDep keep80 interval gate and before a MAC filter. This is not all main_v1 records, all callable sites, or a common ordinary-wheat sample set. A/B/D/Others panels contain 5,470/5,470/5,270/5,704 samples. chr044 has zero retained SNPs.', '',
        'MAC, minor-allele carriers C, heterozygotes H and minor homozygotes R were recounted from final hardcall genotypes, not inherited INFO. All-missing sites and minor-allele ties are recorded separately. No independent technical confirmation rate or recall estimate is available (NA).', '',
        '## Thresholds and singleton counts', '',
        '| Subgenome | Input SNPs | MAC 0 | MAC 1 | MAC 2 | MAC 3 | MAC 4 | MAC ≥5 | MAC ≥5 / input |',
        '|---|---:|---:|---:|---:|---:|---:|---:|---:|',
    ]
    for sg in ('A', 'B', 'D', 'Others', 'all'):
        r = groups[sg]
        values = [int(r[k]) for k in ('sites', 'mac_0', 'mac_1', 'mac_2', 'mac_3', 'mac_4', 'mac_ge_5')]
        lines.append('| ' + sg + ' | ' + ' | '.join(f'{v:,}' for v in values) + f' | {pct(values[-1], values[0])} |')
    lines += ['', f"All-missing: {int(counts['all_missing']):,}; MAC1: {int(counts['mac_1']):,}; MAC2 includes {int(counts['mac2_one_hom']):,} one-homozygote and {int(counts['mac2_two_het']):,} two-heterozygote sites (including unorientable ties). Direction-resolved C=1 comprises {int(counts['c1_het']):,} single-heterozygote and {int(counts['c1_hom']):,} single-homozygote sites.", '',
              f"C≥2 retains {int(counts['carriers_ge_2']):,} sites; MAC≥2 retains {int(counts['mac_ge_2']):,}. C≥2 but MAC<2 has 0 sites. MAC≥2 outside C≥2 comprises {int(counts['c1_hom']):,} orientable single-homozygote sites plus {int(counts['mac_ge_2']) - int(counts['carriers_ge_2']) - int(counts['c1_hom']):,} unorientable ties. C comparisons exclude ties.", '',
              f'MAC≥5 removes {removed_poly:,} MAC1–4 sites. Of these, {c1:,} are orientable C=1, {tie14:,} are ties, and {removed_c2:,} are orientable C≥2. These categories partition the MAC1–4 removal.', '',
              '## MAC4 rescue sensitivity', '',
              'The candidate keeps MAC≥5 without an added call-rate gate, plus orientable MAC4 sites with H=0, R=2 and call rate ≥80%. This is a sensitivity branch, not a validated optimum.', '',
              '| Subgenome | Input SNPs | Added H0/R2 call ≥80% | Added / input | Candidate retained | Candidate / input | MAC≥5 and call ≥80% | Candidate and call ≥80% | Input with call ≥80% | Candidate / call ≥80% input |',
              '|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    for sg in ('A', 'B', 'D', 'Others', 'all'):
        r = mac4[sg]
        n, add = int(r['sites']), int(r['oriented_h0r2_call80'])
        keep, call_base = int(r['candidate_retained']), int(r['input_call80'])
        call_keep, call_mac5 = int(r['candidate_call80_retained']), int(r['baseline_mac5_call80'])
        lines.append(f"| {sg} | {n:,} | {add:,} | {pct(add, n)} | {keep:,} | {pct(keep, n)} | {call_mac5:,} | {call_keep:,} | {call_base:,} | {pct(call_keep, call_base)} |")
    lines += ['', '## Call rate and windows', '',
              '| Final GT call-rate floor | Input SNPs passing call floor | Of those, MAC ≥1 | Of those, MAC ≥5 |',
              '|---|---:|---:|---:|']
    for rate in (80, 90, 95, 98):
        lines.append(f"| ≥{rate}% | {int(counts[f'call_ge_{rate}_sites']):,} | {int(counts[f'call_ge_{rate}_mac_ge_1']):,} | {int(counts[f'call_ge_{rate}_mac_ge_5']):,} |")
    lines += ['', 'Each 10 Mb window uses the original chrNNN arm coordinates. Empty MAC≥1 windows were excluded. Counts are not callable-base densities, π, FST, or Tajima’s D. Top 1% uses ceil(1% × eligible windows), deterministic chromosome/start tie-breaking.', '',
              '| Subgenome | Eligible 10 Mb windows | C≥2 vs MAC≥3 count Spearman | Top 1% overlap |',
              '|---|---:|---:|---:|']
    for sg in ('A', 'B', 'D', 'Others', 'all'):
        r = windows[sg]
        lines.append(f"| {sg} | {r['windows']} | {float(r['spearman_counts']):.3f} | {r['top_overlap_n']}/{r['top_1pct_n']} |")
    lines += ['', 'The C rule uses orientable polymorphic sites as its baseline; MAC uses all polymorphic sites, including ties. The tables retain both denominators.', '',
              '## Same-source read-support audit', '',
              'The source is the user-designated read-only `04runScreens/final/VCF/chr036.vcf.gz` and its existing index. The scan3 path resolves to the same VCF and index inodes. The recorded inode, size, mtime and ctime baseline was taken after the first source queries and matched after a later query; it is not a historical byte hash or an access-time claim. The exact staged conversion link was unavailable for hashing. These GT/AD/GL values come from the same calling source, not independent confirmation.', '',
              'Each stratum contains 100 sampled chr036 sites. All carriers at each sampled site were examined. “All ≤1” and “any ≥2” refer to minor-allele AD support per carrier, not validated true/false calls.', '',
              '| Stratum | Sites | Carrier observations | GT agrees / AD valid | Sites all carriers ≤1 | Sites any carrier ≥2 |',
              '|---|---:|---:|---:|---:|---:|']
    for r in low + high:
        lines.append(f"| {r['group']} | {r['sites']} | {r['carrier_observations']} | {r['gt_agree']} / {r['valid_nonzero_ad']} | {r['sites_all_minor_le1']} | {r['sites_any_minor_ge2']} |")
    lines += ['', 'The 800 sites are stratified samples from one arm, with per-stratum sampling probabilities in the evidence files. Carrier observations within a site are not independent site samples. Low AD is a technical warning signal, not an error rate.', '',
              '## Cohort and limitations', '',
              'The chr036 D panel contains 5,036 classified AABBDD and 234 DD samples. For the 1A/1B/1D first-1 Mb convenience pilot, 4,967 samples shared across arms were both AABBDD and annotated Triticum aestivum. Recounting this cohort changed singleton counts. Canonical-name-cluster compression and one equal-size landrace/improved draw are descriptive sensitivity checks, not verified relatedness removal or depth/batch matched comparisons.', '',
              'The largest D-panel orientable one-homozygote burden was ABD_0305 (Redna, MY011553), classified AABBDD and T. aestivum with one BAM. Its D burden was 1,865,600 sites, while its A/B burdens were 59/121; the D signal spans multiple arms. Its existing unfiltered genome mean depth was 10.84× and MAPQ30 mean was 6.84×. These observations identify a priority for independent review, not a proven error or biological mechanism. Cohort contributions and per-arm values are linked below.', '',
              f"A real chr036 recount after excluding ABD_0305 changed MAC1 from {int(drop['mac_1']['before']):,} to {int(drop['mac_1']['after_real_recount']):,}, and orientable one-homozygote C1 from {int(drop['c1_hom']['before']):,} to {int(drop['c1_hom']['after_real_recount']):,}; 2,136,732 ordered site keys matched. Simply subtracting that sample's original allocations would instead give {int(drop['mac_1']['fixed_original_minus_sample']):,} and {int(drop['c1_hom']['fixed_original_minus_sample']):,}. Such subtraction is not a post-exclusion recount.", '',
              f"In the fixed original FORMAT sample, {sensitivity['mac2_one_hom']['sites_with_sample']} of 100 one-homozygote sites involved ABD_0305, consistent with its 3,761/17,157 share of that chr036 sampling frame. After removing sites involving it, the all-carriers-minor-AD≤1 count changes from {sensitivity['mac2_one_hom']['all_minor_le1_sites']}/100 to {sensitivity['mac2_one_hom']['without_sample_all_minor_le1_sites']}/{sensitivity['mac2_one_hom']['without_sample_sites']}. This is a fixed-sample evidence sensitivity, not reclassification after sample removal.", '',
              'No independent replicate validation, known-positive recall, callable-base masks, complete read-level quality recalibration, or downstream π/FST/Tajima’s D analyses are available here. Sample burdens are uncorrected for callable sequence and must not be interpreted as per-Mb mutation rates. Do not select an optimum without independent validation and application-specific performance.', '',
              '## Files and reproducibility', '',
              '- [Thresholds and call-rate intersections](summary/thresholds.tsv), [retention plot](summary/mac_retention.png), [subgenome counts](summary/subgenome.tsv), [1 Mb windows](summary/windows_1mb.tsv), [10 Mb windows](summary/windows_10mb.tsv), [1 Mb rank sensitivity](summary/window_comparison_1mb.tsv), [1 Mb carrier comparison](summary/carrier_vs_mac_1mb.tsv), and [10 Mb carrier comparison](summary/carrier_vs_mac_10mb.tsv).',
              '- [MAC4 composition and candidate union](summary/mac4_by_subgenome.tsv), [tie audit](summary/tie_audit.tsv), [sample burdens](summary/sample_burdens.tsv), and [burden distributions](summary/burden_summary.tsv).',
              '- [Burden by annotated cohort](summary/burden_by_cohort.tsv), [top sample annotations](summary/burden_top_samples.tsv), and [ABD_0305 by arm](summary/ABD_0305_by_arm.tsv).',
              '- [Same-source low-MAC evidence](format_sample/sampled_format.tsv), [low-MAC summary](format_sample/summary_v2.tsv), [higher-MAC evidence](format_higher_mac/higher_format.tsv), and [higher-MAC summary](format_higher_mac/summary_v2.tsv).',
              '- [Candidate configuration](decision_candidates.json), [shard manifest](summary/manifest.tsv), [VCF identity](format_sample/vcf_identity_before.json), [45-VCF metadata baseline](format_sample/vcf_inventory_v2.json), [45-VCF metadata recheck](format_sample/vcf_inventory_final.json), and [per-sample pilot parity](sample_corrected_validation/parity_report.json).',
              '- [True chr036 sample-removal recount](chr036_drop_abd0305/comparison.tsv) and [fixed 800-site exclusion sensitivity](format_sample/ABD_0305_site_sensitivity.tsv).',
              '- [Methods and replay guide](METHODS_v5.md). Both full-site and sample-burden mergers are bound to this run’s recorded batch layout; a fresh single-batch repeat needs an explicit new source mapping. Source scripts are `scripts/v1_mac_*.py` in the script repository. Launch parameters and failed attempts are recorded in `doc/progress/2026-12-19.md`; run-local snapshots and status files record the executed revisions.', '']
    with (run / 'REPORT.md').open('x') as f:
        f.write('\n'.join(lines))


if __name__ == '__main__':
    main()
