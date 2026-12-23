"""Write a compact index of completed primary gene association families."""

from pathlib import Path

import pandas as pd


def write_gene_report(summary_path, top_path, status_path, plots_info_path, output_path, plot_root):
    summary = pd.read_csv(summary_path, sep='\t')
    top = pd.read_csv(top_path, sep='\t')
    status = pd.read_csv(status_path, sep='\t')
    plots = pd.read_csv(plots_info_path, sep='\t')
    if len(summary) != 168 or summary.duplicated(['trait', 'mask', 'method']).any():
        raise ValueError('Incomplete pooled family summary')
    if len(plots) != 84 or plots.duplicated(['trait', 'mask', 'method']).any():
        raise ValueError('Incomplete plot index')
    if set(summary['trait']) != set(plots['trait']) or len(summary['trait'].unique()) != 21:
        raise ValueError('Trait inventory mismatch')
    if not {'status', 'N'}.issubset(status.columns):
        raise ValueError('Missing status counts')
    output = Path(output_path)
    if output.exists():
        raise FileExistsError(output)
    lines = [
        '# v1_1_exon WAP gene association results', '',
        f"Primary results pool the A, B and D subgenomes. The analyses use 21 v2 WAP quantitative accession means, with {summary['n_samples_min'].min():,}–{summary['n_samples_max'].max():,} samples per successful test. Each trait and mask uses the same samples and variants for burden and SKAT. Burden uses mean-imputed minor-allele counts. SKAT uses the same genotypes and beta(1,25) weights. The zero-imputation burden is a sensitivity analysis.", '',
        'The pLoF mask uses pipeline-predicted high-confidence loss-of-function variants, including a terminal truncation heuristic. These predictions are not experimental validation. The protein-altering mask uses those variants plus the defined missense and protein-altering classes. Both require a WAP minor allele frequency strictly between 0 and 1%. The protein-altering mask also requires WGS-core minor allele frequency below 1%. Thresholds use integer allele counts. WAP-monomorphic sites are excluded.', '',
        'Allele frequencies use the full mapped WAP and WGS-core panels, respectively: 2,006 and 4,425 samples for A and B, and 1,998 and 3,991 for D. These differ from the 1,993 common genotype IDs used for association and the trait-specific complete-case counts. Some source IDs lacked group labels. Five ambiguous merged phenotype IDs were excluded. The variant exclusion list contains 39 N-codon IDs, with eligible removals varying by panel and mask.', '',
        f"The following counts use a separate Bonferroni family for each trait, mask and method. SKAT with fallback includes {int(status.loc[status['status'] == 'skat_liu_fallback', 'N'].sum()):,} flagged modified-Liu approximations. Strict SKAT excludes those fallbacks but includes accepted single-variant Liu results.", '',
        '| Method | Finite tests across families | Nominal p < 0.05 | Family Bonferroni hits |',
        '|---|---:|---:|---:|',
    ]
    for method, group in summary.groupby('method', sort=True):
        lines.append(f"| {method} | {group['finite_tests'].sum():,} | {group['nominal'].sum():,} | {group['bonferroni'].sum():,} |")
    lines += ['', f"Counts combine overlapping families and do not represent independent discoveries. The largest descriptive lambda across these families is {summary['lambda'].max():.2f}. Values above 1 can indicate p-value inflation. Lambda is a p-to-chi-square transformation, not a SKAT calibration test. Association signals require follow-up. Covariates include ten WAP PCs and no kinship term.", '',
              '## Strongest associations', '', 'Rows are ranked by raw p-value across families and are not a study-wide significance ranking. Burden effects are per summed WAP minor allele. That allele can differ from the annotated functional allele.', '', '| Method | Trait | Mask | Gene | SKAT calculation | p | Family threshold |', '|---|---|---|---|---|---:|---:|']
    for method in ('burden', 'skat_with_fallback'):
        rows = top.loc[top['method'] == method].sort_values('p').head(5)
        for row in rows.itertuples(index=False):
            family = summary.loc[(summary['trait'] == row.trait) & (summary['mask'] == row.mask) & (summary['method'] == method)]
            if len(family) != 1:
                raise ValueError('Missing family threshold')
            threshold = family.iloc[0]['bonferroni_threshold']
            calculation = row.skat_method if method == 'skat_with_fallback' else '—'
            lines.append(f'| {method} | {row.trait} | {row.mask} | {row.gene} | {calculation} | {row.p:.3g} | {threshold:.3g} |')
    lines += ['', '## Files and plots', '',
              f'- [Full trait and mask summary]({Path(summary_path).resolve()})',
              f'- [Top ten per family]({Path(top_path).resolve()})',
              f'- [Status counts]({Path(status_path).resolve()})',
              f'- [Plot index]({Path(plots_info_path).resolve()})',
              f'- [QQ and Manhattan plot directory]({Path(plot_root).resolve()})', '',
              'Plot filenames identify the trait, mask, method and plot type. Coordinates mark the first selected variant in each gene/mask. chrUn results are supplemental and excluded from these pooled families.',
              '', f"Gene/mask/trait test records: {int(status['N'].sum()):,}.", '']
    output.write_text('\n'.join(lines), encoding='utf-8')
