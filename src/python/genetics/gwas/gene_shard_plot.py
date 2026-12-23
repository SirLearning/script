"""QQ and Manhattan plots for validated quantitative gene-test shards."""

from pathlib import Path

import numpy as np
import pandas as pd

from infra.utils.graph import plot_gwas_qq, plot_manhattan
from infra.utils.io import save_df_to_tsv

TRAITS = tuple(f'{name}_mean' for name in (
    'DTA', 'DTH', 'DTM', 'DTSG', 'FE_Ct_1Plnt', 'IE_Ct_1Plnt', 'TN_Ct_1Plnt',
    'FLeafLLng_M_cm', 'FLeafLWid_M_cm', 'GW_M_g1000grn', 'I_SplN_Ct_MSpk',
    'MSpkGW_M_g1000grn', 'MSpkL_M_cm', 'MSpkW_M_g', 'PH_M_cm', 'PW_M_g',
    'SLUE_M_cm', 'S_SpkN_Ct_SP', 'TAwnL_M_cmMSpk', 'T_SpkN_Ct_SP', 'T_SplN_Ct_MSpk',
))
MASKS = ('plof_rare_wap', 'protein_altering_rare_both')


def plot_gene_shards(result_paths, summary_paths, output_dir, scope, shard_count=4):
    """Plot per-trait/mask burden and SKAT p-values from validated shards.

    SKAT includes successful modified-Liu fallbacks; warning and invalid tests
    are excluded. Coordinates are the first selected variant per gene/mask.
    Input paths must cover the entire family used for the Bonferroni threshold.
    """
    if scope not in {'abd', 'chrUn'} or not isinstance(shard_count, int) or shard_count < 1:
        raise ValueError('Invalid plotting scope or shard count')
    panels = ('A', 'B', 'D') if scope == 'abd' else ('Others',)
    expected_files = {f'{panel}.shard{i}.results.tsv' for panel in panels for i in range(shard_count)}
    if len(result_paths) != len(expected_files) or {Path(path).name for path in result_paths} != expected_files:
        raise ValueError('Incomplete or mixed result shard inventory')
    if len(summary_paths) != len(panels) or {Path(path).name for path in summary_paths} != {f'{panel}.summary.tsv' for panel in panels}:
        raise ValueError('Missing or mixed validated panel summaries')
    required = {'gene', 'chrom', 'position', 'mask', 'trait', 'status', 'burden_p', 'skat_p'}
    # Plotting only needs these columns; the shared generic loader cannot select columns.
    frames = [pd.read_csv(path, sep='\t', usecols=lambda column: column in required) for path in result_paths]
    if any(frame.empty for frame in frames):
        raise ValueError('Missing or empty gene result shard')
    results = pd.concat(frames, ignore_index=True)
    if not required.issubset(results.columns):
        raise ValueError(f'Missing gene result columns: {sorted(required - set(results.columns))}')
    if results.duplicated(['gene', 'mask', 'trait']).any():
        raise ValueError('Duplicate gene/mask/trait results')
    allowed_chroms = {f'chr{i}{panel}' for panel in panels for i in range(1, 8)} if scope == 'abd' else {'chrUn'}
    if set(results['chrom']) != allowed_chroms or set(results['trait']) != set(TRAITS) or set(results['mask']) != set(MASKS):
        raise ValueError('Incomplete or mixed chromosomes, traits, or masks')
    summaries = [pd.read_csv(path, sep='\t') for path in summary_paths]
    needed = {'trait', 'mask', 'method', 'finite_tests'}
    for panel in summaries:
        if not needed.issubset(panel.columns) or panel.duplicated(['trait', 'mask', 'method']).any():
            raise ValueError('Invalid validated summary schema')
        for method in ('burden', 'skat_with_fallback'):
            subset = panel.loc[panel['method'] == method]
            if set(zip(subset['trait'], subset['mask'])) != {(trait, mask) for trait in TRAITS for mask in MASKS}:
                raise ValueError('Incomplete validated summary families')
    validated = pd.concat(summaries, ignore_index=True).groupby(['trait', 'mask', 'method'])['finite_tests'].sum()
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    summaries = []
    for (trait, mask), group in results.groupby(['trait', 'mask'], sort=True):
        for method, column in (('burden', 'burden_p'), ('skat_with_fallback', 'skat_p')):
            chosen = group.copy()
            if method == 'skat_with_fallback':
                chosen = chosen.loc[chosen['status'].isin(['ok', 'skat_liu_fallback'])].copy()
            chosen[column] = pd.to_numeric(chosen[column], errors='coerce')
            chosen['position'] = pd.to_numeric(chosen['position'], errors='coerce')
            chosen = chosen.loc[
                np.isfinite(chosen[column]) & chosen[column].between(0, 1)
            ].copy()
            if chosen.empty:
                raise ValueError(f'No plottable {method} tests for {trait}/{mask}')
            if chosen['chrom'].isna().any() or not np.isfinite(chosen['position']).all():
                raise ValueError(f'Missing plot coordinates for {trait}/{mask}/{method}')
            p = chosen[column].to_numpy(dtype=float)
            n = len(p)
            if n != int(validated.loc[(trait, mask, method)]):
                raise ValueError(f'Plot count differs from validated family: {trait}/{mask}/{method}')
            expected = -np.log10((np.arange(1, n + 1) - 0.5) / (n + 0.5))
            observed = -np.log10(np.maximum(np.sort(p), np.finfo(float).tiny))
            prefix = output / f'{scope}.{trait}.{mask}.{method}'
            label = 'Burden' if method == 'burden' else 'SKAT (Liu fallback included)'
            plot_gwas_qq(expected, observed, title=f'{label} QQ: {trait}', filename=f'{prefix}.qq.png', pdf=False)
            plot_manhattan(
                chromosomes=chosen['chrom'], positions=chosen['position'],
                values=-np.log10(np.maximum(p, np.finfo(float).tiny)),
                title=f'{label}: {trait}', filename=f'{prefix}.manhattan.png',
                xlabel='Reference chromosome (first selected variant per gene)',
                thresholds={f'Trait/mask/method Bonferroni {0.05 / n:.2e}': -np.log10(0.05 / n)}, pdf=False,
            )
            summaries.append({'trait': trait, 'mask': mask, 'method': method, 'n_plotted': n})
    save_df_to_tsv(pd.DataFrame(summaries), str(output / f'{scope}.plots.info.tsv'))
    return summaries
