import pandas as pd
import pytest

from genetics.gwas import gene_shard_plot


def test_shards_form_one_test_family_and_exclude_invalid_skat(tmp_path, monkeypatch):
    paths = []
    for i in range(4):
        rows = [
            {'gene': f'g{i}', 'chrom': 'chrUn', 'position': 10 + i, 'mask': mask, 'trait': trait,
             'status': 'skat_warning' if i == 3 else 'skat_liu_fallback' if i == 2 else 'ok',
             'burden_p': 0.01, 'skat_p': 0.02}
            for trait in gene_shard_plot.TRAITS for mask in gene_shard_plot.MASKS
        ]
        path = tmp_path / f'Others.shard{i}.results.tsv'
        pd.DataFrame(rows).to_csv(path, sep='\t', index=False)
        paths.append(path)
    summary_path = tmp_path / 'Others.summary.tsv'
    pd.DataFrame([
        {'trait': trait, 'mask': mask, 'method': method, 'finite_tests': count}
        for trait in gene_shard_plot.TRAITS for mask in gene_shard_plot.MASKS
        for method, count in [('burden', 4), ('skat_with_fallback', 3)]
    ]).to_csv(summary_path, sep='\t', index=False)
    calls = []
    monkeypatch.setattr(gene_shard_plot, 'plot_gwas_qq', lambda *a, **k: None)
    monkeypatch.setattr(gene_shard_plot, 'plot_manhattan', lambda **k: calls.append(k))
    summary = gene_shard_plot.plot_gene_shards(paths, [summary_path], tmp_path / 'plots', 'chrUn')
    assert len(summary) == 21 * 2 * 2
    assert [(x['method'], x['n_plotted']) for x in summary[:2]] == [
        ('burden', 4), ('skat_with_fallback', 3)
    ]
    assert list(calls[0]['thresholds'].values())[0] == pytest.approx(-__import__('math').log10(0.05 / 4))
    assert list(calls[1]['thresholds'].values())[0] == pytest.approx(-__import__('math').log10(0.05 / 3))
    with pytest.raises(ValueError, match='inventory'):
        gene_shard_plot.plot_gene_shards(paths[:-1], [summary_path], tmp_path / 'plots2', 'chrUn')


def test_abd_two_shards_per_panel_pool_the_validated_families(tmp_path, monkeypatch):
    paths, receipts = [], []
    for panel in ('A', 'B', 'D'):
        for shard in range(2):
            rows = [
                {'gene': f'g{panel}{i}', 'chrom': f'chr{i}{panel}', 'position': i,
                 'mask': mask, 'trait': trait, 'status': 'ok', 'burden_p': 0.1, 'skat_p': 0.2}
                for i in range(1, 8) if (i - 1) % 2 == shard
                for trait in gene_shard_plot.TRAITS for mask in gene_shard_plot.MASKS
            ]
            path = tmp_path / f'{panel}.shard{shard}.results.tsv'
            pd.DataFrame(rows).to_csv(path, sep='\t', index=False)
            paths.append(path)
        receipt = tmp_path / f'{panel}.summary.tsv'
        pd.DataFrame([
            {'trait': trait, 'mask': mask, 'method': method, 'finite_tests': 7}
            for trait in gene_shard_plot.TRAITS for mask in gene_shard_plot.MASKS
            for method in ('burden', 'skat_with_fallback')
        ]).to_csv(receipt, sep='\t', index=False)
        receipts.append(receipt)
    calls = []
    monkeypatch.setattr(gene_shard_plot, 'plot_gwas_qq', lambda *a, **k: None)
    monkeypatch.setattr(gene_shard_plot, 'plot_manhattan', lambda **k: calls.append(k))
    summary = gene_shard_plot.plot_gene_shards(paths, receipts, tmp_path / 'plots', 'abd', shard_count=2)
    assert all(row['n_plotted'] == 21 for row in summary)
    assert list(calls[0]['thresholds'].values())[0] == pytest.approx(-__import__('math').log10(0.05 / 21))
