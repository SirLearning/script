from pathlib import Path

import pandas as pd
import pytest

from genetics.gwas.gene_analysis_report import write_gene_report


def test_report_requires_complete_families_and_matches_thresholds(tmp_path):
    traits = [f'trait{i}' for i in range(21)]
    masks = ['plof_rare_wap', 'protein_altering_rare_both']
    methods = ['burden', 'burden_zero_sensitivity', 'skat_strict', 'skat_with_fallback']
    rows = [dict(trait=t, mask=m, method=x, finite_tests=10, nominal=2, bonferroni=1, n_samples_min=90, n_samples_max=100, **{'lambda': 1.2},
                 bonferroni_threshold=0.005) for t in traits for m in masks for x in methods]
    summaries = pd.DataFrame(rows)
    plots = pd.DataFrame([dict(trait=t, mask=m, method=x, n_plotted=10)
                          for t in traits for m in masks for x in ('burden', 'skat_with_fallback')])
    top = pd.DataFrame([dict(trait='trait0', mask=masks[0], method=x, gene='gene1', p=0.001, skat_method='davies')
                        for x in ('burden', 'skat_with_fallback')])
    paths = [tmp_path / f'{name}.tsv' for name in ('summary', 'top', 'status', 'plots')]
    for frame, path in zip((summaries, top, pd.DataFrame({'status': ['ok'], 'N': [10]}), plots), paths):
        frame.to_csv(path, sep='\t', index=False)
    output = tmp_path / 'report.md'
    write_gene_report(*paths, output, tmp_path)
    text = output.read_text()
    assert 'gene1' in text and '0.005' in text and 'not a SKAT calibration test' in text
    assert str(Path(paths[0]).resolve()) in text
    with pytest.raises(FileExistsError):
        write_gene_report(*paths, output, tmp_path)
