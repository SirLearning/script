"""K10 window checks against the established single-site estimator."""

from pathlib import Path

import numpy as np
import pytest

from genetics.genomics.plink.cluster_diversity import (
    _accumulate,
    _ld,
    _tables,
    analyze_chromosome,
)
from genetics.genomics.plink.nucleotide_diversity import site_pi_from_gcount


def test_missing_calls_filters_and_terminal_window():
    # Each group has four samples. C1 has a het and a homozygote, C2 fixed A2.
    bed = np.zeros((2,10), dtype=np.uint8)
    bed[0,:2] = [0b01010010, 255]
    bed[1,:2] = [0b01010100, 255]
    sizes = np.full(10,4)
    pi = np.zeros((3,3,10,4))
    fst = np.zeros((3,3,45,3))
    _accumulate(bed,np.array([1,11]),np.repeat(np.arange(10),4),sizes,1,5,pi,fst)
    a,b = _tables('chr1A',1,12,5,sizes,pi,fst)
    h = site_pi_from_gcount(1,1,0)
    assert a.iloc[0].pi_physical == h/5
    assert a.iloc[10].mean_H == h
    assert np.isnan(a.iloc[20].pi_physical)
    assert np.isnan(a.iloc[30].pi_physical)
    assert np.isnan(a.iloc[60].mean_H)
    assert a.iloc[61].pi_physical == 0
    assert a.iloc[61].end == 12
    assert np.isclose(b.iloc[0].fst,1-h/1.5)
    assert np.isnan(b.iloc[90].fst)
    assert np.isnan(b.iloc[135+9].fst)
    assert b.iloc[270+9].fst == 1


def test_ld_pairwise_complete_and_distance_boundary():
    x = np.arange(32)%3
    y = 2-x
    y[0] = -1
    result = _ld(np.array([1,6,12]),np.stack([x,y,x]),np.array([0,5,10]))
    np.testing.assert_allclose(result, [[1,1,31],[1,1,31]])


@pytest.mark.parametrize('suffix', [
    '.bed', '.bim', '.fam', '.log', '.stdout',
    '.windows.pi.tsv', '.windows.fst.tsv',
    '.total.pi.tsv', '.total.fst.tsv', '.ld.tsv',
])
def test_analyze_chromosome_refuses_existing_output(tmp_path, monkeypatch, suffix):
    monkeypatch.chdir(tmp_path)
    Path('chr1A'+suffix).write_text('existing', encoding='utf-8')
    with pytest.raises(FileExistsError):
        analyze_chromosome('source', 'clusters', 'chr1A', 'plink2', interval=(1, 2))


@pytest.mark.parametrize('kind', ['file', 'dangling'])
def test_analyze_chromosome_refuses_output_symlink(tmp_path, monkeypatch, kind):
    monkeypatch.chdir(tmp_path)
    target = tmp_path/'target.tsv'
    if kind == 'file':
        target.write_text('keep', encoding='utf-8')
    link = Path('chr1A.ld.tsv')
    link.symlink_to(target)
    with pytest.raises(FileExistsError):
        analyze_chromosome('source', 'clusters', 'chr1A', 'plink2', interval=(1, 2))
    assert link.is_symlink()
    if kind == 'file':
        assert target.read_text(encoding='utf-8') == 'keep'


def test_analyze_chromosome_ignores_random_sibling_outputs(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for suffix in (
        '.bed', '.bim', '.fam', '.log', '.stdout',
        '.windows.pi.tsv', '.windows.fst.tsv',
        '.total.pi.tsv', '.total.fst.tsv', '.ld.tsv',
    ):
        Path('chr1A.random'+suffix).write_text('parallel', encoding='utf-8')
    with pytest.raises(ValueError, match='Invalid interval'):
        analyze_chromosome('source', 'clusters', 'chr1A', 'plink2', interval=(2, 1))
