from io import BytesIO

import numpy as np
import pandas as pd
import pytest

from genetics.genomics.plink.evolution_diversity import (
    _estimate, _labels, compare_chromosomes, existing, summarize,
)


def test_evolution_missing_singletons_and_pooled_ratios(tmp_path):
    # Two fixed opposite alleles, one shared fixed site, one missing group.
    groups = np.array([0, 0, 1, 1, 2])
    names = pd.Index(["wild", "cultivar", "unsure"])
    for sg in "ABD":
        for i in range(1, 8):
            path = tmp_path / f"chr{i}{sg}"
            path.mkdir()
            payload = b"\x6c\x1b\x01\xf0\x00\x00\x00\x05\x00"
            if i == 1:
                payload += b"\xaa\x00"
            pi, pairs = _estimate(BytesIO(payload), groups, names,
                                  np.array([2, 2, 1]), 4 if i == 1 else 3)
            pi.to_csv(path / "pi.tsv", sep="\t", index=False)
            pairs.to_csv(path / "pairs.tsv", sep="\t", index=False)
    summarize(tmp_path)
    pairs = pd.read_csv(tmp_path / "evolution.pairs.tsv", sep="\t")
    assert len(pairs) == 3
    assert pairs.joint_sites.eq(15).all()
    assert pairs.informative.eq(8).all()
    np.testing.assert_allclose(pairs.fst, (7 - 1/6) / 7.5)
    matrix = pd.read_csv(tmp_path / "A.fst.tsv", sep="\t").set_index("evolution_classified")
    assert matrix.shape == (2, 2)
    assert matrix.loc["wild", "cultivar"] == matrix.loc["cultivar", "wild"]
    compare_chromosomes(tmp_path)
    sensitivity = pd.read_csv(tmp_path / "chromosome_sensitivity.tsv", sep="\t")
    assert sensitivity.valid_omissions.eq(7).all()
    assert sensitivity.leave_one_out_max.eq(1).all()
    pi = pd.read_csv(tmp_path / "evolution.pi.tsv", sep="\t")
    assert pi.loc[pi.n == 1, "pi_physical"].isna().all()


def test_raw_labels_in_bed_order(tmp_path):
    meta, fam = tmp_path / "meta", tmp_path / "fam"
    meta.write_text("sample\tsubgenome\tevolution_classified\nx\tA\tunsure\ny\tA\tunsure Persian wheat\n")
    fam.write_text("0 y\n0 x\n")
    codes, levels, sizes = _labels(meta, fam, "A")
    assert list(levels[codes]) == ["unsure Persian wheat", "unsure"]
    assert list(sizes) == [1, 1]
    other = tmp_path / "other"
    other.write_text("0 y\n0 y\n")
    with pytest.raises(ValueError):
        _labels(meta, other, "A")


def test_existing_matches_naive_small(tmp_path):
    codes = np.array([
        [0, 3, 0, 3, 1], [0, 3, 1, 2, 0], [2, 2, 0, 0, 3],
        [1, 1, 2, 2, 2], [0, 0, 3, 3, 0], [2, 3, 0, 1, 0],
    ])
    fam = tmp_path / "x.fam"
    fam.write_text("".join(f"0 s{i}\n" for i in range(1, 6)))
    bim = tmp_path / "x.bim"
    bim.write_text("".join(
        f"chr1A\t{p}\t0\t{p}\tA\tG\n" for p in range(10, 70, 10)))
    meta = tmp_path / "meta.tsv"
    meta.write_text(
        "sample\tsubgenome\tevolution_classified\n"
        "s1\tA\twild\ns2\tA\twild\ns3\tA\tcultivar\n"
        "s4\tA\tcultivar\ns5\tA\tunsure\n")
    payload = b"\x6c\x1b\x01"
    for row in codes:
        for start in range(0, 5, 4):
            value = sum(int(c) << (2 * j)
                        for j, c in enumerate(row[start:start + 4]))
            payload += bytes([value])
    (tmp_path / "x.bed").write_bytes(payload)
    pi, pairs = existing(tmp_path / "x", str(meta), "chr1A", tmp_path / "out")
    n = np.zeros((6, 3), dtype=int)
    x = np.zeros((6, 3), dtype=int)
    labels = ["cultivar", "unsure", "wild"]
    groups = np.array([
        labels.index(v) for v in
        ["wild", "wild", "cultivar", "cultivar", "unsure"]])
    for s in range(6):
        for j in range(5):
            code = codes[s, j]
            if code != 1:
                n[s, groups[j]] += 1
                if code:
                    x[s, groups[j]] += code - 1
    h = np.zeros((6, 3))
    p = np.zeros((6, 3))
    for s in range(6):
        for k in range(3):
            if n[s, k] >= 2:
                an = 2 * n[s, k]
                p[s, k] = x[s, k] / an
                h[s, k] = 2 * x[s, k] * (an - x[s, k]) / (an * (an - 1))
    assert (pi.sites.to_numpy() == 6).all()
    assert np.allclose(pi.valid_H, (n >= 2).sum(0))
    assert np.allclose(pi.sum_H, h.sum(0))
    exp = np.zeros((3, 4))
    for k, (i, j) in enumerate(((0, 1), (0, 2), (1, 2))):
        for s in range(6):
            if n[s, i] >= 2 and n[s, j] >= 2:
                d = p[s, i] * (1 - p[s, j]) + p[s, j] * (1 - p[s, i])
                exp[k, 3] += 1
                if d > 0:
                    exp[k, 0] += 1
                    exp[k, 1] += d - (h[s, i] + h[s, j]) / 2
                    exp[k, 2] += d
    cols = ["informative", "num", "sum_dxy", "joint_sites"]
    assert np.allclose(pairs[cols].to_numpy(), exp)
