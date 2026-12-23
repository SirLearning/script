"""Test GT normalization and missing-data-safe two-carrier support."""

from scripts.mac_reliability_format import genotype_equal, two_support


def test_phased_and_reversed_genotypes():
    assert genotype_equal('1|0', '0/1')
    assert not genotype_equal('./.', '0/1')
    assert not genotype_equal('1/1', '0/1')


def test_two_support_missing_is_unknown():
    assert two_support([2, 3], 10) == 'yes'
    assert two_support([2, 1], 2) == 'no'
    assert two_support([2, 1], 3) == 'unknown'
