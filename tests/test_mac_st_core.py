import numpy as np
import pytest

from scripts.mac_st_core import (
    derive_seed,
    exact_ffh_p,
    exact_probability_of_observed,
    site_test,
)


def run_site(d, a, carriers=None, n_null=999, n_power=999, alpha=0.01,
             seed_null=101, seed_power=202):
    d = np.asarray(d, dtype=np.int64)
    a = np.asarray(a, dtype=np.int64)
    if carriers is None:
        carriers = np.ones(len(d), dtype=bool)
    return site_test(
        d, a, np.asarray(carriers, dtype=bool), n_null, n_power, alpha,
        np.uint64(seed_null), np.uint64(seed_power),
    )


def test_exact_tie_probability_includes_equal_L_tables():
    # d=(1,1), total ALT=1: the two allocations both have L=log(1)=0.
    p = exact_ffh_p([1, 1], [1, 0])
    assert p == pytest.approx(1.0)
    assert exact_probability_of_observed([1, 1], [1, 0]) == pytest.approx(0.5)


def test_monte_carlo_ties_do_not_give_a_strict_less_p_value():
    out = run_site([1, 1], [1, 0], carriers=[True, False])
    testable, D, A, R, M, nc, Lobs, p, Lcut, power, possible = out
    assert testable is True
    assert (D, A, R, M) == (2, 1, 1, 1)
    assert p == pytest.approx(1.0)
    assert Lobs == pytest.approx(0.0)
    assert Lcut == pytest.approx(0.0)
    assert possible is True


def test_exact_and_monte_carlo_probability_ordering_agree_on_small_table():
    d = [2, 3, 2, 1]
    a = [1, 0, 1, 1]
    exact = exact_ffh_p(d, a)
    assert exact == pytest.approx(0.35714285714285714, abs=1e-12)
    out = run_site(d, a, carriers=[True, False, True, True], n_null=9999)
    mc_p = out[7]
    assert mc_p == pytest.approx(0.3552, abs=0.02)
    assert abs(mc_p - exact) < 0.02


def test_same_seed_is_deterministic():
    d = [2, 3, 2, 1]
    a = [1, 0, 1, 1]
    carriers = [True, False, True, True]
    first = run_site(d, a, carriers, n_null=999, n_power=999)
    second = run_site(d, a, carriers, n_null=999, n_power=999)
    assert first == second


def test_derive_seed_is_stable_and_role_specific():
    a = derive_seed(20261221, "chr001", "site1", "common_aabbdd", "null")
    b = derive_seed(20261221, "chr001", "site1", "common_aabbdd", "null")
    c = derive_seed(20261221, "chr001", "site1", "common_aabbdd", "power")
    d = derive_seed(20261221, "chr001", "site2", "common_aabbdd", "null")
    assert a == b
    assert len({a, c, d}) == 3
    assert all(0 <= x < 2**64 for x in (a, b, c, d))


def test_zero_information_and_invalid_tables_are_separate():
    out_ac0 = run_site([2, 2], [0, 0])
    assert out_ac0[0] is False
    assert out_ac0[7] == pytest.approx(1.0)
    assert np.isnan(out_ac0[9])
    out_rc0 = run_site([2, 2], [2, 2])
    assert out_rc0[0] is False
    assert out_rc0[7] == pytest.approx(1.0)
    # A single sample is not a 2 x N test.
    out_one = run_site([2], [1])
    assert out_one[0] is False
    assert out_one[7] == pytest.approx(1.0)


def test_power_requires_carrier_reads_and_is_not_dosage_power():
    # There is a testable table, but no ALT carrier: the advertised
    # carrier-concentrated alternative is impossible.
    out = run_site([2, 2], [1, 0], carriers=[False, False], n_power=999)
    assert out[0] is True
    assert out[10] is False
    assert np.isnan(out[9])
    # Giving carrier status to a sample makes the same carrier-concentrated
    # scenario computable; the carrier definition is GT, not read dosage.
    out2 = run_site([2, 2], [1, 0], carriers=[True, False], n_power=999)
    assert out2[10] is True
    assert 0.0 <= out2[9] <= 1.0
