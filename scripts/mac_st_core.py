#!/usr/bin/env python3
"""Sparse conditional-Monte-Carlo core for 2 x N allele-ad tables.

The test is the two-sided Fisher-Freeman-Halton probability-ordering test for
a 2 x N table with fixed row and column margins.  For table rows REF/ALT and
column depths d_i, with alt counts a_i, the conditional probability is

    prod_i C(d_i, a_i) / C(D, A).

We order tables by the log numerator L = sum_i log C(d_i, a_i) and count
Monte-Carlo tables with L <= L_observed, including ties (with a tiny numerical
tolerance).  The denominator is constant for fixed margins.  Sampling uses
exact uniform sampling without replacement of marked reads, and the sparse
route always marks the minority allele of the observed table, so work is
O(min(A, D-A)), not O(D).

A separate power simulation concentrates all ALT reads among samples that are
ALT carriers according to their genotype.  The power threshold is the
alpha-level quantile of the null L distribution; it is not selected from data.

RNG: xoshiro256** seeded through splitmix64.  This is an independently
implemented, reproducible stream; no global NumPy/Python RNG state is used.
"""

from __future__ import annotations

import hashlib
import math
from typing import Iterable, Sequence

import numpy as np
from numba import njit

# Constants used inside njit functions.  Explicit uint64 conversion avoids
# platform-dependent promotion of Python's arbitrary-precision integers.
MASK = np.uint64(0xFFFFFFFFFFFFFFFF)
GOLDEN = np.uint64(0x9E3779B97F4A7C15)
SMUL1 = np.uint64(0xBF58476D1CE4E5B9)
SMUL2 = np.uint64(0x94D049BB133111EB)

# Absolute log-probability tolerance for treating numerically equivalent
# tables as ties.  Integer binomial-coefficient ratios that differ materially
# differ by much more than this; the tolerance only absorbs summation roundoff.
TIE_EPS = 1e-9


def derive_seed(*parts: object) -> int:
    """Derive a deterministic 64-bit seed from text parts."""
    h = hashlib.sha256("|".join(str(p) for p in parts).encode("utf-8")).digest()
    return int.from_bytes(h[:8], "little")


@njit(cache=False)
def _rotl(x, k):
    return (x << np.uint64(k)) | (x >> np.uint64(64 - k))


@njit(cache=False)
def _seed_state(seed):
    """Seed xoshiro256** with four splitmix64 outputs."""
    st = np.empty(4, dtype=np.uint64)
    z = np.uint64(seed)
    for i in range(4):
        z = z + GOLDEN
        x = z
        x = (x ^ (x >> np.uint64(30))) * SMUL1
        x = (x ^ (x >> np.uint64(27))) * SMUL2
        st[i] = x ^ (x >> np.uint64(31))
    return st


@njit(cache=False)
def _next_u64(state):
    """Return one xoshiro256** uint64 and advance state in place."""
    result = _rotl(state[1] * np.uint64(5), 7) * np.uint64(9)
    t = state[1] << np.uint64(17)
    state[2] = state[2] ^ state[0]
    state[3] = state[3] ^ state[1]
    state[1] = state[1] ^ state[2]
    state[0] = state[0] ^ state[3]
    state[2] = state[2] ^ t
    state[3] = _rotl(state[3], 45)
    return result


@njit(cache=False)
def _rand_below(state, n):
    """Unbiased-ish uniform integer in [0, n); rejection removes modulo bias."""
    nu = np.uint64(n)
    # 2**64 mod n = ((2**64 - 1) mod n + 1) mod n
    r = ((MASK % nu) + np.uint64(1)) % nu
    u = _next_u64(state)
    while u < r:
        u = _next_u64(state)
    return np.int64(u % nu)


@njit(cache=False)
def _kahan_add(total, comp, term):
    y = term - comp
    t = total + y
    comp = (t - total) - y
    return t, comp


@njit(cache=False)
def _fill_logcomb(depths):
    """Build flattened log C(d_i, k) tables, k=0..d_i, with offsets."""
    n = depths.shape[0]
    total_len = 0
    for i in range(n):
        total_len += depths[i] + 1
    logcomb = np.empty(total_len, dtype=np.float64)
    offsets = np.empty(n + 1, dtype=np.int64)
    pos = 0
    for i in range(n):
        d = int(depths[i])
        offsets[i] = pos
        logcomb[pos] = 0.0
        for k in range(1, d + 1):
            logcomb[pos + k] = logcomb[pos + k - 1] + math.log(d - k + 1) - math.log(k)
        pos += d + 1
    offsets[n] = pos
    return logcomb, offsets


@njit(cache=False)
def _sample_positions(state, seen, touched_pos, n_total, n_draw):
    """Floyd's algorithm: uniform n_draw positions without replacement.

    The seen flags are set for the returned positions and must be cleared by
    the caller.  Positions are in [0, n_total).  The growing-range formulation
    uses candidate j = n_total - n_draw + i and falls back to j itself when the
    candidate was already selected, so no duplicate can be produced.
    """
    start = n_total - n_draw
    for j in range(n_draw):
        jj = start + j
        r = _rand_below(state, jj + 1)
        if seen[r] != 0:
            x = jj
        else:
            x = r
        seen[x] = 1
        touched_pos[j] = x


@njit(cache=False)
def _clear_positions(seen, touched_pos):
    for j in range(touched_pos.shape[0]):
        seen[touched_pos[j]] = 0


@njit(cache=False)
def site_test(depths, alt_counts, alt_carrier, n_null, n_power, alpha,
              seed_null, seed_power):
    """Run the 2 x N test and carrier-concentration power for one table.

    H0 is exchangeability/homogeneity of per-sample ALT read rates after
    conditioning on per-sample depth and total ALT (fixed 2 x N margins).
    ALT-carrier GT is not part of the observed table; it only defines the
    alternative used for power.

    The power returned here is specifically for a carrier-concentrated
    ALT-read scenario: all ALT reads are placed uniformly among ALT-carrier
    reads.  It is NOT a genotype-dosage, Mendelian-transmission, or
    dose-response power calculation.

    Parameters
    ----------
    depths, alt_counts : int arrays, length N, positive depths
    alt_carrier : bool array, True for samples carrying ALT according to GT
    n_null, n_power : Monte-Carlo replicate counts
    alpha : rejection level for the power calculation
    seed_null, seed_power : distinct uint64 seeds

    Returns
    -------
    (testable, D, A, R, M, n_carrier, L_obs, p_value, L_cut, power,
     power_possible)
    Missing power is NaN.  Zero-information tables have testable=False and
    p=1, power=NaN.
    """
    n = depths.shape[0]
    D = 0
    A = 0
    n_carrier = 0
    for i in range(n):
        D += int(depths[i])
        A += int(alt_counts[i])
        if alt_carrier[i]:
            n_carrier += 1
    R = D - A
    if n < 2 or D <= 0 or A <= 0 or R <= 0:
        return (False, D, A, R, 0, n_carrier, 0.0, 1.0, np.nan,
                np.nan, False)

    M = A if A <= R else R
    logcomb, offsets = _fill_logcomb(depths)

    # Observed L uses the marked row (minority allele); this is equal to the
    # ALT-marked L exactly because C(d,a) == C(d,d-a).
    mark_alt = A <= R
    L_obs = 0.0
    comp = 0.0
    for i in range(n):
        k = int(alt_counts[i]) if mark_alt else int(depths[i]) - int(alt_counts[i])
        term = logcomb[offsets[i] + k]
        L_obs, comp = _kahan_add(L_obs, comp, term)

    # Map every read position to its sample for O(1) lookup of sampled reads.
    lookup = np.empty(D, dtype=np.int32)
    pos = 0
    for i in range(n):
        for _ in range(int(depths[i])):
            lookup[pos] = i
            pos += 1

    state = _seed_state(seed_null)
    seen = np.zeros(D, dtype=np.uint8)
    touched_pos = np.empty(M, dtype=np.int64)
    counts = np.zeros(n, dtype=np.int32)
    touched_samp = np.empty(min(n, M), dtype=np.int32)
    Lnull = np.empty(n_null, dtype=np.float64)

    for b in range(n_null):
        _sample_positions(state, seen, touched_pos, D, M)
        nt = 0
        for j in range(M):
            s = lookup[touched_pos[j]]
            c = counts[s]
            if c == 0:
                touched_samp[nt] = s
                nt += 1
            counts[s] = c + 1
        L = 0.0
        cmp = 0.0
        for q in range(nt):
            s = touched_samp[q]
            c = counts[s]
            term = logcomb[offsets[s] + c]
            L, cmp = _kahan_add(L, cmp, term)
            counts[s] = 0
        Lnull[b] = L
        _clear_positions(seen, touched_pos)

    count = 0
    threshold = L_obs + TIE_EPS
    for b in range(n_null):
        if Lnull[b] <= threshold:
            count += 1
    p_value = (1.0 + count) / (n_null + 1.0)

    # alpha-level L cutpoint for the two-sided probability-ordering rejection
    # region.  Reject when L_obs <= cut (identical to p <= alpha up to the
    # discrete Monte-Carlo lattice and tie tolerance).
    kth = math.floor(alpha * (n_null + 1.0) - 1.0)
    L_cut = np.nan
    if kth >= 0:
        if kth >= n_null:
            L_cut = np.inf
        else:
            Lsort = np.sort(Lnull)
            L_cut = Lsort[kth]

    # Power: all ALT reads are allocated uniformly among ALT-carrier reads.
    # This is an extreme segregation alternative; noncarriers receive zero ALT.
    power = np.nan
    power_possible = False
    if A > 0:
        dc = 0
        for i in range(n):
            if alt_carrier[i]:
                dc += int(depths[i])
        if dc > 0 and A <= dc and kth >= 0 and n_power > 0:
            power_possible = True
            # Build read-index lookup for carrier reads only.
            clookup = np.empty(dc, dtype=np.int32)
            pos = 0
            for i in range(n):
                if alt_carrier[i]:
                    for _ in range(int(depths[i])):
                        clookup[pos] = i
                        pos += 1
            # If A is the majority of carrier reads, sample REF positions and
            # use C(d,r)=C(d,d-r); the resulting L equals the ALT L.
            p_draw = A if A <= dc - A else dc - A
            statep = _seed_state(seed_power)
            seenp = np.zeros(dc, dtype=np.uint8)
            touchedp = np.empty(p_draw, dtype=np.int64)
            counts_p = np.zeros(n, dtype=np.int32)
            touched_samp_p = np.empty(min(n, p_draw), dtype=np.int32)
            n_reject = 0
            cut_eff = L_cut + TIE_EPS
            for b in range(n_power):
                _sample_positions(statep, seenp, touchedp, dc, p_draw)
                nt = 0
                for j in range(p_draw):
                    s = clookup[touchedp[j]]
                    c = counts_p[s]
                    if c == 0:
                        touched_samp_p[nt] = s
                        nt += 1
                    counts_p[s] = c + 1
                L = 0.0
                cmp = 0.0
                for q in range(nt):
                    s = touched_samp_p[q]
                    c = counts_p[s]
                    term = logcomb[offsets[s] + c]
                    L, cmp = _kahan_add(L, cmp, term)
                    counts_p[s] = 0
                if L <= cut_eff:
                    n_reject += 1
                _clear_positions(seenp, touchedp)
            power = n_reject / n_power

    return (True, D, A, R, M, n_carrier, L_obs, p_value, L_cut, power,
            power_possible)


# ---------------------------------------------------------------------------
# Pure-Python exact enumeration used for calibration / unit tests.
# ---------------------------------------------------------------------------

def log_comb(n: int, k: int) -> float:
    """log C(n,k) via lgamma; -inf for impossible counts."""
    if k < 0 or k > n:
        return -math.inf
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def enumerate_2xn(depths: Sequence[int], alt_total: int) -> Iterable[tuple[int, ...]]:
    """Yield all alt-count vectors with 0<=a_i<=d_i and sum a_i=alt_total."""
    depths = [int(d) for d in depths]
    n = len(depths)
    suffix = [0] * (n + 1)
    for i in range(n - 1, -1, -1):
        suffix[i] = suffix[i + 1] + depths[i]

    def rec(i: int, remaining: int, prefix: list[int]):
        if i == n:
            if remaining == 0:
                yield tuple(prefix)
            return
        lo = max(0, remaining - suffix[i + 1])
        hi = min(depths[i], remaining)
        for k in range(lo, hi + 1):
            prefix.append(k)
            yield from rec(i + 1, remaining - k, prefix)
            prefix.pop()

    yield from rec(0, int(alt_total), [])


def exact_ffh_p(depths: Sequence[int], observed_alt: Sequence[int]) -> float:
    """Exact two-sided probability-ordering p for a small 2 x N table.

    Ties are included; an absolute 1e-12 log-probability tie tolerance is used
    because these tables are small and math.fsum is close to double precision.
    """
    depths = [int(d) for d in depths]
    observed_alt = [int(a) for a in observed_alt]
    if len(depths) != len(observed_alt):
        raise ValueError("depths and observed_alt must have equal length")
    if any(a < 0 or a > d for d, a in zip(depths, observed_alt)):
        raise ValueError("alt count outside its depth")
    A = sum(observed_alt)
    D = sum(depths)
    if len(depths) < 2 or A <= 0 or A >= D:
        return 1.0
    obs_L = math.fsum(log_comb(d, a) for d, a in zip(depths, observed_alt))
    logs = []
    for alt in enumerate_2xn(depths, A):
        logs.append(math.fsum(log_comb(d, a) for d, a in zip(depths, alt)))
    logs_arr = np.asarray(logs, dtype=float)
    denom = math.lgamma(D + 1) - math.lgamma(A + 1) - math.lgamma(D - A + 1)
    probs = np.exp(logs_arr - denom)
    p = float(probs[logs_arr <= obs_L + 1e-12].sum())
    return min(1.0, max(0.0, p))


def exact_probability_of_observed(depths: Sequence[int], observed_alt: Sequence[int]) -> float:
    """Exact conditional probability of the observed table (small tables)."""
    depths = [int(d) for d in depths]
    observed_alt = [int(a) for a in observed_alt]
    A = sum(observed_alt)
    D = sum(depths)
    if A < 0 or A > D:
        raise ValueError("invalid alt total")
    return math.exp(
        math.fsum(log_comb(d, a) for d, a in zip(depths, observed_alt))
        - (math.lgamma(D + 1) - math.lgamma(A + 1) - math.lgamma(D - A + 1))
    )
