#!/usr/bin/env python3
"""Independent checks for multiarea Good--Toulmin identities.

Poissonized samples, arbitrary finite species populations, independent areas.
No external dependencies. The exact algebraic proofs are in the accompanying
conversation; this is a reproducible numerical check, not a formal proof.
"""
from itertools import product
from math import comb, exp, factorial, fsum, log


def poisson_pmf(k, lam):
    return exp(-lam) * lam**k / factorial(k)


def coefficient(counts, ratios):
    v = 1.0
    for j, t in zip(counts, ratios):
        v *= 1.0 - (-t)**j
    return v - 1.0


def target_expectation(rates, ratios):
    after, before = 1., 1.
    for lam, t in zip(rates, ratios):
        after *= 1.0 - exp(-(1.0 + t) * lam)
        before *= 1.0 - exp(-lam)
    return after - before


def estimator_moments(rates, ratios, cutoff=28):
    pmfs = [[poisson_pmf(j, lam) for j in range(cutoff)] for lam in rates]
    first, second = [], []
    for counts in product(range(1, cutoff), repeat=len(rates)):
        c = coefficient(counts, ratios)
        prob = 1.0
        for a, j in enumerate(counts):
            prob *= pmfs[a][j]
        first.append(c * prob)
        second.append(c * c * prob)
    return fsum(first), fsum(second)


def equal_effort_risk(rates):
    d = len(rates)
    return (2**d - 1) * __import__('math').prod(1.0 - exp(-2 * lam) for lam in rates)


def binom_pmf(k, n, p):
    return comb(n, k) * p**k * (1 - p)**(n - k)


def accepted(K, C, p, alpha):
    lower_tail = fsum(binom_pmf(j, K, p) for j in range(0, min(K, C) + 1))
    upper_tail = fsum(binom_pmf(j, K, p) for j in range(C, K + 1)) if C <= K else 0.0
    return lower_tail > alpha / 2 and upper_tail > alpha / 2


def verify():
    cases = [
        ((0.4, 1.2), (0.7, 1.0)),
        ((1.9, 0.7), (1.0, 1.0)),
        ((0.15, 0.08), (0.3, 0.6)),
        ((2.0, 3.0), (1.0, 1.0)),
        ((0.8, 1.1, 0.6), (0.4, 0.7, 1.0)),
        ((0.8, 1.1, 0.6), (1.0, 1.0, 1.0)),
    ]
    for rates, ratios in cases:
        first, second = estimator_moments(rates, ratios)
        truth = target_expectation(rates, ratios)
        assert abs(first - truth) < 1e-10, (rates, ratios, first, truth)
        if all(t == 1 for t in ratios):
            risk = second + truth
            predicted = equal_effort_risk(rates)
            assert abs(risk - predicted) < 1e-10, (rates, risk, predicted)
        print(f'd={len(rates)} rates={rates} ratios={ratios}: ' 
              f'E[est]={first:.12g}, E[target]={truth:.12g}, '
              f'E[est^2]={second:.12g}')
    for d in (1, 2, 3):
        p = 2**(-d)
        alpha = 0.05
        mincov = 1.0
        worstK = None
        for K in range(0, 81):
            cov = fsum(binom_pmf(C, K, p) for C in range(K + 1)
                       if accepted(K, C, p, alpha))
            if cov < mincov:
                mincov, worstK = cov, K
            assert cov >= 1 - alpha - 1e-12, (d, K, cov)
        print(f'd={d}: exact binomial inversion coverage minimum '
              f'over K<=80: {mincov:.12g} at K={worstK}')
    assert [K for K in range(0, 50) if accepted(K, 0, .25, .05)] == list(range(13))
    print('All numerical identities, risk formulas, and binomial coverage checks passed.')


if __name__ == '__main__':
    verify()
