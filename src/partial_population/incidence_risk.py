"""Good–Turing error for whole batches. Each occurrence is a set of features."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import exp, fsum, isfinite

# Positive solution to h = exp(-2h), rounded to binary64.
OPTIMAL_COUNT_COEFFICIENT = 0.4263027510068627


def _count(value, name, minimum):
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")


def _intensity(t):
    if not isfinite(t) or t <= 0:
        raise ValueError("t must be finite and positive")


def incidence_histories(batches):
    """Return (N, F1, A) where A/t**2 estimates the Poisson GT risk without bias.

    A sums squared group sizes over equal singleton histories and twice those
    over equal doubleton histories. N includes empty occurrences. Inputs may
    use any hashable feature labels. Repetitions within a batch count once.
    """
    histories = {}
    batch_count = 0
    for batch_count, batch in enumerate(batches, 1):
        for label in frozenset(batch):
            history = histories.setdefault(label, [])
            if len(history) < 3:
                history.append(batch_count)

    groups = Counter(tuple(history) for history in histories.values() if len(history) < 3)
    singletons = sum(size for history, size in groups.items() if len(history) == 1)
    risk_numerator = sum(len(history) * size**2 for history, size in groups.items())
    return batch_count, singletons, risk_numerator


def count_corrected_gt(singletons, batch_count, t, batch_bound, h=OPTIMAL_COUNT_COEFFICIENT):
    """Estimate realized unseen incidence mass in a known-intensity Poisson survey.

    batch_bound is the population-wide cap on batch size. The risk guarantee
    uses a fixed coefficient. h=0 gives ordinary incidence Good–Turing.
    """
    _count(batch_count, "batch_count", 0)
    _count(singletons, "singletons", 0)
    _count(batch_bound, "batch_bound", 1)
    _intensity(t)
    if singletons > batch_count * batch_bound or not isfinite(h):
        raise ValueError("infeasible singleton count or nonfinite coefficient")
    return (singletons - h * batch_bound * (batch_count - t)) / t


def fixed_gt_pair_second_moment(p, s, c, n):
    """Ordered pair contribution to E[(F1/n-U_n)**2], exact for rational inputs.

    p,s are marginal probabilities, c is the probability both labels occur.
    The diagonal uses p=s=c. The expression includes the nonzero fixed-n bias.
    """
    _count(n, "n", 1)
    u = p + s - c
    if not (0 <= c <= min(p, s) and u <= 1):
        raise ValueError("infeasible pair incidence probabilities")
    if n == 1:
        return c - (p-c)*s - (s-c)*p + p*s*(1-u)
    return (1-u)**(n-2) * ((c-p*u)*(c-s*u) + (c-p*s)*Fraction(1, n))


def finite_poisson_gt_risk(law, t, batch_bound, h=0):
    """Numerically evaluate the true MSE under a finite rational candidate law.

    law maps batch types to integer or Fraction probabilities summing to one.
    The calculation stores only ordered pairs with positive joint incidence.
    """
    _intensity(t)
    _count(batch_bound, "batch_bound", 1)
    if not isfinite(h):
        raise ValueError("h must be finite")
    if any(isinstance(p, bool) or not isinstance(p, (int, Fraction)) or p < 0
           for p in law.values()) or sum(law.values()) != 1:
        raise ValueError("law must consist of exact probabilities summing to one")
    marginals = Counter()
    pairs = Counter()
    for batch, probability in law.items():
        if not probability:
            continue
        labels = frozenset(batch)
        if len(labels) > batch_bound:
            raise ValueError("invalid batch type")
        for label in labels:
            marginals[label] += probability
        for pair in product(labels, repeat=2):
            pairs[pair] += probability

    canonical = fsum(c * (1/t + c) * exp(-t*(marginals[i]+marginals[j]-c))
                     for (i, j), c in pairs.items())
    signal = fsum(p * exp(-t*p) for p in marginals.values())
    coefficient = h * batch_bound
    return canonical + (coefficient**2 - 2*coefficient*signal) / t
