"""Exact finite checks of the incidence normalizer and scalar deletion bounds.

Run with PYTHONPATH=src python verification/verify_incidence_normalizer.py.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod

from partial_population.incidence_calibration import _scalar_deletion, unseen_incidence_interval


def counts(record):
    return Counter(i for batch in record for i in batch)


def check_read_bound():
    # Independent indicators that Poisson batch clocks rang at least once.
    # Probabilities 1/2, 1/3 correspond to legitimate positive clock rates.
    for labels in [((0, 1), (1, 2)), ((0, 1), (0, 1))]:
        marginals = [F(0)] * (1 + max(i for batch in labels for i in batch))
        joint = F(0)
        for active in product([False, True], repeat=2):
            prob = prod(p if z else 1 - p for p, z in zip([F(1, 2), F(1, 3)], active))
            seen = {i for batch, z in zip(labels, active) if z for i in batch}
            factors = [1 + int(i in seen) for i in range(len(marginals))]
            joint += prob * prod(factors)
            for i, value in enumerate(factors):
                marginals[i] += prob * value ** 2
        assert joint ** 2 <= prod(marginals)
        assert (joint ** 2 == prod(marginals)) == (labels[0] == labels[1])


def exp_bounds(value):
    """Enclose exp(value) in rationals on the small grid used here."""
    y = abs(value)
    term = partial = F(1)
    for r in range(1, 25):
        term *= y / r
        partial += term
    assert y < 26
    upper = partial + (term * y / 25) / (1 - y / 26)
    return (partial, upper) if value >= 0 else (1 / upper, 1 / partial)


def check_scalar_normalizer():
    for a in [F(1, 32), F(1, 8), F(1, 2), F(1), F(2), F(5)]:
        for h in [F(-1, 2), F(-1, 4), F(1, 16), F(1, 2), F(1)]:
            base_lower = exp_bounds(-a)[0]
            first_upper = exp_bounds(-(1 - h) * a)[1]
            second_upper = exp_bounds(-a - h)[1]
            quotient_upper = (first_upper - base_lower) / a + second_upper - base_lower
            certificate = F(1, 2) if h > 0 else F(25, 42)
            assert quotient_upper <= certificate * h ** 2


def check_deleted_scores():
    labels = [(), (0, 1), (1, 2), (0,)]
    probs = [F(1, 8), F(1, 4), F(1, 2), F(1, 8)]
    rates = {i: sum(p for batch, p in zip(labels, probs) if i in batch) for i in range(3)}
    size, effort, cap = 3, F(7, 4), 2
    weights = [F(1)]
    for k in range(1, size + 1):
        weights.append(weights[-1] * effort / k)
    total = sum(weights)
    expected_upper = {F(1, 2): F(0), F(-1, 2): F(0)}
    for seq in product(range(len(labels)), repeat=size):
        record = [labels[i] for i in seq]
        prob = prod(probs[i] for i in seq)
        full = counts(record)
        u = sum(rate for i, rate in rates.items() if i not in full)
        mean, lost = _scalar_deletion(Counter(full.values()), size, effort)
        direct_mean, direct_unseen = F(0), F(0)
        undercovered = [F(0)] * (size + 1)
        for k in range(size + 1):
            for subsample in combinations(record, k):
                retained = counts(subsample)
                weight = weights[k] / (comb(size, k) * total)
                direct_mean += weight * sum(x == 1 for x in retained.values())
                direct_unseen += weight * sum(rate for i, rate in rates.items() if i not in retained)
                for r in range(size + 1):
                    undercovered[r] += weight * sum(p for i, p in rates.items() if retained[i] <= r)
        assert mean == direct_mean
        assert u <= direct_unseen <= (1 - lost) * u + cap * lost
        for r in range(size + 1):
            full_mass = sum(p for i, p in rates.items() if full[i] <= r)
            change = F(0)
            if r < size:
                kept = sum(w * comb(k, r + 1) for k, w in enumerate(weights))
                change = 1 - kept / (total * comb(size, r + 1))
            assert full_mass <= undercovered[r] <= full_mass + change * (cap - full_mass)
        for h in expected_upper:
            surrogate = u if h > 0 else (1 - lost) * u + cap * lost
            coefficient = F(1, 2) if h > 0 else F(3, 5)
            exponent = -effort + h * (effort * surrogate - mean) / cap - coefficient * effort * h ** 2
            # rho = exp(-effort) * total. All inequalities here are rational.
            expected_upper[h] += prob * total * exp_bounds(exponent)[1]
    assert all(bound <= 1 for bound in expected_upper.values())


def check_scalar_recurrence():
    for size in range(1, 16):
        for effort in [F(1, 20), F(5, 4), F(size)]:
            weights = [F(1)]
            for k in range(1, size + 1):
                weights.append(weights[-1] * effort / k)
            for count in range(1, size + 1):
                actual, _ = _scalar_deletion(Counter([count]), size, effort)
                direct = sum(weights[k] * count * comb(size - count, k - 1) / comb(size, k)
                             for k in range(1, size + 1))
                assert actual == direct / sum(weights)


def check_interval():
    # There is a positive albeit tiny miscoverage event with known probability.
    size, p, cap = 60, F(9, 10), 2
    missed = F(0)
    for successes in range(size + 1):
        record_counts = [successes] * cap if successes else []
        lower, upper = unseen_incidence_interval(record_counts, size, cap)
        target = cap * p if successes == 0 else F(0)
        if not lower <= target <= upper:
            missed += comb(size, successes) * p ** successes * (1 - p) ** (size - successes)
    assert missed == (1 - p) ** size < F(1, 20)
    # The lower endpoint also uses the observations for a singleton-rich record.
    lower, upper = unseen_incidence_interval([1] * 512, 256, 2)
    assert F(14794, 10000) < lower < F(14795, 10000) and upper == 2
    lower, upper = unseen_incidence_interval([256, 256], 256, 2)
    assert lower == 0 and F(4116, 10000) < upper < F(4117, 10000)
    assert unseen_incidence_interval([], 0, 2) == (0, 2)
    assert unseen_incidence_interval([], 5, 0) == (0, 0)
    for args in [([4], 3, 2), ([0], 3, 2), ([2, 2, 2], 2, 2), ([], -1, 2)]:
        try:
            unseen_incidence_interval(*args)
        except ValueError:
            continue
        raise AssertionError(f"accepted invalid design {args}")


if __name__ == "__main__":
    check_read_bound()
    check_scalar_normalizer()
    check_deleted_scores()
    check_scalar_recurrence()
    check_interval()
    print("Read-cap product bound, scalar deletion, score expectation and coverage checks passed.")
