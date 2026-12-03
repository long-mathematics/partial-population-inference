"""Independent exact coefficient and indexed-sequence checks of incidence GT risk."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import exp, factorial, isclose, prod

from partial_population.incidence_risk import (
    OPTIMAL_COUNT_COEFFICIENT,
    count_corrected_gt,
    finite_poisson_gt_risk,
    fixed_gt_pair_second_moment,
    incidence_histories,
)


def law_pairs(law):
    labels = set().union(*law)
    return [(sum(p for batch, p in law.items() if i in batch),
             sum(p for batch, p in law.items() if j in batch),
             sum(p for batch, p in law.items() if i in batch and j in batch))
            for i, j in product(labels, repeat=2)]


def enumerate_moments(law, n, coefficient):
    """Direct ordered iid experiment; record the squared error as (A+tB)^2."""
    labels = set().union(*law)
    moments = Counter()
    for record in product(law, repeat=n):
        probability = prod(law[batch] for batch in record)
        counts = Counter(i for batch in record for i in batch)
        singletons = sum(count == 1 for count in counts.values())
        unseen = sum(p*sum(i not in counts for i in batch) for batch, p in law.items())
        observed_n, observed_f1, risk_estimate = incidence_histories(iter(record))
        assert (observed_n, observed_f1) == (n, singletons)
        history = {i: {k for k, batch in enumerate(record) if i in batch} for i in labels}
        direct = sum(len(history[i]) for i, j in product(labels, repeat=2)
                     if history[i] == history[j] and len(history[i]) <= 2)
        assert risk_estimate == direct
        a, b = singletons - coefficient*n, coefficient-unseen
        for key, value in [('square', a*a), ('linear', 2*a*b), ('constant', b*b),
                           ('groups', risk_estimate), ('singletons', singletons)]:
            moments[key] += probability * value
        if n:
            moments['fixed'] += probability * (Q(singletons, n)-unseen)**2
    return moments


def exact_checks(law, max_n=5):
    pairs = law_pairs(law)
    d = max(map(len, law))
    coefficient = Q(3, 7)*d
    marginal = [sum(p for batch, p in law.items() if i in batch) for i in set().union(*law)]
    values = [enumerate_moments(law, n, coefficient) for n in range(max_n+1)]
    for n, moments in enumerate(values):
        if n:
            assert sum(fixed_gt_pair_second_moment(p, s, c, n) for p, s, c in pairs) == moments['fixed']
            assert moments['singletons'] == n*sum(p*(1-p)**(n-1) for p in marginal)
        # Compare Taylor coefficients of exp(t) t^2 MSE. No Poisson tail truncation.
        raw = sum((c*(1-p-s+c)**(n-1)/factorial(n-1) if n >= 1 else 0)
                  + (c*c*(1-p-s+c)**(n-2)/factorial(n-2) if n >= 2 else 0)
                  for p, s, c in pairs)
        assert moments['groups']/factorial(n) == raw
        corrected = raw
        direct = moments['square']/factorial(n)
        if n >= 1:
            corrected += (coefficient**2 - 2*coefficient*sum(p*(1-p)**(n-1) for p in marginal))/factorial(n-1)
            direct += values[n-1]['linear']/factorial(n-1)
        if n >= 2:
            direct += values[n-2]['constant']/factorial(n-2)
        assert direct == corrected


def examples():
    """Three exact-model comparisons, printing floating evaluations of finite sums."""
    h = OPTIMAL_COUNT_COEFFICIENT
    t, d = 10, 2
    blocks = {frozenset((2*k, 2*k+1)): Q(1, 12) for k in range(12)}
    cycle = {frozenset((k, (k+1) % 12)): Q(1, 12) for k in range(12)}
    common = {frozenset((0, 1)): Q(1)}
    print("t=10, max batch size 2: Poisson MSE for canonical / corrected GT")
    for title, law in [('12 disjoint pairs', blocks), ('12-cycle edges', cycle), ('one pair', common)]:
        raw = finite_poisson_gt_risk(law, t, d)
        corrected = finite_poisson_gt_risk(law, t, d, h)
        print(f"{title:20} {raw:.8f} / {corrected:.8f}")
        assert corrected <= (h*h+exp(-2*h))*d*d/t + 1e-12
    assert finite_poisson_gt_risk(cycle, t, d) < finite_poisson_gt_risk(blocks, t, d)
    for k in (1, 2, 7, 23):
        law = {frozenset((2*j, 2*j+1)): Q(1, k) for j in range(k)}
        intensity = 2*h*k
        mse = finite_poisson_gt_risk(law, intensity, d, h)
        assert isclose(mse*intensity/(d*d), h+h*h, rel_tol=1e-12)
    assert count_corrected_gt(2, 3, Q(7, 2), 2, Q(3, 7)) == Q(34, 49)


if __name__ == "__main__":
    laws = [
        {frozenset(): Q(1, 3), frozenset('a'): Q(2, 3)},
        {frozenset('ab'): Q(1, 3), frozenset('ac'): Q(1, 4), frozenset('bc'): Q(5, 12)},
        {frozenset('abc'): Q(1)},
        {frozenset(): Q(1, 7), frozenset('a'): Q(2, 7), frozenset('ab'): Q(1, 7),
         frozenset('c'): Q(3, 7)},
    ]
    for candidate in laws:
        exact_checks(candidate)
    # At occupancy order one the leading small-intensity term is obtained by
    # enumerating exactly two batches. Each contributes its repeated features.
    for edges, expected in [(('ab', 'ac'), Q(5)), (('ab', 'cd'), Q(4))]:
        two_marks = [frozenset(edge) for edge in edges]
        leading = sum(Q(1, 8) * (2*len(left & right))**2
                      for left, right in product(two_marks, repeat=2))
        assert leading == expected
    assert incidence_histories([["a", "a", "b"], []]) == (2, 2, 4)
    examples()
    print("Incidence GT fixed risks and Poisson coefficients through degree 5 passed.")
