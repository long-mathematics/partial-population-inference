"""Exact labelled-subset checks and reproduction of the trout sensitivity intervals."""
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod


def tilted_weights(N, a, b, odds):
    """Unnormalized Fisher noncentral hypergeometric weights with integer scaling."""
    odds = Fraction(odds)
    m = min(a, b)
    return [comb(a, j) * comb(N - a, b - j)
            * odds.numerator ** j * odds.denominator ** (m - j)
            for j in range(m + 1)]


def tail(weights, k):
    return Fraction(sum(weights[k:]), sum(weights))


def check_small_populations():
    count = 0
    for N in range(2, 7):
        for a, b in product(range(1, N + 1), repeat=2):
            subsets = [(s, sum(i < a for i in s)) for s in combinations(range(N), b)]
            lo = tilted_weights(N, a, b, Fraction(1, 3))
            hi = tilted_weights(N, a, b, 3)
            for odds in [(1,) * a + (3,) * (N-a), (3,) * a + (1,) * (N-a),
                         tuple(i % 3 + 1 for i in range(N))]:
                weights = [0] * (min(a, b) + 1)
                for s, j in subsets:
                    weights[j] += prod(odds[i] for i in s)
                for k in range(len(weights)):
                    observed = tail(weights, k)
                    assert tail(lo, k) <= observed <= tail(hi, k)
                    if odds == (1,) * a + (3,) * (N-a):
                        assert observed == tail(lo, k)
                    if odds == (3,) * a + (1,) * (N-a):
                        assert observed == tail(hi, k)
                    count += 1
            central = tilted_weights(N, a, b, 1)
            mean = Fraction(a * b, N)
            second = mean + Fraction(a * (a-1) * b * (b-1), N * (N-1))
            assert mean ** 2 / second <= tail(central, 1) <= min(1, mean)
    return count


def trout_interval(ratio):
    a, b, observed = 109, 177, 57
    included = []
    for N in range(a + b - observed, 10000):
        high = tilted_weights(N, a, b, ratio)
        if tail(high, observed) <= Fraction(1, 40):
            # The upper tail is nonincreasing in N for fixed odds.
            break
        low = tilted_weights(N, a, b, Fraction(1, ratio))
        if 1 - tail(low, observed + 1) > Fraction(1, 40):
            included.append(N)
    else:
        raise AssertionError("Upper endpoint unverified")
    assert included == list(range(included[0], included[-1] + 1))
    return included[0], included[-1]


if __name__ == "__main__":
    print("Exact conditional tail checks:", check_small_populations())
    for ratio, endpoints in [(1, (295, 403)), (2, (260, 573))]:
        assert trout_interval(ratio) == endpoints
        print("Trout interval at odds ratio", ratio, endpoints)
