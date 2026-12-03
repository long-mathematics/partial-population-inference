"""Exact deletion, bridge transforms and recovery for iid set-valued batches.

An occurrence is an iterable of hashable feature labels. Repeated labels in an
occurrence count once. Empty occurrences count towards the sample size.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod
from numbers import Integral, Rational


def _size(value, name):
    if isinstance(value, bool) or not isinstance(value, Integral) or value < 0:
        raise ValueError(f"{name} must be a nonnegative integer")
    return int(value)


def _probability(value):
    if not isinstance(value, Rational) or not 0 <= value <= 1:
        raise ValueError("supply a rational probability in [0, 1]")
    return Fraction(value)


def retained_type_law(multiplicities, retained):
    """Yield (type-count tuple, probability) for a fixed-size deletion."""
    counts = tuple(_size(m, "multiplicity") for m in multiplicities)
    k = _size(retained, "retained")
    n = sum(counts)
    if k > n:
        raise ValueError("retained exceeds the number of occurrences")
    denominator = comb(n, k)
    for kept in product(*(range(min(m, k) + 1) for m in counts)):
        if sum(kept) == k:
            ways = prod(comb(m, j) for m, j in zip(counts, kept))
            yield kept, Fraction(ways, denominator)


def bridge_pgf(record, interval_probabilities, marks):
    """Evaluate the joint *increment* PGF at one feature-weight map per interval.

    Unlisted weights equal one. Supply rational weights for an exact result.
    Marks apply jointly to all features of an occurrence.
    """
    probabilities = tuple(_probability(p) for p in interval_probabilities)
    marks = tuple(marks)
    if not probabilities or sum(probabilities) != 1 or len(marks) != len(probabilities):
        raise ValueError("one mark map per grid interval, with total probability one")
    value = Fraction(1)
    for batch, m in Counter(map(frozenset, record)).items():
        factor = sum(p * prod(weights.get(i, 1) for i in batch)
                     for p, weights in zip(probabilities, marks))
        value *= factor ** m
    return value


def cover_fraction(record, holdout):
    """Exact fraction of deletions that preserve the observed feature union.

    Inclusion-exclusion only uses histories with at most holdout occurrences.
    Run time is exponential in the number of distinct such histories in the
    worst case. Integer masks index *occurrences*, including repeated batches.
    """
    h = _size(holdout, "holdout")
    histories = {}
    n = 0
    for n, batch in enumerate(record, 1):
        bit = 1 << (n - 1)
        for feature in frozenset(batch):
            histories[feature] = histories.get(feature, 0) | bit
    if h > n:
        raise ValueError("holdout exceeds sample size")
    if h == n:
        return Fraction(not histories)
    edges = {edge for edge in histories.values() if edge.bit_count() <= h}

    # A singleton edge forces its one indexed batch to remain in training.
    forced = 0
    for edge in edges:
        if edge.bit_count() == 1:
            forced |= edge
    available = n - forced.bit_count()
    if h > available:
        return Fraction(0)

    # Histories on disjoint components impose independent counting constraints.
    # Join incident vertices using one representative index per edge.
    parents = list(range(n))

    def root(i):
        while parents[i] != i:
            parents[i] = parents[parents[i]]
            i = parents[i]
        return i

    remaining_edges = [e for e in edges if not e & forced]
    for edge in remaining_edges:
        anchor = root((edge & -edge).bit_length() - 1)
        bits = edge
        while bits:
            bit = bits & -bits
            parents[root(bit.bit_length() - 1)] = anchor
            bits -= bit
    components = {}
    for edge in remaining_edges:
        leader = root((edge & -edge).bit_length() - 1)
        components.setdefault(leader, []).append(edge)

    free = available
    ways = [1]
    for component in components.values():
        vertices = 0
        terms = {0: 1}
        for edge in component:
            vertices |= edge
            changes = Counter()
            for used, coefficient in terms.items():
                merged = used | edge
                if merged.bit_count() <= h:
                    changes[merged] -= coefficient
            for merged, change in changes.items():
                terms[merged] = terms.get(merged, 0) + change
                if not terms[merged]:
                    del terms[merged]
        size = vertices.bit_count()
        free -= size
        local = [0] * (min(h, size) + 1)
        for union_mask, coefficient in terms.items():
            used = union_mask.bit_count()
            for j in range(used, len(local)):
                local[j] += coefficient * comb(size - used, j - used)
        merged_ways = [0] * min(h + 1, len(ways) + len(local) - 1)
        for j, left in enumerate(ways):
            for k in range(min(len(local), len(merged_ways) - j)):
                merged_ways[j + k] += left * local[k]
        ways = merged_ways
    total = sum(w * comb(free, h - j) for j, w in enumerate(ways) if h - j <= free)
    return Fraction(total, comb(n, h))


def hit_upper_test(record, holdout, candidate, alpha):
    """Reject large candidate full-record hit probabilities using exact arithmetic.

    False includes equality on the critical boundary. Fix h and alpha before
    inspecting the data. Inverting the returned test gives a closed upper limit.
    """
    h = _size(holdout, "holdout")
    if h == 0:
        raise ValueError("a positive holdout is required")
    p, level = _probability(candidate), _probability(alpha)
    if not 0 < level < 1:
        raise ValueError("alpha must be in (0,1)")
    return (1 - p) ** h < level * cover_fraction(record, h)


def holdout_factor(record, holdout, attenuation):
    """Average a^L, L = number of validation batches with a training-unseen feature."""
    a = _probability(attenuation)
    batches = tuple(map(frozenset, record))
    n, h = len(batches), _size(holdout, "holdout")
    if h > n:
        raise ValueError("holdout exceeds sample size")
    if not a:
        return cover_fraction(batches, h)
    return sum(_split_factor(batches, hold, a) for hold in combinations(range(n), h)) / comb(n, h)


def _split_factor(batches, hold, a):
    indices = set(hold)
    seen = set()
    for j, batch in enumerate(batches):
        if j not in indices:
            seen.update(batch)
    return a ** sum(not batches[j] <= seen for j in hold)


def sampled_holdout_factor(record, holdout, attenuation, draws, rng):
    """Average a^L over uniform splits using rng.sample (e.g. random.Random).

    Prespecify the number of draws and choose splits independently of the
    record. This is directly calibrated at fixed n, also for one split.
    """
    a = _probability(attenuation)
    h, draws = _size(holdout, "holdout"), _size(draws, "draws")
    batches = tuple(map(frozenset, record))
    if h > len(batches) or not draws:
        raise ValueError("need a feasible holdout and at least one split")
    indices = range(len(batches))
    return sum(_split_factor(batches, rng.sample(indices, h), a)
               for _ in range(draws)) / draws


def novelty_size_feasible(marginals, probabilities):
    """Sharp feasibility of a size law on a finite target panel, in rationals.

    probabilities[s] is Pr(|batch intersect panel|=s); trailing zeros may be
    omitted to impose a size cap. Features outside the panel are unconstrained.
    """
    rates = sorted((_probability(p) for p in marginals), reverse=True)
    masses = tuple(_probability(p) for p in probabilities)
    if not masses or sum(masses) != 1:
        raise ValueError("size probabilities must sum to one")
    if sum(rates) != sum(s * p for s, p in enumerate(masses)):
        return False
    available = Fraction(1)
    capacity = Fraction(0)
    demand = Fraction(0)
    for k, rate in enumerate(rates, 1):
        if k <= len(masses):
            available -= masses[k - 1]
        capacity += available
        demand += rate
        if demand > capacity:
            return False
    return True
