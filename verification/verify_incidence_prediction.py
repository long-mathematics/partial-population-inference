"""Exact finite audits for research/incidence_prediction_review.md, standard library."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, inf, prod


def subsets(values):
    for size in range(len(values) + 1):
        yield from combinations(values, size)


def members(batches):
    return frozenset().union(*batches)


def coordinates(m):
    return [(h, r) for h in range(1, m + 1) for r in range(1, h + 1)]


def profile(block, excluded, coords):
    """Direct prefix discovery count from a fully observed complement."""
    result = []
    for h, r in coords:
        counts = Counter(f for batch in block[:h] for f in batch if f not in excluded)
        result.append(sum(c >= r for c in counts.values()))
    return tuple(result)


def future_profiles(cap, m):
    """Generate feasible profiles by the increment constraints alone."""
    def extend(rows):
        if len(rows) == m + 1:
            yield tuple(x for row in rows for x in row)
            return
        previous = (*rows[-1], 0)
        limits = [cap, *(a-b for a, b in zip(previous, previous[1:]))]
        for increments in product(*(range(k + 1) for k in limits)):
            if sum(increments) <= cap:
                row = tuple(a + b for a, b in zip(previous, increments))
                yield from extend([*rows, row])

    yield from extend([()])


def projection_costs(blocks, pilot, coords):
    """Dynamic-programming cost to leave each possible residual profile."""
    tables = []
    for i, block in enumerate(blocks):
        outside = pilot.union(*(members(b) for j, b in enumerate(blocks) if j != i))
        private = members(block) - outside
        costs = {(0,) * len(coords): 0}
        for label in private:
            signature = tuple(int(sum(label in row for row in block[:h]) >= r)
                              for h, r in coords)
            updated = {}
            for key, cost in costs.items():
                keep = tuple(a + b for a, b in zip(key, signature))
                updated[keep] = min(updated.get(keep, inf), cost)
                updated[key] = min(updated.get(key, inf), cost + 1)
            costs = updated
        tables.append(costs)
    return tables


def projected_rank(candidate, score, tables, budget):
    costs = [min((cost for residual, cost in table.items()
                  if score(residual) >= score(candidate)), default=inf)
             for table in tables]
    favorable = 1
    for cost in sorted(costs):
        if cost > budget:
            break
        budget -= cost
        favorable += 1
    return Fraction(favorable, len(tables) + 1)


def verify_ranks():
    count = 0
    # Every future completion up to renaming new labels. Repeated, common,
    # exclusively held, pilot-covered, and empty historical batches occur.
    examples = [
        ((), [((), ()), ((), ())]),
        ((), [((1, 2), (2,)), ((3, 4), (3, 4))]),
        ((1,), [((1, 2), (2, 3)), ((4,), (3, 5)), ((6,), (1, 6))]),
        ((), [((1, 2),), ((3, 4),), ((1,),), ((),)]),
    ]
    cap = 2
    scores = [lambda z: sum(z), lambda z: -sum(z),
              lambda z: abs(2 * z[0] - z[-1] - 1)]
    for pilot_data, history in examples:
        pilot = frozenset(pilot_data)
        blocks = [tuple(frozenset(row) for row in block) for block in history]
        m = len(blocks[0])
        coords = coordinates(m)
        old = pilot.union(*(members(b) for b in blocks))
        alphabet = sorted(old) + list(range(-m*cap, 0))
        marks = [frozenset(row) for k in range(cap + 1) for row in combinations(alphabet, k)]
        targets = [coords, *[[(m, r)] for r in range(1, m+1)]]
        for queries in targets:
            tables = projection_costs(blocks, pilot, queries)
            expected = [defaultdict(Fraction) for _ in scores]
            for future in product(marks, repeat=m):
                full = [*blocks, future]
                profiles = [profile(block, pilot.union(
                    *(members(other) for j, other in enumerate(full) if i != j)), queries)
                            for i, block in enumerate(full)]
                y = profiles[-1]
                for score, max_ranks in zip(scores, expected):
                    rank = Fraction(sum(score(v) >= score(y) for v in profiles), len(full))
                    max_ranks[y] = max(max_ranks[y], rank)
            if queries == coords:
                assert set(expected[0]) == set(future_profiles(cap, m))
            else:
                r = queries[0][1]
                assert {v[0] for v in expected[0]} == set(range(m*cap//r + 1))
            for score, max_ranks in zip(scores, expected):
                for y, rank in max_ranks.items():
                    spend = sum(y[-m:]) if queries == coords else queries[0][1] * y[0]
                    assert projected_rank(y, score, tables, m*cap-spend) == rank
                    count += 1
    return count


def inclusion_exclusion(record, h):
    histories = {frozenset(i for i, row in enumerate(record) if label in row)
                 for label in members(record)}
    histories = [s for s in histories if len(s) <= h and not any(t < s for t in histories)]
    total = 0
    for sub in subsets(histories):
        depth = len(members(sub))
        if depth <= h:
            total += (-1)**len(sub) * comb(len(record)-depth, h-depth)
    return Fraction(total, comb(len(record), h))


def verify_graph_reduction():
    """Complete and complete bipartite cubic graphs have known size counts."""
    cases = [
        (4, list(combinations(range(4), 2)), [1, 4, 0, 0, 0]),
        (6, [(i, j) for i in range(3) for j in range(3, 6)], [1, 6, 6, 2, 0, 0, 0]),
    ]
    checks = 0
    for n, edges, coefficients in cases:
        record = [frozenset(e for e in edges if i in e) for i in range(n)]
        assert all(len(batch) == 3 for batch in record)
        for h, expected in enumerate(coefficients):
            assert inclusion_exclusion(record, h) * comb(n, h) == expected
            checks += 1
    return checks


def verify_holdout(law):
    n, checks = 4, 0
    stakes = [Fraction(0), Fraction(1, 3), Fraction(2, 3)]
    expectations = Counter()
    for record in product(law, repeat=n):
        weight = prod(law[mark] for mark in record)
        p = sum(v for batch, v in law.items() if batch - members(record))
        for h in range(1, n+1):
            losses = []
            for held in combinations(range(n), h):
                seen = members([batch for j, batch in enumerate(record) if j not in held])
                losses.append(sum(bool(record[j] - seen) for j in held))
            assert Fraction(losses.count(0), len(losses)) == inclusion_exclusion(record, h)
            checks += 1
            for a in stakes:
                denominator = (1-(1-a)*p)**h
                score = sum(a**loss for loss in losses) / (len(losses)*denominator)
                expectations[h, a] += weight * score
    assert all(v <= 1 for v in expectations.values())
    return checks+len(expectations)


def verify_stopped(law):
    """Exhaust a tree using exact conditional means, adaptive stakes and stopping."""
    def means(seen):
        hit = sum(v for batch, v in law.items() if batch - seen)
        incidence = sum(v * Fraction(len(batch - seen), 2) for batch, v in law.items())
        return hit, incidence

    checks = 0
    alpha = Fraction(1, 3)

    def recurse(record, seen, capital, factors, stopped):
        nonlocal checks
        before = means(seen)
        a = Fraction(1, 2 + len(seen))  # predictable
        capital_at_current_mean = tuple(
            prod((1 - (1 - b)*values[k]) / (1 - (1 - b)*before[k])
                 for b, values in factors) for k in range(2))
        conditional_capital = [0, 0]
        conditional_observed = [0, 0]
        crossing_mass = 0
        for mark, prob in law.items():
            new = mark-seen
            z = (bool(new), Fraction(len(new), 2))
            after = means(seen | mark)
            next_capital = tuple(c * (1-(1-a)*v) / (1-(1-a)*mu)
                                 for c, v, mu in zip(capital, z, before))
            next_factors = [*factors, (a, z)]
            observed = tuple(prod((1-(1-b)*values[k]) / (1-(1-b)*after[k])
                                  for b, values in next_factors) for k in range(2))
            assert all(e <= c for e, c in zip(observed, next_capital))
            conditional_observed = [old + prob*val for old, val in
                                    zip(conditional_observed, observed)]
            crossed = stopped or sum(observed) / 2 >= 1/alpha
            conditional_capital = [old+prob*val for old, val in
                                   zip(conditional_capital, next_capital)]
            if len(record) == 3:
                crossing_mass += prob * crossed
            else:
                crossing_mass += prob * recurse((*record, mark), seen | mark, next_capital,
                                                next_factors, crossed)
            checks += 1
        assert tuple(conditional_capital) == capital
        assert all(v <= c for v, c in zip(conditional_observed, capital_at_current_mean))
        return crossing_mass

    assert recurse((), frozenset(), (1, 1), [], False) <= alpha
    return checks


def survey_coefficients(law, t, s, degree, threshold):
    """Two unnormalized coefficient tables from independently marked iid records.

    Multiply both Poisson expectations by exp((t+s)*x), then compare
    coefficients of x**degree. Each split of the ordered record has a past
    and a future with separate Poisson counts.
    """
    estimator, target = Counter(), Counter()
    labels = members(law)
    for record in product(law, repeat=degree):
        word_mass = prod(law[batch] for batch in record)
        for k in range(degree + 1):
            ell = degree - k
            weight = word_mass * t**k * s**ell / (factorial(k) * factorial(ell))
            past = Counter(label for batch in record[:k] for label in batch)
            future = Counter(label for batch in record[k:] for label in batch)
            for label in labels:
                j = past[label]
                if j >= threshold:
                    signed = (-1)**(j-threshold) * comb(j-1, threshold-1) * (s/t)**j
                    estimator[label] += weight * signed
                if j == 0 and future[label] >= threshold:
                    target[label] += weight
    return estimator, target


def verify_multisurvey():
    # The two designs overlap differently. Some labels are specific to one design.
    surveys = [
        ({frozenset({1, 2}): Fraction(2, 7), frozenset({2, 3}): Fraction(1, 7),
          frozenset(): Fraction(4, 7)}, Fraction(2, 3), Fraction(5, 4)),
        ({frozenset({1, 3}): Fraction(1, 3), frozenset({3, 4}): Fraction(1, 2),
          frozenset({2}): Fraction(1, 6)}, Fraction(7, 5), Fraction(2, 5)),
    ]
    tables = [{(k, r): survey_coefficients(law, t, s, k, r)
               for k in range(6) for r in (1, 2, 3)} for law, t, s in surveys]
    checks = 0
    # Bivariate Taylor coefficients for the same-label product across designs;
    # full direct future incidences supply the target side of each identity.
    for (k, r), (l, v) in product(tables[0], tables[1]):
        estimate_a, truth_a = tables[0][k, r]
        estimate_b, truth_b = tables[1][l, v]
        estimate = sum(value * estimate_b[label] for label, value in estimate_a.items())
        truth = sum(value * truth_b[label] for label, value in truth_a.items())
        assert estimate == truth
        checks += 1
    return checks


if __name__ == "__main__":
    laws = [
        {frozenset(): Fraction(1, 6), frozenset({1}): Fraction(1, 3),
         frozenset({1, 2}): Fraction(1, 2)},
        {frozenset({1, 2}): Fraction(2, 7), frozenset({2, 3}): Fraction(1, 7),
         frozenset({1, 3}): Fraction(4, 7)},
    ]
    print("Exact rank projections against future completions:", verify_ranks())
    print("Exact union probabilities and holdout calibrations:", sum(verify_holdout(q) for q in laws))
    print("Sequential oracle and observed scores on tree edges:", sum(verify_stopped(q) for q in laws))
    print("Two-survey, two-threshold bivariate Poisson coefficients:", verify_multisurvey())
    print("Cubic independent-set coefficients:", verify_graph_reduction())
