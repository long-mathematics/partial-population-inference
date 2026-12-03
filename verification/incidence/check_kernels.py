"""Independent, exact finite experiments for the incidence companion."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, prod
from random import Random

from partial_population.incidence import (
    bridge_pgf, cover_fraction, hit_upper_test, holdout_factor,
    novelty_size_feasible, retained_type_law, sampled_holdout_factor,
)


def subsets(n, size):
    return combinations(range(n), size)


def union(record):
    return set().union(*record)


def deletion_and_clocks():
    records = [
        ((),), ((1, 2), (1, 3), (2, 3), (1, 2), ()),
        ((1, 2), (3,)), ((1, 3), (2,)), (),
    ]
    for record in records:
        record = tuple(map(frozenset, record))
        n = len(record)
        table = Counter(record)
        for k in range(n + 1):
            direct = Counter()
            coverage = 0
            factor = F(0)
            for indexes in subsets(n, k):
                kept = [record[i] for i in indexes]
                direct[tuple(kept.count(c) for c in table)] += F(1, comb(n, k))
                missed = sum(not b <= union(kept) for b in record)
                coverage += missed == 0
                factor += F(1, 3) ** missed
            assert direct == dict(retained_type_law(table.values(), k))
            assert cover_fraction(record, n-k) == F(coverage, comb(n, k))
            assert holdout_factor(record, n-k, F(1,3)) == factor / comb(n,k)
        p = (F(1,5), F(1,3), F(7,15))
        marks = ({1: 2, 2: F(1,2)}, {2: 3, 3: 2}, {})
        direct = sum(prod(p[a] * prod(marks[a].get(i, 1) for i in b)
                          for b, a in zip(record, assignment))
                     for assignment in product(range(3), repeat=n))
        assert direct == bridge_pgf(record, p, marks)
        assert bridge_pgf(record, p, (marks[0],marks[0],{})) == bridge_pgf(
            record, (sum(p[:2]),p[2]), (marks[0],{}))
        for u, v in ((1,1), (1,2), (2,1), (2,2)):
            moments = [F(0), F(0), F(0)]
            for assignment in product(range(3), repeat=n):
                weight = prod(p[a] for a in assignment)
                x = sum(1 in b and a<u for b,a in zip(record,assignment))
                y = sum(2 in b and a<v for b,a in zip(record,assignment))
                for j, value in enumerate((x,y,x*y)):
                    moments[j] += weight * value
            shared = sum({1,2} <= b for b in record)
            assert moments[2]-moments[0]*moments[1] == shared*(
                sum(p[:min(u,v)])-sum(p[:u])*sum(p[:v]))
    assert bridge_pgf(records[2], (F(1,2),F(1,2)), ({1:2,2:3},{})) != bridge_pgf(
        records[3], (F(1,2),F(1,2)), ({1:2,2:3},{}))


def component_deletions():
    # Two disconnected components, a forced singleton, a redundant history
    # containing the forced batch, and two unconstrained empty occurrences.
    records = [[{1, 2}, {2, 3}, {1, 3}, {4}, {4}, {5, 6}, {6}, set(), set()]]
    rng = Random(725)
    for _ in range(40):
        records.append([{i for i in range(6) if rng.randrange(3) == 0}
                        for _ in range(7)])
    for record in records:
        seen = union(record)
        n = len(record)
        for h in range(n+1):
            valid = sum(union(record[i] for i in kept) == seen
                        for kept in combinations(range(n), n-h))
            assert cover_fraction(record, h) == F(valid, comb(n,h))
    example = records[0]
    for a in (F(0), F(1,3), F(1)):
        direct = F(0)
        rng = Random(219)
        for _ in range(12):
            held = set(rng.sample(range(len(example)), 3))
            past = union(b for j,b in enumerate(example) if j not in held)
            direct += a ** sum(bool(example[j]-past) for j in held)
        assert sampled_holdout_factor(example,3,a,12,Random(219)) == direct / 12


def words(law, n):
    for word in product(law, repeat=n):
        yield word, prod(law[b] for b in word)


def raw_score(record):
    # A nonlinear joint score; sensitive to batch overlap.
    return 1 + len(union(record)) ** 2


def random_experiments():
    for weights in ((1, 1, 2, 2), (2, 3, 1, 1)):
        law = dict(zip(map(frozenset, ((),(1,2),(2,3),(3,))),
                       (F(w,sum(weights)) for w in weights)))
        rates = {i: sum(p for b,p in law.items() if i in b) for i in (1,2,3)}
        means = [sum(p*raw_score(w) for w,p in words(law,k)) for k in range(6)]
        effort = F(3,2)
        # Poisson score vanishes above 5, and includes exp(effort)/Z below it.
        # The common transcendental factors thus cancel exactly in both designs.
        weights_k = [effort**k/factorial(k) for k in range(6)]
        normalizer = sum(w*v for w,v in zip(weights_k,means))
        for n in range(1,5):
            mean_deleted = [F(0)]*(n+1)
            joint_e = Counter()
            f1 = F(0)
            for record, mass in words(law,n):
                seen = union(record)
                hit = sum(p for b,p in law.items() if b-seen)
                counts = Counter(i for b in record for i in b)
                f1 += mass*sum(v==1 for v in counts.values())
                for k in range(n+1):
                    scores = (raw_score(tuple(record[i] for i in s)) for s in subsets(n,k))
                    mean_deleted[k] += mass * F(sum(scores),comb(n,k))
                for h in range(1,n+1):
                    for a in (0,F(1,3)):
                        denom = (1-(1-a)*hit)**h
                        val = holdout_factor(record,h,a)
                        assert denom or not val
                        joint_e[h,a] += mass*val/denom if denom else 0
                    assert hit_upper_test(record,h,hit,F(1,5)) == (
                        (1-hit)**h < F(1,5)*cover_fraction(record,h))
            assert all(v<=1 for v in joint_e.values())
            assert mean_deleted == means[:n+1]
            assert sum(w*m for w,m in zip(weights_k,mean_deleted))/normalizer < 1
            assert f1/n == sum(p*(1-p)**(n-1) for p in rates.values())


def integer_recovery():
    # All tables of 3 equally likely indexed batches on four features. In the
    # scaled flow formulation integral capacities guarantee the converse here.
    d, denominator = 4, 3
    types = list(range(1 << d))
    possible = set()
    for records in combinations_with_replacement(types,denominator):
        rates = tuple(sorted((sum(bool(b & (1<<i)) for b in records)
                              for i in range(d)), reverse=True))
        sizes = tuple(sum(b.bit_count()==s for b in records) for s in range(d+1))
        possible.add((rates,sizes))
    for entries in combinations_with_replacement(range(denominator+1),d):
        rates = entries[::-1]
        for sizes_idx in combinations_with_replacement(range(d+1),denominator):
            sizes = tuple(sizes_idx.count(s) for s in range(d+1))
            result = novelty_size_feasible([F(r,denominator) for r in rates],
                                          [F(s,denominator) for s in sizes])
            assert result == ((rates,sizes) in possible)


if __name__ == "__main__":
    deletion_and_clocks()
    component_deletions()
    random_experiments()
    integer_recovery()
    print("Exact indexed deletion, nested clocks, transfer, hit calibration, shift and size-law checks passed.")
