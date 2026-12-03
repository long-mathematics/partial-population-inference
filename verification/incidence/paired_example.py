"""Paired, reproducible Poisson surveys. Target: realized unseen incidence mass."""

import json
from collections import Counter
from fractions import Fraction
from math import sqrt
from pathlib import Path
from statistics import mean, stdev
import sys

from numpy.random import default_rng
from partial_population.incidence_risk import (
    OPTIMAL_COUNT_COEFFICIENT, count_corrected_gt, finite_poisson_gt_risk,
    incidence_histories,
)


def run(repetitions=2000, seed=10427):
    rng = default_rng(seed)
    models = {
        "disjoint pairs": [(2*j, 2*j+1) for j in range(12)],
        "cycle edges": [(j, (j+1) % 12) for j in range(12)],
        "fixed pair": [(0,1)],
    }
    rows = []
    for name, types in models.items():
        law = {frozenset(c): Fraction(1,len(types)) for c in types}
        rates = Counter()
        for batch, probability in law.items():
            for label in batch:
                rates[label] += float(probability)
        raw_loss, corrected_loss, differences = [], [], []
        for _ in range(repetitions):
            n = int(rng.poisson(10))
            record = [types[j] for j in rng.integers(len(types),size=n)]
            _, singletons, _ = incidence_histories(record)
            observed = set().union(*record)
            truth = sum(p for i,p in rates.items() if i not in observed)
            raw_loss.append((singletons/10 - truth)**2)
            corrected_loss.append((count_corrected_gt(singletons,n,10,2) - truth)**2)
            differences.append(corrected_loss[-1]-raw_loss[-1])
        rows.append(dict(model=name, canonical_mse=round(mean(raw_loss),6),
                         corrected_mse=round(mean(corrected_loss),6),
                         paired_difference_se=round(stdev(differences)/sqrt(repetitions),6),
                         canonical_exact=round(finite_poisson_gt_risk(law,10,2),6),
                         corrected_exact=round(finite_poisson_gt_risk(
                             law,10,2,OPTIMAL_COUNT_COEFFICIENT),6)))
    return dict(seed=seed,replicates_per_law=repetitions,effort=10,batch_cap=2,results=rows)


if __name__ == "__main__":
    result = run()
    if sys.argv[1:] == ["--check"]:
        expected = json.loads(Path(__file__).with_name("paired_example.json").read_text())
        assert result == expected
        print("Paired simulation replayed for all three batch laws.")
    else:
        print(json.dumps(result,indent=2))
