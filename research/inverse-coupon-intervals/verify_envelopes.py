"""Finite regression check of the two stochastic envelopes. Uses integer path counts."""
from itertools import combinations_with_replacement


def tail_counts(weights, draws):
    counts = {0: 1}
    for _ in range(draws):
        updated = {}
        for mask, count in counts.items():
            for label, weight in enumerate(weights):
                dest = mask | (1 << label)
                updated[dest] = updated.get(dest, 0) + count * weight
        counts = updated
    return [sum(v for m, v in counts.items() if m.bit_count() >= k)
            for k in range(1, len(weights) + 1)]


def main():
    checks = 0
    for n, total, cap in [(3, 12, 8), (4, 12, 6)]:
        allowed = [w for w in combinations_with_replacement(range(1, cap + 1), n)
                   if sum(w) == total]
        concentrated = [1] * n
        spare = total - n
        for i in range(n):
            extra = min(spare, cap - 1)
            concentrated[i] += extra
            spare -= extra
        for draws in range(8):
            lo = tail_counts(concentrated, draws)
            hi = tail_counts([total // n] * n, draws)
            for weights in allowed:
                tails = tail_counts(weights, draws)
                assert all(a <= b <= c for a, b, c in zip(lo, tails, hi))
                checks += n
    print(f"{checks} finite occupancy tail comparisons passed")


if __name__ == "__main__":
    main()
