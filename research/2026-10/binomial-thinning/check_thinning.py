"""Check the coefficients used in the positive-count thinning identity."""
from fractions import Fraction
from math import comb


def check_probability(p, k, terms=30):
    # Coefficients of (1 - (1-p)z)^(-k), before multiplication by p**k.
    coefficient = Fraction(1)
    for h in range(terms):
        n = k + h
        marginal_term = Fraction(comb(n, k), n) * p**k * (1 - p)**h
        posterior_term = p**k * coefficient
        assert k * marginal_term == posterior_term
        assert coefficient == comb(k + h - 1, h) * (1 - p)**h
        coefficient *= Fraction(k + h, h + 1) * (1 - p)


if __name__ == "__main__":
    probabilities = [Fraction(1, 10), Fraction(1, 2), Fraction(3, 4), Fraction(1)]
    for probability in probabilities:
        for observed in range(1, 16):
            check_probability(probability, observed)
    print("Checked 1,800 exact coefficient identities across 60 parameter pairs.")
