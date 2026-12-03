"""Finite-sample confidence bounds for realized unseen incidence in iid batches.

The known batch cap must bound every possible batch. Counts are the positive
species marginal counts from the same fixed record. Endpoints are Fractions.
Effort and tilt must be fixed independently of the record. Decimal strings or
Fractions give exact decimal or rational inputs. Floats denote their exact
binary values. See research/incidence_normalizer_review.md for the proof.
"""
from collections import Counter
from fractions import Fraction
from math import isqrt
from numbers import Integral


def _natural(value, name):
    if not isinstance(value, Integral) or isinstance(value, bool) or value < 0:
        raise ValueError(f"{name} must be a nonnegative integer")
    return int(value)


def _positive(value, name):
    try:
        result = Fraction(value)
    except (TypeError, ValueError, OverflowError, ZeroDivisionError) as error:
        raise ValueError(f"{name} must be a positive rational number") from error
    if result <= 0:
        raise ValueError(f"{name} must be a positive rational number")
    return result


def _scalar_deletion(frequencies, size, effort):
    """Return conditional mean of retained singletons and deletion of one event."""
    # ratio = sum_{k<=j} effort^k/k! divided by effort^j/j!
    ratio = Fraction(1)
    for j in range(1, size + 1):
        ratio = 1 + j * ratio / effort
    lost = 1 - effort * (1 - 1 / ratio) / size
    avoid_previous, avoid = Fraction(1), lost
    singletons = Fraction(0)
    for count in range(1, max(frequencies, default=0) + 1):
        singletons += frequencies[count] * count * (avoid_previous - avoid)
        if count < size:
            numerator = (size - effort - 2 * count) * avoid + count * avoid_previous
            avoid_previous, avoid = avoid, numerator / (size - count)
    return singletons, lost


def _log_upper(value):
    """Bound log(value), value >= 1, by (7/10) ceil(log2(value))."""
    numerator, denominator = value.as_integer_ratio()
    exponent = max(0, numerator.bit_length() - denominator.bit_length())
    if numerator > (denominator << exponent):
        exponent += 1
    return Fraction(7 * exponent, 10)


def unseen_incidence_interval(counts, sample_size, batch_cap, alpha=Fraction(1, 20),
                              *, effort=None, tilt=None):
    """Return exact rational lower and upper bounds at confidence 1-alpha.

    The target is the conditional mean number of previously unseen species in
    one further iid batch. Coverage is over records of fixed sample_size, for
    arbitrary laws with |batch| <= batch_cap, including laws on countable sets.
    Nontrivial designs use 0 < effort <= sample_size and 0 < tilt <= 1/2.
    The defaults use only design information. Counts may be an iterable.
    Runtime is O(sample_size + number of observed species) rational operations.
    Integer bit lengths and operation costs increase with effort precision and
    sample size. This implementation trades speed for certified endpoints.
    """
    size = _natural(sample_size, "sample_size")
    cap = _natural(batch_cap, "batch_cap")
    alpha = _positive(alpha, "alpha")
    if alpha >= 1:
        raise ValueError("alpha must be less than one")
    frequencies = Counter()
    total = 0
    for count in counts:
        count = _natural(count, "count")
        if not 1 <= count <= size:
            raise ValueError("observed counts must lie between one and sample_size")
        total += count
        frequencies[count] += 1
    if total > size * cap:
        raise ValueError("observed incidence exceeds the design cap")
    if tilt is not None:
        tilt = _positive(tilt, "tilt")
        if tilt > Fraction(1, 2):
            raise ValueError("tilt must be at most one half")
    if effort is not None:
        effort = _positive(effort, "effort")
        if effort > size:
            raise ValueError("effort must be at most sample_size")
    if size == 0 or cap == 0:
        return Fraction(0), Fraction(cap)
    if effort is None:
        effort = Fraction(max(1, size - isqrt(size)))
    singletons, lost = _scalar_deletion(frequencies, size, effort)

    # The omitted Poisson tail is charged using one-sided Chebyshev (Cantelli).
    gap = size + 1 - effort
    mass_lower = gap ** 2 / (gap ** 2 + effort)
    log_penalty = _log_upper(2 / (alpha * mass_lower))
    if tilt is None:
        reciprocal_squared = 3 * effort / (5 * log_penalty)
        denominator = isqrt(reciprocal_squared.numerator // reciprocal_squared.denominator)
        if denominator ** 2 < reciprocal_squared:
            denominator += 1
        tilt = Fraction(1, max(2, denominator))
    common = log_penalty / (tilt * effort)
    upper_radius = cap * (tilt / 2 + common)
    lower_radius = cap * (3 * tilt / 5 + common)
    center = singletons / effort
    lower = (center - lower_radius - cap * lost) / (1 - lost)
    return max(Fraction(0), lower), min(Fraction(cap), center + upper_radius)
