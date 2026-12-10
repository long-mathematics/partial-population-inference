"""Outward interval bounds for four profile-continuation constants.

The four-point Gauss rule is enclosed by a panelwise interval bound
for the normalized eighth derivative. The logarithmic origin and
infinite tails are excluded by elementary analytic estimates.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import mpmath as mp


ORDER = 8
DIGITS = 35
LOW_EXP = 52
HIGH = 8
DYADIC_SPLIT = 16
MAX_WIDTH_DEN = 32
BOUNDS = {
    '2.5': ('130.004213', '130.004215'),
    '3': ('86.614861', '86.614863'),
    '4': ('152.421090', '152.421093'),
    '6': ('735.124058', '735.124061'),
}


class Jet:
    """Taylor coefficients f^(k)/k! at an arbitrary point of a panel."""

    def __init__(self, coefficients):
        self.c = coefficients

    @classmethod
    def variable(cls, interval):
        return cls([interval, mp.iv.mpf(1)] + [mp.iv.mpf(0)] * (ORDER - 1))

    def __add__(self, other):
        if isinstance(other, Jet):
            return Jet([x + y for x, y in zip(self.c, other.c)])
        return Jet([self.c[0] + other] + self.c[1:])

    __radd__ = __add__

    def __neg__(self):
        return Jet([-x for x in self.c])

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, Jet):
            return Jet([sum(self.c[j] * other.c[k-j] for j in range(k+1))
                        for k in range(ORDER+1)])
        return Jet([x * other for x in self.c])

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not isinstance(other, Jet):
            return Jet([x / other for x in self.c])
        if not bool(other.c[0].a > 0):
            raise ArithmeticError('division on a nonpositive interval')
        z = []
        for k in range(ORDER+1):
            z.append((self.c[k] - sum(other.c[j]*z[k-j] for j in range(1,k+1)))
                     / other.c[0])
        return Jet(z)

    def exp(self):
        z = [mp.iv.exp(self.c[0])]
        for k in range(1, ORDER+1):
            z.append(sum(j*self.c[j]*z[k-j] for j in range(1,k+1))/k)
        return Jet(z)

    def sqrt(self):
        if not bool(self.c[0].a > 0):
            raise ArithmeticError('nonpositive square-root argument')
        z = [mp.iv.sqrt(self.c[0])]
        for k in range(1, ORDER+1):
            z.append((self.c[k] - sum(z[j]*z[k-j] for j in range(1,k)))
                     / (2*z[0]))
        return Jet(z)

    def log(self):
        if not bool(self.c[0].a > 0):
            raise ArithmeticError('nonpositive logarithm argument')
        z = [mp.iv.log(self.c[0])]
        for k in range(1, ORDER+1):
            z.append((k*self.c[k] - sum(j*z[j]*self.c[k-j] for j in range(1,k)))
                     / (k*self.c[0]))
        return Jet(z)


def _integrand(y, sine, cosine):
    iv = mp.iv
    is_jet = isinstance(y, Jet)
    exp = Jet.exp if is_jet else iv.exp
    sqrt = Jet.sqrt if is_jet else iv.sqrt
    log = Jet.log if is_jet else iv.log
    two_pi = 2*iv.pi
    u = exp(y*(-two_pi))
    p0 = u*(2*sine)/(u*u-u*(2*cosine)+1)
    p1 = u*(2*sine)/(u*u+u*(2*cosine)+1)
    z = sqrt(y*y+iv.mpf(1)/4)
    v = exp(z*(-two_pi))
    shifted = v*(2*sine)/(v*v-v*(2*cosine)+1)
    a = y*4*shifted/z
    b = p1*2
    return ((a+b)*log(a+b) - a*log(a) - b*log(b)
            - (p0*6+p1*2)*log(y))


def _nodes():
    iv = mp.iv
    for sign in (-1, 1):
        node = iv.sqrt((3 + sign*2*iv.sqrt(iv.mpf(6)/5))/7)
        weight = (18-sign*iv.sqrt(30))/36
        yield -node, weight
        yield node, weight


def _panels():
    iv = mp.iv
    for exponent in range(-LOW_EXP, 3):
        start = iv.mpf(2)**exponent
        count = max(DYADIC_SPLIT, MAX_WIDTH_DEN*(2**exponent) if exponent >= 0 else 0)
        width = start/count
        for k in range(count):
            yield start+k*width, start+(k+1)*width


def _row(s_text):
    iv = mp.iv
    s = iv.mpf(s_text)
    beta = 2/s
    alpha = 1-beta
    angle = 2*iv.pi/s
    sine, cosine = iv.sin(angle), iv.cos(angle)
    if not bool(abs(cosine).b < iv.mpf(7)/8):
        raise ArithmeticError('outside the common origin bound')
    nodes = tuple(_nodes())
    quadrature = iv.mpf(0)
    error = iv.mpf(0)
    panel_count = 0
    for left, right in _panels():
        width, center = right-left, (right+left)/2
        panel = Jet.variable(iv.mpf([left.a, right.b]))
        jet = _integrand(panel, sine, cosine)
        error += abs(jet.c[ORDER]).b * width**9 / 44100
        total = sum(w*_integrand(center+z*width/2, sine, cosine)
                    for z, w in nodes)
        quadrature += total*width/2
        panel_count += 1
    lower = iv.mpf(2)**(-LOW_EXP)
    upper = iv.mpf(HIGH)
    p = 2*iv.pi
    origin = 64*lower*(1-iv.log(lower)) + 48*iv.log(2)*lower
    tail = iv.exp(-p*upper)*(32*(upper/p+1/(p*p))+24*iv.log(2)/p)
    log_central = (-iv.log(iv.pi)-beta*iv.log(2)-2*iv.log(sine/iv.pi)
                   +alpha*iv.log(alpha)-(1+alpha)*iv.log(1+alpha)
                   +2*alpha*iv.log(2)+quadrature)
    radius = error + origin + tail
    result = iv.exp(log_central + iv.mpf([-radius.b, radius.b]))
    lo, hi = BOUNDS[s_text]
    if not (bool(result.a > iv.mpf(lo)) and bool(result.b < iv.mpf(hi))):
        raise ArithmeticError(f's={s_text}: {result} not inside ({lo},{hi}), '
                              f'quadrature error {error}, origin {origin}, tail {tail}')
    return {'s': s_text, 'panels': panel_count,
            'central_integral': str(quadrature), 'gauss_error_bound': str(error),
            'origin_bound': str(origin), 'tail_bound': str(tail),
            'profile_constant_enclosure': str(result),
            'certified_rational_interval': [lo, hi]}


def run():
    previous = mp.iv.dps
    try:
        mp.iv.dps = DIGITS
        return {'method': 'four-node Gauss-Legendre with interval eighth derivative and analytic tails',
                'precision_decimal_digits': DIGITS,
                'range': [f'2^-{LOW_EXP}', HIGH],
                'panels_per_dyadic_octave': DYADIC_SPLIT,
                'maximum_panel_width': f'1/{MAX_WIDTH_DEN}',
                'rows': [_row(s) for s in BOUNDS]}
    finally:
        mp.iv.dps = previous


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='write the complete JSON certificate')
    parser.add_argument('--check', action='store_true', help='print a short verification summary')
    args = parser.parse_args()
    report = run()
    if args.output is not None:
        args.output.write_text(json.dumps(report, indent=2)+'\n')
    if args.check:
        for row in report['rows']:
            lo, hi = row['certified_rational_interval']
            print(f"s={row['s']} profile constant in ({lo}, {hi}), "
                  f"{row['panels']} panels passed")
    else:
        print(json.dumps(report, indent=2))
