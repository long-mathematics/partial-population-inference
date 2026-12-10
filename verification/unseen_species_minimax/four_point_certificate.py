"""Interval certificates for the four-point Gaussian Bayes lower ratios.

The two-dimensional grid uses Poisson summation with analytic decay in a
complex tube. A Gaussian-mixture tail bound controls the omitted grid.
The certificate concerns the displayed priors and the Gaussian ratios.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import mpmath as mp


# Each decimal input is an exact terminating rational number.
CASES = (
    ('2.5', '0.9', '2.875', '0.75', '0.883306870', '0.883306871'),
    ('3', '0.82', '2.5', '0.81', '0.906318200', '0.906318201'),
    ('4', '0.77', '2.31', '0.93', '0.942838643', '0.942838644'),
    ('6', '0.645', '2.78', '0.9985', '0.979685229', '0.979685230'),
)
DENOMINATOR = 16
BOX = 12
DIGITS = 30


def sinh_iv(t):
    et = mp.iv.exp(t)
    return (et-1/et)/2


def gaussian_density(x):
    iv = mp.iv
    return iv.exp(-x*x/2)/iv.sqrt(2*iv.pi)


def error_bounds():
    """Unscaled integral errors before the affine normalization."""
    iv = mp.iv
    h = iv.mpf(1)/DENOMINATOR
    d = iv.mpf(3)/10
    if not bool(iv.exp(d*d)/(1-9*d*d) < 6):
        raise ArithmeticError('complex contour multiplier bound failed')
    r = iv.exp(-2*iv.pi*d/h)
    fourier = 216*r/(1-r)**2
    z = iv.mpf(BOX-3)
    one_tail = 2*gaussian_density(z)/z
    one_mass = 1+2*h/iv.sqrt(2*iv.pi)
    omitted = 18*one_tail*one_mass
    return fourier, omitted


def check_case(case, fourier, omitted):
    iv = mp.iv
    s_text, a_text, b_text, p_text, lower, upper = case
    s, a, b, p = map(iv.mpf, case[:4])
    if not (bool(a > 0) and bool(a < b) and bool(b < 3)
            and bool(p > 0) and bool(p < 1) and bool(s > 2)):
        raise ArithmeticError('invalid four-point witness')
    beta = 2/s
    alpha = 1-beta
    gap = iv.log(b/a)
    r = sinh_iv(beta*gap)/(beta*sinh_iv(gap))
    if not (bool(r > 0) and bool(r < 1)):
        raise ArithmeticError('correlation is outside (0,1)')
    tx, ty = a**beta, b**beta
    ca, cb = p*iv.exp(-a*a/2), (1-p)*iv.exp(-b*b/2)
    k0 = (tx*ca)**2+(ty*cb)**2
    kp = ca*cb*(tx-ty)**2/4
    km = ca*cb*(tx+ty)**2/4
    h = iv.mpf(1)/DENOMINATOR
    steps = BOX*DENOMINATOR
    shift = b*iv.sqrt(1-r*r)
    # V = b*r*x + shift*y. Factor exp(shift*y) from the cosh terms.
    y_nodes = []
    for j in range(-steps, steps+1):
        y = j*h
        ey = iv.exp(shift*y)
        y_nodes.append((ey, 1/ey, gaussian_density(y)))
    total = iv.mpf(0)
    for i in range(steps+1):
        x = i*h
        eu, ev = iv.exp(a*x), iv.exp(b*r*x)
        np = kp*eu*ev+km*ev/eu
        nm = kp/(eu*ev)+km*eu/ev
        d0, dp, dm = ca*(eu+1/eu)/2, cb*ev/2, cb/(2*ev)
        row = iv.mpf(0)
        for ey, inv_ey, gy in y_nodes:
            numerator = k0+np*ey+nm*inv_ey
            denominator = d0+dp*ey+dm*inv_ey
            row += gy*numerator/denominator
        # Simultaneous reflection of x and y preserves the integrand.
        total += (1 if i == 0 else 2)*gaussian_density(x)*row
    grid = total*h*h
    integral = iv.mpf([grid.a-fourier.b, grid.b+fourier.b+omitted.b])
    ratio = integral/(beta**beta*alpha**alpha)
    if not (bool(ratio.a > iv.mpf(lower)) and bool(ratio.b < iv.mpf(upper))):
        raise ArithmeticError(f's={s_text} interval {ratio} fails ({lower}, {upper})')
    return {
        's': s_text,
        'radius_A': a_text,
        'radius_B': b_text,
        'first_pair_mass': p_text,
        'correlation': str(r),
        'finite_grid_integral': str(grid),
        'Bayes_integral': str(integral),
        'Bayes_over_affine_ratio': str(ratio),
        'certified_rational_interval': [lower, upper],
    }


def run():
    previous = mp.iv.dps
    try:
        mp.iv.dps = DIGITS
        fourier, omitted = error_bounds()
        return {
            'scope': ('Enclosures of four explicit Gaussian Bayes lower ratios. '
                      'The species scale and the optimized canonical risk are '
                      'outside this certificate.'),
            'working_decimal_digits': DIGITS,
            'mesh': f'1/{DENOMINATOR}',
            'box_half_width': BOX,
            'complex_shift_half_width': '3/10',
            'Poisson_summation_error_bound': str(fourier),
            'omitted_grid_error_bound': str(omitted),
            'cases': [check_case(c, fourier, omitted) for c in CASES],
        }
    finally:
        mp.iv.dps = previous


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true',
                        help='verify all rational enclosures and print a short summary')
    parser.add_argument('--output', type=Path,
                        help='optionally write the detailed JSON enclosure report')
    args = parser.parse_args()
    report = run()
    if args.output is not None:
        args.output.write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
    if args.check:
        for row in report['cases']:
            lo, hi = row['certified_rational_interval']
            print(f"s={row['s']} four-point Bayes ratio in ({lo}, {hi})")
    else:
        print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
