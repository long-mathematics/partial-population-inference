"""Rigorous midpoint/interval certificates for bounded Gaussian means.

The displayed enclosures include an analytic quadrature remainder and a
Gaussian tail bound.  They do not rely on agreement of floating estimates.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import mpmath as mp


def gaussian_sech_expectation(a, power=1, mesh_denominator=1024, tail=8):
    """Enclose E sech(a Z)^power by interval midpoint integration.

    For f(z)=phi(z) sech(a z)^k, integral |f''| <=
    2+2*k*a+k^2*a^2. Composite midpoint error is at most
    h^2/8 times that total variation bound. The omitted two tails
    are at most 2 phi(T)/T.
    """
    iv = mp.iv
    h = iv.mpf(1) / mesh_denominator
    total = iv.mpf(0)
    for j in range(tail * mesh_denominator):
        z = (iv.mpf(j) + iv.mpf(1) / 2) * h
        ea = iv.exp(a * z)
        sech = 2 / (ea + 1 / ea)
        total += iv.exp(-z*z / 2) * sech ** power
    midpoint = iv.sqrt(2 / iv.pi) * h * total
    remainder = h*h / 8 * (2 + 2*power*a + power*power*a*a)
    tail_bound = iv.sqrt(2/iv.pi) * iv.exp(-iv.mpf(tail)**2/2) / tail
    return iv.mpf([midpoint.a - remainder.b,
                   midpoint.b + remainder.b + tail_bound.b])


def enclosure_text(value):
    return str(value)


def ternary_bayes_row():
    """A=2, central mass21/50; the other masses are each29/100.

    For F(z)=1/(w+C cosh(Az)), C=(1-w) exp(-A^2/2),
    |F|<=1/w, |F'|<=A/w and |F''|<=3*A^2/w. Use these
    bounds in the same midpoint and Gaussian-tail estimates.
    """
    iv = mp.iv
    a, w = iv.mpf(2), iv.mpf(21)/50
    c = (1-w)*iv.exp(-a*a/2)
    mesh_denominator, tail = 1024, 8
    h = iv.mpf(1)/mesh_denominator
    total = iv.mpf(0)
    for j in range(tail*mesh_denominator):
        z = (iv.mpf(j)+iv.mpf(1)/2)*h
        ea = iv.exp(a*z)
        total += iv.exp(-z*z/2) / (w+c*(ea+1/ea)/2)
    midpoint = iv.sqrt(2/iv.pi)*h*total
    remainder = h*h/8*(2+2*a+3*a*a)/w
    tail_bound = iv.sqrt(2/iv.pi)*iv.exp(-iv.mpf(tail)**2/2)/(tail*w)
    e = iv.mpf([midpoint.a-remainder.b,
                midpoint.b+remainder.b+tail_bound.b])
    risk = a*a*(w+(c*c-w*w)*e)
    r = iv.mpf(4)/5
    b_at_a = a**(-2+2*r)*risk
    b_affine = r**r*(1-r)**(1-r)
    ratio = b_at_a/b_affine
    low, high = '0.80599', '0.80601'
    check_between(ratio, low, high)
    return {
        's': 2.5,
        'A': '2',
        'prior_weights_left_center_right': ['29/100', '21/50', '29/100'],
        'Bayes_risk_lower_witness': enclosure_text(risk),
        'scaled_Gaussian_factor_lower_witness': enclosure_text(b_at_a),
        'Gaussian_factor_over_affine_factor_lower_witness': enclosure_text(ratio),
        'certified_ratio_rational_interval': [low, high],
    }


def check_between(value, low, high):
    if not bool(value.a > mp.iv.mpf(low)):
        raise ArithmeticError(f'lower enclosure {value} does not exceed {low}')
    if not bool(value.b < mp.iv.mpf(high)):
        raise ArithmeticError(f'upper enclosure {value} does not lie below {high}')


def cubic_upper_row(s, low, high):
    """Check the exact cubic upper ratio using the analytic closed form."""
    iv = mp.iv
    s = iv.mpf(str(s))
    alpha = 1-2/s
    angle = 2*iv.pi/s
    m = iv.exp(iv.mpf(1)/4)
    v = (alpha*iv.sqrt(2/iv.pi)*iv.exp(iv.mpf(1)/2)
         *(iv.exp(iv.pi**2/8)+iv.cos(angle))/iv.sin(angle))
    j = 2-(m-1)**3
    variance_bound = (m**3+3*m)**2+9*v*(1+m*m)**2+18*v*v*m*m+6*v**3
    ratio = 1-alpha*j*j/variance_bound
    check_between(ratio, low, high)
    return {
        'contrast_variance': enclosure_text(v),
        'cubic_cross_lower_bound': enclosure_text(j),
        'cubic_second_moment_upper_bound': enclosure_text(variance_bound),
        'cubic_upper_over_affine_ratio': enclosure_text(ratio),
        'certified_cubic_ratio_rational_interval': [low, high],
    }


def _run_at_current_precision():
    rows = [ternary_bayes_row()]
    specifications = [
        # s, A numerator, A denominator, certified B/B_aff bounds
        (3, 31, 32, '0.85069', '0.85071'),
        (4, 13, 16, '0.93459', '0.93462'),
        (6, 21, 32, '0.97948', '0.97951'),
    ]
    for s, numerator, denominator, ratio_low, ratio_high in specifications:
        iv = mp.iv
        a = iv.mpf(numerator) / denominator
        e1 = gaussian_sech_expectation(a, 1)
        e2 = gaussian_sech_expectation(a, 2)
        central_risk = a*a * (1-e2)
        endpoint_risk = a*a * iv.exp(-a*a/2) * e1
        if not bool(central_risk.b < endpoint_risk.a):
            raise ArithmeticError('central-risk comparison is not certified')
        r = iv.mpf(2) / s
        beta = 1-r
        b_at_a = a**(-2+2*r) * endpoint_risk
        b_affine = r**r * beta**beta
        ratio = b_at_a/b_affine
        check_between(ratio, ratio_low, ratio_high)
        affine_risk = a*a/(1+a*a)
        if not bool(endpoint_risk.b < affine_risk.a):
            raise ArithmeticError('nonlinear improvement is not certified')
        rows.append({
            's': s,
            'A': f'{numerator}/{denominator}',
            'risk_at_zero': enclosure_text(central_risk),
            'exact_minimax_risk_enclosure': enclosure_text(endpoint_risk),
            'affine_minimax_risk': enclosure_text(affine_risk),
            'scaled_Gaussian_factor_at_A': enclosure_text(b_at_a),
            'Gaussian_factor_over_affine_factor': enclosure_text(ratio),
            'certified_ratio_rational_interval': [ratio_low, ratio_high],
        })
    upper_intervals = [
        ('0.99512960', '0.99512961'),
        ('0.99392815', '0.99392816'),
        ('0.99509887', '0.99509888'),
        ('0.99770904', '0.99770905'),
    ]
    for row, bounds in zip(rows, upper_intervals, strict=True):
        row.update(cubic_upper_row(row['s'], *bounds))
    return {
        'method': 'interval arithmetic, midpoint error h^2 integral|f_second|/8, and Gaussian tail bound',
        'precision_decimal_digits': 35,
        'mesh': '1/1024',
        'integration_range': '[-8,8]',
        'scope': 'Exact bounded-mean Gaussian minimax risks at the chosen binary radii. The ternary case is a Bayes lower bound only. The scaled values lower-bound B_s; global optimality over radius is not asserted.',
        'rows': rows,
    }


def run():
    old_digits = mp.iv.dps
    try:
        mp.iv.dps = 35
        return _run_at_current_precision()
    finally:
        mp.iv.dps = old_digits


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path,
                        help='write the complete interval report to this path')
    parser.add_argument('--check', action='store_true',
                        help='check every stated rational bound and print a short summary')
    args = parser.parse_args()
    report = run()
    if args.output is not None:
        args.output.write_text(json.dumps(report, indent=2) + '\n')
    if args.check:
        for row in report['rows']:
            lo, hi = row['certified_ratio_rational_interval']
            up_lo, up_hi = row['certified_cubic_ratio_rational_interval']
            kind = ('ternary Bayes lower witness' if row['s'] == 2.5 else
                    'exact Gaussian minimax')
            print(f"s={row['s']}: {kind} at A={row['A']}; "
                  f'lower witness ratio in ({lo}, {hi}); '
                  f'cubic upper ratio in ({up_lo}, {up_hi}); interval checks passed')
    else:
        print(json.dumps(report, indent=2))
