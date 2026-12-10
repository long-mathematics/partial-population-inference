"""Independent normalization and numerical bounds for the strip experiment.

Reconstruct the species scale and canonical affine risk by integrating the
boundary logarithms. Their product is compared with the earlier optimized
profile constant. These numerical quadratures are not interval certificates;
the separate gaussian_certificate.py checks the Gaussian comparison ratios.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.special import roots_hermitenorm

REFERENCE = Path(__file__).with_name('leading_constants_reference.json')
RADII = {'2.5': (2, 1), '3.0': (31, 32), '4.0': (13, 16), '6.0': (21, 32)}
FOUR_POINT = {'2.5': (0.9, 2.875, 0.75), '3.0': (0.82, 2.5, 0.81),
              '4.0': (0.77, 2.31, 0.93), '6.0': (0.645, 2.78, 0.9985)}


def scale_and_affine(s):
    alpha = 1-2/s
    theta = 2*mp.pi/s
    sine, cosine = mp.sin(theta), mp.cos(theta)

    def p0(y):
        return sine/(mp.cosh(2*mp.pi*y)-cosine)

    def p1(y):
        return sine/(mp.cosh(2*mp.pi*y)+cosine)

    def below(y):
        if not y:
            return mp.mpf(0)
        rho = 2*p0(y)/(y*(1+alpha))
        return 2*p0(y)*mp.log(4*rho*rho/y)

    def above(u):
        if not u:
            return mp.mpf(0)
        y = mp.sqrt(u*u+mp.mpf('0.25'))
        left, right = p0(y), p1(u)
        rho = (2*left/y+right/u)/(1+alpha)
        return (2*left*u/y*mp.log(4*rho*rho/y)
                +2*right*mp.log(2*rho))

    def affine(u):
        return 2*p1(u)*mp.log(p1(u)/alpha)

    breaks = [0, mp.mpf('0.125'), mp.mpf('0.25'), mp.mpf('0.5'),
              1, 2, 4, 8, mp.inf]
    log_scale = mp.quad(below, breaks[:4])+mp.quad(above, breaks)
    log_affine = mp.log(alpha*mp.pi)+mp.quad(affine, breaks)
    return log_scale, log_affine


def gaussian_witness(s, a):
    beta, alpha = 2/s, 1-2/s
    normalizer = mp.sqrt(2/mp.pi)
    breaks = [0, 1, 2, 4, 8, mp.inf]
    if s == mp.mpf('2.5'):
        w = mp.mpf(21)/50
        c = (1-w)*mp.exp(-a*a/2)
        integral = normalizer*mp.quad(
            lambda z: mp.exp(-z*z/2)/(w+c*mp.cosh(a*z)), breaks)
        risk = a*a*(w+(c*c-w*w)*integral)
        kind = 'ternary Bayes risk'
    else:
        integral = normalizer*mp.quad(
            lambda z: mp.exp(-z*z/2)/mp.cosh(a*z), breaks)
        risk = a*a*mp.exp(-a*a/2)*integral
        kind = 'binary Bayes risk (minimax at this radius)'
    return kind, risk, a**(-2*alpha)*risk/(beta**beta*alpha**alpha)


def cubic_upper(s):
    alpha, theta = 1-2/s, 2*mp.pi/s
    m = mp.exp(mp.mpf(1)/4)
    v = (alpha*mp.sqrt(2/mp.pi)*mp.exp(mp.mpf(1)/2)
         *(mp.exp(mp.pi**2/8)+mp.cos(theta))/mp.sin(theta))
    j = 2-(m-1)**3
    upper_second_moment = ((m**3+3*m)**2+9*v*(1+m*m)**2
                           +18*v*v*m*m+6*v**3)
    return v, 1-alpha*j*j/upper_second_moment


def four_point_witness(beta, a, b, p):
    """Two independent representations and quadrature orders for one prior.

    The first representation integrates the posterior variance against its
    mixture law, expressed relative to a centered Gaussian. The second
    integrates the posterior mean's squared error under each shifted law.
    """
    gap = math.log(a/b)
    r = math.sinh(beta*gap)/(beta*math.sinh(gap))
    if not 0 < r < 1:
        raise ArithmeticError('invalid two-direction Gaussian correlation')
    ca = p*math.exp(-a*a/2)
    cb = (1-p)*math.exp(-b*b/2)
    ta, tb = a**beta, b**beta
    denominator = beta**beta*(1-beta)**(1-beta)

    def centered_nodes(order):
        z, w = roots_hermitenorm(order)
        w = w/math.sqrt(2*math.pi)
        ua = a*z[:, None]
        ub = b*(r*z[:, None]+math.sqrt(1-r*r)*z[None, :])
        return ua, ub, w

    u, v, weights = centered_nodes(96)
    numerator = (ta*ca)**2+(tb*cb)**2 + ca*cb/2*(
        (ta-tb)**2*np.cosh(u+v)+(ta+tb)**2*np.cosh(u-v))
    first = weights@(numerator/(ca*np.cosh(u)+cb*np.cosh(v)))@weights
    u, v, weights = centered_nodes(160)

    def shifted_risk(ua, ub, target):
        estimate = ((ca*ta*np.sinh(ua)+cb*tb*np.sinh(ub))
                    /(ca*np.cosh(ua)+cb*np.cosh(ub)))
        return weights@((estimate-target)**2)@weights

    # The negative shift gives the same risk by reflection symmetry.
    second = (p*shifted_risk(u+a*a, v+a*b*r, ta)
              +(1-p)*shifted_risk(u+a*b*r, v+b*b, tb))
    if not math.isfinite(first+second) or abs(first-second) > 2e-12:
        raise ArithmeticError('the two four-point Bayes risk formulas disagree')
    return {'radii': [a, b], 'first_pair_mass': p,
            'correlation': r,
            'centered_order_96_ratio': float(first/denominator),
            'shifted_order_160_ratio': float(second/denominator),
            'absolute_discrepancy': float(abs(first-second)/denominator)}


def run(digits=45, reference=REFERENCE):
    previous = json.loads(Path(reference).read_text(encoding='utf-8'))
    rows = []
    seen = set()
    with mp.workdps(digits):
        for item in previous['cases']:
            key = str(item['s'])
            if key not in RADII or key in seen:
                raise ArithmeticError(f'unexpected or duplicate reference s={key}')
            seen.add(key)
            s = mp.mpf(key)
            numerator, denominator = RADII[key]
            a = mp.mpf(numerator)/denominator
            log_scale, log_affine = scale_and_affine(s)
            profile = mp.exp(log_scale+log_affine)
            old = mp.mpf(str(item['adaptive_upper']['adaptive_continuation_upper']))
            rel = abs(profile/old-1)
            if not mp.isfinite(rel) or rel > mp.mpf('2e-13'):
                raise ArithmeticError(f's={key}: independent profile normalization disagrees')
            kind, risk, scalar_lower = gaussian_witness(s, a)
            witness = four_point_witness(float(2/s), *FOUR_POINT[key])
            lower = mp.mpf(witness['shifted_order_160_ratio'])
            variance, upper = cubic_upper(s)
            if not 0 < scalar_lower < lower < upper < 1:
                raise ArithmeticError(f's={key}: invalid Gaussian comparison interval')
            rows.append({
                's': float(s),
                't': float(s-1),
                'log_species_scale': float(log_scale),
                'species_scale': float(mp.exp(log_scale)),
                'log_canonical_affine_risk': float(log_affine),
                'canonical_affine_risk': float(mp.exp(log_affine)),
                'profile_constant_reconstructed': float(profile),
                'profile_constant_reference': float(old),
                'profile_relative_discrepancy': float(rel),
                'scalar_Gaussian_lower_witness': kind,
                'scalar_Gaussian_radius': f'{numerator}/{denominator}',
                'scalar_Gaussian_witness_risk': float(risk),
                'scalar_lower_over_profile': float(scalar_lower),
                'species_scalar_lower': float(profile*scalar_lower),
                'four_point_witness': witness,
                'lower_over_profile': float(lower),
                'cubic_contrast_variance': float(variance),
                'upper_over_profile': float(upper),
                'species_lower': float(profile*lower),
                'species_upper': float(profile*upper),
            })
    if seen != set(RADII):
        raise ArithmeticError('reference does not contain all four required cases')
    return {
        'schema_version': 1,
        'working_digits': digits,
        'scope': ('Numerical quadratures of the exact strip normalization and '
                  'lower/upper witnesses, not interval certificates. Four-point '
                  'Gaussian values use double precision and two quadrature formulas. '
                  'Scalar and cubic comparison ratios are checked separately by '
                  'gaussian_certificate.py.'),
        'cases': rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--digits', type=int, default=45)
    parser.add_argument('--reference', type=Path, default=REFERENCE,
                        help='path to the earlier leading_constants_reference.json')
    parser.add_argument('--check', action='store_true',
                        help='compare normalizations and print the four numerical bounds')
    parser.add_argument('--output', type=Path,
                        help='optionally write the complete numerical report here')
    args = parser.parse_args()
    if args.digits < 30:
        parser.error('--digits must be at least 30')
    result = run(args.digits, args.reference)
    if args.output is not None:
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n',
                               encoding='utf-8')
    if args.check:
        for row in result['cases']:
            print(f"t={row['t']:g}: scale times affine = "
                  f"{row['profile_constant_reconstructed']:.12g}; "
                  f"species bounds = ({row['species_lower']:.12g}, "
                  f"{row['species_upper']:.12g}); normalization check passed")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
