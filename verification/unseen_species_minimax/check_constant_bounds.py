"""Recompute all three interval certificates and verify the species bounds."""

from fractions import Fraction
import json
from pathlib import Path

import four_point_certificate
import gaussian_certificate
import profile_certificate


BOUNDS = {
    '2.5': ('114.83361', '129.37105'),
    '3': ('78.50062', '86.08896'),
    '4': ('143.70849', '151.67406'),
    '6': ('720.19018', '733.43993'),
}


def certified_rows(module, key='rows'):
    """Check the stored claims against a fresh run, ignoring interval formatting."""
    recorded = json.loads(Path(module.__file__).with_suffix('.json').read_text())[key]
    fresh = module.run()[key]
    result = {}
    for entry, reference in zip(fresh, recorded, strict=True):
        s = str(entry['s'])
        if s in result or s != str(reference['s']):
            raise ValueError(f'inconsistent reference for s={s}')
        for name in entry:
            if name.startswith('certified_') or name in (
                    'A', 'radius_A', 'radius_B', 'first_pair_mass', 'prior_weights_left_center_right'):
                if entry[name] != reference[name]:
                    raise ValueError(f'{module.__name__}: stale {name} for s={s}')
        result[s] = entry
    if result.keys() != BOUNDS.keys():
        raise ValueError(f'unexpected ratios in {module.__name__}')
    return result


def main():
    normal = certified_rows(gaussian_certificate)
    four = certified_rows(four_point_certificate, 'cases')
    profile = certified_rows(profile_certificate)
    for s, (lo, hi) in BOUNDS.items():
        p0, p1 = map(Fraction, profile[s]['certified_rational_interval'])
        lower = Fraction(four[s]['certified_rational_interval'][0])
        upper = Fraction(normal[s]['certified_cubic_ratio_rational_interval'][1])
        if not (0 < lower < upper < 1 and
                Fraction(lo) < p0 * lower < p1 * upper < Fraction(hi)):
            raise ArithmeticError(f'absolute bounds do not follow at s={s}')
        print(f'{lo} < C({Fraction(s)-1}) < {hi}: three interval checks and exact products passed')


if __name__ == '__main__':
    main()
