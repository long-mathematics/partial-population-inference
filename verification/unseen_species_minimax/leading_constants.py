"""Reproduce numerical checks for leading-constant bounds in species prediction.

The lower bounds use fixed rational parameters. The upper values evaluate
the harmonic-measure formula for optimized continuation weights. These are
numerical evaluations of exact integral bounds, not interval certificates
or exact unrestricted minimax constants. Importing this module performs
no calculations or writes and does not change mpmath precision.
"""
from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path
import sys
import tempfile
from typing import Any, Sequence, TextIO

import mpmath as mp

DEFAULT_DIGITS = 60
REFERENCE_PATH = Path(__file__).with_name("leading_constants_reference.json")
REL_TOL, ABS_TOL = 1e-12, 1e-28
# (s=t+1, transform shift a, baseline decay g, transform pole b)
FIXED_CASES = (("2.5", "12", "10", "2"), ("3", "11.25", "11", "3"),
               ("4", "13.25", "13", "3"), ("6", "18.25", "18", "4"))


def require_close(x: mp.mpf, y: mp.mpf, label: str, tolerance: mp.mpf) -> None:
    if not (mp.isfinite(x) and mp.isfinite(y)):
        raise ArithmeticError(f"{label}: nonfinite value")
    if abs(x-y) > tolerance*max(mp.mpf(1), abs(x), abs(y)):
        raise ArithmeticError(f"{label}: independent evaluations disagree")


def binary_risk(tolerance: mp.mpf) -> tuple[mp.mpf, dict[str, float]]:
    """Two formulas for the equal-prior N(-1,1)/N(1,1) Bayes risk."""
    normalizer = mp.sqrt(2*mp.pi)
    first = mp.exp(-mp.mpf(".5"))*2*mp.quad(
        lambda z: mp.exp(-z*z/2)/(normalizer*mp.cosh(z)), [0, 1, 2, 4, 8, mp.inf])
    second = mp.quad(lambda z: mp.exp(-z*z/2)/(normalizer*mp.cosh(1+z)**2),
                     [-mp.inf, -8, -4, -2, 0, 2, 4, 8, mp.inf])
    require_close(first, second, "binary Bayes risk", tolerance)
    return first, {"symmetric_density_formula": float(first),
                   "shifted_density_formula": float(second),
                   "absolute_discrepancy": float(abs(first-second))}


def lower_constants(s, a, g, b, binary, tolerance) -> dict[str, float]:
    """Check J by direct quadrature and an independent erfc identity."""
    delta, h, B = a-g, (2*a-g)/4, (b+2)/b
    integral = 2*mp.quad(
        lambda x: (1+x*x)/(b*b*x*x+(b+2)**2)**2*mp.exp(-h*x*x),
        [0, mp.mpf(".25"), mp.mpf(".5"), 1, 2, 4, mp.inf])
    J = mp.exp((2*a+g)/4)*integral/mp.pi
    E = mp.exp(h*B*B)*mp.erfc(B*mp.sqrt(h))
    I1 = mp.pi*E/B
    I2 = mp.pi*((1/(2*B**3)-h/B)*E+mp.sqrt(h)/(B*B*mp.sqrt(mp.pi)))
    J_erfc = mp.exp((2*a+g)/4)/(mp.pi*b**4)*(I1+(1-B*B)*I2)
    require_close(J, J_erfc, "information integral J", tolerance)
    coefficient = 3*b*b+4*delta
    v = 2/(coefficient+mp.sqrt(coefficient**2+16*delta*b*b))
    M = v**mp.mpf(".25")*mp.exp(-delta*v)/(1+b*b*v)
    eta = g*g*mp.sqrt(mp.pi)/(2*M)
    factor = (g**(4-4/s)*mp.pi**(1-2/s)*mp.exp(2*a/s**2)
              /((s+b)**4*J**(2/s)*M**(2-4/s)))
    return {"J_direct_integral": float(J), "J_erfc_identity": float(J_erfc),
            "J_relative_discrepancy": float(abs(J-J_erfc)/J),
            "positivity_maximizing_v": float(v), "positivity_envelope_M": float(M),
            "admissible_amplitude_eta_star": float(eta), "lower_prefactor": float(factor),
            "binary_radius_one_lower": float(factor*binary)}


def outer_constant(s, tolerance) -> tuple[dict[str, float], dict[str, float], dict[str, float]]:
    """Integrate the two harmonic masses and the boundary upper constant.

    Height variables remove the measure's square-root singularities. The
    turning point is split explicitly; only integrable logarithmic
    singularities remain. The integrals extend to infinity.
    """
    theta = 2*mp.pi/s
    sine, cosine = mp.sin(theta), mp.cos(theta)
    def p0(y):
        return sine/(mp.cosh(2*mp.pi*y)-cosine)
    def p1(y):
        return sine/(mp.cosh(2*mp.pi*y)+cosine)
    breaks = [0, mp.mpf(".125"), mp.mpf(".25"), mp.mpf(".5"), 1, 2, 4, 8, mp.inf]
    m0, m1 = 2*mp.quad(p0, breaks), 2*mp.quad(p1, breaks)
    require_close(m0, 1-2/s, "left harmonic mass", tolerance)
    require_close(m1, 2/s, "right harmonic mass", tolerance)
    def below(y):
        if y == 0:
            return mp.mpf(0)  # A single endpoint value does not affect the integral.
        bias = s**4/(mp.pi*y*(1+s*s*y*y))
        return 2*p0(y)*mp.log(bias)
    def above_left(u):
        if u == 0:
            return mp.mpf(0)
        v, y = u*u+mp.mpf(".25"), mp.sqrt(u*u+mp.mpf(".25"))
        left, right = p0(y), p1(u)
        omega0, omega1 = left/y, right/u
        bias = s**4/(mp.pi*y*(1+s*s*v))
        return 2*u*left/y*(mp.log(bias)+mp.log1p(omega1/omega0))
    def right(u):
        if u == 0:
            return mp.mpf(0)
        v, y = u*u+mp.mpf(".25"), mp.sqrt(u*u+mp.mpf(".25"))
        left, right_density = p0(y), p1(u)
        omega0, omega1 = left/y, right_density/u
        variance = s**4*v/(2*mp.pi*u*(s*s*v-s+1))
        return 2*right_density*(mp.log(variance)+mp.log1p(omega0/omega1))
    l0 = mp.quad(below, [0, mp.mpf(".125"), mp.mpf(".25"), mp.mpf(".5")])
    l1, r = mp.quad(above_left, breaks), mp.quad(right, breaks)
    logarithm = l0+l1+r
    masses = {"left_mass": float(m0), "left_expected": float(1-2/s),
              "right_mass": float(m1), "right_expected": float(2/s),
              "total_mass_discrepancy": float(abs(m0+m1-1))}
    upper = {"log_integral_left_below_turn": float(l0),
             "log_integral_left_above_turn": float(l1), "log_integral_right": float(r),
             "log_constant": float(logarithm), "continuation_weight_upper": float(mp.exp(logarithm))}
    def entropy(f):
        if f == 0:
            return mp.mpf(0)
        return (1+f)*mp.log1p(f)-f*mp.log(f)
    def adaptive_above(u, left_boundary):
        if u == 0:
            return mp.mpf(0)
        y = mp.sqrt(u*u+mp.mpf(".25"))
        left, right_density = p0(y), p1(u)
        f = u*left/(u*left+y*right_density)
        weight = 2*u*left/y if left_boundary else 2*right_density
        return weight*entropy(f)
    e0 = mp.quad(lambda y: 2*p0(y)*entropy(mp.mpf(1)),
                 [0, mp.mpf(".125"), mp.mpf(".25"), mp.mpf(".5")])
    e1 = mp.quad(lambda u: adaptive_above(u, True), breaks)
    er = mp.quad(lambda u: adaptive_above(u, False), breaks)
    alpha = 1-2/s
    entropy_integral = e0+e1+er
    jensen_gap = entropy(alpha)-entropy_integral
    if not mp.isfinite(jensen_gap) or jensen_gap <= tolerance:
        raise ArithmeticError("adaptive improvement: strict Jensen inequality failed")
    adaptive = {"left_mass_alpha": float(alpha),
                "entropy_integral_left_below_turn": float(e0),
                "entropy_integral_left_above_turn": float(e1),
                "entropy_integral_right": float(er),
                "entropy_integral": float(entropy_integral),
                "entropy_at_left_mass": float(entropy(alpha)),
                "strict_jensen_gap": float(jensen_gap),
                "log_ratio_to_outer": float(-jensen_gap),
                "ratio_to_outer": float(mp.exp(-jensen_gap)),
                "log_constant": float(logarithm-jensen_gap),
                "adaptive_continuation_upper": float(mp.exp(logarithm-jensen_gap))}
    return masses, upper, adaptive


def run_audit(digits: int = DEFAULT_DIGITS, progress: TextIO | None = None) -> dict[str, Any]:
    """Evaluate the fixed cases without changing the caller's precision."""
    with mp.workdps(digits):
        tolerance = mp.power(10, -min(digits//2, 25))
        binary, binary_record = binary_risk(tolerance)
        rows = []
        for values in FIXED_CASES:
            s,a,g,b = map(mp.mpf, values)
            lower = lower_constants(s,a,g,b,binary,tolerance)
            masses, upper, adaptive = outer_constant(s,tolerance)
            rows.append({"t": float(s-1), "s": float(s),
                         "lower_parameters": {"shift_a": float(a), "decay_g": float(g), "pole_b": float(b)},
                         "lower": lower, "harmonic_measure": masses, "outer_upper": upper,
                         "adaptive_upper": adaptive})
            if progress is not None:
                print(f"t={float(s-1):g}: lower={lower['binary_radius_one_lower']:.10g}, "
                      f"outer={upper['continuation_weight_upper']:.10g}, "
                      f"adaptive={adaptive['adaptive_continuation_upper']:.10g}; independent identities pass",
                      file=progress, flush=True)
        return {"schema_version": 1, "working_digits": digits,
                "scope": "Numerical evaluations of exact integral bounds; not interval certificates or exact unrestricted minimax constants.",
                "gaussian_binary_risk": binary_record, "cases": rows}


def compare_results(actual: dict[str, Any], reference: dict[str, Any]) -> list[str]:
    """Compare recorded results, allowing higher working precision."""
    failures = []
    def compare(value, expected, path):
        if path == "working_digits":
            if value < expected:
                failures.append("working precision is below the recorded value")
        elif isinstance(expected, dict):
            if not isinstance(value, dict) or set(value) != set(expected):
                failures.append(f"{path or 'root'}: object fields differ")
                return
            for key in expected:
                compare(value[key], expected[key], f"{path}.{key}" if path else key)
        elif isinstance(expected, list):
            if not isinstance(value, list) or len(value) != len(expected):
                failures.append(f"{path}: list lengths differ")
                return
            for index, (item, old) in enumerate(zip(value, expected)):
                compare(item, old, f"{path}[{index}]")
        elif isinstance(expected, (int, float)) and not isinstance(expected, bool):
            if not (isinstance(value, (int, float)) and math.isfinite(value) and math.isfinite(expected)
                    and math.isclose(value, expected, rel_tol=REL_TOL, abs_tol=ABS_TOL)):
                failures.append(f"{path}: {value!r} differs from {expected!r}")
        elif value != expected:
            failures.append(f"{path}: values differ")
    compare(actual, reference, "")
    return failures


def write_json(path: Path, value: dict[str, Any]) -> None:
    """Write atomically only when an output path is explicitly requested."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent,
                                         prefix=f".{path.name}.", suffix=".tmp", delete=False) as stream:
            temporary = Path(stream.name)
            json.dump(value, stream, indent=2, allow_nan=False)
            stream.write("\n")
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def precision_argument(value: str) -> int:
    try:
        parsed = int(value)
    except ValueError as error:
        raise argparse.ArgumentTypeError("precision must be an integer of at least 30") from error
    if parsed < 30:
        raise argparse.ArgumentTypeError("precision must be an integer of at least 30")
    return parsed


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=precision_argument, default=DEFAULT_DIGITS,
                        help="mpmath decimal working precision (default: 60)")
    parser.add_argument("--check", action="store_true", help="compare with leading_constants_reference.json; no default file writes")
    parser.add_argument("--output", type=Path, help="write complete JSON here; otherwise a normal run prints JSON")
    args = parser.parse_args(argv)
    reference = None
    if args.check:
        if args.digits < DEFAULT_DIGITS:
            parser.error("--check requires at least 60 working digits")
        try:
            reference = json.loads(REFERENCE_PATH.read_text(encoding="utf-8"))
        except (OSError, ValueError) as error:
            parser.error(f"cannot read {REFERENCE_PATH}: {error}")
    try:
        actual = run_audit(args.digits, progress=sys.stderr)
    except ArithmeticError as error:
        print(f"FAIL: {error}", file=sys.stderr)
        return 1
    if args.check:
        failures = compare_results(actual, reference)
        if failures:
            for failure in failures:
                print(f"FAIL: {failure}", file=sys.stderr)
            return 1
    if args.output is not None:
        write_json(args.output, actual)
        print(f"Wrote four cases to {args.output}", file=sys.stderr)
    elif not args.check:
        print(json.dumps(actual, indent=2, allow_nan=False))
    if args.check:
        print("PASS: four fixed lower/upper cases, independent integral identities, harmonic masses, and strict adaptive improvements match the reference.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
