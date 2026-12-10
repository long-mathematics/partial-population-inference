"""Reproduce the supplemental weighted Carleman numerical audit.

The calculations check coefficients, signs, and indexing. They are not
interval-arithmetic certificates and do not establish the uniform theorem.
"""

from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path
import sys
import tempfile
import time
from typing import Any, Sequence, TextIO

import mpmath as mp
from scipy.integrate import quad


DEFAULT_C_VALUES = (8, 16, 32, 64, 128)
DEFAULT_A_VALUES = ("2.25", "3", "5")
DEFAULT_DIGITS = 85
REFERENCE_PATH = Path(__file__).with_name("reference.json")

SERIES_REL_TOL = 1e-12
SERIES_ABS_TOL = 1e-30
CONTOUR_ABS_TOL = 1e-10
CONTOUR_ERROR_FACTOR = 5.0


def contour_coefficient(J: int, c: int, a: float) -> tuple[float, float]:
    """Return e^(-c/2) A_(J-1)(c,a) and its quadrature error estimate.

    The cotangent substitution turns the coefficient into two Fourier
    integrals on [0, infinity). SciPy evaluates these independently of
    the high-precision Laguerre series.
    """
    def amplitude(u: float) -> complex:
        z = (u + 1j) / (u - 1j)
        return (1 + z) * z**J / (
            (2 - z)**2 * (z + a - 1) * (1 + u * u)
        )

    real, real_error = quad(
        lambda u: amplitude(u).real,
        0,
        math.inf,
        weight="cos",
        wvar=c / 2,
        epsabs=1e-11,
        limit=500,
        limlst=200,
    )
    imag, imag_error = quad(
        lambda u: amplitude(u).imag,
        0,
        math.inf,
        weight="sin",
        wvar=c / 2,
        epsabs=1e-11,
        limit=500,
        limlst=200,
    )
    return 2 * (real - imag) / math.pi, 2 * (real_error + imag_error) / math.pi


def laguerre_sequence(c: mp.mpf, maximum_index: int) -> list[mp.mpf]:
    """Evaluate b_h = L_h^(-1)(c), using the manuscript's recurrence."""
    values = [mp.mpf(1), -c]
    for h in range(1, maximum_index):
        values.append(
            ((2 * h - c) * values[-1] - (h - 1) * values[-2]) / (h + 1)
        )
    return values


def beta_coefficients(a: mp.mpf, count: int) -> list[mp.mpf]:
    """Coefficients of (w+1) / ((2-w)^2 (w+a-1))."""
    weight = (2 - a) / (a + 1)**2
    return [
        weight * (
            (-1)**ell / (a - 1)**(ell + 1)
            + mp.mpf(2)**(-ell - 1)
        )
        + 3 / (a + 1) * (ell + 1) * mp.mpf(2)**(-ell - 2)
        for ell in range(count)
    ]


def intensity_grid(c: int) -> list[float]:
    """The original 25-point grid, including intensities up to max(50, 4c)."""
    fixed = [0, 1e-6, .001, .01, .05, .1, .2, .5, 1, 2, 5, 10, 20, 50]
    multiples = [.001, .005, .01, .02, .05, .1, .2, .5, 1, 2, 4]
    return sorted(set(fixed + [c * value for value in multiples]))


def run_case(c: int, a_text: str, digits: int = DEFAULT_DIGITS) -> dict[str, Any]:
    """Evaluate one case without changing the caller's mpmath precision."""
    started = time.perf_counter()
    with mp.workdps(digits):
        a = mp.mpf(a_text)
        cc = mp.mpf(c)

        # Retain the truncation rules used to produce the reference results.
        maximum_intensity = max(50, 4 * c)
        maximum_degree = math.ceil(
            maximum_intensity + 20 * math.sqrt(maximum_intensity) + 160
        )
        beta_count = math.ceil(
            (c / 2 + 35 * math.log(10))
            / min(math.log(2), math.log(float(a) - 1))
        ) + 20
        beta = beta_coefficients(a, beta_count)
        laguerre = laguerre_sequence(cc, maximum_degree + beta_count + 1)
        coefficients = [
            mp.fsum(
                beta[ell] * laguerre[j + 1 + ell]
                for ell in range(beta_count)
            )
            for j in range(maximum_degree + 1)
        ]

        normalization = mp.exp(-cc / 2)
        scaled_coefficients = [
            abs(value) * normalization * mp.sqrt(j + 1)
            for j, value in enumerate(coefficients)
        ]
        largest_coefficient_index = max(
            range(len(scaled_coefficients)), key=scaled_coefficients.__getitem__
        )

        weight = (2 - a) / (a + 1)**2
        biases = []
        for intensity in intensity_grid(c):
            if intensity == 0:
                expectation = coefficients[0]
            else:
                x = mp.mpf(str(intensity))
                probability = mp.exp(-x)
                terms = [probability * coefficients[0]]
                for j in range(1, maximum_degree + 1):
                    probability *= x / j
                    terms.append(probability * coefficients[j])
                expectation = mp.fsum(terms)

            # This is sqrt(c) exp(c/a) |P_(c,a)(x) - exp(-a x)|.
            scaled_bias = mp.sqrt(cc) * abs(
                -expectation / weight
                - mp.exp(cc / a - a * mp.mpf(str(intensity)))
            )
            biases.append({
                "lambda": intensity,
                "scaled_bias": float(scaled_bias),
            })

        direct_checks = []
        for J in sorted({1, max(1, c // 4), max(1, c // 2), c}):
            contour_value, contour_error = contour_coefficient(J, c, float(a))
            series_value = float(coefficients[J - 1] * normalization)
            direct_checks.append({
                "J": J,
                "contour_normalized": contour_value,
                "series_normalized": series_value,
                "absolute_discrepancy": abs(contour_value - series_value),
                "quadrature_error": contour_error,
            })

        result = {
            "c": c,
            "a": float(a),
            "mp_digits": digits,
            # Jmax preserves the reference schema: it is the largest j index.
            "Jmax": maximum_degree,
            "beta_terms": beta_count,
            "max_scaled_coeff": float(scaled_coefficients[largest_coefficient_index]),
            "max_scaled_coeff_J": largest_coefficient_index + 1,
            "max_scaled_bias": max(biases, key=lambda row: row["scaled_bias"]),
            "bias_grid": biases,
            "direct_checks": direct_checks,
            "seconds": time.perf_counter() - started,
        }
    return result


def run_audit(
    c_values: Sequence[int],
    a_values: Sequence[str],
    digits: int,
    progress: TextIO | None = None,
) -> list[dict[str, Any]]:
    """Run the requested grid; optional progress messages go to the given stream."""
    results = []
    for c in c_values:
        for a in a_values:
            result = run_case(c, a, digits)
            results.append(result)
            if progress is not None:
                print(
                    f"c={c}, a={a}: "
                    f"coefficient={result['max_scaled_coeff']:.9g}, "
                    f"bias={result['max_scaled_bias']['scaled_bias']:.9g} "
                    f"({result['seconds']:.2f}s)",
                    file=progress,
                    flush=True,
                )
    return results


def compare_results(
    actual: list[dict[str, Any]],
    reference: list[dict[str, Any]],
) -> list[str]:
    """Compare deterministic series results and assess independent quadrature.

    Elapsed times and historical quadrature error estimates are not compared.
    Current contour discrepancies are checked against current reported
    uncertainty plus an absolute tolerance, allowing SciPy-version variation.
    """
    failures: list[str] = []
    expected_keys = {
        (c, float(a)) for c in DEFAULT_C_VALUES for a in DEFAULT_A_VALUES
    }

    def index(rows: list[dict[str, Any]], label: str) -> dict[tuple[int, float], Any]:
        indexed = {(row["c"], row["a"]): row for row in rows}
        if len(indexed) != len(rows):
            failures.append(f"{label}: duplicate case identifiers")
        if set(indexed) != expected_keys:
            failures.append(f"{label}: expected the complete default 15-case grid")
        return indexed

    observed = index(actual, "actual")
    recorded = index(reference, "reference")

    def number(value: float, expected: float, label: str) -> None:
        if not (
            math.isfinite(value)
            and math.isfinite(expected)
            and math.isclose(
                value, expected, rel_tol=SERIES_REL_TOL, abs_tol=SERIES_ABS_TOL
            )
        ):
            failures.append(f"{label}: {value!r} differs from {expected!r}")

    for key in sorted(set(observed) & set(recorded)):
        row, saved = observed[key], recorded[key]
        label = f"c={key[0]}, a={key[1]}"
        for field in ("Jmax", "beta_terms", "max_scaled_coeff_J"):
            if row[field] != saved[field]:
                failures.append(f"{label}.{field}: metadata differs")
        if row["mp_digits"] < saved["mp_digits"]:
            failures.append(f"{label}: precision is below the recorded precision")
        number(row["max_scaled_coeff"], saved["max_scaled_coeff"], label + ".coefficient")
        for field in ("lambda", "scaled_bias"):
            number(
                row["max_scaled_bias"][field],
                saved["max_scaled_bias"][field],
                label + ".max_bias." + field,
            )

        if len(row["bias_grid"]) != len(saved["bias_grid"]):
            failures.append(f"{label}: intensity grid length differs")
        for current_bias, saved_bias in zip(row["bias_grid"], saved["bias_grid"]):
            for field in ("lambda", "scaled_bias"):
                number(
                    current_bias[field],
                    saved_bias[field],
                    f"{label}.bias_grid[{saved_bias['lambda']}].{field}",
                )

        if [item["J"] for item in row["direct_checks"]] != [
            item["J"] for item in saved["direct_checks"]
        ]:
            failures.append(f"{label}: contour-check indices differ")
        for current, old in zip(row["direct_checks"], saved["direct_checks"]):
            check_label = f"{label}.contour[J={current['J']}]"
            number(
                current["series_normalized"],
                old["series_normalized"],
                check_label + ".series",
            )
            discrepancy = abs(
                current["contour_normalized"] - current["series_normalized"]
            )
            error = current["quadrature_error"]
            if not (
                math.isfinite(discrepancy)
                and math.isfinite(error)
                and error >= 0
                and discrepancy <= CONTOUR_ERROR_FACTOR * error + CONTOUR_ABS_TOL
            ):
                failures.append(
                    f"{check_label}: discrepancy {discrepancy!r} exceeds "
                    f"5 times reported uncertainty {error!r} plus "
                    f"{CONTOUR_ABS_TOL:g}"
                )
    return failures


def write_json(path: Path, results: list[dict[str, Any]]) -> None:
    """Write a complete result atomically, only when an output path is requested."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary_path: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=path.parent,
            prefix=f".{path.name}.",
            suffix=".tmp",
            delete=False,
        ) as stream:
            temporary_path = Path(stream.name)
            json.dump(results, stream, indent=2, allow_nan=False)
            stream.write("\n")
        os.replace(temporary_path, path)
    finally:
        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)


def positive_integer(value: str) -> int:
    try:
        parsed = int(value)
    except ValueError as error:
        raise argparse.ArgumentTypeError("expected a positive integer") from error
    if parsed <= 0:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return parsed


def continuation_parameter(value: str) -> str:
    try:
        parsed = float(value)
    except ValueError as error:
        raise argparse.ArgumentTypeError("a must be finite and greater than 2") from error
    if not math.isfinite(parsed) or parsed <= 2:
        raise argparse.ArgumentTypeError("a must be finite and greater than 2")
    return value


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--c", nargs="+", type=positive_integer, default=list(DEFAULT_C_VALUES),
        help="positive integer smoothing parameters (default: 8 16 32 64 128)",
    )
    parser.add_argument(
        "--a", nargs="+", type=continuation_parameter, default=list(DEFAULT_A_VALUES),
        help="continuation parameters greater than 2 (default: 2.25 3 5)",
    )
    parser.add_argument(
        "--digits", type=positive_integer, default=DEFAULT_DIGITS,
        help="mpmath decimal precision (default: 85)",
    )
    parser.add_argument(
        "--output", type=Path,
        help="write the complete JSON here; otherwise print JSON to stdout",
    )
    parser.add_argument(
        "--check", action="store_true",
        help="run the full default grid and compare with reference.json; writes no file by default",
    )
    args = parser.parse_args(argv)

    reference = None
    if args.check:
        if (
            tuple(args.c) != DEFAULT_C_VALUES
            or tuple(float(value) for value in args.a)
            != tuple(float(value) for value in DEFAULT_A_VALUES)
            or args.digits < DEFAULT_DIGITS
        ):
            parser.error("--check requires the default c/a grid and at least 85 digits")
        try:
            reference = json.loads(REFERENCE_PATH.read_text(encoding="utf-8"))
        except (OSError, ValueError) as error:
            parser.error(f"cannot read {REFERENCE_PATH}: {error}")

    results = run_audit(args.c, args.a, args.digits, progress=sys.stderr)
    if args.check:
        failures = compare_results(results, reference)
        if failures:
            for failure in failures:
                print(f"FAIL: {failure}", file=sys.stderr)
            return 1

    if args.output is not None:
        write_json(args.output, results)
        print(f"Wrote {len(results)} cases to {args.output}", file=sys.stderr)
    elif not args.check:
        print(json.dumps(results, indent=2, allow_nan=False))

    if args.check:
        contour_count = sum(len(row["direct_checks"]) for row in results)
        print(
            f"PASS: {len(results)} cases match the recorded series results; "
            f"{contour_count} contour checks agree within numerical uncertainty."
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
