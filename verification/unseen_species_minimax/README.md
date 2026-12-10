# Numerical audit for unseen-species minimax estimation

This directory reproduces the supplemental numerical checks for the weighted
Carleman estimator used in the exact logarithmic minimax-rate proof.
The calculations check its coefficient formula, signs, indexing, and pointwise
continuation errors. The uniform bounds in the theorem are proved analytically.

[Manuscript PDF](../../pdf/unseen_species_minimax.pdf) ·
[LaTeX source](../../manuscripts/unseen_species_minimax.tex)

## Reproduce the recorded checks

Run from the repository root, with **mpmath** and **SciPy** installed:

~~~sh
python verification/unseen_species_minimax/audit.py --check
~~~

This evaluates the complete recorded grid in memory, compares its deterministic
series results with `reference.json`, and checks the independent contour
quadrature against its reported uncertainty. It exits nonzero on a mismatch
and leaves the reference file unchanged.

To save a fresh copy of the full results:

~~~sh
python verification/unseen_species_minimax/audit.py \
  --c 8 16 32 64 128 \
  --a 2.25 3 5 \
  --digits 85 \
  --output /tmp/unseen_species_audit.json
~~~

Without `--output`, a regular run prints JSON to stdout. Progress summaries go
to stderr. `--check` prints a short status summary instead of the full JSON.
An explicitly requested output file is written atomically after the run
completes.

The defaults reproduce all 15 cases: $c\in\{8,16,32,64,128\}$ and
$a\in\{2.25,3,5\}$, using 85-digit mpmath arithmetic. Each default case has
25 intensity points, reaching $\max(50,4c)$, and four independent contour
checks. The full check normally takes several seconds.

## Formulas and recorded quantities

The rational weight and circle coefficients are

$$
r(z)=\frac{z+2}{(1-z)^2},
\qquad
A_j(c,a)=\frac1{2\pi}\int_0^{2\pi}
e^{i(j+1)\vartheta}
\frac{1+e^{i\vartheta}}
{(2-e^{i\vartheta})^2(e^{i\vartheta}+a-1)}
\exp\!\left(\frac{c}{1-e^{i\vartheta}}\right)\,d\vartheta.
$$

The series evaluation uses

$$
A_j(c,a)=\sum_{\ell\ge0}\beta_\ell(a)L_{j+1+\ell}^{-1}(c),
$$

where

$$
\begin{aligned}
d_a&=\frac{2-a}{(a+1)^2},&
e_a&=\frac3{a+1},\\
\beta_\ell(a)
&=d_a\left[
\frac{(-1)^\ell}{(a-1)^{\ell+1}}+2^{-\ell-1}
\right]+e_a(\ell+1)2^{-\ell-2}.
\end{aligned}
$$

The Laguerre terms $b_h=L_h^{-1}(c)$ are computed by

$$
b_0=1,\qquad b_1=-c,\qquad
(h+1)b_{h+1}=(2h-c)b_h-(h-1)b_{h-1}\quad(h\ge1).
$$

The first recorded metric is

$$
\sqrt{j+1}\,e^{-c/2}|A_j(c,a)|.
$$

For the second metric, define the point-mass continuation approximation

$$
P_{c,a}(x)
=-\frac{e^{-c/a}}{r(-a)}
\mathbb E_{N\sim\operatorname{Poi}(x)}A_N(c,a).
$$

The recorded scaled bias is

$$
\sqrt c\,e^{c/a}|P_{c,a}(x)-e^{-ax}|.
$$

Selected coefficients are also computed independently by the cotangent
substitution in the contour integral, using SciPy's oscillatory quadrature.
The contour index is $J=j+1$; both evaluations are normalized by $e^{-c/2}$.

## Reference data and comparison rules

`reference.json` retains the full original 15-case output. Every case records:

- Smoothing and continuation parameters, working precision, and truncation sizes.
- The largest checked scaled coefficient and its index.
- All intensity-grid bias values and their maximum.
- The selected contour and series coefficients, their discrepancies, and the
  quadrature error estimates.
- Elapsed time, which is informational and is ignored by the comparison.

The JSON field `Jmax` preserves the original schema: it denotes the largest
zero-based coefficient index $j$, so the corresponding largest $J$ is
`Jmax + 1`. Internal series calculations use the requested mpmath precision;
the saved numerical values are ordinary JSON floating-point numbers.

Check mode requires the default parameter grid and at least 85 digits.
It compares all saved deterministic coefficient/bias quantities with relative
tolerance $10^{-12}$ and absolute tolerance $10^{-30}$, and checks the
truncation sizes and maximizing coefficient indices exactly.

Contour error estimates can change across SciPy versions. Each new contour
evaluation is therefore checked using its own reported uncertainty:

$$
|\text{contour}-\text{series}|
\le 5\,(\text{reported quadrature error})+10^{-10}.
$$

Historical contour values, historical uncertainty estimates, and elapsed times
are not required to match exactly.

## Scope

These finite-grid calculations are supplemental checks, not
interval-arithmetic certificates or proofs of a uniform supremum bound.
The reference maxima are numerical grid maxima, not sharp constants in the
minimax theorem. The script retains the original series-truncation rules;
expanding the parameter range can require higher working precision and a
separate assessment of truncation and quadrature accuracy.

Importing `audit.py` performs no audit or file writes. Its high-precision
calculations use a scoped mpmath context, leaving the caller's precision
unchanged.

## Leading-constant calculations

`leading_constants.py` evaluates the explicit lower and upper constants in
the manuscript. Its four lower-bound examples use fixed rational transform
and baseline parameters; its upper values use the harmonic-measure formula
for optimized continuation weights. These constants bound the normalized
liminf and limsup. They do not identify an unrestricted minimax limit.

```sh
python verification/unseen_species_minimax/leading_constants.py --check
python verification/unseen_species_minimax/leading_constants.py --check --digits 80
```

The audit independently compares the information integral with its
complementary-error-function identity, checks the Gaussian two-point Bayes
risk using two different integrals, and checks both harmonic-measure masses
against their exact values. It also evaluates the explicit profile-selection
constant and checks its strict Jensen improvement over the fixed-weight bound.
It uses scoped `mpmath` precision and has no import
side effects. Normal operation prints results; only an explicit `--output`
path writes a file. The committed results are in
[`leading_constants_reference.json`](leading_constants_reference.json).

The calculations are high-precision numerical checks, not interval
certificates. The manuscript's inequalities are specified by exact formulas
and proved analytically. Both this audit and the original contour checks run
through `make check-minimax`.

## The leading constant: Gaussian estimation on a strip

[Companion PDF](../../pdf/species_prediction_constant.pdf) ·
[LaTeX source](../../manuscripts/species_prediction_constant.tex)

The second draft identifies the unrestricted leading constant by matching
two comparisons with the same Gaussian experiment. Its Section 13 reports
outward-rounded bounds for four fixed future ratios. Recompute them with
the core dependencies from the repository root:

```sh
make check-constant
```

The first command in that target,
`python verification/unseen_species_minimax/check_constant_bounds.py`,
recomputes the interval certificates below, checks the rational endpoints
and prior parameters against the stored reports, and takes exact rational
products. The index in the reports is **s = 1 + t**.

| Script | Quantity enclosed | Method and report |
|---|---|---|
| [gaussian_certificate.py](gaussian_certificate.py) | Scalar lower comparisons and the cubic risk bound divided by affine risk | Midpoint rule with analytic remainder and tail bounds; direct interval evaluation of the cubic expression. [Report](gaussian_certificate.json) |
| [four_point_certificate.py](four_point_certificate.py) | Four-point Bayes risk divided by affine risk | Two-dimensional trapezoidal rule with a contour-shift bound for Poisson summation and Gaussian tail control. [Report](four_point_certificate.json) |
| [profile_certificate.py](profile_certificate.py) | Profile scale times canonical affine risk | Four-node Gaussian quadrature on dyadic subintervals with an interval bound on the eighth derivative and explicit tail estimates. [Report](profile_certificate.json) |

The second command, `python verification/unseen_species_minimax/species_constants.py --check`,
cross-checks the normalization against the earlier profile formula and
evaluates the four-point Bayes risk in two ways. This [numerical report](species_constants.json)
uses floating-point quadrature independently of the interval bounds.

Each of these four scripts accepts `--check` for a short summary and
`--output PATH` to save a fresh JSON report. The default checks do not
modify any file. The interval calculations use `mpmath.iv`; the
quadrature remainders are derived in Sections 11–12 of the companion.
The computations enclose the risks of explicit witnesses. They do not
optimize over all Gaussian priors or decisions, and they do not verify
the analytic reduction from discrete laws. Section 8 gives a convergent
finite approximation to the full Gaussian value; the large finite games
in that construction are not run by this suite.
