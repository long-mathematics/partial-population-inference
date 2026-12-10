# Partial-Population Inference

Sampling kernels, recovery geometry, and finite-sample calibration for partially observed populations.

This project studies missing mass, species discovery, population size, and inference across sampling designs. Its aim is a common mathematical framework for familiar estimators and new confidence procedures: identify the observation kernel, determine which population quantities it recovers, and track what remains valid when the experiment changes.

**Status:** active research drafts with reproducible computational checks.

The [classical-data study](manuscripts/classical_data.tex) now includes certified
continuum projections, selectable Good–Turing normal calibrations, paired
coverage/width comparisons, source-version sensitivity, and known-removal
capture inference. The [implementation audit](audit/EMPIRICAL.md) states the
guarantees and limitations of each choice.

## Sharp minimax species prediction

Given $n$ independent observations from any discrete law, predict the number
of distinct labels that appear for the first time in the next
$m=\lfloor tn\rfloor$ draws. For raw squared error, the leading-constant
manuscript gives the unrestricted minimax asymptotic

```math
R_{n,\lfloor tn\rfloor}\sim C(t)\,
\frac{n^{2t/(t+1)}}{(\log n)^{(3t+1)/(t+1)}},
\qquad t>1.
```

The result is uniform on compact subsets of $(1,\infty)$ and has the same
constant for fixed and Poisson sample sizes. The two manuscripts are:

1. [The logarithmic rate](manuscripts/unseen_species_minimax.tex)
   ([PDF](pdf/unseen_species_minimax.pdf)): matching minimax bounds, weighted
   continuation estimators, and fixed-sample transfer.
2. [The leading constant](manuscripts/species_prediction_constant.tex)
   ([PDF](pdf/species_prediction_constant.pdf)): a variational formula for
   $C(t)$ as the product of an explicit profile factor and the value of one
   Gaussian estimation problem on a strip. Positive intensity laws realize
   the lower experiments. Observable differences of continuation estimators
   recover the same decision value for arbitrary intensity profiles.

The second paper gives a convergent finite approximation to the Gaussian
value. A cubic correction strictly improves the optimal affine Gaussian risk
for every fixed $t>1$. Four-point priors and the cubic rule give these
outward-rounded bounds, with the endpoints checked by interval arithmetic:

| Future ratio $t$ | Strict lower bound on $C(t)$ | Strict upper bound on $C(t)$ |
|---|---:|---:|
| $3/2$ | 114.83361 | 129.37105 |
| $2$ | 78.50062 | 86.08896 |
| $3$ | 143.70849 | 151.67406 |
| $5$ | 720.19018 | 733.43993 |

After the sample-size limit, $C(t)\sim 8/(\pi(t-1)^3)$ as $t\downarrow1$
and $C(t)\sim(t+1)^5/(4\pi)$ as $t\to\infty$. A closed form for the
interior Gaussian value and uniform laws extending to moving endpoint
ratios remain open in these drafts.

[Verification instructions](verification/unseen_species_minimax/) cover
both manuscripts. Run `make check-constant` for the new bounds or
`make check-minimax` for both suites.

## Overlapping batches

The [incidence companion](manuscripts/incidence_inference.tex) derives an unbiased risk estimate for Poisson Good–Turing from shared observation histories, identifies the worst overlap at a fixed type budget, and gives a count-corrected estimator. It also gives a finite-sample interval for the expected number of new features in the next iid batch and a separate upper limit for the probability of any discovery. The [audit and usage examples](audit/INCIDENCE.md) describe which procedures need whole-batch histories, the known batch cap and the sampling design. The [original bridge handoff](research/incidence_bridge_transfer.md) records the starting point.

## Classical estimators and applications

| Estimator or method | Inferential target | Treatment in this repository |
|---|---|---|
| **Good–Turing** | Missing mass and discovery rate | Singleton identities, the fixed-sample size shift, and the exact Poissonized relation; joint calibration for realized missing mass. |
| **Good–Toulmin** | New species in a future sample | Discovery-curve extrapolation, prediction-error moments, and the minimax rate and variational leading constant for each fixed future ratio greater than one. |
| **Chao-type richness bounds** | Unseen species and total richness | The underlying population moment inequality and sharper moment-based recovery bounds. The observed-count ratio alone is not a confidence bound. |
| **German tank estimator** | Population size from sampled serial numbers | The classical minimum-variance unbiased estimator, general triangular inversion, exact upper confidence limits, and a finite decision game. |
| **Lincoln–Petersen** | Population size from two capture samples and their overlap | Exact overlap moments, reciprocal-factorial recovery, integer likelihood maximizers, and exact confidence limits. |
| **Chapman** | Bias-corrected two-sample capture–recapture estimation | Exact reciprocal-shift derivation, boundary bias, finite-design moments, and separately calibrated confidence intervals. |
| **Bailey** | Population size with replacement in the second sample | Binomial correction, exact bias, and exact confidence intervals. |
| **Schnabel; Schumacher–Eschmeyer** | Population size across repeated capture occasions | Conditional estimating equations, exact finite-design distributions, and separate test-martingale calibration. |
| **Horvitz–Thompson** | Population totals with known inclusion probabilities | Unbiased weighting, variance, and its relation to capture-history models. |
| **Inverse-sampling estimators** | Population size when sampling stops at a prescribed recapture count | With- and without-replacement laws, unbiased estimates, exact intervals, and the German tank equivalence. |

The current theory also treats collision-based power sums, Hill diversity, and multiple-survey discovery patterns. Closed-population tag–retag (capture–recapture) is developed in the [capture–recapture paper](manuscripts/capture_recapture.tex). Broader heterogeneity and inverse coupon collection remain in the [research roadmap](research/ROADMAP.md).

## Mathematical framework

- **Sampling and transfer.** Positive kernels transport decisions and calibration; dominated kernels transport calibration with a loss of power; signed kernels transport expectations and reveal extrapolation instability.
- **Recovery geometry.** The abundance measure turns discovery curves and other population targets into linear functionals. Moment constraints yield simultaneous envelopes, while integer realizability distinguishes actual populations from relaxed measures.
- **Calibration and computation.** Independent Poisson species counts give an additive cumulant identity. Joint e-values calibrate observed, realized, and future quantities; dominated deletion carries calibration to fixed-size samples. Polynomial algorithms compute the deletion averages, and common-score conditioning permits deterministic optimization over Poisson effort.

The assumptions depend on the experiment and target. Some richness and envelope results require a known positive lower abundance bound; missing-mass and finite-horizon calibration do not always require one. The German tank model is a separate finite experiment within the framework.

## Read the papers

The [Hexagon publication records](audit/HEXAGON.md) list each submitted version, its immutable GitHub source, its receipt digest and the route for future revisions.

| Manuscript | Download | Main contents |
|---|---|---|
| [Discovery-rate inversion](manuscripts/discovery_rate_inversion.tex) | [PDF](https://github.com/long-mathematics/partial-population-inference/raw/refs/heads/main/pdf/discovery_rate_inversion.pdf) | Sampling identities; moment recovery and simultaneous envelopes; Hill-order anomaly; integer realizability; joint calibration; tank inference. |
| [Transfer and generation](manuscripts/transfer_generation.tex) | [PDF](https://github.com/long-mathematics/partial-population-inference/raw/refs/heads/main/pdf/transfer_generation.pdf) | Positive, signed, and dominated transfers; random-effort deficiency; fixed-size calibration and prediction; batch extraction. |
| [Additive cumulants and fixed-sample computation](research/master_identity_and_deletion.tex) | [PDF](https://github.com/long-mathematics/partial-population-inference/raw/refs/heads/main/pdf/master_identity_and_deletion.pdf) | Historical working note. Its countable-species proof is incorporated into the discovery paper, and its computational results into the transfer paper. |
| [Capture–recapture](manuscripts/capture_recapture.tex) | [PDF](https://github.com/long-mathematics/partial-population-inference/raw/refs/heads/main/pdf/capture_recapture.pdf) | Classical estimators; exact recovery and transfers; fixed-size and sequential intervals; repeated captures; independent-history calibration; sharp sensitivity bounds for heterogeneous detection odds. |
| [Classical data: discovery, recapture, and serial numbers](manuscripts/classical_data.tex) | [PDF](https://github.com/long-mathematics/partial-population-inference/raw/refs/heads/main/pdf/classical_data.pdf) | Certified continuum endpoints; normal calibration choices; 64 paired comparison summaries; ecological and vocabulary data; sunfish removals; conflicting taxi frequencies; historical serial-data availability. |
| [Overlapping batches](manuscripts/incidence_inference.tex) | [PDF](pdf/incidence_inference.pdf) | Exact risk, worst-case incidence geometry, fixed-sample confidence, future discovery paths and chronological inference. |
| [Exact logarithmic minimax rate for species prediction](manuscripts/unseen_species_minimax.tex) | [PDF](pdf/unseen_species_minimax.pdf) | Matching unrestricted minimax bounds; explicit weighted continuation estimator; fixed-sample and Poisson models. |
| [The leading minimax constant for species prediction](manuscripts/species_prediction_constant.tex) | [PDF](pdf/species_prediction_constant.pdf) | Matched Gaussian decision problem; strict nonlinear improvement; certified bounds and endpoint laws. |

Each paper develops the mathematics first and places its detailed comparison with prior work near the end, with brief citations at the points of use. See also the [literature audit](audit/LITERATURE.md), [mathematical and computational audit](audit/AUDIT.md), and [source provenance](provenance/SOURCES.md).

## Reproduce

Use Python 3.12 or later:

```sh
python -m pip install -r requirements-empirical.txt
make check
```

To run an individual verification suite, use `make check-discovery`, `make check-transfer`, `make check-new`, `make check-capture`, or `make check-minimax`. The suites include exact rational certificates, symbolic identities, and numerical checks.

To build all eight PDFs, install a TeX distribution with `latexmk` and the packages declared in the sources, then run:

```sh
make pdf
```

PDFs are written to `build/`, and the build checks the logs for errors, unresolved references, and layout warnings. Run `make publish-pdfs` to refresh the downloadable copies in [pdf/](pdf/README.md). CI checks their source and dependency hashes and independently rebuilds all eight papers; it also retains PDFs as build artifacts.

[src/partial_population/deletion.py](src/partial_population/deletion.py) implements log-domain population and prediction deletion scores and common-score effort optimization. The population polynomial takes O(n²) arithmetic operations and O(n) storage.

[projection.py](src/partial_population/projection.py) provides interval-arithmetic
outer projections for a fixed eight-direction region, with feasible witnesses
when available. [approximations.py](src/partial_population/approximations.py)
reproduces fixed-count and Poisson Good–Turing normal intervals and exposes a
general normal calibrator with declared target, variance, bias allowance, and
assumptions. [removals.py](src/partial_population/removals.py) handles known
removals through the changing hypergeometric kernel. These are choices within
the framework: certification is not required to reproduce a classical
approximation, and an approximation does not inherit a finite-sample guarantee.

```sh
PYTHONPATH=src python scripts/project_interval.py --n 1000 --fingerprint 50 --output build/example
PYTHONPATH=src python scripts/project_interval.py --verify build/example
PYTHONPATH=src python scripts/project_interval.py --n 1000 --fingerprint 50 20 --normal fixed_n --output build/normal
```

See the [projection guide](verification/projection/README.md),
[empirical replay guide](verification/empirical/README.md), and
[dataset provenance and terms](data/README.md). `make check-projection` tests
finite laws and calibration choices; `make check-empirical` replays all stored
certificates and paired cases without conic optimization. The original theory
suites can still use the smaller `requirements.txt` installation.

[src/partial_population/capture_recapture.py](src/partial_population/capture_recapture.py) supplies exact rational estimators, tail inversion with unbounded population search, signed transfers, and sequential e-values. See the [capture verification guide](verification/capture/README.md) and [audit](audit/CAPTURE_RECAPTURE.md) for the covered designs and limitations.

## Author and citation

Christopher D. Long. Please cite the relevant manuscript and its version; repository citation metadata is in [CITATION.cff](CITATION.cff). Original code and text are released under the [MIT license](LICENSE). Third-party data retain their [source terms](data/README.md).

[November inverse coupon intervals](research/inverse-coupon-intervals/proof.md) and [multiarea Good–Toulmin derivations and finite verifier](research/multiarea-good-toulmin/).

[Discovery moments, probability classes and their Hankel determinant](research/discovery-moments/).

[November research source archives and their verification commands](archive/2026-11-originals/).

[October 2026 research sources and verification code](research/2026-10/README.md).
