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

Given $n$ iid observations from an arbitrary unknown discrete distribution,
the minimax squared error for predicting the number of new species in
$m=\lfloor tn\rfloor$ additional observations satisfies

```math
R_{n,\lfloor tn\rfloor}\asymp_t
\frac{n^{2t/(t+1)}}{(\log n)^{(3t+1)/(t+1)}},
\qquad t>1\text{ fixed}.
```

The [minimax manuscript](manuscripts/unseen_species_minimax.tex)
([PDF](pdf/unseen_species_minimax.pdf)) proves matching bounds over all discrete
distributions and all estimators. A weighted analytic continuation estimator
attains the upper bound; indistinguishable intensity priors give the lower
bound. The theorem covers exact fixed sample sizes and the Poissonized model,
with constants uniform on compact subsets of $t\in(1,\infty)$.
The fixed-sample and Poissonized risks agree to relative error tending to
zero. Explicit Gaussian limit experiments give lower bounds for the leading
constant, and harmonic-measure optimization determines the best constant
within a regular family of weighted continuation estimators. For risk divided
by the rate displayed above, the proved bounds have these approximate values:

| Future ratio $t$ | Lower bound on the liminf | Upper bound on the limsup |
|---|---:|---:|
| $3/2$ | 5.7141 | 130.0042 |
| $2$ | 4.3923 | 86.6149 |
| $3$ | 3.7427 | 152.4211 |
| $5$ | 3.9531 | 735.1241 |

The defining integral expressions are exact; the displayed decimals are
numerical approximations. Selecting a continuation weight from an estimated
intensity profile strictly improves the fixed-weight upper constant; the
optimized profile bound gives the upper values displayed above. Existence and value
of the unrestricted leading minimax constant remain undetermined.

[Numerical checks and reproduction instructions](verification/unseen_species_minimax/)
are available through `make check-minimax`.

## Overlapping batches

The [incidence companion](manuscripts/incidence_inference.tex) derives an unbiased risk estimate for Poisson Good–Turing from shared observation histories, identifies the worst overlap at a fixed type budget, and gives a count-corrected estimator. It also gives a finite-sample interval for the expected number of new features in the next iid batch and a separate upper limit for the probability of any discovery. The [audit and usage examples](audit/INCIDENCE.md) describe which procedures need whole-batch histories, the known batch cap and the sampling design. The [original bridge handoff](research/incidence_bridge_transfer.md) records the starting point.

## Classical estimators and applications

| Estimator or method | Inferential target | Treatment in this repository |
|---|---|---|
| **Good–Turing** | Missing mass and discovery rate | Singleton identities, the fixed-sample size shift, and the exact Poissonized relation; joint calibration for realized missing mass. |
| **Good–Toulmin** | New species in a future sample | Discovery-curve extrapolation, prediction-error moments, and the exact logarithmic minimax rate for every fixed future ratio greater than one. |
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

Each paper develops the mathematics first and places its detailed comparison with prior work near the end, with brief citations at the points of use. See also the [literature audit](audit/LITERATURE.md), [mathematical and computational audit](audit/AUDIT.md), and [source provenance](provenance/SOURCES.md).

## Reproduce

Use Python 3.12 or later:

```sh
python -m pip install -r requirements-empirical.txt
make check
```

To run an individual verification suite, use `make check-discovery`, `make check-transfer`, `make check-new`, `make check-capture`, or `make check-minimax`. The suites include exact rational certificates, symbolic identities, and numerical checks.

To build all seven PDFs, install a TeX distribution with `latexmk` and the packages declared in the sources, then run:

```sh
make pdf
```

PDFs are written to `build/`, and the build checks the logs for errors, unresolved references, and layout warnings. Run `make publish-pdfs` to refresh the downloadable copies in [pdf/](pdf/README.md). CI checks their source and dependency hashes and independently rebuilds all seven papers; it also retains PDFs as build artifacts.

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
