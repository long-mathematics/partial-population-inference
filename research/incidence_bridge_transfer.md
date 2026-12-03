# Incidence-aware deletion and calibration transfer

Date: December 2, 2026.

Reviewed repository baseline: [519ff7d8ae83ac2455d736fa7348afdfcddcdf69](https://github.com/long-mathematics/partial-population-inference/commit/519ff7d8ae83ac2455d736fa7348afdfcddcdf69).

Status: exact sampling-kernel identities and a general positive-transfer argument. Constructing and evaluating useful joint-incidence scores is the next inference task. No conditional prediction coverage or stopping-time validity is claimed here.

## Purpose and provenance

This note connects the [roadmap](ROADMAP.md) and [master identity and deletion calculations](master_identity_and_deletion.tex) to the shared-event model in bounded-batch discovery. The catalyst was the two-arrival conditioning in Adam Guetz's [Cycles of Luce Permutations Along a Temperature Path](https://learnedresponselabs.github.io/papers/luce_cycles_temperature_path.html). The present claims use classical Poisson bridges and uniform deletion; they require none of that paper's cycle asymptotics.

Full bridge proofs, including several times and covariance formulas, are in the [incidence-bridges note](https://github.com/long-mathematics/bounded-batch-discovery/blob/main/extensions/incidence_bridges.md). The [central clock note](https://github.com/long-mathematics/luce-tsetlin-permutations/blob/main/notes/clock_augmentation_and_gamma_races.md) and [research handoff](https://github.com/long-mathematics/luce-tsetlin-permutations/blob/main/notes/clock_research_handoff.md) give the wider program. The ordinary Poisson ingredients are standard; see [Last and Penrose](https://doi.org/10.1017/9781316104477).

## 1. The observation unit is an entire batch

An observation is a batch type $C$, a subset of species or features. A single event contributes simultaneously to every feature in $C$. The observed record must retain the incidence set of each event, or an equivalent table $M_C$ of batch-type counts. Write

$$
M=\sum_C M_C,
\qquad
X_i=\sum_{C\ni i}M_C.
$$

The vector of marginal feature counts $(X_i)_i$ is generally insufficient for deleting whole observations.

For example, the records with batches $(1,2),(3)$ and with batches $(1,3),(2)$ both have two observations and all three feature counts equal to one. After retaining one uniformly chosen observation, their count PGFs are respectively

$$
\frac{z_1z_2+z_3}{2}
\quad\text{and}\quad
\frac{z_1z_3+z_2}{2}.
$$

Thus no kernel based only on those marginal counts can reproduce both joint deletion laws.

This data requirement matters for unknown-population models as well. A table of observed incidences does not supply the rates or incidence structure of unobserved batch types. Those must be part of the candidate model, constrained by explicit assumptions.

## 2. The exact deletion kernel

Given the complete observed record, retain a uniformly chosen indexed subset of $k$ of its $M$ batch occurrences, where $0\le k\le M$. Write $\boldsymbol M=(M_C)_C$ and let $B_C$ be the retained type counts. Their probability at a feasible vector $\boldsymbol b=(b_C)_C$ is

$$
K_{M,k}(\boldsymbol M,\boldsymbol b)=\frac{\prod_C\binom{M_C}{b_C}}{\binom Mk},
\qquad
\sum_Cb_C=k.
$$

The subscript $M$ denotes the sample size, and the vector argument records batch-type counts. Distinct occurrences of an identical type are still distinct sampled records.

The resulting feature counts $X_i^{[k]}=\sum_{C\ni i}B_C$ have PGF

$$
\mathbb E\left[\prod_i z_i^{X_i^{[k]}}\mid(M_C)_C\right]
\quad =
\frac{[y^k]\prod_C\left(1+y\prod_{i\in C}z_i\right)^{M_C}}
{\binom Mk}.
$$

To prove the formula, choose $b_C$ of the $M_C$ indexed occurrences separately for each batch type and expand the product. Its coefficient counts each retained indexed subset once. Dividing by the number of such subsets gives the probability.

This identity extends the sampling kernel behind the existing ordinary-label deletion polynomial. It does not inherit that polynomial's $O(M^2)$ arithmetic bound: the incidence PGF is multivariate, and useful statistics may require a large state space.

## 3. A rate-free temporal bridge

Suppose independent Poisson processes of rates $\alpha_C$ generate the batch types, and the observation horizon is a fixed $T$. Conditional on $M_C=N_C(T)$, each of the $M_C$ event times is uniform on $(0,T)$, independently of the other event times and the other batch types.

At time $uT$, the retained batch counts are conditionally independent $\mathrm{Bin}(M_C,u)$ variables. The feature-count PGF is

$$
\prod_C\left(1-u+u\prod_{i\in C}z_i\right)^{M_C}.
$$

Conditioning further on the total number retained being $k$ gives exactly the deletion kernel above. A common collection of uniform event times also produces all historical time points jointly; independently rethinning for each time would change that joint law.

The endpoint-conditioned kernel is independent of the rates. Conditioning away the terminal counts also removes the information about rates carried by those counts. The bridge supplies an exact transfer or conditional-experiment kernel, not by itself an estimator of the missing population.

## 4. What calibration transfers immediately

The following elementary argument makes the next inference task precise. Let batch observations be independent and identically distributed from a candidate law $q$ on batch types. Let $D_M$ be a fixed-size record of $M$ batches, and let $K_{M,k}g_k(D_M)$ be the average of a nonnegative score $g_k$ over all retained indexed $k$-subsets. Scores here are symmetric functions of the retained record; chronological scores would require keeping the corresponding ordering.

By exchangeability, each indexed $k$-subset has the same law as $k$ independent observations from $q$. Consequently,

$$
\mathbb E_q[K_{M,k}g_k(D_M)]=\mathbb E_{q,k}[g_k].
$$

Now suppose an already constructed Poisson-experiment score satisfies

$$
\sum_{k=0}^{\infty}\pi_\tau(k)\mathbb E_{q,k}[g_k]\le1,
\qquad
\pi_\tau(k)=e^{-\tau}\frac{\tau^k}{k!}.
$$

Then the fixed-size statistic

$$
H_{M,\tau}(D_M)
\quad =
\sum_{k=0}^{M}\pi_\tau(k)K_{M,k}g_k(D_M)
$$

has expectation at most one under $q$.

**Proof.** Take expectations term by term, use the exchangeability identity, and compare the truncated nonnegative sum with the full Poisson-calibrated sum.

This is the positive dominated-transfer mechanism already used in [the master identity note](master_identity_and_deletion.tex). The retained Poisson probabilities must not be renormalized after truncation. For every candidate $q$, a candidate-dependent score with the stated expectation bound gives the corresponding e-value. Candidate acceptance regions then have the usual fixed-experiment coverage.

The unsolved part is to construct a useful and computable score for overlapping features. Independent batch clocks do not make thresholded feature counts independent. A sum of species-wise cumulants is generally the wrong Poisson normalizer when those features share batches.

## 5. Boundaries of the inference claim

The kernel preserves expectation identities for integrable scores, and preserves nonnegative calibration through the displayed dominated-transfer argument. Several additional conclusions need their own proofs:

- Coverage is under the specified sampling experiment. It is not automatically coverage conditional on the realized observed record.
- Fixed-horizon validity does not give validity at an arbitrary stopping time. A sequential claim requires a suitable test supermartingale, e-process, or another explicit stopping-valid argument.
- Maximizing over deletion scores or time parameters after observing data is not justified by the transfer formula. The existing common-score normalization theorem applies only when its common-score hypotheses hold.
- Signed inversion kernels preserve appropriate expectation identities, but do not automatically preserve nonnegative e-values or useful variation bounds.
- Novelty prediction requires a precisely stated future experiment and a correction for features lost by deletion. For overlapping batches, the existing ordinary-label correction must be rechecked against the actual incidence model.

The score, target, observation scheme, and parameter class therefore need to be fixed together. “Population size”, unseen feature mass, and the number of future new features are different targets with different normalizers and correction terms.

## 6. Agent launch brief

**Task A: a finite incidence-aware transfer module.** Start from the exact kernel, without an asymptotic approximation. Specify whether the input is the full event list or its batch-count table.

Completion criteria:

1. Enumerate all retained indexed subsets in small records and verify every coefficient against the kernel, including repeated types and the two-record counterexample.
2. Verify the iid subsample expectation identity by enumeration under several finite candidate batch laws.
3. Choose a nonnegative finite Poisson score with a directly evaluable joint-incidence normalizer and verify the transferred expectation bound exactly in small models.
4. Identify a computational regime with a proved complexity bound. Avoid attributing the ordinary-label quadratic bound to unrestricted overlap.

**Task B: one calibrated population or novelty procedure.** Choose one target and one explicit family of incidence laws. Derive its Poisson score, then apply the positive transfer argument. If the intended target includes future novelty, specify the future sample design and derive the deletion-loss correction.

Completion requires a theorem with all sampling and integrability assumptions, an implementation with independently checked small examples, and a comparison with the corresponding ordinary-label method on matched targets. A formula for the kernel alone does not complete an inference procedure.

Record separately whether the procedure gives fixed-experiment coverage, conditional coverage, or stopping-valid coverage. Preserve the existing manuscripts until a reviewed result warrants incorporating the new model.
