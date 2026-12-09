# Multiarea identities and prediction error

## 2. An exact two-area Good–Toulmin formula

Suppose species $i$ has independent initial counts

$$
X_i\sim\operatorname{Pois}(\lambda_i),
\qquad
Y_i\sim\operatorname{Pois}(\mu_i).
$$

Collect additional samples with Poisson means $t\lambda_i$ in area A and $s\mu_i$ in area B, where $t,s\ge0$.

Define the joint fingerprint

$$
\Phi_{jk}=\#\{i:X_i=j,\ Y_i=k\}.
$$

Let $U_{t,s}^{\mathrm{shared}}$ count the species that become newly observed in both areas.

Their expected number is

$$
\begin{aligned}
\mathbb E U_{t,s}^{\mathrm{shared}}
=\sum_i\bigl[
&(1-e^{-(1+t)\lambda_i})
 (1-e^{-(1+s)\mu_i})\\
-& (1-e^{-\lambda_i})(1-e^{-\mu_i})
\bigr].
\end{aligned}
$$

Now define

$$
\boxed{
\widehat U_{t,s}^{\mathrm{shared}}
=
\sum_{j,k\ge1}
\left[
(-t)^j(-s)^k-(-t)^j-(-s)^k
\right]\Phi_{jk}.
}
\tag{1}
$$

**Theorem.** For every finite population and all $t,s\ge0$,

$$
\boxed{
\mathbb E\widehat U_{t,s}^{\mathrm{shared}}
=
\mathbb E U_{t,s}^{\mathrm{shared}}.
}
$$

The sum in (1) is finite on every observed sample.

### Proof by inclusion–exclusion

Let $D_A,D_B,D_{A\cup B}$ be the numbers of species observed in A, B, and their union. The number observed in both areas is exactly

$$
S=D_A+D_B-D_{A\cup B}.
$$

Taking differences between the enlarged and initial samples,

$$
U^{\mathrm{shared}}
=
U_A+U_B-U_{A\cup B},
$$

where each term is the corresponding increase in observed distinct species.

Apply the ordinary Good–Toulmin estimator to $U_A$ and $U_B$, and the 2017 multipopulation estimator to $U_{A\cup B}$.

All fingerprint contributions with $j=0$ or $k=0$ cancel. For $j,k\ge1$, the surviving coefficient is exactly

$$
(-t)^j(-s)^k-(-t)^j-(-s)^k.
$$

Each constituent estimator is unbiased under independent Poisson sampling, so their combination is unbiased.

This completes the proof.

**An unexpected feature:** The estimator depends only on species already observed in *both* areas. Species observed in just one area provide no direct contribution to this particular unbiased linear estimator, even though they can become newly shared in the future.

This is a consequence of the exact cancellation, not a claim that those observations contain no useful information for biased or model-constrained estimation.

## 3. The formula extends to arbitrarily many areas

The inclusion–exclusion proof gives a particularly clean generalization.

Let there be $d\ge1$ areas. For species $i$, let its initial count in area $a$ be an independent Poisson random variable with mean $\lambda_{ia}$, and let the future effort be $t_a$ times the initial effort.

Write

$$
\Phi_{\boldsymbol j}
=
\#\{i:X_{ia}=j_a\text{ for every }a\}.
$$

A species is newly shared if it becomes observed in every area but was not previously observed in every area.

Define

$$
\boxed{
\widehat U_{\boldsymbol t}^{(d)}
=
\sum_{j_1,\ldots,j_d\ge1}
\left[
\prod_{a=1}^{d}\left(1-(-t_a)^{j_a}\right)-1
\right]\Phi_{j_1,\ldots,j_d}.
}
\tag{2}
$$

The same proof by inclusion–exclusion establishes

$$
\boxed{
\mathbb E\widehat U_{\boldsymbol t}^{(d)}
=
\mathbb E U_{\boldsymbol t}^{(d)}.
}
$$

This holds for arbitrary nonnegative extrapolation ratios and does not require identical abundance distributions across the areas.

There is another useful feature: the weights are determined entirely by the observed joint count vector and the extrapolation ratios. Computing the estimator requires one pass through the observed species, rather than enumerating all possible species or all $2^d-1$ nonempty area subsets.

## 4. A stronger result: exact mean-square prediction error

We can obtain much more than unbiasedness.

For two areas, write

$$
c_{jk}=(-t)^j(-s)^k-(-t)^j-(-s)^k.
$$

Under independent Poisson sampling, the squared prediction error satisfies the exact identity

$$
\boxed{
\mathbb E\left[
(\widehat U_{t,s}^{\mathrm{shared}}-U_{t,s}^{\mathrm{shared}})^2
\right]
=
\mathbb E\left[
\sum_{j,k\ge1}c_{jk}^{\,2}\Phi_{jk}
\right]
+\mathbb E U_{t,s}^{\mathrm{shared}}.
}
\tag{3}
$$

This is an identity for prediction of the *realized future number* of newly shared species, not merely estimation of its unconditional expectation.

### Proof

For each species, let $H_i$ be its contribution to the estimator and $Z_i$ its indicator of becoming newly shared.

The crucial observation is

$$
H_iZ_i=0
$$

on every outcome: $H_i$ can be nonzero only when that species was already observed in both areas, while $Z_i=1$ requires it not to have been shared beforehand.

The unbiasedness identity holds species by species:

$$
\mathbb EH_i=\mathbb EZ_i.
$$

Since species contributions are independent under Poissonization, their centered prediction errors are independent and have mean zero. Therefore,

$$
\begin{aligned}
\mathbb E(\widehat U-U)^2
&=\sum_i\mathbb E(H_i-Z_i)^2\\
&=\sum_i\bigl(\mathbb EH_i^2+\mathbb EZ_i\bigr),
\end{aligned}
$$

which is exactly (3).

For short-horizon extrapolation $0\le t,s\le1$, we have $-1\le c_{jk}\le3$. Hence, if the initial total Poisson sampling intensities are $n_A,n_B$,

$$
\boxed{
\mathbb E(\widehat U-U)^2
\le 9\min(n_A,n_B)+tn_A+sn_B.
}
\tag{4}
$$

Thus, the estimator comes with a distribution-free, nonasymptotic prediction-error bound. No minimum species probability is needed.

## 5. Equal-effort extrapolation produces an exact parity theorem

The special case $t_a=1$ for every area is particularly elegant.

Let $H_{\mathrm{all}}$ be the number of species observed at least once in every area. Let $H_{\mathrm{odd}}$ be the number observed an **odd positive number of times in every area**.

Then (2) simplifies to

$$
\boxed{
\widehat U^{(d)}
=
2^d H_{\mathrm{odd}}-H_{\mathrm{all}}.
}
\tag{5}
$$

For two areas,

$$
\boxed{
\widehat U^{(2)}
=
4H_{\mathrm{odd,odd}}-H_{\mathrm{shared}}.
}
$$

Even more strikingly, define

$$
\rho_i=\prod_{a=1}^d(1-e^{-2\lambda_{ia}}).
$$

Then the prediction error has the exact distributional representation

$$
\boxed{
\widehat U^{(d)}-U^{(d)}
\ \overset{d}{=}\
\sum_i B_i(2^d C_i-1),
}
\tag{6}
$$

where all variables on the right can be chosen independently, with

$$
B_i\sim\operatorname{Bernoulli}(\rho_i),
\qquad
C_i\sim\operatorname{Bernoulli}(2^{-d}).
$$

In particular,

$$
\boxed{
\operatorname{Var}(\widehat U^{(d)}-U^{(d)})
=
(2^d-1)\sum_i\rho_i.
}
\tag{7}
$$

For two areas this becomes

$$
\mathbb E(\widehat U-U)^2
=
3\sum_i(1-e^{-2\lambda_i})(1-e^{-2\mu_i}).
$$

### Why the distributional representation works

At equal effort, a species contributes $2^d-1$ to the prediction error if its original count is odd in every area. It contributes $-1$ if it is already shared with some even positive count, or if it becomes newly shared. Otherwise it contributes zero.

The probability of the positive error is

$$
2^{-d}\rho_i.
$$

Unbiasedness forces the probability of error $-1$ to be $(1-2^{-d})\rho_i$. This proves (6).

One consequence is an observable unbiased estimator of the total mean-square prediction error:

$$
\boxed{
\widehat R=
2^d(2^d-1)H_{\mathrm{odd}}.
}
$$

For two areas, simply

$$
\widehat R=12H_{\mathrm{odd,odd}}.
$$

This is an exact expectation identity, not a guaranteed upper bound on the realized squared error.

I independently checked the formulas by summing Poisson probabilities numerically for multiple heterogeneous two- and three-area examples. The expectation identities and closed-form second moments agreed to floating-point precision.

The parity identity is an especially clean structural consequence of the multiarea formula. Its independent mathematical novelty still requires a more exhaustive literature comparison.

## 6. A distribution-free binomial pivot

The parity theorem yields something stronger than a mean-square bound: **an exact finite-sample prediction procedure under equal-effort Poisson sampling**.

Let $S_{\mathrm{final}}$ be the number of species observed in every area after both the initial and future samples have been collected. Thus,

$$
U^{(d)}=S_{\mathrm{final}}-H_{\mathrm{all}}.
$$

Conditional on the combined initial-plus-future counts, each observation in an area has probability $1/2$ of belonging to the initial sample, by Poisson splitting.

For any species with a positive combined count in an area, its initial count is odd with probability exactly $1/2$. These parity events are conditionally independent across species and areas.

Consequently,

$$
\boxed{
H_{\mathrm{odd}}
\mid S_{\mathrm{final}}=K
\sim\operatorname{Binomial}(K,2^{-d}).
}
\tag{8}
$$

This is an exact distributional identity. The binomial parameter is known and does not depend on any species abundance.

It also explains the error representation above, because

$$
\widehat U^{(d)}-U^{(d)}
=
2^dH_{\mathrm{odd}}-S_{\mathrm{final}}.
$$

### Exact prediction intervals by binomial inversion

Let $C=H_{\mathrm{odd}}$, $H=H_{\mathrm{all}}$, and $p=2^{-d}$.

For a proposed final shared-species count $K$, calculate the two binomial tail probabilities

$$
F_K(C)=\Pr\{\operatorname{Bin}(K,p)\le C\},
$$

$$
G_K(C)=\Pr\{\operatorname{Bin}(K,p)\ge C\}.
$$

Define the accepted integers by

$$
\mathcal K_\alpha(C)=
\left\{
K\ge0:
F_K(C)>\frac{\alpha}{2},
\quad
G_K(C)>\frac{\alpha}{2}
\right\}.
$$

The usual superuniformity of discrete tail probabilities gives

$$
\boxed{
\Pr\{S_{\mathrm{final}}\in\mathcal K_\alpha(C)\}
\ge1-\alpha.
}
$$

Therefore,

$$
\boxed{
\mathcal I_\alpha
=
\{K-H:K\in\mathcal K_\alpha(C),\ K\ge H\}
}
\tag{9}
$$

is a finite-sample-valid prediction set for the future number of newly shared species. An empty set can be replaced by a vacuous set if an interval must always be reported.

The set of accepted $K$'s is an interval of integers, because the two binomial tails move monotonically in opposite directions as $K$ increases.

**This requires no estimator of the underlying species abundance distribution and no lower bound on rare-species probabilities.**

There are important limitations. Coverage is unconditional over the initial and future sampling experiments; it is not conditional coverage given the complete initial fingerprint. The exact binomial pivot also relies on equal Poisson efforts for the initial and future sampling periods in every area.

Nevertheless, it is considerably stronger than merely deriving the unbiased multiarea Good–Toulmin series.

For example, with two areas, $p=1/4$. If no species has been observed an odd number of times in both areas, the upper bound on $S_{\mathrm{final}}$ at 95% confidence satisfies

$$
(3/4)^K>0.025,
$$

giving $K\le12$. This example is a bound on the *final observed shared richness*, not on the total number of truly shared species in the populations.

## 7. What happens for fixed sample sizes?

There is an important obstruction: the estimator in (1) is exactly unbiased in the independent Poisson model, but an analogous universally unbiased estimator generally cannot exist when initial and future sample sizes are fixed.

We can prove this.

Consider two species. Area B contains only species 2, while area A assigns probabilities $x$ and $1-x$ to species 1 and 2.

Take $n$ initial observations in area A and $r\ge1$ additional observations.

The probability that species 2 becomes newly shared is

$$
\Pr(U=1)=x^n(1-x^r).
$$

This polynomial has degree $n+r$.

But the expectation of any statistic computed from only the $n$ initial observations is a polynomial in $x$ of degree at most $n$.

Therefore, no statistic of the initial fixed-size sample can be unbiased for this target for every $x\in(0,1)$.

**Thus exact Poisson unbiasedness and exact fixed-sample unbiasedness must remain distinct claims.**

Our repository provides a way around this for interval inference: use the joint Poisson cumulant and condition on the prescribed sample totals to construct conservative but valid fixed-sample e-values.

For finitely many positive joint-fingerprint coordinates, the required species-level transform takes the explicit form

$$
\begin{aligned}
M_i(\theta,\eta)=1
&+\sum_{j,k\ge1}
\Pr(X_i=j,Y_i=k)(e^{\theta_{jk}}-1)\\
&+\Pr(Z_i=1)(e^\eta-1),
\end{aligned}
$$

where $Z_i$ indicates that species $i$ becomes newly shared. The two event types appearing in this expression are disjoint.

Consequently,

$$
\log\mathbb E e^{\theta\cdot\Phi+\eta U}
=\sum_i\log M_i(\theta,\eta).
$$

This is an additive functional of the unknown bivariate population counting measure.

It supplies the ingredients for our existing joint calibration and finite-dimensional moment projection framework. The resulting fixed-sample procedures would have unconditional finite-sample coverage, but sharp interval width and efficient certified optimization remain to be established.
