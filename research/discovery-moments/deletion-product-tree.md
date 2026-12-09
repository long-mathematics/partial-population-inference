# Computing all coefficients of the deletion statistic

November 2026 arithmetic-circuit corollary. Its running-time bound assumes the field multiplication cost stated below.

Our [additive-cumulant and deletion manuscript](https://github.com/long-mathematics/partial-population-inference/blob/main/research/master_identity_and_deletion.tex) already expresses the deletion statistic through

$$
P_\lambda(z)
=
\prod_{i=1}^{D}
\left(
\sum_{j=0}^{X_i}
\binom{X_i}{j}e^{\lambda_j}z^j
\right),
\qquad
\sum_{i=1}^{D}X_i=n,
$$

with $\lambda_0=0$. Its coefficient identity is

$$
[z^k]P_\lambda(z)
=
\sum_{\substack{I\subseteq[n]\\ |I|=k}}
e^{\lambda^\top\Phi(S_I)}.
$$

The manuscript and [current implementation](https://github.com/long-mathematics/partial-population-inference/blob/main/src/partial_population/deletion.py) use sequential convolution, with an $O(n^2)$ arithmetic bound.

### What the new theorem supplies

OpenAI’s formal polynomial-multiplication result gives, for every $\varepsilon>0$, circuits of size

$$
M(n)
=
O_\varepsilon\!\left(
n(1+\log n)^{1/2+\varepsilon}
\right)
$$

over every field. The formalization catalogue explicitly includes this upper bound using integer-coefficient circuits that specialize to every field. 

### Our derived consequence

Multiply the factors of $P_\lambda$ through a balanced product tree.

At each level, the sum of their degrees is at most $n$. There are $O(\log(D+1))$ levels. Thus, treating the coefficient weights as supplied field elements, all coefficients can be computed with

$$
O_\varepsilon\!\left(
n(1+\log n)^{1/2+\varepsilon}\log(D+1)
\right)
$$

arithmetic gates. Since $D\le n$, this gives

$$
\boxed{
O_\varepsilon\!\left(
n(1+\log n)^{3/2+\varepsilon}
\right).
}
$$

This is a direct corollary for an actual statistic in our repository.

There is an analogous extension to the bivariate lost-species polynomial

$$
A(z,w)
=
\prod_{i=1}^{D}
\left(
w+\sum_{j=1}^{X_i}
\binom{X_i}{j}e^{\lambda_j}z^j
\right).
$$

Substituting $w=z^{n+1}$ encodes its coefficients without collisions. A product tree then gives a corresponding nearly linear arithmetic-circuit bound in the $O(nD)$ rectangular coefficient-array size, followed by the existing summation against future-sample weights.

Three distinctions matter here:

- **The product-tree improvement is already useful with conventional fast multiplication.** The new paper further improves its logarithmic exponent.
- **This is an arithmetic-circuit statement.** It does not by itself give a uniform implementation with the same bit complexity.
- **Our current log-domain implementation addresses numerical range.** A faster implementation would need its own rounding and enclosure analysis; the algebraic circuit theorem supplies no stability guarantee.

This is nevertheless a much firmer opportunity than “fast Fourier transforms might help some probability calculations.” We have identified the exact polynomial, the existing complexity statement, and the resulting improved bound.
