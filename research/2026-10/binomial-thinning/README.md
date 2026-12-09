# A positive-count measure invariant under binomial thinning

The October 2026 “Ant population estimation” discussion derived the following identity and its posterior interpretation. Let $N\ge1$ have the (improper) measure with mass $1/N$, and suppose that each of its members is observed independently with probability $0<p\le1$. Write $K$ for the observed count.

For every $k\ge1$ the mass assigned to $K=k$ is
$$
\sum_{N=k}^{\infty}\frac1N\binom Nk p^k(1-p)^{N-k}=\frac1k.
$$

To see this, put $N=k+h$ and use
$\binom{k+h}{k}/(k+h)=\binom{k+h-1}{h}/k$. The remaining series is the negative-binomial series
$\sum_{h\ge0}\binom{k+h-1}{h}x^h=(1-x)^{-k}$ evaluated at $x=1-p$.

Dividing the summand by $1/k$ gives the conditional mass of $H=N-k$,
$$
\Pr(H=h\mid K=k)=\binom{k+h-1}{h}p^k(1-p)^h,\qquad h\ge0.
$$
Its probability generating function is $(p/(1-(1-p)z))^k$. Differentiating at $z=1$ gives $\mathbb E[N\mid K=k]=k/p$ and $\operatorname{Var}(N\mid K=k)=k(1-p)/p^2$. These formulas specify the model assumption behind the estimate. The unconditioned mass on the positive integers is infinite.

Run `python check_thinning.py` for an independent recovery-time check of the coefficient identity and the generating-series recurrence, using integer and rational arithmetic.
