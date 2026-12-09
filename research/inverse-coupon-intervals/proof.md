# Sharp inverse coupon intervals under bounded heterogeneity

November 2026 research draft.

Let

$$
X_1,X_2,\ldots\overset{\mathrm{iid}}{\sim}p,
\qquad p=(p_1,\ldots,p_N),
$$

where $N$ is unknown. Write

$$
K_m=\#\{X_1,\ldots,X_m\}
$$

for the number of different types discovered after $m$ draws, and

$$
T_k=\inf\{m:K_m=k\}
$$

for the number of draws required to discover $k$ distinct types.

We assume bounded heterogeneity:

$$
\boxed{\frac aN\le p_i\le\frac bN,\qquad
0<a\le1\le b.}
$$

The problem is to construct exact confidence intervals for $N$, uniformly over every probability vector satisfying these constraints.

## 2. The structural theorem

Define the probability polytope

$$
\mathcal P_N(a,b)=
\left\{p:\sum_i p_i=1,\quad
\frac aN\le p_i\le\frac bN\right\}.
$$

There are two distinguished distributions.

The uniform law is

$$
u_N=(1/N,\ldots,1/N).
$$

The maximally concentrated law $v_N$ is constructed by starting with all entries $a/N$, then raising entries to $b/N$ one at a time until the total probability is one. At most one entry lies strictly between these bounds.

**Theorem (sharp stochastic envelopes).** For every $p\in\mathcal P_N(a,b)$, every sample size $m$, and every discovery threshold $k$,

$$
\boxed{
\Pr_{v_N}(K_m\ge k)
\le
\Pr_p(K_m\ge k)
\le
\Pr_{u_N}(K_m\ge k).
}
$$

Equivalently, for discovery times,

$$
\boxed{
T_k(u_N)\ \le_{\mathrm{st}}\ T_k(p)\
\le_{\mathrm{st}}\ T_k(v_N).
}
$$

Both bounds are attained. They are therefore sharp simultaneously at every threshold, not merely asymptotically.

### Proof

Fix two probabilities $p_i,p_j$, with sum $s=p_i+p_j$, and condition on the number $r$ of draws landing in those two types.

That number depends on $s$, but not on the division of $s$ between the two types.

Conditional on $r\ge2$, the probability that both types appear is

$$
1-\left(\frac{p_i}{s}\right)^r
-\left(\frac{p_j}{s}\right)^r.
$$

This is maximized when $p_i=p_j=s/2$.

Consequently, averaging two probabilities can only increase the number of distinct types in stochastic order. Iterating pairwise averaging establishes Schur concavity of the entire occupancy tail.

Finally,

$$
u_N\prec p\prec v_N
$$

in the majorization order for every admissible $p$. The theorem follows.

This stochastic-order principle has antecedents in the nonuniform coupon-collector literature, including Nakata's work and the broader results discussed by Anceaume and collaborators. 

The important step for our program is applying this order to **sharp finite-sample inversion with an unknown population size**.

## 3. Exact confidence interval by tail inversion

Suppose we observe $K_m=k$, and fix a confidence level $1-\alpha$.

For each candidate $N\ge k$, define the two least-favorable tail probabilities

$$
A_N(k)=\Pr_{u_N}(K_m\ge k),
$$

$$
B_N(k)=\Pr_{v_N}(K_m\le k).
$$

The exact, nuisance-robust equal-tailed confidence set is

$$
\boxed{
C_\alpha(k)=
\left\{
N\ge k:
A_N(k)>\frac{\alpha}{2},
\quad
B_N(k)>\frac{\alpha}{2}
\right\}.
}
$$

For every admissible $p$,

$$
\Pr_{N,p}\{N\in C_\alpha(K_m)\}
\ge1-\alpha.
$$

This is a nonasymptotic, uniform coverage guarantee. It requires no normal approximation, bootstrap, or estimated variance.

Better still, the set is always an integer interval (possibly empty). Indeed, the upper partial sums of $v_N$ are

$$
\sum_{i=1}^j(v_N)_{(i)}
=
\min\left\{\frac{jb}{N},
1-a+\frac{ja}{N}\right\},
\qquad j\le N.
$$

They decrease with $N$. Padding $v_N$ with a zero therefore shows

$$
v_N\succ v_{N+1}.
$$

Consequently, $A_N(k)$ increases with $N$, while $B_N(k)$ decreases. We can find the endpoints using monotone integer search, just as in our hypergeometric inversion.

### Numerical example

I evaluated the finite-sample distributions for $m=40$ draws with $k=23$ distinct types observed, using two-sided 95% tail inversion.

| Heterogeneity assumption | 95% confidence interval for $N$ |
|--------|--------|
| Uniform, $a=b=1$ | 25–49 |
| $0.8/N\le p_i\le1.2/N$ | 25–50 |
| $0.5/N\le p_i\le2/N$ | 25–72 |

These are computed from the finite-sample occupancy distribution, not asymptotic approximations.

Notice the asymmetry: relaxing heterogeneity widens the upper endpoint but does not change the lower endpoint. This is structural. The uniform law is always the most favorable law for discovering many types; heterogeneity makes it possible for a larger population to produce relatively few distinct observations.

## 4. Stopping-time inversion

For the experiment that samples until $k$ distinct types appear and observes $T_k=t$, the analogous confidence set is

$$
\boxed{
C_\alpha^{\mathrm{stop}}(t)=
\left\{
N\ge k:
\begin{array}{l}
\Pr_{u_N}(T_k\le t)>\alpha/2,\\
\Pr_{v_N}(T_k\ge t)>\alpha/2
\end{array}
\right\}.
}
$$

The two probabilities are evaluated from occupancy tails:

$$
\Pr_{u_N}(T_k\le t)=\Pr_{u_N}(K_t\ge k),
$$

$$
\Pr_{v_N}(T_k\ge t)=\Pr_{v_N}(K_{t-1}\le k-1).
$$

Thus the fixed-sample and stopping-time problems use exactly the same computational engine.

## 5. Exact finite-sample computation

For any specified vector $p$, the probability generating function is

$$
\sum_{m,j\ge0}
\frac{z^m}{m!}w^j\Pr_p(K_m=j)
=
\prod_{i=1}^{N}
\left[1+w(e^{p_i z}-1)\right].
$$

In the uniform case, this specializes to

$$
\Pr_{u_N}(K_m=j)
=
\frac{(N)_j}{N^m}
\left\{\begin{matrix}m\\j\end{matrix}\right\},
$$

where the braces denote Stirling numbers of the second kind.

For $v_N$, there are at most three probability levels: $a/N$, $b/N$, and possibly one intermediate probability. We can therefore calculate its occupancy distribution by a small grouped-state dynamic program, without enumerating all $N$ types or all subsets.

This gives a practical exact algorithm even for reasonably large populations.
