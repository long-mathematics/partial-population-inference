# Multiarea Good–Toulmin extrapolation

November 2026 working note. The lower bound invokes the support-size lower bound specified in the proof. The finite verifier accompanies the exact multiarea identities in the companion derivation.

## 1. Main theorem

Fix $d\ge2$ areas and a common countable species set. In area $a$, let $p^{(a)}$ be an arbitrary discrete probability distribution.

Initially, sample independently at Poisson effort $n$ in each area. Subsequently, sample at additional Poisson effort $tn$ in each area.

Let

$$
U_{d,n,t}
=
\#\{\text{species newly observed in every area}\}.
$$

Here *newly shared* means observed in all $d$ areas after the additional sampling, but not observed in all areas beforehand.

Define the minimax normalized prediction risk

$$
\mathcal R_{d,n}(t)
=
\inf_{\widehat U}
\sup_{p^{(1)},\ldots,p^{(d)}}
\frac{\mathbb E(\widehat U-U_{d,n,t})^2}
{(dnt)^2}.
$$

The infimum is over all estimators based on the initial samples, including randomized estimators.

**Theorem (Sharp logarithmic horizon).** For each fixed integer $d\ge2$:

1. For all $n\ge1$ and $t\ge1$,

$$
\boxed{
\mathcal R_{d,n}(t)
\le C_d(dn)^{-1/t},
\qquad
C_d=5\cdot4^{d-1}-2^d.
}
\tag{1}
$$

2. For every $c>0$, there are constants $\kappa_{d,c}>0$ and $n_0(d,c)$ such that

$$
\boxed{
\mathcal R_{d,n}(t)\ge\kappa_{d,c}
\quad
(n\ge n_0,\ t\ge c\log n).
}
\tag{2}
$$

The lower bound holds even when all $d$ areas have exactly the same unknown distribution.

Consequently, for any sequence $t_n\ge1$,

$$
\boxed{
\mathcal R_{d,n}(t_n)\longrightarrow0
\quad\Longleftrightarrow\quad
t_n=o(\log n).
}
\tag{3}
$$

Thus the logarithmic horizon is both achievable and necessary for uniform relative mean-square consistency.

The theorem is **sharp in its extrapolation threshold**. It does not claim the optimal numerical constant or a matching minimax risk exponent for every finite $n,t$.

## 2. Construction of the estimator

For every nonempty subset $J\subseteq[d]$, aggregate the initial observations from all areas in $J$.

Let

$$
\Phi_{J,k}
=
\#\{\text{species observed exactly }k
\text{ times across the areas in }J\}.
$$

Choose $L\sim\operatorname{Pois}(r)$, independently as an auxiliary smoothing variable, and put

$$
q_k=\Pr(L\ge k).
$$

Define the smoothed Good–Toulmin statistic

$$
\widehat V_J
=
-\sum_{k\ge1}(-t)^kq_k\Phi_{J,k}.
$$

The proposed estimator is

$$
\boxed{
\widehat U_{d,n,t}
=
\sum_{\varnothing\ne J\subseteq[d]}
(-1)^{|J|+1}\widehat V_J.
}
\tag{4}
$$

This is computable entirely from the initial observations.

The key identity is pathwise inclusion–exclusion. If $V_J$ denotes the number of species newly observed in the union of areas $J$, then

$$
\boxed{
U_{d,n,t}
=
\sum_{\varnothing\ne J\subseteq[d]}
(-1)^{|J|+1}V_J.
}
\tag{5}
$$

Hence estimating newly shared species reduces to estimating ordinary novelty in the unions of subsets of areas.

For two areas, the estimator simplifies to

$$
\widehat U_{2,n,t}
=
\sum_{j,k\ge1}
\left[
(-t)^{j+k}q_{j+k}
-(-t)^jq_j
-(-t)^kq_k
\right]\Phi_{jk}.
\tag{6}
$$

Only species already observed in both areas contribute to this particular linear estimator.

## 3. A strengthened one-population smoothing lemma

The following lemma supplies the quantitative estimate.

**Lemma.** Suppose a Poisson sample has mean size $m$, followed by an independent sample at effort $tm$, where $t\ge1$. Let $V$ be the number of newly observed species and let

$$
\widehat V_r=-\sum_{k\ge1}(-t)^k\Pr(L\ge k)\Phi_k,
\qquad L\sim\operatorname{Pois}(r).
$$

Then

$$
\boxed{
|\mathbb E(\widehat V_r-V)|
\le tm\,e^{-r}
}
\tag{7}
$$

and

$$
\boxed{
\operatorname{Var}(\widehat V_r-V)
\le m e^{2r(t-1)}+tm.
}
\tag{8}
$$

### Proof of the bias bound

Consider one species with initial Poisson mean $\lambda$. Its future novelty probability is

$$
g(\lambda)=e^{-\lambda}(1-e^{-t\lambda}).
$$

Let

$$
S_\ell(-x)=\sum_{j=0}^{\ell}\frac{(-x)^j}{j!}.
$$

The difference between the estimator's expected contribution and the target expectation is

$$
b_r(\lambda)
=
e^{-\lambda}
\left[
e^{-t\lambda}-\mathbb ES_L(-t\lambda)
\right].
$$

Taylor's integral remainder gives

$$
e^{-x}-S_\ell(-x)
=
- \int_0^x e^{-(x-u)}
\frac{(-u)^\ell}{\ell!}\,du.
$$

For Poisson smoothing,

$$
\mathbb E\frac{(-u)^L}{L!}
=
e^{-r}J_0(2\sqrt{ru}),
$$

where $J_0$ is the Bessel function of the first kind.

Since $|J_0(z)|\le1$ for real $z$,

$$
\begin{aligned}
|b_r(\lambda)|
&\le e^{-\lambda-r}
\int_0^{t\lambda}e^{-(t\lambda-u)}\,du\\
&=e^{-r}g(\lambda).
\end{aligned}
$$

Summing over all species,

$$
|\mathbb E(\widehat V_r-V)|
\le e^{-r}\mathbb EV
\le tm e^{-r}.
$$

This proves (7).

Notice that the intermediate result is stronger:

$$
\boxed{
|\mathbb E(\widehat V_r-V)|
\le e^{-r}\mathbb EV.
}
\tag{9}
$$

### Proof of the variance bound

For a species observed $k>0$ times initially, the estimator's contribution has absolute value

$$
t^k\Pr(L\ge k)
\le\mathbb Et^L
=e^{r(t-1)}.
$$

The estimator contribution and the indicator of future novelty have disjoint support: the former requires the species to have been observed initially, while the latter requires it to have been absent initially.

Consequently, the second moment of their difference is at most

$$
e^{2r(t-1)}\Pr(X>0)
+\Pr(\text{future novelty}).
$$

Under Poissonization, the species contributions are independent. Summing their variances and using

$$
\sum_i\Pr(X_i>0)\le m,
\qquad
\mathbb EV\le tm,
$$

establishes (8).

This completes the lemma.

## 4. Proof of the upper bound

Set

$$
N=dn,\qquad A=2^{d-1},\qquad M=2^d-1.
$$

For $J\subseteq[d]$, write $m_J=|J|n$. Aggregating the samples over $J$ gives the single-population Poisson model with initial mean $m_J$ and future extrapolation ratio $t$.

Applying the lemma,

$$
|\mathbb E(\widehat V_J-V_J)|
\le tm_Je^{-r},
$$

$$
\operatorname{Var}(\widehat V_J-V_J)
\le m_J(e^{2r(t-1)}+t).
$$

The relevant subset-counting identity is

$$
\sum_{\varnothing\ne J\subseteq[d]}m_J
=2^{d-1}dn=AN.
$$

By inclusion–exclusion and the triangle inequality, the total bias satisfies

$$
|\operatorname{Bias}(\widehat U)|
\le AtNe^{-r}.
$$

For the variance, use the triangle inequality in centered $L^2$, followed by Cauchy–Schwarz:

$$
\begin{aligned}
\sqrt{\operatorname{Var}(\widehat U-U)}
&\le\sum_{\varnothing\ne J}
\sqrt{\operatorname{Var}(\widehat V_J-V_J)}\\
&\le
\sqrt{MA N(e^{2r(t-1)}+t)}.
\end{aligned}
$$

Therefore,

$$
\boxed{
\mathbb E(\widehat U-U)^2
\le
A^2t^2N^2e^{-2r}
+MA N(e^{2r(t-1)}+t).
}
\tag{10}
$$

Choose

$$
\boxed{r=\frac{\log N}{2t}.}
$$

Then

$$
e^{-2r}=N^{-1/t},
\qquad
e^{2r(t-1)}=N^{1-1/t}.
$$

Dividing (10) by $(tN)^2$ yields

$$
\frac{\mathbb E(\widehat U-U)^2}{(tN)^2}
\le
\left(A^2+\frac{MA}{t^2}\right)N^{-1/t}
+\frac{MA}{tN}.
$$

Since $t\ge1$ and $N\ge1$,

$$
\frac1{tN}\le N^{-1/t}.
$$

Thus

$$
\frac{\mathbb E(\widehat U-U)^2}{(tN)^2}
\le(A^2+2MA)N^{-1/t}.
$$

Finally,

$$
A^2+2MA
=5\cdot4^{d-1}-2^d=C_d.
$$

This proves (1).

For example, the explicit two-area bound is

$$
\boxed{
\mathcal R_{2,n}(t)\le16(2n)^{-1/t}.
}
$$

The result holds uniformly over all pairs of discrete distributions, including populations with completely different supports.

## 5. Proof of the minimax lower bound

The upper bound alone would not justify calling the logarithmic horizon sharp. We must show that no estimator—not even a nonlinear estimator using the complete initial samples—can consistently predict beyond that scale.

The key is to reduce multiarea prediction to the classical support-size estimation problem.

### Step 1. Restrict to identical populations

Assume

$$
p^{(1)}=\cdots=p^{(d)}=p.
$$

The initial observations from all areas together form a Poisson sample of mean size $dn$ from $p$.

Conditional on the pooled observations, their assignment to the $d$ areas is independent of $p$. Therefore the allocation across areas supplies no additional information about the unknown distribution for support-size estimation.

Let

$$
S(p)=\#\{i:p_i>0\}
$$

be the true support size, and write $H$ for the number of species initially observed in all $d$ areas.

If $U$ is the number becoming newly shared, then

$$
H+U=S(p)-W,
$$

where $W$ is the number of positive-probability species that remain unobserved in at least one area after both sampling periods.

For any predictor $\widehat U$, define

$$
\widehat S=H+\widehat U.
$$

Then

$$
S(p)-\widehat S
=
W+U-\widehat U.
$$

Consequently,

$$
\boxed{
\mathbb E(\widehat U-U)^2
\ge
\frac12\mathbb E(\widehat S-S(p))^2
-\mathbb EW^2.
}
\tag{11}
$$

Thus, sufficiently accurate shared-species prediction would yield a sufficiently accurate support-size estimator.

### Step 2. Invoke the established support-size lower bound

A classical minimax theorem for support-size estimation, established using polynomial approximation and moment matching, gives universal constants $b,B>0$ such that

$$
\boxed{
\inf_{\widehat S}
\sup_{p:p_{\min}^{+}\ge1/k}
\mathbb E(\widehat S-S(p))^2
\ge
bk^2\exp\left[
-B\max\left(
\sqrt{\frac{dn\log k}{k}},
\frac{dn}{k}
\right)
\right].
}
\tag{12}
$$

Here $p_{\min}^{+}$ denotes the smallest nonzero probability.

This is the Poisson-model support-size lower bound used by Orlitsky–Suresh–Wu, originating in the sharp support-estimation theory of Wu and Yang. 

### Step 3. Choose a hard population class

Fix $c>0$, and suppose

$$
t\ge c\log n.
$$

Choose a sufficiently large constant $a=a(d,c)$, and set

$$
k=\left\lfloor\frac{nt}{a}\right\rfloor.
$$

Consider distributions satisfying

$$
p_{\min}^{+}\ge1/k.
$$

These have at most $k$ positive-probability species.

For a particular species, the probability of being absent from at least one area after both sampling periods is bounded by

$$
\begin{aligned}
\Pr(\text{not finally shared})
&\le\sum_{j=1}^d e^{-(1+t)np_i}\\
&\le d e^{-tn/k}\\
&\le d e^{-a}.
\end{aligned}
$$

The final absence indicators are independent across species under Poissonization. Therefore,

$$
\boxed{
\mathbb EW^2
\le dk e^{-a}+d^2k^2e^{-2a}.
}
\tag{13}
$$

This is the crucial quantitative step: by choosing $a$ large, we ensure that the future sampling almost completely reveals the support, while the original samples still cannot estimate that support sufficiently accurately.

### Step 4. Compare the two errors

Because $t\ge c\log n$,

$$
\frac{dn}{k}=O_{d,c,a}(1/\log n),
$$

and, for all sufficiently large $n$,

$$
\sqrt{\frac{dn\log k}{k}}
\le2\sqrt{\frac{da}{c}}.
$$

Hence (12) gives

$$
\inf_{\widehat S}
\sup_{p:p_{\min}^{+}\ge1/k}
\mathbb E(\widehat S-S(p))^2
\ge b_a k^2,
$$

where

$$
b_a=b\exp\left[
-B\max\left(2\sqrt{da/c},1\right)
\right]>0.
$$

As $a\to\infty$, this constant decreases at most exponentially in $\sqrt a$. By contrast, the upper bound on the normalized residual uncertainty in (13) decreases exponentially in $a$.

We can therefore choose $a$ so that

$$
d^2e^{-2a}<\frac{b_a}{8}.
$$

For sufficiently large $n$, the additional term $de^{-a}/k$ is also at most $b_a/8$.

It follows that

$$
\sup_p\mathbb EW^2\le\frac{b_a}{4}k^2.
$$

Combining this with (11) and the support-size lower bound gives, for every shared-species predictor,

$$
\sup_p\mathbb E(\widehat U-U)^2
\ge\frac{b_a}{4}k^2.
$$

Finally, since

$$
k\ge\frac{nt}{2a}
$$

for sufficiently large $n$,

$$
\boxed{
\mathcal R_{d,n}(t)
\ge\frac{b_a}{16d^2a^2}
=:\kappa_{d,c}>0.
}
\tag{14}
$$

This proves the claimed lower bound for every $t\ge c\log n$.

The argument is uniform over arbitrarily large $t$, and it already works on the restricted submodel of identical area distributions. Allowing different distributions cannot make the minimax problem easier.

### Step 5. Establish the exact consistency threshold

From the upper bound,

$$
\mathcal R_{d,n}(t_n)
\le C_d\exp\left(-\frac{\log(dn)}{t_n}\right).
$$

If $t_n=o(\log n)$, the right-hand side tends to zero.

Conversely, if $t_n$ is not $o(\log n)$, there is a constant $c>0$ and an infinite subsequence along which $t_n\ge c\log n$. The lower bound (14) prevents the minimax risk from converging to zero along that subsequence.

Therefore,

$$
\boxed{
\mathcal R_{d,n}(t_n)\to0
\iff t_n=o(\log n).
}
$$

The theorem is proved.

---

## 6. What this resolves—and what it does not

The result establishes a precise answer to the long-horizon multiarea question under the balanced Poisson model.

Constructive multiarea predictor (Proved)

---

Uniform mean-square upper bound (Proved)

---

Matching logarithmic impossibility threshold (Proved)

---

Exact finite-sample minimax risk Open

---

Optimal risk exponent for every horizon Open

---

Dimension-free bounds as the number of areas grows Open

---

Sharp fixed-sample confidence intervals Open

The dimension-free question is especially interesting. Our explicit constant grows approximately as $4^d$. This does not prove that such deterioration is unavoidable. Raghunathan–Valiant–Zou obtained population-count-independent guarantees for the union-novelty problem, making it natural to investigate whether stronger multiarea smoothing can avoid the exponential factor for newly shared species.
