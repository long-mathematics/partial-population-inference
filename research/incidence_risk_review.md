# Good–Turing risk for shared batch events

## Experiment and loss

Draw iid finite sets $C$ from a law $q$ on a countable feature universe. An empty set counts as a sampled batch. Write $p_i=P(i\in C)$, $c_{ij}=P(i,j\in C)$ (including $c_{ii}=p_i$), $u_{ij}=p_i+p_j-c_{ij}$. The observed counts $X_i$ give $F_1=\sum_i 1_{X_i=1}$ and the random target $U=\sum_i p_i1_{X_i=0}$. Conditional on the survey, $U$ is the expected number of new features in **one** independent future batch. The loss is squared error for this realized $U$. In the Poisson experiment the batch count $N\sim\mathrm{Pois}(t)$ is observed, its design mean $t>0$ is known, and the marks are independent of $N$. In the fixed experiment the count is $n\ge1$.

Throughout the extremal and uniform bounds, $|C|\le d$ almost surely, for a known positive integer $d$. For the uncorrected Poisson pair and risk-estimation formulas alone, $E|C|^2<\infty$ suffices. Finite label truncations converge in squared mean since $F_1$ is dominated by total recorded incidence, a compound Poisson variable of finite second moment, and $U\le E|C|$. The same domination works at fixed sample size. Consequently the displayed pair sums are justified by finite truncation. Absolute convergence of the fixed-sample expansions also follows from $\sum_{ij}c_{ij}=E|C|^2$ and $\sum_{ij}p_i p_j=(E|C|)^2$.

## Exact Poisson risk and an observable estimate

Let $a=tp_i$, $b=tp_j$, $z=tc_{ij}$, $v=a+b-z$ and $Y_i=1_{X_i=1}-a1_{X_i=0}$. Then $EY_i=0$. Independent Poisson counts of events hitting only $i$, only $j$, or both have means $a-z,b-z,z$. The four probabilities for counts $(0,0),(1,0),(0,1),(1,1)$, multiplied by $e^v$, are $1,a-z,b-z,(a-z)(b-z)+z$. Multiplication by the corresponding errors and summation gives
$$
E(Y_iY_j)=(z+z^2)e^{-v},\qquad
R_P(t)=E(F_1/t-U)^2=\sum_{ij}(c_{ij}/t+c_{ij}^2)e^{-tu_{ij}}.
$$
These identities also hold on the diagonal. For $c_{ij}=0$ the pair contributes zero even when the event marks have dependent composition. An estimator computed with the marginal counts alone could evaluate $F_1$, but summing just the diagonal understates the risk when features co-occur.

For each observed feature let $H_i$ be the set of indexed batches that contain it. Put $n_H=\#\{i:H_i=H\}$ for nonempty $H$. There is a nonnegative unbiased estimator of the canonical risk,
$$
\widehat R_P=t^{-2}\left(\sum_{|H|=1}n_H^2+2\sum_{|H|=2}n_H^2\right).
$$
For each ordered pair, the probability of identical histories of size $k$ is $e^{-v}z^k/k!$, $k=1,2$. Summing proves the assertion without enumerating unseen labels. Streaming histories until the third occurrence and grouping the first two batch indices takes $O(N+L)$ expected hash operations, with $L$ observed incidences, and $O(S_{\rm obs}+d)$ working words. A plug-in square root of this estimate has no coverage guarantee from unbiasedness alone.

## Worst canonical risk at fixed positive batch weights and sizes

Write $x_C=tq_C$ and $f(x)=(1+x)e^{-x}$. For a pair in a positive-probability batch $C$, $v\ge z\ge x_C$ and $f$ decreases strictly on $(0,\infty)$. Disintegrate the factor $z$ over contributing types to obtain
$$
t^2 R_P(t)\le\sum_C |C|^2 x_C f(x_C).
$$
Distinct positive types with disjoint features attain equality. Conversely, if two positive types share a label $i$, their $i,i$ terms use $z=tp_i>x_C$ and give strict inequality. Thus privatizing every feature by type maximizes risk at fixed weights and sizes when enough feature labels are available. This operation can change marginal rates and richness. A prescribed feature budget can exclude the bound's equality cases.

For at most $K$ positive batch types, all of size at most $d$, and enough room for $dK$ features, the exact maximum is $d^2$ times the ordinary $K$-label maximum of $t^{-2}\sum_C x_C f(x_C)$. Choose disjoint $d$-element batches with the maximizing weights. For $r=0$ the previously proved ordinary phase theorem implies full support and a uniform or one-heavy vector, with its transition locations unchanged for this **type** budget. This reduction concerns the canonical estimator. Without a type budget, $R_P\le E|C|^2/t\le d^2/t$. Equiprobable disjoint $d$-blocks attain this supremum in the limit of infinitely many blocks at fixed $t$. [Long, ordinary Poisson risk and phase theorem](https://github.com/long-mathematics/missing-mass-good-turing/blob/main/good-turing/main.tex)

## Higher occupancy orders

For an integer $r\ge0$ let $U_r=\sum_i p_i1_{X_i=r}$ and $T_r=(r+1)F_{r+1}/t$. The marginal Poisson recurrence gives $E(T_r-U_r)=0$. In this experiment the features read independent batch-type counts, each of which affects at most $d$ features. For square-integrable centered functions $g_i$ of the counts incident to $i$,
$$
\operatorname{Var}\left(\sum_i g_i\right)\le d\sum_i E g_i^2
$$
for finite sums. To see this, expand each function in its orthogonal ANOVA components over the independent inputs. Equivalently, for a finite input set use commuting operators $P_C$ that integrate out one coordinate. Expand $\prod_C(P_C+(I-P_C))$; different resulting index sets are orthogonal. For each nonempty index set $A$, a feature contributes only if it belongs to every batch in $A$, so at most $d$ features contribute. Cauchy–Schwarz at each component and orthogonality prove the inequality. For countably many inputs first condition on a growing finite set of batch-type counts and use $L^2$ martingale convergence.

For $g_i=(r+1)1_{X_i=r+1}-tp_i1_{X_i=r}$ the variance is $e^{-x}x^{r+1}(x+r+1)/r!$, $x=tp_i$, by disjointness of its two nonzero events. Applying the inequality to finite panels and passing to the limit (total incidence dominates $(r+1)F_{r+1}$) gives
$$
\frac{t}{d^2}E(T_r-U_r)^2\le C_r,\qquad
C_r=\max_{x\ge0} e^{-x}x^r(x+r+1)/r!.
$$
For $r\ge1$ the derivative has the sign of $r(r+1)-x^2$. Write $x_r=\sqrt{r(r+1)}$. Equal disjoint full blocks attain $C_r$ at every $t=Kx_r$, and rounding $t/x_r$ gives asymptotic equality as $t\to\infty$. For $r=0$ the maximum is the endpoint $C_0=1$. This bound gives a finite-experiment confidence interval by Markov on squared error, with a simultaneous rectangle for any finite list of orders by prespecified error allocation.

The fixed-weight disjointization above fails at higher order even for $r=1$. Two equiprobable types $\{a,b\},\{a,c\}$ have $\sum_{ij}c_{ij}^2=5/2$, while two disjoint pairs have sum $2$. As $t\downarrow0$, $t^2E(T_1-U_1)^2=2t^2\sum_{ij}c_{ij}^2+O(t^3)$ in either finite model. The leading contribution comes from exactly two shared occurrences, each feature then contributing $2$ to the scaled error. Hence sharing increases first-order occupancy risk at small intensity in this example.

## A corrected estimator with a smaller maximum mean squared error

Set $S(t)=\sum_i p_i e^{-tp_i}$. For a deterministic real $h$ take
$$
T_h=(F_1-hd(N-t))/t.
$$
Its error has mean zero. Since $N-X_i$ is independent of $X_i$, $E[Y_i(N-t)]=E[Y_iX_i]=a e^{-a}$. Therefore
$$
R_h(t)=R_P(t)+\{h^2d^2-2hdS(t)\}/t.
$$
Replacing $R_P$ by its history estimate and $S(t)$ by $F_1/t$ gives a potentially signed unbiased estimator of $R_h$.

For every ordered pair, $(1+z)e^{-v}\le (1+a)e^{-a}$, and $\sum_j c_{ij}\le d p_i$. Hence
$$
tR_P(t)\le d\sum_i p_i(1+tp_i)e^{-tp_i}.
$$
For $h\ge0$ the supremum on $x\ge0$ of $(1+x-2h)e^{-x}$ equals $e^{-2h}$ at $x=2h$. Since $\sum_i p_i\le d$, this gives $tR_h/d^2\le h^2+e^{-2h}$. Its minimizing coefficient is the unique positive root $h_*=e^{-2h_*}=0.4263027510\ldots$. Write $\kappa=h_*+h_*^2=0.6080367865\ldots$.

At every $t>0$, $R_{h_*}\le\kappa d^2/t$. On $K$ disjoint equiprobable full blocks let $x=t/K$. The exact normalized risk is
$$
tR_h/d^2=(h-e^{-x})^2+(1+x)e^{-x}-e^{-2x}.
$$
At $t=2h_*K$ the last two terms sum to $\kappa$ and the square vanishes for $h=h_*$. More generally the nearest positive integer $K$ to $t/(2h_*)$ has $x\to2h_*$ as $t\to\infty$. The square then gives a lower bound tending to $\kappa$ even for a sequence of deterministic real coefficients $h_t$. This proves asymptotic optimality within this linear count-correction family. Bounding **all** estimators requires a different lower bound.

Markov's inequality applied to squared error gives unconditional coverage of $U$ by $T_{h_*}\pm d\sqrt{\kappa/(t\alpha)}$ at level $1-\alpha$ for $0<\alpha<1$. One may project the center onto $[0,d]$ and intersect the interval with that range. The guaranteed risk improves in the worst case. Some individual laws have higher risk after count correction. The known design mean, count of all sampled batches, and true population-wide $d$ are essential. Substituting a data-dependent coefficient or observed batch maximum has no guarantee here.

## Fixed sample size and uniform removal of the Poisson count fluctuation

At fixed $n$, $E[F_1/n]=\sum_i p_i(1-p_i)^{n-1}$, with bias for $U_n$ equal to $\sum_i p_i^2(1-p_i)^{n-1}$. For $n\ge2$ set $p=p_i$, $s=p_j$, $c=c_{ij}$, $u=p+s-c$, $b=(1-u)^{n-2}$. The exact ordered-pair contribution to $R_F(n)=E(F_1/n-U_n)^2$ is
$$
b\left[(c-pu)(c-su)+(c-ps)/n\right]. \tag{1}
$$
In fact the probabilities for zero/zero, one/zero, zero/one, and one/one are $(1-u)^n$, $n(p-c)(1-u)^{n-1}$, $n(s-c)(1-u)^{n-1}$ and $nc(1-u)^{n-1}+n(n-1)(p-c)(s-c)b$. Expanding the pair product proves (1), using $0^0=1$. For $n=1$ the contribution is $c-(p-c)s-(s-c)p+ps(1-u)$. The fixed-sample pair term can be negative.

**Uniform estimate.** For all $n\ge1$,
$$
\left| R_F(n)-R_P(n)+S(n)^2/n\right|\le 23d^2/n^2. \tag{2}
$$
Here $R_P(n)$ concerns the Poisson experiment with mean $n$. For $n\ge4$ write $e_u=e^{-nu}$ and $x=nu$. Since $0\le e^{-u}-(1-u)\le u^2/2$, telescoping the difference of $n$th powers gives $0\le e^{-nu}-(1-u)^n\le (nu^2/2)e^{-(n-1)u}$. Also $b-(1-u)^n\le 2u b$. Consequently $b\le e^{-x/2}$ and $|b-e_u|\le (2x+x^2/2)e^{-x/2}/n$. Subtract the Poisson term in (1) and add $ps e^{-n(p+s)}/n$. The five terms are
$$
(b-e_u)(c^2+c/n),\quad -bcu(p+s),\quad bpsu^2,\quad
-ps(b-e_u)/n,\quad -ps e_u(1-e^{-nc})/n.
$$
Use $p,s,c\le u$, $1-e^{-nc}\le nc$, $\sum_{ij}c\le d^2$, $\sum_{ij}ps\le d^2$, and $A_k=\sup_{x\ge0}x^ke^{-x/2}=(2k/e)^k$. After summation, each absolute term in units of $d^2/n^2$ is bounded respectively by
$$
A_3/2+5A_2/2+2A_1,\quad 2A_2,\quad A_2,\quad 2A_1+A_2/2,\quad 4/e^2 .
$$
Their sum is below 23. For $n\le3$, use $0\le R_F\le d^2$, $0\le R_P\le d^2/n$, and $S\le d$. This proves (2).

Completing the square gives $R_P(n)-S(n)^2/n\le R_{h_*}(n)$, so $R_F(n)\le (\kappa+23/n)d^2/n$ at every $n$. The fixed-size interval with center $F_1/n$ and radius $d\sqrt{(\kappa+23/n)/(n\alpha)}$ therefore has at least $1-\alpha$ unconditional coverage. The constant 23 is a convenient analytic remainder bound. For the preceding uniform blocks with $x=n/K$, the leading normalized risk is $(1+x)e^{-x}-e^{-2x}$. Choosing $K$ nearest to $n/(2h_*)$ gives $x=2h_*+O(1/n)$. The smoothness of this function and (2) show
$$
\sup_{q:\,|C|\le d}R_F(n)=\kappa d^2/n+O(d^2/n^2).
$$
This supremum permits a countable feature space and growing type support; a permanently fixed finite catalogue can have a different worst risk.

**Unbiased risk estimation at fixed size.** A single potentially present feature, occurring with probability $p$, has $R_F(n)=p^2(1-p)^n+(p/n)(1-p)^{n-1}$. This polynomial has degree $n+2$. Every statistic of $m$ Bernoulli batches with finite expectation has a mean polynomial of degree at most $m$, also with independent randomization. Thus a same-size uniformly unbiased risk estimate is impossible even for one feature. Two extra batches suffice for any batch law. For each training $n$-subset of an iid $(n+2)$-record let $Z_1,Z_2$ be the novelty counts in each held-out batch relative to that **same** training sample. The average of $(F_1/n-Z_1)(F_1/n-Z_2)$ over training subsets is unbiased for $R_F(n)$ by conditional independence. It can take negative values.

## Prior work, minimax scope and verification

Ayed, Battiston, Camerlenghi and Favaro already define feature missing mass and give a Good–Turing estimator, risk analysis, and confidence bounds in the Bernoulli-product experiment. Acharya, Bao, Kang and Sun establish the $0.608\ldots$ asymptotic canonical risk constant for ordinary fixed-size missing mass. Skorski obtains fixed-size ordinary-label asymptotic risk and finite-alphabet geometry. The numerical constant, the ordinary-label first moment, and the use of a control variate are antecedents. The results above give an incidence-dependent pair formula, a positive observable Poisson risk estimate, a type-budget extremal reduction, and bounds over arbitrary dependence within a bounded batch. [Ayed et al.](https://arxiv.org/abs/1902.10490) · [Acharya et al.](https://doi.org/10.1109/ISIT.2018.8437620) · [Skorski](https://arxiv.org/abs/2104.07029)

Eriksson's Proposition 13 already decomposes the Poisson Good–Toulmin MSE for a realized future count into marginal and joint-incidence contributions. His Theorem 19 bounds risks of linear predictors under bounded batch size, and his private-block replication construction scales discovery counts by the batch bound. Here the pair kernel is for the conditional next-batch mean, with the additional index-history risk estimate and fixed-sample analysis above. [Eriksson, §§2–4](https://arxiv.org/pdf/2602.08769v4)

For an all-estimator lower bound one can embed an ordinary-label experiment by mapping each label deterministically to its own known $d$-element block. The input label and observed block determine each other. The target is multiplied by $d$, so the minimax squared risk is at least $d^2$ times the ordinary minimax risk under the same design. In particular the fixed-size class inherits the ordinary lower bound of Acharya et al. The unrestricted all-estimator minimax constant, sharp finite-$n$ fixed-size extremizers, and extension of the type-budget reduction to higher occupancy orders remain open here.

Reproduce the exact indexed-record checks and numerical comparison from the repository root with `PYTHONPATH=src python verification/verify_incidence_risk.py`. The checks use rational probabilities for the fixed-size design. In the Poisson experiment they compare rational Taylor coefficients of $e^t t^2R$ through order five to iid enumeration, and separately check the observable risk estimate by its indexed histories. The identities themselves follow from the proofs above. All entries below evaluate the finite-model formula at $t=10$, $d=2$. The target in both columns is the same realized incidence mass.

| Batch law | Canonical Poisson MSE | Count-corrected Poisson MSE |
|---|---:|---:|
| Uniform on 12 disjoint pairs | 0.31870535 | 0.24318264 |
| Uniform on the 12 edges of a cycle | 0.13083149 | 0.13911055 |
| One deterministic pair | 0.00019976 | 0.07287789 |

The two uniform rows preserve all batch-type weights and sizes. The risk change measures the effect of sharing features across types.
