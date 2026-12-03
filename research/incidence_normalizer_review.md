# Finite-sample calibration of unseen incidence from marginal counts

## Experiment and target

Fix a countable feature space, a known integer cap $B\ge1$, and an arbitrary law $q$ on subsets $C$ with $|C|\le B$. Empty batches count toward effort. All batches, including the future batch, are iid. Write $\lambda_i=P(i\in C)$ and $X_i$ for the number of batches containing $i$. At a fixed sample size $M$, the target

$$
U_M=\sum_i\lambda_i\mathbf1_{X_i=0}
$$

is the conditional expected **number** of previously unseen features in one additional batch. It lies in $[0,B]$ since $\sum_i\lambda_i=E|C|\le B$. The output below uses $M$, $B$, and the positive marginal counts. It permits unknown richness, unknown batch support, and arbitrary within-batch dependence. The coverage probability averages over the original fixed-size data.

## Poisson score

At Poisson effort $\tau>0$, set $a_i=\tau\lambda_i$ and let $Z_i$ be the resulting marginal count. Independent type clocks give $Z_i\sim\mathrm{Pois}(a_i)$. Put $Y_i=a_i\mathbf1_{Z_i=0}-\mathbf1_{Z_i=1}$. Each $Y_i$ has mean zero. The population correction $\sum_iY_i=\tau U_N-F_1$ involves the **realized** unseen mass, with $N\sim\mathrm{Pois}(\tau)$ and $F_1=\#\{i:Z_i=1\}$.

For finite collections of positive local factors $f_i$ of the clocks incident to feature $i$, fix $0<w_i\le1$ with $\sum_{i\in C}w_i\le1$ at every positive-rate clock. Finner's product inequality gives

$$
E\prod_i f_i\ \le\ \prod_i (E f_i^{1/w_i})^{w_i}.
$$

For finitely many input clocks, integrate one clock at a time by Hölder with exponents $1/w_i$ for its incident factors and a constant-one factor for any unused exponent budget. The transformed factor for $i$ is $(E_C f_i^{1/w_i})^{w_i}$, so the same exponents apply at the next clock. For countably many clocks and finite factors in the indicated spaces, approximate each $f_i$ by its conditional expectations on successively more clocks. The finite-coordinate inequality applies, their norms are bounded by those of $f_i$, and martingale convergence followed by Fatou proves the result. Infinite norms already give a trivial bound for positive factors.

Here $w_i=1/B$ is known before seeing any data. The same weight works for every candidate law. A tighter weight must satisfy the constraint at *every possible* positive-rate clock under that candidate. A cap inferred from the largest **observed** batch does not suffice. Identical nonconstant factors on $B$ features of one common clock realize equality. Independent-species normalization fails there, by strict Jensen. The read exponent is sharp for these generic factors. This observation makes no optimality claim about the subsequent relaxations.

For a real preset tilt $h$, define
$$
m_h(a)=1+e^{-a}\{e^{ha}-1+a(e^{-h}-1)\},\qquad
c(h)=\tau\sup_{0<a\le\tau}\frac{m_h(a)-1}{a}.
$$
The quotient inside the supremum has a finite continuous extension at zero. Finner, $\log m_h(a)\le m_h(a)-1$, and $\sum_i a_i\le \tau B$ imply

$$
E\exp\big\{h(\tau U_N-F_1)/B-c(h)\big\}\le1. \tag{1}
$$

Indeed $m_h(a_i)=E e^{hY_i}\ge1$. Apply the finite-feature inequality, then Fatou. The sum of the terms $a_i\mathbf1_{Z_i=0}$ is bounded by $\tau B$, while $F_1\le BN$ almost surely. Thus the limit exponent exists on a countable feature space. One may retain $\log m_h$ inside the supremum for a tighter upper bound.

The following bounds give rational normalizers with different constants for the two tails. The integrand representation
$$
f_h(a)=\frac{m_h(a)-1}{a}
 =\int_0^h \big[e^{-(1-v)a}-e^{-a-v}\big]\,dv
$$
follows by integrating each exponential. For $0<v<1$ the integrand at $a=0$ is $1-e^{-v}\le v$ and its limit at infinity is zero. At an interior stationary point the derivative in $a$ gives $e^{-a-v}=(1-v)e^{-(1-v)a}$, so its value there is $v e^{-(1-v)a}\le v$. At $v=0,1$ the same bound holds directly. Consequently $\sup_a f_h(a)\le h^2/2$ for $0\le h\le1$.

At $h=-w\le0$, reverse the integral to obtain integrand $e^{-a+v}-e^{-(1+v)a}$ on $0\le v\le w$. Its derivative in $a$ is $e^{-a}[(1+v)e^{-va}-e^v]\le0$. The exact supremum of $f_{-w}$ is the limit at zero, $e^w-1-w$. For $0<w\le1/2$, the Taylor tail after the quadratic term has successive ratios at most $w/4$, so
$$
\frac{e^w-1-w}{w^2}\le \frac12+\frac{w/6}{1-w/4}\le \frac{25}{42}<\frac35.
$$
Thus we use $c_0(h)=\tau h^2/2$ for $0\le h\le1$ and $c_0(h)=3\tau h^2/5$ for $-1/2\le h<0$. The two-sided construction below uses a common magnitude at most $1/2$.

## Fixed sample and the deletion sign

Assume $M\ge1$. Independently generate $K\sim\mathrm{Pois}(\tau)$, put $\rho=P(K\le M)$, and use the **conditional deletion average** $E_*$ over $K\mid K\le M$ followed by a uniform selection of $K$ indexed observations. This normalization is for calculating a conditional mean. The transferred score carries a factor $\rho$. Let $U_*,F_{1,*}$ be computed for the retained record with the true population rates. Each fixed subset of size $k$ has the law of $k$ iid batches. Consequently
$$
E\big[\rho E_*\exp\{h(\tau U_*-F_{1,*})/B-c_0(h)\}\big]\le1
$$
by exchangeability and the nonnegative omitted tail in (1).

Write $d=1-E_*K/M$ and $s=E_*F_{1,*}$. Each observed feature with $x>0$ occurrences is lost by deletion with probability at most $d$, since losing it requires omitting a designated occurrence. Therefore
$$
U_M\ \le\ E_*U_*\ \le\ U_M+d\sum_{X_i>0}\lambda_i
\le (1-d)U_M+dB.
$$

Jensen and the sign of $h$ give the valid scores
$$
\rho\exp\{h(\tau L_h(U_M)-s)/B-c_0(h)\},\qquad
L_h(u)=\begin{cases}u&h>0,\\(1-d)u+dB&h<0.\end{cases} \tag{2}
$$
The lower-tail correction matters even though $U_M$ is a conditional mean. The feature mass lost in passing to a subset depends on the candidate and the observed record. The displayed bounds control it without access to unseen rates.

**Two-sided interval.** Choose $0<h\le1/2$ in advance and $0<\alpha<1$. Set
$$
z=s/\tau,\quad \ell=\frac{\log(2/(\alpha\rho))}{h\tau},\quad
r_+=B(h/2+\ell),\quad r_-=B(3h/5+\ell).
$$
With probability at least $1-\alpha$,
$$
U_M\in \left[\max\{0,(z-r_--dB)/(1-d)\},\ \min\{B,z+r_+\}\right]. \tag{3}
$$
Apply Markov's inequality at $2/\alpha$ to the two scores (2). Here $d<1$ and $z\le B$ because $F_{1,*}\le BK$ and $E_*K\le\tau$. All tunings may depend on the design and the confidence level. A prespecified convex mixture of e-values is also valid. Maximizing scores after looking at the sample lacks this guarantee. A fixed-sample interval for $U_M$ provides neither conditional prediction coverage for the realized next count nor optional-stopping validity.

## Exact scalar computation and loss bounds

Given the frequency $x$, let $p_x$ be the conditional deletion probability of avoiding all $x$ specified occurrences. Then $p_0=1$, $p_1=d$, and the probability of retaining precisely one of them is $x(p_{x-1}-p_x)$. Thus $s=\sum_{x\ge1}F_x x(p_{x-1}-p_x)$. Write $v_k=\tau^k/k!$ and $S_M=\sum_{k=0}^M v_k$. Truncated Poisson summation gives $d=1-(\tau/M)(1-v_M/S_M)$. One computes $S_M/v_M$ using $r_0=1$, $r_j=1+jr_{j-1}/\tau$.

For the other probabilities use
$$
(M-x)p_{x+1}=(M-\tau-2x)p_x+xp_{x-1},\qquad 1\le x<M.
$$
Indeed $g(t)=\sum_{k=0}^M v_k t^{M-k}$ satisfies $t^2g'=(Mt-\tau)g+\tau v_M$, and $[z^x]g(1+z)=S_M\binom Mx p_x$. Comparing the coefficients at $t=1+z$ proves the recurrence. This sparse signed recurrence is intended for exact arithmetic. It yields $s,d$ in $O(M+D)$ rational operations for $D$ observed species, with storage for the histogram of distinct observed frequencies. Integer sizes grow with $M$ and with the bit lengths of the scalar inputs.

The implementation allows rational $0<\tau\le M$ and replaces $\rho$ by the lower bound $r_0=(M+1-\tau)^2/((M+1-\tau)^2+\tau)$. This follows from Cantelli's bound applied to $K\ge M+1$. It upper bounds $\log z$ for $z=2/(\alpha r_0)$ by $L=(7/10)\lceil\log_2 z\rceil$, using $e^{7/10}>2$. Exact integer comparisons calculate the ceiling. Both replacements enlarge (3). The defaults take $\tau=\max(1,M-\lfloor\sqrt M\rfloor)$ and $h=1/\max\{2,\lceil\sqrt{3\tau/(5L)}\rceil\}$. The function returns rational endpoints, including the design range for $M=0$.

For these defaults $r_0\ge1/2$. Further,
$d\le(M-\tau+\sqrt\tau/\rho)/M\le3/\sqrt M$ by Cauchy–Schwarz. The width is at most $\min(B,(r_++r_-+dB)/(1-d))$. The reciprocal-integer tilt is within a factor two of $\min(1/2,\sqrt{5L/(3\tau)})$. In particular the width is $O(B\sqrt{\log(2/\alpha)/M})$ in the range $\log(2/\alpha)=O(M)$, uniformly in the law. At 95% confidence with 256 batches and cap two, a record containing 512 singleton species yields the interval $[1.4794,2]$ (rounded outward). One repeatedly observed pair yields $[0,0.4117]$ under the same design. The verification script also checks an exact nonzero miscoverage probability in a two-type model.

**Fixed-confidence lower bound.** For $M\ge1$, take $J=2M$ disjoint, labeled batches containing exactly $B$ features each. Draw each with probability $p/J$, and draw the empty batch otherwise. If $D$ blocks appeared then $U(p,D)=Bp(1-D/J)$. Compare $p_0=1/2$ with $p_1=1/2+1/(4\sqrt M)$. The divergence of the full $M$-record laws is
$$
\mathrm{KL}(P_0,P_1)=-\tfrac M2\log(1-1/(4M))\le1/6.
$$
Indeed the nonempty mark is uniform under both models, and $-\log(1-x)\le x/(1-x)$. Pinsker's inequality gives total variation at most $1/\sqrt{12}$. Under $P_0$, any interval with uniform coverage at least $1-\alpha$ contains both $U(p_0,D)$ and $U(p_1,D)$ with probability at least $1-2\alpha-1/\sqrt{12}$. This also covers randomized intervals by using a common independent seed. The separation on every record is at least $B/(8\sqrt M)$. Consequently the worst-law expected width is at least $B(1-2\alpha-1/\sqrt{12})_+/(8\sqrt M)$. The rate in (3) is therefore optimal at standard fixed confidence levels.

**Uniform-width lower bound at small error probabilities.** The same experiment determines the dependence on the confidence level for the maximum possible width. For $0<\alpha<1/4$ take $p_1=1/2+\delta$, with
$$
\delta=\min\{1/4,\sqrt{3\log(1/(4\alpha))/(16M)}\}.
$$
Then $\mathrm{KL}(P_0,P_1)\le(8/3)M\delta^2\le\tfrac12\log(1/(4\alpha))$. An interval whose width is uniformly below $B\delta/2$ separates the two possible targets on every record. Testing for $p_1$ by acceptance of $U(p_1,D)$ would have error sum at most $2\alpha$. Every test has error sum at least $1-\mathrm{TV}\ge e^{-\mathrm{KL}}/2\ge\sqrt\alpha>2\alpha$. Indeed, if $A=\int\sqrt{dP_0\,dP_1}$, then Jensen gives $A\ge e^{-\mathrm{KL}/2}$ and Cauchy–Schwarz gives $\mathrm{TV}\le\sqrt{1-A^2}$. Consequently an honest procedure's worst possible width is at least $B\delta/2$. For $\alpha\le1/8$ this matches the two regimes $B\min\{1,\sqrt{\log(1/\alpha)/M}\}$ up to universal constants. This last criterion concerns a deterministic bound on width over possible records and auxiliary randomness. Expected width is a different loss.

## Several coverage thresholds

For finitely many preset integers $r\ge0$, define $U_{r,M}=\sum_i\lambda_i\mathbf1_{X_i\le r}$ and $T_r=\sum_i X_i\mathbf1_{X_i\le r+1}$. The target measures expected incidence in the next batch from species with at most $r$ previous detections. For $Z\sim\mathrm{Pois}(a)$ let $Y_r(a,Z)=a\mathbf1_{Z\le r}-Z\mathbf1_{Z\le r+1}$. The shift identity $E[Z\mathbf1_{Z\le r+1}]=aP(Z\le r)$ centers each $Y_r$.

For a fixed vector of tilts $h$, use the one-dimensional bound
$$
c(\boldsymbol h)=\tau\sup_{0<a\le\tau}
\frac{1}{a}\log E\exp\{\textstyle\sum_r h_r Y_r(a,Z)\}.
$$
Only $Z\le1+\max r$ changes the factor from one. The numerator is $O(a)$ as $a\downarrow0$, since the $Z=0$ factor differs from one by $O(a)$ and $P(Z>0)=O(a)$; all factors are bounded on $[0,\tau]$. Jensen makes the logarithm nonnegative. The same Finner and countable-limit argument as in (1) applies to the joint direction. For $r<M$ put $d_r=1-E_*[\binom K{r+1}]/\binom M{r+1}$. A full-sample feature with more than $r$ occurrences can fall below or to $r$ only if at least one of any designated $r+1$ occurrences is deleted. Thus $U_{r,M}\le E_*U_{r,*}\le(1-d_r)U_{r,M}+d_rB$ and $d_r\le\min(1,(r+1)d)$. For $r\ge M$, use $d_r=0$. Drop zero coordinates. In each remaining sign use the corresponding endpoint $L_{r,h_r}$ as in (2) and evaluate $s_r=E_* T_{r,*}$ by a univariate hypergeometric average for each observed frequency. The joint score
$$
\rho\exp\left\{B^{-1}\sum_r h_r(\tau L_{r,h_r}(U_{r,M})-s_r)-c(\boldsymbol h)\right\}
$$
has expectation at most one. A fixed mixture of directions gives one joint acceptance region, with simultaneous coverage for these random targets. A grid maximum over $a$ can underestimate $c$; the score requires a proved upper envelope or certified maximization. The implementation specializes to $r=0$ where the analytic bound suffices.

## Literature and adversarial checks

Finner's generalized Hölder inequality supplies the product bound. Gavinsky, Lovett, Saks and Srinivasan established read-$k$ Chernoff tails for sums of indicator functions and their factor-$k$ loss under complete dependence. Here the local scores simultaneously involve latent incidence and the observed singleton correction with opposite signs. [Finner (1992)](https://doi.org/10.1214/aop/1176989534) · [Gavinsky et al.](https://arxiv.org/abs/1205.1478)

Ayed, Battiston, Camerlenghi and Favaro already analyze the same feature missing-mass target, the fixed-sample singleton estimator, and a nonasymptotic interval in the Bernoulli **product** model. A deterministic arity bound and arbitrary co-detection give a different experiment. In particular a one-clock block attaining Finner's equality violates within-batch product structure. An infinite product law with finite mean count may conversely lack any deterministic arity cap. [Ayed et al., Theorem 3.1 and Proposition A.3](https://arxiv.org/abs/1902.10490)

Eriksson treats Poissonized iid bounded-set incidence observations directly, including MSE bounds for future discovery and size-biased concentration for discovery and singleton counts. The interval above is for the fixed-record conditional mean of next-batch discoveries. Its two signs use a mass-weighted correction, and average the singleton term over deleted records without enumerating joint feature configurations. No first-priority claim is needed for bounded-arity inference. [Eriksson, Section 1.1.2 and Lemma 29 (v4)](https://arxiv.org/pdf/2602.08769v4)

Rational Taylor enclosures check both one-sided scalar normalizers on a finite grid. Exact finite checks compare the scalar recurrence with all indexed subsets under an overlapping rational law, test Finner equality on identical incidence, sum both score expectations with rigorous rational exponential bounds, and enumerate the implemented coverage interval under a model allowing empty batches. The negative tilt's loss direction, the external factor $\rho$, and countability are each required by the proof. The implementation uses the supplied design bound even if all observed batches are smaller. [Verification script](../verification/verify_incidence_normalizer.py) · [Interval implementation](../src/partial_population/incidence_calibration.py)
