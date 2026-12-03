# Audit of fixed-sample prediction and the probability of batch novelty

The two experiments below respectively predict a realized future discovery profile and bound the probability of at least one new feature in the next batch. Both allow arbitrary dependence within an observation. A batch is a finite subset of a countable alphabet. All splits, score choices, horizons and capacities are prespecified, except for tuning on an independent pilot as described below.

## Exact projection of exchangeable block ranks

Take a pilot (possibly empty), then $b$ historical blocks of $m\ge1$ ordered batches each, followed by one future block of the same size. For example, use $b=\lfloor n/m\rfloor$ and the first $n-bm$ records as pilot. Conditional on the pilot, assume the $b+1$ blocks are exchangeable as ordered objects. Iid batches suffice. Let every batch have at most $B$ distinct features, a known integer. The construction uses labeled incidences and needs no detection probabilities. Exactness of **projection over completions** below uses the family of all sets of size at most $B$, including the empty set, with unlimited fresh labels. Using this larger completion family for a restricted population still gives coverage.

For any block $j$ in the augmented data, define $Z_j(h,r)$ as the number of features absent from the pilot and every other block and occurring at least $r$ times in the first $h$ batches of block $j$, for $1\le r\le h\le m$. For block 0, the future, $Z_0$ is the full requested novelty path. For a prespecified real score $a$ on this vector (possibly fitted on the pilot), the ideal upper-rank p-value is
$$
 p=\frac{1+\#\{1\le j\le b:a(Z_j)\ge a(Z_0)\}}{b+1}.
$$
Conditional on the pilot and the unordered multiset of the **complete** blocks, block 0 is uniform among the indexed blocks, so $\Pr(p\le\alpha)\le \lfloor(b+1)\alpha\rfloor/(b+1)$. Equal scores give conservative ranks. No claim conditions on the realized historical record.

To evaluate a candidate $y=Z_0$, first check its feasibility. Extend the integer array by zeros at $h=0$ and $r>h$, and put $u_{hr}=y_{hr}-y_{h-1,r}$. Require $u_{hr}\ge0$, $\sum_r u_{hr}\le B$, and, for $r\ge2$,
$$
 u_{hr}\le y_{h-1,r-1}-y_{h-1,r}.
$$
These conditions are necessary and sufficient. At time $h$, choose $u_{hr}$ different labels from the group with previous frequency exactly $r-1$, for each $r\ge2$, and introduce $u_{h1}$ fresh labels. These groups are disjoint. The construction realizes $y$ and uses exactly $\sum_r u_{hr}$ incidence slots in batch $h$. The number of slots remaining for historical features is
$$
 K=mB-\sum_{r=1}^m y_{mr}.
$$

From historical data alone, let $P_j$ contain the features in block $j$ that occur in no other historical block or the pilot. Give each $f\in P_j$ its vector $v_{jf}(h,r)=1\{f\text{ occurs at least }r\text{ times by }h\}$ and let $W_j=\sum_{f\in P_j}v_{jf}$. If $D_j\subseteq P_j$ is the set hit anywhere by the future, then **exactly**
$$
 Z_j=W_j-\sum_{f\in D_j}v_{jf}.
$$
The sets $P_j$ are pairwise disjoint. Each removed feature costs at least one of the $K$ slots. Conversely, any choices of $D_j$ with $\sum_j|D_j|\le K$ are achieved by filling any available slots with one copy of each selected historical feature. The resulting future realizes $y$ and causes exactly these losses. A single future batch can remove several features from the historical comparison blocks.

**Theorem.** Let $c_j(y)$ be the minimum cardinality of a subset $D\subseteq P_j$ for which
$a(W_j-\sum_{f\in D}v_{jf})\ge a(y)$; put $c_j=+\infty$ for an impossible comparison. Sort costs increasingly. The largest ideal rank p-value over all completions realizing $y$ is
$$
 p^*(y)=\frac{1+\max\{k\in\{0,\ldots,b\}:\sum_{j=1}^k c_{(j)}(y)\le K\}}{b+1}.
$$
Consequently $\{y:\ y\text{ feasible},\ p^*(y)>\alpha\}$ covers the **entire** future path at level at least $1-\alpha$. Coordinate projections retain the joint event. To prove the formula, any completion making $k$ comparisons true must spend at least the $k$ cheapest costs. Choose witnessing subsets from those $k$ blocks and use the previous construction to attain the bound. At the true path $p^*\ge p$, which proves coverage. The sharpness is relative to the prescribed score and completion class. For $1/(b+1)>\alpha$ every feasible candidate passes.

For a scalar target $y=Z_0(m,r)$, the same theorem simplifies. Require integer $0\le y\le\lfloor mB/r\rfloor$. The maximum possible remaining budget is now $K=mB-r y$, attained by allocating exactly $r$ occurrences to each of $y$ fresh labels. For example, allocate $ry$ cyclic positions among the $m$ batches, in successive runs of $r\le m$ positions per label. Each batch gets at most $\lceil ry/m\rceil\le B$. Extra fresh labels occurring fewer than $r$ times can consume slots but cannot enlarge $K$. Now $W_j$ counts private features occurring at least $r$ times, and
$$
 c_j(y)=\min\{0\le d\le W_j : a(W_j-d)\ge a(y)\}.
$$
For a lower-tail score $a(x)=-x$ the cost is $(W_j-y)_+$. For an upper-tail score $a(x)=x$ the cost is zero when $W_j\ge y$ and infinite otherwise. Its p-value, $(1+\#\{j:W_j\ge y\})/(b+1)$, even works with unbounded finite batch sizes. One can use a two-sided score such as $a(x)=|x-c|$ with a pilot-chosen center. A maximum of standardized deviations across prespecified path entries gives a single joint region. Fitting an unrestricted score to the calibration blocks might invalidate the rank.

For a scalar query, counting private frequencies takes expected linear time in historical incidences with hash tables, plus reading the batches, and the general scalar score takes $O(\sum_j(W_j+1)+b\log(b+1))$ operations for one candidate if a score evaluation costs constant time. For a fixed vector of $d$ coordinates, keep a table of removed profile totals and the minimum cost to reach each. Adding each private feature gives a 0/1 knapsack update. Block $j$ has at most $(|P_j|+1)^d$ states and costs $O(d(|P_j|+1)^{d+1})$ arithmetic operations plus score evaluation on reached states. For a partially specified profile, the same cost tables apply when the score uses just those coordinates. Maximize the remaining budget over feasible full profiles that extend the candidate, for example by enumerating integer increments. The scalar end-of-block formula above avoids that search. The entire profile has $d=m(m+1)/2$, so unrestricted inversion need not be efficient. Marginal counts in historical data lose both block privacy and within-block arrival signatures.

As a simple nonvacuous example, if $m=1$ and all 39 historical batches are the same nonempty set, every $W_j=0$. The upper-rank region at $\alpha=.05$ predicts zero new features, since positive candidates have rank $1/40$. The guarantee averages over exchangeable records. A particular record of 39 identical batches can have a positive probability of novelty on the next observation.

### The rank orbit and earlier deletion bounds

The orbit above consists of **all whole blocks of the chosen partition**. Under exchangeability of the individual batches, an unordered scalar end-of-block target also admits an all-$m$-subsets orbit. With $n$ now denoting the number of nonpilot historical batches, condition on the pilot and the unordered $n+m$ remaining batches. The future index set is uniform among the $\binom{n+m}{m}$ possibilities. Rank the held-out novelty counts relative to their respective complements. For a candidate target take the supremum of this rank over matching future completions. This gives a valid region by the same rank proof. A finite exhaustive implementation may rename future-only labels among at most $mB$ canonical names and enumerate at most $(\sum_{i=0}^B\binom{s+mB}{i})^m$ ordered completions, where $s$ is the number of observed labels (out-of-range coefficients are zero). The cheap disjoint-block budget is inapplicable to that larger orbit because the same lost species can change several overlapping held-out comparisons. For ordered-prefix targets one must also randomize the within-holdout order or use the ordered-block orbit above.

The existing [transfer manuscript](../manuscripts/transfer_generation.tex) already proves the $r=1$ bounded-weight sandwich for arbitrary overlap. For the threshold $r\ge1$, deleting initial units to $I$ and future units to $J$ of size $\ell$ gives the following bound for counts
$$
 Y_r(I,J)-\min\{d_I,\lfloor B\ell/r\rfloor\}
 \le Y_r(S,T)\le Y_r(I,J)+\min\{B(m-\ell),\lfloor Bm/r\rfloor\}.
$$
Here $d_I$ counts initial features lost by deletion. Features counted only on the left were present in the removed initial observations and each consumed at least $r$ retained future incidences. A truly new feature counted only for the full future uses at least one removed incidence. For $r=1$ this recovers the existing lower correction. The disjoint-block rank above instead uses the exact observed signatures and a common capacity across all comparison blocks.

## Audit of the probability of any novel feature

Let $p(S)=\Pr_q(C\not\subseteq\bigcup S\mid S)$ for a fresh iid batch $C$. This is a union-event probability. Fix $1\le h\le n$, hold out a uniform indexed $h$-subset $J$, and put $R=S_{-J}$. Let $L_J$ count held-out batches that hit any feature outside $\bigcup R$. Conditional on $R$ for a fixed split, $L_J\sim\operatorname{Bin}(h,p(R))$. Also $p(S)\le p(R)$. Thus for fixed $0<a<1$,
$$
 E_{h,a}(S,p)=\binom nh^{-1}\sum_{|J|=h}
 \frac{a^{L_J}}{(1-(1-a)p)^h}
$$
has expectation at most one at $p=p(S)$. The normalized summand at $p(R)$ has conditional mean exactly one, and reducing $p$ increases its denominator. The same holds for $a=0$ with $0^0=1$ in the numerator, and with a zero summand at a zero denominator and zero numerator. On $L_J=0$ the unions and their probabilities coincide. If $p(R)=1$, $L_J=0$ has conditional probability zero. One can take a limit $a\downarrow0$ and use Fatou, setting the endpoint score to zero at $p(S)=1,L_J=0$ on its null event. On countable finite-batch alphabets and $n\ge1$, every realized batch has positive atom mass almost surely, hence $p(S)<1$ almost surely.

Let $A_h$ be the fraction of splits with $L_J=0$. Inverting gives the finite-sample $1-\alpha$ upper limit $1-(\alpha A_h)^{1/h}$. Report 1 when $A_h=0$. More generally put $A_{h,a}=\binom nh^{-1}\sum_J a^{L_J}$. An upper limit is $\min\{1,(1-(\alpha A_{h,a})^{1/h})/(1-a)\}$. Fixed probability mixtures of the scores remain calibrated. Minimizing the upper limits over $h,a$ after inspecting the data needs fresh calibration.

For each distinct nonempty feature history $H\subseteq[n]$, forgetting its feature occurs when $H\subseteq J$. If $\mathcal H$ is the set of distinct histories, inclusion–exclusion gives
$$
 A_h=\sum_{\mathcal T\subseteq\mathcal H}(-1)^{|\mathcal T|}
 \frac{\binom{n-|\cup\mathcal T|}{h-|\cup\mathcal T|}}{\binom nh}.
$$
The empty union has size zero. Ignore histories longer than $h$ and histories that strictly contain another retained history for this **zero-loss** event. The resulting minimal antichain does not generally determine the distribution of $L_J$. A direct split enumeration counts $L_J$ by scanning retained and held-out incidences.

### Hardness, separator algorithms and cheap validation

Even at batch cap three and with every feature observed exactly twice, evaluating $A_h$ for input $h$ is #P-hard under polynomial-time Turing reductions. Given a simple cubic graph on $n$ vertices, make one batch per vertex and one label per edge, recorded at its two endpoints. Deleting a set of vertices preserves the union exactly when it contains no full edge, so $\binom nh A_h$ counts independent sets of size $h$. Summing these integer counts over $h=0,\ldots,n$ counts all independent sets. Greenhill proved #P-completeness on 3-regular graphs. The reduction concerns variable validation sizes; direct enumeration is polynomial in $n$ at fixed $h$. [Greenhill, The complexity of counting colourings and independent sets in sparse graphs and hypergraphs](https://web.maths.unsw.edu.au/~csg/papers/complexity.pdf)

For general feature histories form the graph on batch indices that joins any two in a common relevant history. Given a nice tree decomposition of width $w$, each history is a clique and lies in a bag by the subtree intersection property of trees. Assign its constraint to one such bag. For each binary membership mask on a bag, keep the polynomial (degrees $0$ through $h$) counting valid choices in the processed subtree by the number of held indices already forgotten. Zero a mask if it includes an entire history assigned to this bag. At introduction copy the matching child entry, at forgetting sum the two child entries with a factor of $z$ for the held choice, and at a join multiply matching polynomials, truncating above degree $h$. The two child interiors at a join are disjoint. At an empty root the $z^h$ coefficient counts valid holdouts. Given the decomposition with assignment, $T$ nodes and masks on $w+1$ bits, the arithmetic/word-operation count is $O(2^{w+1}(|T|(h+1)^2+\sum_H |H|))$. Count bit lengths can grow linearly in $n$. This extends the usual independent-set table to forbid full feature histories. [Counting independent sets of all sizes on bounded treewidth](https://www.sciencedirect.com/science/article/abs/pii/S0096300318301826)

A deterministic list of $R\ge1$ fixed indexed splits also gives exact calibration upon replacing $A_{h,a}$ by their average, since every individual split obeys the expectation bound. This costs $O(R(n+L))$ expected hash operations for $L$ observed incidences. Uniform independent random splits selected independently of the observations preserve the same guarantee, even conditional on the split indices. Conditional on the record, their empirical average estimates the complete deletion average with variance at most $1/(4R)$ and absolute error at most $\sqrt{\log(2/\delta)/(2R)}$ with probability $1-\delta$, by the bounded iid mean inequality. The latter bound quantifies numerical variation; coverage itself requires no Monte Carlo error allowance. Membership choices optimized against the observed record require a separate argument.

## Chronological confidence sequences for decreasing novelty targets

Take the filtration $\mathcal F_t$ generated by the observed chronological batches or by complete consecutive blocks, with any independent pilot information included at time zero. For $j=1,\ldots,d$, let $Z_{t,j}\in[0,1]$ be an observed score and $\mu_{t,j}=\mathbb E[Z_{t+1,j}\mid\mathcal F_t]$. Assume $\mu_{t,j}\le\mu_{t-1,j}$ almost surely. Examples under iid batches include these choices.

* For $Z_t=1\{C_t\not\subseteq\bigcup_{k<t}C_k\}$, the target $\mu_t=p(S_t)$ is the realized next-batch probability of any discovery.
* With $B>0$ bounding every batch size, take $Z_t=|C_t\setminus\bigcup_{k<t}C_k|/B$. Then $B\mu_t$ is realized unseen incidence mass. Both examples have decreasing conditional means because the seen union grows.
* For disjoint consecutive blocks of $m$ iid batches, take $Z_t$ to count features previously unseen and recorded at least $r$ times in the new block, divided by $\lfloor mB/r\rfloor>0$. Given the past, the conditional mean is the sum over unseen labels of their fixed binomial upper-tail probabilities divided by this constant, hence decreases. Here stopping and reporting are at completed block boundaries.

Fix predictable stakes $a_{t,j}\in(0,1]$, and weights $w_j\ge0$ with $\sum_jw_j=1$. For candidate coordinates $x_j\in[0,1]$ form
$$
 E_{t,j}(x_j)=\prod_{s=1}^t
 \frac{1-(1-a_{s,j}) Z_{s,j}}{1-(1-a_{s,j})x_j},
 \qquad V_t=\sum_j w_j E_{t,j}(\mu_{t,j}).
$$
**Theorem.** $V_t$ is a nonnegative supermartingale with $V_0=1$. Indeed $E_{t,j}(x)$ is increasing in $x$. Therefore $E_{t,j}(\mu_{t,j})\le E_{t,j}(\mu_{t-1,j})$. The latter is $E_{t-1,j}(\mu_{t-1,j})$ times a factor of conditional mean one. Take conditional expectations and sum. No independence of coordinates is used. Ville's inequality now gives simultaneous coverage
$$
 \Pr\!\left(\forall t\ge0:\ \boldsymbol\mu_t\in
 \left\{\boldsymbol x\in[0,1]^d:\sum_j w_j E_{t,j}(x_j)<1/\alpha\right\}\right)
 \ge 1-\alpha .
$$
For a single indicator with a fixed stake $a$, the product simplifies to $a^{\sum Z_s}/[1-(1-a)x]^t$. Taking several predictable betting strategies per coordinate and fixed mixture weights works by the same argument. Betting can begin after a pilot by setting its earlier stakes to one. The target is the current conditional mean under the given design. Optional reporting follows from the simultaneous event. Changing the distribution of future effort requires verifying the conditional-mean and monotonicity hypotheses in the resulting filtration.

Affine capital processes and Ville inversion are classical betting constructions. Here monotonicity of the unseen set makes the current, path-dependent target admissible in all earlier denominators. [Waudby-Smith and Ramdas, Estimating means of bounded random variables by betting](https://arxiv.org/abs/2010.09686)

### Conditional versus realized future loss in the Poisson model

Eriksson's Proposition 13 already treats the covariance of the Good–Toulmin prediction error for an actual future Poisson survey with bounded set-valued observations. One can recover the pair kernel for the conditional target by subtracting future variation. With $a=t p_i$, $b=t p_j$, $z=t p_{ij}$, $v=a+b-z$ and a future effort $rt$, the conditional expected novelty contribution of label $i$ is $\mathbf1_{X_i=0}(1-e^{-ra})$. Subtracting the corresponding historical Good–Toulmin summand leaves $D_i=(-r)^{X_i}-e^{-ra}\mathbf1_{X_i=0}$, with mean zero. Evaluating the bivariate Poisson PGF gives, including the diagonal,
$$
 \mathbb E D_iD_j
 =e^{-v-r(a+b)}\{e^{(2r+r^2)z}-2e^{rz}+1\}.
$$
Indeed the first product of powers contributes $e^{-v-r(a+b)}e^{(2r+r^2)z}$, each cross term contributes $-e^{-v-r(a+b)}e^{rz}$, and the two absences give $e^{-v-r(a+b)}$. For the actual future discovery count the pair acquires the integrated conditional future covariance $e^{-v-r(a+b)}(e^{rz}-1)$. This reproduces the off-diagonal formula in Proposition 13. The conditional-target kernel divided by $r^2$ tends to $(z+z^2)e^{-v}$, the companion's one-batch incidence kernel in units of $t^2$. Thus its relation to the earlier overlap risk goes beyond using the same notation. The history estimator and risk extremal results address further inferential questions. [Eriksson, The Unseen Species Problem Revisited, Proposition 13](https://arxiv.org/html/2602.08769v4)

### Prior work and scope

* The uniform rank with ties is classical conformal/permutation calibration. Lee, Tchetgen Tchetgen and Dobriban study coverage for functions of batches of future observations and compare a grouping approach with their order-statistic methods. Here each comparison score uses privacy relative to the other blocks, and an exact observable projection accounts for unknown cross-block hits and the common capacity of the future. The grouping itself carries no priority claim. [Batch Predictive Inference](https://arxiv.org/html/2409.13990v2)
* Orlitsky, Suresh and Wu obtain squared-error guarantees for the number of unseen species under four sampling models, including a Bernoulli product model. The prediction set here controls an actual path with arbitrary within-batch dependence at a specified finite experiment. [Optimal prediction of the number of unseen species](https://pmc.ncbi.nlm.nih.gov/articles/PMC5127330/)
* Ayed, Battiston, Camerlenghi and Favaro study small **incidence masses**, including the sum of marginal probabilities of unseen features. Chao et al. define incidence completeness through a proportion of detected incidence power sums. Those quantities differ from the probability a batch hits at least one unseen feature. [Ayed et al.](https://www.jmlr.org/papers/v22/18-534.html) · [Chao et al.](https://doi.org/10.1111/1440-1703.12102)
* Campi and Garatti give probabilistic bounds for a change of a compressed sample through its cardinality under a preference condition. A compression reconstructing the observed union must change when a new batch adds a feature. Depending on its tie rule it can also change when the union stays fixed. The present bound directly counts all deletions preserving the union and avoids solving a minimum set-cover problem. [Compression, Generalization and Learning](https://arxiv.org/pdf/2301.12767)

The [exact enumeration](../verification/verify_incidence_prediction.py) gives 216 scalar or joint rank comparisons against exhaustive future completions, 672 inclusion–exclusion or holdout-score checks, 12 cubic independent-set coefficients, 240 tree edges for the sequential argument, and 324 rational bivariate Poisson coefficient identities for the companion's multiple-survey inversion. For the latter check, independent past and future marks in two surveys with different overlap laws give the threshold target directly. The signed estimator sees only each past prefix. Multiplication by the total Poisson exponential yields rational coefficients of degrees zero through five in each survey, checked for all nine threshold pairs in $\{1,2,3\}^2$. Run it directly with Python 3.
