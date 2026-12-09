# Finite discovery moments and a Hankel determinant

A November 2026 application of the classical finite exponential-sum reconstruction identity. The finite-sample conditioning problem remains open in this note.

For independent sampling from species probabilities $p_i$, let $D_m$ be the number of distinct species observed after $m$ draws. Then

$$
\mathbb E D_m=\sum_i\bigl[1-(1-p_i)^m\bigr].
$$

Consequently, the expected discovery increments satisfy

$$
d_m:=\mathbb E D_{m+1}-\mathbb E D_m
=\sum_i p_i(1-p_i)^m.
$$

Suppose there are $r$ distinct positive probabilities $p_1,\ldots,p_r$, with multiplicities $m_1,\ldots,m_r$. Put

$$
q_j=1-p_j,\qquad a_j=m_jp_j.
$$

Then

$$
d_m=\sum_{j=1}^{r}a_jq_j^m.
$$

This is exactly a finite exponential-sum reconstruction problem. For

$$
H_{uv}=d_{u+v},\qquad 0\le u,v<r,
$$

we have

$$
H=V\operatorname{diag}(a_1,\ldots,a_r)V^{\mathsf T},
$$

and therefore

$$
\det H
=
\left(\prod_{j=1}^{r}a_j\right)
\left(\prod_{i<j}(q_j-q_i)^2\right).
$$

This identity makes the recovery difficulty explicit: nearby probabilities make the moment system poorly conditioned.

The same expectation formula holds for **independent identically distributed batches**, replacing $p_i$ by the probability that a batch includes species $i$. Dependence between species within a batch affects fluctuations, but not this expectation identity.
