# Matrices that nearly split into two groups

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

**Theorem.** Let $`n\ge12`$ and let $`A`$ be doubly stochastic of order $`n`$. Suppose there are $`k`$ columns, $`1\le k\le\frac n2`$, with the row sums $`p_i`$ in these columns, such that

```math
V=\sum_i p_i(1-p_i)\le f k
```

with $`f`$ from the table. Then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$. The same holds with rows. In particular $`s^2\ge1-\frac{f^2}2`$ is enough, where $`s`$ is the largest singular value of $`A-J`$. Then such a set of columns exists.

| $`n`$ | $`f`$ | enough for $`s^2`$ | bound for $`\mathrm{need}(n,K)`$ |
|---|---|---|---|
| 12 to 19 | .050 | .99875 | .943 |
| 20 to 39 | .050 | .99875 | .852 |
| 40 to 99 | .070 | .99755 | .808 |
| 100 to 999 | .090 | .99595 | .798 |
| 1000 and up | .099 | .9950995 | .793 |

$`V=0`$ means that $`A`$ is a direct sum of two doubly stochastic matrices, after a permutation of rows and columns. So the theorem is about matrices that are close to such sums.

## 1. Entropy of a fixed-size subset

As in [the page on two kinds of columns](two_kinds.md), average first the selected columns and then the other ones. If $`S(p)`$ is maximum entropy of a k-subset with inclusion probabilities p, $`b(x)=-x\log x-(1-x)\log(1-x)`$, put

```math
R(p)=\sum_i b(p_i)-S(p),\quad
R_0=-\log\left[\binom nk (k/n)^k(1-k/n)^{n-k}\right],\quad
V_0=k(1-k/n).
```

The averaged matrix has entropy score $`R_0-R(p)`$, so

```math
\log P(A)\ge G(A)\ge R_0-R(p).\qquad\text{(1)}
```

To see this directly, sample the rows of the first group and then independent uniform bijections inside the groups. Their joint entropy is $`S(p)+\log(k!(n-k)!)`$. This is maximal since the conditional block sizes are fixed.

For interior p the maximizing law is product weighted on k-subsets, say with weights $`w_i \gt 0`$ (see [there](two_kinds.md#1-the-entropy-law-of-the-first-group)). Choose independent Bernoulli means $`q_i=z w_i/(1+z w_i)`$ so $`\sum q_i=k`$, possible by continuity. Conditioning this product law on the sum being k gives the maximizing law. If $`P_q`$ denotes that conditioning probability and $`v_q=\sum q_i(1-q_i)`$, taking relative entropy gives the exact identity

```math
R(p)=-\log P_q-\sum_i D_{\rm Ber}(p_i\Vert q_i).\qquad\text{(2)}
```

All bounds below extend by continuity or by removing deterministic coordinates of p. If all are deterministic then R is zero.

## 2. A lower bound at the integer mean

For every independent Bernoulli sum of integer mean k,

```math
-\log P_q\le C+\tfrac12\log(v_q+1/5),\qquad
R_0\ge C+\tfrac12\log V_0,\qquad\text{(3)}
```

where the same absolute constant C is used in both lines. Its value need not be evaluated.

For a proof put $`a_m=\log(m!)-(m+1/2)\log m+m`$. With $`x=1/(2m+1)`$ one has

```math
0 \lt a_m-a_{m+1}=\sum_{j\ge1}x^{2j}/(2j+1)\le1/[12m(m+1)] .
```

Thus $`C=\lim a_m\ge11/12`$, with $`0\le a_m-C\le1/(12m)`$. For a binomial sum with integer mean k and $`l=n-k \gt 0`$, $`k \gt 0`$, the negative log probability is
$`\tfrac12\log V_0+a_k+a_l-a_n`$.
The last three terms lie between C and $`C+1/(12V_0)`$. Since $`V_0\ge1/2`$, $`1/(6V_0)\le\log(1+1/(5V_0))`$ by concavity on $`0\le1/V_0\le2`$ and $`\log(7/5) \gt 1/3`$ (the first term of the odd-power series is already $`1/3`$). The deterministic case also satisfies the upper bound since $`C \gt \tfrac12\log5`$, for example by the first five terms of the exponential series at $`11/6`$.

For arbitrary q minimize $`\log P_q+t v_q`$ at fixed integer mean, for any $`t \gt 0`$. The probability is positive throughout the compact feasible set since the support of the sum is an integer interval containing the mean. Hold the sum of any two fractional coordinates fixed. The probability is affine in their product, as is $`v_q`$, so the function is concave in the product. A minimizing vector with the fewest fractional entries must have all those entries equal. Otherwise an unequal interior pair has product strictly between the two endpoints, and a minimum there forces the endpoint with a deterministic coordinate to minimize as well. Hence the binomial bound applies at this minimizer. Consequently for every q and t,

```math
-\log P_q\le C-\tfrac12(1+\log(2t))+t(v_q+1/5).
```

This follows from the tangent bound for $`\frac12\log x`$ at $`x=1/(2t)`$. Choosing $`t=1/[2(v_q+1/5)]`$ proves (3). The minimizer may depend on t.

## 3. Paying for the change of means

Write $`d(x,y)=x\log(x/y)-x+y`$. Then

```math
D_{\rm Ber}(p\Vert q)\ge d(p(1-p),q(1-q)).
```

Indeed the derivative of the difference with respect to q is
$`(q-p)[1-(1-p-q)(1-2q)]/[q(1-q)]`$, of the sign of $`q-p`$. Equality holds at $`q=p`$. By log-sum the total cost in (2) is at least $`d(V,v_q)`$. For $`0 \lt t \lt 1`$,
$`\sup_{v\ge0}\lbrace t v-d(V,v)\rbrace =-V\log(1-t)`$.
Using the tangent bound above gives

```math
R_0-R(p)\ge \tfrac12[1+\log(2tV_0)]-t/5+V\log(1-t).\qquad\text{(4)}
```

There is also a simple choice-free lower bound

```math
R_0-R(p)\ge \tfrac12\log\frac{V_0}{V+1/2}.\qquad\text{(5)}
```

Take $`t=1/(2V+1)`$, $`V \gt 0`$. Then $`V[-t-\log(1-t)]\le V t^2/[2(1-t)]=t/4`$, while $`t(V+1/2)=1/2`$. This gives (5) with room. At zero use the deterministic case.

## 4. Small sets and the final test

When $`V\le1/2`$ put $`T=(1-\sqrt{1-2V})/2`$. Order p and let $`\tau`$ be the mass outside the top k entries. Then $`\tau\le V`$ because the sum of the k largest entries is at least $`\sum p_i^2`$ by fractional filling. Also $`V=2\tau-\sum_i d_i^2`$, where the deviations $`d_i`$ are $`1-p_i`$ inside the top k and $`p_i`$ outside. They sum to $`\tau`$ on each side so $`V\ge2\tau-2\tau^2`$, giving $`\tau\le T`$.

Use the top k set with probability $`1-\tau`$, otherwise exchange one inside and one outside independently with probabilities $`d_i/\tau`$ within each side. This law has the prescribed marginals. Its entropy is the binary choice entropy plus the two conditional entropies weighted by $`\tau`$. Substituting it as a lower bound for $`S(p)`$ gives

```math
R(p)\le 2\tau-\tau\log\tau+(1-\tau)\log(1-\tau)-\sum_i h(d_i)
\le T+V/2-T\log T+(1-T)\log(1-T)=:R_{\rm sw}(V)
```

where $`h(x)=x+(1-x)\log(1-x)`$. For the last step use $`h(d_i)\ge d_i^2/2`$ and $`-1-\log(\tau(1-\tau)) \gt 0`$. Use continuous values at zero.

**A test for single matrices.** Hence a sufficient lower bound for the endpoint is

```math
\log P(A)\ge\max\left\lbrace
\tfrac12\log\frac{V_0}{V+1/2},\
\tfrac12[1+\log(2tV_0)]-t/5+V\log(1-t),\
R_0-R_{\rm sw}(V)
\right\rbrace .\qquad\text{(6)}
```

Use any $`0 \lt t \lt 1`$ and omit the last term above $`V=1/2`$. Compare it with $`\mathrm{need}(n,K)`$ of [section 4.8](../part4_far_from_J.md#48-a-criterion-for-every-h) for a $`K\ge H(A)`$. This test often works for larger $`V`$ when $`H`$ is small.

## 5. All orders

The program [groups.py](../programs/classes/groups.py) compares these bounds with $`\mathrm{need}(n,K)`$ on a grid of width $`.05`$ for $`K`$. The values of $`\mathrm{need}`$ are in [need.txt](../programs/enough/need.txt). Because of Theorem 3 the grid can stop at $`K=1.65,\ 1.55,\ 1.50,\ 1.50,\ 1.50`$ for the five ranges of the table. Up to there $`\mathrm{need}`$ is at most the number in the last column.

For $`k\ge2`$, take $`V=f k`$ on the right, and $`n=\max(n_{\min},2k)`$ for the current band. This weakens the estimates since $`V_0,R_0`$ increase with n at fixed k. Indeed $`R_0=\log(d_k d_{n-k}/d_n)`$ with $`d_m=m!/m^m`$, and $`\log(d_m/d_{m+1})=m\log(1+1/m)`$ increases. The small-set bound increases in V where used. Use the swap at 2 through 9 for orders below 40, and (4) at $`t=.4`$ for k from 10 to 13 there. For orders 40 to 99 use the swap through 7, and for larger orders through 5. Apply (5) otherwise. Once $`2k\ge n_{\min}`$, (5) with $`V_0=k/2`$ is increasing in k. This makes the last comparison uniform, including all n above 1000.

For $`k=1`$ there is an entry at least $`1-T`$ with T computed at $`V=f`$. Its column contributes at least $`C_1=h(1-T)-n_{\min}h(1/n_{\min})`$ to H. [Proposition 2 for one column](few_lines.md) gives $`\log P(A)\ge C_1`$. Also extend this column by the next largest column entropies up to $`\lfloor n/3\rfloor`$. The share of the remaining average collected is at least $`1/5`$ for $`n\ge12`$ and the loss $`E(n,k)`$ is at most $`1/24`$. This gives at least $`.8C_1+.2H-1/24`$. For each H cell take the larger of these two bounds at the lower end. All comparisons clear the stored upper requirement at the upper end.

The logarithms in the checker use powers of two to reduce the argument to $`[1,2]`$, then 18 positive terms in the odd-power expansion. The omitted tail at $`1/3`$ plus rounding is below $`10^{-12}`$. For negative powers of two that allowance is included with the required sign. Square roots are rounded by integer comparisons.

## 6. Why a large singular value suffices

Let $`K=A^\top A`$, a symmetric stochastic matrix. On $`\mathbf1^\perp`$ its largest eigenvalue is $`s^2`$. For a corresponding eigenvector y subtract a median. Use either the positive part or the negative part, choosing a nonzero vector g supported on at most $`n/2`$ coordinates with
$`g^\top(I-K)g\le(1-s^2)\|g\|^2`$.
Indeed the two parts have total energy at most the original energy by nonnegativity of K, while their squared norms sum to at least the original squared norm.

Integrate the sizes and boundary weights of the upper level sets of $`g_i^2`$ over positive levels. The size integral is $`\|g\|^2`$, and the boundary integral is

```math
\tfrac12\sum_{ij}K_{ij}|g_i^2-g_j^2|
\le\sqrt{g^\top(I-K)g}\sqrt{g^\top(I+K)g}
\le\sqrt{2(1-s^2)}\|g\|^2 .
```

One level set has boundary per vertex at most this ratio. Its boundary is exactly $`\sum_i p_i(1-p_i)`$ by the form of K. This is the statement about the singular value. ∎
