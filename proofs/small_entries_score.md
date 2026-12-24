# The score of a matrix with small entries

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

Let $`A`$ be doubly stochastic of order $`n`$ with small entries. We average the [bound for one backward step](common_curvature.md) over a random order of the columns. The sum of the averages is a lower bound for the [entropy score](score.md) $`G(A)`$, and hence for $`\log P(A)`$.

## 1. One level

Take $`T`$ uniformly among k-subsets, $`F=T^c`$, $`l=n-k\ge1`$, $`m=l+1`$, $`\alpha=l/m`$, and j uniform in T. This is the k-th step of a uniform ordering. Write $`a_j`$ for column j, $`z=\sum_{h\in F}a_h`$. Let $`v=\sum\|a_j-\mathbf1/n\|^2`$. Direct sampling without replacement gives

```math
E_{F,j}\|a_j-z/l\|^2=\frac{m}{l}\frac{v}{n-1}.
```

Indeed the expected sum of squared deviations among m sampled columns about their own mean is $`(m-1)v/(n-1)`$ by the pairwise distance formula, and the difference from the other l columns' mean is $`m/l`$ times the centered vector.

Assume $`\max a_{ij}\le1/d`$. Select $`0 \lt \rho \lt 1`$ and $`\beta=1/(d\rho) \lt 2/7`$. Call F bad when some $`z_i \lt \rho`$. Suppose

```math
\Pr(\text{bad}\mid j\in T,\ h\in F)\le\epsilon
\quad\text{for all distinct }j,h.
```

By Jensen, $`\|a_j-z/l\|^2\le l^{-1}\sum_{h\in F}\|a_j-a_h\|^2`$. Averaging on the bad sets costs at most $`2\epsilon v/(n-1)`$ since $`(j,h)`$ is uniform on distinct pairs. On good sets use (1) of the [common bound](common_curvature.md), and on bad ones zero. Thus, with c as defined there, the average of the two reverse lower terms is at least

```math
\boxed{\quad \frac{v}{2(n-1)}\, c\alpha [1-2\alpha\epsilon]_+.\quad}\qquad\text{(8)}
```

The bound includes the exact Bernoulli term. All parameters can be chosen separately for every level.

To bound the conditional probability couple to an unconditional F with **at most one swap**. When both memberships are wrong, exchange j and h. When one is wrong fix it by a swap with an eligible undistinguished element. When both are right do nothing. In each of the four cases the output has the conditional law by permutation symmetry on the other $`n-2`$ indices. Any one swap lowers every row mass by at most $`1/d`$. Consequently an unconditional estimate for $`\min_i z_i \lt q=\rho+1/d`$ suffices for $`\epsilon`$.

## 2. A bound that does not grow with n

Let $`p=l/n`$, $`0 \lt q \lt p`$, $`A_*=d\,D_{\rm Ber}(q\Vert p)`$, $`b_i=\sum_j a_{ij}^2`$, and let $`B\ge\sum_i b_i=1+v`$. For $`A_*\ge1`$ it suffices to take

```math
\epsilon=\frac{2p B}{(p-q)^2} A_* e^{-A_*}.\qquad\text{(9)}
```

Here is a proof. Two separate one-row estimates are useful. First, for $`t \gt 0`$,

```math
E e^{-t z_i}\le\prod_j(1-p+p e^{-t a_{ij}})\le (1-p+p e^{-t/d})^d.
```

For the first inequality expand $`e^{-t}\prod_j[1+(e^{t a_{ij}}-1)\mathbf1_{j\notin F}]`$. Joint omission probabilities are at most the products, and the coefficients are nonnegative. For the second use the chord of the convex function $`\log(1-p+p e^{-t x})`$ on $`[0,1/d]`$ and sum. Minimization in t gives $`\Pr(z_i \lt q)\le e^{-A_*}`$.

Second, the elementary symmetric mean of the $`e^{-t a_{ij}}`$ of order l is at most the arithmetic mean to power l. This follows by pair averaging, which increases the symmetric mean. From $`e^{-x}\le1-x+x^2/2`$ for $`x\ge0`$,

```math
E e^{-t z_i}\le\exp(-pt+p t^2 b_i/2),\qquad
\Pr(z_i \lt q)\le\exp[-(p-q)^2/(2p b_i)].
```

Let $`D=(p-q)^2/(2p)`$. The minimum of the two bounds is at most $`b_i A_*e^{-A_*}/D`$. Indeed for $`D/b_i\le A_*`$ use the first, otherwise use that $`x e^{-x}`$ decreases above 1. Sum over rows. This step replaces a factor n by a bound in terms of the squared norm. Formula (9) decreases in p at fixed q for $`p \gt q`$ and $`A_*\ge1`$.

## 3. Uniform finite constants

Suppose $`n\ge N\ge d`$, and let $`p_0=j/1000`$ for $`1\le j \lt 1000`$. On all levels with $`p\ge p_0`$ take any $`r\in\lbrace 4,\ldots,d-2\rbrace`$ with $`q=(r+1)/d \lt p_0`$ and $`X=e^{-A_*(p_0)} \lt 1/3`$. Use $`\rho=r/d`$, $`\beta=1/r`$, $`L_0=1-2\beta/3`$ (slightly weaker), $`\alpha\ge Np_0/(1+Np_0)`$ and $`[1-2\epsilon]_+`$ in (8). This gives a constant valid on the full suffix. A candidate r is chosen in floating point. Every contribution is then verified with fractions. Specifically

```math
X=(p_0/q)^{r+1}((1-p_0)/(1-q))^{d-r-1}.
```

For $`2^hX\ge1`$ one has $`-\log X\le .694h`$. This follows from the positive Taylor series of $`e^{.694} \gt 2`$. Use these rational upper bounds in (9) and round the reciprocals of the square-root factors in c conservatively.

Take the running maximum of all suffix bounds, initially zero, giving a nondecreasing function f on $`[0,1]`$ with $`0\le f\le1`$. If $`I=\int_0^1 f(p)\,dp`$, the right sum on the grid $`l/n`$ gives

```math
\frac1{n-1}\sum_{l=1}^{n-1}f(l/n)\ge\frac{nI-1}{n-1}\ge\frac{NI-1}{N-1}.
```

Sum (8) and use $`H\le v/[2(1-1/d)]`$ from $`h''(x)=1/(1-x)`$ on the entry range. It follows that

```math
\log P(A)\ge G(A)\ge (1-1/d)\frac{NI-1}{N-1}\,H .
```

Limits for zeros may use the same uniform bounds at $`A_\delta=(1-\delta)A+\delta J`$, which still satisfies the cap and the squared norm bound.
If all entries are at most $`1/d`$, the refinement at the end of the [common bound](common_curvature.md) allows the smaller penalty $`(1+\beta)^2/d`$ in place of $`\beta(1+\beta)^2`$ in $`c`$.

## 4. The numbers used for the large orders

**Corollary.** Let $`D`$ be doubly stochastic of order $`N'\ge10^6`$ with all entries at most $`1/d`$ and $`\sum D_{ij}^2\le10`$. Then $`G(D)\ge b\,H(D)`$ for $`(d,b)=(810,.9054)`$, $`(9800,.9833)`$, $`(28000,.9914)`$, $`(36000,.9926)`$ and $`(25000,.9907)`$.

This is the bound above with $`N=10^6`$, $`B=10`$ and the smaller penalty. The formula is written out after Proposition 7 of [part 6](../part6_large_orders.md#3-the-inputs), and the program [cuts.py](../programs/large/cuts.py) computes the five numbers in interval arithmetic.

## 5. All entries at most 1/150

**Theorem.** Every doubly stochastic matrix with $`\max a_{ij}\le\frac1{150}`$ satisfies (LW) for all $`0\le t\le\frac12`$.

*Proof with exact scalar computation.* The cap implies $`n\ge150`$, and at $`n=150`$ it forces $`A=J`$. Use section 3 with the smaller penalty and $`2000`$ intervals.

- If $`150\le n\le225`$, then $`\sum a_{ij}^2\le\frac n{150}`$, so $`v\le.50`$. With $`B=2`$ and $`N=150`$ the lower coefficient is above $`.70298`$. By the [table of sufficient constants](enough.md#3-a-table-of-sufficient-constants) $`.620`$ is enough for $`n\ge100`$ and $`v\le.50`$.
- If $`n\ge225`$ and $`H\le.50`$, then $`\sum a_{ij}^2=1+v\le2`$. With $`B=2`$ and $`N=225`$ the lower coefficient is above $`.70662`$. For $`v\le.80`$ the constant $`.704`$ is enough. For $`v \gt .80`$ we have $`H \gt .40`$, and $`.699`$ is enough by [part 4](../part4_far_from_J.md).
- If $`n\ge225`$ and $`.50\le H\le1.80`$, then $`1+v\le4.6`$. The lower coefficient is above $`.69986`$, and $`.667`$ is enough.
- For $`H\ge1.80`$ use Theorem 3. ∎

A second calculation with other rounding gives at least $`.702500`$, $`.706134`$ and $`.699402`$. The [page on small entries](small_entries.md) raises the cap.
