# A few rows or columns

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

Notation as in the [introduction](../part0_intro.md): $`A`$ is doubly stochastic of order $`n\ge2`$, $`d_m=m!/m^m`$, $`d_0=1`$, $`P(A)=\mathrm{per}\,A/d_n`$, $`h(a)=a+(1-a)\log(1-a)`$, $`h(1)=1`$. Put

```math
\beta_n(a)=h(a)-h(\tfrac1n)-h'(\tfrac1n)(a-\tfrac1n),\qquad H_i=\sum_j\beta_n(a_{ij})
```

for a row $`i`$, and in the same way for a column.

**Lemma 1.** $`\beta_n\ge0`$ on $`[0,1]`$, $`\beta_n(\frac1n)=0`$, and $`\beta_n`$ increases on $`[\frac1n,1]`$. The sum of $`H_i`$ over all rows is $`H(A)`$, and so is the sum over all columns.

*Proof.* $`\beta_n`$ is $`h`$ minus its tangent at $`\frac1n`$, and $`h`$ is convex. Every row sum is $`1`$, so the linear terms cancel in every row and $`H_i=\sum_jh(a_{ij})-n\,h(\frac1n)`$. Summing over $`i`$ gives $`H(A)`$. ∎

**Proposition 2.** Let $`0\le k\le n-1`$ and let $`S`$ be a set of $`k`$ rows or a set of $`k`$ columns. Then

```math
\log P(A)\ \ge\ \sum_{i\in S}H_i-E(n,k),\qquad E(n,k)=\log d_n-\log d_{n-k}-k(n-1)\log\Bigl(1-\frac1n\Bigr)\ \le\ \frac{k^2}{4n(n-k)} .
```

The first inequality also holds for $`k=n`$. The number $`E(n,k)`$ is $`0`$ for $`k=0`$ and $`k=1`$ and does not fall when $`k`$ rises.

*Proof.* Since $`\mathrm{per}\,A=\mathrm{per}\,A^\top`$, we may take rows. By [Lemma 0.5](../part0_intro.md#05-a-lower-bound-for-the-permanent-of-a) for $`A^\top`$

```math
\log\mathrm{per}\,A\ \ge\ \log d_{n-k}+\sum_{i\in S}\sum_j(1-a_{ij})\log(1-a_{ij}) .
```

For each row $`\sum_j(1-a_{ij})\log(1-a_{ij})=\sum_jh(a_{ij})-1=H_i+n\,h(\frac1n)-1`$, and $`n\,h(\frac1n)-1=(n-1)\log(1-\frac1n)`$. Subtract $`\log d_n`$. This is the first inequality.

Put $`g(m)=-(m-1)\log(1-\frac1m)`$ for $`m\ge2`$ and $`g(1)=0`$. Since $`d_m/d_{m-1}=(1-\frac1m)^{m-1}`$, we have $`\log d_m-\log d_{m-1}=-g(m)`$, and therefore

```math
E(n,k)=\sum_{m=n-k+1}^n\bigl(g(n)-g(m)\bigr) .
```

For $`x \gt 1`$ the series $`g(x)=1-\sum_{l\ge1}\frac{x^{-l}}{l(l+1)}`$ shows that $`g`$ increases. So every term of the sum is nonnegative and the term $`m=n`$ is $`0`$. This gives the statement about small and rising $`k`$. Further

```math
g'(x)=\sum_{j\ge2}\frac{x^{-j}}j\le\frac12\sum_{j\ge2}x^{-j}=\frac1{2x(x-1)} ,
```

so $`g(n)-g(m)\le\frac12\bigl[\log(1-\frac1n)-\log(1-\frac1m)\bigr]`$ for $`2\le m\le n`$. For $`k\le n-1`$ all $`m`$ in the sum are at least $`2`$, and $`\sum_{m=n-k+1}^n\log(1-\frac1m)=\log\frac{n-k}n`$. With $`x=\frac kn`$ this gives

```math
E(n,k)\le\frac k2\log\Bigl(1-\frac1n\Bigr)-\frac12\log(1-x)\le-\frac x2-\frac12\log(1-x)=\frac12\sum_{j\ge2}\frac{x^j}j\le\frac{x^2}{4(1-x)}=\frac{k^2}{4n(n-k)} . \qquad\blacksquare
```

The bound of Lemma 0.5 is known in substance (Gurvits, Lelarge, Davis). The explicit loss $`E(n,k)`$ is computed here.
