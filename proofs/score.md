# The entropy score

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

Let $`A`$ be doubly stochastic of order $`n`$. For a random permutation $`\sigma`$ with $`\Pr(\sigma(i)=j)=a_{ij}`$ for all $`i,j`$ we say that its law has marginals $`A`$. By Birkhoff's theorem such laws exist. With Shannon entropy $`\mathcal H`$, $`d_m=m!/m^m`$ and $`0\log0=0`$ put

```math
G(A)=\max_{\text{laws with marginals }A}\mathcal H(\sigma)+\sum_{i,j}a_{ij}\log a_{ij}-\log d_n,\qquad P(A)=\mathrm{per}\,A/d_n .
```

**Proposition 1.** $`G(A)\le\log P(A)`$.

*Proof.* For every law $`\pi`$ with marginals $`A`$, Jensen's inequality for the logarithm gives

```math
\log\mathrm{per}\,A\ \ge\ \log\sum_{\sigma:\,\pi(\sigma) \gt 0}\pi(\sigma)\,\frac{\prod_ia_{i\sigma(i)}}{\pi(\sigma)}\ \ge\ \mathcal H(\pi)+\sum_\sigma\pi(\sigma)\sum_i\log a_{i\sigma(i)}=\mathcal H(\pi)+\sum_{i,j}a_{ij}\log a_{ij} . \qquad\blacksquare
```

**Proposition 2.** Let $`\bar A`$ arise from $`A`$ by replacing a set of columns by their average, or a set of rows by their average. Then $`G(A)\ge G(\bar A)`$. Zero entries are allowed.

*Proof.* The definition of $`G`$ does not change under transposition, so we may take columns. Let $`S`$ be the set of the columns that are kept and $`m=n-|S|\ge1`$. Let $`r_i=\sum_{j\notin S}a_{ij}`$, so that $`\bar a_{ij}=r_i/m`$ for $`j\notin S`$.

*Step 1: the score of the averaged matrix.* Averaging a law with marginals $`\bar A`$ over the $`m!`$ orders of the equal columns keeps the marginals and does not lower the entropy. So there is a maximal law that is symmetric in these columns. Its entropy is $`\mathcal H(\nu)+\log m!`$, where $`\nu`$ is its restriction to $`S`$, an injection law with $`\Pr(M(c)=i)=a_{ic}`$ for $`c\in S`$. In the other direction every such injection law can be completed uniformly. Hence, with $`\nu`$ the injection law of largest entropy with these marginals,

```math
G(\bar A)=\mathcal H(\nu)+\sum_i\sum_{c\in S}a_{ic}\log a_{ic}+\sum_ir_i\log r_i+\log d_m-\log d_n ,
```

because $`\log m!+\sum_ir_i\log\frac{r_i}m=\log d_m+\sum_ir_i\log r_i`$, as $`\sum_ir_i=m`$.

*Step 2: duality.* The maximum in $`G(A)`$ is a finite concave problem with linear constraints, and

```math
G(A)+\log d_n=\inf_{W \gt 0}\Bigl[\log\mathrm{per}\,W-\sum_{i,j}a_{ij}\log\frac{w_{ij}}{a_{ij}}\Bigr],
```

where the infimum runs over all matrices with positive entries. (This is the Fenchel–Moreau theorem for the convex function $`W\mapsto\log\mathrm{per}\,W`$ of the variables $`\log w_{ij}`$. If $`A`$ has zeros, the infimum need not be attained.)

*Step 3: a lower bound for every $`W`$.* Fix $`W \gt 0`$. The coefficient of $`\prod_{c\in S}z_c`$ in $`\prod_i\sum_jw_{ij}z_j`$ is

```math
Q(z)=\sum_M\prod_{c\in S}w_{M(c),c}\prod_{i\text{ unused}}l_i(z),\qquad l_i(z)=\sum_{j\notin S}w_{ij}z_j ,
```

where $`M`$ runs over the injections of $`S`$ into the rows. $`Q`$ is real stable and homogeneous of degree $`m`$ in $`m`$ variables, and its coefficient of $`\prod_{j\notin S}z_j`$ is $`\mathrm{per}\,W`$. By Gurvits' theorem $`\mathrm{per}\,W\ge d_m\inf_{z \gt 0}Q(z)/\prod_{j\notin S}z_j`$. For the law $`\nu`$ Jensen's inequality gives

```math
\log Q(z)\ \ge\ \mathcal H(\nu)+\sum_i\sum_{c\in S}a_{ic}\log w_{ic}+\sum_ir_i\log l_i(z) ,
```

since the row $`i`$ is unused with probability $`r_i`$. By the weighted inequality of the means with the weights $`a_{ij}/r_i`$

```math
r_i\log l_i(z)\ \ge\ \sum_{j\notin S}a_{ij}\log\frac{w_{ij}z_j}{a_{ij}}+r_i\log r_i .
```

The columns of $`A`$ have sum $`1`$, so each $`\log z_j`$ appears exactly once and cancels against $`\prod_jz_j`$. Together

```math
\log\mathrm{per}\,W-\sum_{i,j}a_{ij}\log\frac{w_{ij}}{a_{ij}}\ \ge\ \log d_m+\mathcal H(\nu)+\sum_i\sum_{c\in S}a_{ic}\log a_{ic}+\sum_ir_i\log r_i=G(\bar A)+\log d_n .
```

Take the infimum over $`W`$. ∎

If the averaging is done for a larger set of columns, the score does not rise: apply Proposition 2 to $`\bar A`$ itself.
