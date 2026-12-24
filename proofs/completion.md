# Completing a random first matching

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

The classes with [free columns and corrected column sums](corrected_sums.md), [free columns and corrections on the support](overlap.md), [weighted corrections](weighted.md), [scattered large entries](scattered.md), [a large diagonal](diagonal.md) and [a free square](free_square.md) are all proved in the same way. First a random matching is drawn that contains the large entries. Then the remaining lines are filled with a doubly stochastic matrix whose entries are small. This page collects the common steps.

Notation: $`\phi(x)=(1-x)\log(1-x)`$, $`h(x)=x+\phi(x)=\sum_{m\ge2}\frac{x^m}{m(m-1)}`$, $`u(j)=j^2h(\frac1j)`$, $`d_m=\frac{m!}{m^m}`$, and $`G`$ is the [entropy score](score.md). So $`\log P(A)\ge G(A)`$ and $`H(A)=\sum h(a_{ij})-u(n)`$.

## 1. The general step

Let $`A`$ be doubly stochastic of order $`n`$ and $`E`$ a set of cells. Let a random matching inside $`E`$ have the edge marginals $`a_{ij}`$ for $`(i,j)\in E`$. Let $`X_i`$ and $`Y_j`$ be the indicators of the unused rows and columns, $`r_i=E\,X_i`$, $`c_j=E\,Y_j`$, and let $`N`$ be the number of unused rows. Suppose that $`N\ge N_0\ge2`$ always, and that for each outcome there is a doubly stochastic matrix $`D`$ on the unused rows and columns such that

- $`D`$ is $`0`$ on $`E`$, so the first matching can be read off from a completed permutation, and
- $`E[X_iY_jD_{ij}]=a_{ij}`$ for $`(i,j)\notin E`$.

The *price* of the completion is

```math
\mathcal D=E\sum_{(i,j)\ \text{unused}}D_{ij}\log\frac{D_{ij}\,r_ic_j}{a_{ij}} .
```

**Lemma 1.** If the matching has the largest entropy for its marginals, then

```math
G(A)\ \ge\ \sum_E\phi(a_{ij})+E\log\frac{d_N}{d_n}+E\,G(D)-\mathcal D .
```

If instead its entropy is smaller than the largest one by at most $`K`$, subtract $`K`$ on the right.

*Proof.* Draw the matching and then a permutation of the unused lines from the law of largest entropy for $`D`$. The union is a random permutation with the marginals $`A`$, and it determines both parts. So the entropies add up, and with the definition of $`G`$

```math
G(A)\ \ge\ \Bigl[\mathcal H+\sum_Ea\log a\Bigr]+\sum_{E^c}a\log a-E\sum D\log D+E\log\frac{d_N}{d_n}+E\,G(D) .
```

By (M) of [Random partial matchings](matching.md) the bracket is at least $`\sum_E\phi(a)-\sum r_i\log r_i-\sum c_j\log c_j`$. The rows and columns of $`D`$ have the sum $`1`$, so $`\sum_ir_i\log r_i=E\sum D_{ij}\log r_i`$, and the same for columns. Also $`\sum_{E^c}a\log a=E\sum D_{ij}\log a_{ij}`$. ∎

**Lemma 2.** If moreover $`0\le b\le1`$ and $`G(D)\ge b\,H(D)`$ for all outcomes, then

```math
G(A)\ \ge\ b\,H(A)+(1-b)\sum_Eh(a_{ij})+b\Bigl[E\sum_{\text{unused}}h(D_{ij})-\sum_{E^c}h(a_{ij})\Bigr]-\mathcal D-\frac{s}{2N_0}-\frac{b\,s}{6(N_0-1)(n-1)} ,\qquad\text{(1)}
```

where $`s=\sum_Ea_{ij}=E(n-N)`$. The bracket is at least $`0`$. If $`a_{ij}=E[X_iY_jD_{ij}]`$ and $`w_{ij}=E\,X_iY_j\gt0`$, the cell $`(i,j)`$ contributes at least $`\frac{a_{ij}^2}2\bigl(\frac1{w_{ij}}-1\bigr)`$ to it.

*Proof.* For $`j\ge2`$ $`\log\frac{d_{j-1}}{d_j}=1-\sum_{m\ge1}\frac1{m(m+1)j^m}\ge1-\frac1{2(j-1)}`$. So $`E\log\frac{d_N}{d_n}\ge s-\frac s{2N_0}`$, and $`\sum_E\phi(a)+s=\sum_Eh(a)`$. Next $`H(D)=\sum h(D_{ij})-u(N)`$, and

```math
0\le u(N)-u(n)\le\frac{n-N}{6(N-1)(n-1)} ,
```

because $`u(j)=\sum_{m\ge2}\frac{j^{2-m}}{m(m-1)}`$, $`\frac1{m(m-1)}\le\frac16`$ for $`m\ge3`$, and $`\sum_{m\ge3}(N^{2-m}-n^{2-m})=\frac1{N-1}-\frac1{n-1}`$. This gives (1). By Jensen's inequality $`E[X_iY_jh(D_{ij})]\ge w\,h(\frac{a_{ij}}w)`$ with $`w=w_{ij}`$, and $`w\,h(\frac aw)-h(a)=\sum_{m\ge2}\frac{a^m(w^{1-m}-1)}{m(m-1)}`$, where all terms are nonnegative. Keep the term $`m=2`$. ∎

## 2. Signs of the covariances

**Lemma 3.** Let the matching have product weights: its probability is proportional to $`\prod w_e`$, on the matchings inside $`E`$ that cover a given set of lines. Then two unused indicators on the same side have covariance at most $`0`$, and two on opposite sides have covariance at least $`0`$.

*Proof.* Take two independent copies. Their union splits into alternating paths and cycles. Exchanging the two copies on one component keeps the product weight and the covered lines. In $`2\,\mathrm{Cov}(X_i,X_k)=E(X_i-X_i')(X_k-X_k')`$ the ends of different paths cancel. The two ends of one path give $`-1`$ if they are on the same side, and $`+1`$ otherwise. ∎

The law of largest entropy with given marginals has product weights, if some law with these marginals gives positive probability to all matchings in question. This is the case if the entries $`a_{ij}`$ are positive on $`E`$ and the masses of the lines that need not be covered are below $`1`$: then a small multiple of the uniform law can be split off. For matrices with zeros take $`E`$ to be the positive cells. Rows without mass outside the selected columns are among the lines that must be covered.

**Lemma 4.** In Lemma 3 let $`\Sigma`$ be the covariance matrix of the vector $`(X,-Y)`$. Its entries off the diagonal are at most $`0`$ and its rows have the sum $`0`$. So for all vectors $`g_k`$, one for each line, with centered indicators $`\zeta_k`$ of $`(X,-Y)`$,

```math
E\Bigl\|\sum_k\zeta_kg_k\Bigr\|^2=\sum_{k\lt l}(-\Sigma_{kl})\|g_k-g_l\|^2\ \le\ 2\sum_k\Sigma_{kk}\|g_k-g\|^2\qquad\text{for every fixed }g .
```

*Proof.* The rows have the sum $`0`$ because $`\sum X_i-\sum Y_j`$ is constant. For the inequality use $`\|g_k-g_l\|^2\le2\|g_k-g\|^2+2\|g_l-g\|^2`$. ∎

If all columns of a set $`F`$ of $`k`$ columns are used and no other column, then $`\sum X_i=n-k`$ is constant, and Lemma 4 holds for $`X`$ alone with $`\Sigma_{ii}=r_i(1-r_i)`$. By [Lemma 3 here](reserve.md#2-the-first-draw) moreover $`\mathrm{Var}(\sum y_iX_i)\le\sum_i(1-r_i)y_i^2-\frac1k\bigl(\sum_i(1-r_i)y_i\bigr)^2`$.

## 3. The price of a relative change

For $`0\le\theta\lt1`$ let

```math
c_\theta=\frac{\theta+(1-\theta)\log(1-\theta)}{\theta^2},\qquad c_0=\frac12 .
```

**Lemma 5.** $`(1+y)\log(1+y)-y\le c_\theta\,y^2`$ for all $`y\ge-\theta`$. Moreover $`c_\theta\le\frac12+\frac\theta{6(1-\theta)}`$.

*Proof.* $`\frac{(1+y)\log(1+y)-y}{y^2}=\int_0^1\frac{1-t}{1+ty}dt`$ falls in $`y`$, and at $`y=-\theta`$ it is $`c_\theta`$. The series of $`h`$ gives $`c_\theta=\sum_{m\ge2}\frac{\theta^{m-2}}{m(m-1)}`$, and $`\frac1{m(m-1)}\le\frac16`$ for $`m\ge3`$. ∎

So if $`D_{ij}=q_{ij}(1+y_{ij})`$ with $`y_{ij}\ge-\theta`$ and the sum of all $`q_{ij}y_{ij}`$ over the unused cells has mean $`0`$, the price of $`D`$ relative to $`q`$ is at most $`c_\theta\,E\sum q_{ij}y_{ij}^2`$.

## 4. The end of each proof

The matrix $`D`$ has small entries. So $`G(D)\ge b\,H(D)`$ follows from [the score of a matrix with small entries](small_entries_score.md#3-uniform-finite-constants), with a number $`b`$ that depends on the largest entry, the norm and the order of $`D`$. Then (1) is compared with [what is enough](enough.md): outside the zones of Theorems 3 and 4 it suffices that $`G(A)\ge.6221\,H(A)`$ for $`n\ge1000`$, where $`.204\lt H(A)\lt1.454`$ may be assumed. For $`151\le n\lt1000`$ it suffices that $`G(A)\ge.627\,H(A)`$.
