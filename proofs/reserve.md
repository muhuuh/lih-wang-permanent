# Some columns first, with a reserve of rows

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

This page gives a general lower bound for the permanent of a doubly stochastic matrix. A set $`C`$ of columns is drawn first. A set $`U`$ of rows with equal entries in $`C`$ serves as a reserve: these rows absorb the changes that the first draw causes in the other columns. The bound has no exceptional orders and allows zeros. The [general step](completion.md) behind the classes with a random first matching has the same structure.

## 1. Statement

Let $`\phi(x)=(1-x)\log(1-x)`$, $`h(x)=x+\phi(x)`$, $`\beta_n(x)=h(x)-h(\frac1n)-h'(\frac1n)(x-\frac1n)\ge0`$, $`d_m=\frac{m!}{m^m}`$ and $`f(m)=m\log(1+\frac1m)=\log\frac{d_m}{d_{m+1}}`$. Let $`G`$ be the [entropy score](score.md), so $`\log P(A)\ge G(A)`$.

Let $`A`$ be doubly stochastic of order $`n\ge2`$, $`C`$ a set of $`K`$ columns with $`1\le K\lt n`$, $`J'`$ the set of the other $`N=n-K`$ columns, and let the rows be split into $`I`$ and a nonempty set $`U`$.

- $`\beta_j=\frac1{|U|}\sum_{i\in U}a_{ij}`$. Let $`B`$ be $`A`$ with the rows of $`U`$ replaced by their mean, so $`b_{ij}=a_{ij}`$ on $`I`$ and $`b_{ij}=\beta_j`$ on $`U`$.
- $`r_i=1-\sum_{j\in C}b_{ij}`$. On $`U`$ this is one number, and $`\bar x=\sum_{i\in U}r_i`$.
- $`q_{ij}=\frac{b_{ij}}{r_i}`$ for $`j\in J'`$. We write $`q_{Uj}`$ for the common value on $`U`$.
- $`g_j=\sum_{i\in U}a_{ij}`$ is the reserve of the column $`j`$, $`l_j=1-\sum_{i\in I}q_{ij}`$ its smallest possible value, and $`P_j=\max_{i\in I}q_{ij}`$. Maxima over an empty set are $`0`$.

**Hypotheses.** (H1) $`r_i\gt0`$ for every row. (H2) $`l_j\ge0`$ for every $`j\in J'`$, that is $`g_j\ge\sum_{i\in I}a_{ij}\frac{1-r_i}{r_i}`$.

(H2) is a condition on each column: its reserve must be at least the mass that it can lose. It is enough that $`g_j\ge\max_{i\in I}(1-r_i)`$ for all $`j\in J'`$. Both hypotheses together imply $`|U|\ge K`$.

**Theorem 1.** Assume (H1) and (H2). Let $`\nu`$ be the law of largest entropy of the matchings of $`C`$ into the rows with the edge marginals $`b_{ij}`$, $`X_i`$ the indicator that the row $`i`$ is not used, $`x=\sum_{i\in U}X_i`$, $`C_j=1-\sum_{i\in I}X_iq_{ij}`$ and $`m_j=xq_{Uj}`$. For every outcome the matrix $`D`$ of order $`N`$ on the unused rows and the columns $`J'`$ with

```math
D_{ij}=q_{ij}\ (i\in I),\qquad D_{ij}=\frac{C_j}x\ (i\in U)
```

is doubly stochastic, and

```math
G(A)\ \ge\ G(B)\ \ge\ \sum_i\sum_{j\in C}\beta_n(b_{ij})-\Lambda(n,K)+E\,G(D)-E\sum_{j\in J'}C_j\log\frac{C_j}{m_j}\qquad\text{(1)}
```

with $`\Lambda(n,K)=\sum_{m=N}^{n-1}[f(n-1)-f(m)]`$ and $`0\le\Lambda(n,K)\le\frac{K(K-1)}{4(n-1)(n-K)}`$.

**Theorem 2.** Assume in addition $`|U|\gt K`$. Let $`c\ge0`$ be such that $`G(D)\ge\frac c2(\|D\|_F^2-1)`$ for every doubly stochastic $`D`$ of order $`N`$ whose entries are at most

```math
\max\Bigl\lbrace \max_{I\times J'}q_{ij},\ \min\Bigl[\frac1{|U|-K},\ \max_{j\in J'}\max\Bigl(\frac{l_j}{|U|-K},\frac{l_j+KP_j}{|U|}\Bigr)\Bigr]\Bigr\rbrace
```

and for which $`\|D\|_F^2\le\sum_{I\times J'}q_{ij}^2+\max_j\min(1,l_j+KP_j)`$. Then

```math
G(A)\ \ge\ \sum_{i\in I}\sum_{j\in C}\beta_n(a_{ij})+|U|\sum_{j\in C}\beta_n(\beta_j)-\Lambda(n,K)+\frac c2V-\min(Q,Q') ,\qquad\text{(2)}
```

```math
V=\sum_i\sum_{j\in J'}r_i\Bigl(q_{ij}-\frac1N\Bigr)^2=\sum_{I\times J'}\frac{a_{ij}^2}{r_i}+\sum_{j\in J'}\frac{g_j^2}{\bar x}-1,
```

```math
Q=\sum_{j\in J'}k\bigl(l_j,(|U|-K)q_{Uj}\bigr)\min\Bigl\lbrace \sum_ir_i(1-r_i)q_{ij}^2,\ \sum_i(1-r_i)q_{ij}^2-\frac1K\Bigl(\sum_i(1-r_i)q_{ij}\Bigr)^2,\ 2\Bigl(S_2-\frac{S_1^2}{S_0}\Bigr)\Bigr\rbrace ,
```

```math
Q'=\sum_{j\in J'}k(l_j,g_j)\min\Bigl\lbrace \sum_{i\in I}r_i(1-r_i)q_{ij}^2,\ \sum_{i\in I}(1-r_i)q_{ij}^2-\frac1K\Bigl(\sum_{i\in I}(1-r_i)q_{ij}\Bigr)^2\Bigr\rbrace ,
```

with $`S_e=\sum_ir_i(1-r_i)q_{ij}^e`$ (read the third entry as $`0`$ if $`S_0=0`$) and

```math
k(l,m)=\int_0^1\frac{1-s}{(1-s)m+sl}\,ds=\frac{l\log\frac lm-l+m}{(l-m)^2},\qquad k(l,l)=\frac1{2l},\quad k(0,m)=\frac1m .
```

Columns with $`g_j=0`$ contribute $`0`$ to $`Q`$ and $`Q'`$. The function $`k`$ falls in both arguments, $`k\le\frac1m`$ and $`k\le\frac1{2\min(l,m)}`$.

A suitable number $`c`$ is given by the [score of a matrix with small entries](small_entries_score.md#3-uniform-finite-constants).

**Averaging first.** By [Proposition 2 on the score](score.md) $`G(A)\ge G(A')`$ if $`A'`$ arises from $`A`$ by replacing groups of columns and then groups of rows by their means. So (1) and (2) hold with the right side computed from $`A'`$, if $`A'`$ satisfies the hypotheses.

## 2. The first draw

**Product form.** Let $`\Omega`$ be the set of matchings of $`C`$ into the rows that only use entries $`b_{ij}\gt0`$. For $`\omega\in\Omega`$ and small $`\varepsilon\gt0`$ the matrix $`\frac{b-\varepsilon\mathbf1_\omega}{1-\varepsilon}`$ on the columns $`C`$ is nonnegative with column sums $`1`$ and row sums at most $`1`$; here (H1) is used. By Birkhoff's theorem it is a mixture of elements of $`\Omega`$. So there is a law with marginals $`b`$ and full support. Hence $`\nu`$ is unique, has full support, and $`\nu(\omega)`$ is proportional to $`\prod_{e\in\omega}w_e`$ with $`w\gt0`$ on the support of $`b`$. By uniqueness $`\nu`$ is invariant under permutations of the rows in $`U`$. Moreover $`E\,X_i=r_i`$.

**Signs.** $`\mathrm{Cov}(X_i,X_k)\le0`$ for $`i\ne k`$. *Proof.* Take two independent copies. Their union splits into alternating paths and cycles, and the ends of the paths are rows. Exchanging the copies on one component keeps the product weight. In $`2\,\mathrm{Cov}=E(X_i-X_i')(X_k-X_k')`$ the ends of different paths cancel, and two ends of the same path give $`-1`$. ∎

**Lemma 3.** For every real vector $`y`$

```math
\mathrm{Var}\Bigl(\sum y_iX_i\Bigr)\ \le\ \sum_i(1-r_i)y_i^2-\frac1K\Bigl(\sum_i(1-r_i)y_i\Bigr)^2,\qquad\mathrm{Var}\Bigl(\sum y_iX_i\Bigr)\ \le\ 2\sum_ir_i(1-r_i)(y_i-t)^2
```

for every real $`t`$, and $`\mathrm{Var}(\sum y_iX_i)\le\sum_ir_i(1-r_i)y_i^2`$ if $`y\ge0`$.

*Proof.* The last claim follows from the signs. For the second one, $`\sum X_i=N`$ is constant, so the rows of the covariance matrix have sum $`0`$, and the variance is $`\frac12\sum_{i\ne k}(-\mathrm{Cov}(X_i,X_k))(y_i-y_k)^2`$. Use $`(y_i-y_k)^2\le2(y_i-t)^2+2(y_k-t)^2`$.

For the first claim let $`p(z)=E\prod_{i\text{ used}}z_i`$. It is the multiaffine part of a constant times $`\prod_{c\in C}\sum_iw_{ic}z_i`$. This product has no zero with all $`\mathrm{Im}\,z_i\gt0`$. Cutting a polynomial with this property at degree $`1`$ in one variable keeps the property or gives $`0`$. To see this, write $`F=\sum F_kz_i^k`$ and fix the other variables in the upper half-plane. If $`F_0\not\equiv0`$, it has no zero there by Hurwitz' theorem, and $`\frac{F_1}{F_0}=-\sum\frac1{\zeta_k}`$ over the zeros $`\zeta_k`$ of $`F`$ in $`z_i`$ has imaginary part at most $`0`$. So $`F_0+z_iF_1`$ has no zero with $`\mathrm{Im}\,z_i\gt0`$. If $`F_0\equiv0`$, use the limit $`F/z_i`$ for $`z_i\to0`$. So $`p`$ has no zero with all $`\mathrm{Im}\,z_i\gt0`$. It is homogeneous of degree $`K`$ with $`p(\mathbf1)=1`$. For real $`y`$ all zeros of $`s\mapsto p(s\mathbf1+y)`$ are real, so $`p(\mathbf1+sy)=\prod_{k=1}^K(1+st_k)`$ with real $`t_k`$. The second derivative of $`\log p(\mathbf1+sy)`$ at $`s=0`$ is $`-\sum t_k^2\le-\frac1K(\sum t_k)^2`$ with $`\sum t_k=\sum_i(1-r_i)y_i`$. On the other hand it is $`\mathrm{Var}(\sum y_iX_i)-\sum_i(1-r_i)y_i^2`$. ∎

## 3. Proof of Theorem 1

*$`D`$ is doubly stochastic.* Exactly $`K`$ rows are used. $`C_j\ge l_j\ge0`$. Rows of $`I`$ have the sum $`1`$. $`\sum_jC_j=N-\sum_IX_i=x`$, so the unused rows of $`U`$ have the sum $`1`$ if $`x\gt0`$. The sum of the column $`j`$ is $`\sum_IX_iq_{ij}+C_j=1`$. If $`x=0`$, all $`C_j=0`$ and no row of $`U`$ is left.

*Means.* $`E[X_iD_{ij}]=b_{ij}`$ on $`J'`$. This is clear on $`I`$. On $`U`$ the mean is the same for all rows by invariance, and the sum is $`E\,C_j=1-\sum_Ia_{ij}=g_j`$.

*Entropy.* Draw $`\omega`$ from $`\nu`$ and then a permutation of the remaining lines from the law of largest entropy for $`D`$. The union has marginals $`B`$ and determines both parts. So

```math
G(B)\ \ge\ \Bigl[\mathcal H(\nu)+\sum_Cb\log b\Bigr]+\sum_{J'}b\log b-E\sum D\log D+\log\frac{d_N}{d_n}+E\,G(D) .
```

By (M) of [Random partial matchings](matching.md) the bracket is at least $`\sum_C\phi(b)-\sum_ir_i\log r_i`$. Since the rows of $`D`$ have the sum $`1`$ and $`E\,X_i=r_i`$, the terms $`r_i\log r_i`$ and $`\sum_{J'}b\log b`$ can be put into the sum over $`D`$:

```math
G(B)\ \ge\ \sum_C\phi(b)+\log\frac{d_N}{d_n}+E\,G(D)-E\sum_{i,j}D_{ij}\log\frac{D_{ij}r_i}{b_{ij}} .
```

On $`I`$ the logarithm is $`0`$. On $`U`$ $`\frac{D_{ij}r_i}{b_{ij}}=\frac{C_j}{m_j}`$, and the $`x`$ unused rows give $`\sum_jC_j\log\frac{C_j}{m_j}`$. If $`\beta_j=0`$, then $`g_j=0`$, and (H2) forces $`r_i=1`$ wherever $`a_{ij}\gt0`$. So $`C_j=0`$ always.

*The factorial term.* The entries of $`b`$ on $`C`$ have the sum $`K`$, so $`\sum_C\beta_n(b)=\sum_C\phi(b)+Kf(n-1)`$, because $`n\,h(\frac1n)=1-f(n-1)`$. And $`\log\frac{d_N}{d_n}=\sum_{m=N}^{n-1}f(m)`$. The difference is $`\Lambda`$. From $`0\le f'(m)\le\frac1{2m^2}`$ follows $`f(n-1)-f(m)\le\frac{n-1-m}{2N(n-1)}`$. Add over $`m`$. Finally $`G(A)\ge G(B)`$ by Proposition 2 on the score. ∎

## 4. Proof of Theorem 2

*Largest entry and norm of $`D`$.* Let $`\kappa`$ of the used rows lie in $`I`$. Then $`x=|U|-K+\kappa\gt0`$ and $`C_j\le\min(1,l_j+\kappa P_j)`$. So $`\frac{C_j}x\le\frac1{|U|-K}`$, and $`\frac{l_j+\kappa P_j}{|U|-K+\kappa}`$ is monotone in $`\kappa`$. The rows of $`U`$ contribute $`\frac1x\sum_jC_j^2\le\max_jC_j`$ to $`\|D\|_F^2`$.

*Mean of the norm.* By Jensen's inequality for the convex function $`\frac{c^2}x`$

```math
E\,\|D\|_F^2\ \ge\ \sum_{I\times J'}r_iq_{ij}^2+\sum_j\frac{g_j^2}{\bar x}=\sum_i\sum_{j\in J'}r_iq_{ij}^2=1+V .
```

So $`E\,G(D)\ge\frac c2V`$.

*The interaction.* Let $`\psi(c,m)=c\log\frac cm-c+m=(c-m)^2\int_0^1\frac{1-s}{(1-s)m+sc}ds`$. As $`\sum C_j=x=\sum m_j`$, $`C_j\ge l_j`$ and $`m_j\ge(|U|-K)q_{Uj}`$,

```math
\sum_jC_j\log\frac{C_j}{m_j}=\sum_j\psi(C_j,m_j)\ \le\ \sum_jk\bigl(l_j,(|U|-K)q_{Uj}\bigr)(C_j-m_j)^2 .
```

Now $`C_j-m_j=1-\sum_iX_iq_{ij}`$ over all rows, which has mean $`0`$. Lemma 3 with $`y_i=q_{ij}`$ gives $`Q`$. In the second way

```math
E\sum_jC_j\log\frac{C_j}{m_j}=\sum_jE\,C_j\log\frac{C_j}{g_j}-E\,x\log\frac x{\bar x}\ \le\ \sum_jE\,\psi(C_j,g_j)\ \le\ \sum_jk(l_j,g_j)\,\mathrm{Var}(C_j) ,
```

since $`m_j=\frac{g_jx}{\bar x}`$, $`E\,C_j=g_j`$ and $`E\,x\log\frac x{\bar x}\ge0`$ by Jensen's inequality. Lemma 3 for $`y=q`$ on $`I`$ and $`0`$ on $`U`$ gives $`Q'`$. ∎

If $`D`$ has zeros, the bound with $`c`$ is applied to $`(1-\varepsilon)D+\varepsilon J`$, and $`\varepsilon\to0`$. If a row in $`I`$ has $`r_i=0`$, it has no mass on $`J'`$ and is always used. The proof stays valid with $`q_{ij}=0`$ in this row, so (H1) is needed on $`U`$ only: $`\Omega`$ then consists of the matchings that use all these rows, and in the proof of Lemma 3 one takes $`z_iF_1`$ in place of $`F_0+z_iF_1`$ for them. This keeps the property, since $`F_1`$ is the limit of $`(F_0+z_iF_1)/z_i`$ for $`z_i\to i\infty`$ (Hurwitz).
