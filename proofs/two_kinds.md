# At most two different rows or columns

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

**Theorem.** Let $`n\ge11`$ and let $`A`$ be a doubly stochastic matrix of order $`n`$ that has at most two different rows, or at most two different columns. Then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$. Zero entries are allowed.

For three or four different rows see [part 9](../part9_few_different_rows.md). The proof there starts with the Proposition below.

The proof compares the [entropy score](score.md) of such a matrix with $`H(A)`$. The comparison holds for every $`n\ge3`$. It is also used for the [nearly separate groups](groups.md).

Write $`d_n=n!/n^n`$, $`P(A)=\mathrm{per}\,A/d_n`$, $`h(x)=x+(1-x)\log(1-x)`$, $`H(A)=\sum h(a_{ij})-n^2h(1/n)`$, and let $`G(A)`$ be the entropy score.

**Proposition.** Let $`A`$ be doubly stochastic of order $`n\ge3`$. Split its columns into two nonempty groups of sizes $`k`$ and $`l=n-k`$ with $`k\le l`$. Put $`p_i=\sum_{j\in\text{first group}} a_{ij}`$ and $`u=k/n`$. Let $`B`$ have the row $`i`$ equal to $`p_i/k`$ on the first group and $`(1-p_i)/l`$ on the second. Then

```math
\log P(A)\ \ge G(A)\ \ge G(B)\ \ge c_{n,k} H(B),\qquad
c_{n,k}=\begin{cases}(n-2)/(n-1)&k=1,\\
1-k/[n(k-1)+1]&k\ge2.
\end{cases}\qquad\text{(1)}
```

In particular $`c_{n,k}\ge(n-1)/(n+1)`$. The same holds for rows.

The first two inequalities are the Propositions 1 and 2 of [The entropy score](score.md). The second one is used twice, to average the two groups one after the other. Only the last inequality is left to prove.

## 1. The entropy law of the first group

The set T of rows receiving a column in the first group has size k and inclusion probabilities p. Given T, uniform bijections within each group realize the marginals of B and attain the largest possible conditional entropy $`\log(k!l!)`$. Write $`S(p)`$ for maximum entropy of such a T and $`b(x)=-x\log x-(1-x)\log(1-x)`$. Direct cancellation gives

```math
G(B)=S(p)-\sum_i b(p_i)-\log\left[\binom nk u^k(1-u)^l\right],\qquad
H(B)=\sum_i F(p_i)-nF(u),\quad F(x)=k h(x/k)+l h((1-x)/l).
```

First assume all $`p_i`$ are strictly between 0 and 1. The polytope $`\sum p_i=k,\ 0\le p_i\le1`$ has only indicator vectors at vertices, since two fractional coordinates can be perturbed and exactly one is impossible. A small uniform component may be subtracted and the remainder renormalized inside that polytope. Hence a full support law exists. The entropy maximizer has full support by mixing, and Lagrange multipliers give weights $`w_i \gt 0`$ with law proportional to $`\prod_{i\in T}w_i`$. In log weights the Hessian of the log normalizer is the indicator covariance, positive definite on the zero-sum subspace since all k-sets occur. Thus the weights vary smoothly after fixing their common scale, and $`dS=-\sum_i\log w_i\,dp_i`$ by differentiation.

## 2. A transfer across the mean

Take $`x=p_i\ge u\ge y=p_j`$ with $`x \gt y`$. Use $`D=\partial_i-\partial_j`$ on the fixed-sum hyperplane. Write $`a,b_0,c,d`$ for probabilities of patterns $`10,01,11,00`$ on these two rows. Then $`a/b_0=w_i/w_j`$ and $`a-b_0=x-y`$. Put $`\theta=1-cd/(ab_0)`$. For $`k,l\ge2`$, writing $`e_s`$ for the elementary symmetric sums in the other $`n-2`$ weights,

```math
\frac{cd}{ab_0}=\frac{e_{k-2} e_k}{e_{k-1}^2}
\le\frac{(k-1)(l-1)}{kl},\qquad \theta\ge\delta:=\frac{n-1}{kl}.
```

For completeness, differentiate $`\prod_{r\ne i,j}(1+w_r z)`$ exactly $`k-2`$ times. The result has degree l and all roots real negative by Rolle. For its first three coefficients $`A_0,A_1,A_2`$, Cauchy applied to the inverse root magnitudes gives $`2A_0A_2\le(1-1/l)A_1^2`$. Substitution gives the displayed inequality.

Now $`x(1-y)=a-\theta ab_0`$ and $`y(1-x)=b_0-\theta ab_0`$. Consequently

```math
DG=\log\frac{x(1-y)b_0}{y(1-x)a}
=\log\left(1+\frac{\theta(x-y)}{1-\theta a}\right)
\ge \log\left(1+\frac{\delta(x-y)}{1-\delta x(1-y)}\right).
```

Meanwhile

```math
DH=F'(x)-F'(y)=\log(1+X),\qquad X=\frac{(n-1)(x-y)}{(k-x)(l-1+y)}.
```

The term added to 1 in the lower bound for $`DG`$ equals $`R X`$, where

```math
R=\frac{(k-x)(l-1+y)}{kl-(n-1)x(1-y)}
=1-\frac{lxy+k(1-x)(1-y)}{kl-(n-1)x(1-y)}.
```

The denominator is positive, at least $`(k-1)(l-1)`$. The fraction subtracted from 1 is linear fractional in each variable separately. Its maximum on $`[u,1]\times[0,u]`$ occurs at a corner. The four values are

```math
0,\quad\frac{k}{n(k-1)+1},\quad\frac{l}{n(l-1)+1},\quad
\frac{n}{n^2-n+1}.
```

The largest is the second, since $`s/[n(s-1)+1]`$ decreases in s and $`k\le l\le n`$. Hence $`DG\ge\log(1+c_{n,k} X)\ge c_{n,k} DH`$ by concavity of log.

For $`k=1`$, the subset law is prescribed. Here $`DG=\log[(1-y)/(1-x)]\ge x-y`$ and $`DH=DG+\log[(n-2+x)/(n-2+y)]\le DG+(x-y)/(n-2)`$. This gives the first constant in (1).

## 3. Integration and endpoints

Move mass from any coordinate above u to any one below u until the first of them reaches u, freezing coordinates at u. Each move follows $`-D`$ and decreases or preserves $`G-c_{n,k}H`$. In at most $`n-1`$ moves all entries equal u, where both scores are zero. This proves the last inequality of (1) in the interior. For endpoints approach p by mixing with the uniform vector. Compactness of the simplex of laws and continuity of entropy give upper semicontinuity of S, which suffices for the lower bound. This also covers deterministic T. ∎

## 4. Proof of the theorem

By transposition we may assume that $`A`$ has at most two different columns. If all columns are equal, $`A=J`$. Otherwise let the first group contain the equal columns of the kind that occurs less often. Then $`B=A`$, and (1) gives $`\log P(A)\ge\frac{n-1}{n+1}H(A)\ge\frac56H(A)`$.

If $`\|A-J\|_F^2\le V_1(n)`$, Theorem 4 applies, and if $`H(A)\ge H_1(n)`$, Theorem 3. In all other cases $`\log P(A)\ge c(n)H(A)`$ is [enough](enough.md#6-constants-for-every-order-from-11-up), and $`c(n)\le.6747\lt \frac56`$ for all $`n\ge11`$. ∎
