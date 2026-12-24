# Free columns and corrections on the support

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

Select $`k`$ columns $`F`$ and draw a random injection of them first, as for [corrected column sums](corrected_sums.md). Here the sums of the other columns are corrected only where the matrix is positive. So zeros are allowed everywhere. The other columns must have enough common mass.

**Theorem 1.** Let $`n\ge1000`$, select k arbitrary columns F of a doubly stochastic A of order n, set $`N=n-k`$, and $`r_i=1-\sum_{j\in F}a_{ij}`$. Suppose

```math
a_{ij}\le M r_i/N\qquad(j\notin F).
```

Then (LW) holds for all $`0\le t\le1/2`$ if M and k satisfy a row of the following table. The same holds for rows in place of columns. There is no lower bound on $`r_i`$.

| M | maximum $`1000k/n`$ |
|---:|---:|
|1.05|85|
|1.10|75|
|1.20|57|
|1.30|43|
|1.40|32|
|1.50|23|
|1.60|17|
|1.65|14|
|1.67|13|

With the additional assumption $`\sum_i\min(a_{ij},a_{ih})\ge .45`$ for any two remaining columns j,h, (LW) also holds for **$`M=2.10`$ and $`1000k/n\le10`$**.

## 1. Conditional projection

Draw the injection of F with the largest entropy for the marginals A, and let X be the indicators of the unused rows. Their covariances are at most 0 by [Lemma 3 of the general step](completion.md#2-signs-of-the-covariances). Put $`u_i=1-r_i`$ and $`p_{ij}=a_{ij}/r_i`$ for the remaining columns. On rows with $`r_i=0`$ take $`p_i`$ uniform and leave all their adjustments zero. They are never available. Write $`w=k/N,\ a=Mw`$. Let $`\gamma`$ be a lower bound on the pairwise overlap of the remaining columns of A. One always has $`\gamma=2-M`$ as an admissible lower bound because the sum of their entrywise maxima is at most $`\sum_i r_i M/N=M`$. Put $`\lambda=\gamma-a`$, assume $`\lambda \gt 4a`$, and set

```math
\eta=\frac{2a}{\lambda-4a},\qquad \theta=2\eta \lt 1 .
```

For every possible X all pairs of remaining columns of p restricted to the available rows have overlap at least $`\lambda`$, since at most k rows are omitted.

For each i consider the matrix $`L_i=\mathrm{diag}(p_i)-p_i p_i^\top`$, treating the row as a column vector when necessary. Let $`L_X=\sum_i X_i L_i`$. It kills constants. For any z with maximum at j and minimum at h,

```math
(L_Xz)_j-(L_Xz)_h\ge\lambda\,\mathrm{osc}(z).
```

Indeed each available row gives at least $`\min(p_{ij},p_{ih})(z_j-z_h)`$ by comparing with its own mean of z. Applying this to eigenvectors shows the eigenvalues on the zero-sum subspace are at least $`\lambda`$. For any zero-sum vector s take the zero-sum solution $`z=L_X^{-1}s`$ on this subspace and set $`R_i=L_i z`$ on available rows. Then

```math
\sum_i X_i R_i=s,\quad \mathbf1^\top R_i=0,\quad
|R_{ij}|\le p_{ij}\mathrm{osc}(s)/\lambda,\quad
\sum_i X_i\sum_{j:p_{ij} \gt 0} R_{ij}^2/p_{ij}
= z^\top L_Xz\le\|s\|^2/\lambda .\qquad\text{(1)}
```

The equality follows from the variance formula for each $`L_i`$. In particular no positive mass is placed at a zero.

## 2. Correct the means before using the projection

Consider adjustments e supported on p, zero on unavailable deterministic rows, with zero row sums and $`\sum_i r_i e_i=0`$. Use the norm $`\max_{p_{ij} \gt 0}|e_{ij}|/p_{ij}`$. Set $`q_i=p_i+e_i`$ and $`s=\sum_i X_i q_i-\mathbf1`$. This has zero coordinate sum and expectation zero. Compute R from (1), and map e to $`e'_i=E[R_i\mid X_i=1]`$ for $`r_i \gt 0`$ and zero otherwise. This map preserves the indicated space since $`E s=0`$.

At zero adjustment, $`|s_j|\le a`$ since $`\sum u_i p_{ij}`$ and the sum over omitted rows both belong to $`[0,a]`$. Changing e by norm t changes each coordinate of s by at most $`2at`$, using $`\sum r_i e_i=0`$ and $`X_i-r_i=u_i-(1-X_i)`$. Thus by (1) the map has Lipschitz constant $`4a/\lambda \lt 1`$ and its value at zero has norm at most $`2a/\lambda`$. Its unique fixed point has norm at most $`\eta`$. At that point (1) bounds R by $`\eta p`$ as well.

Use $`D_i=q_i-R_i`$ on available rows. It is doubly stochastic, $`E[X_i D_i]=r_i p_i`$, and $`|D_{ij}-p_{ij}|\le\theta p_{ij}`$. Thus D has cap $`(1+\theta)M/N`$ and squared norm at most $`(1+\theta)M`$.

## 3. Price of the projection

Define

```math
Z^2=\sum_{i,j} r_i e_{ij}^2/p_{ij},\quad
Y^2=E\sum_{i,j} X_i (D_{ij}-p_{ij})^2/p_{ij},
\qquad V=E\|\sum_i (X_i-r_i)p_i\|^2 .
```

All terms with denominator zero are taken as zero. By the fixed point, $`E\sum X_i R_{ij}^2/p_{ij}`$ summed over both indices is $`Y^2+Z^2`$ by conditional variance. For any column j Lemma 4 there gives

```math
E(\sum_i(X_i-r_i)e_{ij})^2
\le 2\sum_i r_i u_i e_{ij}^2
\le 2a\sum_i r_i e_{ij}^2/p_{ij}
```

since $`u_i p_{ij}\le a`$ for $`k\ge1`$. With (1) and the triangle inequality in mean square,

```math
\lambda(Y^2+Z^2)\le (\sqrt V+\sqrt{2a}Z)^2,\qquad
Y^2\le V/(\lambda-2a).
```

For the last inequality use Cauchy with coefficients $`\sqrt{\lambda-2a},\sqrt{2a}`$. The case $`k=0`$ needs no correction.

Also

```math
V\le\min\left(\sum_i r_i u_i \|p_i\|^2,\ 2\sum_i r_i u_i\|p_i-\mathbf1/N\|^2\right)
\le \min(M,2(M-1)) w.
```

Use the covariance signs directly for the first bound and Lemma 4 for the second. The relative entropy cost of D against p is at most $`c_\theta Y^2`$, with $`c_\theta\le1/2+\theta/[6(1-\theta)]`$ by Lemma 5 there.

## 4. Finish

For all rows of the table [overlap.py](../programs/classes/overlap.py) checks $`\theta \lt 1`$, $`N\ge900`$, $`(1+\theta)M/N\le1/375`$ and $`(1+\theta)M \lt 10`$. Apply [Section 3 on the score of small entries](small_entries_score.md#3-uniform-finite-constants) with $`B=10,N_{\min}=900,d=375`$, 700 intervals and the sharper penalty. It gives $`b=.83`$ in $`G(D)\ge bH(D)`$. Now use Lemma 2 of the general step with $`E`$ the set of all cells in F, $`C_F=\sum_{i}\sum_{j\in F}h(a_{ij})`$ and $`W=\frac12\sum_ir_iu_i\|p_i\|^2`$, as for [corrected column sums](corrected_sums.md). By Cauchy

```math
W\ge(k-\sum_i u_i^2)/(2N)\ge k/(2N)-w C_F
```

since $`\sum_i u_i^2\le k\sum_{i=1}^n\sum_{j\in F}a_{ij}^2\le2k C_F`$. Hence

```math
G(A)\ge bH(A)+(1-b-bw)C_F
-(1-b)w/2-w/[6(N-1)]-c_\theta V/(\lambda-2a).
```

The coefficient of $`C_F`$ is positive. Drop this term. At $`H\ge.204`$ the result exceeds $`.6221H`$ for all ten rows by the exact calculation of the program. The price bounds are increasing in w, and the cap and factorial errors use the smallest allowed N. For the other values of H use Theorems 3 and 4. ∎

## 5. A test for a single matrix

The proof of Theorem 1 gives a test for a single matrix. Keep F, N, X, p, r and u. All suprema and infima below may use any family of N-subsets containing the possible unused sets. The simplest family is all N-subsets. A sharper family may exclude sets whose omitted rows cannot be matched to F. Define

```math
\begin{split}
\lambda_\infty &\le \inf_X\min_{j\ne h}\sum_i X_i\min(p_{ij},p_{ih}),\\
\lambda_2 &\le \inf_X\lambda_{\min}(L_X|_{\mathbf1^\perp}),\\
A &\ge\sup_X\mathrm{osc}\left(\sum_i(X_i-r_i)p_i\right),\\
B &\ge\sup_X\max_{j\ne h}\sum_i|X_i-r_i|(p_{ij}+p_{ih}),\\
U &\ge\max_{ij}u_i p_{ij}.
\end{split}
```

One may always use $`\lambda_2=\lambda_\infty`$ when the first bound is established. **Theorem 2.** Assume
$`\lambda_\infty \gt B`$, $`\theta=2A/(\lambda_\infty-B) \lt 1`$ and $`\lambda_2 \gt 2U`$.
Use any upper bound V on the variance of the uncorrected column sums, for instance the sum over columns of

```math
\min\left(\sum_i r_i u_i p_{ij}^2,\ 2\sum_i r_i u_i (p_{ij}-t_j)^2\right),
\quad t_j=\sum_i r_i u_i p_{ij}/\sum_i r_i u_i
```

with zero when the denominator vanishes. If $`G(D)\ge bH(D)`$ at order N on the cap $`(1+\theta)\max p`$ and squared norm at most $`(1+\theta)^2\sum_{ij}p_{ij}^2`$, then

```math
G(A_{\rm original})\ge bH(A_{\rm original})+(1-b)C_F+bW
-[k-\log(d_N/d_n)]-\frac{k}{6(N-1)(n-1)}
-\frac{c_\theta V}{\lambda_2-2U}.
```

Here $`A_{\rm original}`$ is the given doubly stochastic matrix, $`C_F`$ and $`W`$ are as above, and $`d_m=m!/m^m`$.

**Proof.** The map in section 2 moves zero by at most $`A/\lambda_\infty`$. Its Lipschitz bound is $`B/\lambda_\infty`$ by estimating the change of each column difference with the displayed weighted absolute sums. Hence the fixed point and the realization adjustments both have relative norm at most $`\theta/2`$. For the mean-square part, (1) uses $`\lambda_2`$ instead of $`\lambda_\infty`$ and the estimate on the centered adjustments uses $`2U`$ instead of $`2a`$. Thus $`Y^2\le V/(\lambda_2-2U)`$. Use the exact factorial term $`\log(d_N/d_n)`$. The price bound follows. This argument also permits replacing the overlap-based inverse bound by any proved bound $`\mathrm{osc}(L_X^{-1}s)\le\mathrm{osc}(s)/\lambda_\infty`$ for zero-sum s, even when the pairwise minimum is zero. ∎

**How to compute the bounds.** With all N-subsets, every extremum except the eigenvalue is a sort per column pair. For the overlap take the N smallest minima. For A take the N largest differences $`p_{ij}-p_{ih}`$, using ordered pairs and subtracting the r-weighted sum (which is zero). For B write $`|X_i-r_i|=r_i+(1-2r_i)X_i`$ and take the N largest signed summands. For the eigenvalue one may also bound $`L_X`$ below by $`\sum_i L_i`$ minus an upper bound on the omitted sum. For example $`L_i\preceq\mathrm{diag}(p_i)`$, so subtract the largest top-k column sum times the identity.
