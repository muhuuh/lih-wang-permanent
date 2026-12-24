# A free square

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

In the classes of this page a square block of $`A`$ is arbitrary. It may contain large entries in many rows and columns, in any pattern. In the first class the cross rectangles next to the square are constant along each line. In the second class they may vary, and the square is smaller.

**Theorem 1.** Let $`A_0`$ be doubly stochastic of order n and, after separate permutations of rows and columns, of the form

```math
A_0=\begin{pmatrix}
X & r\mathbf1_N^\top/N\\
\mathbf1_N c^\top/N & (1-\tau/N)Y
\end{pmatrix}.
```

Here X is any $`k\times k`$ nonnegative matrix with row and column sums at most one, r and c are its row and column deficits, $`\sum r=\sum c=\tau`$, $`N=n-k`$, and Y is any doubly stochastic matrix of order N with maximum entry at most $`1/d`$. In particular the cap is on **Y after normalization**. Let $`k\ge1`$. If n, k and d satisfy a row of the following table, then (LW) holds for $`A_0`$ and all $`0\le t\le1/2`$.

| n at least | k at most | d | conditional score coefficient b |
|---:|---:|---:|---:|
|160|$`n/10`$|140|.675|
|200|$`n/7`$|160|.702|
|250|$`n/6`$|200|.743|
|310|$`.18n`$|250|.779|
|375|$`.19n`$|300|.805|
|1000|$`n/5`$|300|.805|

So at order 1000 a $`200\times200`$ square is arbitrary. Zeros are allowed. The number b is only used in the proof.

**Example.** At $`n=1000,k=200`$ take $`X=.2J_{200}+.035(I_{200}-J_{200})`$, where $`J_m`$ has entries $`1/m`$. Both cross rectangles have entries .001. Let Y be the uniform average of 500 consecutive cyclic shifts of order 800. The lower right square is $`.8Y`$. All 200 diagonal entries of X exceed .035, whereas the lower right has 300 zeros per line. All rows and columns are distinct. Here $`v=199\cdot.035^2+.8^2(800/500-1)=.627775`$ and $`.3138 \lt H \lt .326`$ by $`v/2\le H\le v/[2(1-\max a)]`$. So this matrix lies outside the zones of Theorems 3 and 4. With 300 shifts in place of 500, $`v=199\cdot.035^2+.8^2(800/300-1) \gt 1.30`$ and $`H \lt .68`$.

## 1. Condition only on X

Take a maximum-entropy partial matching of X with its prescribed marginals. Write Z for the number of unmatched rows in the square, necessarily also the number of unmatched columns there. Write $`s=k-\tau`$ for its expected matching size and

```math
V=\tfrac12\left(\sum_i r_i(1-r_i)+\sum_j c_j(1-c_j)\right).
```

Then $`E Z=\tau,\ \mathrm{Var}\,Z\le V`$ by [Lemma 3 of the general step](completion.md#2-signs-of-the-covariances). One can first use positive entries and positive deficits, and then pass to the limit, since G is upper semicontinuous.

Conditional on the matching, fill the remaining rows and columns with an entropy-maximizing permutation of

```math
D_Z=\begin{pmatrix}0_{Z\times Z}& \mathbf1_{Z\times N}/N\\
\mathbf1_{N\times Z}/N &(1-Z/N)Y\end{pmatrix}.
```

All indicated rectangular ones matrices have entries one. This is doubly stochastic. Its mean marginals, together with the matching, are exactly $`A_0`$. Apply Lemma 1 of the general step with E = the cells of X. Writing $`d_j=j!/j^j`$ and $`h(a)=a+(1-a)\log(1-a)`$, this gives

```math
G(A_0)\ge\sum_X h(x)-s+ E\log(d_{N+Z}/d_n)+E G(D_Z)
-E[(N-Z)\log((N-Z)/(N-\tau))].
```

The cross-rectangle contributions to the relative entropy price vanish: on an unused top row the actual entries $`1/N`$ equal the reference entries $`r_i/N`$ divided by $`r_i`$, and similarly on the left. The remaining ratio is constant on the lower right.
The factorial term is at least $`s-s/(2N)`$ as in Lemma 2 there.
Taylor bounds the last cost by $`V/[2(N-k)]`$.

## 2. The entropies

Write $`u(a)=a^2h(1/a)`$. Then

```math
\sum_X h(x)+E H(D_Z)\ge
H(A_0)+V/N-[u(N)-u(n)].
```

Indeed the lower right entries compare by Jensen, and the two cross rectangles contribute the difference
$`N\sum_{d_i\in(r,c)}[d_i h(1/N)-h(d_i/N)]`$,
summing both lists with multiplicities. This is at least $`V/N`$ by the power series $`h(x)=\sum_{m\ge2}x^m/[m(m-1)]`$, retaining the quadratic. Also $`E u(N+Z)\le u(N)`$ and

```math
0\le u(N)-u(n)\le\frac{k}{6(N-1)(n-1)}
```

by the same series since $`(m-2)/(m(m-1))\le1/6`$ for $`m\ge3`$, integrating the derivative bound $`1/[6(a-1)^2]`$.

Assume $`H(A_0)\le1.81`$. Then $`\|A_0\|_F^2\le4.62`$. For $`x=k/N\le1/4`$ every $`D_Z`$ has squared norm at most $`4.62/(1-x)^2+2x \lt 10`$ and cap $`1/d`$. By [Section 3 on the score of small entries](small_entries_score.md#3-uniform-finite-constants) with $`B=10`$, lower order d and 1500 intervals, $`G(D_Z)\ge bH(D_Z)`$ with b from the table. Combine to get

```math
G(A_0)\ge bH(A_0)+(1-b)\sum_X h(a)
-\frac{s}{2N}+\left(b-\frac1{2(1-x)}\right)V/N
-\frac{b k}{6(N-1)(n-1)} .
```

## 3. A one-variable loss bound

Put $`y=s/k`$, $`w=V/k`$. Then $`0\le w\le y(1-y)`$ by concavity, and $`\sum_X h(a)\ge (s-V)/(2k)`$ by summing Cauchy over rows and over columns, then averaging. Indeed $`\sum(1-r_i)^2=s-\sum r_i(1-r_i)`$, and similarly for c. Thus the loss before the last factorial-size error is at most

```math
x(y/2-z w)-(1-b)(y-w)/2,\qquad z=b-1/[2(1-x)].
```

This is increasing in x on the indicated range, since $`z \lt 1/2,\ w\le y`$ and z decreases. At the maximum x of each row, $`B=(1-b)/2-xz \gt 0`$. Use $`w\le y(1-y)`$ to bound the expression by $`Ay-By^2\le A^2/(4B)`$ with $`A=x(1/2-z)`$. Consequently

```math
G(A_0)\ge bH(A_0)-\Delta,\qquad
\Delta=A^2/(4B)+b x/[6(N_{\min}-1)]
```

using maximum x and the minimum N of the row. The pairs $`(b,\Delta)`$ are checked by the program [free_square.py](../programs/classes/free_square.py).

For the first five rows $`H \gt .1575`$ may be assumed by Theorem 4, and the coefficient .627 is [enough](enough.md). For the last row $`H \gt .204`$ may be assumed, and .623 is enough. For $`H\ge1.81`$ use Theorem 3. In each row $`(b-\text{required coefficient})H-\Delta \gt .0006`$. ∎

## 4. Matrices near this class

**Theorem 2.** Let A be doubly stochastic of order n, and let $`A_0`$ be a matrix of the same order as in Theorem 1 with $`H(A_0)\le1.81`$ and the number b of its row. If

```math
\sum_{ij}(A_0)_{ij}\log((A_0)_{ij}/A_{ij})+b(H(A)-H(A_0))\le.0006
```

then (LW) holds for A and all $`0\le t\le1/2`$. Terms with $`(A_0)_{ij}=0`$ count as zero, and $`A_{ij}=0\lt (A_0)_{ij}`$ gives infinity.

*Proof.* Sample the entropy-maximizing permutation law of $`A_0`$ in the log-sum bound for $`\mathrm{per}\,A`$. This gives $`\log P(A)\ge G(A_0)-\sum A_0\log(A_0/A)`$. Use the result of §3 with the actual H(A) in the upper requirement. ∎

## 5. Cross rectangles that vary

After separate permutations of rows and columns let

```math
A=\begin{pmatrix}X&U\\ V&C\end{pmatrix}
```

be doubly stochastic, X of order k, C of order $`m=n-k`$. Put $`r_i=1-\sum_j X_{ij}`$ and $`c_j=1-\sum_i X_{ij}`$. For a pair $`(M,P)`$ require

```math
C_{ab}\le M/m,\qquad U_{ib}\le r_i P/m,\qquad V_{aj}\le c_j P/m .
```

Zeros are allowed, also $`r_i=0`$ and $`c_j=0`$. The following table gives numbers $`k_0`$ for a base order $`n_0`$ and a pair $`(M,P)`$.

**Theorem 3.** Let $`k_0`$ be an entry of the table, $`n\ge n_0`$ and $`1\le k\le k_0n/n_0`$. If the three bounds hold with the pair $`(M,P)`$ of its column, then (LW) holds for A and all $`0\le t\le1/2`$.

| $`n_0`$ | (1.10,1.25) | (1.25,1.50) | (1.50,1.50) | (1.60,2.00) |
|---:|---:|---:|---:|---:|
|160|3|–|–|–|
|180|6|–|–|–|
|200|7|4|–|–|
|250|12|8|4|–|
|300|16|11|6|3|
|400|24|17|10|6|
|500|33|22|15|9|
|700|48|34|22|13|
|1000|77|55|37|23|

*The completion.*

Use the partial matching of largest entropy on X with these edge marginals, as in section 1. Let R and T indicate its unused rows and columns. Then $`ER=r,ET=c`$, the counts agree, and distinct indicators on each side have nonpositive covariance, by Lemma 3 of the general step. Use normalized rows $`p_{ib}=U_{ib}/r_i`$ and normalized columns $`q_{aj}=V_{aj}/c_j`$. For zero deficits use uniform vectors since those labels are never unused.

Put $`w=k/m,\ \delta=Pw,\ \lambda=2-M-2\delta`$. Use a residual matrix on the unused labels together with the bottom m labels on both sides. Set the unused part of X to zero, the available strips to p and q. The row and column adjustments needed in C are

```math
d=q(c-T),\qquad e=p^\top(r-R).
```

They have equal sums, zero expectations and each coordinate has absolute value at most $`\delta`$. Write $`D_1,D_2`$ for the diagonal matrices of the row and column sums of C. These sums are at least $`1-\delta`$. Solve

```math
\mathcal L\binom z y=\binom d e,\qquad
\mathcal L=\begin{pmatrix}D_1&C\\C^\top&D_2\end{pmatrix}
```

orthogonally to $`(\mathbf1,-\mathbf1)`$. On this subspace $`\mathcal L\succeq\lambda I`$. Indeed $`M J_m-C`$ is nonnegative with all sums at most $`M-1+\delta`$, so its Euclidean operator norm is at most that number by Cauchy. The term $`2M z^\top J_m y`$ is nonnegative because the sums of z and y agree. The table ensures $`\lambda \gt 0`$.

Use $`C_{ab}(1+z_a+y_b)`$ in the last square. This meets the margins and has exactly the desired means since the inverse acts on a fixed space and is linear. The potential vector has norm at most $`\sqrt{2m}\delta/\lambda`$. Every row and column of C has norm at most $`\sqrt{M/m}`$. Substitute in the individual equations to obtain

```math
|z_a+y_b|\le\theta=\frac{2\delta}{1-\delta}\left(1+\frac{\sqrt{2M}}\lambda\right) \lt 1 .
```

The conditional matrix D is doubly stochastic. Its cap is at most $`B/m`$, $`B=\max(P,(1+\theta)M)`$, and squared norm at most $`(1+w)B`$. Its order is at least m. The first matching is recoverable from the upper square of the completed permutation.

*The price.*

Let

```math
T_0=\sum_i r_i(1-r_i)+\sum_j c_j(1-c_j),\qquad
s=\sum X_{ij}/k .
```

For $`k \gt 0`$, $`T_0\le 2ks(1-s)`$ by concavity. Since each normalized strip vector is nonnegative and has squared norm at most $`P/m`$, the covariance signs give
$`E(\|d\|^2+\|e\|^2)\le P T_0/m`$.
No assertion on correlations between d and e is needed. The divergence price is zero on the two strips. On C the cost is at most

```math
c_\theta E\sum C_{ab}(z_a+y_b)^2
\le c_\theta P T_0/(m\lambda)
```

by the positive inverse bound and the same Taylor coefficient $`c_\theta`$ as in Lemma 5 of the [general step](completion.md#3-the-price-of-a-relative-change). The linear terms vanish by the mean identities.

Suppose the conditional score bound is $`G(D)\ge bH(D)`$. As in section 2 Jensen's inequality gains at least $`T_0/(2m)`$ from the strips before multiplying by b. For instance
$`\sum_b[r_i h(p_{ib})-h(r_i p_{ib})]\ge r_i(1-r_i)\sum_b p_{ib}^2/2\ge r_i(1-r_i)/(2m)`$.
The corrected last square contributes at least its original h-sum by Jensen. The other terms are those of section 2, with expected matching size ks. Hence

```math
G(A)\ge bH(A)+(1-b)\sum_X h(X_{ij})-
\frac{ks}{2m}-\left(\frac{c_\theta P}\lambda-\frac b2\right)\frac{T_0}{m}
-\frac{b k}{6(m-1)(n-1)} .
```

Cauchy gives $`\sum_X h\ge s^2/2`$. Set $`g=2w(c_\theta P/\lambda-b/2)_+`$. Completing the square in s gives the sufficient bound

```math
G(A)\ge bH(A)-\frac{(w/2+g)^2}{4((1-b)/2+g)}-\frac{w}{6(n-1)} .
```

*The scalars.* For each entry of the table the program [free_square_cross.py](../programs/classes/free_square_cross.py) checks $`\theta \lt 1`$, $`(1+w)B\le10`$ and $`B/m\le1/d`$ for the indicated d in the output. It verifies the corresponding b by [Section 3 on the score of small entries](small_entries_score.md#3-uniform-finite-constants) at $`N_{\min}=d`$, 600 intervals, sharper penalty. It uses $`H \gt .1575`$ and the coefficient .627 for base orders below 1000, and $`.204,.6221`$ for the last row. All margins are positive.

For increasing n at fixed or smaller k/n use the same upper w as at the base, the same b and the larger lower bound on m. The bound before completing the square worsens with w and g for $`0\le s\le1`$, so one can complete the square with the base bounds. Thus each comparison covers all subsequent orders. ∎
