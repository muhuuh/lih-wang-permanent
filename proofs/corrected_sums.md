# Free columns and corrected column sums

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

Select $`k`$ columns $`F`$ and draw a random injection of them first. On the unused rows the other columns then have sums that differ a little from $`1`$. This page corrects these sums. The method needs a positive lower bound on the entries outside $`F`$, relative to their rows. There is no condition on the entries in $`F`$. They may be large, and they may be zero.

**Theorem 1.** Let A be doubly stochastic of order n, select any k columns F, put $`N=n-k \gt 2`$, and on each row write

```math
u_i=\sum_{j\in F}a_{ij},\quad r_i=1-u_i \gt 0,\quad
p_{ij}=a_{ij}/r_i\ (j\notin F),\quad x_{ij}=Np_{ij}.
```

Thus p has row sums 1 and $`\sum r_i p_{ij}=1`$. Write $`M=\max x_{ij}`$ and $`e_i=u_i M/(N-2)`$. In each remaining column take numbers $`h_j,l_j\ge0`$ such that

```math
h_j\ge\frac{\sum_i u_i x_{ij} - \mathrm{bottom}_k x_{\cdot j}+\sum_i e_i}{N},
\qquad
l_j\ge\frac{\mathrm{top}_k x_{\cdot j}-\sum_i u_i x_{ij}+\sum_i e_i}{N},
```

where top and bottom denote sums of k entries. One can simply drop the subtracted terms. Suppose for some $`\theta \lt 1`$ that $`x_{ij} \gt e_i`$ and $`h_j\le\theta(x_{ij}-e_i)`$ for all i,j outside F. Let

```math
B\ge \sum_{i=1}^n\sum_{j\notin F}(x_{ij}+e_i)^2/N^2,\qquad
1/d\ge\max_{ij}(x_{ij}+e_i+l_j)/N,
```

where the notation on the sum includes **all rows** and only columns outside F. Assume $`G(D)\ge bH(D)`$ for all doubly stochastic D of order N with squared norm at most B and entries at most $`1/d`$, where $`0\le b\le1`$. Define

```math
C_F=\sum_{i=1}^n\sum_{j\in F}h(a_{ij}),\quad
W=\tfrac12\sum_i r_i u_i\|p_i\|^2,\quad
V_j=\frac1{N^2}\min\bigg\lbrace \sum_i r_i u_i(x_{ij}+e_i)^2,\
2\sum_i r_i u_i(|x_{ij}-z_j|+e_i)^2\bigg\rbrace
```

where $`C_F`$ uses all rows and selected columns, and $`z_j`$ is any constant per column. Put $`c_\theta=[\theta+(1-\theta)\log(1-\theta)]/\theta^2`$ with $`c_0=1/2`$. Then

```math
\boxed{
G(A)\ge bH(A)+(1-b)C_F+bW-\frac{k}{2N}
-\frac{k}{6(N-1)(n-1)}
- c_\theta\sum_{j\notin F} V_j\,\frac1N\sum_i\frac1{x_{ij}-e_i}.}\qquad\text{(S)}
```

One may replace $`k/(2N)`$ with the smaller exact $`k-\log(d_N/d_n)`$, $`d_n=n!/n^n`$.

*Proof of Theorem 1, the correct means.*

Take the maximum entropy injection of F with marginals A on F. Write X for the indicators of unused rows. Then $`\sum X_i=N`$, $`EX=r`$, and $`\Sigma=\mathrm{Cov}\,X`$ is a graph Laplacian with diagonal $`r_i u_i`$ by Lemmas 3 and 4 on [completing a first matching](completion.md#2-signs-of-the-covariances). Set $`T=\mathrm{diag}(r)^{-1}\Sigma/N`$. It kills constants, $`r^\top T=0`$, and its absolute row sums are $`2u_i/N \lt 1`$. Define

```math
q=(I-T)^{-1}p .
```

Then $`q\mathbf1=\mathbf1`$, $`r^\top q=\mathbf1^\top`$. Per column, $`|(Tq)_i|\le u_i\,\mathrm{osc}(q)/N`$ by the signs. Hence $`\mathrm{osc}(q)\le\mathrm{osc}(p)/(1-2/N)`$, and $`|N(q_{ij}-p_{ij})|\le e_i`$. In particular q is positive.

On the N unused rows the correction is

```math
s_j=\sum_i X_i q_{ij}-1,\qquad D_{ij}=q_{ij}-s_j/N.
```

We have $`-l_j\le s_j\le h_j`$ by counting the k omitted rows and using the error bound on q in the available sum. Also $`\sum_j s_j=0`$. Consequently D is nonnegative, doubly stochastic, and has the claimed cap. Subtracting the column excess divided by N decreases the squared norm by $`\sum_j s_j^2/N`$ since the excesses sum to zero. This proves the claimed norm bound. Crucially

```math
E[X_i D_{ij}]=r_i q_{ij}-(\Sigma q)_{ij}/N=r_i p_{ij}.
```

Using p in the correction in place of q would generally give the wrong marginals.

*The price.*

In [Lemma 1 of the general step](completion.md#1-the-general-step) with E = all cells in the columns F the price is

```math
{\cal D}= E\sum X_i D_{ij}\log(D_{ij}/p_{ij}).
```

Replacing p by q in this expression only increases it, by $`\sum_i r_i D_{\rm KL}(p_i\Vert q_i)`$. For $`z\ge-\theta`$ one has $`(1+z)\log(1+z)-z\le c_\theta z^2`$ by Lemma 5 there. Use $`z=-s_j/(Nq_{ij})`$, and sum the linear terms, which vanish. The cost is at most

```math
c_\theta\sum_j E s_j^2\,\frac1N\sum_i\frac1{x_{ij}-e_i}.
```

Here $`Es_j=0`$. The variance is at most $`V_j`$ by either the nonpositive off-diagonals on the nonnegative column q, or the Laplacian energy bound
$`\sum_{i \lt h}(-\Sigma_{ih})(q_{ij}-q_{hj})^2\le2\sum_i r_i u_i(q_{ij}-z_j/N)^2`$.

*The score.*

Use Lemma 2 there with $`s=k`$ and $`N_0=N`$. Conditional Jensen gives

```math
E\sum_{\rm available} h(D_{ij})\ge \sum_{i=1}^n\sum_{j\notin F}r_i h(p_{ij})
\ge \sum_{i=1}^n\sum_{j\notin F} h(a_{ij})+W .
```

Here the nonnegative power series of h is used, starting at the quadratic term. Combining these estimates gives (S). The argument allows arbitrary zeros in F. If there are rows with $`r_i=0`$ they may instead be dropped from the residual arrays and the covariance calculation, retaining the same N and taking top and bottom over the actual number of additional omitted rows. ∎

## 2. Two classes for all orders from 1000 up

The notation is that of Theorem 1. The same results hold for selected rows.

**Theorem 2.** Let $`n\ge1000`$. Suppose a set F of $`0 \lt k\le .031n`$ columns, or rows after transposition, meets the following tests.

```math
\min_i r_i\ge.68,\quad .128\le x_{ij}\le 9.30,\quad
\max_{j\notin F}\sum_i u_i x_{ij}/N\le .0375,\quad
C_F\ge .245.
```

Use $`e_i=u_i\,9.30/(N-2)`$ (an upper bound is fine throughout), and require

```math
\max_{j\notin F}\frac1N\sum_i\frac1{x_{ij}-e_i}\le3.25,\qquad
\frac{2}{N^2}\sum_{i=1}^n\sum_{j\notin F}r_i u_i(|x_{ij}-1|+e_i)^2\le.035 .
```

Then (LW) holds for A and all $`0\le t\le1/2`$. There is no assumption on regularity or number of distinct rows. The entries in F need no floor.

**Proof.** It suffices to treat $`.204 \lt H \lt 1.454`$, so $`\|A\|_F^2\le1+2H\le4`$. We have $`N\ge969`$, $`k/N\le31/969`$, $`e_i\le.01`$, $`\sum e_i=k\cdot9.30/(N-2)`$. We can use $`h_j=.038,l_j=.31`$ even when dropping the subtracted terms. Thus $`\theta=1/3`$ and $`d=100`$ work. Take $`B=10`$ since

```math
\sum (x_{ij}+e_i)^2/N^2\le1.1\cdot4/.68^2+11(n/N)(.01)^2 \lt 10 .
```

[Section 3 on the score of small entries](small_entries_score.md#3-uniform-finite-constants) at $`N_{\min}=900`$ gives $`b=.61`$ with 600 intervals. We have $`c_{1/3}\le7/12`$ by bounding all terms of degree at least three in $`h(1/3)`$ using $`1/[j(j-1)]\le1/6`$ and summing the geometric series. Also $`W\ge .68 k/(2N)`$ by Cauchy. By (S), since $`H\le1.454`$,

```math
G(A)-.6221H\ge
-.0121\cdot1.454+.39\cdot.245
- (1-.61\cdot.68)\frac{31}{2\cdot969}
-\frac{31}{6\cdot969\cdot968}
-\frac7{12}\cdot.035\cdot3.25 \gt .00223.
```

∎

**Theorem 3.** For all $`n\ge1000`$ the same conclusion holds under a second set of tests. Keep $`k/n\le.031`$ and assume $`H\le.85`$, $`r_i\ge.61`$, $`.108\le x_{ij}\le11.56`$, $`C_F\ge.377`$. Use $`e_i=u_i\,11.56/(N-2)`$ and replace the pressure, reciprocal and variance limits in the first set by $`.04,3.70,.037`$. Use $`h_j=.041,l_j=.38,\theta=.45,d=80`$, so $`b=.555`$ by the program [rough_blocks.py](../programs/classes/rough_blocks.py). The norm calculation uses $`1+v\le2.7`$. With $`c_\theta\le1/2+\theta/[6(1-\theta)]`$ the same calculation as above gives

```math
G(A)-.6221H\ge
-.0671\cdot.85+.445\cdot.377-(1-.555\cdot.61)\frac{31}{2\cdot969}
-\frac{31}{6\cdot969\cdot968}
-\left(\tfrac12+\tfrac{.45}{6\cdot.55}\right)\cdot .037\cdot3.70 \gt .01302 .
```

∎

## 3. Two explicit matrices of order 1000

The following two matrices, and all doubly stochastic matrices in a small box around each of them, satisfy the conditions of Theorem 2 and Theorem 3, respectively.

On the first 511 labels put diagonal blocks of the sizes $`2^t`$, $`0\le t\le8`$, with the constant entries $`.3/2^t`$. Outside these blocks take a random pattern of entries in the ratio $`1:7`$, drawn once with the generator `default_rng(5)` of NumPy. Scale its rows and columns to the sums $`.7`$ on the first 511 labels and $`1`$ on the other 489 labels. Then add the blocks. Select the first 31 columns.

The program [rough_blocks.py](../programs/classes/rough_blocks.py) first produces a floating proposal and a rational doubly stochastic center with denominator $`10^{11}`$. It encloses a box around that center by integer arrays. The radii are $`2\cdot10^{-9}`$ off the last row and column, $`2\cdot10^{-8}`$ on those borders and $`6\cdot10^{-6}`$ at their intersection. The center is checked exactly. For every doubly stochastic A inside this box, interval comparisons give

```math
1.06920 \lt v \lt 1.06921,\quad C_F \gt .24584,\quad
r_i \gt .68296,\quad .12937\le x_{ij}\le9.268 .
```

The three other upper tests give .036814, 3.22944 and .034461. The lower bound on $`C_F`$ uses only the quadratic and cubic terms. Since $`\max a \lt 1/3`$, $`v/2\le H\le3v/4`$. So these matrices are far away from both zones of Theorems 3 and 4 of the [introduction](../part0_intro.md), and Theorem 2 applies.

The sums of powers for v and $`C_F`$ use arbitrary precision integers. The ratio arrays use outward grid $`10^{-5}`$, the pressure uses upper grid $`10^{-6}`$ for u, and the reciprocal uses upper grid $`10^{-6}`$. All 64-bit integers stay below $`2\cdot10^{17}`$, so there is no overflow. No floating-point comparison is needed.

**Why the exact scaling lies in the box.** With the fixed blocks omitted, let W be the proposed row and column scaling of the 1 and 7 matrix. The script constructs W as an **exact** rational product with denominator $`4\cdot10^{34}`$. It checks each nonzero position with relative tolerance $`10^{-8}`$ inside the box and each zero position after inserting the prescribed block value. It checks row and column errors at most $`10^{-13}`$ relative to the unit scale and $`w_{ij}\ge .0001`$ on the last 489 rows.

Let R and C denote the desired row and column sums. For column log factors z define

```math
a_i(z)=\frac{R_i}{\sum_h w_{ih}\exp z_h},\qquad
F_j(z)=\log C_j-\log\sum_i a_i(z)w_{ij}.
```

Center F by subtracting its last coordinate. On $`z_n=0,\ \mathrm{osc}(z)\le10^{-9}`$ all $`|z_j|\le10^{-9}`$. The uncentered derivative is a stochastic matrix with entries

```math
\sum_i\frac{a_i(z)w_{ij}}{\sum_s a_s(z)w_{sj}}
\frac{w_{ih}\exp z_h}{\sum_l w_{il}\exp z_l}.
```

Each of the last 489 rows supplies two factors at least .00009 by the stated checks, so every entry exceeds .000003. Subtracting the common .000003 in each column shows the oscillation contraction factor is at most .997. At zero $`|a_i(0)-1| \lt 1.5\cdot10^{-13}`$, so $`|F_j(0)| \lt 5\cdot10^{-13}`$ by the column check and $`C_j\ge.7`$. Thus the centered map sends the closed ball into itself and has a fixed point. At this point any common log shift is zero by equality of the total target masses. The factors $`a_i(z)\exp z_j`$ differ from 1 by less than $`10^{-8}`$. This proves inclusion of an exact scaling. Uniqueness of the matrix follows also by summing $`(b-b')\log(b/b')`$ over the common support of two scalings. The logarithm is a sum of row and column functions so the sum vanishes. Each term is nonnegative.

**A second example.** Replace the mass .3 of each diagonal block by .375. Keep the random pattern, the dimensions and the selected columns. The exact scaling now has target .625 on each of the first 511 labels and 1 elsewhere. The same proof works with $`|a_i(0)-1| \lt 1.7\cdot10^{-13}`$ and $`|F_j(0)| \lt 5\cdot10^{-13}`$, since $`(1.7+1/.625)10^{-13} \lt 4\cdot10^{-13}`$. The last 489 full rows still satisfy the same lower check, so the contraction proof is unchanged.

The second box satisfies $`1.44153 \lt v \lt 1.44155`$ and $`H \lt .750`$. For the latter bound use
$`H\le v/2+\sum a_{ij}^3/(6\cdot.62)`$
from $`\max a \lt .38`$ and the series for h. The exact lower checks give $`C_F \gt .37837`$, $`r_i \gt .61058`$, $`.10885\le x_{ij}\le11.54945`$. The pressure, reciprocal and variance upper bounds are .039253, 3.68625 and .036539 respectively. Theorem 3 applies.
