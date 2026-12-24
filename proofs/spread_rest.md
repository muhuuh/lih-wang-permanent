# Free columns when the rest is spread out

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

**Theorem.** Let $`k\ge1`$, $`n\ge1000k`$, and let $`C`$ be a set of $`k`$ columns of a doubly stochastic matrix $`A`$ of order $`n`$. Write $`s_i=\sum_{j\in C} a_{ij}`$ and $`r_i=1-s_i`$. Assume

```math
a_{ij}\le\frac{r_i}{800k}\quad (j\notin C).
```

Then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$. There is no condition on the entries in $`C`$. The same holds for rows.

So one column may be arbitrary at order $`1000`$, two at order $`2000`$, and so on, as long as every row spreads its remaining mass evenly enough. A row that is used up by $`C`$ may have the remaining mass $`0`$. In contrast to the classes on the page [A few free columns](free_columns.md), the number $`k`$ may grow with $`n`$ here.

For the proof let $`A`$ be positive. Mixing with $`J`$ keeps the condition, since $`n-k\ge800k`$, and (LW) passes to the limit.

## 1. Reserve some columns

By Theorem 4 and Theorem 3 it is enough to work at $`v \gt .315`$ and $`H\le1.80`$. Thus $`H \gt .1575`$ and $`\sum a^2=1+v\le4.6`$. Put $`N=n-k`$, $`b_{ij}=a_{ij}/r_i`$ on the N nonexceptional columns. Then

```math
\sum b_{ij}^2\le4.6+2/800,
\qquad 1\le\sum_i b_{ij}\le1+1/800 .
```

Indeed $`\sum_j b_{ij}^2\le1/(800k)`$ and $`1-r_i^2\le2s_i`$, $`\sum_i s_i=k`$. The excess in a column sum is $`\sum_i s_i b_{ij}`$.

Take a uniformly random set F of $`f=\lceil .12N\rceil`$ columns among these N. There exists a choice with

```math
.06\le z_i:=\sum_{j\in F} b_{ij}\le .23\quad\text{for all i},\qquad H_F\le .125H .
```

Here $`H_F`$ sums the centered entry entropies $`h(a)-h(1/n)-h'(1/n)(a-1/n)`$ on F. Use (9) of the page on the [score of a matrix with small entries](small_entries_score.md#2-a-bound-that-does-not-grow-with-n) on the row probability vectors $`b`$ with $`d=800`$, $`B=5`$. The argument only needs normalized rows and a bound on the sum of their squared norms. Use $`p=.12,q=.06`$ for F and $`p=.878,q=.77`$ for its complement, since $`.12\le f/N \lt .122`$. Markov on $`H_F`$ adds a failure bound $`.122/.125`$. The total is below .977. Call the remaining visible columns J here.

## 2. A feasible conditional matrix

Use the maximum entropy injection of C with edge marginals $`a_{ij}`$. Write $`X_i`$ for the unused indicators, U for their support and $`\nu`$ for the law. Then $`E X_i=r_i`$, $`|U|=N`$, and different X have nonpositive covariance by the alternating path argument. We construct for each realization an $`N\times N`$ doubly stochastic D on U having entries $`p_{ij}`$ on J and f identical columns $`R_i/f`$ with $`R_i=1-\sum_J p_{ij}`$. We require $`E X_i p_{ij}=a_{ij}`$.

For each j in J separately put $`L=.0013`$, $`T=(1+L)/(1-L)`$. Choose t in the compact convex box $`b_i/T\le t_i\le T b_i`$ with $`\sum r_i t_i=1`$, suppressing j. This set contains b. For $`Z=\sum X_i t_i`$ we have $`|Z-1|\le T/800\le L`$, because the realized and expected sums of removed weights both lie between 0 and $`T/800`$. Map t to $`a_{ij}/E(X_i/Z)`$ and normalize this vector to weighted sum 1. Before normalization the ratios to b lie in $`[1-L,1+L]`$, so the map preserves the box. Brouwer gives a fixed point. Its normalization multiplier is 1 by summing $`E X_i t_i/Z`$ over rows. Thus $`p_{ij}=t_i/Z`$ on available rows has the required marginals. At this fixed point $`t_i/b_i`$ lies in $`[1-L,1+L]`$. Hence

```math
1/T\le p_{ij}/b_{ij}\le T,\qquad
|R_i-z_i| \lt .003,\qquad E X_i R_i=r_i z_i .
```

In particular $`R_i/z_i\ge.95`$ and all columns of D have sum 1 because $`\sum_U R_i=f`$. All entries of D are at most $`1/500`$ by $`T/(800k) \lt 1/500`$ and $`.233/f\le.233/(.12\cdot999) \lt 1/500`$. Also $`\|D\|_F^2\le T^2(4.6+2/800)+1 \lt 6`$ since $`\sum_U R_i^2/f\le1`$. [Section 3 of the same page](small_entries_score.md#3-uniform-finite-constants) with $`N\ge999,d=500,B=6`$ gives $`G(D)\ge .867 H(D)\ge .867 v(D)/2`$ for every realization, without a condition on $`H(D)`$ or $`v(D)`$.

## 3. Entropy price

Write

```math
D_v=\sum_{i=1}^n\sum_{j\in J} E X_i b_{ij}(p_{ij}/b_{ij}-1)^2 .
```

For each column the conditional mean of $`p_{ij}/b_{ij}`$ given availability is 1. Comparing that conditional variance to the constant $`t_i/b_i`$ gives

```math
D_v\le\frac{(1+L)^2}{(1-L)^2}(1+1/800)\sum_{j\in J}\mathrm{Var}\,Z_j
\le\frac{(1+L)^2}{(1-L)^2}(1+1/800)T^2/800 .
```

Indeed $`\sum_j\mathrm{Var}\,Z_j\le\sum_{ij}s_i t_{ij}^2\le T^2/800`$. For each unused row its squared residual change is bounded by the visible relative square sum by Cauchy, using $`\sum_J b_{ij}\le1`$. Taylor's inequality for $`x\log x`$ on $`x\ge.95`$, with linear terms canceling, now gives

```math
\mathcal D=E\sum_{i\in U}\left(\sum_{j\in J}p_{ij}\log(p_{ij}/b_{ij})+
R_i\log(R_i/z_i)\right)
\le \frac{1+1/.06}{2\cdot.95}D_v \lt .012 .
```

## 4. Combining the scores

Write $`\bar A_S`$ for A with columns outside S averaged. By [Proposition 2 on the score](score.md) and a feasible law drawing the injection of C first and then an entropy-maximizing permutation of D,

```math
G(A)\ge G(\bar A_{C\cup J})\ge G(\bar A_C)+E G(D)-\mathcal D.
```

To see the last step, both scores contain the entropy of $`\nu`$, the C edge terms and the factor $`\log(d_N/d_n)`$. The free-row contribution to $`G(\bar A_C)`$ is $`\sum r_i\log r_i`$. The new terms replace this by $`\sum_J a_{ij}\log a_{ij}+\sum_i r_i z_i\log(r_i z_i)-E[\sum_{U,J}p_{ij}\log p_{ij}+\sum_U R_i\log R_i]`$. The difference is $`-\mathcal D`$ by the prescribed means. The extra $`E G(D)`$ is retained. The bound $`G(\bar A_C)\ge H_C-k^2/[4n(n-k)]`$ follows by applying (M) of [Random partial matchings](matching.md) to the injection of $`C`$, canceling the factors of the unused rows, and [Proposition 2 on a few columns](few_lines.md).

Jensen gives $`E v(D)\ge v_J-k/n`$ where $`v_J=\sum_{i,j:\,j\in J}(a_{ij}-1/n)^2`$. In fact $`E\sum_{U,J}p^2\ge\sum_J a^2`$, the free columns contribute at least $`f/N`$, and $`|J|/N-|J|/n\le k/n`$. Taylor gives $`v_J\ge2(1-1/800)H_J`$. Consequently

```math
\log P(A)\ge G(A)\ge .867(1-1/800)(.875)H
-\mathcal D-1/(4\cdot999\cdot1000)-.867/2000 .
```

The coefficient is greater than .75767 and the total loss is below .01220 using the unrounded estimate for $`\mathcal D`$. For $`v\le.60`$ this exceeds $`.637H`$ since $`H \gt .1575`$. For larger v it exceeds $`.704H`$ since $`H \gt .30`$. This is [enough](enough.md#3-a-table-of-sufficient-constants) for $`v\le.60`$ and for $`v\le.80`$. For larger $`v`$ we have $`H\gt .40`$, and $`\mathrm{need}(n,H)\le.704H`$ by the [criterion for every $`H`$](../part4_far_from_J.md#48-a-criterion-for-every-h). For $`H\ge1.80`$ use Theorem 3.

The program [spread_rest.py](../programs/classes/spread_rest.py) checks all numbers of this page with fractions. The two margins in the last step are at least $`.0068`$ and $`.0039`$. ∎
