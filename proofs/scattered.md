# Large entries in many rows and columns

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

In the classes of this page about half of the rows and columns can contain large entries at the same time. The large entries lie in separate places: first on a diagonal, then in small rectangles that share no row and no column. Zeros are allowed.

## 1. Different large entries on a diagonal

Let $`m=\lfloor n/2\rfloor,\ l=n-m`$. After separate permutations of rows and columns write the doubly stochastic matrix as

```math
A=\begin{pmatrix}\mathrm{diag}(a)+B&U\\ V&C\end{pmatrix},
\qquad B_{ii}=0,\quad B\text{ of order }m,\quad C\text{ of order }l .
```

Let $`u_i`$ be the row sums of U and $`v_j`$ the column sums of V. Require all $`u_i,v_j`$ and all row and column sums of C to lie in $`[q,1-q]`$. Require

```math
0\le a_i\le p,\qquad B_{ij}\le A_*/m,\quad U_{ib},V_{bj}\le P/l,\quad C_{bc}\le M/l .
```

**Theorem 1.** (LW) holds for all such matrices and all $`0\le t\le1/2`$ if n is at least the first number in a row of the following table and the other numbers are those of this row. The columns h, d and b are only used in the proof.

| minimum n | p | q | $`A_*`$ | P | M | h | d | b |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|300|.04|.495|.80|.535|.515|.15|165|.711|
|350|.04|.495|.87|.56|.535|.14|180|.728|
|400|.04|.495|.94|.56|.545|.13|180|.729|
|500|.04|.49|.90|.61|.56|.12|225|.766|
|600|.04|.49|1|.62|.56|.115|265|.79|
|700|.03|.49|1|.65|.59|.09|310|.812|
|800|.035|.49|1|.68|.59|.09|350|.827|
|900|.04|.49|1|.69|.59|.09|400|.842|
|1000|.04|.49|1|.72|.60|.09|450|.85|
|1000|.05|.49|1|.70|.59|.101|440|.85|
|1200|.06|.49|1|.68|.58|.11|450|.85|

For example, at order 1000 there may be 500 different entries of size up to .05 in different rows and columns.

## 2. Four-wise independent indicators with a bound on their number

**Lemma 2.** For each row of the table there is a law of indicators Y with means $`a_i`$, independent on every set of at most four coordinates, such that $`\sum Y_i\le L=\lfloor hm\rfloor`$ surely. Its entropy deficit relative to independent indicators is at most the KL bound below. Write $`r=1-p`$.

Start with independent indicators of probability p and let $`q_j`$ be their binomial count probabilities. Keep counts up through L, redistributing each atom at $`L+j`$ for $`j \gt 0`$ among counts $`L-4i`$ for $`i=0,\ldots,4`$, using signed coefficients

```math
b_i(j)=\prod_{0\le k\le4,\ k\ne i}\frac{j/4+k}{k-i}.
```

These are Lagrange interpolation at $`j/4`$ on nodes $`-i`$. Thus the resulting weights integrate polynomials of degree at most four exactly as before. In particular their sum is one. Nonnegativity is checked next. Given the count choose a uniform subset. The first four factorial moments give the inclusion probabilities for every set of at most four labels, hence independence on those labels by inclusion-exclusion. Finally keep each selected i independently with probability $`a_i/p`$. This achieves the required means and retains the independence property and count bound.

It remains to check that the weights are nonnegative, and to bound the entropy. Use $`m_0`$ equal to half the minimum n of the chosen row. Put

```math
R=\left(\frac{1+1/m_0}h-1\right)p/r,\qquad
D_0=1,\quad D_i=((h-4/m_0)r/p)^4\quad(i \gt 0),
\qquad F_i=\sum_{j\ge1} R^j |b_i(j)|.
```

Successive upward binomial ratios starting at L are at most $`R \lt 1`$. The first four downward ratios are at least $`(h-4/m_0)r/p`$, and down to $`L-16`$ all are at least $`(h-16/m_0)r/p \gt 1`$. Hence $`q_{L-4i}\ge D_i q_L`$. The total absolute change at node i is bounded by $`q_L F_i`$. For odd i the program verifies $`F_i \lt D_i`$. Even i only receive positive mass.

The count divergence is at most its chi-squared divergence by $`\log x\le x-1`$, bounded by

```math
K=q_L^{\rm up}\left(R/(1-R)+\sum_i F_i^2/D_i\right),
\quad q_L^{\rm up}=\exp[-m_0 D_{\rm Ber}(h-1/m_0\Vert p)].
```

This is the exponential moment bound, since $`L/m\ge h-1/m_0 \gt p`$. Uniform selection and thinning are the same channels under either count law, so log-sum gives the same upper bound for divergence from the product with means $`a_i`$. This is precisely the entropy deficit since the marginals agree. Zero coordinates can be omitted from that comparison.

## 3. Completion with exact means

Select exactly the diagonal positions with $`Y_i=1`$ first. Write

```math
r_i=1-a_i,\quad \xi_i=(Y_i-a_i)/r_i,\quad t=B\xi,\quad t'=B^\top\xi,\quad
x=m^{-1}\sum_i a_i .
```

Thus $`1-\xi_i`$ is the availability indicator divided by $`r_i`$. On the surviving upper labels use $`B_{ij}/(r_i r_j)`$, leaving the diagonal zero. On the surviving strips put

```math
\frac{U_{ib}}{r_i}(1+t_i/u_i),\qquad
\frac{V_{bj}}{r_j}(1+t'_j/v_j).
```

The two upper margins are correct by direct summation. The means, padding deleted positions with zeros, are B,U,V by pairwise independence and $`B_{ii}=0`$. The needed corrections to the **column** and **row** sums of C, respectively, are

```math
e=U^\top W,\quad W_i=\xi_i-t_i/u_i+\xi_i t_i/u_i,\qquad
d=V W',\quad W'_j=\xi_j-t'_j/v_j+\xi_j t'_j/v_j .
```

They have zero expectations and equal sums on every outcome since the surviving upper square has equal side lengths.

As for [a free square](free_square.md), use $`C_{ij}(1+z_i+w_j)`$ in the last square, where

```math
\begin{pmatrix}D_1&C\\C^\top&D_2\end{pmatrix}
\binom z w=\binom d e,\qquad \sum z_i=\sum w_i,
```

and $`D_1,D_2`$ are the diagonal matrices of C's row and column sums. The inverse on that space has norm at most $`1/\lambda`$, $`\lambda=2q-M \gt 0`$, by comparing with $`M J_l-C`$ as there, where $`J_l`$ has all entries $`1/l`$. This last matrix is nonnegative with sums at most $`M-q`$. Thus the means on C are also correct. The conditional matrix is denoted by D. The initial Y is read off the final permutation since B has zero diagonal.

## 4. The completion is nonnegative

Put $`u=1-q,\ Q=u/q,\ T=(h+p)/r,\ S=\max(A_* h,up)/r`$. Then $`\sum|\xi_i|\le mT`$ and
$`-up/r\le t_i,t'_i\le A_*h/r`$ by bounding negative and positive contributions separately. The strips are nonnegative. The coefficient of $`\xi_j`$ in the linear part of e is the vector

```math
L_j= U_{j,:}^\top-\sum_i B_{ij}U_{i,:}^\top/u_i .
```

Its entries have absolute value at most $`PQ/l`$ as the two terms are nonnegative before subtraction and $`\sum_i B_{ij}\le u`$. Its sum is $`u_j+v_j+a_j-1`$. The analogous statement holds for d. The quadratic part of e is $`\sum_i U_{i,:}^\top \xi_i t_i/u_i`$. Hence, with $`\beta`$ the common mean of d and e over their l coordinates,

```math
\max(\|d\|_\infty,\|e\|_\infty)\le PT(Q+S/q),\qquad
|\beta|\le T(1-2q+p+S).
```

Let Z be the largest absolute potential and $`\mu`$ the common mean of the two potentials. Summing the equations for d and using that both sets of margins are within $`.5-q`$ of $`.5`$ gives $`|\mu|\le|\beta|+(1-2q)Z`$. In each individual equation replace C by $`M J_l-(M J_l-C)`$ to get
$`\lambda Z\le PT(Q+S/q)+M|\mu|`$. Thus

```math
|z_i+w_j|\le\theta=
\frac{2T[P(Q+S/q)+M(1-2q+p+S)]}{\lambda-M(1-2q)} \lt 1.
```

The conditional order is at least $`N_0=\lfloor(2-h)m_0\rfloor`$. Its entries are at most $`B_*/m`$ with
$`B_*=\max(A_*/r^2,P(1+S/q)/r,M(1+\theta))`$.
The program verifies $`d_{\rm cap} B_*\le m_0`$ with $`d_{\rm cap}`$ the d column of the table, and $`3B_*\le10`$ for the squared norm. Hence [Section 3 on the score of small entries](small_entries_score.md#3-uniform-finite-constants) gives $`G(D)\ge bH(D)`$.

## 5. The price

Write $`c(s)=[s+(1-s)\log(1-s)]/s^2`$. For relative changes $`y\ge-s`$ the divergence $`(1+y)\log(1+y)-y`$ is bounded above by $`c(s)y^2`$ by Taylor's integral. The ratios to the references in the price of the [general step](completion.md#1-the-general-step) equal one on B. On U the price is at most

```math
c(up/(qr))\sum_i E[(1-\xi_i)t_i^2]/u_i
=c(up/(qr))\sum_{ij} B_{ij}^2\frac{a_j}{r_j u_i}.
```

The linear terms vanish and the equality uses three-wise independence. Use $`\sum_i B_{ij}^2\le A_*u/m`$ and include V. Together the cost is at most $`x E_1`$, where

```math
E_1=2c(up/(qr)) A_*u/(q r).
```

The program uses the slightly larger value with $`r^2`$ in the denominator.

For C the price is at most $`c(\theta) E(\|d\|^2+\|e\|^2)/\lambda`$ by the same energy identity as for a free square. To estimate the linear part of e put $`b_j=\sum_i B_{ij}`$ and $`D_j=P\max(1,b_j/q)`$. The two nonnegative vectors subtracted in $`L_j`$ have sums $`u_j,b_j`$ and entries at most $`D_j/l`$. Hence

```math
l\|L_j\|^2\le D_j(2D_j-u_j-b_j)\le
g=\max\lbrace P(2P-2q+p),PQ(2PQ-1)\rbrace .
```

For the first inequality use $`\|L_j\|_1\le 2D_j-u_j-b_j`$ by summing the componentwise maximum. For $`b_j\le q`$ use $`b_j\ge q-p`$. For $`b_j\ge q`$ the bound $`D_j(2D_j-q-b_j)`$ increases to its value at u since $`P\ge q`$. Therefore the linear part has expected squared norm at most $`gx/r`$.

The quadratic part of e is orthogonal in expectation to the linear part since $`B_{ii}=0`$. Distinct unordered pairs in its expansion are orthogonal by four-wise independence. Combining the two orientations by $`\|v+w\|^2\le2(\|v\|^2+\|w\|^2)`$ gives at most

```math
2\sum_{ij}B_{ij}^2\frac{a_i a_j}{r_i r_j}
\left\|U_{i,:}/u_i\right\|^2
\le \frac{x}{r}\frac{2A_*P Qp}{m_0 r}
```

using $`\|U_{i,:}/u_i\|^2\le P/(lq)`$. Apply the same proof to d. The last square thus costs at most $`x E_2`$ with

```math
E_2=\frac{2c(\theta)}{\lambda r}
\left(g+\frac{2A_*P Qp}{m_0 r}\right).
```

## 6. End of the proof

In the comparison of the h-sums, Jensen gains at least $`xJ_*`$ beyond the corresponding original entries, where

```math
J_*=(q-p)^2+q^2 m_0/(m_0+1).
```

Indeed for an entry of mean y available with probability f, the gain is at least $`y^2(1/f-1)/2`$ by the quadratic term of $`h(y)=y+(1-y)\log(1-y)`$. On B use $`1/(r_i r_j)-1\ge a_i+a_j`$ and the squared row and column norms at least $`(q-p)^2/m`$. On U and V use $`1/r_i-1\ge a_i`$ and squared norms at least $`q^2/l`$. Jensen alone suffices on C.

Use Lemma 1 of the general step with E = the diagonal positions. The entropy of the first law is at least that of the independent law minus K, and for the independent law (M) is an equality. The expected number selected is mx, the factorial loss is at most $`x/[2(2-h)]`$, and the uniform reference change costs at most $`1/[6(N_0-1)]`$. The diagonal contributes at least $`(1-b)mx^2/2`$ after comparing to $`bH`$. Thus for the middle target $`c_0`$ and lower bound $`H_0`$ we have

```math
G(A)-c_0 H(A)\ge (b-c_0)H_0-K-\frac1{6(N_0-1)}
-\frac{[E_1+E_2+1/(2(2-h))-bJ_*]^2}{2m_0(1-b)}
```

by minimizing the quadratic in x, using the enlarged $`E_1`$ throughout. This is positive in all eleven rows by the program [scattered.py](../programs/classes/scattered.py). The proof uses the base upper bounds for every larger order. For $`n_0\ge1000`$ use $`(H_0,c_0)=(.204,.6221)`$ and for the earlier rows $`(.165,.627)`$. This is [enough](enough.md), since Theorem 4 covers all smaller values of H.
The program uses fractions and rational bounds for logarithms and exponentials. ∎

## 7. Small rectangles with large entries

Now the exceptional entries form small rectangles.

Use the blocks of section 1 with $`m=\lfloor n/2\rfloor,\ l=n-m`$, replacing $`\mathrm{diag}(a)+B`$ by $`F+B`$. Take disjoint row sets $`I_g`$ and disjoint column sets $`J_g`$ inside the m-square. On each $`I_g\times J_g`$ put the **whole** original rectangle into F and zero into B. Elsewhere in that square take F zero and B equal to the original entries. For a table row require

* at most $`\lfloor m/s\rfloor`$ rectangles, each with $`\min(|I_g|,|J_g|)\le s`$ and total mass at most p,
* $`\sum F_{ij}^2\ge (\sum F_{ij})^2/(c m)`$, automatic for at most $`c m`$ positive entries of F,
* all row sums of U, column sums of V and row and column sums of C between .49 and .51, $`B_{ij}\le A_*/m,\quad U_{ib},V_{bj}\le P/l,\quad C_{bc}\le M/l`$.

**Theorem 3.** Then (LW) holds for all these matrices and all $`0\le t\le1/2`$, if n is at least the first number of the row. The columns h, d and b are only used in the proof.

For $`s=1,c=2`$ **any** disjoint collection of row or column stars satisfies the count and square-sum restrictions. Indeed their total number of positions is at most the sum of their two side lengths over all stars, at most $`2m`$. The $`s=c=2`$ rows include an arbitrary array of disjoint two-by-two squares along a block diagonal, subject to the given masses and the bounds on the rest.

| minimum n | s | c | p | $`A_*`$ | P | M | h | d | b |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|700|1|2|.04|1|.555|.55|.11|310|.812|
|1000|1|1|.05|1|.69|.59|.101|440|.85|
|1000|1|2|.05|1|.60|.56|.101|440|.85|
|1000|2|2|.05|1|.60|.56|.126|440|.85|
|1200|2|2|.05|1|.62|.56|.12|450|.85|
|1200|3|3|.05|.9|.59|.56|.135|450|.85|
|2000|2|2|.065|1|.61|.55|.13|450|.85|
|2000|4|4|.05|1|.59|.55|.13|450|.85|
|2400|4|4|.06|1|.58|.55|.13|450|.85|

*The first law.*

Use the entropy maximizing partial matching with the given entries in each rectangle separately. The probability it is nonempty is at most the expected number of edges, at most p. The independent product law satisfies the bound (M) of [Random partial matchings](matching.md) by adding over the disjoint sets.

Apply Lemma 2 to the indicators that a rectangle is active, padding with dummy zero probabilities up to $`g_0=\lfloor m/s\rfloor`$. Use $`m_0/s`$ as the base for the count check, where $`m_0`$ is half the minimum n and is divisible by s in each row. Given the indicators, draw the active matchings independently from their original conditional laws. The distributions on any four distinct groups, including all their internal details, are exactly as for independent groups. Relative entropy to the independent product is at most K, and this equals the entropy loss since each group's marginal law is unchanged. The number of selected edges is at most $`s\lfloor h g_0\rfloor\le hm`$.

Write $`a_i,a'_j`$ for the row and column sums of F, $`r_i=1-a_i,\ r'_j=1-a'_j`$, and $`mx=\sum F_{ij}`$. Write X,Y for the row and column used indicators, and $`\xi_i=(X_i-a_i)/r_i,\ \eta_j=(Y_j-a'_j)/r'_j`$. A label outside the groups has centered indicator zero. Within each group the same-side covariances are nonpositive and opposite-side covariances nonnegative by [Lemma 3 of the general step](completion.md#2-signs-of-the-covariances), since all line masses are below one. Positions where B is positive have independent endpoint indicators.

*The completion.*

Use the construction of section 3 with $`B_{ij}/(r_i r'_j)`$ on the surviving positions, $`t=B\eta,\ t'=B^\top\xi`$ and the corresponding strip denominators $`r_i,r'_j`$. All calculations of the means persist by independence across groups. The deleted matching is read off from the union of the rectangles. Use the same fixed inverse on C. For example its required column correction is

```math
e=U^\top \xi-\sum_j T_j\eta_j+
\sum_{ij} B_{ij}(U_{i,:}^\top/u_i)\xi_i\eta_j,\qquad
T_j=\sum_i B_{ij} U_{i,:}^\top/u_i .
```

The bound S on t and $`t'`$ is unchanged. In the linear part use the actual centered edge indicators, with coefficients

```math
A_i-D_j,\qquad A_i=U_{i,:}^\top/r_i,\quad D_j=T_j/r'_j.
```

Both vectors have coordinates in $`[0,D_*/l]`$ with $`D_*=P\max(1/r,Q)`$, since $`\sum_i B_{ij}/r'_j=1-v_j/r'_j\le u`$ in the notation $`u=1-q`$. Their coordinate sums are respectively $`u_i/r_i`$ and $`1-v_j/r'_j`$, both in $`[(q-p)/r,u/r]`$. The sum of absolute centered edge indicators is at most $`m(h+p)`$. Thus the linear part has maximum absolute coordinate at most $`PTQ`$ and absolute coordinate mean at most $`T(1-2q+p)`$, since $`T=(h+p)/r`$. For the quadratic part the same bounds $`PTS/q, TS`$ as in section 4 follow by $`\sum|\xi_i|\le mT`$. Transpose for d. The same $`\theta`$, conditional cap and order checks follow.

*The price.*

For the strip cost, the terms of t involving a given row are independent of its own used indicator up to the second moments needed. Indeed none of the terms use its own group and at most three groups occur in any expectation. Covariances between distinct columns are nonpositive. This gives the bound $`x E_1`$ of section 5 with the stated denominator r, without the extra weakening to $`r^2`$.

For the linear part of e let Z be the concatenated vector $`(X,-Y)`$. Its covariance matrix has nonpositive off-diagonal entries and zero row sums since $`\sum X=\sum Y`$ identically. Thus for coefficients $`L=(A_i,D_j)`$ the expected squared norm of the centered linear part is

```math
\sum_{k \lt j}(-\mathrm{Cov}(Z_k,Z_j))\|L_k-L_j\|^2
\le x g,\quad g=D_*(2D_*-2(q-p)/r).
```

Indeed the total weight is half the trace, at most mx. Every squared distance is at most $`g/l`$ by summing componentwise maxima as in section 5, and $`m\le l`$.

Each quadratic term uses two different groups. It is orthogonal to the linear part and to terms on different unordered pairs of groups by independence on up to four groups and centering. On one orientation of an unordered pair, expand the expected squared norm. Contributions from distinct rows or columns need care because two negative covariances may have a positive product. First average over the column group, holding fixed the row variables. For each column j let $`Z_j^*=\sum_i B_{ij}(U_{i,:}^\top/u_i)\xi_i`$, summing over the row group. **One cannot discard the column covariances at this stage**, since the vectors can have negative inner products. Instead use the following weighted variance bound for the column variables.

For arbitrary vectors $`W_j`$ on the column group,

```math
E\left\|\sum_j W_j\eta_j\right\|^2
\le 2\sum_j \frac{a'_j}{r'_j}\|W_j\|^2.
```

To see this use the same zero-row-sum covariance matrix for $`(X,-Y)`$ inside that group with row coefficients zero and column coefficients $`-W_j/r'_j`$. Bound each squared distance by twice the sum of squared norms. Apply this with $`W_j=Z_j^*`$. Averaging now over the row group uses nonpositive row covariances against nonnegative vector inner products, so

```math
E\|Z_j^*\|^2\le\sum_i B_{ij}^2\|U_{i,:}/u_i\|^2 a_i/r_i.
```

Allow another factor two for combining opposite orientations. This proves the quadratic bound of section 5 with a factor two extra. The total price on C, counting both e and d, is then bounded by $`xE_2`$ with

```math
E_2=\frac{2c(\theta)}{\lambda}
\left(g+\frac{4A_*P Qp}{m_0 r^2}\right),
```

where $`c(\theta)`$ is the coefficient of section 5, distinct from the table column c.

The Jensen gain $`J_*`$ still applies since every nonzero position of B has independent endpoints. Its two contributions now sum the separate row and column masses, each totaling mx. Finally $`\sum_F h(F_{ij})\ge mx^2/(2c)`$ by assumption. In the last line of section 6 multiply the squared loss by c and use the new prices and K. The resulting margins are all positive by the program [rectangles.py](../programs/classes/rectangles.py). ∎

## 8. Examples

In the following examples the bottom three blocks are constant $`.5/m`$, with $`l=m`$, and the zeros in $`B`$ are intended. The bounds allow variations in all blocks.

* At order 1000 use the row of Theorem 1 with $`p=.05`$. Split the first 500 labels into two types of size 250. On each type put diagonal a and off-diagonal $`(.5-a)/249`$, zero between types. Use the pair $`.030,.029`$ for the first example and $`.050,.049`$ for the second. The respective v values are $`.629769\ldots`$ and $`1.382781\ldots`$.
* At order 2000 use Theorem 3. Split the first 1000 labels into 500 pairs. On each two-by-two diagonal square put the same matrix f from the choices below. Its total mass is at most .065. With $`\alpha_i=.5-\sum_j f_{ij}`$ and $`\beta_j=.5-\sum_i f_{ij}`$ put $`\alpha_i\beta_j/[499(1-\sum f)]`$ on the corresponding positions of every off-diagonal two-by-two square. This makes all sums correct. Both large entries in each first row exceed $`1/67`$. The two choices give $`v=.756971\ldots`$ and $`1.203668\ldots`$, respectively.

```math
f=\begin{pmatrix}.034&.020\\.003&.002\end{pmatrix}
\quad\text{or}\quad
f=\begin{pmatrix}.047&.016\\.001&.001\end{pmatrix}.
```

In each example $`\frac v2\le H\le\frac v{2(1-.065)}`$. So these matrices lie outside the zones of Theorems 3 and 4.
