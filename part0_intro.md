# A convexity inequality for permanents of doubly stochastic matrices

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

*Version of 27 December 2026, by [@muhuuh](https://github.com/muhuuh) with Claude and OpenAI Codex. The proofs are written proofs with computer checks. No mathematician has reviewed them yet, and they are not checked in a proof assistant.*

## 0.1 The question

A matrix is doubly stochastic if its entries are nonnegative and every row and every column has sum $`1`$. The permanent of an $`n\times n`$ matrix $`A=(a_{ij})`$ is

```math
\mathrm{per}\,A=\sum_{\sigma}a_{1\sigma(1)}a_{2\sigma(2)}\cdots a_{n\sigma(n)} ,
```

where $`\sigma`$ runs over all permutations. Let $`J`$ be the even matrix, with all entries $`1/n`$. By van der Waerden's theorem $`J`$ has the smallest permanent of all doubly stochastic matrices of order $`n`$.

K.-W. Lih and E. T. H. Wang [LW] asked in 1982 what happens when $`A`$ is mixed with $`J`$, and conjectured

```math
(\mathrm{LW})\qquad \mathrm{per}\,\bigl((1-t)J+tA\bigr)\ \le\ (1-t)\mathrm{per}\,J+t\mathrm{per}\,A\qquad\text{for all } 0\le t\le\tfrac12 .
```

In words: as long as at least half of the mixture is $`J`$, its permanent is at most the same mixture of the two permanents. The question is number 34 on Minc's list of open problems on permanents.

**Notation.** Throughout, $`A`$ is doubly stochastic of order $`n`$ and

```math
P_A(t)=\frac{\mathrm{per}\,(J+t(A-J))}{\mathrm{per}\,J},\qquad v(A)=\|A-J\|_F^2=\sum_{i,j}a_{ij}^2-1,
```

```math
H(A)=\sum_{i,j}(1-a_{ij})\log(1-a_{ij})-n(n-1)\log\Bigl(1-\frac1n\Bigr) ,
```

with $`0\log 0=0`$. Both $`v`$ and $`H`$ measure the distance from $`J`$. They are $`0`$ for $`J`$ and positive for every other $`A`$, and they satisfy $`v\le n-1`$, $`H\le n-\frac12`$ and $`H\ge v/2`$. In terms of $`P=P_A`$, with $`P(0)=1`$, the inequality (LW) says

```math
P(t)\ \le\ 1+t\,(P(1)-1)\qquad(0\le t\le\tfrac12).
```

## 0.2 Results

**Theorem 1.** (LW) holds for every order $`n\ge47`$, for all doubly stochastic $`A`$ and all $`0\le t\le\frac12`$. ([Part 6](part6_large_orders.md) for $`n\ge4300`$, [part 10](part10_orders_100_to_4299.md) for $`100\le n\le4299`$, [part 11](part11_orders_81_to_99.md) for $`81\le n\le99`$, [part 12](part12_orders_47_to_80.md) for $`47\le n\le80`$)

**Theorem 2.** (LW) holds for the orders $`n=6,7,8,9,10,11`$, for all doubly stochastic $`A`$ and all $`0\le t\le\frac12`$. For $`n\le10`$, more exactly,

```math
(1-t)\mathrm{per}\,J+t\mathrm{per}\,A-\mathrm{per}\,\bigl((1-t)J+tA\bigr)\ \ge\ t\,\varepsilon_n\,\mathrm{per}\,J\ \|A-J\|_F^2 ,
```

| $`n`$ | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|
| $`\varepsilon_n`$ | 0.0171 | 0.0124 | 0.0349 | 0.0005 | 0.0216 |

So for $`n\le10`$ and $`0 \lt t\le\frac12`$ equality holds only at $`A=J`$. ([Part 1](part1_orders_6_to_8.md), [part 2](part2_order_9.md), [part 3](part3_order_10.md), and [part 8](part8_order_11.md) for $`n=11`$)

**Theorem 3 (far from J).** For every $`n\ge8`$, (LW) holds for all $`t`$ if $`H(A)\ge H_1(n)`$, where

| $`n`$ | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---|---|---|---|---|---|---|---|---|
| $`H_1(n)`$ | 1.803 | 1.713 | 1.669 | 1.651 | 1.617 | 1.581 | 1.566 | 1.563 | 1.540 |

| $`n`$ | 18 | 20 | 25 | 30 | 40 | 60 | 100 | 300 | every $`n\ge1000`$ |
|---|---|---|---|---|---|---|---|---|---|
| $`H_1(n)`$ | 1.524 | 1.512 | 1.494 | 1.487 | 1.476 | 1.466 | 1.459 | 1.456 | 1.454 |

The values for all other orders up to $`1000`$ are in the [list](programs/far/limits.txt). ([Part 4](part4_far_from_J.md))

**Theorem 4 (near J).** For every $`n\ge11`$, (LW) holds for all $`t`$ if $`\|A-J\|_F^2\le V_1(n)`$, where

| $`n`$ | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $`V_1(n)`$ | .430 | .457 | .445 | .434 | .424 | .416 | .410 | .404 | .399 | .395 | .391 |

| $`n`$ | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 | 30 | 31 |
|---|---|---|---|---|---|---|---|---|---|---|
| $`V_1(n)`$ | .388 | .385 | .382 | .379 | .376 | .372 | .369 | .366 | .363 | .359 |

| $`n`$ | 32 | 33 | 34 | 35 | 36 | 37 | 38 | 39 | 40 | 50 |
|---|---|---|---|---|---|---|---|---|---|---|
| $`V_1(n)`$ | .356 | .354 | .353 | .352 | .350 | .347 | .345 | .343 | .341 | .356 |

| $`n`$ | 60 | 100 | 151 | 250 | 500 | every $`n\ge1000`$ |
|---|---|---|---|---|---|---|
| $`V_1(n)`$ | .368 | .372 | .391 | .401 | .416 | .408 |

The values for all other orders up to $`1000`$ are in the [list](programs/near/limits.txt). ([Part 5](part5_near_J.md))

**Theorem 5 (classes in between).** (LW) holds for all $`0\le t\le\frac12`$ if $`A`$ or $`A^\top`$ belongs to one of the following classes. [Part 7](part7_classes.md) gives the exact conditions and the proofs.

| Class | Orders |
|---|---|
| No large entries: all entries are at most $`\frac1{67}`$. For smaller orders larger bounds are allowed, for example $`\frac1{25}`$ at order 34 | every $`n`$ |
| No small entries: all entries are at least $`\frac{.36}n`$, from order 151 on. For smaller orders the constant is between .38 and .52 | every $`n\ge11`$ |
| At most four different rows. For at most two different rows from order 11 on ([part 9](part9_few_different_rows.md)) | every $`n\ge22`$ |
| The largest singular value of $`A-J`$ is small, for example at most $`\frac{1.4}{\sqrt n}`$ for $`n\ge150`$ | every $`n\ge12`$ |
| Nearly two separate groups of rows and columns | every $`n\ge12`$ |
| A few columns carry a fixed share of $`H(A)`$, about $`.62`$ to $`.67`$. The other entries are arbitrary | every $`n\ge11`$ |
| Some selected columns may contain large entries and zeros, and the other columns are spread out in one of several senses | $`n\ge1000`$, the orders 60 and 80, and ranges from 105 on |
| Large entries in many rows and columns, in separate places, under conditions on the other entries | $`n\ge300`$ |
| An arbitrary square block of up to $`\frac n{10}`$ rows and columns, from order 1000 on up to $`\frac n5`$, with conditions on the rest | $`n\ge160`$ |

Together these theorems cover every order $`n\ge6`$, **except general matrices of the orders** $`12\le n\le46`$. A proof for every order, which includes this range, was published by B. Dilouya [Di] on 27 December 2026, after ours. For the orders 12 to 46 the theorems above prove the inequality far from $`J`$, near $`J`$ and for the first six classes of Theorem 5, in the ranges given there.

## 0.3 What was known

- **Order 3:** Lih and Wang [LW], 1982. At $`t=\frac12`$ equality holds for $`A=\frac12(I+C)`$ with the cyclic shift $`C`$, so $`\frac12`$ cannot be replaced by a larger number there.
- **Order 4:** K. Udayan and K. Somasundaram [US], 2024, Y. Lavi [Lavi], 2026, and a proof in Lean by K. Nikula-Gill [KNG].
- **Order 5:** two texts of 29 November 2026 with computer certificates [H1, H2], which we have not checked.
- **All large orders, without a value for “large”:** C. Davis [Da], 21 November 2026. The same author states the inequality for all orders and $`0\le t\le\frac1{32}`$, 12 December 2026. We have not checked these texts.
- **Special matrices:** positive semidefinite matrices, and more generally normal matrices with eigenvalues in a small sector (Kopotun [Ko], 1996), matrices with at most two nonzero entries in every row and column (W. Li [Li], 2026), and matrices with $`\mathrm{per}\,A\ge2^{2-n}`$ ([Ca], 2026). The abstract of [US2], 2023, says that the conjecture is proved for order 6. The theorem in the text, Theorem 2.2, has extra conditions on $`A`$ and covers only $`t\le.2164`$.

New here are Theorem 1, with an explicit size from which all orders are settled, Theorem 2 with the orders 6 to 11, Theorem 3, Theorem 4 and Theorem 5. "New" means that, in our searches up to 27 December 2026, we found no earlier proof. [Dates and searches](HISTORY.md#what-can-be-credited-to-this-work). If you know of an earlier proof of a part that we mark as new, please tell us.

## 0.4 Two inequalities that give all t

The proofs for the orders 6 to 11 reduce the whole range of $`t`$ to two inequalities at $`t=\frac12`$. At order 11 this is done for the matrices with $`H(A) \lt 1.651`$ ([section 8.1](part8_order_11.md#81-statement)).

**Lemma 0.1.** Fix $`n`$, and let $`\varepsilon,\varepsilon'\ge0`$ be such that for every doubly stochastic $`A`$ of order $`n`$

```math
(\mathrm{half})\quad 1+P_A(1)-2P_A(\tfrac12)\ \ge\ \varepsilon\,v(A),\qquad\qquad(\mathrm{curvature})\quad P_A''(\tfrac12)\ \ge\ \varepsilon'\,v(A).
```

Then for every such $`A`$ and $`0\le t\le\frac12`$

```math
(1-t)\mathrm{per}\,J+t\mathrm{per}\,A-\mathrm{per}\,\bigl((1-t)J+tA\bigr)\ \ge\ t\,\varepsilon\,\mathrm{per}\,J\ v(A) .
```

*Proof.* For $`0 \lt s\le1`$ the matrix $`A_s=J+s(A-J)=(1-s)J+sA`$ is doubly stochastic, $`P_{A_s}(t)=P_A(st)`$ and $`v(A_s)=s^2v(A)`$. The curvature inequality for $`A_s`$ reads $`s^2P_A''(s/2)\ge\varepsilon's^2v(A)`$. So $`P_A''\ge\varepsilon'v(A)\ge0`$ on $`(0,\frac12]`$, and at $`0`$ by continuity. The function $`g(t)=1-t+tP_A(1)-P_A(t)`$ is therefore concave on $`[0,\frac12]`$, with $`g(0)=0`$ and $`2g(\frac12)=1+P_A(1)-2P_A(\frac12)\ge\varepsilon v(A)`$. A concave function lies above its chord, so $`g(t)\ge2t\,g(\frac12)\ge t\,\varepsilon\,v(A)`$. Multiply by $`\mathrm{per}\,J`$. ∎

If $`\varepsilon \gt 0`$ and equality holds in (LW) for one $`t`$ with $`0 \lt t\le\frac12`$, then $`v(A)=0`$ and $`A=J`$.

**Lemma 0.2 (scaling).** Let $`0\le s\le1`$. Then $`H(A_s)\le sH(A)`$ and $`v(A_s)=s^2v(A)`$. Also $`H(A)\ge v(A)/2`$.

*Proof.* Put $`h(a)=a+(1-a)\log(1-a)`$. The sum of all entries is $`n`$, so $`H(A)=\sum_{ij}h(a_{ij})-n^2h(1/n)`$. The function $`h`$ is convex and $`H(J)=0`$, which gives the first claim. As $`h''(a)=1/(1-a)\ge1`$, Taylor's formula at $`1/n`$ gives $`h(a)\ge h(\frac1n)+h'(\frac1n)(a-\frac1n)+\frac12(a-\frac1n)^2`$. Summation over all entries removes the linear terms. ∎

## 0.5 A lower bound for the permanent of A

Several proofs use a lower bound for $`\mathrm{per}\,A`$ by $`H(A)`$. It is known in substance (Gurvits, Lelarge, Davis). We give the proof with constants, because the certificates use its exact form. Put $`d_m=m!/m^m`$ and $`d_0=1`$.

**Proposition 0.3.** For every doubly stochastic $`A`$ of order $`n\ge2`$ and every $`0\le k\le n`$

```math
P_A(1)\ \ge\ \frac{d_{n-k}}{d_n}\Bigl(1-\frac1n\Bigr)^{k(n-1)}e^{kH(A)/n} .
```

**Cited theorems.** Write $`f(a)=(1-a)\log(1-a)`$ with $`f(1)=0`$.

- **T1** (Gurvits [Gu1]). Let $`q`$ be a homogeneous polynomial of degree $`m`$ in $`m`$ variables with nonnegative coefficients that is real stable. Then the coefficient of $`z_1\cdots z_m`$ is at least $`d_m\cdot\mathrm{Cap}(q)`$, where $`\mathrm{Cap}(q)=\inf_{z \gt 0}q(z)/(z_1\cdots z_m)`$.
- **T2** (Wagner [Wa], Lemma 2.4). If $`q`$ is real stable, then $`\partial q/\partial z_j`$, and $`q`$ with $`z_j`$ set to a real number, are real stable or $`0`$.
- **T3** (Schrijver [Sch] with Gurvits [Gu2]; Theorem 2 of Lelarge [Lel]). For every nonnegative $`n\times n`$ matrix $`W`$ and every doubly stochastic $`X`$: $`\log\mathrm{per}\,W\ge\sum_{ij}\bigl[x_{ij}\log(w_{ij}/x_{ij})+f(x_{ij})\bigr]`$.

**Lemma 0.4.** Let $`1\le k\le n`$. Let $`W`$ and $`X`$ be nonnegative $`n\times k`$ matrices, where $`X`$ has column sums $`1`$ and row sums $`c_i\le1`$. Let $`\sigma_k(W)`$ be the sum of the permanents of all $`k\times k`$ submatrices of $`W`$. Then

```math
\log\sigma_k(W)\ \ge\ T(W,X)-\sum_i(1-c_i)\log(1-c_i),\qquad T(W,X)=\sum_{i,j}\Bigl[x_{ij}\log\frac{w_{ij}}{x_{ij}}+f(x_{ij})\Bigr] .
```

*Proof.* For $`k=n`$ this is T3. Let $`m=n-k\ge1`$, $`N\ge1`$ and $`M=mN`$. Let $`W_N`$ and $`X_N`$ be block diagonal with $`N`$ copies of $`W`$ and $`X`$. An injective choice of rows for the $`kN`$ columns with nonzero weight maps every block to itself, so $`\sigma_{kN}(W_N)=\sigma_k(W)^N`$. Add $`M`$ columns of ones to $`W_N`$. The new matrix $`W'`$ is square and $`\mathrm{per}\,W'=M!\,\sigma_k(W)^N`$. Add $`M`$ equal columns to $`X_N`$ with the entry $`z_r=(1-c_r)/M`$ in row $`r`$. The new matrix $`X'`$ is doubly stochastic. In T3 for $`W',X'`$ the last columns contribute

```math
\sum_rM\Bigl[z_r\log\frac1{z_r}+f(z_r)\Bigr]\ \ge\ M\log M-N\sum_i(1-c_i)\log(1-c_i)-M ,
```

because $`\sum_rMz_r=M`$ and $`f(z)\ge-z`$. So $`\log M!+N\log\sigma_k(W)\ge N\bigl[T(W,X)-\sum_i(1-c_i)\log(1-c_i)\bigr]+M\log M-M`$. Use $`\log M!\le M\log M-M+1+\log M`$, divide by $`N`$ and let $`N\to\infty`$. ∎

**Lemma 0.5.** For every doubly stochastic $`A`$ of order $`n`$, every $`0\le k\le n`$ and every set $`S`$ of $`k`$ columns

```math
\mathrm{per}\,A\ \ge\ d_{n-k}\prod_{i}\prod_{j\in S}(1-a_{ij})^{1-a_{ij}} .
```

*Proof.* For $`k=n`$ this is T3 with $`W=X=A`$. Let $`k \lt n`$ and $`m=n-k`$, and let first all $`a_{ij} \gt 0`$. For $`k=0`$ put $`\sigma_0=1`$; the inequality for $`\log q`$ below is then an equality. The polynomial $`p(z)=\prod_i\sum_ja_{ij}z_j`$ is real stable with nonnegative coefficients. Let $`q`$ be the derivative of $`p`$ in all variables $`z_j`$, $`j\in S`$, taken at $`z_j=0`$ for $`j\in S`$. By T2 it is real stable. It is homogeneous of degree $`m`$ in the $`m`$ other variables, and its coefficient of $`\prod_{j\notin S}z_j`$ is $`\mathrm{per}\,A`$. Put $`L_i=\sum_{j\notin S}a_{ij}z_j`$ and $`c_i=\sum_{j\in S}a_{ij} \lt 1`$. Then $`q(z)=\bigl(\prod_iL_i\bigr)\sigma_k(W)`$ with $`w_{ij}=a_{ij}/L_i`$. Lemma 0.4 with $`X=(a_{ij})_{j\in S}`$ gives

```math
\log q(z)\ \ge\ \sum_i(1-c_i)\log\frac{L_i}{1-c_i}+\sum_i\sum_{j\in S}f(a_{ij}) .
```

By the weighted inequality of the means, $`(1-c_i)\log\frac{L_i}{1-c_i}\ge\sum_{j\notin S}a_{ij}\log z_j`$, and the sum over $`i`$ is $`\sum_{j\notin S}\log z_j`$. So $`\log\mathrm{Cap}(q)\ge\sum_i\sum_{j\in S}f(a_{ij})`$, and T1 gives the claim. For general $`A`$ take $`(1-\delta)A+\delta J`$ and let $`\delta\to0`$. ∎

*Proof of Proposition 0.3.* Let $`F_j=\sum_if(a_{ij})`$. Then $`\sum_jF_j=H(A)+n(n-1)\log(1-\frac1n)`$. Let $`S`$ consist of the $`k`$ columns with the largest $`F_j`$. Then $`\sum_{j\in S}F_j\ge\frac kn\sum_jF_j`$, and Lemma 0.5 gives $`\log\mathrm{per}\,A\ge\log d_{n-k}+\frac knH(A)+k(n-1)\log(1-\frac1n)`$. Subtract $`\log\mathrm{per}\,J=\log d_n`$. ∎

**Corollary 0.6.** With $`Y=(1+2H)/n`$ and $`H=H(A)`$

```math
\log P_A(1)\ \ge\ \ell(n,H):=H-\tfrac12\log(1+2H)-\tfrac12\bigl(Y-\log(1+Y)\bigr) .
```

*Proof.* Put $`g(m)=\log(d_m/d_{m-1})=(m-1)\log(1-\frac1m)`$ for $`m\ge2`$ and $`g(1)=0`$. The logarithm of the bound in Proposition 0.3 is $`\frac{kH}n-\sum_{m=n-k+1}^n(g(m)-g(n))`$. As $`-g'(x)=\sum_{l\ge2}\frac1{l\,x^l}\le\frac1{2x(x-1)}`$, it is at least $`\frac kn(H+\frac12)+\frac12\log(1-\frac kn)`$ for $`k\le n-1`$. Write $`b=1-\frac kn`$. The best real value is $`b_*=1/(1+2H)`$. Take $`k=\lfloor n(1-b_*)\rfloor`$. The loss against $`b_*`$ is $`\frac12(u-\log(1+u))`$ with $`u=(1+2H)(b-b_*)`$, and $`0\le u \lt Y`$. ∎

The bound $`\ell(n,H)`$ rises with $`n`$ for fixed $`H`$.

## 0.6 How the proofs work

**Orders 6 to 11.** Both inequalities of Lemma 0.1 are polynomial inequalities for matrices $`X=nA-1`$ with zero line sums and entries at least $`-1`$. For each of them we give an exact identity. Its right side is an average over all permutations of rows and columns and over transposition, and every term is a square times factors that are nonnegative for doubly stochastic matrices. From order 8 on, some terms also use the lower bound of Proposition 0.3. A computer found the identities. Checking them needs only whole numbers and fractions. At order 11 the identities cover the matrices in the middle. Theorem 3 covers those far from $`J`$, and a certificate of part 5 those near $`J`$.

**Far from J.** The permanent on the segment is an integral over the matching polynomial of $`A`$. A local argument for a random matching, in the style of the occupancy method of Davies, Jenssen, Perkins and Roberts [DJPR], bounds that polynomial by $`H(A)`$. Together with Corollary 0.6 this gives the inequality for all $`t`$ as soon as $`H(A)`$ is large enough.

**Near J.** Here $`P_A(t)`$ is expanded in powers of $`A-J`$. The terms up to degree eight are controlled by exact certificates that work for all orders at once from order 40 on. The rest is bounded by a theorem of Banach on symmetric multilinear forms.

**The classes in between.** For each class the permanent of $`A`$ is bounded from below, and the bound is compared with a number that is [enough](proofs/enough.md) for all $`t`$. Most of these bounds use the [entropy score](proofs/score.md): the largest entropy of a random permutation whose row to column probabilities are $`A`$.

**Large orders.** The zone between the two is closed for $`n\ge47`$. The permanent of $`A`$ is bounded below by the entropy of a random permutation whose row to column probabilities are $`A`$. The columns with the largest shares of $`H(A)`$ come first, and the others are revealed one at a time in random order. A bound for the covariance of the rows that are not used yet shows how much each step adds on average. The number of first columns depends on the matrix. For $`n\ge4300`$ the losses are small enough. For $`100\le n\le4299`$ the same random order is used with a sharper bound for the gains. It holds for every set of columns and depends only on the squared lengths of the columns. What remains are inequalities in one variable for each order.

**The orders 47 to 99.** For $`81\le n\le99`$ this bound is made sharper with the exact overlap of the columns, and with the mean and the variance of its terms under the random order. For $`47\le n\le80`$ a smaller lower bound for $`\mathrm{per}\,A`$ is shown to be enough: the terms of degree 3, 4 and 5 of $`P_A(t)`$ are bounded together, and the bound for the matching polynomial has two constants instead of one.

## 0.7 What a reader has to trust

- **Theorem 2.** Lemma 0.1, the exact identities in the certificate files, and, for orders 8 to 11, the cited theorems T1 to T3. For orders 6 and 7 no theorem is cited. In the identities of the orders 9 to 11 the cited theorems are used only for $`v(A) \gt \frac32`$. Order 11 also uses Theorem 3, with everything listed for it in the next line, and [Proposition 5.10](part5_near_J.md#56-order-11), which needs the inequality of Carlen, Lieb and Loss [CLL].
- **Theorem 3.** T1 to T3, the negative dependence of balls in boxes [JP, DR], exact certificates for the matching bound, and sums evaluated in floating point with a safety margin. The convexity close to $`J`$ ([Proposition 5.11](part5_near_J.md#57-convexity-close-to-j)) also needs the inequality of Carlen, Lieb and Loss [CLL], two bounds of Y. Lavi [Lavi, Lemmas 3.1 and 3.2] and exact certificates. Beyond order 1000 also the theorem of Heilmann and Lieb [HL].
- **Theorem 4.** Banach's theorem [Ba], the inequality of Carlen, Lieb and Loss [CLL] for permanents, and exact certificates.
- **Theorem 5.** Theorems 3 and 4, the square Bethe bound T3, and for each class the arguments on its page. Many scalar comparisons are done with fractions or intervals, some with floating point and a safety margin. Each page says which. For three or four different rows also the negative association of real stable laws [BBL].
- **Theorem 1.** Theorems 3 and 4 and the arguments in part 6, part 10, part 11 and part 12. For the orders 100 to 4,299 also a computation in floating point, with a bound for every rounding, by two separately written programs. For the orders 81 to 99 also a computation in floating point by two separately written programs, with margins that come from counting the operations ([section 11.9](part11_orders_81_to_99.md#119-the-computation)). For the orders 47 to 80 the same kind of computation, sums and integrals in floating point with a safety margin, and two more certificates that are checked with whole numbers ([section 12.10](part12_orders_47_to_80.md#1210-the-computation)).

Every proof was read by a second agent that had not written it. It derived the steps again and recomputed the main numbers with its own programs. [What was recomputed, what was not, and how to repeat it](VERIFY.md)

## References

- [Ba] S. Banach, *Über homogene Polynome in (L²)*, Studia Math. 7 (1938), 36–44.
- [BBL] J. Borcea, P. Brändén and T. M. Liggett, *Negative dependence and the geometry of polynomials*, J. Amer. Math. Soc. 22 (2009), 521–567, [arXiv 0707.2340](https://arxiv.org/abs/0707.2340).
- [Br] P. Brändén, *Polynomials with the half-plane property and matroid theory*, Adv. Math. 216 (2007), 302–320, [arXiv math/0605678](https://arxiv.org/abs/math/0605678).
- [Ca] Text on matrices with per A ≥ 2^(2−n), 7 October 2026, [Zenodo 23209046](https://zenodo.org/records/23209046).
- [CLL] E. Carlen, E. H. Lieb and M. Loss, *An inequality of Hadamard type for permanents*, Methods Appl. Anal. 13 (2006), 1–18, [arXiv math/0508096](https://arxiv.org/abs/math/0508096).
- [Da] C. Davis, [solved-conjectures, branch research, folder minc](https://github.com/1337isnot1337/solved-conjectures/tree/research/research/minc), 2026.
- [Di] B. Dilouya, *The Lih–Wang inequality for permanents of doubly stochastic matrices*, note and proof in Lean, 27 December 2026, [repository](https://github.com/bdilouya/lih-wang-lean).
- [DJPR] E. Davies, M. Jenssen, W. Perkins and B. Roberts, *Independent sets, matchings, and occupancy fractions*, [arXiv 1508.04675](https://arxiv.org/abs/1508.04675).
- [DR] D. Dubhashi and D. Ranjan, *Balls and bins: a study in negative dependence*, Random Structures Algorithms 13 (1998), 99–124.
- [G] L. Gårding, *An inequality for hyperbolic polynomials*, J. Math. Mech. 8 (1959), 957–965.
- [Gu1] L. Gurvits, *Van der Waerden/Schrijver–Valiant like conjectures and stable (aka hyperbolic) homogeneous polynomials: one theorem for all*, Electron. J. Combin. 15 (2008), R66, [arXiv 0711.3496](https://arxiv.org/abs/0711.3496).
- [Gu2] L. Gurvits, *Unleashing the power of Schrijver's permanental inequality with the help of the Bethe approximation*, [arXiv 1106.2844](https://arxiv.org/abs/1106.2844).
- [H1], [H2] Two texts on order 5, 29 November 2026, Hexagon [2611.01331](https://hexagonmath.org/pdf/2611.01331v1) and [2611.01376](https://hexagonmath.org/pdf/2611.01376v1).
- [Ho] W. Hoeffding, *Probability inequalities for sums of bounded random variables*, J. Amer. Statist. Assoc. 58 (1963), 13–30.
- [HL] O. J. Heilmann and E. H. Lieb, *Theory of monomer-dimer systems*, Comm. Math. Phys. 25 (1972), 190–232.
- [JP] K. Joag-Dev and F. Proschan, *Negative association of random variables, with applications*, Ann. Statist. 11 (1983), 286–295.
- [KNG] K. Nikula-Gill, [math-results](https://github.com/KalleNikula-Gill/math-results), Lean proof for order 4, 2026.
- [Ko] K. A. Kopotun, Linear Algebra Appl. 245 (1996), [doi 10.1016/0024-3795(94)00228-2](https://doi.org/10.1016/0024-3795%2894%2900228-2).
- [Lavi] Y. Lavi, [Minc's list, conjecture 34](https://yair-lavi.com/mincs-list/conjecture-34), and *The Permanent Minimum for Zero-Diagonal Doubly Stochastic Matrices*, 29 November 2026, [Hexagon 2611.01374](https://hexagonmath.org/pdf/2611.01374v1).
- [Lel] M. Lelarge, *Counting matchings in irregular bipartite graphs and random lifts*, [arXiv 1507.04739](https://arxiv.org/abs/1507.04739).
- [Li] W. Li, [VictorLiwentao/math](https://github.com/VictorLiwentao/math), 1 December 2026.
- [LW] K.-W. Lih and E. T. H. Wang, *A convexity inequality on the permanent of doubly stochastic matrices*, Congr. Numer. 36 (1982), 189–198.
- [Sch] A. Schrijver, *Counting 1-factors in regular bipartite graphs*, J. Combin. Theory Ser. B 72 (1998), 122–135.
- [US] K. Udayan and K. Somasundaram, Spec. Matrices, 2024, [doi 10.1515/spma-2024-0006](https://doi.org/10.1515/spma-2024-0006).
- [US2] [arXiv 2312.00464](https://arxiv.org/abs/2312.00464).
- [Wa] D. G. Wagner, *Multivariate stable polynomials: theory and applications*, Bull. Amer. Math. Soc. 48 (2011), 53–84, [arXiv 0911.3569](https://arxiv.org/abs/0911.3569).
