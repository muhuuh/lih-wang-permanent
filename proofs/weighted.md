# Free columns with weighted corrections

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

As on the pages on [corrected column sums](corrected_sums.md) and on [corrections on the support](overlap.md) a random injection of $`k`$ selected columns is drawn first, and the sums of the other columns are then corrected. Here one can choose where the correction takes place. It can avoid the large entries and all zeros. This gives a test for matrices of order $`n\ge1000`$ with up to $`.031n`$ selected columns and with many zeros. The same results hold for selected rows.

Let $`A`$ be doubly stochastic of order $`n`$. Choose $`k\ge1`$ first columns F, let $`N=n-k\ge2`$, and write $`u_i=\sum_{j\in F}a_{ij}`$ and $`r_i=1-u_i`$. The remaining columns have normalized rows $`p_{ij}=a_{ij}/r_i`$. If $`r_i=0`$ set $`p_i`$ uniform and set that row's correction weights to zero. Draw the maximum entropy injection of F with marginals A on those columns. Write X for the indicators of unused rows, $`EX=r`$. All tests for X may be checked over all N-subsets.

## 1. Data

Choose **any** array $`0\le w_{ij}\le p_{ij}`$. Put $`t_i=\sum_j w_{ij}`$, $`q_i=w_i/t_i`$ for nonzero rows of w and $`q_i=\mathbf1/N`$ for the others. Define

```math
L_i=\mathrm{diag}(w_i)-t_i q_i q_i^\top,\qquad
L_X=\sum_i X_i L_i,\quad s_X=\sum_i X_i p_i-\mathbf1 .
```

Treat rows as column vectors in these formulas. Put $`a=\max w_{ij}`$, $`a_0=\max_{r_i \gt 0,j} w_{ij}/r_i`$, $`M=\max p_{ij}`$, $`\rho=\max_i\|q_i-\mathbf1/N\|_2`$. Assume

```math
L_X|_{\mathbf1^\perp}\succeq \lambda I,\quad \lambda \gt a,\qquad
0 \lt d\le d_{Xj}=\sum_i X_i w_{ij}\le D.
```

Use any upper bounds $`S\ge\sup_X\|s_X\|_2,\ V\ge E\|s_X\|_2^2`$. The following choices suffice, with P,Q the matrices of rows p,q and $`\Pi=I-\mathbf1\mathbf1^\top/N`$.

```math
\begin{split}
\lambda &= d-\|\mathrm{diag}(\sqrt{t})Q\Pi\|_{\rm op}^2,\qquad
S=\sqrt{k+\sum_i u_i^2}\|P\Pi\|_{\rm op},\\
V&=\sum_j\min\left(\sum_i r_i u_i p_{ij}^2,\ \sum_i u_i p_{ij}^2-(\sum_i u_i p_{ij})^2/k\right).
\end{split}\qquad\text{(1)}
```

The eigenvalue bound drops availability indicators only in the negative part of the quadratic form. For S, $`s_X=P^\top(X-r)`$, $`\sum_i(X_i-r_i)=0`$, $`\|X-r\|^2\le k+\sum_i u_i^2`$. The variance uses the nonpositive covariances and [Lemma 3 on the first draw](reserve.md#2-the-first-draw).

Take nonnegative bounds

```math
\alpha_+\ge\max_{X,j}(s_X)_j/d_{Xj},\quad
\alpha_-\ge\max_{X,j}-(s_X)_j/d_{Xj},\quad
U\ge\max_{X,j}\sum_i X_i u_i w_{ij}/d_{Xj}.
```

**Theorem 1.** Define

```math
Z=\frac{S+\sqrt{Da_0 V}/(\lambda-a)}{\lambda},\qquad
B=\frac{2(M+4aZ)}d+\frac{2\rho(\sqrt{2M}+4aZ)}{\lambda},\qquad
E_0=2\rho Z+B(U+\max_i u_i),\quad \theta_\pm=\alpha_\pm+E_0 .
```

If $`\theta_+ \lt 1`$ there is a correction to doubly stochastic matrices on the N available rows such that

```math
p_{ij}-\theta_+ w_{ij}\le D^X_{ij}\le p_{ij}+\theta_- w_{ij},\quad
E[X_i D^X_{ij}]=a_{ij},\quad
{\cal D}=E\sum_{ij}X_iD^X_{ij}\log(D^X_{ij}/p_{ij})
\le c_{\theta_+}\frac{V}{\lambda-a}.\qquad\text{(2)}
```

Here $`c_\theta=[\theta+(1-\theta)\log(1-\theta)]/\theta^2`$, with $`c_0=1/2`$. Entries with $`p=0`$ stay zero. Only the downward change is restricted by nonnegativity.

## 2. Solve the mean constraints exactly in a finite linear space

On centered random vectors $`z_X`$ taking values in $`\mathbf1^\perp`$, with inner product $`E z^\top y`$, put $`b_i=E[z_X\mid X_i=1]`$ when $`r_i \gt 0`$ and zero otherwise. Define

```math
({\cal L}z)_X=\sum_i X_i L_i(z_X-b_i).
```

This is centered and self-adjoint by conditional expectation. Its quadratic form is

```math
E z_X^\top L_X z_X-\sum_i r_i b_i^\top L_i b_i
= E\sum_i X_i(z_X-b_i)^\top L_i(z_X-b_i).
```

The covariance of X is bounded above by $`\mathrm{diag}(r)`$, so
$`\sum_i r_i\|b_i\|^2\le E\|z_X\|^2`$. Indeed for each coordinate the map sending coefficients v to $`\sum_i v_i(X_i-r_i)/\sqrt{r_i}`$ on positive r has norm at most one. Apply its adjoint to that centered coordinate. Since $`L_i\preceq a I`$ the operator is bounded below by $`(\lambda-a)I`$. Hence solve

```math
{\cal L}z=s,\qquad
E\|z\|^2\le V/(\lambda-a)^2,\quad
E z^\top{\cal L}z\le V/(\lambda-a).
```

For every i, including rows absent in an outcome, put $`D_i^X=p_i-L_i(z_X-b_i)`$. Row sums are one, available column sums are one by the equation, and conditional means on availability are p.

For any vector y,
$`\sum_{j:w_{ij} \gt 0}(L_i y)_j^2/w_{ij}=y^\top L_i y`$.
Thus the expected sum of squares of the changes divided by p is at most $`E z^\top{\cal L}z`$. Given the pointwise lower bound in (2), the cost estimate follows from
$`(1+x)\log(1+x)-x\le c_{\theta_+}x^2`$ for $`x\ge-\theta_+`$ by Lemma 5 of the [general step](completion.md#3-the-price-of-a-relative-change). All linear terms sum to zero.

**The covariances.** Lemma 3 on the first draw gives that the covariance matrix of X is at most the diagonal matrix of the $`u_i`$ minus their outer product divided by k. This is the second choice in V. Applied to the polynomial of the unused rows, $`z_1\cdots z_nf(1/z)`$ with the polynomial f of the used rows (it also has no zero with all imaginary parts positive, since f has real coefficients), the same argument gives $`\mathrm{Cov}\,X\preceq\mathrm{diag}(r)`$, which was used for the operator. The first choice in V follows from the signs of the covariances.

## 3. From an average to every outcome

Write $`T_X=\sum_i X_i L_i b_i`$. By Cauchy in the positive forms,

```math
\|T_X\|^2\le D\sum_i X_i b_i^\top L_i b_i\le Da_0\sum_i r_i\|b_i\|^2.
```

Here $`\|L_X\|\le D`$ by dropping its negative terms. Thus $`\|z_X\|\le Z`$ for every outcome by $`L_X z_X=s_X+T_X`$. The distinction between a and $`a_0`$ is needed here.

For two possible outcomes X,Y differing by a single exchange,
$`L_X(z_X-z_Y)=\sum_i (X_i-Y_i) D_i^Y`$.
This holds even on the newly available row by our convention. Since $`\|b_i\|\le Z`$ and $`\|L_i\|_{\rm op}\le a`$, the right side has Euclidean norm at most $`\sqrt{2M}+4aZ`$, and each coordinate has absolute value at most $`M+4aZ`$. Use $`\|p_i-p_h\|^2\le2M`$ and $`0\le p_{ij}\le M`$. Therefore $`\|z_X-z_Y\|\le(\sqrt{2M}+4aZ)/\lambda`$. In the equation for coordinate j, the averaging term after division by $`d_{Xj}`$ is a convex combination of $`q_i^\top(z_X-z_Y)`$, of absolute value at most $`\rho\|z_X-z_Y\|`$. It follows that $`\mathrm{osc}(z_X-z_Y)\le B`$.

Take two independent injections. On $`X_i=1,Y_i=0`$ swap the alternating path ending at i. The swap preserves product weight, changes that event into its reverse, and changes the first unused set by one exchange because both laws cover every selected column. Writing the new first indicator as $`\widetilde X`$ gives

```math
r_i b_i=E[(X_i-Y_i)z_X]
=E[\mathbf1_{\lbrace X_i=1,Y_i=0\rbrace }(z_X-z_{\widetilde X})].
```

Consequently $`\mathrm{osc}(b_i)\le u_i B`$. This is where the estimate avoids k successive exchanges.

## 4. Pointwise bounds and application

In $`L_X z_X=s_X+T_X`$, division of coordinate j by $`d_{Xj}`$ gives

```math
(z_X)_j=(s_X)_j/d_{Xj}+(T_X)_j/d_{Xj}
+\sum_h X_h w_{hj}q_h^\top z_X/d_{Xj}.
```

The middle term is at most $`UB`$ in absolute value. The last term and $`q_i^\top z_X`$ each have absolute value at most $`\rho Z`$. Subtract $`q_i^\top z_X`$ and $`(b_i)_j-q_i^\top b_i`$. This proves both inequalities in (2).

If $`0\le b\le1`$ and $`G(D)\ge bH(D)`$ for the resulting cap and norm at order N, use Lemma 2 of the [general step](completion.md#1-the-general-step) with (2). In the notation $`C_F=\sum_{i=1}^n\sum_{j\in F}h(a_{ij})`$, $`W=\frac12\sum_i r_i u_i\|p_i\|^2`$,

```math
G(A)\ge bH(A)+(1-b)C_F+bW-\frac{k}{2N}
-\frac{k}{6(N-1)(n-1)}-c_{\theta_+}V/(\lambda-a).\qquad\text{(3)}
```

∎

## 5. A class for all orders from 1000 up

**Theorem 2.** Let $`n\ge1000`$, put $`s=\sqrt{n/1000}\ge1`$, and select $`1\le k\le .031n`$ columns of A. Assume

```math
H\le.88,\quad C_F\ge.254,\quad W\ge.023,\quad V\le.0463,\quad
\max u_i\le.33,\qquad \sum_i u_i^2\le4s^2.
```

Let w be any weights as above with

```math
s^2M\le.01162,\quad s^2 a\le .003,\quad s^2 a_0\le.0044,\quad
s^2p_{ij}\le.007\text{ wherever }w_{ij} \gt 0,\quad
\sum p_{ij}^2\le2.4,\quad\sum w_{ij}^2\le1.5 .
```

Require

```math
s\rho\le.045,\quad d\ge.62,\quad D\le.74,\quad
\alpha_+\le.063,\quad\alpha_-\le.53,\quad U\le.055,\quad
\|P\Pi\|_{\rm op}\le.44,\quad \lambda\ge.58 .
```

Then (LW) holds for A and all $`0\le t\le1/2`$. All these conditions can be tested without enumerating injections. Use (1) for $`\lambda`$ and $`V`$. For $`d`$ and $`D`$ take, in each column of $`w`$, the sum of the $`N`$ smallest entries and the sum of all entries. Since $`(s_X)_j`$ is $`\sum_iu_ip_{ij}`$ minus the sum of $`p_{ij}`$ over the $`k`$ used rows, one may take $`\alpha_+=\max_j\sum_iu_ip_{ij}/d`$, for $`\alpha_-`$ the largest sum of $`k`$ entries in a column of $`p`$ divided by $`d`$, and $`U=\max_j\sum_iu_iw_{ij}/d`$.

**Proof.** From (1) use $`S\le .44\sqrt{35}\,s`$. The bounds above at $`s=1`$ upper bound $`Z/s`$ and $`sB`$ for all $`s\ge1`$ by direct substitution. Thus they also control $`E_0`$. With exact rational comparisons,

```math
Z/s \lt 4.525,\quad sB \lt .24472,\quad \theta_+ \lt .56445,\quad \theta_- \lt 1.03145.
```

The conditional cap is at most $`\max(.01162,.007+.003\theta_-)/s^2\le1/85`$. This uses the decision to keep the larger entries fixed. The squared norm is at most $`(\sqrt{2.4}+\theta_-\sqrt{1.5})^2 \lt 10`$. Apply [Section 3 on the score of small entries](small_entries_score.md#3-uniform-finite-constants) at $`N_{\min}=969,d_{\rm cap}=85`$ with the sharp penalty and 600 intervals. It gives $`b=.571`$. The entropy cost is below .050988 by bounding $`c_\theta`$ with ten terms of its positive series and a geometric tail. Then (3) gives

```math
G(A)-.6221H\ge -.0511\cdot.88+.429\cdot.254+.571\cdot.023
-31/(2\cdot969)-31/(6\cdot968\cdot999)-.050988 \gt .01014 .
```

For $`H\le.204`$ use Theorem 4. ∎

**Two examples with many zeros.**

Take $`n=1000`$. On ten diagonal squares with side lengths $`1,2,4,8,16,32,64,128,256,489`$ put a constant .3 divided by the side length. Add a circulant whose row mass .7 is split equally over m offsets. The offsets $`i-j`$ modulo 1000 are the first m numbers of the permutation that `default_rng(5).permutation(1000)` of NumPy returns. The first 31 columns are F.

On the remaining columns take w to be the circulant contribution divided by $`r_i`$, except on the entire 32-square where w is zero. This preserves its largest entries. All positions with zero matrix entries retain zero mass.

| m | v | upper H | lower $`C_F`$ | upper V | lower W | zero entries |
|---:|---:|---:|---:|---:|---:|---:|
|600|1.147104…|.58754|.25467|.022345|.023956|271883|
|350|1.717272…|.87324|.26364|.046194|.033867|437361|

Theorem 2 also holds for all doubly stochastic matrices near these two examples, since all inequalities have slack. For example keep the entrywise ratios $`w_{ij}/p_{ij}`$ fixed, taking zero at joint zeros. The strict bounds persist by continuity with the same choice of forbidden positions.

The program [many_zeros.py](../programs/classes/many_zeros.py) checks the margins, the zeros and all conditions for both examples with integers and outward rounding.

## 6. A test at order 1000 with 63 selected columns

**Theorem 3.** Let $`n=1000,k=63,N=937`$, select 63 columns of A, and take $`w=p`$. Assume

```math
\begin{gathered}
H\le 1.10,\quad C_F\ge .324,\quad W\ge .078,\quad V\le .118,\\
\max u_i\le .35,\quad \sum u_i^2\le9,\quad M\le .005,\quad a_0\le .0065,\quad
\sum p_{ij}^2\le 2.86,\quad \rho\le .053,\\
\|P\Pi\|_{\rm op}\le .275,\quad
d\ge .745,\quad D\le1.085,\quad U\le .115 .
\end{gathered}
```

Then (LW) holds for A and all $`0\le t\le1/2`$.

*Proof.* To test the conditions use the sum of the N smallest entries of each column of p for d, the whole column sum for D, and $`\max_j \sum_i u_i p_{ij}/.745`$ for U. The V test can use $`\sum_{ij}u_i(p_{ij}-1/N)^2`$ by centering at $`1/N`$ in the second choice of (1). There is no positive lower bound on entries.

Indeed $`\lambda=.745-.275^2`$, $`S=.275\sqrt{72}`$, and $`s_{Xj}=d_{Xj}-1`$ so $`\alpha_+=1-1/1.085,\ \alpha_-=1/.745-1`$. The inverse estimate gives

```math
Z \lt 3.551,\quad B \lt .23116,\quad \theta_+ \lt .56223,\quad \theta_- \lt .82617 .
```

Thus $`(1+\theta_-)M \lt 1/109`$ and $`(1+\theta_-)^2\sum p_{ij}^2 \lt 10`$. The certificate of [Section 3 on the score of small entries](small_entries_score.md#3-uniform-finite-constants) at $`d=109,N_{\min}=937,B=10`$, 600 intervals, sharper penalty, gives a coefficient above .63117. Using just .618 in (3) and an upper cost .112715 gives

```math
G(A)-.6221 H(A)\ \ge\
-.0041\cdot1.1+.382\cdot.324+.618\cdot.078-
\frac{63}{2\cdot937}-\frac{63}{6\cdot936\cdot999}-.112715 \gt .02111 .
```

With the unrounded price the bound exceeds .021118. For $`H\le.204`$ use Theorem 4. ∎

**Three explicit matrices.** On the first 511 indices put nine consecutive diagonal blocks of sizes $`1,2,4,\ldots,256`$, with entries .3 divided by block size. Call the resulting matrix D here. Use the mask generated by NumPy default_rng(seed).random((1000,1000)) below .35, resetting all positions of D's positive blocks to false. On the true positions take a positive diagonal scaling of the mask to the row and column margins left over by D, which are either .7 or 1. Then add D. Scaling the mask by a global constant first makes no difference. The seeds are 5, 6 and 7. About 59 % of all entries of these matrices are zero. All three matrices and their transposes satisfy the conditions of Theorem 3.

The scaled **matrix** is unique. For two positive scalings on the same support the entrywise log ratio splits into a row plus a column term. Its inner product with the difference of the matrices is therefore zero by the margins. Each summand is nonnegative, giving equality of every entry.

**Enclosure of the exact scaling.** The program [zero_pattern.py](../programs/classes/zero_pattern.py) works as follows. A floating iteration suggests positive factors on the grid $`10^{-14}`$. Check their products by integer arithmetic on the exact mask. Each relative row and column error is at most $`\epsilon=10^{-10}`$. Every positive background entry is at least .0009. Every two rows and every two columns of the mask have at least 40 common positive positions, checked by counting intersections.

The exact scaling stays inside these intervals for the following reason. Normalize the rows exactly first. Each column's ratio of current sum to target now lies between $`(1-\epsilon)/(1+\epsilon)`$ and its reciprocal, so the ratio of largest to smallest minus one is at most $`5\epsilon`$. Alternate normalizing columns and rows. Before any such step the opposite side has exact sums. Its new sum ratios are convex combinations of the reciprocals of the current ratios, with weights equal to the corresponding entries divided by their exact line sum. As long as positive entries have stayed above .00045, any two such weight vectors have common mass at least $`.00045\cdot40 \gt .01`$ since all target sums are at most one. After canceling the common mass, the range of the new ratios is at most .99 times the range of the reciprocals. The new minimum is at least the minimum reciprocal. Thus the ratio of extremes minus one contracts by a factor at most .99.

At each step after the first, the ratios straddle one by the common total sum. The absolute log change of any positive entry is therefore at most the ratio of extremes minus one. Including the first row normalization, the total absolute log change is at most
$`2\epsilon+5\epsilon/.01 \lt 10^{-7}`$. This proves the claimed lower bound .00045 inductively, and shows convergence of the diagonal factors by absolute summability. The limiting entries have both prescribed margins and are within multiplicative factors $`1\pm10^{-6}`$ of the initial products. The check rounds these bounds outward on the $`10^{-9}`$ grid and adds the exact D entries.

**The test on the enclosures.**

* Bound H above by $`v/2+\sum a_{ij}^3/(6\cdot.7)`$ since the maximum is at most .3. For $`C_F`$ keep the quadratic and cubic terms. W uses lower entries and lower bounds on both u and $`1-u`$. Compute these sums with Python integers.
* Divide the intervals on the remaining columns by their row masses, rounding outward on the grid $`1/Q,\ Q=10^7`$. Endpoints in grid units are p and z in the script. Widths are at most 3 units. Thus $`T=p-\lfloor Q/N\rfloor`$ approximates $`Q P\Pi`$ to within 4 units per entry. Use this error directly in the bounds on V, $`\rho`$ and the operator norm.
* A floating Cholesky decomposition suggests an integer matrix R. Check the maximum absolute row sum e of the **integer** residual $`(.274Q)^2 I-T^\top T-RR^\top`$. Hence $`\|P\Pi\|_{\rm op}\le\sqrt{(.274Q)^2+e}/Q+4000/Q`$ by positivity of $`RR^\top`$ and the Frobenius rounding bound. The largest of the six bounds is below .274413.
* The int64 inputs satisfy $`|T_{ij}|\le50000,\ |R_{ij}|\le3000000`$. Even bounding the absolute residual row sum by 937 times the sum of the two entrywise product bounds and the diagonal term gives less than $`2^{63}-1`$. The upper endpoints of u and p are at most $`350000000`$ and $`50000`$ in grid units. Their dot products and the scalar products for the pressure checks also fit. Higher powers use Python integers.

Each comparison has slack. So (LW) also holds for all doubly stochastic matrices near these three, also if some of their zeros become small positive numbers.
