# Part 6. Every order from 10,400 up

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

## 1. Statement

Let $`J`$ be the $`n\times n`$ matrix with all entries $`1/n`$, and let $`A`$ be doubly stochastic of order $`n`$. As in the [introduction](part0_intro.md), (LW) is the inequality

```math
\mathrm{per}\big((1-t)J+tA\big)\le(1-t)\mathrm{per}\,J+t\,\mathrm{per}\,A\qquad(0\le t\le\tfrac12)\qquad\text{(LW)}
```

**Theorem 1.** (LW) holds for every $`n\ge10400`$, every doubly stochastic $`A`$ of order $`n`$ and every $`0\le t\le\frac12`$.

There is no condition on the entries, and zeros are allowed. The proof is computer-assisted. Section 10 says which parts are computed and with which rounding. For general matrices of the orders from 12 up to 10,399 the inequality remains open.

**Plan.** Matrices close to $`J`$ and matrices far from $`J`$ are covered by Propositions 1 and 2. In between it is enough to prove $`\log(\mathrm{per}\,A/\mathrm{per}\,J)\ge .6221\,H(A)`$, where $`H`$ is a relative entropy defined below (Proposition 3). The left side is at least the *score* $`G(A)`$, which is computed from the random permutation with the largest entropy whose probabilities are $`A`$.

Sort the columns by their share of $`H`$, the largest share first. Keep the first $`k`$ columns and replace all others by their average. For this matrix the score is at least the share of the first columns, up to a small error (section 4). Now undo the averaging one column after the other, in random order. The score never falls. Section 5 describes the rows that are not used yet, section 6 bounds the gain of one step, and section 7 averages this gain over the random order. The errors are small unless the number of the columns that are still averaged is a small part of $`n`$. So only the last steps are lost.

The number $`k`$ is chosen after looking at the matrix. If the bound with $`k`$ first columns is too small, then the next column must have a large share, and we try $`k+1`$. For $`n\ge10400`$ one of these numbers works for every matrix (sections 8 and 9).

## 2. Notation

$`A=(a_{ij})`$ is doubly stochastic of order $`n\ge2`$ with the columns $`a_1,\dots,a_n`$. Put $`d_m=m!/m^m`$, so $`\mathrm{per}\,J=d_n`$, and

```math
v=\sum_{i,j}(a_{ij}-\tfrac1n)^2,\qquad h(x)=x+(1-x)\log(1-x)=\sum_{m\ge2}\frac{x^m}{m(m-1)}\quad(0\le x\le1),
```

```math
\beta_n(x)=h(x)-h(\tfrac1n)-h'(\tfrac1n)(x-\tfrac1n),\qquad H(A)=\sum_{i,j}h(a_{ij})-n^2h(\tfrac1n).
```

Conventions: $`0\log0=0`$, $`h(1)=1`$. All column sums are 1, so the linear terms cancel and

```math
H(A)=\sum_jH_j,\qquad H_j=\sum_i\beta_n(a_{ij})\ge0 .\qquad\text{(2.1)}
```

For a column $`j`$ let $`b_j=a_j-\frac1n\mathbf 1`$ and $`v_j=\|b_j\|^2=\|a_j\|^2-\frac1n`$, where $`\mathbf 1`$ is the vector of ones and $`\|\cdot\|`$ the Euclidean norm. Then $`\sum_jv_j=v`$. Since $`h''(x)=\frac1{1-x}\ge1`$,

```math
v_j\le2H_j,\qquad v\le2H(A).\qquad\text{(2.2)}
```

**The score.** For a random permutation $`\sigma`$ with $`\Pr(\sigma(i)=j)=a_{ij}`$ for all $`i,j`$ we say that its law has marginals $`A`$. Let $`\mathcal H`$ denote Shannon entropy and

```math
G(A)=\max_{\text{laws with marginals }A}\mathcal H(\sigma)+\sum a_{ij}\log a_{ij}-\log d_n .
```

We write $`P(A)=\mathrm{per}\,A/d_n`$. For a vector $`x`$ let $`D_x`$ be the diagonal matrix with the entries of $`x`$. For a symmetric matrix $`M`$ write $`M[x]=x^\top Mx`$, and $`M\preceq M'`$ if $`M'-M`$ is positive semidefinite. For a real number $`x`$ let $`x_+=\max(x,0)`$.

## 3. The inputs

**Proposition 1 (near $`J`$).** Let $`n\ge1000`$ and $`v\le .408`$. Then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$. [Part 5](part5_near_J.md)

**Proposition 2 (far from $`J`$).** Let $`n\ge1000`$ and $`H(A)\ge1.454`$. Then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$. [Part 4](part4_far_from_J.md)

**Proposition 3 (sufficient lower bounds).** Let $`n\ge1000`$ and let one of the following hold:

* $`v\le.45`$ and $`\log P(A)\ge.599\,H(A)`$;
* $`v\le.50`$ and $`\log P(A)\ge.607\,H(A)`$;
* $`v\le.55`$ and $`\log P(A)\ge.615\,H(A)`$;
* $`.2\le H(A)\le1.71`$ and $`\log P(A)\ge.6221\,H(A)`$.

Then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$. [Which lower bound is enough](proofs/enough.md)

**Proposition 4 (score).** $`G(A)\le\log P(A)`$. [The entropy score](proofs/score.md)

**Reduction.** If $`v\le.408`$, Proposition 1 applies. If $`v\gt.408`$, then $`H(A)\gt.204`$ by (2.2). If $`H(A)\ge1.454`$, Proposition 2 applies. So let

```math
.204\lt H(A)\lt1.455 .\qquad\text{(3.1)}
```

We may assume that all entries of $`A`$ are positive. Indeed $`A_\varepsilon=(1-\varepsilon)A+\varepsilon J`$ is positive and satisfies (3.1) for small $`\varepsilon\gt0`$, because $`H`$ is continuous. If (LW) holds for all these $`A_\varepsilon`$, it holds for $`A`$ by letting $`\varepsilon\to0`$. We write $`H=H(A)`$ and $`V=2H`$.

## 4. The first columns

Let $`0\le k\lt n`$, and let $`S`$ be a set of $`k`$ columns. They are called *first*. Put $`N=n-k`$ and let $`b=\frac1H\sum_{j\in S}H_j`$ be the share of the first columns, $`q=1-b`$. For a set $`F`$ of columns let $`A^F`$ arise from $`A`$ by replacing every column in $`F`$ by the average of the columns in $`F`$.

**Lemma 5.** Let $`F`$ consist of the $`N`$ columns that are not first. Then

```math
G(A^F)\ge bH-\frac{k^2}{4nN}.\qquad\text{(4.1)}
```

*Proof.* For $`k=0`$ we have $`A^F=J`$, and both sides are 0. Let $`k\ge1`$. Let $`r_i`$ be the mass of row $`i`$ outside $`S`$, and let $`\nu`$ be the law of largest entropy among the injections of $`S`$ into the rows with the marginals $`a_{ij}`$, $`j\in S`$. By step 1 on the page of the [entropy score](proofs/score.md)

```math
G(A^F)=\mathcal H(\nu)+\sum_i\sum_{j\in S}a_{ij}\log a_{ij}+\sum_ir_i\log r_i+\log d_N-\log d_n .
```

Add $`N`$ columns of zeros, so that the row deficits $`r_i`$ and the column deficits, 0 in $`S`$ and 1 in the added columns, have the same sum $`N`$. The [theorem on random partial matchings](proofs/matching.md) then bounds the first two terms from below by $`\sum_{i}\sum_{j\in S}(1-a_{ij})\log(1-a_{ij})-\sum_ir_i\log r_i`$. So $`G(A^F)`$ is at least $`\log d_N-\log d_n+\sum_i\sum_{j\in S}(1-a_{ij})\log(1-a_{ij})`$. By the computation in the proof of Proposition 2 on the page [a few rows or columns](proofs/few_lines.md) this number is at least $`\sum_{j\in S}H_j-\frac{k^2}{4nN}`$. $`\square`$

**The other columns.** Let $`a`$ be a number with $`v_j\le a^2`$ for all $`j\notin S`$. Put

```math
u=\frac{na}{n-1},\qquad \kappa(a)=\frac n{n-1}\Big(\sum_{m=0}^{7}\frac{2u^m}{(m+1)(m+2)}+\frac{2u^8}9\Big),\qquad v_{\ast}=\sum_{j\notin S}v_j ,
```

and assume $`u\lt1`$. By (2.2) $`v_{\ast}\le qV`$ and $`\sum_{j\in S}v_j\le bV`$. In the other direction

```math
v_{\ast}\ge\frac{qV}{\kappa(a)}.\qquad\text{(4.2)}
```

*Proof of (4.2).* All entries of the columns outside $`S`$ differ from $`\frac1n`$ by at most $`a`$. Let $`|\eta|\le a`$. By Taylor's formula $`\beta_n(\frac1n+\eta)=\eta^2\int_0^1\frac{1-x}{1-\frac1n-x\eta}\,dx`$, and $`1-\frac1n-x\eta\ge\frac{n-1}n(1-ux)`$. Hence

```math
\beta_n(\tfrac1n+\eta)\le\eta^2\,\frac n{n-1}\sum_{m\ge0}\frac{u^m}{(m+1)(m+2)}\le\frac{\eta^2}2\,\kappa(a),
```

because $`\sum_{m\ge8}\frac1{(m+1)(m+2)}=\frac19`$. Sum over all entries of the columns outside $`S`$. $`\square`$

## 5. The unused rows

**Setting.** Let $`A`$ be positive. Fix a nonempty set $`T`$ of columns. The other columns form $`F`$, with $`l=|F|\ge1`$. Let $`z=\sum_{j\in F}a_j`$, so $`0\lt z_i\lt1`$ and $`\sum_iz_i=l`$. Take the random injection of $`T`$ into the rows with the marginals $`a_{ij}`$, $`j\in T`$, and the largest entropy. Let $`X_i`$ be 1 if row $`i`$ is not used, and 0 otherwise. Then $`EX=z`$. Put

```math
C=D_z-\mathrm{Cov}(X).
```

The law has product weights. For $`j\in T`$ delete the column $`j`$ from these weights. This gives a law of injections of $`T\setminus j`$ with $`l+1`$ unused rows. Let $`s^j`$ be the vector of the probabilities that a row is unused in it, and $`C_j=D_{s^j}-\mathrm{Cov}`$ the matrix built in the same way. Let $`t^j`$ be proportional to the deleted weights, with $`\sum_is^j_it^j_i=1`$. Put

```math
h_j=s^j-z,\qquad w_j=C_j[t^j],\qquad M_j=D_{a_j}-a_ja_j^\top,\qquad W=\sum_{j\in T}w_j .
```

The following facts are proved in sections 1 to 3 of the page [a common lower bound for the backward steps](proofs/common_curvature.md), in the parts that need no condition on the entries.

1. $`a_{ij}=s^j_it^j_i`$, $`h_j=C_jt^j\ge0`$ and $`\sum_ih_{ij}=1`$.
2. $`C`$ and $`C_j`$ are positive semidefinite with nonnegative entries, and $`C_j\preceq D_{s^j}`$. Their row sums are $`C\mathbf 1=z`$ and $`C_j\mathbf 1=s^j`$. The diagonal entries of $`C`$ are $`z_i^2`$, those of $`C_j`$ are $`(s^j_i)^2`$.
3. For every $`j\in T`$ there is a symmetric trilinear form $`\mathcal B_j(x,y,y')`$ with $`\mathcal B_j(\mathbf 1,y,y')=y^\top C_jy'`$, with $`\mathcal B_j(x,y,y)\ge0`$ for every vector $`x`$ with nonnegative entries, and with

```math
C_j[y]=C[y]+2\mathcal B_j(t^j,y,y)-(h_j^\top y)^2 .\qquad\text{(5.1)}
```

4. $`\displaystyle D_z=C+\sum_{j\in T}M_jD_{s^j}^{-1}C_j .`$

In fact $`\mathcal B_j(x,y,y')`$ is half the third derivative of the logarithm of the generating polynomial of the unused rows, in the law without the column $`j`$, at $`\mathbf 1`$, in the directions $`x,y,y'`$. We write $`\mathbf e_i`$ for the $`i`$-th unit vector.

Since the diagonal entries of $`C`$ are $`z_i^2`$, the number $`C[x]-\sum_iz_i^2x_i^2`$ is the part of $`C[x]`$ outside the diagonal. The next lemma says that it is nonnegative up to a correction on the diagonal with a small sum.

**Lemma 6.** There are numbers $`\rho_1,\dots,\rho_n\ge0`$, which depend only on $`A`$ and $`T`$, with $`\sum_i\rho_i\le4W`$ and

```math
C[x]\ \ge\ \sum_iz_i^2x_i^2-\sum_i\rho_ix_i^2\qquad\text{for all }x\in\mathbb R^n .\qquad\text{(5.2)}
```

*Proof.* *Step 1: an exact formula for one vector $`x`$.* Let $`\mathbf A`$ be the matrix with the columns $`a_j`$, $`j\in T`$. Put $`y=D_z^{-1}Cx`$, $`\zeta=D_zx`$, $`\eta_j=h_j^\top x`$ and $`d_{ij}=t^j_ih_{ij}\ge0`$. So $`\sum_id_{ij}=w_j`$. Let $`d_j`$ be the vector with the entries $`d_{ij}`$, and $`F_j(x)`$ the vector with the entries $`t^j_i\,\mathcal B_j(t^j,x,\mathbf e_i)`$.

For every vector $`g`$ we have $`M_jD_{s^j}^{-1}g=D_{t^j}g-(g^\top t^j)\,a_j`$. For $`g=C_jx`$ the last bracket is $`\eta_j`$, since $`C_jt^j=h_j`$. By (5.1) $`C_jx=D_zy+2\mathcal B_j(t^j,x,\cdot)-\eta_jh_j`$. Finally $`D_{t^j}D_z=D_{t^j}(D_{s^j}-D_{h_j})=D_{a_j}-D_{d_j}`$. Together

```math
D_{t^j}C_jx=D_{a_j}y+E_j,\qquad E_j=2F_j(x)-D_{d_j}(y+\eta_j\mathbf 1).\qquad\text{(5.3)}
```

Put $`E=\sum_{j\in T}E_j`$. Fact 4 applied to $`x`$ says $`\zeta=D_zy+\sum_j(D_{a_j}y+E_j-\eta_ja_j)`$. Since $`z+\sum_{j\in T}a_j=\mathbf 1`$, this is $`\zeta=y+E-\mathbf A\eta`$. The sum of all entries in (5.3) gives $`\eta_j=a_j^\top y+\mathbf 1^\top E_j`$. Put $`\mu=\mathbf A\eta-\zeta`$. As $`C[x]=\zeta^\top y=\|\zeta\|^2+\zeta^\top(\mathbf A\eta-E)`$ and $`a_j^\top\zeta=\eta_j-\mathbf 1^\top E_j+a_j^\top(E-\mathbf A\eta)`$, we get

```math
C[x]-\|\zeta\|^2=\|\eta\|^2-\|\mathbf A\eta\|^2+\sum_{j\in T}E_j^\top(\mu-\eta_j\mathbf 1) .\qquad\text{(5.4)}
```

The first difference is nonnegative, because $`\mathbf A`$ is a part of a doubly stochastic matrix and has norm at most 1.

*Step 2: several vectors at once.* Let $`x^1,\dots,x^m\in\mathbb R^n`$ be vectors with $`\sum_c(x^c_i)^2\le1`$ for every $`i`$. We claim

```math
\sum_{c=1}^m\Big(C[x^c]-\sum_iz_i^2(x^c_i)^2\Big)\ \ge\ -4W .\qquad\text{(5.5)}
```

Write $`y^c,\eta^c,\mu^c`$ for the vectors of step 1 that belong to $`x^c`$, and collect the $`i`$-th entries in vectors of $`\mathbb R^m`$: $`\vec x_i=(x^c_i)_c`$, $`\vec y_i=(y^c_i)_c`$, $`\vec\mu_i=(\mu^c_i)_c`$, and $`\vec\eta_j=(\eta^c_j)_c`$. By assumption $`|\vec x_i|\le1`$. The vector $`\vec\eta_j=\sum_ih_{ij}\vec x_i`$ is a weighted mean of the $`\vec x_i`$. So is $`\vec y_i=\frac1{z_i}\sum_{i'}C_{ii'}\vec x_{i'}`$, because $`C`$ has nonnegative entries and the row sums $`z_i`$. And $`\vec\mu_i=\sum_{j\in T}a_{ij}\vec\eta_j-z_i\vec x_i`$ has weights whose absolute values add up to $`(1-z_i)+z_i=1`$. So all these vectors have length at most 1.

Fix $`j\in T`$ and put $`\vec r_i=\vec\mu_i-\vec\eta_j`$ and $`D=\sum_id_{ij}|\vec r_i|^2`$. By (5.4) it is enough to show that the sum over $`c`$ of the $`j`$-th terms $`E_j^\top(\mu-\eta_j\mathbf 1)`$ is at least $`-4w_j`$. By (5.3) and $`\vec y_i+\vec\eta_j=\vec y_i+\vec\mu_i-\vec r_i`$ this sum is

```math
2\sum_{i,c}x^c_i\,\mathcal B_j(\mathbf e_i,\,t^j,\,D_{t^j}r^c)\;-\;\sum_id_{ij}\,\vec r_i\cdot(\vec y_i+\vec\mu_i)\;+\;D ,\qquad\text{(5.6)}
```

where $`r^c`$ is the vector with the entries $`\mu^c_i-\eta^c_j`$. In the second term $`|\vec y_i+\vec\mu_i|\le2`$. By Cauchy's inequality it is at least $`-2\sum_id_{ij}|\vec r_i|\ge-2\sqrt{w_jD}`$.

For the first term we use that $`\mathcal B_j(\mathbf e_i,\cdot,\cdot)`$ is a positive semidefinite form. By Cauchy's inequality for the sum of these forms over $`i`$ and $`c`$ its absolute value is at most twice the square root of

```math
\Big(\sum_i|\vec x_i|^2\,\mathcal B_j(\mathbf e_i,t^j,t^j)\Big)\Big(\sum_c\sum_i\mathcal B_j(\mathbf e_i,D_{t^j}r^c,D_{t^j}r^c)\Big) .
```

The first bracket is at most $`\mathcal B_j(\mathbf 1,t^j,t^j)=C_j[t^j]=w_j`$. The second one is $`\sum_cC_j[D_{t^j}r^c]`$. Since $`C_j`$ has nonnegative entries and $`2\,\vec r_i\cdot\vec r_{i'}\le|\vec r_i|^2+|\vec r_{i'}|^2`$, it is at most $`\sum_i|\vec r_i|^2\,t^j_i\,(C_jt^j)_i=D`$. So the first term of (5.6) is at least $`-2\sqrt{w_jD}`$.

Altogether (5.6) is at least $`D-4\sqrt{w_jD}\ge-4w_j`$. This proves (5.5).

*Step 3: one correction for all vectors.* Put $`M=D_z^2-C`$. Every positive semidefinite matrix $`Y`$ of order $`n`$ with diagonal entries at most 1 has the form $`\sum_cx^c(x^c)^\top`$ with vectors as in step 2. So (5.5) says

```math
\mathrm{tr}(MY)\le4W\qquad\text{for all positive semidefinite }Y\text{ with }Y_{ii}\le1 .\qquad\text{(5.7)}
```

Suppose that $`D_\rho-M`$ is not positive semidefinite for any $`\rho`$ in the compact convex set $`\mathcal P`$ of all $`\rho\ge0`$ with $`\sum\rho_i\le4W`$. Then the compact convex set of these matrices and the closed convex cone of the positive semidefinite matrices can be strictly separated. So there is a symmetric matrix $`Y`$ with $`\mathrm{tr}(YX)\ge0`$ for every positive semidefinite $`X`$ and $`\mathrm{tr}(Y(D_\rho-M))\lt0`$ for every $`\rho\in\mathcal P`$. The first property says that $`Y`$ is positive semidefinite. The second one with $`\rho=0`$ gives $`\mathrm{tr}(YM)\gt0`$. So $`Y\ne0`$, and we may scale $`Y`$ such that its largest diagonal entry is 1. Take for $`\rho`$ the vector with the entry $`4W`$ at this place and zeros elsewhere. Then $`\mathrm{tr}(YM)\gt4W`$, which contradicts (5.7). $`\square`$

## 6. One step

Keep the setting of section 5 and let $`j\in T`$. We compare $`A^F`$ with $`A^{F\cup j}`$. Put

```math
p=\frac ln,\quad m=l+1,\quad\sigma=\|z-p\mathbf 1\|^2,\quad Q_j=w_j-\frac1m,\quad\delta_j=\Big\|a_j-\frac1lz\Big\|^2,\quad\Lambda(y)=\frac{y-\log(1+y)}{y^2}=\int_0^1\frac x{1+xy}\,dx .
```

So $`\delta_j`$ is the squared distance between the column $`a_j`$ and the average column in $`F`$. The function $`\Lambda`$ decreases, $`\Lambda(0)=\frac12`$ and $`\Lambda(1)=1-\log2`$.

**Lemma 7.** $`0\le Q_j\lt1`$ and $`w_j\le1`$, and the gain $`g_j=G(A^F)-G(A^{F\cup j})`$ satisfies

```math
g_j\ge(1-\log2)\,Q_j,\qquad g_j\ge\Lambda(c)\min(Q_j,\delta_j)\quad\text{for every }c\text{ with }\delta_j\le c^2 .\qquad\text{(6.1)}
```

*Proof.* By the page on the [backward step](proofs/reverse_step.md), in its second use, there are numbers $`\lambda_1,\dots,\lambda_m\ge0`$ with sum 1 such that $`\sum_i\lambda_i^2=w_j`$ and, with $`y_i=\lambda_i-\frac1m`$,

```math
g_j\ \ge\ -\sum_i\log(1+y_i)=\sum_i\big(y_i-\log(1+y_i)\big),\qquad\sum_iy_i=0,\qquad\sum_iy_i^2=Q_j .
```

Since $`\Lambda`$ decreases and $`y_i\le\sqrt{Q_j}`$, we have $`g_j\ge \Lambda(\sqrt{Q_j})\,Q_j`$, and $`\sqrt{Q_j}\le1`$ gives the first bound. The function $`y^2\Lambda(y)=y-\log(1+y)`$ increases for $`y\ge0`$. So $`Q_j`$ may be replaced by the smaller number $`Q=\min(Q_j,\delta_j)\le c^2`$, and $`g_j\ge\Lambda(\sqrt Q)\,Q\ge\Lambda(c)\,Q`$. $`\square`$

Now let $`S\subset T`$ be the set of the $`k`$ first columns, and let $`r=|T\setminus S|=N-l\ge1`$. A bar denotes the mean over the $`r`$ columns $`j\in T\setminus S`$. Put

```math
W_S=\sum_{j\in S}w_j,\qquad c_0=2(1-\log2),\qquad\gamma=\frac4{3\sqrt3} .
```

**Lemma 8.** Let $`\delta_j\le c^2`$ for all $`j\in T\setminus S`$, let $`0\lt L\le2\Lambda(c)`$, and put

```math
W^{\ast}=W_S+r\Big(\frac1m+\frac{L\,\bar\delta}{c_0}\Big).
```

Then there is a number $`\mathcal R\ge0`$ with

```math
\bar g\ \ge\ \frac L2\Big[\ \bar\delta-\overline{\Big(\delta_j+\frac1m\Big)^2}-\frac2l\Big(\bar\delta+\frac1m\Big)-\frac{4W^{\ast}}{l^2}-\frac{\mathcal R}r\ \Big],\qquad\text{(6.2)}
```

```math
p\,\mathcal R\ \le\ (1-p)\,\gamma\sqrt{\frac{8\,W^{\ast}\,r\bar\delta}l}+\sqrt{\frac{2\,\sigma\,\mathcal R}l}.\qquad\text{(6.3)}
```

*Proof.* *Step 1: smaller weights.* Let $`j\in T\setminus S`$, and write $`t=t^j`$, $`s=s^j`$, $`h=h_j`$. We claim that for every vector $`x`$ with $`0\le x_i\le t_i`$

```math
w_j+w_j^2\ \ge\ \|a_j\|^2+C[x]-\sum_iz_i^2x_i^2 .\qquad\text{(6.4)}
```

First let $`x_i=t_i`$ for the rows $`i`$ in a set $`\Gamma`$ and $`x_i=0`$ for all others. Put $`f=t-x`$ and $`\ell_i=(C_jx)_i/s_i`$. All entries of $`C_j`$ are nonnegative and its diagonal entries are $`s_i^2`$. So $`C_j[f]\ge\sum_{i\notin\Gamma}s_i^2t_i^2=\sum_{i\notin\Gamma}a_{ij}^2`$, and with (5.1)

```math
w_j=C_j[x]+2x^\top C_jf+C_j[f]\ \ge\ C[x]+2\mathcal B_j(t,x,x)-(h^\top x)^2+2x^\top C_jf+\sum_{i\notin\Gamma}a_{ij}^2 .
```

By Cauchy's inequality for the form $`\mathcal B_j(\mathbf e_i,\cdot,\cdot)`$ and the vectors $`x`$ and $`\mathbf 1`$ we have $`(C_jx)_i^2=\mathcal B_j(\mathbf e_i,\mathbf 1,x)^2\le s_i\,\mathcal B_j(\mathbf e_i,x,x)`$. Hence $`\mathcal B_j(t,x,x)\ge\sum_{i\in\Gamma}t_is_i\ell_i^2=\sum_{i\in\Gamma}a_{ij}\ell_i^2`$. Moreover $`0\le h^\top x\le h^\top t=w_j`$. So (6.4) follows if

```math
2\sum_{i\in\Gamma}a_{ij}\ell_i^2+2x^\top C_jf\ \ge\ \sum_{i\in\Gamma}\big(a_{ij}^2-z_i^2t_i^2\big).
```

To see this, note $`a_{ij}^2-z_i^2t_i^2=(s_i^2-z_i^2)t_i^2\le2s_ih_it_i^2=2a_{ij}t_ih_i`$ and $`t_ih_i=t_i(C_jt)_i=a_{ij}\ell_i+t_i(C_jf)_i`$ for $`i\in\Gamma`$. The right side is therefore at most $`2\sum_{i\in\Gamma}a_{ij}^2\ell_i+2\sum_{i\in\Gamma}a_{ij}t_i(C_jf)_i`$. In the first sum $`a_{ij}\le\ell_i`$, because $`(C_jx)_i\ge s_i^2t_i=s_ia_{ij}`$. In the second one $`a_{ij}\le1`$, and $`\sum_{i\in\Gamma}t_i(C_jf)_i=x^\top C_jf`$.

Now let $`x`$ be arbitrary with $`0\le x_i\le t_i`$. The right side of (6.4) is $`\|a_j\|^2+\sum_{i\ne i'}C_{ii'}x_ix_{i'}`$, which is linear in every single $`x_i`$. So it is the mean of its values at the random vectors that have the entries $`t_i`$ with probability $`x_i/t_i`$ and 0 otherwise, independently for all $`i`$. For each of these vectors (6.4) is proved.

*Step 2: the distance $`\delta_j`$ appears.* Apply Lemma 6 to $`x-\frac1l\mathbf 1`$. Since $`C\mathbf 1=z`$ and $`\sum z_i=l`$, we have $`C[x]=C[x-\frac1l\mathbf 1]+\frac2l\sum z_ix_i-\frac1l`$. So (6.4) gives

```math
w_j+w_j^2\ \ge\ \|a_j\|^2+\frac2l\sum_iz_i(1-z_i)x_i-\frac1{l^2}\sum_iz_i(1-z_i)-\sum_i\rho_i\Big(x_i-\frac1l\Big)^2 .
```

If $`z_ix_i`$ is replaced by $`a_{ij}`$, the first three terms on the right become

```math
\|a_j\|^2+\frac2l\sum_i(1-z_i)a_{ij}-\frac1{l^2}\sum_iz_i(1-z_i)=\|a_j\|^2-\frac2l\,a_j^\top z+\frac{\|z\|^2}{l^2}+\frac1l=\delta_j+\frac1l .
```

As $`Q_j=w_j-\frac1m`$ and $`\frac1l\ge\frac1m`$, we get

```math
Q_j\ \ge\ \delta_j-w_j^2-\frac2l\sum_i(1-z_i)(a_{ij}-z_ix_i)-\sum_i\rho_i\Big(x_i-\frac1l\Big)^2 .\qquad\text{(6.5)}
```

*Step 3: the choice of $`x`$.* For every row $`i`$ take a number $`0\le\theta_i\le1`$, the same for all $`j\in T\setminus S`$. Put $`x_i=t_i`$ if $`t_i\le\frac1l`$, and $`x_i=\frac1l+\theta_i(t_i-\frac1l)`$ otherwise. Let $`e_{ij}=(a_{ij}-\frac1lz_i)_+`$. Since $`z_it_i\le s_it_i=a_{ij}`$, we have $`z_i(t_i-\frac1l)_+\le e_{ij}`$. Hence

```math
a_{ij}-z_ix_i=h_it_i+z_i(t_i-x_i)\le h_it_i+(1-\theta_i)e_{ij},\qquad\Big(x_i-\frac1l\Big)^2\le\frac1{l^2}+\frac{\theta_i^2e_{ij}^2}{z_i^2} .
```

Insert this in (6.5) and use $`\sum_ih_it_i=w_j`$ and $`\sum_i\rho_i\le4W`$:

```math
Q_j\ \ge\ \delta_j-w_j^2-\frac2lw_j-\frac{4W}{l^2}-\sum_i\Big[\frac2l(1-z_i)(1-\theta_i)e_{ij}+\frac{\rho_i\theta_i^2e_{ij}^2}{z_i^2}\Big] .\qquad\text{(6.6)}
```

Therefore

```math
\min(Q_j,\delta_j)\ \ge\ \delta_j-\Big(\delta_j+\frac1m\Big)^2-\frac2l\Big(\delta_j+\frac1m\Big)-\frac{4W}{l^2}-\sum_i[\,\cdots]\qquad\text{(6.7)}
```

with the same square bracket. This is clear if $`Q_j\ge\delta_j`$, because everything that is subtracted is nonnegative. If $`Q_j\lt\delta_j`$, then $`w_j\lt\delta_j+\frac1m`$, and (6.7) follows from (6.6).

*Step 4: the price of the rows.* The sum of the square brackets of row $`i`$ over all $`j\in T\setminus S`$ is $`(1-\theta_i)P_i+\theta_i^2R_i`$ with

```math
P_i=\frac2l(1-z_i)\sum_{j\in T\setminus S}e_{ij},\qquad R_i=\frac{\rho_i}{z_i^2}\mathcal E_i,\qquad\mathcal E_i=\sum_{j\in T\setminus S}e_{ij}^2 .
```

Choose $`\theta_i`$ such that this price is smallest, and call the smallest value $`\pi_i`$. Then $`\pi_i\le P_i`$ and $`\pi_i\le\gamma\sqrt{P_iR_i}`$. The first bound is the choice $`\theta_i=0`$. For the second one let first $`P_i\le2R_i`$ and $`P_i\gt0`$, and put $`x=P_i/R_i\le2`$. The choice $`\theta_i=\frac x2`$ gives the price $`\sqrt{P_iR_i}\,\sqrt x\,(1-\frac x4)`$, and $`\sqrt x(1-\frac x4)`$ is largest at $`x=\frac43`$ with the value $`\gamma`$. If $`P_i\gt2R_i`$, the choice $`\theta_i=1`$ gives $`R_i\le\sqrt{P_iR_i/2}`$, and $`\frac1{\sqrt2}\lt\gamma`$.

Row $`i`$ of $`A`$ has the mass $`1-z_i`$ in the columns of $`T`$. So $`\sum_je_{ij}\le1-z_i`$ and $`P_i\le\frac2l(1-z_i)^2`$. This gives

```math
\frac{\pi_i}{1-z_i}\le\sqrt{\pi_i}\,\sqrt{\frac2l},\qquad\frac{z_i\,\pi_i}{1-z_i}\le\gamma\sqrt{\frac{2\rho_i\mathcal E_i}l} .
```

The identity $`\displaystyle\frac p{1-p}=\frac{z_i}{1-z_i}+\frac{p-z_i}{(1-p)(1-z_i)}`$ and two applications of Cauchy's inequality give

```math
\frac p{1-p}\sum_i\pi_i\ \le\ \gamma\sqrt{\frac2l\sum_i\rho_i\sum_i\mathcal E_i}+\frac1{1-p}\sqrt{\frac2l\ \sigma\sum_i\pi_i} .\qquad\text{(6.8)}
```

Here $`\sum_i\rho_i\le4W`$, and $`\sum_i\mathcal E_i\le\sum_{j\in T\setminus S}\delta_j=r\bar\delta`$.

*Step 5: two cases.* Let first $`\bar Q\ge L\bar\delta/c_0`$. By Lemma 7 $`\bar g\ge\frac{c_0}2\bar Q\ge\frac L2\bar\delta`$, and (6.2) and (6.3) hold with $`\mathcal R=0`$. Now let $`\bar Q\lt L\bar\delta/c_0`$. Then $`W=W_S+r(\bar Q+\frac1m)\le W^{\ast}`$. Put $`\mathcal R=\sum_i\pi_i`$. Then (6.3) follows from (6.8), and the mean of (6.7) over $`j\in T\setminus S`$ is at least the square bracket of (6.2). By Lemma 7 $`\bar g\ge\Lambda(c)\,\overline{\min(Q_j,\delta_j)}\ge\frac L2\,\overline{\min(Q_j,\delta_j)}`$. $`\square`$

**Lemma 9 (the first columns).** Put $`\omega=\sum_{j\in S}\|a_j\|^2`$. Then

```math
W_S\le k\qquad\text{and}\qquad W_S\ \le\ \frac{\omega+\sqrt{k\,\omega\,\sigma}}p .\qquad\text{(6.9)}
```

*Proof.* The first bound follows from $`w_j\le1`$. For $`j\in S`$ put $`\theta_{ij}=h_{ij}/s^j_i`$. Since $`0\le h_j=s^j-z\le s^j`$, we have $`0\le\theta_{ij}\le1`$. By fact 1 $`w_j=\sum_ih_{ij}t^j_i=\sum_ia_{ij}\theta_{ij}`$. As $`0\preceq C_j\preceq D_{s^j}`$,

```math
\sum_iz_i\theta_{ij}^2\ \le\ \sum_is^j_i\theta_{ij}^2=(C_jt^j)^\top D_{s^j}^{-1}C_jt^j\ \le\ C_j[t^j]=w_j .
```

Put $`\Theta_i=\sum_{j\in S}\theta_{ij}^2\le k`$ and $`\Theta=\sum_i\Theta_i`$. By Cauchy's inequality $`\sum_i(p-z_i)\Theta_i\le\sqrt{\sigma\sum_i\Theta_i^2}\le\sqrt{k\,\sigma\,\Theta}`$ and $`W_S=\sum_{j\in S}\sum_ia_{ij}\theta_{ij}\le\sqrt{\omega\,\Theta}`$. So

```math
p\,\Theta=\sum_iz_i\Theta_i+\sum_i(p-z_i)\Theta_i\ \le\ W_S+\sqrt{k\,\sigma\,\Theta}\ \le\ \sqrt{\omega\,\Theta}+\sqrt{k\,\sigma\,\Theta} .
```

Hence $`p\sqrt\Theta\le\sqrt\omega+\sqrt{k\sigma}`$, and $`W_S\le\sqrt\omega\,\sqrt\Theta`$ gives (6.9). $`\square`$

## 7. The average over the order of the columns

Let $`A`$ be positive with $`H\gt0`$, and let $`S,k,N,b,q,a,v_{\ast}`$ be as in section 4, with $`k\le n-2`$. Put the $`N`$ columns outside $`S`$ into a random order. For $`1\le l\lt N`$ let $`F`$ consist of the last $`l`$ of them and let $`j`$ be the one before. All columns outside $`F`$, the first ones included, form $`T`$. Put

```math
t=\frac lN,\qquad p=\frac ln=\frac{tN}n,\qquad a_+=a+\min\Big(a,\sqrt{\frac1l-\frac1n}\Big),\qquad y=\frac q{\kappa(a)}-\frac{kb}N ,
```

and let $`y\gt0`$. Let $`L`$ be a number with $`0\lt L\le2\Lambda(a_+)`$. It appears in two places below, and it has to be the same number there. Put

```math
\begin{aligned}
\Omega&=b+\frac k{nV},&\Phi&=\frac{n^2}{N^2}\Big(kb+\frac{1-t}t\,y\Big),&\mathcal K&=\min\Big(\frac kV,\ \frac\Omega p+\sqrt{k\,\Omega\,\Phi}\Big),\\
\mathcal W&=\mathcal K+(1-t)\Big(\frac1{tV}+\frac{L\,y}{c_0}\Big),&\zeta&=\gamma\,\frac{1-p}p\sqrt{\frac{8(1-t)\,\mathcal W\,y}l},&\mathcal M&=\frac14\Big(\sqrt{\frac{2\Phi}l}+\sqrt{\frac{2\Phi}l+4\zeta}\ \Big)^2 .
\end{aligned}\qquad\text{(7.1)}
```

**Lemma 10.** The mean gain of this step satisfies

```math
N\,E\,g_j\ \ge\ H\,L\,\max\big(0,\ y-\mathcal D\big),\qquad\text{(7.2)}
```

```math
\mathcal D=\frac2l\Big(\frac1{tV}+y\Big)+\Big(a_+^2+\frac2l\Big)y+\frac1{t^2N}\Big(\frac1V+4\,\mathcal W\Big)+\frac{\mathcal M}{1-t} .\qquad\text{(7.3)}
```

*Proof.* *Step 1: the means over the order.* Put $`X=\big\|\sum_{j'\notin S}b_{j'}\big\|^2`$. All vectors $`b_{j'}`$ together have the sum 0, so $`X=\big\|\sum_{j'\in S}b_{j'}\big\|^2\le k\sum_{j'\in S}v_{j'}\le kbV`$. Let $`\bar b`$ be the mean of the $`b_{j'}`$, $`j'\notin S`$, and $`V_0=\sum_{j'\notin S}\|b_{j'}-\bar b\|^2=v_{\ast}-\frac XN`$. Put

```math
\xi=\Big(1+\frac1l\Big)\frac N{N-1}\cdot\frac{V_0}V .
```

Given $`F`$, the column $`j`$ is uniformly distributed over the $`r=N-l`$ columns of $`T\setminus S`$. The vectors $`b_{j'}-\bar b`$, $`j'\notin S`$, have the sum 0. For two different columns drawn at random the mean of their inner product is $`-\frac{V_0}{N(N-1)}`$. Since $`a_j-\frac1lz=(b_j-\bar b)-\frac1l\sum_{j'\in F}(b_{j'}-\bar b)`$ and $`z-p\mathbf 1=l\,\bar b+\sum_{j'\in F}(b_{j'}-\bar b)`$, we get

```math
E\,\bar\delta=E\,\delta_j=\frac{V_0}N\Big[1+\frac2{N-1}+\frac{N-l}{l(N-1)}\Big]=\frac{\xi V}N,
```

```math
E\sigma=t^2X+\frac{l(N-l)V_0}{N(N-1)}=t^2X+(1-t)\frac{l^2}{N(l+1)}\,\xi V\ \le\ t^2V\Big(kb+\frac{1-t}t\,\xi\Big)=p^2\,V\,\Phi(\xi) .
```

Here $`\Phi(\xi)`$ is the number $`\Phi`$ of (7.1) with $`\xi`$ in place of $`y`$. In the same way we write $`\mathcal K(\xi)`$, $`\mathcal W(\xi)`$, $`\zeta(\xi)`$, $`\mathcal M(\xi)`$ and $`\mathcal D(\xi)`$. By (4.2)

```math
\xi\ \ge\ \frac{V_0}V=\frac{v_{\ast}}V-\frac X{NV}\ \ge\ \frac q{\kappa(a)}-\frac{kb}N=y .\qquad\text{(7.4)}
```

Every $`\delta_j`$ is at most $`a_+^2`$. Indeed $`\sqrt{\delta_j}\le\|b_j\|+\|\frac1l\sum_{j'\in F}b_{j'}\|`$ with $`\|b_j\|\le a`$. The last norm is at most $`a`$ as well. Its square is $`\frac{\|z\|^2}{l^2}-\frac1n\le\frac1l-\frac1n`$, because $`z_i\le1`$ and $`\sum z_i=l`$.

*Step 2: the bound with $`\xi`$ in place of $`y`$.* We take the mean of (6.2) over $`F`$, with $`c=a_+`$, and multiply by $`N`$. Note $`\frac Nm\le\frac Nl=\frac1t`$ and $`\frac rN=1-t`$.

* Since $`\delta_j^2\le a_+^2\delta_j`$, the mean of $`(\delta_j+\frac1m)^2`$ times $`N`$ is at most $`(a_+^2+\frac2l)\,\xi V+\frac1{t^2N}`$.
* The mean of $`\frac2l(\bar\delta+\frac1m)`$ times $`N`$ is at most $`\frac2l(\xi V+\frac1t)`$.
* In Lemma 9 $`\omega=\sum_{j\in S}v_j+\frac kn\le V\Omega`$ and $`E\sqrt\sigma\le\sqrt{E\sigma}\le p\sqrt{V\Phi(\xi)}`$. So $`E\,W_S\le V\mathcal K(\xi)`$, and $`E\,W^{\ast}\le V\mathcal W(\xi)`$.
* For $`x=E\mathcal R/V`$ take the mean of (6.3). By Cauchy's inequality $`E\sqrt{W^{\ast}\,r\bar\delta}\le\sqrt{E\,W^{\ast}\cdot rE\,\bar\delta}\le V\sqrt{(1-t)\,\mathcal W(\xi)\,\xi}`$ and $`E\sqrt{\sigma\mathcal R}\le\sqrt{E\sigma\cdot E\mathcal R}\le pV\sqrt{\Phi(\xi)\,x}`$. After division by $`pV`$ this is $`x\le\zeta(\xi)+\sqrt{2\Phi(\xi)/l}\,\sqrt x`$. Hence $`x\le\mathcal M(\xi)`$. The mean of $`\frac{\mathcal R}r`$ times $`N`$ is $`\frac{xV}{1-t}`$.

Together $`N\,E\,g_j\ge\frac{LV}2\big(\xi-\mathcal D(\xi)\big)=HL\big(\xi-\mathcal D(\xi)\big)`$.

*Step 3: from $`\xi`$ to $`y`$.* For $`x\gt0`$ the quotient $`\mathcal D(x)/x`$ does not rise with $`x`$. This is clear for the terms of $`\mathcal D(x)`$ of the form $`c_1+c_2x`$ with $`c_1,c_2\ge0`$. In particular $`\Phi(x)/x`$ does not rise, hence neither does $`\sqrt{\Phi(x)}/x`$. So $`\mathcal K(x)/x`$ and $`\mathcal W(x)/x`$ do not rise, nor does $`\zeta(x)/x`$, which is a constant times $`\sqrt{\mathcal W(x)/x}`$. Finally

```math
\frac{\mathcal M(x)}x=\frac14\Big(\sqrt{\frac{2\Phi(x)}{lx}}+\sqrt{\frac{2\Phi(x)}{lx}+\frac{4\zeta(x)}x}\ \Big)^2 .
```

Now let $`y-\mathcal D(y)\gt0`$. By (7.4) $`\xi-\mathcal D(\xi)=\xi\big(1-\frac{\mathcal D(\xi)}\xi\big)\ge\xi\big(1-\frac{\mathcal D(y)}y\big)\ge y-\mathcal D(y)`$. With $`g_j\ge0`$ from Lemma 7 this proves (7.2). $`\square`$

## 8. All steps together

**The sum of the gains.** For $`l=N`$ the matrix $`A^F`$ is the one of Lemma 5. For $`l=1`$ nothing is averaged any more, and $`A^F=A`$. So $`G(A)`$ is the score in Lemma 5 plus the gains for $`l=N-1,\dots,1`$, for every order of the columns. Take the mean over all orders and use Proposition 4. With $`\mathcal G_l=N\,E\,g_j/H\ge0`$

```math
\frac{\log P(A)}H\ \ge\ \frac{G(A)}H\ \ge\ b-\frac{k^2}{4nNH}+\frac1N\sum_{l=1}^{N-1}\mathcal G_l .\qquad\text{(8.1)}
```

From now on the columns are sorted such that $`H_1\ge H_2\ge\cdots\ge H_n`$, and the first $`k`$ of them form $`S`$. Put $`\epsilon_j=H_j/H`$ and $`b_k=\epsilon_1+\dots+\epsilon_k`$. This is the share $`b`$ for the number $`k`$. By (2.2) every column outside $`S`$ has $`v_j\le2H\epsilon_{k+1}`$.

**One bound for many matrices.** Fix an order $`n_0`$, a number $`k\le n_0-2`$, and numbers $`0\lt H_-\le H_+`$, $`0\le b_-\le b_+\le1`$, $`e\gt0`$ and $`\nu\ge3`$. We define a number $`R`$. Take $`n=n_0`$, $`N=n_0-k`$, and

```math
V=2H_-,\qquad a=\sqrt{2H_+e},\qquad y=\frac{1-b_-}{\kappa(a)}-\frac{k\,b_+}N,\qquad b=b_+\ \text{in}\ \Omega\ \text{and}\ \Phi,
```

```math
L=\lambda(a_+),\qquad\lambda(x)=\sum_{i=0}^9\frac{2(-x)^i}{i+2}.\qquad\text{(8.2)}
```

For $`0\le x\le1`$ the terms of the series $`2\Lambda(x)=\sum_{i\ge0}\frac{2(-x)^i}{i+2}`$ alternate and decrease. It is cut after a negative term, so $`0\lt\lambda(x)\le2\Lambda(x)`$. Divide $`[0,1)`$ into $`\nu`$ equal cells $`[t_0,t_1)`$. Let $`f`$ be the step function that is 0 on the first and on the last cell, and on every other cell has the value $`L\max(0,y-\mathcal D)`$, where in (7.1) and (7.3) $`t=t_0`$ is taken everywhere except in the last term of (7.3), which is $`\mathcal M/(1-t_1)`$. If $`u\ge1`$ or $`y\le0`$, put $`f=0`$ everywhere, and put $`f=0`$ on every cell with $`a_+\ge1`$. Let $`f^\uparrow`$ be the sum of all upward jumps of $`f`$. Then

```math
R=b_-+\int_0^1f(t)\,dt-\frac{f^\uparrow}N-\frac{k^2}{4n_0NH_-} .\qquad\text{(8.3)}
```

**Lemma 11.** Let $`n\ge n_0`$, and let $`A`$ be positive of order $`n`$ with $`H_-\le H(A)\le H_+`$, $`b_-\le b_k\le b_+`$ and $`\epsilon_{k+1}\le e`$. Then $`\log P(A)\ge R\,H(A)`$.

*Proof.* Let $`1\le l\lt n-k`$ and $`t=\frac l{n-k}`$. We claim

```math
\mathcal G_l\ \ge\ f(t)-(b_k-b_-) .\qquad\text{(8.4)}
```

Let $`t`$ lie in the cell $`[t_0,t_1)`$, and let $`f(t)\gt0`$, since otherwise there is nothing to prove. Compare the numbers for $`A`$, $`n`$ and $`t`$ in Lemma 10 with those in the definition of $`f`$. Every term of $`\mathcal D`$ is built from the following numbers and does not fall if one of them rises: $`\frac1V`$, $`b`$, $`y`$, $`a`$, $`k`$ and

```math
\frac nN,\quad\frac1N,\quad\frac1n,\quad\frac1l=\frac1{tN},\quad\frac1t,\quad1-t,\quad\frac1p=\frac n{tN},\quad\frac1l-\frac1n=\frac{1-p}l,\quad\frac{1-p}p,\quad\frac1{1-t} .
```

At fixed $`k`$ and $`t`$ none of them rises with $`n`$. For $`\frac1l-\frac1n=\frac1{tN}-\frac1n`$ this holds because $`tN^2\le n^2`$. None of them rises with $`t`$ either, except the last one, which is taken at $`t_1`$. In $`\Phi`$ also $`\frac{1-t}t`$ falls. The number $`\kappa(a)`$ falls with $`n`$ and rises with $`a`$. So the numbers in the definition of $`f`$ are the unfavourable ones, and $`L=\lambda(a_+)`$ with the larger $`a_+`$ of that definition is allowed for $`A`$ in Lemma 10.

Only $`y`$ needs care. Let $`y_0`$ and $`\kappa_0`$ be the numbers $`y`$ and $`\kappa(a)`$ in the definition of $`f`$. For $`A`$ the number $`y`$ is at least $`y_1=y_0-\frac{b_k-b_-}{\kappa_0}`$, and by step 3 of the proof of Lemma 10 every positive number below $`\xi`$ may be used in place of $`y`$. If $`y_1\le0`$, then $`f(t)\le y_0\le b_k-b_-`$, and (8.4) holds. Otherwise use $`y_1`$. As $`\mathcal D`$ does not fall when $`y`$ rises, its value for $`y_1`$ is at most the one in the definition of $`f`$. So $`\mathcal G_l\ge L(y_1-\mathcal D)\ge f(t)-\frac L{\kappa_0}(b_k-b_-)`$, and $`L\le1\le\kappa_0`$. This proves (8.4).

Now we compare the sum with the integral. Let $`N=n-k`$. On $`[\frac lN,\frac{l+1}N)`$ the function $`f`$ is at most $`f(\frac lN)`$ plus the sum of its upward jumps inside this interval. Add this up for $`l=0,\dots,N-1`$. Since $`f(0)=0`$,

```math
\int_0^1f\,dt\ \le\ \frac1N\sum_{l=1}^{N-1}f\Big(\frac lN\Big)+\frac{f^\uparrow}N .
```

Insert (8.4) and this in (8.1). The terms $`b_k-b_-`$ cost at most $`b_k-b_-`$ in total, and the first term $`b_k`$ of (8.1) pays for them. The terms $`\frac{f^\uparrow}N`$ and $`\frac{k^2}{4nNH}`$ are largest for $`n=n_0`$ and $`H=H_-`$. $`\square`$

**Rounding.** The proof uses of $`L`$ only that $`0\lt L\le\lambda(a_+)`$ and that it is the same number in all places, and of $`y`$ only that it is a positive number that is at most the one in (8.2). So a program may first round these two numbers down and then use the rounded ones everywhere. It may also replace $`f`$ by a smaller nonnegative step function, if $`f^\uparrow`$ is computed for the smaller one.

**The number of first columns.** We write $`R(k;b_-,b_+,e)`$ for the number (8.3), when $`n_0,H_-,H_+`$ and $`\nu`$ are fixed.

**Lemma 12.** Let $`\vartheta\gt0`$ and $`0=\tau_0\le\tau_1\le\dots\le\tau_K`$ with $`K\le n_0-2`$. Suppose that for every $`k=0,\dots,K`$ every number $`x`$ with

```math
\tau_k\le x\lt\vartheta+\frac{k^2}{4n_0(n_0-k)H_-}\qquad\text{and}\qquad x\lt\tau_{k+1}\ \text{if}\ k\lt K,\qquad x=0\ \text{if}\ k=0
```

lies in an interval $`[b_-,b_+]`$ with $`R(k;b_-,b_+,e)\ge\vartheta`$, where $`e`$ is the smallest of the three numbers $`\tau_{k+1}-b_-`$ (only for $`k\lt K`$), $`b_+/k`$ (only for $`k\ge1`$) and $`1-b_-`$. Then $`\log P(A)\ge\vartheta H(A)`$ for every $`n\ge n_0`$ and every positive $`A`$ of order $`n`$ with $`H_-\le H(A)\le H_+`$.

*Proof.* Suppose that $`\log P(A)\lt\vartheta H(A)`$ for such a matrix. We show $`b_k\ge\tau_k`$ for $`k=0,\dots,K`$ by induction. This is true for $`k=0`$. Let it be true for some $`k`$. By (8.1) and $`\mathcal G_l\ge0`$ we have $`b_k\lt\vartheta+\frac{k^2}{4n_0(n_0-k)H_-}`$. If $`k\lt K`$ and $`b_k\ge\tau_{k+1}`$, then $`b_{k+1}\ge b_k\ge\tau_{k+1}`$. Otherwise $`x=b_k`$ lies in one of the intervals $`[b_-,b_+]`$. If $`\epsilon_{k+1}\le e`$, Lemma 11 gives $`\log P(A)\ge\vartheta H(A)`$, a contradiction. So $`\epsilon_{k+1}\gt e`$. But $`\epsilon_{k+1}\le1-b_k\le1-b_-`$, and since the $`\epsilon_j`$ are sorted, $`\epsilon_{k+1}\le b_k/k\le b_+/k`$. So $`k\lt K`$ and $`e=\tau_{k+1}-b_-`$, and $`b_{k+1}=b_k+\epsilon_{k+1}\gt b_-+e=\tau_{k+1}`$. For $`k=K`$ this argument gives a contradiction. $`\square`$

## 9. The numbers

It remains to choose the numbers in Lemma 12 for $`n_0=10400`$. The interval (3.1) is divided into 76 intervals $`[H_-,H_+]`$, which are cut at $`.225`$, $`.25`$ and $`.275`$. By (2.2) the first three lines of Proposition 3 may be used for $`H\le.225`$, $`.25`$ and $`.275`$. For every interval $`\vartheta`$ is the number needed in Proposition 3 plus $`.0005`$. The numbers $`\tau_k`$ and $`\nu`$ are in the file [thresholds.txt](programs/large/thresholds.txt). They were found by a search in floating point. It does not matter how, because the program checks every condition of Lemma 12.

For $`k=0`$ only $`b_-=b_+=0`$ has to be checked. For $`k\ge1`$ the program divides the range of $`x`$ into intervals $`[b_-,b_+]`$ and halves each of them until $`R\ge\vartheta`$. For all 76 intervals of $`H`$ and all $`k`$ this succeeds, with 18,827 numbers $`R`$ in total ([all intervals](verification/large/levels.txt)):

| $`H`$ | intervals | needed | $`\vartheta`$ | largest $`k`$ | cells $`\nu`$ | numbers $`R`$ |
|---|---:|---|---|---:|---:|---:|
| .2040 to .2250 | 3 | .599 | .5995 | 3 | 256 | 197 |
| .2250 to .2500 | 3 | .607 | .6075 | 3 | 256 | 165 |
| .2500 to .2750 | 3 | .615 | .6155 | 4 | 256 | 215 |
| .2750 to .5024 | 16 | .6221 | .6226 | 6 | 256 | 1,691 |
| .5024 to .7734 | 11 | .6221 | .6226 | 10 | 256 | 1,562 |
| .7734 to 1.0177 | 7 | .6221 | .6226 | 15 | 256 | 1,301 |
| 1.0177 to 1.1008 | 2 | .6221 | .6226 | 24 | 256 | 416 |
| 1.1008 to 1.2382 | 3 | .6221 | .6226 | 58 | 256 | 928 |
| 1.2382 to 1.3140 | 3 | .6221 | .6226 | 64 | 384 | 1,023 |
| 1.3140 to 1.4060 | 8 | .6221 | .6226 | 72 | 512 to 1024 | 2,942 |
| 1.4060 to 1.4301 | 5 | .6221 | .6226 | 97 | 1024 to 1536 | 2,340 |
| 1.4301 to 1.4550 | 12 | .6221 | .6226 | 99 | 1536 to 3072 | 6,047 |

So $`\log P(A)`$ is larger than what Proposition 3 needs for all positive $`A`$ in the range (3.1) and every $`n\ge10400`$. With the reduction in section 3, Theorem 1 follows. $`\blacksquare`$

The upper end of $`H`$ decides the limit. There the first program uses up to 99 first columns, and for $`H\le.275`$ at most 4.

## 10. What is computed, and with which rounding

* **Section 9.** The program [levels.py](programs/large/levels.py) computes with whole numbers, a number $`x`$ being stored as an integer close to $`10^{12}x`$, and every step is rounded in the safe direction. It uses no floating point numbers. In the second program [levels_second.py](programs/large/levels_second.py) the calculation of $`R`$ was written by another agent from the formulas, before it had seen the first program. This program computes in double precision, and after every operation the result is moved one step in the safe direction. It uses other intervals of $`H`$ and other cells, and it finds its own numbers $`\tau_k`$. Its $`\vartheta`$ is the needed number plus $`.0003`$. It checks 153 intervals of $`H`$ with 54,873 numbers $`R`$, and all conditions of Lemma 12 hold there too.
* **Proposition 1.** The certificates for the orders 2 to 8 are exact: integer matrices whose positive definiteness is checked by exact elimination, with exact bounds for the remainders. The bound for the orders from 9 on is computed in integers and fractions.
* **Proposition 2.** The upper bound for the generating function of the subpermanents comes from an exact certificate with 34 pieces. The one-variable comparisons that follow are sums in double precision with a safety margin, carried out by two independent programs. The first covers $`H\ge1.4513`$, the second $`H\ge1.4532`$. For small $`t`$ Propositions 2 and 3 use the convexity of $`t\mapsto\mathrm{per}(J+t(A-J))`$ near $`J`$, which rests on [one more exact certificate](part5_near_J.md#57-convexity-close-to-j).
* **Proposition 3.** The first three lines are exact comparisons of fractions. The number .6221 rests on sums in double precision with a safety margin, evaluated on cells that cover $`.2\le H\le1.71`$, by two independent programs. Above $`H=.45`$ both use the exact certificate named under Proposition 2.
* Proposition 4 and Lemmas 5 to 12 are proved without a computer.

The proof uses these published theorems: Birkhoff's theorem; the van der Waerden bound (Egorychev, Falikman); Gurvits' capacity bound and the preservation of real stability; the square Bethe bound (Schrijver, Gurvits); Banach's theorem on symmetric multilinear forms; the permanent inequality of Carlen, Lieb and Loss; the theorem of Heilmann and Lieb (only for $`H\ge5.15`$); negative association of occupation numbers (Joag-Dev and Proschan, Dubhashi and Ranjan). Two coefficient lemmas of Lavi enter Propositions 2 and 3.

## 11. Files

| Content | Page | Programs |
|---|---|---|
| Proposition 1 | [Part 5](part5_near_J.md) | [near](programs/near) |
| Proposition 2 | [Part 4](part4_far_from_J.md) | [far](programs/far) |
| Proposition 3 | [Which lower bound is enough](proofs/enough.md) | [from_1000.py](programs/enough/from_1000.py), [from_1000_second.py](programs/enough/from_1000_second.py) |
| Proposition 4 and step 1 for Lemma 5 | [The entropy score](proofs/score.md) | none |
| The bounds in Lemma 5 | [Random partial matchings](proofs/matching.md), [a few rows or columns](proofs/few_lines.md) | none |
| The facts of section 5 | [A common lower bound for the backward steps](proofs/common_curvature.md) | none |
| Lemma 7, first step | [The backward step](proofs/reverse_step.md) | none |
| Section 9 | this page | [levels.py](programs/large/levels.py), [thresholds.txt](programs/large/thresholds.txt), [levels_second.py](programs/large/levels_second.py), [output](verification/large) |
