# Part 6. Every order from 4,300 up

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

## 1. Statement

Let $`J`$ be the $`n\times n`$ matrix with all entries $`1/n`$, and let $`A`$ be doubly stochastic of order $`n`$. As in the [introduction](part0_intro.md), (LW) is the inequality

```math
\mathrm{per}\big((1-t)J+tA\big)\le(1-t)\mathrm{per}\,J+t\,\mathrm{per}\,A\qquad(0\le t\le\tfrac12)\qquad\text{(LW)}
```

**Theorem 1.** (LW) holds for every $`n\ge4300`$, every doubly stochastic $`A`$ of order $`n`$ and every $`0\le t\le\frac12`$.

There is no condition on the entries, and zeros are allowed. The proof is computer-assisted. Section 10 says which parts are computed and with which rounding. For general matrices of the orders from 12 up to 4,299 the inequality remains open.

**Plan.** Matrices close to $`J`$ and matrices far from $`J`$ are covered by Propositions 1 and 2. In between it is enough to prove $`\log(\mathrm{per}\,A/\mathrm{per}\,J)\ge .6221\,H(A)`$, where $`H`$ is a relative entropy defined below (Proposition 3). The left side is at least the *score* $`G(A)`$, which is computed from the random permutation with the largest entropy whose probabilities are $`A`$.

Sort the columns by their share of $`H`$, the largest share first. Keep the first $`k`$ columns and replace all others by their average. For this matrix the score is at least the share of the first columns, up to a small error (section 4). Now undo the averaging one column after the other, in random order. The score never falls. Section 5 describes the rows that are not used yet. Section 6 bounds the gain of one step. Every row has a price there, and the bound is good if these prices are small (Lemmas 6 and P). Then section 7 averages the gain over the random order. The errors are small unless the number of the columns that are still averaged is a small part of $`n`$. So only the last steps are lost.

The number $`k`$ is chosen after looking at the matrix. If the bound with $`k`$ first columns is too small, then the next column must have a large share, and we try $`k+1`$. For $`n\ge4300`$ one of these numbers works for every matrix (sections 8 and 9).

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

Since the diagonal entries of $`C`$ are $`z_i^2`$, the number $`C[x]-\sum_iz_i^2x_i^2`$ is the part of $`C[x]`$ outside the diagonal. The next lemma says that it is nonnegative up to a correction on the diagonal with a small sum. Put

```math
d_{ij}=t^j_i\,h_{ij}\ge0 ,\qquad\text{so}\quad\sum_id_{ij}=w_j .
```

Letters in Fraktur, like $`\mathfrak c`$ and $`\mathfrak w`$, stand for constants that may be chosen freely within the stated limits. Every choice gives a valid bound.

**Lemma 6.** Let $`T_0\subset T`$, and let $`\mathfrak c\ge0`$ and $`0\lt\mathfrak w\lt1`$ be numbers with $`\mathfrak c\mathfrak w\lt1`$ and $`w_j\le\mathfrak w^2`$ for all $`j\in T_0`$. Put

```math
\Psi(x)=\frac1{1+\mathfrak c}+2x+(\mathfrak c-2)x^2+\frac{\mathfrak w\,\big(1+(\mathfrak c-1)x\big)^2}{1-\mathfrak c\mathfrak w},\qquad Z=2\sum_{j\in T\setminus T_0}w_j+\sum_{j\in T_0}\sum_id_{ij}\,\Psi(z_i) .
```

Then there are numbers $`\rho_1,\dots,\rho_n\ge0`$, which depend only on $`A,T,T_0,\mathfrak c,\mathfrak w`$, with $`\sum_i\rho_i\le Z`$ and

```math
C[x]\ \ge\ \sum_iz_i^2x_i^2-\sum_i\rho_ix_i^2\qquad\text{for all }x\in\mathbb R^n .\qquad\text{(5.2)}
```

If $`T_0`$ is empty, then $`Z=2W`$. We call $`Z`$ the *budget*.

*Proof.* *Step 1: an exact formula for one vector $`x`$.* Let $`\mathbf A`$ be the matrix with the columns $`a_j`$, $`j\in T`$. Put $`y=D_z^{-1}Cx`$, $`\zeta=D_zx`$ and $`\eta_j=h_j^\top x`$. Let $`d_j`$ be the vector with the entries $`d_{ij}`$, and $`F_j(x)`$ the vector with the entries $`t^j_i\,\mathcal B_j(t^j,x,\mathbf e_i)`$.

For every vector $`g`$ we have $`M_jD_{s^j}^{-1}g=D_{t^j}g-(g^\top t^j)\,a_j`$. For $`g=C_jx`$ the last bracket is $`\eta_j`$, since $`C_jt^j=h_j`$. By (5.1) $`C_jx=D_zy+2\mathcal B_j(t^j,x,\cdot)-\eta_jh_j`$. Finally $`D_{t^j}D_z=D_{t^j}(D_{s^j}-D_{h_j})=D_{a_j}-D_{d_j}`$. Together

```math
D_{t^j}C_jx=D_{a_j}y+E_j,\qquad E_j=2F_j(x)-D_{d_j}(y+\eta_j\mathbf 1).\qquad\text{(5.3)}
```

Put $`E=\sum_{j\in T}E_j`$. Fact 4 applied to $`x`$ says $`\zeta=D_zy+\sum_j(D_{a_j}y+E_j-\eta_ja_j)`$. Since $`z+\sum_{j\in T}a_j=\mathbf 1`$, this is $`\zeta=y+E-\mathbf A\eta`$. The sum of all entries in (5.3) gives $`\eta_j=a_j^\top y+\mathbf 1^\top E_j`$. Put $`\mu=\mathbf A\eta-\zeta`$. As $`C[x]=\zeta^\top y=\|\zeta\|^2+\zeta^\top(\mathbf A\eta-E)`$ and $`a_j^\top\zeta=\eta_j-\mathbf 1^\top E_j+a_j^\top(E-\mathbf A\eta)`$, we get

```math
C[x]-\|\zeta\|^2=\|\eta\|^2-\|\mathbf A\eta\|^2+\sum_{j\in T}E_j^\top(\mu-\eta_j\mathbf 1) .\qquad\text{(5.4)}
```

*Step 2: several vectors at once.* Let $`x^1,\dots,x^m\in\mathbb R^n`$ be vectors with $`\sum_c(x^c_i)^2\le1`$ for every $`i`$. We claim

```math
\sum_{c=1}^m\Big(C[x^c]-\sum_iz_i^2(x^c_i)^2\Big)\ \ge\ -Z .\qquad\text{(5.5)}
```

Write $`y^c,\eta^c,\mu^c`$ for the vectors of step 1 that belong to $`x^c`$, and collect the $`i`$-th entries in vectors of $`\mathbb R^m`$: $`\vec x_i=(x^c_i)_c`$, $`\vec y_i=(y^c_i)_c`$, $`\vec\mu_i=(\mu^c_i)_c`$, and $`\vec\eta_j=(\eta^c_j)_c`$. By assumption $`|\vec x_i|\le1`$. The vector $`\vec\eta_j=\sum_ih_{ij}\vec x_i`$ is a weighted mean of the $`\vec x_i`$, so $`|\vec\eta_j|\le1`$. Put

```math
\varphi_i=1-z_i=\sum_{j\in T}a_{ij},\qquad\vec\alpha_i=\sum_{j\in T}a_{ij}\vec\eta_j,\qquad\vec r_{ij}=\vec\mu_i-\vec\eta_j,\qquad\Delta_j=\sum_id_{ij}|\vec r_{ij}|^2 .
```

Then $`0\lt\varphi_i\lt1`$ and $`\vec\mu_i=\vec\alpha_i-z_i\vec x_i`$.

*The terms of the sum in (5.4).* Fix $`j\in T`$. By (5.3) and $`\vec y_i+\vec\eta_j=\vec y_i+\vec\mu_i-\vec r_{ij}`$ the sum over $`c`$ of the $`j`$-th terms $`E_j^\top(\mu-\eta_j\mathbf 1)`$ is

```math
2\sum_{i,c}x^c_i\,\mathcal B_j(\mathbf e_i,\,t^j,\,D_{t^j}r^c)\;-\;\sum_id_{ij}\,\vec r_{ij}\cdot(\vec y_i+\vec\mu_i)\;+\;\Delta_j ,\qquad\text{(5.6)}
```

where $`r^c`$ is the vector with the entries $`\mu^c_i-\eta^c_j`$. For the first term we use that $`\mathcal B_j(\mathbf e_i,\cdot,\cdot)`$ is a positive semidefinite form. By Cauchy's inequality for the sum of these forms over $`i`$ and $`c`$ its absolute value is at most twice the square root of

```math
\Big(\sum_i|\vec x_i|^2\,\mathcal B_j(\mathbf e_i,t^j,t^j)\Big)\Big(\sum_c\sum_i\mathcal B_j(\mathbf e_i,D_{t^j}r^c,D_{t^j}r^c)\Big) .
```

The first bracket is at most $`\mathcal B_j(\mathbf 1,t^j,t^j)=C_j[t^j]=w_j`$. The second one is $`\sum_cC_j[D_{t^j}r^c]`$. Since $`C_j`$ has nonnegative entries and $`2\,\vec r_{ij}\cdot\vec r_{i'j}\le|\vec r_{ij}|^2+|\vec r_{i'j}|^2`$, it is at most $`\sum_i|\vec r_{ij}|^2\,t^j_i\,(C_jt^j)_i=\Delta_j`$. So the first term of (5.6) is at least $`-2\sqrt{w_j\Delta_j}`$, and (5.6) is at least

```math
-2\sqrt{w_j\Delta_j}+\Delta_j-\sum_id_{ij}\,\vec r_{ij}\cdot(\vec y_i+\vec\mu_i) .\qquad\text{(5.7)}
```

*The length of $`\vec y_i+\vec\mu_i`$.* By fact 2 the matrix $`C`$ has nonnegative entries, the row sums $`z_i`$ and the diagonal entries $`z_i^2`$. So $`\vec y_i=\frac1{z_i}\sum_{i'}C_{ii'}\vec x_{i'}=z_i\vec x_i+\frac1{z_i}\sum_{i'\ne i}C_{ii'}\vec x_{i'}`$. In the sum with $`\vec\mu_i=\vec\alpha_i-z_i\vec x_i`$ the vector $`z_i\vec x_i`$ cancels:

```math
\vec y_i+\vec\mu_i=\frac1{z_i}\sum_{i'\ne i}C_{ii'}\vec x_{i'}+\sum_{j\in T}a_{ij}\vec\eta_j .
```

In both sums the weights are nonnegative. They add up to $`\frac{z_i-z_i^2}{z_i}=\varphi_i`$ in the first sum and to $`\varphi_i`$ in the second one. Hence

```math
|\vec y_i+\vec\mu_i|\le2\varphi_i .\qquad\text{(5.8)}
```

*The first difference in (5.4).* Summed over $`c`$ it is $`\sum_{j\in T}|\vec\eta_j|^2-\sum_i|\vec\alpha_i|^2`$. We have $`\sum_ia_{ij}=1`$ for every $`j`$ and $`\sum_{j\in T}a_{ij}=1-z_i`$ for every $`i`$. If we multiply out $`|\vec\eta_j-\vec\alpha_i|^2`$, we get

```math
\sum_{j\in T}|\vec\eta_j|^2-\sum_i|\vec\alpha_i|^2=\sum_i\sum_{j\in T}a_{ij}|\vec\eta_j-\vec\alpha_i|^2+\sum_iz_i|\vec\alpha_i|^2 .
```

The last sum is nonnegative. Since $`\vec\alpha_i-\vec\eta_j=\vec r_{ij}+z_i\vec x_i`$, we have $`|\vec\eta_j-\vec\alpha_i|\ge(|\vec r_{ij}|-z_i)_+`$. Therefore

```math
\sum_{j\in T}|\vec\eta_j|^2-\sum_i|\vec\alpha_i|^2\ \ge\ \sum_i\sum_{j\in T}a_{ij}\,(|\vec r_{ij}|-z_i)_+^2 .\qquad\text{(5.9)}
```

*The sum.* Write $`R_{ij}=|\vec r_{ij}|`$. By (5.4), (5.7), (5.8) and (5.9) the left side of (5.5) is at least $`-\sum_{j\in T}K_j`$ with

```math
K_j=2\sqrt{w_j\Delta_j}-\Delta_j+\sum_i\Big[2(1-z_i)\,d_{ij}R_{ij}-a_{ij}(R_{ij}-z_i)_+^2\Big],\qquad w_j=\sum_id_{ij},\quad\Delta_j=\sum_id_{ij}R_{ij}^2 .\qquad\text{(5.10)}
```

So (5.5) follows if $`K_j\le2w_j`$ for every $`j\in T`$, and $`K_j\le\sum_id_{ij}\Psi(z_i)`$ for $`j\in T_0`$.

*Every column.* We have $`2\sqrt{w_j\Delta_j}-\Delta_j\le w_j`$. The number $`s^j_i`$ is a probability, so $`0\lt z_i\le s^j_i\le1`$, and by fact 1

```math
d_{ij}=t^j_ih_{ij}=t^j_i(s^j_i-z_i)=a_{ij}\Big(1-\frac{z_i}{s^j_i}\Big)\le\varphi_i\,a_{ij} .
```

So the square bracket in (5.10) is at most $`d_{ij}\,\psi(\varphi_i,R_{ij})`$ with $`\psi(\varphi,R)=2\varphi R-\frac1\varphi(R-1+\varphi)_+^2`$. We show $`\psi(\varphi,R)\le1`$ for $`0\lt\varphi\lt1`$ and $`R\ge0`$. If $`R\le1-\varphi`$, then $`\psi(\varphi,R)=2\varphi R\le2\varphi(1-\varphi)\le\frac12`$. If $`R=1-\varphi+s`$ with $`s\ge0`$, then

```math
\psi(\varphi,R)=2\varphi(1-\varphi)+2\varphi s-\frac{s^2}\varphi=2\varphi(1-\varphi)+\varphi^3-\frac{(s-\varphi^2)^2}\varphi\ \le\ 2\varphi(1-\varphi)+\varphi^3=1-(1-\varphi)(1-\varphi+\varphi^2)\ \le\ 1 .
```

Since $`\sum_id_{ij}=w_j`$, this gives $`K_j\le2w_j`$.

*The columns in $`T_0`$.* By fact 2 the matrix $`C_j`$ is positive semidefinite with the diagonal entries $`(s^j_i)^2`$. So Cauchy's inequality for the form $`y^\top C_jy'`$ gives $`h_{ij}=\mathbf e_i^\top C_jt^j\le s^j_i\sqrt{w_j}`$, and $`d_{ij}\le a_{ij}\sqrt{w_j}\le\mathfrak w\,a_{ij}`$ for $`j\in T_0`$. Moreover $`2\sqrt{w_j\Delta_j}\le\frac{w_j}{1+\mathfrak c}+(1+\mathfrak c)\Delta_j`$. Hence

```math
K_j\ \le\ \sum_id_{ij}\Big[\frac1{1+\mathfrak c}+\mathfrak c\,R_{ij}^2+2(1-z_i)R_{ij}-\frac1{\mathfrak w}(R_{ij}-z_i)_+^2\Big] .
```

It remains to show that this square bracket is at most $`\Psi(z_i)`$. For $`R_{ij}\le z_i`$ it does not fall when $`R_{ij}`$ rises. So let $`R_{ij}=z_i+s`$ with $`s\ge0`$. Then it is

```math
\frac1{1+\mathfrak c}+2z_i+(\mathfrak c-2)z_i^2+2\big(1+(\mathfrak c-1)z_i\big)s-\Big(\frac1{\mathfrak w}-\mathfrak c\Big)s^2 ,
```

and since $`\frac1{\mathfrak w}-\mathfrak c\gt0`$, the largest value of $`2us-(\frac1{\mathfrak w}-\mathfrak c)s^2`$ for a fixed number $`u`$ is $`u^2\big/(\frac1{\mathfrak w}-\mathfrak c)=\frac{\mathfrak w\,u^2}{1-\mathfrak c\mathfrak w}`$. With $`u=1+(\mathfrak c-1)z_i`$ this is $`\Psi(z_i)`$. The bracket is positive for $`R_{ij}=0`$, so $`\Psi(z_i)\gt0`$ and $`Z\ge0`$. This proves (5.5).

*Step 3: one correction for all vectors.* Put $`M=D_z^2-C`$. Every positive semidefinite matrix $`Y`$ of order $`n`$ with diagonal entries at most 1 has the form $`\sum_cx^c(x^c)^\top`$ with vectors as in step 2, and $`Z`$ does not depend on these vectors. So (5.5) says

```math
\mathrm{tr}(MY)\le Z\qquad\text{for all positive semidefinite }Y\text{ with }Y_{ii}\le1 .\qquad\text{(5.11)}
```

Suppose that $`D_\rho-M`$ is not positive semidefinite for any $`\rho`$ in the compact convex set $`\mathcal P`$ of all $`\rho\ge0`$ with $`\sum\rho_i\le Z`$. Then the compact convex set of these matrices and the closed convex cone of the positive semidefinite matrices can be strictly separated. So there is a symmetric matrix $`Y`$ with $`\mathrm{tr}(YX)\ge0`$ for every positive semidefinite $`X`$ and $`\mathrm{tr}(Y(D_\rho-M))\lt0`$ for every $`\rho\in\mathcal P`$. The first property says that $`Y`$ is positive semidefinite. The second one with $`\rho=0`$ gives $`\mathrm{tr}(YM)\gt0`$. So $`Y\ne0`$, and we may scale $`Y`$ such that its largest diagonal entry is 1. Take for $`\rho`$ the vector with the entry $`Z`$ at this place and zeros elsewhere. Then $`\mathrm{tr}(YM)\gt Z`$, which contradicts (5.11). $`\square`$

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

**The price of a row.** In the proof of Lemma 8 every row $`i`$ costs something. How much depends on its mass $`z_i`$ in the columns of $`F`$, on its mass $`\chi_i\ge z_i`$ in all columns that are not first, and on a number $`s`$. Put $`\gamma=\frac4{3\sqrt3}`$.

**Lemma P.** Let $`0\lt z\le\chi\le1`$, $`z\lt1`$ and $`s\ge0`$, and let

```math
\pi=\min_{0\le\theta\le1}\Big[(1-\theta)(1-z)(\chi-z)+\theta^2\,\frac{s^2}{z^2}\Big] .
```

(a) For all $`0\lt p\lt1`$ and $`\frac12\le\mathfrak q\lt1`$

```math
\pi\ \le\ \frac{4\sqrt{\mathfrak q}}{(1+2\mathfrak q)^{3/2}}\cdot\frac{1-p}p\,s+\frac{(p-z)^2}{p^2(1+2\mathfrak q)(1-\mathfrak q)} .\qquad\text{(6.2)}
```

(b) Let $`0\lt t\lt1`$, and let $`\mathfrak a_0\ge1`$ and $`\mathfrak a_1,\mathfrak a_2,\mathfrak a_3\ge0`$ be numbers with

```math
x-(\mathfrak a_0xu)^{2/3}\ \le\ \mathfrak a_1(x-u)^2+\mathfrak a_2(1-x)^2+\mathfrak a_3(1-x)\Big(1+\frac{t\,u}{1-t}\Big)\qquad\text{for all }0\le x\le1,\ u\ge0 .\qquad\text{(6.3)}
```

Then

```math
\pi\ \le\ \gamma\,\mathfrak a_0\,\frac{1-t}t\,s+\frac{\mathfrak a_1}{t^2}(z-t\chi)^2+\mathfrak a_2(1-\chi)^2+\mathfrak a_3(1-\chi) .\qquad\text{(6.4)}
```

If (6.3) holds for some $`t`$, it holds for every larger $`t\lt1`$. Its right side does not fall when $`t`$ rises, because $`\mathfrak a_3\ge0`$.

*Proof.* Put $`U=(1-z)(\chi-z)`$. First we show for every $`\lambda\gt0`$

```math
\pi\ \le\ \lambda s+\Big[U-3\,U^{2/3}\Big(\frac{\lambda z}4\Big)^{2/3}\Big]_+ .\qquad\text{(6.5)}
```

If $`s=0`$, take $`\theta=1`$. Let first $`s\gt0`$ and $`s^2\ge\frac12Uz^2`$. The choice $`\theta=\frac{Uz^2}{2s^2}\le1`$ gives $`\pi\le U-\frac{U^2z^2}{4s^2}`$. By the inequality between the arithmetic and the geometric mean

```math
\frac{\lambda s}2+\frac{\lambda s}2+\frac{U^2z^2}{4s^2}\ \ge\ 3\Big(\frac{\lambda^2U^2z^2}{16}\Big)^{1/3}=3\,U^{2/3}\Big(\frac{\lambda z}4\Big)^{2/3},
```

and (6.5) follows. Now let $`s^2\lt\frac12Uz^2`$. The choice $`\theta=1`$ gives $`\pi-\lambda s\le\frac{s^2}{z^2}-\lambda s`$. This is a convex function of $`s`$. It is 0 at $`s=0`$. At the other end $`s^2=\frac12Uz^2`$ it is $`\frac U2-\lambda s=U-\frac{U^2z^2}{4s^2}-\lambda s`$, which was just treated. So it is at most the bracket $`[\,\cdot\,]_+`$ in (6.5).

*Part (b).* Take $`\lambda=\gamma\,\mathfrak a_0\frac{1-t}t`$ and put $`x=\frac{\chi-z}{1-z}`$, $`u=\frac{z(1-t)}{(1-z)t}`$. So $`0\le x\le1`$ and $`U=(1-z)^2x`$. Since $`3(\frac\gamma4)^{2/3}=1`$,

```math
U-3\,U^{2/3}\Big(\frac{\lambda z}4\Big)^{2/3}=(1-z)^2\big[x-(\mathfrak a_0xu)^{2/3}\big] .
```

We multiply (6.3) by $`(1-z)^2`$ and use

```math
(1-z)(x-u)=\chi-\frac zt,\qquad(1-z)(1-x)=1-\chi,\qquad(1-z)\Big(1+\frac{t\,u}{1-t}\Big)=1 .
```

The right side becomes the sum of the last three terms in (6.4). It is nonnegative, so (6.4) follows from (6.5).

*Part (a).* Put $`\mathfrak g=\frac{3\,\mathfrak q^{1/3}}{1+2\mathfrak q}`$. For all $`u\ge0`$

```math
1-\mathfrak g\,u^{2/3}\ \le\ \frac{(1-u)^2}{(1+2\mathfrak q)(1-\mathfrak q)} .
```

Indeed, with $`u=X^3`$ and $`\mathfrak q=Y^3`$ we have

```math
(1-X^3)^2-(1+2Y^3)(1-Y^3)+3Y(1-Y^3)X^2=(X-Y)^2\big[X^4+2YX^3+3Y^2X^2+(4Y^3-2)X+Y(2Y^3-1)\big],
```

and $`2Y^3\ge1`$, so no coefficient in the square bracket is negative. Now take $`\lambda=\gamma\,\mathfrak g^{3/2}\,\frac{1-p}p`$, which is the factor of $`s`$ in (6.2), and $`u=\frac{z(1-p)}{(1-z)p}`$. The bracket $`[\,\cdot\,]_+`$ in (6.5) is $`U^{2/3}\big[U^{1/3}-3(\frac{\lambda z}4)^{2/3}\big]_+`$, so it does not fall when $`U`$ rises. As $`U\le(1-z)^2`$, it is at most $`(1-z)^2\big[1-\mathfrak g\,u^{2/3}\big]_+`$. With $`(1-z)(1-u)=\frac{p-z}p`$ this gives (6.2). $`\square`$

Now let $`S\subset T`$ be the set of the $`k`$ first columns, and let $`r=|T\setminus S|=N-l\ge1`$. A bar denotes the mean over the $`r`$ columns $`j\in T\setminus S`$. Let $`0\lt t\lt1`$, and put

```math
W_S=\sum_{j\in S}w_j,\qquad c_0=2(1-\log2),\qquad\chi_i=1-\sum_{j\in S}a_{ij},\qquad\sigma_0=\sum_i(z_i-t\chi_i)^2 .
```

So $`\chi_i`$ is the mass of row $`i`$ outside the first columns, $`z_i\le\chi_i\le1`$ and $`\sum_i(1-\chi_i)=k`$.

**The constants of the budget.** Let $`\mathfrak c\ge0`$ and $`\frac1{\sqrt m}\lt\mathfrak w\lt1`$ with $`\mathfrak c\mathfrak w\lt1`$, let $`\Psi`$ be the function of Lemma 6, and let $`0\le\mathfrak b_0\le2`$ and $`\mathfrak b_1,\mathfrak b_2\ge0`$ be numbers with

```math
\Psi(x)\ \le\ \mathfrak b_0+\mathfrak b_1(x-t)_++\mathfrak b_2(x-t)_+^2\qquad(0\le x\le1) .\qquad\text{(6.6)}
```

The function $`\Psi`$ is a polynomial $`f_0+f_1x+f_2x^2`$ with $`f_0=\frac1{1+\mathfrak c}+\frac{\mathfrak w}{1-\mathfrak c\mathfrak w}`$, $`f_1=\frac{2(1-\mathfrak w)}{1-\mathfrak c\mathfrak w}`$ and $`f_2=\frac{\mathfrak c-2+\mathfrak w}{1-\mathfrak c\mathfrak w}`$. The programs use the following numbers, provided that they lie in the allowed ranges:

```math
\begin{aligned}
f_2\le0:&\quad\mathfrak b_1=\Psi'(\mathfrak v),\ \ \mathfrak b_0=\Psi(\mathfrak v)+\Psi'(\mathfrak v)(t-\mathfrak v),\ \ \mathfrak b_2=0\ \ \text{with some }0\le\mathfrak v\le1 ,\\
f_2\gt0:&\quad\mathfrak b_0=\max(\Psi(0),\Psi(t)),\ \ \mathfrak b_1=\Psi'(t),\ \ \mathfrak b_2=f_2 .
\end{aligned}\qquad\text{(6.7)}
```

In the first case $`\Psi`$ lies below its tangent at $`\mathfrak v`$. In the second case $`\Psi`$ is convex, so it is at most $`\mathfrak b_0`$ on $`[0,t]`$, and $`\Psi(x)=\Psi(t)+\mathfrak b_1(x-t)+\mathfrak b_2(x-t)^2`$. So (6.6) holds in both cases.

**Lemma 8.** Let $`\delta_j\le c^2`$ for all $`j\in T\setminus S`$, let $`0\lt L\le2\Lambda(c)`$, let the constants be as above, and put

```math
W^{\ast}=W_S+r\Big(\frac1m+\frac{L\,\bar\delta}{c_0}\Big),
```

```math
Z^{\ast}=\min\Big(2W^{\ast},\ \mathfrak b_0W^{\ast}+(2-\mathfrak b_0)\min\Big(W^{\ast},\,W_S+\frac{\mathfrak w^2}{\mathfrak w^2-\frac1m}\cdot\frac{r\,L\,\bar\delta}{c_0}\Big)+\mathfrak b_1\sqrt{\mathfrak w\,W^{\ast}\sigma_0}+\mathfrak b_2\,\mathfrak w\,\sigma_0\Big) .\qquad\text{(6.8)}
```

Then there is a number $`\mathcal R\ge0`$ with

```math
\bar g\ \ge\ \frac L2\Big[\ \bar\delta-\overline{\Big(\delta_j+\frac1m\Big)^2}-\frac2l\Big(\bar\delta+\frac1m\Big)-\frac{Z^{\ast}}{l^2}-\frac{\mathcal R}r\ \Big],\qquad\text{(6.9)}
```

and for every $`\frac12\le\mathfrak q\lt1`$ and all $`\mathfrak a_0\ge1`$, $`\mathfrak a_1,\mathfrak a_2,\mathfrak a_3\ge0`$ with (6.3)

```math
\mathcal R\ \le\ \frac{4\sqrt{\mathfrak q}}{(1+2\mathfrak q)^{3/2}}\cdot\frac{1-p}p\sqrt{\frac{2\,Z^{\ast}\,r\bar\delta}l}+\frac2l\cdot\frac{\sigma}{p^2(1+2\mathfrak q)(1-\mathfrak q)} ,\qquad\text{(6.10)}
```

```math
\mathcal R\ \le\ \gamma\,\mathfrak a_0\,\frac{1-t}t\sqrt{\frac{2\,Z^{\ast}\,r\bar\delta}l}+\frac2l\Big[\frac{\mathfrak a_1\sigma_0}{t^2}+\mathfrak a_2\sum_i(1-\chi_i)^2+\mathfrak a_3k\Big] .\qquad\text{(6.11)}
```

*Proof.* *Step 1: smaller weights.* Let $`j\in T\setminus S`$, and write $`t_i,s_i,h_i`$ for the entries of $`t^j,s^j,h_j`$. We claim that for every vector $`x`$ with $`0\le x_i\le t_i`$

```math
w_j+w_j^2\ \ge\ \|a_j\|^2+C[x]-\sum_iz_i^2x_i^2 .\qquad\text{(6.12)}
```

First let $`x_i=t_i`$ for the rows $`i`$ in a set $`\Gamma`$ and $`x_i=0`$ for all others. Put $`f=t^j-x`$ and $`\ell_i=(C_jx)_i/s_i`$. All entries of $`C_j`$ are nonnegative and its diagonal entries are $`s_i^2`$. So $`C_j[f]\ge\sum_{i\notin\Gamma}s_i^2t_i^2=\sum_{i\notin\Gamma}a_{ij}^2`$, and with (5.1)

```math
w_j=C_j[x]+2x^\top C_jf+C_j[f]\ \ge\ C[x]+2\mathcal B_j(t^j,x,x)-(h_j^\top x)^2+2x^\top C_jf+\sum_{i\notin\Gamma}a_{ij}^2 .
```

By Cauchy's inequality for the form $`\mathcal B_j(\mathbf e_i,\cdot,\cdot)`$ and the vectors $`x`$ and $`\mathbf 1`$ we have $`(C_jx)_i^2=\mathcal B_j(\mathbf e_i,\mathbf 1,x)^2\le s_i\,\mathcal B_j(\mathbf e_i,x,x)`$. Hence $`\mathcal B_j(t^j,x,x)\ge\sum_{i\in\Gamma}t_is_i\ell_i^2=\sum_{i\in\Gamma}a_{ij}\ell_i^2`$. Moreover $`0\le h_j^\top x\le h_j^\top t^j=w_j`$. So (6.12) follows if

```math
2\sum_{i\in\Gamma}a_{ij}\ell_i^2+2x^\top C_jf\ \ge\ \sum_{i\in\Gamma}\big(a_{ij}^2-z_i^2t_i^2\big).
```

To see this, note $`a_{ij}^2-z_i^2t_i^2=(s_i^2-z_i^2)t_i^2\le2s_ih_it_i^2=2a_{ij}t_ih_i`$ and $`t_ih_i=t_i(C_jt^j)_i=a_{ij}\ell_i+t_i(C_jf)_i`$ for $`i\in\Gamma`$. The right side is therefore at most $`2\sum_{i\in\Gamma}a_{ij}^2\ell_i+2\sum_{i\in\Gamma}a_{ij}t_i(C_jf)_i`$. In the first sum $`a_{ij}\le\ell_i`$, because $`(C_jx)_i\ge s_i^2t_i=s_ia_{ij}`$. In the second one $`a_{ij}\le1`$, and $`\sum_{i\in\Gamma}t_i(C_jf)_i=x^\top C_jf`$.

Now let $`x`$ be arbitrary with $`0\le x_i\le t_i`$. The right side of (6.12) is $`\|a_j\|^2+\sum_{i\ne i'}C_{ii'}x_ix_{i'}`$, which is linear in every single $`x_i`$. So it is the mean of its values at the random vectors that have the entries $`t_i`$ with probability $`x_i/t_i`$ and 0 otherwise, independently for all $`i`$. For each of these vectors (6.12) is proved.

*Step 2: the distance $`\delta_j`$ appears.* Let $`T_1`$ be the set of all $`j\in T\setminus S`$ with $`w_j\le\mathfrak w^2`$. Of the two budgets in Lemma 6 with $`T_0=\emptyset`$ and with $`T_0=T_1`$ let $`Z`$ be the smaller one, and take the numbers $`\rho_i`$ that belong to it. Apply Lemma 6 to $`x-\frac1l\mathbf 1`$. Since $`C\mathbf 1=z`$ and $`\sum z_i=l`$, we have $`C[x]=C[x-\frac1l\mathbf 1]+\frac2l\sum z_ix_i-\frac1l`$. So (6.12) gives

```math
w_j+w_j^2\ \ge\ \|a_j\|^2+\frac2l\sum_iz_i(1-z_i)x_i-\frac1{l^2}\sum_iz_i(1-z_i)-\sum_i\rho_i\Big(x_i-\frac1l\Big)^2 .
```

If $`z_ix_i`$ is replaced by $`a_{ij}`$, the first three terms on the right become

```math
\|a_j\|^2+\frac2l\sum_i(1-z_i)a_{ij}-\frac1{l^2}\sum_iz_i(1-z_i)=\|a_j\|^2-\frac2l\,a_j^\top z+\frac{\|z\|^2}{l^2}+\frac1l=\delta_j+\frac1l .
```

As $`Q_j=w_j-\frac1m`$ and $`\frac1l\ge\frac1m`$, we get

```math
Q_j\ \ge\ \delta_j-w_j^2-\frac2l\sum_i(1-z_i)(a_{ij}-z_ix_i)-\sum_i\rho_i\Big(x_i-\frac1l\Big)^2 .\qquad\text{(6.13)}
```

*Step 3: the choice of $`x`$.* For every row $`i`$ take a number $`0\le\theta_i\le1`$, the same for all $`j\in T\setminus S`$. Put $`x_i=t_i`$ if $`t_i\le\frac1l`$, and $`x_i=\frac1l+\theta_i(t_i-\frac1l)`$ otherwise. Let $`e_{ij}=(a_{ij}-\frac1lz_i)_+`$. Since $`z_it_i\le s_it_i=a_{ij}`$, we have $`z_i(t_i-\frac1l)_+\le e_{ij}`$. Hence

```math
a_{ij}-z_ix_i=h_it_i+z_i(t_i-x_i)\le h_it_i+(1-\theta_i)e_{ij},\qquad\Big(x_i-\frac1l\Big)^2\le\frac1{l^2}+\frac{\theta_i^2e_{ij}^2}{z_i^2} .
```

Insert this in (6.13) and use $`\sum_ih_it_i=w_j`$ and $`\sum_i\rho_i\le Z`$:

```math
Q_j\ \ge\ \delta_j-w_j^2-\frac2lw_j-\frac{Z}{l^2}-\sum_i\Big[\frac2l(1-z_i)(1-\theta_i)e_{ij}+\frac{\rho_i\theta_i^2e_{ij}^2}{z_i^2}\Big] .\qquad\text{(6.14)}
```

Therefore

```math
\min(Q_j,\delta_j)\ \ge\ \delta_j-\Big(\delta_j+\frac1m\Big)^2-\frac2l\Big(\delta_j+\frac1m\Big)-\frac{Z}{l^2}-\sum_i[\,\cdots]\qquad\text{(6.15)}
```

with the same square bracket. This is clear if $`Q_j\ge\delta_j`$, because everything that is subtracted is nonnegative. If $`Q_j\lt\delta_j`$, then $`w_j\lt\delta_j+\frac1m`$, and (6.15) follows from (6.14).

*Step 4: the price of the rows.* The sum of the square brackets of row $`i`$ over all $`j\in T\setminus S`$ is $`(1-\theta_i)P_i+\theta_i^2R_i`$ with

```math
P_i=\frac2l(1-z_i)\sum_{j\in T\setminus S}e_{ij},\qquad R_i=\frac{\rho_i}{z_i^2}\mathcal E_i,\qquad\mathcal E_i=\sum_{j\in T\setminus S}e_{ij}^2 .
```

Choose $`\theta_i`$ such that this price is smallest, and call the smallest value $`\pi_i`$. Row $`i`$ of $`A`$ has the mass $`\chi_i-z_i`$ in the columns of $`T\setminus S`$. So $`\sum_je_{ij}\le\chi_i-z_i`$, and with $`\hat s_i=\sqrt{\frac l2\,\rho_i\mathcal E_i}`$

```math
P_i\le\frac2l(1-z_i)(\chi_i-z_i),\qquad R_i=\frac2l\cdot\frac{\hat s_i^2}{z_i^2} .
```

Therefore $`\pi_i`$ is at most $`\frac2l`$ times the number $`\pi`$ of Lemma P for $`z=z_i`$, $`\chi=\chi_i`$ and $`s=\hat s_i`$. We take the sum over $`i`$. By Cauchy's inequality

```math
\sum_i\hat s_i\ \le\ \sqrt{\frac l2\sum_i\rho_i\sum_i\mathcal E_i}\ \le\ \sqrt{\frac l2\,Z\,r\bar\delta} ,
```

because $`\sum_i\rho_i\le Z`$ and $`\sum_i\mathcal E_i\le\sum_{j\in T\setminus S}\delta_j=r\bar\delta`$. So (6.2) and (6.4) give (6.10) and (6.11) for the number $`\sum_i\pi_i`$ in place of $`\mathcal R`$ and $`Z`$ in place of $`Z^{\ast}`$.

*Step 5: two cases.* Let first $`\bar Q\ge L\bar\delta/c_0`$. By Lemma 7 $`\bar g\ge\frac{c_0}2\bar Q\ge\frac L2\bar\delta`$, and (6.9) to (6.11) hold with $`\mathcal R=0`$. Now let $`\bar Q\lt L\bar\delta/c_0`$, and put $`\mathcal R=\sum_i\pi_i`$. We show $`Z\le Z^{\ast}`$. Then (6.10) and (6.11) follow from step 4, and the mean of (6.15) over $`j\in T\setminus S`$ is at least the square bracket of (6.9). By Lemma 7 $`\bar g\ge\Lambda(c)\,\overline{\min(Q_j,\delta_j)}\ge\frac L2\,\overline{\min(Q_j,\delta_j)}`$, which gives (6.9).

First, $`W=W_S+r(\bar Q+\frac1m)\le W^{\ast}`$, so the budget $`2W`$ for $`T_0=\emptyset`$ is at most $`2W^{\ast}`$. Now let $`T_0=T_1`$, and let $`T_2`$ be the set of the columns in $`T\setminus S`$ with $`w_j\gt\mathfrak w^2`$. For $`j\in T_2`$ we have $`w_j\gt\mathfrak w^2\gt\frac1m`$ and hence $`\frac{w_j}{Q_j}=\frac{w_j}{w_j-1/m}\le\frac{\mathfrak w^2}{\mathfrak w^2-1/m}`$. All $`Q_j`$ are nonnegative, so

```math
\sum_{j\in T_2}w_j\ \le\ \frac{\mathfrak w^2}{\mathfrak w^2-\frac1m}\,r\bar Q\ \le\ \frac{\mathfrak w^2}{\mathfrak w^2-\frac1m}\cdot\frac{r\,L\,\bar\delta}{c_0} .
```

Put $`D_i=\sum_{j\in T_1}d_{ij}`$. In the proof of Lemma 6 we saw $`d_{ij}\le\mathfrak w\,a_{ij}`$ for $`j\in T_1`$. So $`D_i\le\mathfrak w`$, $`\sum_iD_i=\sum_{j\in T_1}w_j\le W`$ and $`\sum_iD_i^2\le\mathfrak w\,W`$. Moreover $`0\le(z_i-t)_+\le|z_i-t\chi_i|`$, because $`\chi_i\le1`$. By (6.6) and Cauchy's inequality

```math
\sum_iD_i\,\Psi(z_i)\ \le\ \mathfrak b_0\sum_{j\in T_1}w_j+\mathfrak b_1\sqrt{\mathfrak w\,W\sigma_0}+\mathfrak b_2\,\mathfrak w\,\sigma_0 .
```

The budget for $`T_0=T_1`$ is $`2W_S+2\sum_{j\in T_2}w_j+\sum_iD_i\Psi(z_i)`$. As $`\sum_{j\in T_1}w_j=W-W_S-\sum_{j\in T_2}w_j`$, it is at most

```math
\mathfrak b_0W+(2-\mathfrak b_0)\Big(W_S+\sum_{j\in T_2}w_j\Big)+\mathfrak b_1\sqrt{\mathfrak w\,W\sigma_0}+\mathfrak b_2\,\mathfrak w\,\sigma_0 .
```

The bracket is at most $`W\le W^{\ast}`$, and by the bound for $`T_2`$ also at most the second number in the inner minimum of (6.8). So this budget is at most the second number in the outer minimum of (6.8). $`\square`$

**Lemma 9 (the first columns).** Put $`\omega=\sum_{j\in S}\|a_j\|^2`$. Then

```math
W_S\le k\qquad\text{and}\qquad W_S\ \le\ \frac{\omega+\sqrt{k\,\omega\,\sigma}}p .\qquad\text{(6.16)}
```

*Proof.* The first bound follows from $`w_j\le1`$. For $`j\in S`$ put $`\theta_{ij}=h_{ij}/s^j_i`$. Since $`0\le h_j=s^j-z\le s^j`$, we have $`0\le\theta_{ij}\le1`$. By fact 1 $`w_j=\sum_ih_{ij}t^j_i=\sum_ia_{ij}\theta_{ij}`$. As $`0\preceq C_j\preceq D_{s^j}`$,

```math
\sum_iz_i\theta_{ij}^2\ \le\ \sum_is^j_i\theta_{ij}^2=(C_jt^j)^\top D_{s^j}^{-1}C_jt^j\ \le\ C_j[t^j]=w_j .
```

Put $`\Theta_i=\sum_{j\in S}\theta_{ij}^2\le k`$ and $`\Theta=\sum_i\Theta_i`$. By Cauchy's inequality $`\sum_i(p-z_i)\Theta_i\le\sqrt{\sigma\sum_i\Theta_i^2}\le\sqrt{k\,\sigma\,\Theta}`$ and $`W_S=\sum_{j\in S}\sum_ia_{ij}\theta_{ij}\le\sqrt{\omega\,\Theta}`$. So

```math
p\,\Theta=\sum_iz_i\Theta_i+\sum_i(p-z_i)\Theta_i\ \le\ W_S+\sqrt{k\,\sigma\,\Theta}\ \le\ \sqrt{\omega\,\Theta}+\sqrt{k\,\sigma\,\Theta} .
```

Hence $`p\sqrt\Theta\le\sqrt\omega+\sqrt{k\sigma}`$, and $`W_S\le\sqrt\omega\,\sqrt\Theta`$ gives (6.16). $`\square`$

## 7. The average over the order of the columns

Let $`A`$ be positive with $`H\gt0`$, and let $`S,k,N,b,q,a,v_{\ast}`$ be as in section 4, with $`k\le n-2`$. Put the $`N`$ columns outside $`S`$ into a random order. For $`1\le l\lt N`$ let $`F`$ consist of the last $`l`$ of them and let $`j`$ be the one before. All columns outside $`F`$, the first ones included, form $`T`$. Put

```math
t=\frac lN,\qquad p=\frac ln=\frac{tN}n,\qquad a_+=a+\min\Big(a,\sqrt{\frac1l-\frac1n}\Big),\qquad y=\frac q{\kappa(a)}-\frac{kb}N ,
```

and let $`y\gt0`$. Let $`L`$ be a number with $`0\lt L\le2\Lambda(a_+)`$. It appears in several places below, and it has to be the same number there. Choose constants $`\mathfrak c\ge0`$, $`0\lt\mathfrak w\lt1`$, $`0\le\mathfrak b_0\le2`$ and $`\mathfrak b_1,\mathfrak b_2\ge0`$ with $`\mathfrak c\mathfrak w\lt1`$, with $`\mathfrak w^2\gt\frac1l`$ and with (6.6) for this $`t`$. Choose a number $`\frac12\le\mathfrak q\lt1`$ and numbers $`\mathfrak a_0\ge1`$ and $`\mathfrak a_1,\mathfrak a_2,\mathfrak a_3\ge0`$ with (6.3) for this $`t`$. They may depend on $`l`$, but not on the order of the columns. Put

```math
\begin{aligned}
\Omega&=b+\frac k{nV},\qquad\Phi=\frac{n^2}{N^2}\Big(kb+\frac{1-t}t\,y\Big),\qquad\mathcal K=\min\Big(\frac kV,\ \frac\Omega p+\sqrt{k\,\Omega\,\Phi}\Big),\\
\mathcal X&=\min\Big(\frac kV,\ kb+\frac{k^2}{nV}\Big),\qquad\mathcal W=\mathcal K+(1-t)\Big(\frac1{tV}+\frac{L\,y}{c_0}\Big),\\
\mathcal Z&=\min\Big(2\mathcal W,\ \mathfrak b_0\mathcal W+(2-\mathfrak b_0)\min\Big(\mathcal W,\,\mathcal K+\frac{\mathfrak w^2}{\mathfrak w^2-\frac1l}\,(1-t)\frac{L\,y}{c_0}\Big)\\
&\qquad\qquad+\mathfrak b_1\sqrt{\mathfrak w\,\mathcal W\,t(1-t)\,y}+\mathfrak b_2\,\mathfrak w\,t(1-t)\,y\Big),\\
\zeta&=\sqrt{\frac{2(1-t)\,\mathcal Z\,y}l} ,
\end{aligned}\qquad\text{(7.1)}
```

and let $`\mathcal M`$ be the smaller one of the two numbers

```math
\begin{aligned}
&\frac{4\sqrt{\mathfrak q}}{(1+2\mathfrak q)^{3/2}}\cdot\frac{1-p}p\,\zeta+\frac2l\cdot\frac{\Phi}{(1+2\mathfrak q)(1-\mathfrak q)} ,\\
&\gamma\,\mathfrak a_0\,\frac{1-t}t\,\zeta+\frac2l\Big[\mathfrak a_1\,\frac{1-t}t\,y+\mathfrak a_2\,\mathcal X+\mathfrak a_3\,\frac kV\Big] .
\end{aligned}\qquad\text{(7.2)}
```

The first line of (7.2) treats a row by its distance from the mean of all rows. The second line uses the mass that the first columns leave in this row. It is much smaller if the first columns fill some rows almost completely.

**Lemma 10.** The mean gain of this step satisfies

```math
N\,E\,g_j\ \ge\ H\,L\,\max\big(0,\ y-\mathcal D\big),\qquad\text{(7.3)}
```

```math
\mathcal D=\frac2l\Big(\frac1{tV}+y\Big)+\Big(a_+^2+\frac2l\Big)y+\frac1{t^2N}\Big(\frac1V+\mathcal Z\Big)+\frac{\mathcal M}{1-t} .\qquad\text{(7.4)}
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

Here $`\Phi(\xi)`$ is the number $`\Phi`$ of (7.1) with $`\xi`$ in place of $`y`$. In the same way we write $`\mathcal K(\xi)`$, $`\mathcal W(\xi)`$, $`\mathcal Z(\xi)`$, $`\zeta(\xi)`$, $`\mathcal M(\xi)`$ and $`\mathcal D(\xi)`$.

Row $`i`$ has the mass $`\chi_i`$ in the columns outside $`S`$, and $`F`$ consists of $`l`$ of these $`N`$ columns. So $`E\,z_i=t\chi_i`$, and $`z_i-t\chi_i`$ is the $`i`$-th entry of $`\sum_{j'\in F}(b_{j'}-\bar b)`$. Hence

```math
E\,\sigma_0=\frac{l(N-l)V_0}{N(N-1)}=(1-t)\frac{l^2}{N(l+1)}\,\xi V\ \le\ t(1-t)\,\xi V .
```

The numbers $`1-\chi_i=\sum_{j\in S}a_{ij}`$ do not depend on the order. They lie in $`[0,1]`$ and have the sum $`k`$, and $`1-\chi_i-\frac kn`$ is the $`i`$-th entry of $`\sum_{j\in S}b_j`$. So

```math
\sum_i(1-\chi_i)^2=\frac{k^2}n+X\ \le\ \frac{k^2}n+kbV\qquad\text{and}\qquad\sum_i(1-\chi_i)^2\le k ,\qquad\text{hence}\quad\sum_i(1-\chi_i)^2\le V\mathcal X .
```

By (4.2)

```math
\xi\ \ge\ \frac{V_0}V=\frac{v_{\ast}}V-\frac X{NV}\ \ge\ \frac q{\kappa(a)}-\frac{kb}N=y .\qquad\text{(7.5)}
```

Every $`\delta_j`$ is at most $`a_+^2`$. Indeed $`\sqrt{\delta_j}\le\|b_j\|+\|\frac1l\sum_{j'\in F}b_{j'}\|`$ with $`\|b_j\|\le a`$. The last norm is at most $`a`$ as well. Its square is $`\frac{\|z\|^2}{l^2}-\frac1n\le\frac1l-\frac1n`$, because $`z_i\le1`$ and $`\sum z_i=l`$.

*Step 2: the bound with $`\xi`$ in place of $`y`$.* We take the mean of (6.9) over $`F`$, with $`c=a_+`$, and multiply by $`N`$. This mean runs over all sets $`F`$, also over those in the first case of step 5 in the proof of Lemma 8. For them (6.9) to (6.11) hold with $`\mathcal R=0`$. So the means of step 1, for example $`E\,z_i=t\chi_i`$, may be used everywhere. Note $`\frac Nm\le\frac Nl=\frac1t`$ and $`\frac rN=1-t`$.

* Since $`\delta_j^2\le a_+^2\delta_j`$, the mean of $`(\delta_j+\frac1m)^2`$ times $`N`$ is at most $`(a_+^2+\frac2l)\,\xi V+\frac1{t^2N}`$.
* The mean of $`\frac2l(\bar\delta+\frac1m)`$ times $`N`$ is at most $`\frac2l(\xi V+\frac1t)`$.
* In Lemma 9 $`\omega=\sum_{j\in S}v_j+\frac kn\le V\Omega`$ and $`E\sqrt\sigma\le\sqrt{E\sigma}\le p\sqrt{V\Phi(\xi)}`$. So $`E\,W_S\le V\mathcal K(\xi)`$, and $`E\,W^{\ast}\le V\mathcal W(\xi)`$.
* We have $`rE\,\bar\delta=(1-t)\,\xi V`$ and $`\frac1m\le\frac1l`$. The mean of a minimum is at most the minimum of the means, and $`E\sqrt{W^{\ast}\sigma_0}\le\sqrt{E\,W^{\ast}\cdot E\,\sigma_0}`$ by Cauchy's inequality. All coefficients in (6.8) are nonnegative and do not depend on $`F`$. So $`E\,Z^{\ast}\le V\mathcal Z(\xi)`$, and the mean of $`\frac{Z^{\ast}}{l^2}`$ times $`N`$ is at most $`\frac{V\mathcal Z(\xi)}{t^2N}`$.
* Take the mean of (6.10) and of (6.11). By Cauchy's inequality $`E\sqrt{\frac2lZ^{\ast}\,r\bar\delta}\le\sqrt{\frac2l\,E\,Z^{\ast}\cdot rE\,\bar\delta}\le V\zeta(\xi)`$. The numbers $`\mathfrak a_1,\mathfrak a_2,\mathfrak a_3`$ are nonnegative, so the upper bounds for $`E\sigma`$, $`E\sigma_0`$ and $`\sum_i(1-\chi_i)^2`$ from step 1 may be inserted. This gives $`E\,\mathcal R\le V\mathcal M(\xi)`$. The mean of $`\frac{\mathcal R}r`$ times $`N`$ is $`\frac{E\,\mathcal R}{1-t}\le\frac{V\mathcal M(\xi)}{1-t}`$.

Together $`N\,E\,g_j\ge\frac{LV}2\big(\xi-\mathcal D(\xi)\big)=HL\big(\xi-\mathcal D(\xi)\big)`$.

*Step 3: from $`\xi`$ to $`y`$.* For $`x\gt0`$ the quotient $`\mathcal D(x)/x`$ does not rise with $`x`$. This is clear for a nonnegative constant and for a nonnegative multiple of $`x`$. In particular $`\Phi(x)/x`$ does not rise, hence neither does $`\sqrt{\Phi(x)}/x`$. So $`\mathcal K(x)/x`$ and $`\mathcal W(x)/x`$ do not rise. The same holds for $`\sqrt{\mathcal W(x)\,x}\,/x=\sqrt{\mathcal W(x)/x}`$. A sum of such functions with nonnegative coefficients and a minimum of such functions have the same property, so $`\mathcal Z(x)/x`$ does not rise. Then $`\zeta(x)/x`$, which is a constant times $`\sqrt{\mathcal Z(x)/x}`$, does not rise, nor do the two numbers (7.2) divided by $`x`$, nor does $`\mathcal M(x)/x`$.

Now let $`y-\mathcal D(y)\gt0`$. By (7.5) $`\xi-\mathcal D(\xi)=\xi\big(1-\frac{\mathcal D(\xi)}\xi\big)\ge\xi\big(1-\frac{\mathcal D(y)}y\big)\ge y-\mathcal D(y)`$. With $`g_j\ge0`$ from Lemma 7 this proves (7.3). $`\square`$

## 8. All steps together

**The sum of the gains.** For $`l=N`$ the matrix $`A^F`$ is the one of Lemma 5. For $`l=1`$ nothing is averaged any more, and $`A^F=A`$. So $`G(A)`$ is the score in Lemma 5 plus the gains for $`l=N-1,\dots,1`$, for every order of the columns. Take the mean over all orders and use Proposition 4. With $`\mathcal G_l=N\,E\,g_j/H\ge0`$

```math
\frac{\log P(A)}H\ \ge\ \frac{G(A)}H\ \ge\ b-\frac{k^2}{4nNH}+\frac1N\sum_{l=1}^{N-1}\mathcal G_l .\qquad\text{(8.1)}
```

From now on the columns are sorted such that $`H_1\ge H_2\ge\cdots\ge H_n`$, and the first $`k`$ of them form $`S`$. Put $`\epsilon_j=H_j/H`$ and $`b_k=\epsilon_1+\dots+\epsilon_k`$. This is the share $`b`$ for the number $`k`$. By (2.2) every column outside $`S`$ has $`v_j\le2H\epsilon_{k+1}`$.

**One bound for many matrices.** Fix an order $`n_0`$, a number $`k\le n_0-2`$, and numbers $`0\lt H_-\le H_+`$, $`0\le b_-\le b_+\le1`$, $`e\gt0`$ and $`\nu\ge3`$. We define a number $`R`$. Take $`n=n_0`$, $`N=n_0-k`$, and

```math
V=2H_-,\qquad a=\sqrt{2H_+e},\qquad y=\frac{1-b_-}{\kappa(a)}-\frac{k\,b_+}N,\qquad b=b_+\ \text{in (7.1)},
```

```math
L=\lambda(a_+),\qquad\lambda(x)=\sum_{i=0}^9\frac{2(-x)^i}{i+2}.\qquad\text{(8.2)}
```

For $`0\le x\le1`$ the terms of the series $`2\Lambda(x)=\sum_{i\ge0}\frac{2(-x)^i}{i+2}`$ alternate and decrease. It is cut after a negative term, so $`0\lt\lambda(x)\le2\Lambda(x)`$. Divide $`[0,1)`$ into $`\nu`$ equal cells $`[t_0,t_1)`$. Let $`f`$ be the step function that is 0 on the first and on the last cell, and on every other cell has the value $`L\max(0,y-\mathcal D)`$. For every cell the constants of section 7 are chosen, with (6.6) for $`t=t_1`$, with (6.3) for $`t=t_0`$, and with $`\mathfrak w^2\gt\frac1{t_0N}`$. In (7.1), (7.2) and (7.4) $`t=t_0`$ is taken everywhere with two exceptions: the factor $`t`$ of $`t(1-t)y`$, which stands twice in $`\mathcal Z`$, is $`t_1`$, and the last term of (7.4) is $`\mathcal M/(1-t_1)`$. If $`u\ge1`$ or $`y\le0`$, put $`f=0`$ everywhere, and put $`f=0`$ on every cell with $`a_+\ge1`$. Let $`f^\uparrow`$ be the sum of all upward jumps of $`f`$. Then

```math
R=b_-+\int_0^1f(t)\,dt-\frac{f^\uparrow}N-\frac{k^2}{4n_0NH_-} .\qquad\text{(8.3)}
```

**Lemma 11.** Let $`n\ge n_0`$, and let $`A`$ be positive of order $`n`$ with $`H_-\le H(A)\le H_+`$, $`b_-\le b_k\le b_+`$ and $`\epsilon_{k+1}\le e`$. Then $`\log P(A)\ge R\,H(A)`$.

*Proof.* Let $`1\le l\lt n-k`$ and $`t=\frac l{n-k}`$. We claim

```math
\mathcal G_l\ \ge\ f(t)-(b_k-b_-) .\qquad\text{(8.4)}
```

Let $`t`$ lie in the cell $`[t_0,t_1)`$, and let $`f(t)\gt0`$, since otherwise there is nothing to prove. In Lemma 10 we use the constants and the number $`L`$ that belong to this cell. They do not change with $`n`$.

*The constants are allowed for $`A`$, $`n`$ and $`t`$.* The right side of (6.6) does not rise with $`t`$, so (6.6) holds for all $`t\le t_1`$. By Lemma P (6.3) holds for all $`t\ge t_0`$, and $`n`$ does not occur in it. Moreover $`\frac1l=\frac1{tN}\le\frac1{t_0(n_0-k)}\lt\mathfrak w^2`$.

*The other numbers.* Compare the numbers for $`A`$, $`n`$ and $`t`$ in Lemma 10 with those in the definition of $`f`$. Every term of $`\mathcal D`$ is built from the constants, $`L`$ and the following numbers, and it does not fall if one of these numbers rises: $`\frac1V`$, $`b`$, $`y`$, $`a`$ and

```math
\frac nN,\quad\frac1N,\quad\frac1n,\quad\frac1l=\frac1{tN},\quad\frac1t,\quad1-t,\quad\frac1p=\frac n{tN},\quad\frac1l-\frac1n=\frac{1-p}l,\quad\frac{1-p}p,\quad\frac{1-t}t,\quad t,\quad\frac1{1-t} .
```

For $`\mathcal Z`$ this uses $`0\le\mathfrak b_0\le2`$, and that $`\frac{\mathfrak w^2}{\mathfrak w^2-1/l}`$ falls when $`l`$ rises. At fixed $`k`$ and $`t`$ none of the numbers in this list rises with $`n`$. For $`\frac1l-\frac1n=\frac1{tN}-\frac1n`$ the derivative with respect to $`n`$ is $`-\frac1{tN^2}+\frac1{n^2}\le0`$, because $`tN^2\le n^2`$. Only the last two numbers rise with $`t`$. The number $`t`$ itself stands only in $`t(1-t)y`$, and there and in $`\frac1{1-t}`$ it is replaced by $`t_1`$. So the numbers in the definition of $`f`$ are the unfavourable ones. In particular $`a_+`$ is there at least as large as for $`A`$. Since $`\Lambda`$ decreases, $`L=\lambda(a_+)\le2\Lambda(a_+)`$ is allowed for $`A`$ in Lemma 10. The number $`\kappa(a)`$ falls with $`n`$ and rises with $`a`$.

*The number $`y`$.* Only $`y`$ needs care. Let $`y_0`$ and $`\kappa_0`$ be the numbers $`y`$ and $`\kappa(a)`$ in the definition of $`f`$. For $`A`$ the number $`y`$ is at least $`y_1=y_0-\frac{b_k-b_-}{\kappa_0}`$, and by step 3 of the proof of Lemma 10 every positive number below $`\xi`$ may be used in place of $`y`$. If $`y_1\le0`$, then $`f(t)\le y_0\le b_k-b_-`$, and (8.4) holds. Otherwise use $`y_1`$. As $`\mathcal D`$ does not fall when $`y`$ rises, its value for $`y_1`$ is at most the one in the definition of $`f`$. So $`\mathcal G_l\ge L(y_1-\mathcal D)\ge f(t)-\frac L{\kappa_0}(b_k-b_-)`$, and $`L\le1\le\kappa_0`$. This proves (8.4).

Now we compare the sum with the integral. Let $`N=n-k`$. On $`[\frac lN,\frac{l+1}N)`$ the function $`f`$ is at most $`f(\frac lN)`$ plus the sum of its upward jumps inside this interval. Add this up for $`l=0,\dots,N-1`$. Since $`f(0)=0`$,

```math
\int_0^1f\,dt\ \le\ \frac1N\sum_{l=1}^{N-1}f\Big(\frac lN\Big)+\frac{f^\uparrow}N .
```

Insert (8.4) and this in (8.1). The terms $`b_k-b_-`$ cost at most $`b_k-b_-`$ in total, and the first term $`b_k`$ of (8.1) pays for them. The terms $`\frac{f^\uparrow}N`$ and $`\frac{k^2}{4nNH}`$ are largest for $`n=n_0`$ and $`H=H_-`$. $`\square`$

**Rounding.** The constants in Fraktur may be different for every interval $`[b_-,b_+]`$ and every cell, and every allowed choice is right. The proof uses of $`L`$ only that $`0\lt L\le\lambda(a_+)`$ and that it is the same number in all places, and of $`y`$ only that it is a positive number that is at most the one in (8.2). So a program may first round these two numbers down and then use the rounded ones everywhere. It may also replace $`f`$ by a smaller nonnegative step function, if $`f^\uparrow`$ is computed for the smaller one.

**The number of first columns.** We write $`R(k;b_-,b_+,e)`$ for the number (8.3), when $`n_0,H_-,H_+`$ and $`\nu`$ are fixed.

**Lemma 12.** Let $`\vartheta\gt0`$ and $`0=\tau_0\le\tau_1\le\dots\le\tau_K`$ with $`K\le n_0-2`$. Suppose that for every $`k=0,\dots,K`$ every number $`x`$ with

```math
\tau_k\le x\lt\vartheta+\frac{k^2}{4n_0(n_0-k)H_-}\qquad\text{and}\qquad x\lt\tau_{k+1}\ \text{if}\ k\lt K,\qquad x=0\ \text{if}\ k=0
```

lies in an interval $`[b_-,b_+]`$ with $`R(k;b_-,b_+,e)\ge\vartheta`$, where $`e`$ is the smallest of the three numbers $`\tau_{k+1}-b_-`$ (only for $`k\lt K`$), $`b_+/k`$ (only for $`k\ge1`$) and $`1-b_-`$. Then $`\log P(A)\ge\vartheta H(A)`$ for every $`n\ge n_0`$ and every positive $`A`$ of order $`n`$ with $`H_-\le H(A)\le H_+`$.

*Proof.* Suppose that $`\log P(A)\lt\vartheta H(A)`$ for such a matrix. We show $`b_k\ge\tau_k`$ for $`k=0,\dots,K`$ by induction. This is true for $`k=0`$. Let it be true for some $`k`$. By (8.1) and $`\mathcal G_l\ge0`$ we have $`b_k\lt\vartheta+\frac{k^2}{4n_0(n_0-k)H_-}`$. If $`k\lt K`$ and $`b_k\ge\tau_{k+1}`$, then $`b_{k+1}\ge b_k\ge\tau_{k+1}`$. Otherwise $`x=b_k`$ lies in one of the intervals $`[b_-,b_+]`$. If $`\epsilon_{k+1}\le e`$, Lemma 11 gives $`\log P(A)\ge\vartheta H(A)`$, a contradiction. So $`\epsilon_{k+1}\gt e`$. But $`\epsilon_{k+1}\le1-b_k\le1-b_-`$, and since the $`\epsilon_j`$ are sorted, $`\epsilon_{k+1}\le b_k/k\le b_+/k`$. So $`k\lt K`$ and $`e=\tau_{k+1}-b_-`$, and $`b_{k+1}=b_k+\epsilon_{k+1}\gt b_-+e=\tau_{k+1}`$. For $`k=K`$ this argument gives a contradiction. $`\square`$

## 9. The numbers

It remains to choose the numbers in Lemma 12 for $`n_0=4300`$. The interval (3.1) is divided into 88 intervals $`[H_-,H_+]`$, which are cut at $`.225`$, $`.25`$ and $`.275`$. By (2.2) the first three lines of Proposition 3 may be used for $`H\le.225`$, $`.25`$ and $`.275`$. For every interval $`\vartheta`$ is the number needed in Proposition 3 plus $`.0003`$. The numbers $`\tau_k`$ and $`\nu`$ are in the file [thresholds.txt](programs/large/thresholds.txt).

**The table for (6.3).** The file [price_table.txt](programs/large/price_table.txt) has 254 rows. A row consists of a number $`z\in\{0,\dots,9\}`$ and four numbers $`\mathfrak a_0,\dots,\mathfrak a_3`$ with four decimals, for which (6.3) holds at $`t=\frac z{10}`$. By Lemma P it then holds for every larger $`t`$, and the row may be used in all cells with $`t_0\ge\frac z{10}`$. The program [price_table.py](programs/large/price_table.py) proves every row. It first checks $`\mathfrak a_0\ge1`$ and $`\mathfrak a_1,\mathfrak a_2,\mathfrak a_3\ge0`$. For $`u\ge1`$ there is nothing more to do: since $`\mathfrak a_0\ge1`$, the left side of (6.3) is at most $`x-x^{2/3}\le0`$. The square $`0\le x,u\le1`$ is halved again and again, until on every part an upper bound of the left side is at most a lower bound of the right side. For all rows together this needs 19,188,478 parts.

**The free constants.** For every cell the program takes one row of this table or one of 17 fixed numbers $`\mathfrak q`$, and the constants (6.7) with some $`\mathfrak c,\mathfrak w,\mathfrak v`$ that have three decimals, or $`2\mathcal W`$ for $`\mathcal Z`$, which is never smaller.

The numbers $`\tau_k`$, the rows and the free constants were found by a search in floating point. It does not matter how, because the programs check every condition of Lemma 12, the inequality (6.3) for every row and the limits for every constant.

For $`k=0`$ only $`b_-=b_+=0`$ has to be checked. For $`k\ge1`$ the program divides the range of $`x`$ into intervals $`[b_-,b_+]`$ and halves each of them until $`R\ge\vartheta`$. For all 88 intervals of $`H`$ and all $`k`$ this succeeds, with 24,403 numbers $`R`$ in total ([all intervals](verification/large/levels.txt)):

| $`H`$ | intervals | needed | $`\vartheta`$ | largest $`k`$ | cells $`\nu`$ up to | numbers $`R`$ |
|---|---:|---|---|---:|---:|---:|
| .2040 to .2250 | 3 | .599 | .5993 | 3 | 256 | 255 |
| .2250 to .2500 | 3 | .607 | .6073 | 3 | 256 | 244 |
| .2500 to .2750 | 3 | .615 | .6153 | 4 | 256 | 272 |
| .2750 to .4057 | 10 | .6221 | .6224 | 6 | 256 | 1,159 |
| .4057 to .5775 | 9 | .6221 | .6224 | 8 | 256 | 1,311 |
| .5775 to .8890 | 11 | .6221 | .6224 | 16 | 256 | 1,934 |
| .8890 to 1.1934 | 8 | .6221 | .6224 | 60 | 256 | 2,178 |
| 1.1934 to 1.3300 | 10 | .6221 | .6224 | 88 | 512 | 3,789 |
| 1.3300 to 1.4099 | 14 | .6221 | .6224 | 116 | 768 | 5,882 |
| 1.4099 to 1.4550 | 17 | .6221 | .6224 | 123 | 1,536 | 7,379 |

So $`\log P(A)`$ is larger than what Proposition 3 needs for all positive $`A`$ in the range (3.1) and every $`n\ge4300`$. With the reduction in section 3, Theorem 1 follows. $`\blacksquare`$

The upper end of $`H`$ decides the limit. There the first program uses up to 123 first columns, and for $`H\le.275`$ at most 4.

## 10. What is computed, and with which rounding

* **Section 9, first program.** The program [levels.py](programs/large/levels.py) computes every number $`R`$ with whole numbers, a number $`x`$ being stored as an integer close to $`10^{12}x`$, and every step is rounded in the safe direction. The numbers (6.7) are computed as fractions and then rounded up. Only the proposals for the free constants come from floating point ([proposals.py](programs/large/proposals.py)). The program checks that they are allowed and does not use anything else from there. The table for (6.3) is checked with whole numbers, too.
* **Section 9, second program.** The program [levels_second.py](programs/large/levels_second.py) was written from the formulas and not from the first program, by the same agent. It computes in double precision, and after every operation the result is moved one step in the safe direction. It has its own table for (6.3) with 1,200 rows, which it checks itself, other constants, other intervals of $`H`$ and [its own numbers](programs/large/thresholds_second.txt) $`\tau_k`$. Its $`\vartheta`$ is the needed number plus $`.0001`$. It checks 117 intervals of $`H`$ with 15,289 numbers $`R`$, and all conditions of Lemma 12 hold there too.
* **Proposition 1.** The certificates for the orders 2 to 8 are exact: integer matrices whose positive definiteness is checked by exact elimination, with exact bounds for the remainders. The bound for the orders from 9 on is computed in integers and fractions.
* **Proposition 2.** The upper bound for the generating function of the subpermanents comes from an exact certificate with 34 pieces. The one-variable comparisons that follow are sums in double precision with a safety margin, carried out by two independent programs. The first covers $`H\ge1.4513`$, the second $`H\ge1.4532`$. For small $`t`$ Propositions 2 and 3 use the convexity of $`t\mapsto\mathrm{per}(J+t(A-J))`$ near $`J`$, which rests on [one more exact certificate](part5_near_J.md#57-convexity-close-to-j).
* **Proposition 3.** The first three lines are exact comparisons of fractions. The number .6221 rests on sums in double precision with a safety margin, evaluated on cells that cover $`.2\le H\le1.71`$, by two independent programs. Above $`H=.45`$ both use the exact certificate named under Proposition 2.
* Proposition 4, Lemma P and Lemmas 5 to 12 are proved without a computer.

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
| Section 9 | this page | [levels.py](programs/large/levels.py), [thresholds.txt](programs/large/thresholds.txt), [proposals.py](programs/large/proposals.py), [price_table.py](programs/large/price_table.py), [price_table.txt](programs/large/price_table.txt), [levels_second.py](programs/large/levels_second.py), [thresholds_second.txt](programs/large/thresholds_second.txt), [output](verification/large) |
