# Part 6. Every order from 28,000 up

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

## 1. Statement

Let $`J`$ be the $`n\times n`$ matrix with all entries $`1/n`$, and let $`A`$ be doubly stochastic of order $`n`$. As in the [introduction](part0_intro.md), (LW) is the inequality

```math
\mathrm{per}\big((1-t)J+tA\big)\le(1-t)\mathrm{per}\,J+t\,\mathrm{per}\,A\qquad(0\le t\le\tfrac12)\qquad\text{(LW)}
```

**Theorem 1.** (LW) holds for every $`n\ge28000`$, every doubly stochastic $`A`$ of order $`n`$ and every $`0\le t\le\frac12`$.

There is no condition on the entries, and zeros are allowed. The proof is computer-assisted. Section 10 says which parts are computed and with which rounding. For general matrices of the orders from 12 up to 27,999 the inequality remains open.

**Plan.** Matrices close to $`J`$ and matrices far from $`J`$ are covered by Propositions 1 and 2. In between it is enough to prove $`\log(\mathrm{per}\,A/\mathrm{per}\,J)\ge .6221\,H(A)`$, where $`H`$ is a relative entropy defined below (Proposition 3). The left side is at least the *score* $`G(A)`$, which is computed from the random permutation with the largest entropy whose probabilities are $`A`$.

Put a few columns with the largest shares of $`H`$ first and replace all other columns by their average. For this matrix the score is at least the share of the first columns (section 4). Now undo the averaging one column after the other, in random order. The score never falls. Section 5 bounds the covariance of the unused rows, section 6 bounds the gain of one step and the part of the first columns in its errors, and section 7 averages this gain over the random order. The errors are small unless the number of the columns that are still averaged is a small part of $`n`$. So only the last steps are lost, and for $`n\ge28000`$ the sum of all gains is large enough (sections 8 and 9).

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

We write $`P(A)=\mathrm{per}\,A/d_n`$. For a vector $`x`$ let $`D_x`$ be the diagonal matrix with the entries of $`x`$. For a symmetric matrix $`M`$ write $`M[x]=x^\top Mx`$, and $`M\preceq M'`$ if $`M'-M`$ is positive semidefinite.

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

We may assume that all entries of $`A`$ are positive. Indeed $`A_\varepsilon=(1-\varepsilon)A+\varepsilon J`$ is positive and satisfies (3.1) for small $`\varepsilon\gt0`$, because $`H`$ is continuous. If (LW) holds for all these $`A_\varepsilon`$, it holds for $`A`$ by letting $`\varepsilon\to0`$. We write $`H=H(A)`$.

## 4. The first columns

Let $`1\le k\lt n`$, and let $`S`$ be a set of $`k`$ columns with the largest $`H_j`$. They are called *first*. Put $`N=n-k`$ and let $`bH=\sum_{j\in S}H_j`$, $`q=1-b`$. For a set $`F`$ of columns let $`A^F`$ arise from $`A`$ by replacing every column in $`F`$ by the average of the columns in $`F`$.

**Lemma 5.** Let $`F`$ consist of the $`N`$ columns that are not first. Then

```math
G(A^F)\ge bH-\frac{k^2}{4nN}.\qquad\text{(4.1)}
```

*Proof.* Let $`r_i`$ be the mass of row $`i`$ outside $`S`$, and let $`\nu`$ be the law of largest entropy among the injections of $`S`$ into the rows with the marginals $`a_{ij}`$, $`j\in S`$. By step 1 on the page of the [entropy score](proofs/score.md)

```math
G(A^F)=\mathcal H(\nu)+\sum_i\sum_{j\in S}a_{ij}\log a_{ij}+\sum_ir_i\log r_i+\log d_N-\log d_n .
```

Add $`N`$ columns of zeros, so that the row deficits $`r_i`$ and the column deficits, 0 in $`S`$ and 1 in the added columns, have the same sum $`N`$. The [theorem on random partial matchings](proofs/matching.md) then bounds the first two terms from below by $`\sum_{i}\sum_{j\in S}(1-a_{ij})\log(1-a_{ij})-\sum_ir_i\log r_i`$. So $`G(A^F)`$ is at least $`\log d_N-\log d_n+\sum_i\sum_{j\in S}(1-a_{ij})\log(1-a_{ij})`$. By the computation in the proof of Proposition 2 on the page [a few rows or columns](proofs/few_lines.md) this number is at least $`\sum_{j\in S}H_j-\frac{k^2}{4nN}`$. $`\square`$

**The other columns.** Put

```math
a=\sqrt{\frac{2bH}k},\qquad u=\frac{na}{n-1},\qquad \kappa(a)=\frac n{n-1}\Big(1+\frac u3+\frac{u^2}6+\frac{u^3}2\Big),\qquad v_{\ast}=\sum_{j\notin S}v_j ,
```

and assume $`u\lt1`$. Every column $`j\notin S`$ has $`H_j\le bH/k`$, so by (2.2) $`v_j\le a^2`$ and all its entries differ from $`\frac1n`$ by at most $`a`$. Also $`v_{\ast}\le2qH`$ and $`\sum_{j\in S}v_j\le2bH`$. In the other direction

```math
v_{\ast}\ge\frac{2qH}{\kappa(a)}.\qquad\text{(4.2)}
```

*Proof of (4.2).* Let $`|\eta|\le a`$. By Taylor's formula $`\beta_n(\frac1n+\eta)=\eta^2\int_0^1\frac{1-x}{1-\frac1n-x\eta}\,dx`$, and $`1-\frac1n-x\eta\ge\frac{n-1}n(1-ux)`$. Hence

```math
\beta_n(\tfrac1n+\eta)\le\eta^2\,\frac n{n-1}\sum_{m\ge0}\frac{u^m}{(m+1)(m+2)}\le\frac{\eta^2}2\,\frac n{n-1}\Big(1+\frac u3+\frac{u^2}6+\frac{u^3}2\Big),
```

because $`\sum_{m\ge3}\frac1{(m+1)(m+2)}=\frac14`$. Sum over all entries of the columns outside $`S`$. $`\square`$

## 5. The unused rows

**Setting.** Let $`A`$ be positive. Fix a nonempty set $`T`$ of columns. The other columns form $`F`$, with $`l=|F|\ge1`$. Let $`z=\sum_{j\in F}a_j`$, so $`0\lt z_i\lt1`$ and $`\sum_iz_i=l`$. Take the random injection of $`T`$ into the rows with the marginals $`a_{ij}`$, $`j\in T`$, and the largest entropy. Let $`X_i`$ be 1 if row $`i`$ is not used, and 0 otherwise. Then $`EX=z`$. Put

```math
C=D_z-\mathrm{Cov}(X).
```

The law has product weights. For $`j\in T`$ delete the column $`j`$ from these weights. This gives a law of injections of $`T\setminus j`$ with $`l+1`$ unused rows. Let $`s^j`$ be the vector of the probabilities that a row is unused in it, and $`C_j=D_{s^j}-\mathrm{Cov}`$ the matrix built in the same way. Let $`t^j`$ be proportional to the deleted weights, with $`\sum_is^j_it^j_i=1`$. Put

```math
h_j=s^j-z,\qquad\Delta_j=C_j-C,\qquad w_j=C_j[t^j],\qquad M_j=D_{a_j}-a_ja_j^\top .
```

The following facts are proved in sections 1 to 3 of the page [a common lower bound for the backward steps](proofs/common_curvature.md), in the parts that need no condition on the entries.

1. $`a_{ij}=s^j_it^j_i`$, $`h_j=C_jt^j\ge0`$ and $`\sum_ih_{ij}=1`$.
2. $`C`$ and $`C_j`$ are positive semidefinite with nonnegative entries. Their row sums are $`C\mathbf 1=z`$ and $`C_j\mathbf 1=s^j`$. The diagonal entries of $`C`$ are $`z_i^2`$, those of $`C_j`$ are $`(s^j_i)^2`$.
3. For every $`j\in T`$ there is a symmetric trilinear form $`\mathcal B_j(x,y,y')`$ with $`\mathcal B_j(\mathbf 1,y,y')=y^\top C_jy'`$, with $`0\le \mathcal B_j(x,y,y)\le\beta\,C_j[y]`$ for $`0\le x\le\beta\mathbf 1`$, and with

```math
\Delta_j[y]=2\mathcal B_j(t^j,y,y)-(h_j^\top y)^2\ \ge\ \mathcal B_j(t^j,y,y)\ \ge\ 0 .\qquad\text{(5.1)}
```

4. $`\displaystyle D_z=C+\sum_{j\in T}M_jD_{s^j}^{-1}C_j .`$

In fact $`\mathcal B_j(x,y,y')`$ is half the third derivative of the logarithm of the generating polynomial of the unused rows at $`\mathbf 1`$, in the directions $`x,y,y'`$.

**Lemma 6.** Let $`B\ge2`$, and let all entries of $`x\in\mathbb R^n`$ lie between $`-1`$ and $`B-1`$. Then

```math
C[x]\ \ge\ \sum_iz_i^2x_i^2-B^2\sum_{j\in T}w_j .\qquad\text{(5.2)}
```

*Proof.* *Notation.* Let $`\mathbf A`$ be the matrix with the columns $`a_j`$, $`j\in T`$. Put $`y=D_z^{-1}Cx`$, $`\zeta=D_zx`$, $`\eta_j=h_j^\top x`$ and $`d_{ij}=t^j_ih_{ij}\ge0`$. So $`\sum_id_{ij}=w_j`$. Let $`F_j(x)`$ be the vector with the entries $`t^j_i\,\mathcal B_j(t^j,x,\mathbf e_i)`$, where $`\mathbf e_i`$ is the $`i`$-th unit vector.

*An exact formula.* For every vector $`g`$ we have $`M_jD_{s^j}^{-1}g=D_{t^j}g-(g^\top t^j)\,a_j`$. For $`g=C_jx`$ the last bracket is $`\eta_j`$, since $`C_jt^j=h_j`$. By (5.1) $`C_jx=Cx+\Delta_jx=D_zy+2\mathcal B_j(t^j,x,\cdot)-\eta_jh_j`$. Finally $`D_{t^j}D_z=D_{t^j}(D_{s^j}-D_{h_j})=D_{a_j}-D_{d_j}`$. Together

```math
D_{t^j}C_jx=D_{a_j}y+E_j,\qquad E_j=2F_j(x)-D_{d_j}(y+\eta_j\mathbf 1).\qquad\text{(5.3)}
```

Put $`E=\sum_{j\in T}E_j`$. Fact 4 applied to $`x`$ says $`\zeta=D_zy+\sum_j(D_{a_j}y+E_j-\eta_ja_j)`$. Since $`z+\sum_ja_j=\mathbf 1`$, this is $`\zeta=y+E-\mathbf A\eta`$. The sum of all entries in (5.3) gives $`\eta_j=a_j^\top y+\mathbf 1^\top E_j`$. Put $`u=\mathbf A\eta-\zeta`$. As $`C[x]=\zeta^\top y=\|\zeta\|^2+\zeta^\top(\mathbf A\eta-E)`$ and $`a_j^\top\zeta=\eta_j-\mathbf 1^\top E_j+a_j^\top(E-\mathbf A\eta)`$, we get

```math
C[x]-\|\zeta\|^2=\|\eta\|^2-\|\mathbf A\eta\|^2+\sum_{j\in T}E_j^\top(u-\eta_j\mathbf 1) .\qquad\text{(5.4)}
```

The first difference is nonnegative, because $`\mathbf A`$ is a part of a doubly stochastic matrix and has norm at most 1.

*One column.* Fix $`j`$, and put $`r=u-\eta_j\mathbf 1`$, $`D=\sum_id_{ij}r_i^2`$ and $`c=\frac B2-1`$. The entries of $`x-c\mathbf 1`$ lie between $`-\frac B2`$ and $`\frac B2`$. Since $`\mathcal B_j(t^j,\mathbf 1,\mathbf e_i)=(C_jt^j)_i=h_{ij}`$, we have $`F_j(x)=F_j(x-c\mathbf 1)+c\,d_j`$, where $`d_j`$ is the vector with the entries $`d_{ij}`$. With $`\eta_j=u_i-r_i`$

```math
E_j^\top r=2F_j(x-c\mathbf 1)^\top r-\sum_id_{ij}r_i\,(y_i+u_i-2c)+D .\qquad\text{(5.5)}
```

*The first term.* It is $`2\mathcal B_j(x-c\mathbf 1,\,t^j,\,D_{t^j}r)`$. By fact 3 with $`x-c\mathbf 1+\frac B2\mathbf 1`$, which lies between $`0`$ and $`B\mathbf 1`$, we have $`|\mathcal B_j(x-c\mathbf 1,y',y')|\le\frac B2C_j[y']`$ for all $`y'`$. By Cauchy's inequality $`|\mathcal B_j(x-c\mathbf 1,y',y'')|\le\frac B2\sqrt{C_j[y']\,C_j[y'']}`$. Moreover $`C_j[t^j]=w_j`$, and since $`C_j`$ has nonnegative entries and $`2r_ir_m\le r_i^2+r_m^2`$,

```math
C_j[D_{t^j}r]\le\sum_ir_i^2\,t^j_i\,(C_jt^j)_i=D .
```

So the first term is at least $`-B\sqrt{w_jD}`$.

*The second term.* The entry $`C_{ii}=z_i^2`$ contributes $`z_ix_i`$ to $`y_i`$, and this cancels in

```math
y_i+u_i=\sum_{m\ne i}\frac{C_{im}}{z_i}x_m+\sum_{j'\in T}a_{ij'}\eta_{j'} .
```

All weights on the right are nonnegative. The first ones have the sum $`1-z_i`$, and so have the second ones. Every $`\eta_{j'}`$ is a mean of entries of $`x`$. Hence $`y_i+u_i`$ lies between $`-2(1-z_i)`$ and $`2(1-z_i)(B-1)`$. Subtract $`2c=B-2`$. The lower end becomes $`-(B-2z_i)`$, and the upper end $`B-2z_i(B-1)\le B-2z_i`$. So $`|y_i+u_i-2c|\le B`$, and by Cauchy's inequality the second term is at least $`-B\sum_id_{ij}|r_i|\ge-B\sqrt{w_jD}`$.

Altogether $`E_j^\top r\ge D-2B\sqrt{w_jD}\ge-B^2w_j`$. Insert this in (5.4). $`\square`$

## 6. One step

Keep the setting of section 5 and let $`j\in T`$. We compare $`A^F`$ with $`A^{F\cup j}`$. Put $`p=\frac ln`$, $`\sigma=\|z-p\mathbf 1\|^2`$, $`W=\sum_{m\in T}w_m`$ and $`Q_j=w_j-\frac1{l+1}`$.

**Lemma 7.** $`0\le Q_j\lt1`$ and $`w_j\le1`$, and the gain $`g_j=G(A^F)-G(A^{F\cup j})`$ satisfies

```math
g_j\ge.3\,Q_j,\qquad g_j\ge\tfrac12\lambda(a)\min(Q_j,v_j)\quad\text{if }v_j\le a^2\lt1,\qquad\lambda(a)=1-\frac{2a}3+\frac{a^2}2-\frac{2a^3}5 .\qquad\text{(6.1)}
```

*Proof.* By the page on the [backward step](proofs/reverse_step.md), in its second use, there are numbers $`\lambda_1,\dots,\lambda_{l+1}\ge0`$ with sum 1 such that $`\sum_m\lambda_m^2=w_j`$ and, with $`y_m=\lambda_m-\frac1{l+1}`$,

```math
g_j\ \ge\ -\sum_m\log(1+y_m)=\sum_m\big(y_m-\log(1+y_m)\big),\qquad\sum_my_m=0,\qquad\sum_my_m^2=Q_j .
```

Put $`\Lambda(y)=\frac{y-\log(1+y)}{y^2}=\int_0^1\frac x{1+xy}\,dx`$. This function decreases, and $`y_m\le\sqrt{Q_j}`$. So $`g_j\ge \Lambda(\sqrt{Q_j})\,Q_j`$. As $`\Lambda(1)=1-\log2\gt.3`$, the first bound follows. The function $`y^2\Lambda(y)=y-\log(1+y)`$ increases for $`y\ge0`$. So $`Q_j`$ may be replaced by the smaller number $`Q=\min(Q_j,v_j)\le a^2`$, and $`g_j\ge \Lambda(a)\,Q`$. The series $`2\Lambda(a)=1-\frac{2a}3+\frac{2a^2}4-\frac{2a^3}5+\cdots`$ is alternating with decreasing terms, so $`2\Lambda(a)\ge\lambda(a)`$. $`\square`$

**Lemma 8.** For every real $`B\ge2`$ we have $`Q_j\ge v_j-\mathcal E_j(w_j,W)`$ with

```math
\begin{aligned}
\mathcal E_j(w,W)={}&\frac{2(1-p)}l\Big[w+\frac n{4(B-1)}\Big\|b_j-\frac Bl(z-p\mathbf 1)\Big\|^2\Big]+\frac2l\sqrt{\sigma\Big(v_j+\frac1n\Big)}\\
&+\frac{2B}l\,w+\frac{B^2}{l^2}\,W .
\end{aligned}\qquad\text{(6.2)}
```

*Proof.* Write $`t=t^j`$, $`s=s^j`$, $`h=h_j`$ and cut off large entries: $`x_i=\min(t_i,\frac Bl)`$.

*Step 1.* The entries of $`C_j`$ are nonnegative and its diagonal entries are $`s_i^2`$. We replace $`t`$ by $`x`$ only outside the diagonal. As $`s_it_i=a_{ij}`$ and $`C_j\succeq C`$,

```math
w_j=C_j[t]\ \ge\ \|a_j\|^2+C_j[x]-\sum_is_i^2x_i^2\ \ge\ \|a_j\|^2+C[x]-\sum_is_i^2x_i^2 .
```

*Step 2.* Apply Lemma 6 to $`l\,x-\mathbf 1`$, whose entries lie between $`-1`$ and $`B-1`$, and divide by $`l^2`$. Since $`C\mathbf 1=z`$ and $`\sum z_i=l`$, we have $`C[x]=C[x-\frac1l\mathbf 1]+\frac2l\sum z_ix_i-\frac1l`$. Together

```math
w_j\ge\|a_j\|^2+\frac2l\sum_iz_i(1-z_i)x_i-\frac1{l^2}\sum_iz_i(1-z_i)-\sum_i(s_i^2-z_i^2)x_i^2-\frac{B^2}{l^2}W .
```

By Cauchy's inequality $`\sum z_i^2\ge\frac{l^2}n`$, so $`\sum z_i(1-z_i)\le l(1-p)`$. Further $`s_i^2-z_i^2=h_i(s_i+z_i)\le2h_i`$ and $`x_i^2\le\frac Bl\,t_i`$. So the sum with $`s_i^2-z_i^2`$ is at most $`\frac{2B}l\sum h_it_i=\frac{2B}l\,w_j`$.

*Step 3.* As $`\frac{1-p}l=\frac1l-\frac1n`$ and $`\frac1{l+1}\le\frac1l`$, Step 2 gives

```math
Q_j\ \ge\ v_j-\frac2l\Big[(1-p)-\sum_iz_i(1-z_i)x_i\Big]-\frac{2B}l\,w_j-\frac{B^2}{l^2}W .
```

*Step 4.* Let $`\tau=1-\sum z_ix_i`$. Since $`0\le z_ix_i\le s_it_i=a_{ij}`$, Cauchy's inequality gives

```math
\sum_iz_i(1-z_i)x_i=(1-p)(1-\tau)-\sum_iz_ix_i(z_i-p)\ \ge\ (1-p)(1-\tau)-\sqrt{\sigma\big(v_j+\tfrac1n\big)} .
```

*Step 5.* From $`1=\sum s_it_i`$ and $`s=z+h`$ we get $`\tau=\sum h_ix_i+\sum s_i(t_i-x_i)`$. The first sum is at most $`\sum h_it_i=w_j`$. In the second one, $`s_i(t_i-x_i)=(a_{ij}-\frac Bls_i)_+\le(a_{ij}-\frac Blz_i)_+`$, and $`a_{ij}-\frac Blz_i=\xi_i-\frac{B-1}n`$, where $`\xi=b_j-\frac Bl(z-p\mathbf 1)`$. For $`c\gt0`$ we have $`(\xi-c)_+\le\frac{\xi^2}{4c}`$. Hence $`\tau\le w_j+\frac n{4(B-1)}\|\xi\|^2`$. Insert this and Step 4 into Step 3. $`\square`$

**Lemma 9 (the first columns).** Let $`S\subset T`$ consist of $`k`$ columns. Put $`W_S=\sum_{j\in S}w_j`$ and $`\omega=\sum_{j\in S}\|a_j\|^2`$. Then $`W_S\le k`$ and

```math
W_S\ \le\ \sqrt{\frac\omega p}\,\sqrt{W_S}+\frac{\sqrt{k\,\omega\,\sigma}}p .\qquad\text{(6.3)}
```

*Proof.* The first bound follows from $`w_j\le1`$. For $`j\in S`$ put $`\theta_{ij}=h_{ij}/s^j_i`$. Since $`0\le h_j=s^j-z\le s^j`$, we have $`0\le\theta_{ij}\le1`$. By fact 1 $`w_j=\sum_ih_{ij}t^j_i=\sum_ia_{ij}\theta_{ij}`$. As $`0\preceq C_j\preceq D_{s^j}`$,

```math
\sum_iz_i\theta_{ij}^2\ \le\ \sum_is^j_i\theta_{ij}^2=(C_jt^j)^\top D_{s^j}^{-1}C_jt^j\ \le\ C_j[t^j]=w_j .
```

We compare $`\sqrt p\,\theta_{ij}`$ with $`\sqrt{z_i}\,\theta_{ij}`$. Since $`|\sqrt p-\sqrt{z_i}|\le|p-z_i|/\sqrt p`$, the triangle inequality for the array of all $`i`$ and all $`j\in S`$ gives

```math
\Big(p\sum_{j\in S}\sum_i\theta_{ij}^2\Big)^{1/2}\ \le\ \sqrt{W_S}+\sqrt{\frac{k\,\sigma}p} .
```

By Cauchy's inequality $`W_S=\sum_{j\in S}\sum_ia_{ij}\theta_{ij}\le\sqrt\omega\,\big(\sum_{j\in S}\sum_i\theta_{ij}^2\big)^{1/2}`$. This proves (6.3). $`\square`$

## 7. The average over the order of the columns

Let $`A`$ satisfy (3.1), and let $`S,k,N,b,q,a,v_{\ast}`$ be as in section 4. Put the $`N`$ columns outside $`S`$ into a random order. For $`1\le l\lt N`$ let $`F`$ consist of the last $`l`$ of them and let $`j`$ be the one before. All columns outside $`F`$, the first ones included, form $`T`$. Put

```math
t=\frac lN,\qquad p=\frac{tN}n,\qquad V=2H,\qquad\Phi=kb+\frac{qN(1-t)}{(N-1)t},\qquad\Psi=\frac1{tV}+\frac{5q}3,
```

```math
\Omega=b+\frac k{nV},\qquad\alpha=\frac\Omega p,\qquad\mu=\frac nN\sqrt{k\,\Omega\,\Phi},\qquad\mathcal K=\min\Big(\frac kV,\ \frac14\big(\sqrt\alpha+\sqrt{\alpha+4\mu}\big)^2\Big).\qquad\text{(7.1)}
```

**Lemma 10.** For every $`B\ge2`$ the mean gain of this step satisfies

```math
N\,E\,g_j\ \ge\ H\,\lambda(a)\,\max\Big(0,\ \frac q{\kappa(a)}-\mathcal D(t,B)\Big),\qquad\text{(7.2)}
```

```math
\begin{aligned}
\mathcal D(t,B)={}&2\sqrt{\frac{\Phi(1/V+q)}N}+\frac{2(1-p)\Psi}{Nt}+\frac{2B\Psi}{Nt}+\frac{B^2}{Nt^2}\big(\mathcal K+(1-t)\Psi\big)\\
&+\frac{(1-p)n}{2Nt(B-1)}\Big(q+\frac{2Bq}{N-1}+\frac{B^2\Phi}N\Big).
\end{aligned}\qquad\text{(7.3)}
```

*Proof.* *Step 1: a fixed set F.* Given $`F`$, the column $`j`$ is uniformly distributed over the $`N-l`$ columns of $`T\setminus S`$. Let a bar denote the mean over these $`j`$, and let $`W_S=\sum_{m\in S}w_m`$, which depends on $`F`$ only. We claim

```math
\bar g\ \ge\ \tfrac12\lambda(a)\big(\bar v-\overline{\mathcal E_j(w^{\ast},W^{\ast})}\big),\qquad w^{\ast}=\frac1l+\frac{5\bar v}3,\qquad W^{\ast}=W_S+(N-l)\,w^{\ast} .\qquad\text{(7.4)}
```

If $`\bar Q\ge\frac53\bar v`$, then $`\bar g\ge.3\,\bar Q\ge\frac12\bar v`$ by Lemma 7, and (7.4) holds since $`\lambda(a)\le1`$ and $`\mathcal E_j\ge0`$. Otherwise $`\bar w=\bar Q+\frac1{l+1}\le w^{\ast}`$, and $`W=W_S+(N-l)\bar w\le W^{\ast}`$. By Lemma 8 and $`\mathcal E_j\ge0`$ we have $`\min(Q_j,v_j)\ge v_j-\mathcal E_j(w_j,W)`$. Now (7.4) follows from Lemma 7, because $`\mathcal E_j(w,W)`$ is linear and nondecreasing in $`w`$ and in $`W`$.

*Step 2: the mean over F.* We have $`E\bar v=Ev_j=\frac{v_{\ast}}N`$ with $`v_{\ast}\le qV`$. So

```math
Ew^{\ast}=\frac1N\Big(\frac1t+\frac{5v_{\ast}}3\Big)\le\frac{V\Psi}N,\qquad EW^{\ast}=E\,W_S+(1-t)\Big(\frac1t+\frac{5v_{\ast}}3\Big)\le E\,W_S+V(1-t)\Psi .
```

The vector $`z-p\mathbf 1=\sum_{m\in F}b_m`$ is the sum of a random sample of $`l`$ out of $`N`$ vectors. All $`b_m`$ together have the sum 0. So its mean is $`-t\sum_{m\in S}b_m`$, and $`\|\sum_{m\in S}b_m\|^2\le k\sum_{m\in S}v_m\le kbV`$. Its variance is at most $`\frac{l(N-l)}{N(N-1)}\,v_{\ast}`$. Hence

```math
E\sigma\ \le\ t^2kbV+\frac{t(1-t)N}{N-1}\,qV=Vt^2\Phi .
```

Now we bound $`E\,W_S`$ by $`V\mathcal K`$. Clearly $`W_S\le k`$. The number $`\omega`$ in Lemma 9 is $`\sum_{j\in S}v_j+\frac kn\le bV+\frac kn=V\Omega`$. Take the mean in (6.3) and use $`E\sqrt{W_S}\le\sqrt{E\,W_S}`$ and $`E\sqrt\sigma\le t\sqrt{V\Phi}`$. With $`\frac tp=\frac nN`$ the number $`x=E\,W_S/V`$ satisfies $`x\le\sqrt{\alpha x}+\mu`$, so $`\sqrt x\le\frac12(\sqrt\alpha+\sqrt{\alpha+4\mu})`$.

By Cauchy's inequality $`E\sqrt{\sigma(v_j+\frac1n)}\le\sqrt{E\sigma\,(\frac{v_{\ast}}N+\frac1n)}\le Vt\sqrt{\Phi(\frac1V+q)/N}`$. Finally $`j`$ and the elements of $`F`$ are different, so

```math
E\,b_j^\top(z-p\mathbf 1)=\frac l{N(N-1)}\Big(\Big\|\sum_{m\notin S}b_m\Big\|^2-v_{\ast}\Big)\ge-\frac{tv_{\ast}}{N-1},
```

```math
E\Big\|b_j-\frac Bl(z-p\mathbf 1)\Big\|^2\le\frac{v_{\ast}}N+\frac{2Bv_{\ast}}{N(N-1)}+\frac{B^2V\Phi}{N^2}\le\frac VN\Big(q+\frac{2Bq}{N-1}+\frac{B^2\Phi}N\Big).
```

*Step 3.* Take the mean of (7.4) over $`F`$, insert these bounds into (6.2) and multiply by $`\frac{2N}V=\frac NH`$. With $`\frac Nl=\frac1t`$ this gives $`\frac{N\,E\,g_j}H\ge\lambda(a)\big(\frac{v_{\ast}}V-\mathcal D(t,B)\big)`$, and $`\frac{v_{\ast}}V\ge\frac q{\kappa(a)}`$ by (4.2). Moreover $`g_j\ge0`$ by Lemma 7. $`\square`$

## 8. All steps together

For $`l=N`$ the matrix $`A^F`$ is the one of Lemma 5. For $`l=1`$ nothing is averaged any more, and $`A^F=A`$. So $`G(A)`$ is the score in Lemma 5 plus the gains for $`l=N-1,\dots,1`$, for every order of the columns. Take the mean over all orders. Let $`\psi(t)`$ be the supremum of $`\max(0,\frac q{\kappa(a)}-\mathcal D(t,B))`$ over $`B\ge2`$. For a fixed $`B`$ every term of $`\mathcal D(t,B)`$ falls when $`t`$ rises. So $`\psi`$ does not fall, $`0\le\psi\le1`$, and $`\frac1N\sum_{l=1}^{N-1}\psi(\frac lN)\ge\int_0^1\psi\,dt-\frac1N`$. With Proposition 4

```math
\frac{\log P(A)}H\ \ge\ \frac{G(A)}H\ \ge\ b+\lambda(a)\Big(\int_0^1\psi(t)\,dt-\frac1N\Big)-\frac{k^2}{4nNH} .\qquad\text{(8.1)}
```

## 9. The numbers

It remains to show that for $`n\ge28000`$ and every $`H`$ in (3.1) the right side of (8.1) is larger than the number needed in Proposition 3, for a suitable $`k`$ and for every possible share $`b`$. By (2.2) the first three lines of Proposition 3 may be used for $`H\le.225`$, $`.25`$ and $`.275`$.

* **The order.** For fixed $`k,H,b,t,B`$ the numbers $`\frac1N,\frac nN,\frac n{n-1},\frac N{N-1},\frac1p,\Omega`$ and $`\frac{(1-p)n}N=\frac nN-t`$ fall when $`n`$ rises. So $`n=28000`$ is the worst case.
* **Cells.** The range of $`H`$ is divided into intervals, each with one $`k`$ between 13 and 25. The range of $`b`$ is divided into intervals of length $`\frac1{144}`$, or of a third of this length where the room is small. On a cell $`a`$ is taken at the upper ends of $`H`$ and $`b`$. This is the unfavourable direction, since $`\lambda(a)`$ falls and $`\kappa(a)`$ rises with $`a`$. In $`\mathcal D`$ and in the last term of (8.1) $`H`$ is taken at the lower end, $`b`$ at the upper and $`q`$ at the lower end of $`b`$, each in the unfavourable direction. With these numbers fixed, $`b+\lambda(a)(\int\max(0,\frac{1-b}{\kappa(a)}-\dots)-\frac1N)`$ does not fall when $`b`$ rises, because $`\lambda(a)\le1\le \kappa(a)`$. So here the lower end of $`b`$ is taken.
* **Large shares.** For $`b\ge\frac{92}{144}`$ Lemma 5 is enough, because the gains are nonnegative: $`b-\frac{k^2}{4nNH}\gt.638`$.
* **The integral.** The interval $`[0,1]`$ is divided into 640 or 1536 parts. On each part $`\psi`$ is at least its value at the left end, for any choice of $`B`$, and the first part counts as 0.

The result for the 66 intervals of $`H`$, put together in 15 groups, with the smallest value over all intervals of a group and all shares $`b`$ ([all intervals](verification/large/levels.txt)):

| $`H`$ | $`k`$ | $`\frac{\log P(A)}H\ge`$ | needed |
|---|---:|---|---|
| .2040 to .2250 | 13 | .636419 | .599 |
| .2250 to .2500 | 13 to 14 | .638034 | .607 |
| .2500 to .2750 | 14 | .639401 | .615 |
| .2750 to .3499 | 14 | .640378 | .6221 |
| .3499 to .4451 | 15 | .641349 | .6221 |
| .4451 to .5862 | 15 to 17 | .639342 | .6221 |
| .5862 to .7989 | 17 to 19 | .634911 | .6221 |
| .7989 to .9820 | 19 to 20 | .630776 | .6221 |
| .9820 to 1.0888 | 21 | .628438 | .6221 |
| 1.0888 to 1.1663 | 22 | .626815 | .6221 |
| 1.1663 to 1.2437 | 22 to 23 | .625394 | .6221 |
| 1.2437 to 1.2812 | 23 | .624584 | .6221 |
| 1.2812 to 1.3398 | 23 to 24 | .624123 | .6221 |
| 1.3398 to 1.3803 | 24 | .624117 | .6221 |
| 1.3803 to 1.4550 | 24 to 25 | .623459 | .6221 |

Every value is larger than the needed one. With Proposition 3 this proves (LW) for all positive $`A`$ in the range (3.1). With the reduction in section 3, Theorem 1 follows. $`\blacksquare`$

## 10. What is computed, and with which rounding

* **Section 9.** The program [levels.py](programs/large/levels.py) computes with whole numbers, a number $`x`$ being stored as an integer close to $`10^{12}x`$, and every step is rounded in the safe direction. The table shows its results. The smallest room is .001359, at the upper end of $`H`$. The second program [levels_second.py](programs/large/levels_second.py) was written by another agent from the formulas alone, without the first program. It computes in double precision, and after every operation the result is moved one step in the safe direction. It uses other cells, other values of $`k`$ and other values of $`B`$. Its smallest room is .001837.
* **Proposition 1.** The certificates for the orders 2 to 8 are exact: integer matrices whose positive definiteness is checked by exact elimination, with exact bounds for the remainders. The bound for the orders from 9 on is computed in integers and fractions.
* **Proposition 2.** The upper bound for the generating function of the subpermanents comes from an exact certificate with 34 pieces. The one-variable comparisons that follow are sums in double precision with a safety margin, carried out by two independent programs. The first covers $`H\ge1.4513`$, the second $`H\ge1.4532`$. For small $`t`$ Propositions 2 and 3 use the convexity of $`t\mapsto\mathrm{per}(J+t(A-J))`$ near $`J`$, which rests on [one more exact certificate](part5_near_J.md#57-convexity-close-to-j).
* **Proposition 3.** The first three lines are exact comparisons of fractions. The number .6221 rests on sums in double precision with a safety margin, evaluated on cells that cover $`.2\le H\le1.71`$, by two independent programs. Above $`H=.45`$ both use the exact certificate named under Proposition 2.
* Proposition 4 and Lemmas 5 to 10 are proved without a computer.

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
| Section 9 | this page | [levels.py](programs/large/levels.py), [levels_second.py](programs/large/levels_second.py), [output](verification/large) |
