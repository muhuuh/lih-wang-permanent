# Part 5. Matrices near J

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

This part proves Theorem 4. For every order $`n\ge12`$ the inequality (LW) holds for all $`0\le t\le\frac12`$ if $`\|A-J\|_F^2\le V_1(n)`$, with $`V_1(n)`$ between $`.341`$ and $`.457`$. For order $`11`$ it holds if $`\|A-J\|_F^2\le.43`$.

The plan: expand $`P_A(t)`$ in powers of $`B=A-J`$. The terms up to degree $`8`$ are bounded from below by exact certificates of squares. The sum of all higher terms is bounded in absolute value by theorems on symmetric multilinear forms.

## 5.1 Notation and the split

$`A`$ is doubly stochastic of order $`n`$, $`B=A-J`$, $`v=\|B\|_F^2`$, $`Q=I-J`$. For every $`n\times n`$ matrix $`M`$ let $`\sigma_k(M)`$ be the sum of its $`k\times k`$ subpermanents and

```math
\gamma_k(M)=a_{n,k}\,\sigma_k(M),\qquad a_{n,k}=\frac{n^k(n-k)!}{n!},\qquad\text{so}\quad\frac{\mathrm{per}(J+yM)}{\mathrm{per}\,J}=\sum_ky^k\gamma_k(M) .
```

Since the entries of $`B`$ sum to $`0`$, $`\gamma_1(B)=0`$. For $`0 \lt t\le\frac12`$ divide (LW) by $`t\mathrm{per}\,J`$. It reads

```math
D(t):=\sum_{k\ge2}(1-t^{k-1})\gamma_k(B)\ \ge\ 0 .
```

Put $`D_8(t)=\sum_{k=2}^8(1-t^{k-1})\gamma_k(B)`$ and $`E(B)=\sum_{k\ge9}|\gamma_k(B)|`$. As $`0\le1-t^{k-1}\le1`$,

```math
D(t)\ \ge\ D_8(t)-E(B)\qquad(0 \lt t\le\tfrac12) .\qquad\text{(1)}
```

**Scaling.** Suppose $`E(B)\le Lv_1`$ for every real $`B`$ with zero line sums and $`\|B\|_F^2=v_1`$. Then $`E(B)\le Lv`$ whenever $`v=\|B\|_F^2\le v_1`$. For put $`\lambda=\sqrt{v/v_1}\le1`$ and $`B=\lambda B'`$. Then $`\gamma_k(B)=\lambda^k\gamma_k(B')`$, and $`E(B)\le\lambda^9Lv_1\le Lv`$. So for the high degrees only one value of $`v`$ has to be checked, and it is not needed there that $`J+B`$ has nonnegative entries.

## 5.2 The degrees 2 to 8

**All $`t`$ from seven points.** For $`j=0,\dots,6`$ put

```math
T_j=\sum_{k=2}^8w_k^j\gamma_k(B),\qquad w_k^j=\sum_{i=0}^{k-2}2^{-i}\binom ji\Big/\binom6i .
```

**Lemma 5.1.** With $`u=2t`$

```math
D_8(t)=(1-t)\sum_{j=0}^6\binom6ju^j(1-u)^{6-j}T_j=\sum_{j=0}^7\binom7ju^j(1-u)^{7-j}d_j,\qquad d_j=\frac{(7-j)T_j+\frac j2T_{j-1}}7 ,
```

where terms with the indices $`7`$ and $`-1`$ are $`0`$. So $`T_j\ge\alpha_jv`$ for all $`j`$ implies $`D_8(t)\ge v\min_j\frac{(7-j)\alpha_j+\frac j2\alpha_{j-1}}7`$ for all $`0\le t\le\frac12`$.

*Proof.* $`\frac{1-t^{k-1}}{1-t}=\sum_{i=0}^{k-2}t^i`$. As $`\binom6j\binom ji/\binom6i=\binom{6-i}{j-i}`$, the binomial theorem gives $`\sum_j\binom6ju^j(1-u)^{6-j}\binom ji/\binom6i=u^i`$. This is the first formula. For the second write $`1-t=(1-u)+\frac u2`$. The weights are nonnegative with sum $`1`$. ∎

**Graph sums.** For a bipartite multigraph $`g`$ let $`I(g)`$ be the mean over $`B`$ and $`B^\top`$ of the sum of $`\prod b_{i_pj_q}^{g_{pq}}`$ over all choices of different rows $`i_p`$ and different columns $`j_q`$.

**Lemma 5.2.** If all degrees of $`g`$ are at least $`2`$ and $`g`$ has $`e`$ edges, then $`|I(g)|\le v^{e/2}`$.

*Proof.* Replace $`b`$ by $`|b|`$ and drop the word “different”. For fixed rows the sum factors over the columns. A column with $`d\ge2`$ edges to the rows $`i^{(1)},\dots,i^{(d)}`$ gives $`\sum_j\prod_l|b_{i^{(l)}j}|\le\prod_lF(i^{(l)})`$ with $`F(i)=(\sum_jb_{ij}^2)^{1/2}`$, by Hölder's inequality. So the sum is at most $`\prod_p\sum_iF(i)^{d_p}\le\prod_pv^{d_p/2}`$, since all degrees $`d_p`$ of the rows are at least $`2`$. ∎

**What a certificate says.** Let $`X=nB`$, so $`1+X_c=na_c\ge0`$ for every cell $`c`$. A file belongs to one order $`n`$, or to all orders in a range of $`x=\frac1n`$, and to one weight vector $`w`$. It gives numbers $`v_0\le1`$, $`\alpha,b_4,b_8,c\ge0`$, squares and a remainder, and it claims the identity

```math
v\Bigl(\sum_{k=2}^8w_k\gamma_k-\alpha v-b_4S_4-b_8S_8-cv^2\Bigr)=\sum_\beta\mu_\beta\,\frac1{n^2}\sum_c(1+X_c)\sum_{R,S}f_\beta(c;R,S)^\top Q_\beta f_\beta(c;R,S)+\sum_kR_ky_k\qquad\text{(2)}
```

for all real $`B`$ with zero line sums, averaged over $`B`$ and $`B^\top`$. Here $`S_m=\sum s_l^m`$ is the sum of the powers of the singular values. The factors $`\mu_\beta`$ are $`1`$, $`v`$ or $`v(v_0-v)`$. The vectors $`f_\beta`$ consist of projected flags as in [part 2](part2_order_9.md#23-the-squares), now for the $`n-1`$ free rows and columns. The Gram matrices $`Q_\beta`$ are positive definite. Each $`y_k`$ is a graph sum $`I(g_k)`$, or $`v\,I(g_k)`$, of total degree $`e_k\ge4`$ with all degrees at least $`2`$.

**Lemma 5.3.** If (2) holds and $`|R_k|\le\rho_k`$, then for every doubly stochastic $`A`$ of order $`n`$ with $`v\le v_0`$

```math
\sum_{k=2}^8w_k\gamma_k\ \ge\ (\alpha-\rho)v+b_4S_4+b_8S_8+cv^2,\qquad\rho=\sum_k\rho_kv_0^{\lfloor(e_k-4)/2\rfloor} .
```

*Proof.* All squares are nonnegative, $`1+X_c\ge0`$ and $`\mu_\beta\ge0`$. By Lemma 5.2 $`|y_k|\le v^{e_k/2}\le v^2v_0^{\lfloor(e_k-4)/2\rfloor}`$. Divide by $`v`$. ∎

**Proposition 5.4.** $`D_8(t)\ge L(n)\,v`$ for all $`0\le t\le\frac12`$ and every doubly stochastic $`A`$ of order $`n`$ with $`v\le v_0(n)`$, where $`v_0(12)=.60`$, $`v_0(13)=.50`$, $`v_0(n)=.70`$ for $`n\ge14`$, and

| $`n`$ | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 |
|---|---|---|---|---|---|---|---|---|---|---|
| $`L(n)`$ | .2206 | .2312 | .2320 | .2335 | .2342 | .2351 | .2361 | .2369 | .2373 | .2380 |

| $`n`$ | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 | 30 | 31 |
|---|---|---|---|---|---|---|---|---|---|---|
| $`L(n)`$ | .2382 | .2391 | .2395 | .2400 | .2403 | .2406 | .2407 | .2413 | .2416 | .2417 |

| $`n`$ | 32 | 33 | 34 | 35 | 36 | 37 | 38 | 39 | every $`n\ge40`$ |
|---|---|---|---|---|---|---|---|---|---|
| $`L(n)`$ | .2421 | .2424 | .2426 | .2428 | .2430 | .2432 | .2434 | .2435 | .242455 |

*Proof with a computer.* There are seven files for each order $`12\le n\le39`$ and seven files for all $`n\ge40`$ together. In the last case the Gram matrices are polynomials in $`x=\frac1n`$, given by positive definite Bernstein coefficients on $`0\le x\le\frac1{40}`$. The files contain $`\alpha_j`$ for $`T_j`$, and Lemma 5.1 gives $`L(n)`$. For order $`12`$, for example, $`\alpha_0,\dots,\alpha_6=.48755,.48294,.47804,.47330,.46880,.46375,.44129`$. The matrices were found in floating point and rounded. The remainder is by definition the exact difference of the two sides of (2). So nothing about the way they were found has to be trusted. ∎

## 5.3 From B to a positive semidefinite matrix

Let $`s_1,s_2,\dots`$ be the singular values of $`B`$ on the space of vectors with sum $`0`$, so $`v=\sum s_l^2`$. Let $`C=(B^\top B)^{1/2}`$ and $`C'=(BB^\top)^{1/2}`$. Both are positive semidefinite, vanish on the constant vector and have the eigenvalues $`s_l`$.

**Lemma 5.5.** $`|\gamma_k(B)|\le\frac12(\gamma_k(C)+\gamma_k(C'))`$, and $`0\le\gamma_k(C)\le\gamma_k(D)`$ if $`C\preceq D`$.

*Proof.* Let $`B=\sum s_lu_lv_l^\top`$, let $`W_l`$ be independent standard complex Gaussians, $`X=\sum\sqrt{s_l}W_lu_l`$ and $`Y=\sum\sqrt{s_l}W_lv_l`$. With the elementary symmetric polynomial $`e_k`$ Wick's rule gives $`\sigma_k(B)=E\,e_k(X)\overline{e_k(Y)}`$ and $`\sigma_k(C)=E|e_k(Y)|^2`$, $`\sigma_k(C')=E|e_k(X)|^2`$. Use the inequality of Cauchy and Schwarz. For the second claim let $`\varepsilon_k`$ be the symmetric tensor with the entry $`\frac1{k!}`$ at all $`k`$-tuples of distinct indices and $`0`$ elsewhere. Then $`\sigma_k(D)=k!\langle\varepsilon_k,D^{\otimes k}\varepsilon_k\rangle`$, and $`0\preceq C\preceq D`$ implies $`C^{\otimes k}\preceq D^{\otimes k}`$. ∎

Fix $`0 \lt b \lt 1`$ and put $`\alpha_l=(s_l-b)_+`$, $`\tau=\sum\alpha_l`$ and $`F=\sum\alpha_lv_lv_l^\top`$. Since $`s_l\le b+\alpha_l`$ and the $`v_l`$ are orthonormal, $`C\preceq bQ+F`$. Put

```math
R_j=[x^j]\sum_{k\ge9}\gamma_k(bQ+xF)\ \ge\ 0 .
```

For $`C'`$ use $`F'=\sum\alpha_lu_lu_l^\top`$ in the same way and call the numbers $`R'_j`$. By Lemma 5.5 $`E(B)\le\frac12\sum_{j=0}^n(R_j+R'_j)`$. The bounds for $`R_j`$ in the next section depend only on $`n`$, $`b`$ and the numbers $`\alpha_l`$, so they hold for $`R'_j`$ too.

## 5.4 Two bounds for the coefficients

**The real bound.** For $`1\le m\le n-1`$ let $`u_m`$ be the unit vector with $`m`$ coordinates $`\sqrt{\frac{n-m}{nm}}`$ and $`n-m`$ coordinates $`-\sqrt{\frac m{n(n-m)}}`$. Put

```math
K_j(b)=\max_m\,[x^j]\sum_{k\ge9}b^{k-j}\gamma_k(Q+xu_mu_m^\top) .
```

**Proposition 5.6.** $`R_j\le K_j(b)\,\tau^j`$.

*Proof.* Let $`Y_Q`$ be a centred complex Gaussian vector with covariance $`Q`$ and let $`\varepsilon_k(\cdot,\dots,\cdot)`$ be the symmetric $`k`$-linear form with $`\varepsilon_k(u,\dots,u)=e_k(u)`$. Let $`Y=\sum\sqrt{\alpha_l}W_lv_l`$, independent of $`Y_Q`$. Expanding $`e_k(\sqrt xY+\sqrt bY_Q)`$ and using that terms of different degree in $`Y`$ are orthogonal,

```math
R_j=\sum_{k\ge9}a_{n,k}\binom kj^2b^{k-j}E\,\bigl|\varepsilon_k(Y^j,Y_Q^{k-j})\bigr|^2 .
```

The maps $`(x^1,\dots,x^j)\mapsto\sqrt{a_{n,k}}\binom kjb^{(k-j)/2}\varepsilon_k(x^1,\dots,x^j,Y_Q,\dots,Y_Q)`$ for all $`k\ge9`$ form one symmetric $`j`$-linear map $`\mathcal L_j`$ from the real space of vectors with sum $`0`$ into a Hilbert space. Expand $`Y`$ in the $`W_l`$. With multi-indices $`\beta`$, $`|\beta|=j`$, this gives $`E\|\mathcal L_j(Y^j)\|^2=\sum_\beta(\frac{j!}{\beta!})^2\beta!\,\alpha^\beta\|\mathcal L_j(v^\beta)\|^2`$. By Banach's theorem [Ba] a symmetric multilinear map on a real Hilbert space takes its norm on equal arguments. So this is at most $`j!\,\tau^j\sup_u\|\mathcal L_j(u,\dots,u)\|^2`$ over unit vectors $`u`$ with sum $`0`$, and $`j!\|\mathcal L_j(u^j)\|^2=[x^j]\sum_{k\ge9}b^{k-j}\gamma_k(Q+xuu^\top)`$.

It remains to see that the supremum is attained at some $`u_m`$. The function $`\Phi(u)=\|\mathcal L_j(u^j)\|^2`$ is symmetric, has degree at most $`2`$ in each coordinate, and the coefficient of $`u_1^2u_2^2u_3^2`$ is a mean of absolute squares. Fix all but three coordinates, and the sum and the sum of squares of these three. Then $`\Phi=A_0+A_1p+A_2p^2`$ with the product $`p`$ of the three coordinates and $`A_2\ge0`$. Among all maximizers take one with the largest $`\sum u_i^3`$. If it had three different coordinates, $`p`$ would be an interior point of its interval. A convex function with an interior maximum is constant, so all these points are maximizers, and one of them has a larger $`p`$ and a larger $`\sum u_i^3`$. This is a contradiction. So the maximizer has two values. ∎

**The complex bound.** For $`0\le j\le n`$ put

```math
C_j(b)=\sum_{\substack{q\ge0\\9\le j+q\le n}}b^q(1-b)^{n-j-q}\,a_{n,j+q}\,j!\binom nq\frac{(n-q)^{n-q}}{n^jj^j(n-q-j)^{n-q-j}},\qquad0^0=1,
```

and let $`h_j`$ be the complete homogeneous symmetric polynomial.

**Proposition 5.7.** $`R_j\le C_j(b)\,h_j(\alpha)`$. So for every real $`B`$ with zero line sums and every $`0 \lt b \lt 1`$

```math
E(B)\ \le\ \sum_{j=0}^n\min\bigl\lbrace K_j(b)\tau^j,\ C_j(b)h_j(\alpha)\bigr\rbrace .\qquad\text{(3)}
```

*Proof.* Let first $`u`$ be a complex unit vector with sum $`0`$, and $`g_l=[x^j]\gamma_{j+l}(Q+xuu^*)\ge0`$. Put $`A_q=\sum_{|S|=q}|e_j(u_{S^c})|^2`$. Choosing $`q`$ diagonal entries of $`I`$ and then $`j`$ entries of $`uu^*`$ in other rows and columns gives $`a_{n,j+q}\,j!\,A_q=[x^j]\gamma_{j+q}(I+xuu^*)`$. On the other hand $`J+y(J+M)`$ with $`M=Q+xuu^*`$ has $`\frac{\mathrm{per}\,}{\mathrm{per}\,J}=(1+y)^n\sum_m(\frac y{1+y})^m\gamma_m(M)`$, so

```math
a_{n,j+q}\,j!\,A_q=\sum_{l=0}^q\binom{n-j-l}{q-l}g_l .
```

Multiply by $`b^q(1-b)^{n-j-q}`$ and sum over $`j+q\ge9`$. Each $`g_l`$ with $`j+l\ge9`$ appears with the weight $`b^l`$ by the binomial theorem, and the others with nonnegative weights. Hence

```math
[x^j]\sum_{k\ge9}\gamma_k(bQ+xuu^*)\ \le\ \sum_{j+q\ge9}b^q(1-b)^{n-j-q}\,a_{n,j+q}\,j!\,A_q .
```

For $`|z|=\varrho`$ the mean of the $`n`$ numbers $`|1+zu_i|^2`$ is $`1+\frac{\varrho^2}n`$. By Maclaurin's inequality and Parseval's formula $`\varrho^{2j}A_q\le\binom nq(1+\frac{\varrho^2}n)^{n-q}`$. The best value $`\varrho^2=\frac{nj}{n-q-j}`$ gives $`C_j(b)`$, with limits at the ends.

For general $`F`$ let $`Z=\sum\sqrt{\alpha_l}W_lv_l`$. By Wick's rule $`E[x^j]\gamma_k(bQ+xZZ^*)=j!\,[x^j]\gamma_k(bQ+xF)`$. Apply the first case to $`Z/\|Z\|`$ and multiply by $`\|Z\|^{2j}`$. The numbers $`|W_l|^2`$ are independent exponential variables with mean $`1`$, so $`E\|Z\|^{2j}=j!\,h_j(\alpha)`$. The bound (3) follows with Lemma 5.5, since $`C`$ and $`C'`$ have the same eigenvalues. ∎

**One variable instead of all singular values.** Let $`r`$ be the number of $`s_l \gt b`$. Then $`rb^2 \lt v`$ and $`0\le\tau\le\sqrt{rv}-rb`$. Consider a cell $`\tau_0\le\tau\le\tau_1`$ and put

```math
W=v-rb^2-2b\tau_0-\frac{\tau_0^2}r,\qquad U=\min\Bigl\lbrace \tau_1,\ \frac{\tau_1}r+\sqrt{\frac{(r-1)W}r}\Bigr\rbrace ,\qquad Z=\frac{\tau_1-U}{r-1}\quad(r\ge2).
```

From $`\sum\alpha_l^2+2b\tau+rb^2\le v`$ follows $`\sum_{l\le r}(\alpha_l-\frac\tau r)^2\le W`$. Raise all $`r`$ numbers $`\alpha_l`$ equally until their sum is $`\tau_1`$. This raises every $`h_j`$ and keeps the deviations. Then every power sum of degree at least two is at most that of the $`r`$-tuple $`(U,Z,\dots,Z)`$. *Proof.* If $`U=\tau_1`$, this is clear. Otherwise all numbers are at most $`U`$ by Cauchy's inequality. For $`f(x)=x^d`$ take the quadratic polynomial that agrees with $`f`$ and $`f'`$ at $`Z`$ and with $`f`$ at $`U`$. Its leading coefficient is nonnegative, and it is at least $`f`$ on $`[0,U]`$, because the error is $`\frac{f^{(3)}(\zeta)}6(x-Z)^2(x-U)\le0`$. Sum over the $`r`$ numbers. ∎ By Newton's identities $`jh_j=\sum_{i=1}^jp_ih_{j-i}`$ the same holds for every $`h_j`$, and $`h_j(U,Z,\dots,Z)=Uh_{j-1}+\binom{j+r-2}jZ^j`$. For $`r=1`$ use the single number $`\tau_1`$, and for $`r=0`$ only $`K_0(b)`$ is left.

**The orders 12 to 40.** With one $`b`$ for each order and finitely many cells for each $`r`$, the right side of (3) is at most $`L(n)\,V_1(n)`$ at $`v=V_1(n)`$, for

| $`n`$ | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 |
|---|---|---|---|---|---|---|---|---|---|---|
| $`V_1`$ | .450 | .445 | .434 | .424 | .416 | .410 | .404 | .399 | .395 | .391 |
| $`b`$ | .168 | .159 | .164 | .166 | .164 | .163 | .162 | .160 | .149 | .146 |

| $`n`$ | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 | 30 | 31 |
|---|---|---|---|---|---|---|---|---|---|---|
| $`V_1`$ | .388 | .385 | .382 | .379 | .376 | .372 | .369 | .366 | .363 | .359 |
| $`b`$ | .144 | .144 | .144 | .145 | .144 | .142 | .141 | .140 | .138 | .135 |

| $`n`$ | 32 | 33 | 34 | 35 | 36 | 37 | 38 | 39 | 40 |
|---|---|---|---|---|---|---|---|---|---|
| $`V_1`$ | .356 | .354 | .353 | .352 | .350 | .347 | .345 | .343 | .341 |
| $`b`$ | .133 | .130 | .115 | .113 | .112 | .113 | .115 | .117 | .119 |

All numbers are fractions or integers rounded upward. With (1), the scaling remark and Proposition 5.4 this proves Theorem 4 for $`12\le n\le40`$, for order $`12`$ up to $`.450`$.

**Order 12 up to .457.** One more certificate gives for $`n=12`$ and $`v\le.46`$

```math
T_6\ \ge\ .00703\,v+.0999448\,S_4+.9606581\,v^2 .
```

In Lemma 5.1 the numbers $`d_0,\dots,d_6`$ are at least $`.26v`$ by the old files, and $`d_7=\frac12T_6`$. So $`D_8(t)\ge\min\lbrace .26v,\ \frac12(.00703v+.0999448S_4+.9606581v^2)\rbrace`$. Take $`v=.457`$ and $`b=.171`$ in (3). On a cell with $`\tau\ge\tau_0`$ use $`S_4\ge\max\lbrace \frac{v^2}{11},\frac{(\tau_0+rb)^4}{r^3}\rbrace`$, which holds by the inequality of the means. The program finds that the right side of (3) is below this lower bound in all cells. For smaller $`v`$ scale $`B`$ up to $`\|B\|_F^2=.457`$. Scaling back with $`\lambda\le1`$ multiplies $`E`$ by at most $`\lambda^9`$, and the lower bound by at least $`\lambda^4`$. ∎

## 5.5 The orders from 41 on

Here a simpler bound for each single degree is enough.

**Proposition 5.8.** For every real $`n\times n`$ matrix $`B`$ with zero line sums

```math
|\gamma_k(B)|\ \le\ a_{n,k}\,L_{n,k}\,D_k\,v^{k/2},
```

where $`L_{n,k}=\max|e_k(u)|`$ over real unit vectors $`u\in\mathbb R^n`$ with sum $`0`$, and

```math
D_k=\sup_{r\ge0,\ \sum r_i^2=1}k!\,[z^k]\prod_i\bigl[2+(zr_i-1)e^{zr_i}\bigr] .
```

*Proof.* Let $`T_k`$ be the symmetric $`k`$-linear form with $`T_k(u,\dots,u)=e_k(u)`$. Then $`\sigma_k(B)`$ is the sum of $`T_k(b_{i_1},\dots,b_{i_k})`$ over all ordered tuples of different rows. In the symmetric algebra this is $`k!\,[z^k]\prod_i(1+zb_i)`$, and it equals $`k!\,[z^k]\prod_i(1+zb_i)e^{-zb_i}`$, because the rows $`b_i`$ of $`B`$ sum to $`0`$. Now $`(1+x)e^{-x}=1-\sum_{j\ge2}(-1)^j\frac{j-1}{j!}x^j`$. By Banach's theorem $`|T_k(z_1,\dots,z_k)|\le L_{n,k}\prod\|z_l\|`$ for vectors with sum $`0`$. Taking absolute values of the coefficients gives $`|\sigma_k(B)|\le L_{n,k}\,k!\,[z^k]\prod_i\bigl(1+\sum_{j\ge2}\frac{j-1}{j!}(zr_i)^j\bigr)`$ with $`r_i=\|b_i\|`$, and $`\sum r_i^2=v`$. The bracket is $`2+(x-1)e^x`$ at $`x=zr_i`$. ∎

**The outer factor.** Let $`\phi(x)=1+(x-1)e^x=\sum_{j\ge2}c_jx^j`$ with $`c_j=\frac{j-1}{j!}`$. Let $`U_k(\omega)`$ be the supremum of $`[z^k]\prod_i(1+\phi(zr_i))`$ over $`r\ge0`$ with $`\sum r_i^2=1`$ and $`\max r_i\le\omega`$. So $`D_k=k!\,U_k(1)`$.

**Lemma 5.9.** $`U_k(\omega)\le[z^k]\exp\bigl(\omega^{-2}\phi(\omega z)\bigr)`$, and

```math
U_k(\omega)\ \le\ \sup_{\rho\le\omega}\Bigl[w^{k/2}U_k(\omega')+\sum_{j=2}^kc_j\rho^jw^{(k-j)/2}U_{k-j}(\omega')\Bigr],\qquad w=1-\rho^2,\quad\omega'=\min\Bigl(1,\frac\rho{\sqrt w}\Bigr) .
```

*Proof.* The first bound uses $`1+\phi\le e^\phi`$ coefficient by coefficient and $`\sum r_i^j\le\omega^{j-2}`$. For the second let $`\rho`$ be the largest entry. The others have square norm $`w`$ and are at most $`\rho`$. Take out the factor of $`\rho`$ and scale the rest. ∎

Bounds for all $`U_k`$ can be put in on the right side again and again. Each round gives new upper bounds, because the right side rises in every $`U`$. With $`12\,000`$ cells for $`\rho`$ and upward rounding one gets, for example, $`D_9\le800.74`$, $`D_{10}\le2897.68`$, $`D_{12}\le44125.2`$ and $`D_{20}\le1.02708\cdot10^{10}`$. For all $`k`$ also $`D_k\le k!\,(\frac{1.4e}k)^{k/2}`$, because $`2+(x-1)e^x\le e^{.7x^2}`$ for $`x\ge0`$. Evaluate at $`z=\sqrt{k/1.4}`$.

**The inner factor.** As in the proof of Proposition 5.6 the maximum of $`|e_k|`$ is attained at a vector with two values. With $`m\le\frac n2`$ coordinates of one kind and $`\mathcal S_k=[z^k](1+(n-m)z)^m(1-mz)^{n-m}`$

```math
e_k(u_m)=\frac{\mathcal S_k}{(nm(n-m))^{k/2}},\qquad k\mathcal S_k=-(k-1)(n-2m)\mathcal S_{k-1}-m(n-m)(n-k+2)\mathcal S_{k-2} .
```

For one order $`n`$ this is computed with integers for all $`m`$. For all $`n\ge N`$ at once let $`q=\frac mn`$. For fixed $`m \lt 144`$ the number $`k!\,e_k(u_m)\,(m(1-q))^{k/2}`$ is a polynomial in $`q`$ whose coefficients do not contain $`n`$. It is bounded on $`0\le q\le\min(\frac mN,\frac12)`$ by its Bernstein coefficients on $`12`$ subintervals. For $`m\ge144`$ use $`ke_k=-(k-1)d\,e_{k-1}-(1-\frac{k-2}n)e_{k-2}`$ with $`0\le d\le\frac1{12}`$ and absolute values.

**Large degrees.** By the inequality of the means $`|\prod(1+zu_i)|\le(1+\frac{|z|^2}n)^{n/2}`$, and Cauchy's estimate gives $`L_{n,k}\le(\frac ek)^{k/2}e^{-kf/2}`$ with $`f=1+(\frac nk-1)\log(1-\frac kn)`$. Also $`\log a_{n,k}\le kf`$. So $`|\gamma_k|\le3\sqrt k\,(1.4\,e^f)^{k/2}v^{k/2}`$, where $`f`$ falls in $`n`$. For $`n\ge1.4k`$ this is at most $`3\sqrt k\,(1.5203)^kv^{k/2}`$. For $`k\le n\le1.4k`$ use instead

```math
|\gamma_k(B)|\ \le\ \Bigl(\frac{n^n}{k^k(n-k)^{n-k}}\Bigr)^{1/2}v^{k/2} .\qquad\text{(4)}
```

*Proof of (4).* $`\mathrm{per}(B+s\mathbf1\mathbf1^\top)=\sum_ks^{n-k}(n-k)!\,\sigma_k(B)`$ for complex $`s`$. The $`i`$-th row has square length $`\|b_i\|^2+n|s|^2`$, since its cross term vanishes. The inequality of Carlen, Lieb and Loss [CLL] and the inequality of the means bound the absolute value by $`\frac{n!}{n^n}(v+n^2|s|^2)^{n/2}`$. Use Cauchy's estimate on $`|s|=\frac{\sqrt v}n\sqrt{\frac{n-k}k}`$. ∎ The right side of (4) rises in $`n`$, and at $`n=1.4k`$ it is at most $`(1.5203)^kv^{k/2}`$.

**Result.** Let $`M_k`$ be the smallest of these bounds for $`\frac{|\gamma_k|}{v^{k/2}}`$, for one order $`n`$ or for all $`n\ge N`$. So

```math
|\gamma_k(B)|\ \le\ M_kv^{k/2},\qquad E(B)\ \le\ \sum_{k\ge9}M_kv^{k/2} .
```

For each single order from $`41`$ to $`1000`$, and for all $`n\ge1000`$ together, the program finds the largest $`v`$ in steps of $`.001`$ with $`\sum_{k\ge9}M_kv^{k/2-1} \lt .242455`$. For all $`n\ge1000`$ this is $`v=.416`$, where the sum is at most $`.23491`$, and we use only $`.408`$, the value that two programs confirm. The sum beyond $`k=900`$ is bounded by a geometric series. With (1) and Proposition 5.4 this proves Theorem 4 for $`n\ge41`$. The values are in the [list](programs/near/limits.txt). The smallest value for $`41\le n\le1000`$ is $`.342`$, and from $`n=100`$ on it is at least $`.372`$. ∎

## 5.6 Order 11

**Proposition 5.10.** For every doubly stochastic $`A`$ of order $`11`$ with $`v\le.43`$

```math
1+P_A(1)-2P_A(\tfrac12)\ \ge\ \frac v{1000},\qquad P_A''(\tfrac12)\ \ge\ \frac v2 .
```

So (LW) holds for these $`A`$ and all $`0\le t\le\frac12`$. [Part 8](part8_order_11.md) uses the first inequality and proves (LW) for all doubly stochastic matrices of order $`11`$.

*Proof.* The last sentence follows as in Lemma 0.1. The curvature is used only for $`J+2t(A-J)`$ with $`0 \lt t\le\frac12`$, and these matrices lie in the same ball around $`J`$. Both inequalities have the form $`\sum_{k=2}^{11}w_k\gamma_k\ge\varepsilon v`$ with $`w_k=1-2^{1-k}`$ and $`w_k=k(k-1)2^{2-k}`$. By (4) $`|\gamma_{10}|\le\beta_{10}v`$ and $`|\gamma_{11}|\le\beta_{11}v`$ for $`v\le.43`$ with $`\beta_{10}=\frac{913069}{5000000}`$ and $`\beta_{11}=\frac{1120929}{50000000}`$, which is a comparison of rational numbers. Let $`\omega=w_{10}\beta_{10}+w_{11}\beta_{11}`$. The rest is the exact identity

```math
\sum_{k=2}^9w_k\gamma_k-(\varepsilon+\omega)v=\mathrm{Avg}\bigl[(1+X_c)S_1\bigr]+(.43-v)\,\mathrm{Avg}\bigl[(1+X_c)S_2\bigr]
```

with sums of squares $`S_1,S_2`$ as in [part 2](part2_order_9.md#23-the-squares), now for $`10`$ free rows and columns. The files are `n11_half.json` and `n11_curvature.json` in the folder [certificates](programs/near/certificates). ∎

## 5.7 Convexity close to J

[Part 4](part4_far_from_J.md#46-the-orders-8-to-1000) uses the curvature in a small ball for all orders.

**Proposition 5.11.** Let $`n\ge8`$. For every doubly stochastic $`A`$ of order $`n`$ with $`v(A)\le.1058`$: $`P_A''(\frac12)\ge0`$.

*Proof.* For $`n=8,9,10`$ this holds for every $`A`$ by [part 1](part1_orders_6_to_8.md), [part 2](part2_order_9.md#25-the-curvature) and [part 3](part3_order_10.md), and for $`n=11`$ by section 5.6. In general $`P_A''(\frac12)=\sum_kw_k\gamma_k(B)`$ with $`w_k=k(k-1)2^{2-k}`$.

*Degrees 2 to 6.* For every $`n\ge10`$ and every doubly stochastic $`A`$

```math
\sum_{k=2}^6k(k-1)2^{2-k}\gamma_k(B)\ \ge\ \tfrac45v .
```

This is one exact identity for all $`n\ge10`$, checked by [small_ball.py](programs/near/small_ball.py). Its right side is the mean of $`(1+X_c)`$ times a sum of squares of flags of degree at most $`3`$ and of the types $`(0,0),(0,1),(1,1)`$. The Gram matrices are polynomials in $`x=\frac1n`$ with positive definite Bernstein coefficients on $`[0,\frac1{10}]`$, times explicit positive factors.

*Degrees from 7 on.* We use (4) and two bounds of Y. Lavi [Lavi, Lemmas 3.1 and 3.2] for $`\sigma_k(B)`$. The simple form of the second one is $`|\sigma_k(B)|\le(k+1)2^{k-1}v^{k/2}`$. For each $`k`$ take the smaller bound for $`|\gamma_k|`$ and then the supremum over all $`n\ge10`$. It is found by a finite scan, since $`a_{n,k}`$ falls in $`n`$ and the bound (4) rises in $`n`$. For $`k\ge40`$ both together give $`|\gamma_k|\le\frac{k+1}2(\frac{64}{25})^kv^{k/2}`$ for every $`n\ge k`$. Exact arithmetic gives $`\sum_{k\ge7}w_k|\gamma_k|\le.79843\,v`$ for $`v\le.1058`$. This is less than $`\frac45v`$. ∎

## 5.8 The checks

- **The identities.** For all orders $`12`$ to $`39`$ and for the family $`n\ge40`$ taken at $`n=40`$, a second program expands both sides of (2) into graph sums and compares every coefficient as a fraction. For the family itself [family.py](programs/near/family.py) counts the degree of both sides as polynomials in $`x=\frac1n`$, which is at most $`26`$, compares every coefficient at the $`27`$ orders from $`40`$ to $`66`$, and bounds the remainder on the whole interval $`0\le x\le\frac1{40}`$. So (2) holds for every $`n\ge40`$. All Gram matrices are positive definite by exact elimination.
- **The high degrees.** The tables for $`12\le n\le40`$ and for order $`12`$ up to $`.457`$ were computed by two independent programs with integers. The list for the orders from $`41`$ on comes from two programs, one in floating point with a margin and one with integers.
- **Order 11.** All coefficients of both identities were compared as fractions by one program. An independent program evaluated both sides at random matrices modulo random primes.

[How to repeat them](VERIFY.md).
