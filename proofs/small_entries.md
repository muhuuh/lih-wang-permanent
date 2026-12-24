# Matrices with small entries

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

**Theorem 1.** Let $`A`$ be a doubly stochastic matrix of any order $`n`$ with all entries at most $`\frac1{67}`$. Then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$. Zero entries are allowed. For small orders the entries may be larger: at most $`\frac1{56}`$ for $`n\le100`$, $`\frac1{60}`$ for $`n\le151`$, $`\frac1{64}`$ for $`n\le250`$, $`\frac1{66}`$ for $`n\le400`$.

**Theorem 2.** Let $`34\le n\le100`$. If all entries of a doubly stochastic matrix of order $`n`$ are at most $`\frac1{d(n)}`$, then (LW) holds for all $`0\le t\le\frac12`$. Zero entries are allowed. Here $`d(n)`$ is

| $`n`$ | 34 | 35–37 | 38–40 | 41–43 | 44–46 | 47–49 | 50–52 | 53–55 | 56–58 | 59–61 | 62–64 | 65–66 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $`d(n)`$ | 25 | 26 | 27 | 28 | 29 | 30 | 31 | 32 | 33 | 34 | 35 | 36 |

| $`n`$ | 67–69 | 70–72 | 73–75 | 76–78 | 79–81 | 82–84 | 85–87 | 88–90 | 91–92 | 93–95 | 96–98 | 99–100 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $`d(n)`$ | 37 | 38 | 39 | 40 | 41 | 42 | 43 | 44 | 45 | 46 | 47 | 48 |

A doubly stochastic matrix with all entries at most $`\frac1d`$ has order at least $`d`$, and for $`n=d`$ it is $`J`$. The constants $`\frac1d`$ mean that every row must be spread over at least $`d`$ places. Nothing else is assumed.

Both proofs average the [backward step](backward_step_general.md) over a random order of the columns and compare the sum with [what is enough](enough.md).

## 1. The average over one level

Let all entries be at most $`M=\frac1d`$. Fix a level $`l`$ and $`M\lt \rho\lt1`$. For $`S\ge0`$ put $`\beta(S)=\frac M\rho(1+S)`$ and

```math
c(S)=\frac1{\frac1{\lambda_0L_0}+M\bigl(1+\frac M\rho\bigr)^2}
```

with $`\lambda_0`$ and $`L_0`$ of the backward step for $`\beta=\beta(S)`$ and $`S`$, and $`c(S)=0`$ where $`\beta(S)\ge\frac27`$. Let $`c_0=c(0)`$, and let $`c_1\ge0`$ be such that $`c(S)\ge c_0-c_1S`$ for all $`S\ge0`$. Let $`F'`$ be a uniform $`l`$-subset of the columns and $`z_i(F')`$ the mass of the row $`i`$ in it. Let $`\pi\ge\Pr(z_i(F')\lt \rho+M)`$ for every row and $`\sigma\ge E\sum_i(\rho+M-z_i(F'))_+`$.

**Proposition 3.** The mean of the step at the level $`l`$ over $`T`$ and $`j\in T`$ is at least

```math
\frac v{2(n-1)}\,\alpha\bigl[c_0(1-2\alpha\pi)-2\alpha c_1\sigma\bigr] ,\qquad\text{(1)}
```

and it is at least $`0`$.

*Proof.* Take $`\theta=\frac M\rho`$ in the definition of $`\beta_j`$. The rows of $`\mathcal G`$ give $`0`$ and the others at most $`\frac M\rho(\rho-z_i)`$. So $`\beta_j\le\beta(S)`$. With $`D=|a_j-\frac zl|^2=D_{\mathcal G}+D_{\mathcal R}`$ the step is at least $`\frac{\alpha^2}2c(S)D_{\mathcal G}\ge\frac{\alpha^2}2[c_0(D-D_{\mathcal R})-c_1SD]`$; where $`c_0-c_1S\lt0`$ the right side is not positive. We have $`E\,D=\frac ml\cdot\frac v{n-1}`$. By Jensen's inequality in each row $`D_{\mathcal R}\le\frac1l\sum_{h\in F}\sum_{i\notin\mathcal G}(a_{ij}-a_{ih})^2`$ and $`D\le\frac1l\sum_{h\in F}|a_j-a_h|^2`$. Given $`j\in T`$ and $`h\in F`$, the set $`F`$ differs from a uniform $`F'`$ by at most one exchange, as shown in [section 1 there](small_entries_score.md#1-one-level). This changes every $`z_i`$ by at most $`M`$. As the mean of $`|a_j-a_h|^2`$ over pairs is $`\frac{2v}{n-1}`$, we get $`E\,D_{\mathcal R}\le\frac{2\pi v}{n-1}`$ and $`E[SD]\le\frac{2\sigma v}{n-1}`$. ∎

**The numbers $`\pi`$ and $`\sigma`$.** Let $`\rho=\frac id`$ with an integer $`i`$, $`p=\frac ln`$ and $`c=\rho+M`$. The function $`(c'-d\,z_i)_+`$ is convex in the row, and the vertices of the set of all rows with entries at most $`\frac1d`$ have $`d`$ entries $`\frac1d`$. So with the number $`X`$ of hits of $`d`$ places by a uniform $`l`$-subset

```math
\pi=\min_{c'\gt i+1}\frac{E(c'-X)_+}{c'-i-1},\qquad\varphi:=\tfrac1dE(i+1-X)_+ .
```

By Hoeffding's comparison [Ho] $`X`$ may be replaced by a binomial variable with $`d`$ trials and probability $`p`$.

**Lemma 4.** Let $`b_i=\sum_ja_{ij}^2`$, $`B'\ge\sum_ib_i=1+v`$ and $`\psi(b)=\inf_{t\gt0}\frac1t\exp\bigl(t(c-p)+\frac{pt^2b}2-1\bigr)`$. Then one may take

```math
\sigma=B'\sup_{0\lt b\le M}\frac{\min(\varphi,\psi(b))}b .
```

*Proof.* We have $`x_+\le\frac{e^{tx-1}}t`$ for all real $`x`$ and $`t\gt0`$. The mean of $`e^{-tz_i(F')}`$ is an elementary symmetric mean of the numbers $`e^{-ta_{ij}}`$. By Maclaurin's inequality it is at most the $`l`$-th power of their mean, and $`e^{-x}\le1-x+\frac{x^2}2`$ for $`x\ge0`$. This gives $`E\,e^{-tz_i}\le\exp(-pt+\frac{pt^2b_i}2)`$ and $`E(c-z_i)_+\le\psi(b_i)`$. Sum $`b_i\cdot\frac{\min(\varphi,\psi(b_i))}{b_i}`$ over the rows. ∎

The point of this lemma is that $`\sigma`$ does not grow with $`n`$.

## 2. All orders from 1000 up at once

For $`i=4,\dots,d-1`$ put $`f_i(p)=c_0(1-2\pi(p))-2c_1B'\sup_b\frac{\min(\varphi,\psi(b))}b`$ with binomial $`X`$ and with the constants $`c_0,c_1`$ for $`u=0`$. By Proposition 3 the level $`l`$ contributes at least $`\frac v{2(n-1)}\cdot\frac l{l+1}f_i(\frac ln)`$, since $`L_0`$ falls when $`u`$ falls and $`\alpha^2\le\alpha`$.

*$`f_i`$ rises in $`p`$.* $`X`$ rises stochastically with $`p`$, so $`\pi`$ and $`\varphi`$ fall. For fixed $`t`$ with $`tb\le2`$ the bound in $`\psi`$ falls in $`p`$, and the best $`t`$ satisfies $`tb\lt2`$ because $`b\le M\lt p`$. So a value that is certified at $`p_j`$ holds on $`[p_j,1)`$.

*Sum over the levels.* Let $`p_1\lt p_2\lt \cdots`$ be the points of a grid and $`\Phi`$ the step function with the value $`\Phi_j=\max(0,\max_{j'\le j}f(p_{j'}))`$ on $`[p_j,p_{j+1})`$. Let $`I=\int_0^1\Phi`$ and $`\Lambda=\sum_j(\Phi_j-\Phi_{j-1})\log\frac1{p_j}`$. Since $`\Phi`$ does not fall, $`\sum_{l=1}^{n-1}\Phi(\frac ln)\ge nI-\Phi_{\max}`$ and $`\sum_l\frac{\Phi(l/n)}{l+1}\le\Lambda`$. Therefore

```math
\log P(A)\ \ge\ G(A)\ \ge\ \frac v2A^*(n),\qquad A^*(n)\ge I-\frac{\Phi_{\max}+\Lambda-I}{n-1} .
```

The right side rises with $`n`$, so it is enough to take $`n=1000`$.

*The supremum over $`b`$ in finitely many steps.* Let a number $`s`$ be given. For $`b\ge\frac\varphi s`$ there is nothing to check. If $`\psi(b_1)\le sb_2`$ with $`b_2\lt b_1`$, then $`\psi(b)\le sb`$ on $`[b_2,b_1]`$, because $`\psi`$ rises. For small $`b`$ use $`\frac{\psi(b)}b\le\frac pD\exp(-\frac{D^2}{2pb}-1)`$ with $`D=p-c\gt0`$, which rises in $`b`$.

*From $`v`$ to $`H`$.* Since $`h''\le\frac1{1-1/d}`$ on the range of the entries, $`H\le\frac v{2(1-1/d)}`$. Also $`v\le2H`$, so $`B'=1+2K`$ is allowed for all $`A`$ with $`H(A)\le K`$.

**Proof of Theorem 1 for $`n\ge1000`$.** With $`d=67`$ and interval arithmetic the program [small_entries_large.py](../programs/classes/small_entries_large.py) finds $`G(A)\ge.622220\,H`$ for $`H\le.45`$, and $`.6221`$ is [enough](enough.md#5-one-constant-for-every-order-from-1000-up). For $`.45\le H\le1.46`$ it finds coefficients that fall from $`.62210`$ to $`.61343`$. On each of $`44`$ cells they are above $`\mathrm{need}(n,H)/H`$ of [section 4.8](../part4_far_from_J.md#48-a-criterion-for-every-h) for all $`n\ge1000`$. For $`H\ge1.454`$ use Theorem 3. ∎

**Proof of Theorem 1 for $`n\le1000`$.** For $`n\le66`$ there is no such matrix, and for $`n=67`$ only $`J`$. For each order from $`68`$ to $`1000`$ the program [small_entries_orders.py](../programs/classes/small_entries_orders.py) uses the exact hypergeometric law. For fixed $`n`$ and $`i`$ the value of a level rises in $`l`$, because a larger free set contains a smaller one, so levels are taken in blocks. For $`H\le.6`$ the coefficient is larger than $`c(n)`$ of [Proposition 6](enough.md#6-constants-for-every-order-from-11-up), by at least $`.0023`$. Up to $`n=525`$ this is so for all $`H`$. For $`526\le n\le1000`$ and $`.6\le H\le1.46`$ the coefficient is at least $`.61776`$, and at most $`.60625`$ is needed. The larger caps for $`n\le100,151,250,400`$ are checked in the same way, with the smallest margins $`.0007`$, $`.0025`$, $`.0048`$ and $`.0035`$. ∎

## 3. Sharper estimates for Theorem 2

For the orders $`34`$ to $`100`$ three estimates are improved. Lemma 5 is not needed for Theorem 2.

**Lemma 5 ($`H`$ against $`v`$).** If all entries are at most $`M`$ with $`\frac1n\lt M\lt1`$, then $`H(A)\le h(M)v`$ with

```math
h(M)=\frac{(1-M)\log\frac{1-M}{1-1/n}+b}{b^2},\qquad b=M-\frac1n .
```

*Proof.* Let $`f(x)=(1-x)\log(1-x)`$ and $`\psi(x)=f(x)-f(\frac1n)-f'(\frac1n)(x-\frac1n)`$. Then $`H=\sum\psi(a_{ij})`$, and $`\frac{\psi(x)}{(x-1/n)^2}=\int_0^1(1-s)f''(\frac1n+s(x-\frac1n))ds`$ rises in $`x`$, because $`f''(x)=\frac1{1-x}`$ rises. ∎

**Lemma 6 (the pair is kept).** Let $`1\lt \tau\lt d`$ be real, $`\rho=\frac\tau d`$ and $`\beta(S)=\frac{1+S}\tau`$. Let $`X_r`$ be the number of hits of $`d-r`$ marked places by a uniform $`(l-1)`$-subset of $`n-2`$ places, and

```math
e(c)=\max\Bigl\lbrace E(c-X_0)_+,\ \tfrac12\bigl[E(c-X_1)_++E(c-1-X_1)_+\bigr],\ E(c-1-X_2)_+\Bigr\rbrace ,
```

where only the terms with $`d-r\le n-2`$ are taken. Then in (1) one may use $`\pi'=\min(1,\inf_{c\gt \tau}\frac{e(c)}{c-\tau})`$ and $`\sigma'=\frac nde(\tau)`$ instead of $`\pi`$ and $`\sigma`$. If $`\tau\le d-(n-l)`$, both may be $`0`$.

*Proof.* Let $`T`$ be uniform, $`j`$ uniform in $`T`$, $`h`$ uniform in $`F`$ and $`F''=F\setminus\lbrace h\rbrace`$. Then $`(j,h)`$ is a uniform ordered pair of different columns, and given the pair, $`F''`$ is a uniform $`(l-1)`$-subset of the other $`n-2`$ columns. In particular $`j`$ and $`h`$ may be exchanged. With $`Z_i=\sum_{F''}a_{ic}`$ and Jensen's inequality as before

```math
E\,D_{\mathcal R}\le E\sum_i(a_{ij}-a_{ih})^2\Pr(a_{ih}+Z_i\lt \rho),\qquad E[SD]\le E\,|a_j-a_h|^2\sum_r(\rho-a_{rh}-Z_r)_+ .
```

Exchange $`j`$ and $`h`$ and take the mean of both forms. For one row $`x=d\,(a_{i1},\dots,a_{in})`$ and fixed $`j,h`$ consider $`\Phi_c(x)=\frac12E[(c-x_h-\sum_{F''}x)_++(c-x_j-\sum_{F''}x)_+]`$. It is convex, so its maximum on the set $`\lbrace 0\le x\le1,\sum x=d\rbrace`$ is attained at a vector of zeros and ones. If it has $`r`$ ones at $`j`$ and $`h`$, the value is the $`r`$-th term of $`e(c)`$. Since $`\mathbf1[y\lt \tau]\le\frac{(c-y)_+}{c-\tau}`$, the means are at most $`\frac{2\pi'v}{n-1}`$ and $`\frac{2\sigma'v}{n-1}`$. If $`\tau\le d-(n-l)`$, every row keeps free mass at least $`\rho`$. ∎

**Lemma 7 (what is enough for this class).** Let $`0\le a_{ij}\le\frac1d`$, $`n\ge7`$, $`V=\frac nd-1\gt0`$, $`u=\frac1n`$, $`m=\frac1d-\frac1n`$, $`b=\max(u,m)`$ and $`a_k=\frac{n^k(n-k)!}{n!}`$. Then $`v\le V`$. Let $`s_3(v)=\frac vn(V-\frac vV)`$,

```math
g_4=\Bigl(\frac18-\frac3{2n}\Bigr)v^2+\Bigl(\frac{V^2}4+\frac{3b^2}2\Bigr)v,
```

```math
g_5=\Bigl[\frac{24m^3}5+8um+2bV^2+\frac{V^2}n\Bigr]v+\Bigl(\frac V{3n}-\frac Vn\Bigr)v^2-\frac{v^3}{3nV},
```

```math
720\,g_6=\bigl[14400b^4+3600m^2+540(6m^2+8b^2V^2)+360(8Vbm+12V^2b^2)+1440V^2b^2+480mV^2+120V^4\bigr]v+(700b^2+90V^2)v^2+\Bigl(15-\frac{540}n\Bigr)v^3,
```

and, with the constants $`M_k`$ of [part 5](../part5_near_J.md#55-the-orders-from-41-on),

```math
F(v)=\frac{nv}{4(n-1)}+\frac{a_3s_3}6+\frac{a_4(g_4)_+}8+\frac{a_5(g_5)_+}{16}+\frac{a_6(g_6)_+}{32}+2\sum_{k=7}^nM_k\Bigl(\frac v4\Bigr)^{k/2} .
```

If $`\log P_A(1)\ge\log(1+F(v))`$, then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$.

*Proof.* Let $`B=A-J`$, $`R_i=\sum_jb_{ij}^2`$, $`C_j=\sum_ib_{ij}^2`$, $`P_i=\sum_jb_{ij}^3`$, $`Q_j=\sum_ib_{ij}^3`$, $`S_k=\sum b_{ij}^k`$, $`G=BB^\top`$, $`K=B^\top B`$ and $`W=(b_{ij}^2)`$.

*Simple facts.* $`-u\le b_{ij}\le m`$. From $`0\le\sum_j(b_{ij}+u)(m-b_{ij})=m-R_i`$ we get $`R_i\le m`$, in the same way $`C_j\le m`$, and $`v\le nm=V`$. The matrix $`\frac1d\mathbf1\mathbf1^\top-A`$ is nonnegative with line sums $`V`$, so all singular values of $`B`$ are at most $`V`$. Hence $`\mathrm{tr}\,G^2\le V^2v`$, $`\mathrm{tr}\,G^3\le V^4v`$ and $`\|BB^\top B\|_F\le V^2\sqrt v`$.

*Formulas.* Möbius inversion over the partitions of the row indices and of the column indices gives, since only blocks of size at least $`2`$ count,

```math
\sigma_3=\tfrac23S_3,\qquad24\sigma_4=36S_4-18\bigl(\textstyle\sum R_i^2+\sum C_j^2\bigr)+3(v^2+2\mathrm{tr}\,G^2),
```

```math
120\sigma_5=576S_5-480(R^\top P+C^\top Q)+40\bigl[S_3v+6\textstyle\sum b_{ij}^2(BB^\top B)_{ij}+3R^\top BC\bigr],
```

```math
\begin{aligned}
720\sigma_6={}&14400S_6-10800\textstyle\sum b_{ij}^4(R_i+C_j)-4800(|P|^2+|Q|^2)+1800(\sum R_i^3+\sum C_j^3)\\
&+540\bigl[S_4v+8\textstyle\sum b_{ij}^3(BB^\top B)_{ij}+6R^\top WC\bigr]\\
&+360\bigl[4(P^\top BC+Q^\top B^\top R)+6(\mathrm{tr}\,WKW^\top+\mathrm{tr}\,W^\top GW)\bigr]\\
&-90\bigl[3v(\textstyle\sum R_i^2+\sum C_j^2)+12(\sum G_{ik}^2R_k+\sum K_{jl}^2C_l)\bigr]+160\bigl[S_3^2+9\,\mathrm{tr}\,WB^\top WB^\top\bigr]\\
&-40\bigl[6(\textstyle\sum G_{ik}^3+\sum K_{jl}^3)+9(R^\top GR+C^\top KC)\bigr]+15\bigl[v^3+6v\,\mathrm{tr}\,G^2+8\,\mathrm{tr}\,G^3\bigr].
\end{aligned}
```

*Bounds.* From $`0\le\sum(m-b_{ij})(b_{ij}+c)^2`$ with $`c=\frac v{Vn}`$ follows $`S_3\le s_3(v)`$. With $`\sum R_i^2\ge\frac{v^2}n`$, $`\sum R_i^2\le mv`$, $`S_4\le b^2v`$, $`|P|^2\le b^2mv`$, $`P_i\ge-uR_i`$, $`|G_{ik}|\le m`$ and the simple facts one gets $`\sigma_4\le g_4`$, $`\sigma_5\le g_5`$ and $`\sigma_6\le g_6`$ term by term. For example $`R^\top BC=(R-\frac vn\mathbf1)^\top B(C-\frac vn\mathbf1)\le V(mv-\frac{v^2}n)`$.

*Conclusion.* For $`0\lt t\le\frac12`$ we have $`\frac{P_A(t)-1}t=\gamma_2t+\gamma_3t^2+\sum_{k\ge4}\gamma_kt^{k-1}`$ with $`\gamma_2=\frac{nv}{2(n-1)}`$ and $`\gamma_3\le U_3=\frac23a_3s_3(v)`$. The sum $`\gamma_2t+U_3t^2`$ rises on $`[0,\frac12]`$: if $`U_3\lt0`$, its derivative is at least $`\gamma_2+U_3\ge v(\frac12-\frac23\cdot\frac{a_3}n)\gt0`$, because $`s_3(v)\ge-\frac vn`$. In the other terms use $`t^{k-1}\le2^{1-k}`$ and nonnegative bounds. So $`P_A(t)-1\le tF(v)\le t(P_A(1)-1)`$. ∎

**Proof of Theorem 2.** If $`v\le V_1(n)`$, use Theorem 4. Otherwise $`V_1(n)\lt v\le\frac nd-1`$. Proposition 3 with Lemma 6 gives $`\log P_A(1)\ge\frac v2A^*`$ with one number $`A^*`$ for the whole class. The program [small_entries_34_100.py](../programs/classes/small_entries_34_100.py) computes it in interval arithmetic with one rational $`\tau`$ for each level and checks $`A^*\gt \frac2v\log(1+F(v))`$ on the whole interval. For example $`A^*\ge.514543`$ for $`n=34`$, where at most $`.509788`$ is needed, and $`A^*\ge.521114`$ for $`n=40`$, where at most $`.520711`$ is needed. A second, independent program confirmed all $`67`$ orders. ∎

## 4. A few larger entries in every line

Proposition 3 also holds when single entries are larger.

**Proposition 8.** Let $`M\gt0`$ and $`\omega\ge0`$, and suppose $`\sum_i(a_{ij}-M)_+\le\omega`$ for every column and $`\sum_j(a_{ij}-M)_+\le\omega`$ for every row. Then (1) holds with $`\beta(S)=\omega+\frac M\rho(1+S)`$, with the Bernoulli part $`(M+\omega)(1+\frac{M+\omega}\rho)^2`$, and with $`\pi`$ and $`\sigma`$ computed for the rows $`\min(a_{ij},M)`$, whose sum is at least $`1-\omega`$. If $`1-\omega=d'M`$ with an integer $`d'\le n`$, then $`X`$ has $`d'`$ marked places.

*Proof.* With $`\theta=\frac M\rho`$ we have $`(a_{ij}-\theta z_i)_+\le(a_{ij}-M)_++(M-\theta z_i)_+`$. So $`\beta_j\le\omega+\frac M\rho(1+S)`$. In the definitions of $`S`$ and $`\mathcal G`$ use the smaller numbers $`\sum_F\min(a_{ij},M)`$ for $`z_i`$. All steps stay true, and one exchange changes these numbers by at most $`M`$. Lowering entries until the sum is exactly $`1-\omega`$ only increases the convex functions. ∎
