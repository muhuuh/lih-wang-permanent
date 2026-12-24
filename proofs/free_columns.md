# A few free columns

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

Here a few columns of $`A`$ are arbitrary. All other entries must be small compared with the mass that their row has left outside these columns. There are two kinds of free columns. The columns in $`K_1`$ carry a large part of $`H(A)`$, and they are treated first. The columns in $`K_2`$ may be many, but together they carry only a small share of $`H(A)`$, and they are treated last.

## 1. Results

Let $`A`$ be doubly stochastic of order $`n`$. For a set $`K_1`$ of $`k_1`$ columns let $`r_i=1-\sum_{j\in K_1}a_{ij}`$. We say that $`A`$ belongs to the class $`(k_1,k_2,\kappa,d)`$ if there are disjoint sets $`K_1`$ and $`K_2`$ of $`k_1`$ and $`k_2`$ columns such that

- $`a_{ij}\le\frac{r_i}d`$ for every column $`j`$ outside $`K_1\cup K_2`$, and
- the columns of $`K_2`$ carry together at most the share $`\kappa`$ of $`H(A)`$, that is $`\sum_{j\in K_2}H_j\le\kappa H(A)`$ with $`H_j`$ from [A few rows or columns](few_lines.md).

There is no other condition on the entries in $`K_1`$ and $`K_2`$.

**Theorem 1.** (LW) holds for all $`0\le t\le\frac12`$ if $`A`$ or $`A^\top`$ belongs to one of these classes:

| orders | $`k_1`$ | $`k_2`$ | $`\kappa`$ | $`d`$ |
|---|---|---|---|---|
| every $`n\ge1000`$ | 0 | at most $`.05n`$ | .23 | 300 |
| every $`n\ge1000`$ | 0 | at most $`.01n`$ | .09 | 100 |
| every $`n\ge1000`$ | 1 | at most $`.03n`$ | .09 | 300 |
| every $`n\ge1000`$ | 1 | 0 | – | 206 |
| every $`n\ge10^4`$ | 0 | at most $`.05n`$ | .29 | 1000 |
| every $`n\ge10^4`$ | 1 | at most $`.03n`$ | .25 | 1000 |
| every $`n\ge10^4`$ | 1 | 0 | – | 196 |
| every $`n\ge10^6`$ | 3 | at most $`.001n`$ | .25 | 3000 |
| $`n=1000`$ | 0 | 50 | .25 | 300 |
| $`n=1000`$ | 1 | 100 | .16 | 400 |
| $`n=1000`$ | 2 | 200 | .10 | 500 |
| 105 to 150 | 0 | at most $`.05n`$ | .12 | 100 |
| 151 to 999 | 0 | at most $`.05n`$ | .115 | 100 |
| 210 to 999 | 0 | at most $`.05n`$ | .224 | 200 |
| 315 to 999 | 0 | at most $`.05n`$ | .262 | 300 |
| 151 to 200 | 1 | at most $`.03n`$ | .026 | 100 |
| 207 to 999 | 1 | at most $`.03n`$ | .100 | 200 |
| 310 to 999 | 1 | at most $`.03n`$ | .185 | 300 |
| $`n=60`$ | 1 | 0 | – | 48 |
| $`n=80`$ | 1 | 0 | – | 61 |
| $`n=80`$ | 2 | 0 | – | 63 |
| $`n=151`$ | 1 | 0 | – | 97 |
| $`n=151`$ | 3 | 0 | – | 113 |

A larger $`d`$ is allowed as long as there are at least $`d`$ other columns. Zero entries are allowed.

**Theorem 2.** Let $`n\ge11`$, let $`c(n)`$ be the constant of [Proposition 6](enough.md#6-constants-for-every-order-from-11-up), and let $`S`$ be a set of $`k\lt n`$ rows or of $`k`$ columns with

```math
\sum_{i\in S}H_i\ \ge\ c(n)\,H(A)+\frac{k(k-1)}{4n(n-k)} .
```

Then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$. There is no condition on the other entries. For one row or column the last term is $`0`$, so it is enough that one line carries the share $`c(n)`$ of $`H(A)`$.

*Proof of Theorem 2.* By [Proposition 2 there](few_lines.md) with $`E(n,k)\le\frac{k(k-1)}{4n(n-k)}`$, $`\log P(A)\ge c(n)H(A)`$. This is enough between the two zones. In the zones use Theorems 3 and 4 of the [introduction](../part0_intro.md). For the bound of $`E(n,k)`$ note that $`g(n)-g(m)\le\frac12\log\frac{(n-1)m}{n(m-1)}\le\frac{n-m}{2n(m-1)}`$ for the function $`g`$ there, and $`m-1\ge n-k`$ in the sum over $`m`$. ∎

The rest of this page proves Theorem 1. The loss that the free columns cause is real. If $`K_1`$ is the single column $`(\frac12,\frac12,0,\dots,0)`$, the permanent depends on the rows $`1`$ and $`2`$ of the other columns only through their sum, but $`H(A)`$ sees their difference.

## 2. Notation

Let first $`A\gt0`$. The columns are split into $`K_1`$, $`K_2`$ and the set $`\Lambda`$ of the $`N=n-k_1-k_2`$ light columns. For $`c\notin K_1`$ put $`x_{ic}=\frac{a_{ic}}{r_i}`$, so $`\sum_{c\notin K_1}x_{ic}=1`$. Let $`M=\frac1d`$, so $`x_{ic}\le M`$ for light $`c`$, and $`d\le N`$.

The set $`F'`$ of $`l'`$ light columns is still free, $`L=\Lambda\setminus F'`$ is active, $`T=K_1\cup L`$, $`F=K_2\cup F'`$, $`l=k_2+l'\ge1`$, $`m=l+1`$, $`u=\frac1m`$, $`\alpha=\frac lm`$. Let $`z_i`$ be the mass of $`F`$ in the row $`i`$ and $`\zeta_i=\frac{z_i}{r_i}`$. For $`M\lt \rho\le\frac l{N+k_2}`$ put

```math
\mathcal G=\lbrace i:\zeta_i\ge\rho\rbrace ,\qquad S=\sum_i(\rho-\zeta_i)_+ .
```

The rest of the notation is that of the [backward step](backward_step_general.md).

## 3. The laws after some rows are removed

The child law, the injection of $`T`$ with largest entropy, has product weights $`w`$. For a set $`I`$ of at most $`k_1`$ rows let $`p_I`$ be the normalized generating polynomial of the unused rows for the injections of $`L`$ into the rows outside $`I`$. No column of $`K_1`$ takes part. Let $`z^I_b`$ be its free marginals and $`p^I_{bc}`$ its edge marginals. For $`c\in L`$ let $`p_{I,c}`$, $`s^{I,c}`$ and $`t^{I,c}`$ be the same without the column $`c`$, with $`t\propto w_{\cdot c}`$ and $`s\cdot t=1`$. Put

```math
g_b^{I,c}=1-\frac{z^I_b}{s^{I,c}_b}=\frac{(C_{p_{I,c}}t)_b}{s_b},\qquad\theta=\max_{|I|\le k_1,\ c\in L}\lambda_{\max}(t^{I,c}),\qquad q=(1-\theta)^{k_1} .
```

**Lemma A.** Let $`|I|\lt k_1`$, $`i\notin I`$, $`b\notin I\cup\lbrace i\rbrace`$ and $`c\in L`$. Then

1. $`0\le g_b^{I,c}\le\theta`$, also for $`|I|=k_1`$,
2. $`(1-\theta)z^I_b\le z^{I\cup i}_b\le z^I_b`$,
3. $`R^I_{bc}:=\frac{p^I_{bc}}{z^I_b}`$ satisfies $`R^I_{bc}\le R^{I\cup i}_{bc}\le\frac{R^I_{bc}}{1-\theta}`$.

*Proof.* (1) By the theorem of Helton and Vinnikov there are symmetric matrices $`X,Y`$ with $`p(v\mathbf1-at-be_b)=\det(v-aX-bY)`$. Then $`C_p(t,e_b)=\mathrm{tr}\,XY`$, $`Y\succeq0`$, $`\mathrm{tr}\,Y=s_b`$ and $`0\preceq X\preceq\lambda_{\max}(t)`$. (2) On the right: different unused indicators have covariance at most $`0`$. On the left look at the row $`i`$ under $`p_I`$. With probability $`z^I_i`$ it is free, and the rest has the law $`p_{I\cup i}`$. With probability $`p^I_{ic'}`$ it is used by $`c'\in L`$, and the rest has the law $`p_{I\cup i,c'}`$, whose free marginal at $`b`$ is at most $`\frac{z^{I\cup i}_b}{1-\theta}`$ by (1). Add. (3) We have $`R^I_{bc}=\frac{w_{bc}}{N^I}`$, where $`N^I`$ is the sum over the rows $`b'\notin I\cup b`$ of $`w_{b'c}\Pr(b'\text{ free for }L\setminus c\text{ on the rows outside }I\cup b)`$. Making the row $`i`$ free and removing it multiplies $`N^I`$ by $`1-g`$, where $`g`$ is the number of (1) for the law $`p_{I\cup b,c}`$. ∎

Let $`U`$ be the set of the rows not used by $`K_1`$ under the child law and $`\kappa`$ its law, and $`I`$ the complement of $`U`$. Then $`z_b`$ is the sum of $`\kappa(U)z^I_b`$, and $`a_{bc}`$ the sum of $`\kappa(U)p^I_{bc}`$, over the $`U`$ that contain $`b`$, and $`\Pr(b\in U)=r_b`$. So $`\zeta_b`$ is a mean of the $`z^I_b`$, and $`\frac{x_{bc}}{\zeta_b}`$ is a mean of the $`R^I_{bc}`$. With Lemma A, for all $`|I|\le k_1`$ and $`b\notin I`$

```math
q\,\zeta_b\le z^I_b\le\frac{\zeta_b}q,\qquad R^I_{bc}\le\frac{x_{bc}}{q\,\zeta_b} .\qquad\text{(1)}
```

**Lemma B.** Let $`\theta_*\lt1`$, $`q_*=(1-\theta_*)^{k_1}`$, $`\theta_*\gt \frac1{l+1}`$ and $`\theta_*q_*\gt \frac M\rho\bigl(1+\frac S{q_*}\bigr)`$. Then $`\theta\lt \theta_*`$. Moreover, with $`x=\frac M{\rho q}`$, for all $`|I|\le k_1`$ and $`c\in L`$

```math
x+\sum_b(p^I_{bc}-xz^I_b)_+\ \le\ \frac M{\rho q}+\frac{MS}{\rho q^2} .
```

*Proof.* By (1) $`(p^I_{bc}-xz^I_b)_+\le\frac{z^I_b}q\bigl(\frac{x_{bc}}{\zeta_b}-\frac M\rho\bigr)_+\le\frac{(x_{bc}-\frac M\rho\zeta_b)_+}{q^2}\le\frac M{\rho q^2}(\rho-\zeta_b)_+`$. The sum is the second claim. By Lemma 1 of the backward step its left side is at least $`\lambda_{\max}(t^{I,c})`$, so $`\theta q\le\frac M\rho(1+\frac Sq)`$. Now move along $`A_y=(1-y)J+yA`$ with $`T`$ fixed. In the row $`i`$ all $`x_{ic}(A_y)`$ are mixtures $`(1-w)\frac1{N+k_2}+wx_{ic}`$ with one $`w\in[0,1]`$ for the row. So the condition $`x_{ic}\le M`$ stays true, and $`S(A_y)\le S(A)`$ because $`\rho\le\frac l{N+k_2}`$. The number $`\theta`$ is continuous in $`y`$, and at $`J`$ it is $`\frac1{l+1}\lt \theta_*`$. If it reached $`\theta_*`$, this would contradict the assumption on $`\theta_*`$. ∎

From now on $`\theta`$ and $`q`$ denote these bounds. Put $`\rho'=\rho q`$ and $`S'=Sq`$. By (1) $`\sum_b(\rho'-z^I_b)_+\le S'`$. Let $`\frac72\theta\lt1`$ and

```math
K'=\frac{2(1-\rho'+S')}{\rho'(1-\frac72\theta)},\qquad g=2\theta\sqrt{\frac{(1-\rho')(1-\rho'+S')}{\rho'(1-\frac72\theta)}},\qquad\lambda_0=\Bigl(\sqrt{1+\tfrac{g^2}4}-\tfrac g2\Bigr)^2 .
```

The proof of Theorem 1 of the backward step works for $`p_I`$ with $`\theta`$ in place of $`\beta`$. So for $`|I|=k_1`$ and all $`x`$

```math
C_{p_I}[x]\ \ge\ \lambda_0\sum_{b\in U\cap\mathcal G}(z^I_b)^2x_b^2 .\qquad\text{(2)}
```

**Lemma C.** Let $`I`$ be a set of $`r-1`$ rows, $`1\le r\le k_1+1`$, and $`K_r`$ a set of at most $`k_1-r+1`$ columns of $`K_1`$. Let $`f`$ be the normalized polynomial for the injections of $`K_r\cup L`$ into the rows outside $`I`$ with the weights $`w`$, and $`g_b^c`$ the numbers as above for $`c\in L`$. Then $`\lambda_{\max}(t^c)\le\theta`$, $`0\le g_b^c\le\theta`$ and $`\sum_{c\in L}g_b^c\le\frac{K'}2`$ for every row $`b\notin I`$.

*Proof.* Given the rows used by $`K_r`$, the law is one of the $`p_{I'}`$ with $`|I'|\le k_1`$. So the marginals of $`f`$ are means of theirs. As $`y\mapsto y_+`$ is convex, the bound of Lemma B holds for $`f`$ too, and the first two claims follow as before. By Lemma 2 of the backward step, for $`\Delta_c=C_{f_c}-C_f`$ we have $`\sum_{c\in L}\Delta_c\preceq\frac{2\lambda_{\max}(\tau)}{1-\frac72\theta}C_f`$ with $`\tau=\sum_{c\in L}t^c`$. If $`r'_i`$ is $`1`$ minus the mass of $`K_r`$ in the row $`i`$, then $`z_i\tau_i\le r'_i-z_i`$, and $`\rho'r'_i-z_i`$ is a mean of numbers $`\rho'-z^{I'}_i`$. So $`\lambda_{\max}(\tau)\le\frac{1-\rho'+S'}{\rho'}`$ and $`\sum_c\Delta_c\preceq K'C_f`$. The polynomials are multiaffine, so $`C_f[e_b]=z_b^2`$ and $`C_{f_c}[e_b]=(s^c_b)^2`$. Hence $`\sum_c2z_b(s^c_b-z_b)\le K'z_b^2`$, and $`g_b^c\le\frac{s^c_b-z_b}{z_b}`$. ∎

## 4. The step of a light column

Let $`j\in L`$ and $`f,f_j,s,t,C_j`$, $`b=t-u\mathbf1`$, $`Q_j=C_j[b]`$ as in the backward step for the full law of $`T`$. Let $`\kappa_j`$ be the law of the set $`U`$ of rows not used by $`K_1`$ under $`f_j`$, and $`\tau_U=t\cdot s^{I,j}`$. Then $`\sum_U\kappa_j(U)\tau_U=1`$ and $`\kappa(U)=\kappa_j(U)\tau_U`$.

**Lemma D.** Let $`V_j=\mathrm{Var}_{\kappa_j}(\tau_U)`$. Then $`Q_j=\sum_U\kappa_j(U)C_{p_{I,j}}[b]-V_j`$ and

```math
\sum_U\kappa_j(U)C_{p_{I,j}}[b]\ \ge\ \frac{\lambda_0}{1+V_j}\sum_{i\in\mathcal G}z_i^2b_i^2 .
```

*Proof.* $`f_j=\sum\kappa_j(U)p_{I,j}`$. Since $`b\cdot s^{I,j}=\tau_U-1`$, the second derivative of $`p_{I,j}`$ at $`\mathbf1`$ in the direction $`b`$ is $`(\tau_U-1)^2-C_{p_{I,j}}[b]`$. Add; the mean of $`\tau_U-1`$ is $`0`$. For the second claim use $`C_{p_{I,j}}\succeq C_{p_I}`$, (2) and Cauchy's inequality $`z_i^2=\bigl(\sum\kappa_j\tau_U\mathbf1_{i\in U}z^I_i\bigr)^2\le\sum\kappa_j\tau_U^2\cdot\sum\kappa_j\mathbf1_{i\in U}(z^I_i)^2`$ with $`\sum\kappa_j\tau_U^2=1+V_j`$. ∎

**Lemma E (the price of the free columns).** $`V_j\le\bar V=\frac{(1-q)^2}{4q}`$ and $`\sum_{j\in L}V_j\le|L|\,W`$ with

```math
W=\frac{k_1}{q(1-\theta)}\cdot\begin{cases}y(\theta-y)&\text{if }y\lt \frac\theta2,\\[2pt]\frac{\theta^2}4&\text{otherwise,}\end{cases}\qquad y=\frac{K'}{2|L|} .
```

*Proof.* If one more row $`i`$ is removed, $`t\cdot s`$ is multiplied by $`1-g_i\in[1-\theta,1]`$. So all $`\tau_U`$ lie in $`[q\tau_0,\tau_0]`$, where $`\tau_0`$ belongs to no removed row. Their mean is $`1`$, so $`\tau_0\le\frac1q`$ and $`V_j\le(\tau_0-1)(1-q\tau_0)\le\frac{(1-q)^2}{4q}`$.

Number $`K_1=\lbrace h_1,\dots,h_{k_1}\rbrace`$, let $`i_1,\dots,i_{k_1}`$ be their rows and $`M_r=E_{\kappa_j}[\tau_U\mid i_1,\dots,i_r]`$. Then $`V_j=\sum_rE\,\mathrm{Var}(M_r\mid i_1,\dots,i_{r-1})`$. Fix $`r`$ and $`i_1,\dots,i_{r-1}`$, and let $`f'`$ be the law of $`\lbrace h_{r+1},\dots,h_{k_1}\rbrace \cup L`$ on the other rows. Given also $`i_r=i`$, one row is removed, so $`M_r=\tau'(1-g_i^j)`$ with $`\tau'\le\tau_0\le\frac1q`$ and with the numbers $`g`$ of Lemma C for $`f'`$. For the child law $`\kappa(i_1,\dots,i_r)=\kappa_j(i_1,\dots,i_r)M_r`$. So for every constant $`c`$

```math
E_{\kappa_j}\mathrm{Var}(M_r\mid\cdot)\ \le\ \sum\kappa(i_1,\dots,i_r)\frac{\tau'}{1-g}(g_{i_r}^j-c)^2\ \le\ \frac1{q(1-\theta)}\sum\kappa(i_1,\dots,i_r)(g_{i_r}^j-c)^2 .
```

The law $`\kappa`$ does not depend on $`j`$. For $`c\le\frac\theta2`$ Lemma C gives $`\sum_j(g^j-c)^2\le(\theta-2c)\frac{K'}2+|L|c^2`$. Take $`c=\min(y,\frac\theta2)`$ and add over $`r`$. ∎

**Proposition 3 (one step).** With $`b_1=\frac M\rho(1+S)`$, $`L_0=1-\frac23(b_1-u)_+`$ and $`c(S)=\Bigl(\frac{1+\bar V}{\lambda_0L_0}+M(1+\frac M\rho)^2\Bigr)^{-1}`$

```math
G(B_T)-G(B_{T\setminus j})\ \ge\ \frac{\alpha^2}2c(S)\sum_{i\in\mathcal G}\Bigl(a_{ij}-\frac{z_i}l\Bigr)^2-\frac{V_j}2 .\qquad\text{(3)}
```

*Proof.* As for Theorem 2 of the backward step. With $`x=\frac M\rho`$ the largest root for $`f_j`$ is at most $`x+\sum_i(a_{ij}-xz_i)_+\le b_1`$, since $`a_{ij}-xz_i=r_i(x_{ij}-x\zeta_i)`$. So the first part of the step is at least $`\frac{L_0}2Q_j\ge\frac{L_0}2\bigl[\frac{\lambda_0}{1+\bar V}\sum_{\mathcal G}z_i^2b_i^2-V_j\bigr]`$. The Bernoulli part is treated row by row as before, with $`a_{ij}\le M`$ and $`\frac{a_{ij}}{z_i}\le\frac M\rho`$ in $`\mathcal G`$. ∎

## 5. The sum over all levels

For every level put $`c(S)=W(S)=0`$ where one of the conditions fails; there the step is still nonnegative. Let $`c_0,c_1,W_0,W_1\ge0`$ with $`c(S)\ge c_0-c_1S`$ and $`W(S)\le W_0+W_1S`$ for all $`S\ge0`$. Let $`F''`$ be a uniform $`l'`$-subset of $`\Lambda`$, $`\pi\ge\Pr(\zeta_i(F'')\lt \rho+M)`$ for every row and $`\sigma\ge E\sum_i(\rho+M-\zeta_i(F''))_+`$. Put

```math
\chi=\frac{N-1}N\Bigl(1+\frac{2l'}{l(N-1)}+\frac{l'(N-l')}{l^2(N-1)}\Bigr),\qquad w=c_0\pi+c_1\sigma,
```

```math
a_{l'}=\alpha^2\Bigl[c_0\chi-2w\Bigl(\frac{l'}l+\frac{k_2(N-1)}{2lN}\Bigr)\Bigr],\qquad e_{l'}=\frac{\alpha^2w}l,\qquad f_{l'}=\frac{W_0+W_1\sigma}2 ,
```

or $`a_{l'}=e_{l'}=f_{l'}=0`$ for a level that is left out. Let $`\mathcal A=\frac1{N-1}\sum a_{l'}\ge0`$, $`\mathcal E=\sum e_{l'}`$, $`\mathcal F=\sum f_{l'}`$, $`k=k_1+k_2`$, and let $`H_{K_1},H_{K_2},H_\Lambda`$ be the parts of $`H(A)`$ in the three sets of columns.

**Theorem 4.**

```math
\log P(A)\ \ge\ H_{K_1}\Bigl(1-\frac{k\mathcal A}N\Bigr)-\frac{k\mathcal A}NH_{K_2}+(1-M)\mathcal A\,H_\Lambda-\Bigl(H_{K_2}+\frac{k_2}N\Bigr)\mathcal E-\mathcal F-\frac{k_1(k_1-1)}{4n(n-k_1)} .\qquad\text{(4)}
```

Zero entries are allowed, and the same holds for rows.

*Proof.* *Order.* Take first $`K_1`$, then $`\Lambda`$ in a uniform random order, then $`K_2`$. $`G(A)`$ is $`G(B_{K_1})`$ plus the sum of the steps, and every step is nonnegative. Leave out the steps of $`K_2`$. As in the proof of Theorem 2 $`G(B_{K_1})\ge H_{K_1}-\frac{k_1(k_1-1)}{4n(n-k_1)}`$, by [Random partial matchings](matching.md).

*One level.* Let $`D=|a_j-\frac zl|^2=D_{\mathcal G}+D_{\mathcal R}`$. By (3) and Lemma E the mean step is at least $`\frac{\alpha^2}2[c_0E\,D-c_0E\,D_{\mathcal R}-c_1E(SD)]-\frac{W_0+W_1E\,S}2`$. Let $`\bar a`$ be the mean of the light columns, $`y_c=a_c-\bar a`$, $`v_\Lambda=\sum_{c\in\Lambda}|y_c|^2`$ and $`g_h=a_h-\bar a`$ for $`h\in K_2`$. Then $`a_j-\frac zl=[y_j-\frac1l\sum_{F'}y_c]-\frac1l\sum_{K_2}g_h`$. The bracket has mean $`0`$, so $`E\,D`$ is at least its mean square, which is $`\frac{\chi v_\Lambda}{N-1}`$ by sampling without replacement.

*Rows with little free mass.* By Jensen's inequality $`(a_{ij}-\frac{z_i}l)^2\le\frac1l\sum_{c\in F}(a_{ij}-a_{ic})^2`$. For a pair $`j,c`$ of light columns the conditional law of $`F'`$ is within one exchange of $`F''`$, and an exchange changes every $`\zeta_i`$ by at most $`M`$. For $`c\in K_2`$ the only condition is $`j\in L`$, again one exchange. The mean of $`|a_j-a_c|^2`$ is $`\frac{2v_\Lambda}{N-1}`$ for light $`c`$ and $`\frac{v_\Lambda}N+|g_c|^2`$ for $`c\in K_2`$. So $`E\,D_{\mathcal R}\le\frac\pi lQ`$ and $`E(SD)\le\frac\sigma lQ`$ with $`Q=\frac{2l'v_\Lambda}{N-1}+\frac{k_2v_\Lambda}N+\sum_{K_2}|g_h|^2`$. Finally $`\sum_{K_2}|g_h|^2\le\sum_{K_2}|a_h|^2+\frac{k_2}N\le2H_{K_2}+\frac{2k_2}N`$. Together the mean step is at least $`\frac{v_\Lambda}{2(N-1)}a_{l'}-e_{l'}(H_{K_2}+\frac{k_2}N)-f_{l'}`$.

*From $`v_\Lambda`$ to $`H_\Lambda`$.* Let $`s_i`$ be the mass of $`K_1\cup K_2`$ in the row $`i`$. Then $`\sum_i\sum_{c\in\Lambda}(a_{ic}-\frac1n)^2=v_\Lambda+\frac1N\sum_i(s_i-\frac kn)^2`$, and the last sum is at most $`2k(H_{K_1}+H_{K_2})`$ by Cauchy's inequality. As $`a_{ic}\le M`$, $`H_\Lambda\le\frac1{2(1-M)}\sum(a_{ic}-\frac1n)^2`$. So $`v_\Lambda\ge2(1-M)H_\Lambda-\frac{2k}N(H_{K_1}+H_{K_2})`$. Add all levels.

*Zeros.* The class is kept under mixing with $`J`$, and all terms are continuous. ∎

**Lemma 5 ($`\pi`$ and $`\sigma`$).** Let $`\rho=iM`$ with an integer $`i`$, and let $`X`$ be the number of hits of $`d`$ marked light places by $`l'`$ draws from the $`N`$ light columns. Then

```math
\pi=\min_{c'\gt i+1}\frac{E(c'-X)_+}{c'-i-1},\qquad\sigma=\min\Bigl\lbrace nM\,E(i+1-X)_+,\ B'\sup_{0\lt b\le M}\frac{\min(M\,E(i+1-X)_+,\psi(b))}b\Bigr\rbrace
```

may be used, with $`p=\frac{l'}N`$, $`\psi(b)=\inf_{t\gt0}\frac1te^{t(\rho+M-p)+\frac{pt^2b}2-1}`$, $`B'=1+2H`$ for $`k_1=0`$ and $`B'=\min_{0\lt r_0\lt1}\bigl[\frac{1+2H}{r_0^2}+\frac{k_1M}{1-r_0}\bigr]`$ for $`k_1\ge1`$. $`X`$ may be replaced by a binomial variable with $`d`$ trials and probability $`p`$. In $`\psi`$ the number $`\frac p2`$ may be replaced by half the largest value of $`q'(1-q')`$ over $`q'=\frac{pe^{-x}}{1-p+pe^{-x}}`$, $`0\le x\le\frac td`$.

*Proof.* $`E(c'-\frac{\zeta_i}M)_+`$ is convex in the row $`(\sum_{K_2}x_{ih},(x_{ic})_{c\in\Lambda})`$ and falls in each entry. At a vertex of the set of these rows $`e`$ light entries are equal to $`M`$, and the mass in $`K_2`$ is $`(d-e)M`$. There $`\frac{\zeta_i}M`$ is $`d-e`$ plus the number of hits of $`e`$ places, so at least the number of hits of $`d`$ places. This gives the terms with $`X`$. The other term is proved as Lemma 4 for [small entries](small_entries.md#1-the-average-over-one-level); mass in $`K_2`$ only lowers it. Rows with $`r_i\ge r_0`$ have $`\sum_cx_{ic}^2\le r_0^{-2}\sum_ca_{ic}^2`$, and at most $`\frac{k_1}{1-r_0}`$ rows have $`r_i\lt r_0`$, each with $`\sum_cx_{ic}^2\le M`$. For the last claim note that the indicators of the free columns are negatively associated [JP], so $`E\,e^{-tZ}\le\prod(1-p+pe^{-ty_c})`$, and $`\log(1-p+pe^{-x})+px`$ has the second derivative $`q'(1-q')`$. ∎

## 6. Proof of Theorem 1

In (4) the right side falls in $`H_{K_2}`$, so take $`H_{K_2}=\kappa H`$. It is linear in $`(H,H_{K_1})`$. If $`H_{K_1}\ge c(n)H+\frac{k_1(k_1-1)}{4n(n-k_1)}`$, Theorem 2 is enough. So on a cell for $`H`$ only corner points have to be checked. Moreover $`\sum_{c\in\Lambda}\sum_ia_{ic}^2\le\frac Nd`$ gives $`H_\Lambda\le\frac{\frac Nd-\frac Nn}{2(1-\frac1d)}`$.

**All $`n\ge n_1`$ at once.** Let $`k_2\le\varepsilon n`$. On the block $`p_j\le\frac{l'}N\lt p_{j+1}`$ of a grid use one $`\rho=\frac{i_j}d\le p_j`$ and numbers that are certified at $`p_j`$ with a binomial $`X`$. They stay valid for larger $`p`$, as shown for [small entries](small_entries.md#2-all-orders-from-1000-up-at-once). Let $`F_j=c_0-2w_j`$. Blocks with $`F_j\lt0`$ are left out, and there $`F_j`$ is replaced by $`0`$. For the others, because of $`\chi\ge\frac{N-1}N`$, $`\frac{l'}l+\frac{k_2(N-1)}{2lN}\le1`$ and $`\alpha^2\ge1-\frac2{l'+1}`$ we have $`a_{l'}\ge F_j(1-\frac2{l'+1})-\frac1N`$. Replace $`F`$ by its largest nondecreasing minorant, and $`w`$ and $`U=\frac{k_1\theta K'}{2q(1-\theta)}`$, for which $`W\le\frac U{|L|}`$, by their smallest nonincreasing majorants. Then the sums over the levels are bounded by integrals over the grid and error terms that fall in $`N`$. For $`k_1\ge1`$ the last $`1\,\%`$ of the levels is left out. The numbers $`\frac kN`$ and $`\frac{k_2}N`$ are largest at $`n_1`$. So one computation for $`n_1`$ is valid for all $`n\ge n_1`$.

The programs [free_columns.py](../programs/classes/free_columns.py) and [one_free_column.py](../programs/classes/one_free_column.py) evaluate this in interval arithmetic, and [free_columns_orders.py](../programs/classes/free_columns_orders.py) does it for the rows with $`n\lt1000`$ in double precision with a proved rounding allowance. They compare it with the constants of [what is enough](enough.md) on cells of $`H`$. The smallest margin is $`.00015`$. Every row of the table was confirmed by a second program. ∎
