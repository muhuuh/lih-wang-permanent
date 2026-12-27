# Part 11. The orders 81 to 99

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

## 11.1 Statement

(LW) is the inequality

```math
\mathrm{per}\big((1-t)J+tA\big)\le(1-t)\mathrm{per}\,J+t\,\mathrm{per}\,A\qquad(0\le t\le\tfrac12),\qquad\text{(LW)}
```

where $`J`$ is the $`n\times n`$ matrix with all entries $`1/n`$.

**Theorem 11.1.** (LW) holds for every order $`81\le n\le99`$, every doubly stochastic $`A`$ of order $`n`$ and every $`0\le t\le\frac12`$.

Together with [part 10](part10_orders_100_to_4299.md) and [part 6](part6_large_orders.md) this proves (LW) for **every order from 81 up**. [Part 12](part12_orders_47_to_80.md) adds the orders 47 to 80. This page does not use part 12. There is no condition on the entries, and zeros are allowed. The proof is computer-assisted. Section 11.9 says what is computed and with which rounding.

**Plan.** The proof is the one of part 10 with sharper estimates, and this page assumes that part 10 has been read. As there, the columns of $`A`$ are put in one after the other, in random order. The gain of a step grows with the number $`F_h`$ of the new column, and the sum of these numbers is bounded from below by the squared lengths of the columns. Five things are new.

1. In the bound for the pairs of columns the overlap of a column with the other active columns is used exactly, and not only an upper bound for it (Lemma 11.2(a)).
2. A second bound for the pairs also works when only two columns are free (Lemma 11.2(b)). So one more step counts.
3. The number $`\sigma_h`$, which compares a column with the average of the free columns, is not replaced by its largest value. It depends on the random order, and its mean and its variance are known (Lemma 11.4 and Proposition 11.5).
4. The variance is bounded by the squared lengths of the columns (Lemma 11.6).
5. If $`v`$ is known, a smaller lower bound for $`\mathrm{per}\,A`$ is enough (Proposition 11.10).

After that only the squared length and the entropy of each column are left, as in part 10, and a computer answers the remaining question for each order.

## 11.2 Notation

We use the notation of [part 10](part10_orders_100_to_4299.md), with the following reminders. The columns of $`A`$ are $`a_1,\dots,a_n`$, $`\delta_h=\|a_h\|^2`$ and $`v=\|A-J\|^2=\sum_h\delta_h-1`$. By (10.1) only matrices with

```math
v\gt V_1(n),\qquad H(A)\lt H_1(n)
```

are left. The function $`\mathrm{need}`$ for the orders 81 to 99 is made in the same way as in section 10.2, and its values are in the file [requirement_81_99.json](programs/enough/requirement_81_99.json). In sections 11.3 to 11.6 $`A`$ is positive. $`T`$ is the set of the active columns, $`ℱ`$ the set of the free columns, $`l=|ℱ|`$, $`z=\sum_{j\inℱ}a_j`$, $`e=\frac1{l+1}`$, $`\alpha=\frac l{l+1}`$ and $`\kappa=\frac1l`$. The numbers $`F_h`$, $`\sigma_h=\delta_h-\frac1la_h^\top z`$ and $`X_{hc}`$ are those of section 10.4, with

```math
\sigma_h=F_h+\sum_{c\in T}X_{hc},\qquad X_{hc}\le\tfrac1l\,a_h^\top a_c\quad(h\ne c),\qquad X_{hh}=0 .
```

$`D(\delta)=\frac{(1+\kappa)\delta}{(1-\kappa)(1-2\kappa)}`$ is the function in (10.7), and for $`l\ge3`$ we put

```math
b_l=\frac{4\kappa+2\kappa^3}{(1-\kappa)(1-2\kappa)},\qquad\text{so that }B(\delta)=b_l\,(1-\delta)\text{ in (10.7)}.
```

**The overlap.** For $`h\in T`$ let $`W_h=\sum_{c\in T,\,c\ne h}a_h^\top a_c\ge0`$. All row sums of $`A`$ are 1, so $`\sum_{c\in T}a_c=𝟏-z`$, and $`a_h^\top z=l(\delta_h-\sigma_h)`$. Therefore

```math
W_h=1-\delta_h-a_h^\top z=1-\delta_h-l\,(\delta_h-\sigma_h) .\qquad\text{(11.1)}
```

Since $`W_h\ge0`$ and $`a_h^\top z\ge0`$,

```math
\delta_h-\frac{1-\delta_h}l\ \le\ \sigma_h\ \le\ \delta_h .\qquad\text{(11.2)}
```

## 11.3 The pairs, with the exact overlap

**Lemma 11.2.** Let $`R\subset T`$, and let $`0\le\mu_h\le1`$ be numbers for $`h\in R`$.

(a) If $`l\ge3`$, then $`\displaystyle\sum_{h,c\in R}\mu_h\mu_cX_{hc}\le\sum_{h\in R}F_h\big(D(\delta_h)\,\mu_h^2+b_lW_h\,\mu_h\big)`$.

(b) If $`l\ge2`$, then $`\displaystyle\sum_{h,c\in R}\mu_h\mu_cX_{hc}\le\frac{l+1}{l-1}\sum_{h\in R}\mu_hF_h`$.

*Proof.* (a) This is the proof of Lemma 10.4 with one change in step 5. There $`\sum_{c\ne h}a_{ic}\mu_c`$ was bounded by $`1-a_{ih}`$. The sum runs over active columns, so it is at most $`1-z_i-a_{ih}`$. In the sum over the rows the factor $`\sum_ia_{ih}(1-a_{ih})=1-\delta_h`$ becomes $`\sum_ia_{ih}(1-z_i-a_{ih})=W_h`$, by (11.1). Nothing else changes.

(b) Fix a row $`i`$ and $`h\ne c`$ in $`R`$. We use the notation of the proofs of Lemmas 10.4 and 10.5, where (10.8), (10.9) and steps 2 and 3 of Lemma 10.5 hold for $`l\ge2`$. Write $`\xi=\xi_{hc}`$, so $`C_{hc}=e-\alpha\xi`$ and $`1-C_{hc}=\alpha(1+\xi)`$, and put

```math
\beta_1=Y_c-Q_{hc},\qquad\beta_2=Y_h-Q_{ch} .
```

By (10.8), $`K_{hc}[b]=C_{hc}+\alpha(1+\xi)\beta_1`$. The polynomial $`f_{hc}`$ has the degree $`l+1`$ and $`u_{hc}^\top a=u_{hc}^\top b=1`$. So

```math
E_{hc}[b]=K_{hc}[b]-e=\alpha\big((1+\xi)\beta_1-\xi\big),\qquad E_{hc}[a]=\alpha\big((1+\xi)\beta_2-\xi\big),\qquad E_{hc}(a,b)=C_{hc}-e=-\alpha\xi .
```

The form $`E_{hc}`$ is positive semidefinite. Hence $`\big((1+\xi)\beta_1-\xi\big)\big((1+\xi)\beta_2-\xi\big)\ge\xi^2`$. Since $`1+\xi\gt0`$, this is $`\xi(\beta_1+\beta_2)\le(1+\xi)\beta_1\beta_2\le\frac{1+\xi}4(\beta_1+\beta_2)^2`$.

In step 2 of Lemma 10.5 we have seen that $`\eta_{hc}=\beta_1-\xi\ge0`$ and $`\eta_{ch}=\beta_2-\xi\ge0`$. We claim

```math
2\,\xi_{hc}\ \le\ \frac{l+1}{l-1}\,(\eta_{hc}+\eta_{ch}) .
```

For $`\xi\le0`$ this is clear. For $`\xi\gt0`$ we have $`\beta_1+\beta_2\gt0`$, so $`\beta_1+\beta_2\ge\frac{4\xi}{1+\xi}`$ and

```math
\eta_{hc}+\eta_{ch}=\beta_1+\beta_2-2\xi\ \ge\ 2\xi\,\frac{1-\xi}{1+\xi}\ \ge\ 2\xi\,\frac{l-1}{l+1},
```

because $`\xi\le\frac1l`$ by Lemma 10.3(b).

Multiply the claim by $`a_{ih}a_{ic}\mu_h\mu_c`$ and sum over all ordered pairs $`h\ne c`$ in $`R`$ and all rows. The two terms on the right give the same sum. All $`\eta_{hc}`$ are nonnegative and $`\mu_h\le1`$, so

```math
\sum_{h,c\in R}\mu_h\mu_cX_{hc}\ \le\ \frac{l+1}{l-1}\sum_{c\in R}\mu_c\sum_ia_{ic}\sum_{h\in T,\,h\ne c}a_{ih}\,\eta_{hc} .
```

By steps 3 and 4 of Lemma 10.5 the double sum over $`i`$ and $`h`$ is at most $`F_c`$. $`\square`$

**Two pairs of constants.** For the rest of this page $`(D_h,B_h)`$ is one of the following two pairs, the same one for all columns of $`T`$:

```math
\text{pair 0 (only for }l\ge3):\ \ D_h=D(\delta_h),\ B_h=b_lW_h ;\qquad\text{pair 1 (for }l\ge2):\ \ D_h=0,\ B_h=\frac{l+1}{l-1} .
```

By Lemma 11.2, $`\sum_{h,c\in R}\mu_h\mu_cX_{hc}\le\sum_{h\in R}F_h(D_h\mu_h^2+B_h\mu_h)`$ in both cases.

**Lemma 11.3.** Let $`\frac12\le\vartheta\lt1`$, and put $`𝒦_h=1+D_h+B_h`$ and $`ℒ_h=(1+D_h)\vartheta^2+B_h\vartheta`$. Then

```math
\sum_{h\in T}\sigma_h\ \le\ \sum_{h\in T}\min\Big(𝒦_hF_h,\ \ ℒ_hF_h+2(1-\vartheta)\,\sigma_h,\ \ \sigma_h+\frac{W_h}l\Big) .\qquad\text{(11.3)}
```

*Proof.* Divide $`T`$ in any way into three sets $`G_1,G_2,G_3`$. Put $`R=G_1\cup G_2`$, $`\nu_h=0`$ on $`G_1`$ and $`\nu_h=1-\vartheta`$ on $`G_2`$, and $`\mu_h=1-\nu_h`$. As in the proof of Lemma 10.6, with $`G_3`$ in place of $`I`$, with Lemma 11.2 in place of Lemma 10.4, and with Lemma 10.5 for the set $`G_2`$,

```math
\sum_{h\in R}\sigma_h\ \le\ \sum_{h\in R}F_h\big[1+D_h\mu_h^2+B_h\mu_h-2\nu_h+\nu_h^2\big]+2\sum_{h\in R}\nu_h\sigma_h+\sum_{h\in R}(1-2\nu_h)\sum_{c\in G_3}X_{hc} .
```

The square bracket is $`𝒦_h`$ on $`G_1`$ and $`ℒ_h`$ on $`G_2`$. Because of $`\vartheta\ge\frac12`$ the factors $`1-2\nu_h`$ lie in $`[0,1]`$, and $`X_{hc}\le\frac1la_h^\top a_c`$. So the last sum is at most

```math
\frac1l\sum_{c\in G_3}\sum_{h\in R}a_h^\top a_c\ \le\ \frac1l\sum_{c\in G_3}W_c .
```

Add $`\sum_{h\in G_3}\sigma_h`$ on both sides. Now put every $`h`$ into the set for which its term is the smallest one. $`\square`$

The differences to Lemma 10.6 are $`W_h`$ in place of $`1-\delta_h`$, $`\sigma_h`$ in place of $`\delta_h`$, and the third term.

## 11.4 The gain of one level

All $`n`$ columns are put in in random order, and no columns are first. At the level $`l`$ the free set $`ℱ`$ is a uniformly distributed set of $`l`$ columns, $`T`$ contains the other $`n-l`$ columns, and the column $`h`$ that was put in last is uniformly distributed in $`T`$ when $`ℱ`$ is given (proof of Proposition 10.8). Let $`g_l`$ be the mean of its gain.

**Lemma 11.4.** Let $`1\le l\le n-1`$ and $`n\ge3`$. Under the condition $`h\in T`$ the number $`\sigma_h`$ has the mean and the variance

```math
m(\delta_h)=\frac{n\delta_h-1}{n-1},\qquad\mathrm{Var}(\sigma_h)=\frac{n-1-l}{l\,(n-2)}\Big[\frac{\Gamma_h}{n-1}-\Big(\frac{1-\delta_h}{n-1}\Big)^2\Big],\qquad\Gamma_h=\sum_{c\ne h}(a_h^\top a_c)^2 .
```

*Proof.* Under this condition $`ℱ`$ is a uniformly distributed set of $`l`$ of the other $`n-1`$ columns, and $`\delta_h-\sigma_h`$ is the mean of the $`l`$ numbers $`a_h^\top a_c`$, $`c\inℱ`$. All $`n-1`$ numbers $`a_h^\top a_c`$, $`c\ne h`$, have the sum $`a_h^\top(𝟏-a_h)=1-\delta_h`$. The mean of a sample is on average the mean of all numbers, so the mean of $`\sigma_h`$ is $`\delta_h-\frac{1-\delta_h}{n-1}=m(\delta_h)`$. For $`l`$ draws without replacement from $`n-1`$ numbers with the variance $`s^2`$ the mean of the sample has the variance $`\frac{s^2}l\cdot\frac{n-1-l}{n-2}`$. Here $`s^2`$ is the square bracket. $`\square`$

**A variable with a fixed range.** For $`\delta_h\lt1`$ define $`u_h`$ by

```math
\sigma_h=m(\delta_h)+(1-\delta_h)\,u_h .\qquad\text{(11.4)}
```

On this page $`u`$ is a number and not the vector of section 10.3. Put

```math
u_-=\frac1l-\frac1{n-1},\qquad u_+=\frac1{n-1} .
```

Since $`\delta_h-m(\delta_h)=\frac{1-\delta_h}{n-1}`$, the range (11.2) of $`\sigma_h`$ is exactly $`-u_-\le u_h\le u_+`$. It does not depend on $`\delta_h`$. The mean of $`u_h`$ is 0. By (11.1)

```math
W_h=(1-\delta_h)\,l\,(u_h+u_-),\qquad\sigma_h+\frac{W_h}l=m(\delta_h)+(1-\delta_h)(2u_h+u_-) .
```

**A concave function below $`\psi_l`$.** Let $`\hat\psi_l=\psi_l`$ for $`l\ge3`$. For $`l=2`$ the function $`\psi_2(F)`$ is concave as long as $`x=\frac23\sqrt F\le\frac12`$, that is for $`F\le\frac9{16}`$, and convex after that (see the formula for $`\psi_l'`$ in section 10.6). Let $`\hat\psi_2=\psi_2`$ on $`[0,\frac9{16}]`$, and let $`\hat\psi_2`$ be the tangent of $`\psi_2`$ at $`\frac9{16}`$ on $`[\frac9{16},1]`$. Its slope is $`\frac13\cdot\big[\frac32\cdot\frac34\big]^{-1}=\frac8{27}`$. So $`\hat\psi_l`$ is concave, it increases, and $`\hat\psi_l\le\psi_l`$.

**One column at one level.** Let $`2\le l\le n-1`$, $`\lambda\ge0`$, $`\frac12\le\vartheta\lt1`$ and $`\chi\ge0`$, and choose pair 0 or pair 1. For $`\frac1n\le\delta\le1`$ and $`-u_-\le u\le u_+`$ let $`D,B,𝒦,ℒ`$ be the numbers of section 11.3 for $`\delta_h=\delta`$ and $`W_h=(1-\delta)\,l\,(u+u_-)`$. Put

```math
ℳ(F,u)=\min\Big(𝒦F,\ \ ℒF+2(1-\vartheta)\big(m(\delta)+(1-\delta)u\big),\ \ m(\delta)+(1-\delta)(2u+u_-)\Big),
```

```math
\Phi_\delta(u)=\min_{(\delta-\frac{1-\delta}l)_+\le F\le1}\big[\hat\psi_l(F)-\lambda\,ℳ(F,u)\big]+\lambda(1-\delta)u+\chi(1-\delta)^2u^2 .\qquad\text{(11.5)}
```

Let $`\mathrm{conv}\,\Phi_\delta`$ be the largest convex function on $`[-u_-,u_+]`$ that is nowhere above $`\Phi_\delta`$. For $`\Gamma\ge0`$ put

```math
𝒱_l(\delta,\Gamma)=\frac{n-1-l}{l\,(n-2)}\Big[\frac\Gamma{n-1}-\Big(\frac{1-\delta}{n-1}\Big)^2\Big]_+,\qquad S_l(\delta,\Gamma)=\mathrm{conv}\,\Phi_\delta(0)-\chi\,𝒱_l(\delta,\Gamma) .\qquad\text{(11.6)}
```

$`S_l`$ depends also on $`\lambda,\vartheta,\chi`$ and on the choice of the pair.

**Proposition 11.5.** Let $`A`$ be positive and $`2\le l\le n-1`$. Let $`\bar\Gamma_h\ge\Gamma_h`$ for every column $`h`$. Then

```math
g_l\ \ge\ \lambda\,\frac v{n-1}+\frac1n\sum_{h=1}^nS_l(\delta_h,\bar\Gamma_h) .\qquad\text{(11.7)}
```

The numbers $`\lambda,\vartheta`$ and the pair are the same for all columns. The number $`\chi\ge0`$ may be different for every column.

*Proof.* Fix $`ℱ`$. By Lemma 10.7 the gain of $`h\in T`$ is at least $`\psi_l(F_h)\ge\hat\psi_l(F_h)`$. By (10.4) $`F_h`$ lies in the interval of (11.5). With (11.3) and (11.4)

```math
\sum_{h\in T}\hat\psi_l(F_h)\ \ge\ \sum_{h\in T}\big[\hat\psi_l(F_h)-\lambda\,ℳ_h(F_h,u_h)+\lambda\sigma_h\big]\ \ge\ \sum_{h\in T}\big[\lambda\,m(\delta_h)+\Phi_{\delta_h}(u_h)-\chi_h(1-\delta_h)^2u_h^2\big] .
```

Divide by $`n-l`$ and take the mean over $`ℱ`$. Every column $`h`$ lies in $`T`$ with the probability $`\frac{n-l}n`$. So $`g_l`$ is at least $`\frac1n`$ times the sum over all columns of the conditional mean of the square bracket, given $`h\in T`$. The conditional mean of $`u_h`$ is 0. By Jensen's inequality the mean of $`\Phi_{\delta_h}(u_h)`$ is at least $`\mathrm{conv}\,\Phi_{\delta_h}(0)`$. The mean of $`(1-\delta_h)^2u_h^2`$ is $`\mathrm{Var}(\sigma_h)\le𝒱_l(\delta_h,\bar\Gamma_h)`$. Finally $`\frac1n\sum_hm(\delta_h)=\frac{n(1+v)-n}{n(n-1)}=\frac v{n-1}`$. $`\square`$

For no first columns the bracket for the level $`l`$ in (10.16) is $`\lambda\frac v{n-1}+\frac1n\sum_hR_l(\delta_h;\lambda,\vartheta)`$. The new bound (11.7) has the same form, with $`S_l`$ in place of $`R_l`$. Both are lower bounds for the same number $`g_l`$. So in (10.16) with $`I=\emptyset`$ **every bracket may be replaced by (11.7), or by a mean of brackets of both kinds**, and the level $`l=2`$ may be used too.

## 11.5 The scalar products of the columns

For $`w\ge0`$ and $`x\ge0`$ let $`\omega_w(x)=x-\sqrt{wx}`$. This function is convex in $`x`$, $`\omega_w(w)=0`$, and it increases for $`x\ge\frac w4`$.

Let $`\delta_\ast=\frac{𝔡}n`$ with $`𝔡\gt1`$. As in section 10.9 a column is *heavy* if $`\delta_h\gt\delta_\ast`$, and *light* otherwise. Let $`I`$ be the set of the heavy columns, $`m=|I|`$, $`\tau v=\sum_{h\in I}(\delta_h-\frac1n)`$, and

```math
\Delta=\delta_\ast-\frac1n,\qquad\zeta=\sum_{h\in I}(\delta_h-\delta_\ast)=\tau v-m\Delta\ \ge\ 0,\qquad r_\ast=\frac{\omega_{1/n}(\delta_\ast)}\Delta .
```

For a column $`h`$ let $`\zeta_h=\zeta`$ if $`h`$ is light and $`\zeta_h=\zeta-(\delta_h-\delta_\ast)`$ if $`h`$ is heavy. So $`\zeta_h\ge0`$ is the part of $`\zeta`$ that belongs to the other heavy columns.

**Lemma 11.6.** (a) For every $`𝔤\ge0`$ we have $`\displaystyle\Gamma_h\le𝔤(1-\delta_h)+\sum_{c\ne h}\big(\delta_h\delta_c-𝔤\sqrt{\delta_h\delta_c}\big)_+`$.

(b) Write $`\delta=\delta_h`$. Then $`\Gamma_h`$ is at most each of the three numbers

```math
\delta(1+v-\delta),\qquad\sqrt{\delta\delta_\ast}\,(1-\delta)+\delta\,\omega_{\delta_\ast}(\delta_\ast+\zeta_h),\qquad\sqrt{\tfrac\delta n}\,(1-\delta)+\delta\,q_h ,\qquad\text{(11.8)}
```

where

```math
q_h=\begin{cases}r_\ast v-\omega_{1/n}(\delta)&\text{if }m=0,\\r_\ast(v-\zeta-\Delta)+\omega_{1/n}(\delta_\ast+\zeta)-\omega_{1/n}(\delta)&\text{if }m\ge1\text{ and }h\text{ is light},\\r_\ast(v-\zeta-2\Delta)+\omega_{1/n}(\delta_\ast+\zeta_h)&\text{if }h\text{ is heavy}.\end{cases}
```

(c) In (b) every number $`\omega_w(\delta_\ast+\zeta_h)`$, $`w\in\{\delta_\ast,\frac1n\}`$, may be replaced by $`\omega_w(\delta_\ast)+\zeta_h\,\frac{\omega_w(1)-\omega_w(\delta_\ast)}{1-\delta_\ast}`$.

*Proof.* (a) The numbers $`g_c=a_h^\top a_c`$, $`c\ne h`$, lie in $`[0,\sqrt{\delta_h\delta_c}]`$ and have the sum $`1-\delta_h`$. So $`\Gamma_h=𝔤(1-\delta_h)+\sum_{c\ne h}(g_c^2-𝔤g_c)`$. The function $`g^2-𝔤g`$ is convex, so it is at most the larger one of its values at the two ends of the interval.

(b) The first number is (a) with $`𝔤=0`$. For the second one take $`𝔤=\sqrt{\delta\delta_\ast}`$. The term of the column $`c`$ is $`\delta\,\omega_{\delta_\ast}(\delta_c)_+`$. It is 0 if $`c`$ is light. Let $`k`$ be the number of the heavy columns $`c\ne h`$. The sum of their $`\delta_c-\delta_\ast\ge0`$ is $`\zeta_h`$. A sum of values of a convex function with a fixed sum of the arguments is largest if all arguments but one are at the end $`\delta_\ast`$. So for $`k\ge1`$ the sum is at most $`(k-1)\,\omega_{\delta_\ast}(\delta_\ast)+\omega_{\delta_\ast}(\delta_\ast+\zeta_h)`$. For $`k=0`$ we have $`\zeta_h=0`$, and both sides are 0.

For the third one take $`𝔤=\sqrt{\delta/n}`$. The term of $`c`$ is $`\delta\,\omega_{1/n}(\delta_c)\ge0`$, because $`\delta_c\ge\frac1n`$. For a light column $`\omega_{1/n}(\delta_c)\le r_\ast(\delta_c-\frac1n)`$, since a convex function lies below its chord. The sum of $`\delta_c-\frac1n`$ over all light columns is $`v(1-\tau)=v-\zeta-m\Delta`$. The heavy columns $`c\ne h`$ contribute at most $`(k-1)\,r_\ast\Delta+\omega_{1/n}(\delta_\ast+\zeta_h)`$ if $`k\ge1`$. If $`h`$ is light, then $`k=m`$, and the term $`\omega_{1/n}(\delta)`$ of $`h`$ itself may be subtracted. This gives the first two lines. If $`h`$ is heavy, then $`k=m-1`$, which gives the third line. For $`m=1`$ and $`h`$ heavy we have $`k=0`$ and $`\zeta_h=0`$, and the light columns give $`r_\ast(v-\zeta-\Delta)=r_\ast(v-\zeta-2\Delta)+\omega_{1/n}(\delta_\ast)`$, which is again the third line.

(c) Since $`\delta_c\le1`$, the convex function $`\omega_w`$ lies at $`\delta_c`$ below its chord over $`[\delta_\ast,1]`$. Sum over the heavy columns $`c\ne h`$. $`\square`$

The number $`\delta_\ast+\zeta_h`$ may be larger than 1. The bound in (b) is right in this case too, but the number must not be replaced by 1.

**In a cell.** Let $`v\in[v_1,v_2]`$, $`m\in[m_1,m_2]`$ with $`m_1\ge1`$, and $`\tau\in[\tau_1,\tau_2]`$. All bounds rise with $`v`$, so $`v_2`$ is used. The number $`\zeta`$ lies between $`\zeta_1=(\tau_1v_1-m_2\Delta)_+`$ and $`\zeta_2=\tau_2v_2-m_1\Delta`$, and for a heavy column also $`\zeta\ge\delta_h-\delta_\ast`$. With (b) or with (c), $`q_h`$ is convex in $`\zeta`$, so only the two ends count. The other $`\omega`$ in (11.8) increases with $`\zeta`$. In this way we get a function $`\bar\Gamma_0(\delta)`$ for all light columns and a function $`\bar\Gamma_1(\delta)`$ for all heavy columns of all matrices of the cell.

## 11.6 From below on an interval

**Lemma 11.7.** Let $`l,\lambda,\vartheta,\chi`$ and the pair be fixed, and let $`\frac1n\le\delta'\le\delta''\le1`$. Define functions of $`u`$, all of them affine, by

```math
B'(u)=b_l(1-\delta')\,l\,(u+u_-)\ \text{ and }\ D'=D(\delta'')\ \text{ for pair 0},\qquad B'(u)=\frac{l+1}{l-1}\ \text{ and }\ D'=0\ \text{ for pair 1},
```

```math
𝒦'(u)=1+D'+B'(u),\qquad ℒ'(u)=(1+D')\vartheta^2+B'(u)\,\vartheta ,
```

```math
𝒯'(u)=2(1-\vartheta)\big(m(\delta'')+(1-\delta'')u\big),\qquad𝒞'(u)=m(\delta'')+(1-\delta'')(2u+u_-) .
```

Let $`f'=(\delta'-\frac{1-\delta'}l)_+`$, and let $`\epsilon(u)=1-\delta''`$ for $`u\ge0`$ and $`\epsilon(u)=1-\delta'`$ for $`u\lt0`$. Put

```math
\Phi'(u)=\min_{f'\le F\le1}\big[\hat\psi_l(F)-\lambda\min\big(𝒦'F,\ ℒ'F+𝒯',\ 𝒞'\big)\big]+\lambda\,\epsilon(u)\,u+\chi(1-\delta'')^2u^2 .
```

Then for every $`\delta\in[\delta',\delta'']`$ and every real number $`p`$

```math
\mathrm{conv}\,\Phi_\delta(0)\ \ge\ \min_{-u_-\le u\le u_+}\big[\Phi'(u)-p\,u\big] .\qquad\text{(11.9)}
```

*Proof.* For fixed $`u`$ the number $`D(\delta)`$ rises with $`\delta`$ and $`(1-\delta)\,l\,(u+u_-)\ge0`$ falls. The derivatives of $`m(\delta)+(1-\delta)u`$ and of $`m(\delta)+(1-\delta)(2u+u_-)`$ with respect to $`\delta`$ are $`\frac n{n-1}-u`$ and $`\frac n{n-1}-(2u+u_-)`$. Both are positive, because $`2u+u_-\le\frac1l+\frac1{n-1}\le1`$. So the three numbers in $`ℳ(F,u)`$ are at most $`𝒦'F`$, $`ℒ'F+𝒯'`$ and $`𝒞'`$. The lower end of $`F`$ rises with $`\delta`$. Finally $`(1-\delta)u\ge\epsilon(u)u`$ and $`(1-\delta)^2\ge(1-\delta'')^2`$. Together $`\Phi_\delta\ge\Phi'`$. If $`c`$ is the right side of (11.9), then the affine function $`c+pu`$ is nowhere above $`\Phi_\delta`$. So it is nowhere above $`\mathrm{conv}\,\Phi_\delta`$, and at $`u=0`$ its value is $`c`$. $`\square`$

For $`l=n-1`$ we have $`u_-=0`$, and 0 is an end of the range. Then $`\mathrm{conv}\,\Phi_\delta(0)=\Phi_\delta(0)\ge\Phi'(0)`$.

**Lemma 11.8.** Let $`[u_1,u_2]\subset[-u_-,u_+]`$ be an interval on one side of 0. Choose numbers $`f'\le F_1\le F_2\le1`$ at $`u_1`$ and at $`u_2`$, and let $`F_1(u)`$ and $`F_2(u)`$ be the affine functions with these values. Consider the five functions

```math
\begin{aligned}
&\hat\psi_l(f')-\lambda𝒦'f',\qquad\hat\psi_l(F_1)-\lambda𝒦'F_1,\qquad\hat\psi_l(F_1)-\lambda(ℒ'F_1+𝒯'),\\
&\hat\psi_l(F_2)-\lambda(ℒ'F_2+𝒯'),\qquad\hat\psi_l(F_2)-\lambda𝒞'
\end{aligned}
```

of $`u`$. For every $`u\in[u_1,u_2]`$ the minimum over $`F`$ in $`\Phi'(u)`$ is at least the smallest one of these five values. Each of the five functions is at least the affine function with the same values at $`u_1`$ and $`u_2`$, minus

```math
\frac\lambda4\,k\,\big(F_j(u_1)-F_j(u_2)\big)_+(u_2-u_1),
```

where $`k`$ is the slope of $`𝒦'`$ for the second function ($`j=1`$), the slope of $`ℒ'`$ for the third ($`j=1`$) and the fourth one ($`j=2`$), and $`k=0`$ for the first and the last one.

*Proof.* We have $`f'\le F_1(u)\le F_2(u)\le1`$ for all $`u`$ in the interval. Use $`𝒦'F`$ for $`f'\le F\le F_1(u)`$, $`ℒ'F+𝒯'`$ for $`F_1(u)\le F\le F_2(u)`$ and $`𝒞'`$ for $`F_2(u)\le F\le1`$. Each of them is an upper bound of the minimum of the three numbers. Since $`\hat\psi_l`$ is concave, on each of the first two pieces only the ends count, and on the last piece only $`F_2(u)`$, because $`\hat\psi_l`$ increases.

A concave function of an affine function is concave, so $`\hat\psi_l(F_j(u))`$ lies above its chord. The other terms are affine, except $`-\lambda k\,u\,F_j(u)`$ with $`k\ge0`$. This is a quadratic polynomial whose leading coefficient is $`-\lambda k`$ times the slope of $`F_j`$. If the slope is nonnegative, the polynomial is concave. If it is negative, the leading coefficient is $`\lambda k\frac{F_j(u_1)-F_j(u_2)}{u_2-u_1}`$, and a polynomial $`\gamma u^2+\dots`$ with $`\gamma\gt0`$ lies at most $`\frac\gamma4(u_2-u_1)^2`$ below its chord. $`\square`$

If $`F_1=f'`$ at both ends, then the first piece is a single point, and the first two functions may be left out as long as another piece begins there. The same holds for the other pieces.

**The bound on an interval of $`u`$.** The remaining part of $`\Phi'(u)-pu`$ is $`\lambda\epsilon(u)u-pu+\chi(1-\delta'')^2u^2`$. The first two terms are affine on $`[u_1,u_2]`$. The quadratic term is at least its tangent at the middle of the interval. So $`\Phi'(u)-pu`$ is bounded from below by the minimum of five affine functions, and this minimum is attained at $`u_1`$ or $`u_2`$. The range of $`u`$ is divided into finitely many such intervals, and the smallest one of the bounds is a lower bound for (11.9).

**The bound on an interval of $`\delta`$.** The number $`𝒱_l(\delta,\Gamma)`$ rises with $`\delta`$ and with $`\Gamma`$. So for all $`\delta\in[\delta',\delta'']`$

```math
S_l(\delta,\bar\Gamma)\ \ge\ \min_u\big[\Phi'(u)-pu\big]-\chi\,𝒱_l(\delta'',\Gamma'')
```

if $`\Gamma''`$ is an upper bound of $`\bar\Gamma`$ on the interval. The numbers $`\chi`$ and $`p`$ may be chosen for every level and every interval of $`\delta`$. How they are found is of no importance for the proof.

## 11.7 Less is enough if v is known

In section 10.2 a number $`\mathrm{need}(n,H)`$ was used that depends only on $`H`$. If also $`v`$ is known, a smaller number is enough. Here we use the notation of the page [Which lower bound is enough](proofs/enough.md). Let $`B=A-J=(b_{ij})`$, $`v=\sum b_{ij}^2`$, $`r=\frac n{n-1}`$, $`y_{ij}=r\,b_{ij}\ge-\frac1{n-1}`$, $`\rho(y)=h(y)/y^2`$, $`a_k=n^k/(n)_k`$, and let $`\gamma_k`$ be the coefficients of $`P_A(t)=\frac{\mathrm{per}(J+tB)}{\mathrm{per}\,J}=1+\sum_{k\ge2}\gamma_kt^k`$. Let $`R_i`$ and $`C_j`$ be the sums of $`b_{ij}^2`$ over the row $`i`$ and over the column $`j`$, and $`S_4=\sum b_{ij}^4`$. By section 2 of that page

```math
\frac{\gamma_4}{a_4}=\frac{v^2}8+\frac{E_4}4,\qquad E_4=\mathrm{tr}\big[(B^\top B)^2\big]-3\,\Omega,\qquad\Omega=\sum_iR_i^2+\sum_jC_j^2-2S_4 .
```

There $`E_4\le v^2`$ was used. The next lemma is sharper if no single entry carries nearly all of $`v`$.

**Lemma 11.9.** Let $`B`$ be a real matrix, $`v=\sum b_{ij}^2`$, and let $`w`$ be the largest one of the numbers $`b_{ij}^2`$. Then

```math
E_4\ \le\ w^2+(v-w)^2+\frac{k^2}4,\qquad k=\big(2\sqrt{w(v-w)}-3w\big)_+ .
```

*Proof.* We may assume $`b_{11}^2=w`$. Let $`x=(b_{1j})_{j\ge2}`$ and $`y=(b_{i1})_{i\ge2}`$ be the rest of the first row and of the first column, and $`B'`$ the matrix without them. Put $`\xi=\|x\|^2`$, $`\eta=\|y\|^2`$, $`s=\|B'\|^2`$ and $`\theta=\xi+\eta`$. So $`w+\theta+s=v`$. We write $`\Omega',S_4',Z'`$ for the numbers of $`B'`$. Let

```math
Z=\sum_{i\ne i'}\ \sum_{j\ne j'}b_{ij}\,b_{i'j'}\,b_{ij'}\,b_{i'j} .
```

The trace is the same sum over all $`i,i',j,j'`$. The terms with $`i=i'`$ give $`\sum R_i^2`$, those with $`j=j'`$ give $`\sum C_j^2`$, and those with both were counted twice. So $`\mathrm{tr}[(B^\top B)^2]=Z+\Omega+S_4`$ and $`E_4=Z+S_4-2\Omega`$.

*The number $`Z`$.* The terms that contain the first row and the first column give $`4b_{11}\,y^\top B'x\le4\sqrt{w\,\xi\,\eta\,s}`$. The terms that contain the first row and not the first column give $`2\sum_{i\ge2}\big[(\sum_{j\ge2}b_{1j}b_{ij})^2-\sum_{j\ge2}b_{1j}^2b_{ij}^2\big]\le2\xi s`$. In the same way the terms with the first column and not the first row give at most $`2\eta s`$. The others give $`Z'`$.

*The number $`S_4`$.* We have $`S_4=w^2+\sum_{j\ge2}b_{1j}^4+\sum_{i\ge2}b_{i1}^4+S_4'\le w^2+w\theta+S_4'`$, because $`w`$ is the largest square.

*The number $`\Omega`$.* It is the sum of $`b_{ij}^2b_{ij'}^2`$ over $`i`$ and $`j\ne j'`$, plus the sum of $`b_{ij}^2b_{i'j}^2`$ over $`j`$ and $`i\ne i'`$. The terms with $`b_{11}`$ give $`2w\theta`$. So $`\Omega\ge2w\theta+\Omega'`$.

Moreover $`Z'+S_4'-2\Omega'=\mathrm{tr}[(B'^\top B')^2]-3\Omega'\le s^2`$. Together, with $`\sqrt{\xi\eta}\le\frac\theta2`$ and $`s\le v-w`$,

```math
E_4\ \le\ w^2+s^2+2\theta s-3w\theta+2\theta\sqrt{w(v-w)} .
```

Since $`s^2+2\theta s=(v-w)^2-\theta^2`$, this is $`w^2+(v-w)^2-\theta^2+\theta\big(2\sqrt{w(v-w)}-3w\big)`$, and the largest value for $`\theta\ge0`$ is the one in the lemma. $`\square`$

**Proposition 11.10.** Let $`A\ne J`$ be doubly stochastic of order $`n\ge11`$. Let $`b_{i_0j_0}^2=w`$ be the largest one of the numbers $`b_{ij}^2`$, let $`y_1=y_{i_0j_0}`$, and let $`\bar y`$ be the mean of the other $`y_{ij}`$ with the weights $`b_{ij}^2`$. Then

```math
w\,\rho(y_1)+(v-w)\,\rho(\bar y)\ \le\ \frac{H(A)}r .\qquad\text{(11.10)}
```

Let $`T_5(v)\ge2\sum_{k\ge5}|\gamma_k|2^{-k}`$ be a sum of positive multiples of $`v^{k/2}`$, $`k\ge5`$, and

```math
F=\frac{rv}4+\frac n{6(n-2)}\big(w\,y_1+(v-w)\,\bar y\big)+\frac{a_4}8\Big[\frac{v^2}8+\frac14\Big(w^2+(v-w)^2+\frac{k^2}4\Big)\Big]+T_5(v)
```

with $`k`$ from Lemma 11.9. If $`P_A(1)-1\ge F`$, then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$.

*Proof.* By section 4 of the page, $`H(A)=\frac1r\sum y_{ij}^2\rho(y_{ij})=r\sum b_{ij}^2\rho(y_{ij})`$. The function $`\rho`$ is convex, so (11.10) follows from Jensen's inequality for all entries except the largest one.

By section 2 of the page $`2\gamma_2\cdot\frac14=\frac{rv}4`$ and $`2\gamma_3\cdot\frac18=\frac{a_3}6\sum b_{ij}^3=\frac n{6(n-2)}\sum b_{ij}^2y_{ij}`$, since $`\frac{a_3}r=\frac n{n-2}`$. The last sum is $`wy_1+(v-w)\bar y`$. With Lemma 11.9 for $`\gamma_4`$ we get $`2\sum_k\gamma_k2^{-k}\le F`$. For $`0\lt\theta\le1`$ the term of order $`k`$ of $`J+\theta B`$ has the factor $`\theta^k`$. So

```math
\frac{2(P_A(\frac\theta2)-1)}\theta\ \le\ \theta\,\frac{rv}4+\theta^2\,\frac n{6(n-2)}\sum b_{ij}^2y_{ij}+\theta^3\,\frac{a_4}8[\cdots]+\theta^4\,T_5(v) .
```

The last two terms are positive multiples of $`\theta^3`$ and $`\theta^4`$. The sum $`\sum b_{ij}^2y_{ij}`$ is at least $`-\frac v{n-1}`$. So the right side increases with $`\theta`$, and it is at most $`F`$. With $`\theta=2t`$ we get $`P_A(t)-1\le tF\le t(P_A(1)-1)`$. $`\square`$

As in the page we take $`T_5(v)=2\sum_{k\ge5}M_k(v/4)^{k/2}`$ with the constants $`M_k`$ of [part 5](part5_near_J.md), $`|\gamma_k|\le M_kv^{k/2}`$.

**Lemma 11.11 (for a cell).** Let $`v_1\le v\le v_2`$ and $`H'\le H(A)\le H''`$. Divide the interval from 0 to $`\min(1,r\sqrt{v_2})`$ at the point $`\frac1{n-1}`$ and at finitely many larger points. Then $`r\sqrt w`$ lies in one of these pieces $`[y',y'']`$. With $`w'=(\frac{y'}r)^2`$ and $`w''=\min\big(v_2,(\frac{y''}r)^2\big)`$ we have

```math
\rho(y'')\ge\frac{H'}{r\,v_2},\qquad L:=\frac{H''}r-w'\rho(y')\gt0,\qquad(v_1-w'')\,\rho\Big(-\frac1{n-1}\Big)\le L ,
```

and $`\bar y\le\bar y''`$, where $`\bar y''`$ is the smaller one of $`y''`$ and, if $`v_1\gt w''`$ and $`L\lt v_1-w''`$, of $`\rho^{-1}\big(\frac L{v_1-w''}\big)`$. Moreover

```math
F\ \le\ \frac{rv_2}4+\frac n{6(n-2)}\big(w''y''+(v_2-w')(\bar y'')_+\big)+\frac{a_4}8\Big[\frac{v_2^2}8+\frac14\Big(w''^2+(v_2-w')^2+\frac{k''^2}4\Big)\Big]+T_5(v_2)
```

with $`k''=\big(2\sqrt{w''(v_2-w')}-3w'\big)_+`$. So if $`F_{\max}`$ is the largest right side over all pieces for which the three conditions hold, then $`\log P_A(1)\ge\log(1+F_{\max})`$ is enough for all these matrices.

*Proof.* If the largest $`b_{ij}^2`$ belongs to a positive entry, then $`y_1=r\sqrt w\in[y',y'']`$, and every $`y_{ij}\le y_1\le y''`$. If the largest $`b_{ij}^2`$ belongs to a negative entry, then all $`|y_{ij}|\le\frac1{n-1}`$, because $`y_{ij}\ge-\frac1{n-1}`$. So $`r\sqrt w`$ lies in the first piece $`[0,\frac1{n-1}]`$, where $`w'=0`$, again every $`y_{ij}\le y''`$, and $`wy_1\le0`$. In both cases $`w'\le w\le w''`$, $`wy_1\le w''y''`$ and $`w\rho(y_1)\ge w'\rho(y')`$.

The function $`\rho`$ increases, and $`\frac{H(A)}{rv}`$ is a mean of the numbers $`\rho(y_{ij})`$. This gives the first condition. By (11.10) $`(v-w)\rho(\bar y)\le L`$. Here $`v\gt w`$, because a matrix with zero line sums has more than one nonzero entry, and $`\rho\gt0`$. So $`L\gt0`$. Since $`\bar y\ge-\frac1{n-1}`$ and $`v-w\ge v_1-w''`$, the third condition and the bound for $`\bar y`$ follow. In $`F`$ every term is replaced by its largest possible value. $`\square`$

## 11.8 The cells

Fix the order $`n`$. The *cells* are those of section 10.9 with $`n_1=n_2=n`$: a number $`𝔡\gt1`$ and intervals for $`v`$, $`H(A)`$, $`m`$ and $`\tau`$. The cells with $`m=0`$ are separate, and in all others $`m_1\ge1`$.

**The parameters.** As in part 10 the bound (10.16) is used twice, with the weight $`\pi`$ with no first columns, and with the weight $`1-\pi`$ with the heavy columns first. In the first use every level $`2\le l\le n-1`$ gets finitely many lines with nonnegative weights of sum at most 1. A line is either a pair $`(\lambda,\vartheta)`$ of part 10 with the function $`R_l`$ ($`l\ge3`$, $`0\le\vartheta\lt1`$), or a new line $`(\lambda,\vartheta,\text{pair})`$ with the function $`S_l`$ ($`\frac12\le\vartheta\lt1`$, and pair 0 only for $`l\ge3`$). The second use has only lines of part 10, for the levels $`3\le l\le n-m_2-1`$, with $`\vartheta\ge\frac12`$, and we require $`m_2\le n-5`$.

Let $`ℛ^0_0(\delta)`$ and $`ℛ^0_1(\delta)`$ be the weighted sums of the numbers $`R_l(\delta;\lambda,\vartheta)`$ and $`S_l(\delta,\bar\Gamma)`$ over all levels and lines of the first use, with $`\bar\Gamma=\bar\Gamma_0(\delta)`$ for light and $`\bar\Gamma=\bar\Gamma_1(\delta)`$ for heavy columns (section 11.5). Let $`ℛ^1(\delta)`$, $`\Lambda^0,\Lambda^1,\Lambda^{1\prime}`$, $`𝔠\ge0`$, $`𝔟_0,𝔟_1`$ be as in section 10.9.

Let $`𝔢`$ be a number with the following property: for every matrix of the cell with (10.1) the number $`𝔢+𝔠H(A)`$ is at least $`\mathrm{need}(n,H(A))`$, or it is at least $`\log(1+F)`$ with $`F`$ from Proposition 11.10. Let $`𝔞_0`$ and $`𝔞_1`$ be numbers such that for all $`m`$ of the cell, with $`N=n-m`$,

```math
\frac\pi n\,ℛ^0_0(\delta)+\frac{1-\pi}N\,ℛ^1(\delta)-𝔠\,h_+(\delta)\ \ge\ 𝔞_0+𝔟_0\,\delta\qquad\text{for }\tfrac1n\le\delta\le\delta_\ast ,\qquad\text{(11.11)}
```

```math
\frac\pi n\,ℛ^0_1(\delta)+(1-\pi-𝔠)\,\eta\ \ge\ 𝔞_1+𝔟_1\,\delta\qquad\text{for }\delta_\ast\le\delta\le1,\ \eta\in\{h_-(\delta),h_+(\delta)\} .\qquad\text{(11.12)}
```

**Proposition 11.12.** Let $`A`$ be a matrix of the cell with (10.1), let $`S=\tau v+\frac mn`$ and $`N=n-m`$, and let $`q`$ be the number of section 10.7 for the set $`I`$ of the heavy columns. If

```math
\begin{aligned}
&\pi\,\Lambda^0\,\frac v{n-1}+(1-\pi)\Big[\Lambda^1\,\frac{v-S+q}{N-1}-q\,\Lambda^{1\prime}-E(n,m)\Big]-𝔢\\
&\qquad+(n-m)\,𝔞_0+𝔟_0\,(1+v-S)+m\,𝔞_1+𝔟_1\,S\ \ \gt\ 0 ,
\end{aligned}\qquad\text{(11.13)}
```

then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$.

*Proof.* For positive $`A`$ the left side of (11.13) is a lower bound for $`\log P(A)-𝔢-𝔠H(A)`$. The proof is the one of Proposition 10.11, with (11.7) for the new lines and with (11.11) and (11.12) in place of (10.18) and (10.19). If $`A`$ has zeros, take $`A_\epsilon=(1-\epsilon)A+\epsilon J`$ with the same set $`I`$ and the same parameters, as there. In (11.7) take $`\bar\Gamma_h=\Gamma_h`$. The range $`[-u_-,u_+]`$ does not depend on the matrix, and $`\Phi_\delta(u)`$ is continuous in $`\delta`$, uniformly in $`u`$. So $`\mathrm{conv}\,\Phi_\delta(0)`$ is continuous in $`\delta`$, both sides of (11.7) are continuous, and the bound with (11.7) holds for $`A`$ too. After that $`\Gamma_h`$ is replaced by the larger number of section 11.5.

So (11.13) gives $`\log P(A)\gt𝔢+𝔠H(A)`$. By the choice of $`𝔢`$ this is enough for (LW), by section 10.2 or by Proposition 11.10. $`\square`$

**The smallest value on a cell.** This is the argument of section 10.9 with $`n_1=n_2=n`$. The denominator $`N-1`$ is replaced by $`n-m_1-1`$, the number $`q`$ by $`\frac{m_2}n`$ or by $`\frac{m-S}{n-m_2}`$, and $`E(n,m)`$ by $`E(n,m_2)`$. Then the left side of (11.13) is affine in each of the variables $`v,\tau,m`$, and its smallest value is attained at a corner of the box. The programs check that $`\frac{\Lambda^1}{n-m_1-1}\le\Lambda^{1\prime}`$.

**All matrices.** By (10.1) the remaining matrices have $`V_1(n)\lt v\lt2H_1(n)`$ and $`\frac v2\le H(A)\lt H_1(n)`$. If $`m\ge1`$, then

```math
m\lt\frac{v\,n}{𝔡-1},\qquad\frac{m(𝔡-1)}{n\,v}\lt\tau\le\min\Big(1,\frac mv\Big(1-\frac1n\Big)\Big) .
```

The programs check with fractions that the cells contain all these values of $`v,H(A),m,\tau`$.

## 11.9 The computation

For each order from 81 to 99 there is a list of cells with the parameters $`\pi,𝔠,𝔟_0,𝔟_1`$ and the lines for groups of levels. There are 11,402 cells in total, between 590 and 617 for each order. The parameters come from a linear program, but this plays no role for the proof: every allowed choice gives a true bound.

**First program.** [check.py](programs/orders81to99/check.py) does the following for every cell.

1. It computes numbers $`𝔞_0`$ and $`𝔞_1`$ for (11.11) and (11.12). The range of $`\delta`$ is divided into intervals. The functions $`R_l`$, $`h_+`$ and $`h_-`$ are bounded on an interval as in section 10.10, and every level is treated alone. $`S_l`$ is bounded as in section 11.6. There $`\chi`$ is taken from a list of 12 numbers from 0 to 24, and $`p`$ is the slope of a line that nearly touches $`\Phi'`$ from below on both sides of 0. For $`F_1`$ and $`F_2`$ the program takes the crossings of the three terms at the ends of every interval of $`u`$. Intervals of $`u`$ and of $`\delta`$ are halved until the bound is good enough.
2. It computes $`𝔢`$. Every piece of $`H`$ on which the table for $`\mathrm{need}`$ is linear is divided into 4 parts. For each part the smaller one of two numbers is used: the one from the table, and $`\log(1+F_{\max})`$ of Lemma 11.11 with 300 pieces for $`r\sqrt w`$.
3. It computes the left side of (11.13) at all corners. As soon as this is larger than $`10^{-5}`$, the program goes on to the next cell.

It also checks that the parameters are allowed and that the cells contain all matrices. That no weight is negative is checked by the second program.

**Rounding in the first program.** It computes in double precision, in two ways. In the functions of $`\delta`$ the result of every operation is moved by $`2^{-50}`$ of its size in the safe direction, as in part 10. In the functions of $`u`$ in Lemma 11.8 the operations are not rounded one by one. There all products are below 50, a count of the operations gives a rounding error below $`5\cdot10^{-14}`$, and $`10^{-12}`$ is subtracted from every value. The numbers that do not depend on $`\delta`$ get fixed margins as in part 10. The table for $`\mathrm{need}`$ and the sum $`T_5`$ rest on sums in double precision with a safety margin, see [Which lower bound is enough](proofs/enough.md). We assume that the function `log1p` of the machine has a relative error of at most $`2^{-50}`$. The corners, the sums of $`\lambda`$ and the test that nothing is missing use fractions.

**Second program.** [second.py](programs/orders81to99/second.py) was written from the statements and proofs, and not from the code of the first program. Both read the same parameters and the same tables. In the second program the range of $`u`$ is not halved but cut at the points where another one of the three terms becomes the smallest one, the quadratic term of $`\Phi'`$ is kept, and the minimum on each piece is computed with a formula. It tries 13 values of $`\chi`$ from another list and both bounds for $`q`$, and in Lemma 11.11 it divides also the interval of $`v`$, into 6 parts. It checks (11.12) only up to the largest squared length that a heavy column can have in the cell. This is enough, because Proposition 11.12 uses (11.12) only for the columns of $`A`$.

**Rounding in the second program.** It computes in double precision **without** rounding every step in a safe direction. Instead a margin was counted: a line at one level uses at most 300 operations. The numbers in them are below 50, except the products $`pu`$, which stay below $`5\cdot10^3`$ and enter fewer than 20 of the operations. So its rounding error is below $`2\cdot10^{-11}`$, and $`10^{-10}`$ is subtracted for every line at every level, and $`10^{-9}`$ for every cell. We assume that `log1p`, `exp` and the square root of the machine have a relative error below $`10^{-14}`$. In all cells the final bound is above $`10^{-4}`$. An error of $`5\cdot10^{-7}`$ in every single line would change it by less than that. The corners, the sums of $`\lambda`$ and $`\lambda/l`$ and the test that nothing is missing use fractions.

**Result.** Both programs certify all 11,402 cells of all 19 orders, and find that no matrix is missing. So Theorem 11.1 is proved. $`\blacksquare`$

The programs stop in a cell as soon as its bound is large enough. So the numbers that they print are true bounds, but they do not show how much room is left.

**Controls.** Both programs refuse a list without a cell that is needed, a list without a whole region, and the list of order 90 for order 82. The first program also refuses new lines that are smaller by .001, and a new line with $`\vartheta\lt\frac12`$. The second one also refuses lines in which every $`\lambda`$ is 3 % larger than in the gain, a $`\mathrm{need}`$ that is larger by .02, $`\vartheta\lt\frac12`$ with the heavy columns first, pair 0 at the level 2, and a negative $`𝔠`$.

**Smaller orders.** Every step of the proof loses a little, and for smaller orders fewer steps are left to pay for it. In [part 12](part12_orders_47_to_80.md) a smaller lower bound for the permanent is enough, and the proof reaches the order 47.

The proof uses no published theorem beyond those that are listed at the end of section 10.10.

## 11.10 Files

| Content | Page | Programs |
|---|---|---|
| Lemmas 10.2 to 10.10, the two uses of (10.16) | [Part 10](part10_orders_100_to_4299.md) | none |
| $`V_1(n)`$ and $`H_1(n)`$ | [Part 5](part5_near_J.md), [part 4](part4_far_from_J.md) | [near](programs/near), [far](programs/far) |
| The function need for the orders 81 to 99 | [Which lower bound is enough](proofs/enough.md), section 10.2 | [requirement.py](programs/enough/requirement.py), [requirement_81_99.json](programs/enough/requirement_81_99.json) |
| The constants $`M_k`$ | [Part 5](part5_near_J.md) | [small_H.py](programs/enough/small_H.py) |
| Sections 11.5 to 11.8 | this page | [check.py](programs/orders81to99/check.py), [second.py](programs/orders81to99/second.py), [parameters](programs/orders81to99/parameters), [output](verification/orders81to99) |

**The parameter files.** There is one file for each order. It contains:

- `order` $`=n`$ and `buckets` $`=\beta_0,\beta_1,\dots`$ with $`\beta_0=2`$. The group with the number $`j`$ contains the levels $`\beta_j\le l\lt\beta_{j+1}`$, and the last one ends at $`l=n-1`$.
- `regions`: each one has the interval `v`, the interval `H`, the number `c` $`=𝔡`$ and a list `cells`.
- For a cell: `m` $`=m_1,m_2`$ and `share` $`=\tau_1,\tau_2`$. In a cell with `m` $`=0,0`$ both are 0. Values that no matrix can have may be cut off as in part 10. `pi` $`=\pi`$, `kappa` $`=𝔠`$, `beta_light` $`=𝔟_0`$, `beta_heavy` $`=𝔟_1`$. The number `q` is 0 if the first program uses $`\frac{m_2}n`$ for $`q`$, and 1 for $`\frac{m-S}{n-m_2}`$.
- `first0`, `new0`, `firstI`: for every group of levels the lines, each one with a weight at its end. `first0` has the lines $`\lambda,\vartheta`$ of part 10 in the first use, `new0` the new lines $`\lambda,\vartheta`$ and the number of the pair, 0 or 1, and `firstI` the lines $`\lambda,\vartheta`$ of the second use. The weights of `first0` and `new0` in a group are divided by their common sum, and those of `firstI` by their sum. A line with $`\lambda=0`$ in `first0` or `firstI` may be counted as 0. If `firstI` has fewer groups, the levels after its last group may be left out or added to this group. The first two lists are empty if $`\pi=0`$, and `firstI` is empty if $`\pi=1`$.

The table [requirement_81_99.json](programs/enough/requirement_81_99.json) has the format that is described at the end of [part 10](part10_orders_100_to_4299.md#1011-files).

**Names in the programs.** `d` is $`\delta`$, `t` is $`u`$, `lam` is $`\lambda`$, `w` is $`\vartheta`$, `tau` is $`\chi`$, `al` and `be` are $`u_-`$ and $`u_+`$, `K`, `L`, `T`, `C` are $`𝒦',ℒ',𝒯',𝒞'`$, `ds` is $`\delta_\ast`$, `e1` and `e2` are $`\zeta_1`$ and $`\zeta_2`$, `G` is $`\bar\Gamma`$ and `V` is $`𝒱_l`$.
