# Part 10. Every order from 100 to 4,299

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

## 10.1 Statement

Let $`J`$ be the $`n\times n`$ matrix with all entries $`1/n`$, and let $`A`$ be doubly stochastic of order $`n`$. As in the [introduction](part0_intro.md), (LW) is the inequality

```math
\mathrm{per}\big((1-t)J+tA\big)\le(1-t)\mathrm{per}\,J+t\,\mathrm{per}\,A\qquad(0\le t\le\tfrac12).\qquad\text{(LW)}
```

**Theorem 10.1.** (LW) holds for every order $`100\le n\le4299`$, every doubly stochastic $`A`$ of order $`n`$ and every $`0\le t\le\frac12`$.

Together with [part 6](part6_large_orders.md) this proves (LW) for **every order from 100 up**. [Part 11](part11_orders_81_to_99.md) adds the orders 81 to 99 with sharper estimates, and [part 12](part12_orders_47_to_80.md) the orders 47 to 80. This page does not use these parts. There is no condition on the entries, and zeros are allowed. The proof is computer-assisted. Section 10.10 says what is computed and with which rounding.

**Plan.** As in part 6 we bound $`\log(\mathrm{per}\,A/\mathrm{per}\,J)`$ from below by the entropy score. Start with $`J`$ and put in the columns of $`A`$ one after the other, in random order. The columns that are not yet put in are *free* and are replaced by their average. The score never falls, and the gain of a step grows with one number $`F_h\in[0,1]`$ for the new column $`h`$. So we need a lower bound for the sum of these numbers.

The new point is such a bound that holds for **every** set of columns and needs only their squared lengths $`\|a_h\|^2`$ (Lemma 10.6). It comes from an identity: the squared length of a column minus its product with the average of the free columns is $`F_h`$ plus a sum over pairs of columns (Lemma 10.3), and the pairs can be bounded from both sides (Lemmas 10.4 and 10.5). After that the matrix is gone. What remains is a question about $`n`$ pairs of numbers, the squared length and the entropy of each column. A computer answers it for each order.

## 10.2 Notation and inputs

We use the notation of [part 6, section 2](part6_large_orders.md#2-notation), except where a letter is defined anew. So $`a_1,\dots,a_n`$ are the columns of $`A`$, $`d_m=m!/m^m`$, $`P(A)=\mathrm{per}\,A/d_n`$, $`h(x)=x+(1-x)\log(1-x)`$ with $`h(1)=1`$, and

```math
v=\sum_{i,j}(a_{ij}-\tfrac1n)^2,\qquad H_j=\sum_ih(a_{ij})-n\,h(\tfrac1n)\ge0,\qquad H(A)=\sum_jH_j,\qquad v\le2H(A).
```

The letter $`\delta_j`$ now stands for the squared length of a column:

```math
\delta_j=\|a_j\|^2,\qquad\tfrac1n\le\delta_j\le1,\qquad\sum_j\delta_j=1+v .
```

$`G(A)`$ is the score of part 6. It satisfies $`G(A)\le\log P(A)`$ ([the entropy score](proofs/score.md)).

**What has to be proved.** Let $`V_1(n)`$ and $`H_1(n)`$ be the numbers of Theorem 4 and Theorem 3 in the [introduction](part0_intro.md#02-results). For $`v\le V_1(n)`$ and for $`H(A)\ge H_1(n)`$ the inequality is proved in [part 5](part5_near_J.md) and [part 4](part4_far_from_J.md). So let

```math
v\gt V_1(n),\qquad H(A)\lt H_1(n) .\qquad\text{(10.1)}
```

Then $`\frac12V_1(n)\lt H(A)`$ and $`v\lt2H_1(n)`$. A function $`\mathrm{need}(n,H)`$ is called *sufficient* if (LW) holds for all $`t\le\frac12`$ and all $`A`$ with (10.1) and $`\log P(A)\ge\mathrm{need}(n,H(A))`$. We use these sufficient functions:

* for $`n\le1000`$ the piecewise linear function in [requirement.json](programs/enough/requirement.json), which is explained in a moment;
* for $`n\gt1000`$ on each cell of $`H`$ the smaller one of $`c\,H`$ and the last line of [need.txt](programs/enough/need.txt). Here $`c=.6221`$, and $`c=.599,.607,.615`$ if $`v\le.45,.50,.55`$ (Proposition 3 of part 6). The last line of need.txt holds for all orders from 1000 up. Its number for $`K`$ is $`\mathrm{need}(n,K)`$ of [Proposition 4.4](part4_far_from_J.md#48-a-criterion-for-every-h), and it is sufficient for all $`H\le K`$.

*The table for* $`n\le1000`$. The range of $`H`$ is divided into cells $`[H_1,H_2]`$. On cells with larger $`H`$ the function is the constant $`\mathrm{need}(n,H_2)`$. On cells with small $`H`$ it is a tangent of the concave function $`H\mapsto\log(1+\frac H{H_2}F_2)`$. Here $`F_2`$ is the largest value of the function $`F(v,z)`$ in [Proposition 4](proofs/enough.md#4-a-sharper-bound-for-single-orders), where $`r=\frac n{n-1}`$, $`z=\min(\sqrt v,\rho^{-1}(\frac{H_2}{rv}))`$ and $`v`$ runs over the values with $`H_2\le rv\,\rho(\min(1,\sqrt v))`$ and $`\theta v\le H_2`$, $`\theta=\frac r2\big(1-\frac1{3(n-1)}\big)`$. Every matrix satisfies $`\theta v\le H(A)`$, by (1) in section 6 of the same page and $`z\ge-\frac1{n-1}`$. This is sufficient for all $`H\le H_2`$: let $`v`$ and $`z`$ belong to a matrix with $`H(A)=H`$, and put $`v'=\frac{H_2}Hv\ge v`$. Then $`\frac{H_2}{rv'}=\frac H{rv}`$ and $`\theta v'\le H_2`$. So $`v'`$ is one of the values for $`H_2`$, and its $`z'`$ is at least $`z`$. The quotient $`F(v,z)/v`$ does not fall when $`v`$ and $`z`$ rise, because $`T_5(v)`$ is a sum of positive multiples of $`v^{k/2}`$ with $`k\ge5`$. Hence $`F(v,z)\le\frac v{v'}F(v',z')\le\frac H{H_2}F_2`$, and Proposition 4 applies.

**One step.** Fix a set $`T`$ of columns, the *active* ones. The other columns form the set $`ℱ`$ of the *free* columns, with $`l=|ℱ|`$. Let $`z=\sum_{j\inℱ}a_j`$, so $`\sum_iz_i=l`$. Throughout sections 10.3 to 10.6 $`A`$ is positive, and

```math
e=\frac1{l+1},\qquad\alpha=\frac l{l+1},\qquad\kappa=\frac1l .
```

## 10.3 Polynomials of unused rows

**Definition.** A *row polynomial* of degree $`m\ge1`$ is a polynomial $`f`$ in $`y_1,\dots,y_n`$ that is homogeneous of degree $`m`$ and real stable, has degree at most 1 in every variable and nonnegative coefficients, and has $`f(𝟏)\gt0`$. Put

```math
u=\nabla\log f(𝟏),\qquad K=-\nabla^2\log f(𝟏),\qquad ℬ(x,y,y')=\tfrac12\,\partial_x\partial_y\partial_{y'}\log f(𝟏),\qquad E=K-\tfrac1m\,uu^\top .
```

We write $`K(x,y)=x^\top Ky`$ and $`K[x]=K(x,x)`$, and in the same way for $`E`$.

**Lemma 10.2.** Let $`f`$ be a row polynomial of degree $`m`$.

(a) $`K`$ has nonnegative entries and the diagonal entries $`u_i^2`$, and $`K𝟏=u`$, $`u^\top𝟏=m`$. For vectors $`x\ge0`$

```math
\sum_iu_i^2x_i^2\ \le\ K[x]\ \le\ (u^\top x)^2 .
```

(b) Let $`t\ge0`$ be a vector with $`u^\top t=1`$, and let $`x`$ be a real vector. There are real numbers $`\lambda_1,\dots,\lambda_m`$ and weights $`c_1,\dots,c_m\ge0`$ with the sum 1 such that

```math
\sum_\nu\lambda_\nu=u^\top x,\qquad\sum_\nu\lambda_\nu^2=K[x],\qquad\sum_\nu c_\nu\lambda_\nu=K(t,x),\qquad\sum_\nu c_\nu\lambda_\nu^2=ℬ(t,x,x) .
```

In particular $`E`$ is positive semidefinite, and $`ℬ(t,x,x)\ge K(t,x)^2`$.

(c) Let $`t`$ be as in (b) and $`m\ge2`$. Then $`f'=\partial_tf`$ is a row polynomial of degree $`m-1`$. We say that $`f'`$ arises from $`f`$ by *inserting* $`t`$. Its data are

```math
u'=u-Kt,\qquad K'(x,y)=K(x,y)-2ℬ(t,x,y)+K(t,x)K(t,y),
```

and $`K'[x]\le K[x]-K(t,x)^2`$ and $`E'[x]\le E[x]`$ for every $`x`$.

*Proof.* (a) Since $`\partial_i^2f=0`$, the diagonal entries of $`K`$ are $`u_i^2`$. The other entries of $`uu^\top-K`$ are $`\partial_i\partial_jf(𝟏)/f(𝟏)\ge0`$, and $`K_{ij}\ge0`$ is Brändén's inequality $`\partial_if\,\partial_jf\ge f\,\partial_i\partial_jf`$. The equations for $`K𝟏`$ and $`u^\top𝟏`$ are Euler's identity for homogeneous functions. The two bounds follow for $`x\ge0`$, because $`K`$ and $`uu^\top-K`$ have nonnegative entries.

(b) Let $`\mathrm{Im}\,\zeta\gt0`$. As a polynomial in $`w`$, $`f(\zeta𝟏+x+wt)`$ has only zeros with negative imaginary part, since $`f`$ is stable. So $`\rho(\zeta)=\partial_tf(\zeta𝟏+x)/f(\zeta𝟏+x)`$, which is minus the sum of the reciprocals of these zeros, has an imaginary part $`\le0`$. The polynomial $`f(\zeta𝟏+x)`$ in $`\zeta`$ has only real zeros and equals $`f(𝟏)\prod_\nu(\zeta+\lambda_\nu)`$. A rational function that maps the upper half-plane into the closed lower one and vanishes at infinity has only simple poles, and its residues are positive. Hence $`\rho(\zeta)=\sum_\nu\frac{c_\nu}{\zeta+\lambda_\nu}`$ with $`c_\nu\ge0`$, where equal $`\lambda_\nu`$ share their residue in any way. Put $`\zeta=1/s`$. By homogeneity

```math
\partial_t\log f(𝟏+sx)=\sum_\nu\frac{c_\nu}{1+s\lambda_\nu},\qquad\log f(𝟏+sx)-\log f(𝟏)=\sum_\nu\log(1+s\lambda_\nu).
```

Compare the coefficients at $`s=0`$: $`\sum c_\nu=u^\top t=1`$, $`\sum c_\nu\lambda_\nu=K(t,x)`$ and $`2\sum c_\nu\lambda_\nu^2=2ℬ(t,x,x)`$ from the first formula, and the first two equations of (b) from the second one. Cauchy's inequality gives $`K[x]\ge\frac1m(u^\top x)^2`$ and $`ℬ(t,x,x)\ge K(t,x)^2`$.

(c) Derivatives in nonnegative directions preserve real stability, and $`f'(𝟏)=f(𝟏)`$. Since $`\log f'=\log f+\log(\partial_t\log f)`$, and $`\partial_t\log f`$ has at $`𝟏`$ the value 1, the gradient $`-Kt`$ and the second derivative $`2ℬ(t,\cdot,\cdot)`$, the formulas for $`u'`$ and $`K'`$ follow. With (b) $`K'[x]\le K[x]-K(t,x)^2`$. By (a) $`E[x]`$ is the smallest value of $`K[x-s𝟏]`$ over real $`s`$, and the same holds for $`E'`$. So $`E'[x]\le E[x]`$. $`\square`$

**The polynomials that we use.** Take the random injection of $`T`$ into the rows with the marginals $`a_{ih}`$, $`h\in T`$, and the largest entropy. As in [part 6](part6_large_orders.md#5-the-unused-rows) its law has positive product weights $`W_{ih}`$. For $`S\subset T`$ let

```math
f_S(y)=\sum_\iota\ \prod_{h\in S}W_{\iota(h)h}\prod_{r\text{ not used by }\iota}y_r ,
```

where $`\iota`$ runs over all injections of $`S`$ into the rows. Up to a positive factor $`f_{S\cup h}`$ arises from $`f_S`$ by inserting the column $`h`$ of $`W`$. We start with $`f_\emptyset=y_1y_2\cdots y_n`$. So all these polynomials are row polynomials, of degree $`n-|S|`$, as long as this number is positive. For a row $`i`$ the polynomial $`\partial_if_S`$ belongs to the injections of $`S`$ that do not use the row $`i`$. It is a row polynomial in the other variables, of degree $`n-|S|-1`$. It arises from $`f_S`$ by inserting $`𝐞_i/u_i`$, where $`𝐞_i`$ is the unit vector.

The vector $`u`$ of $`f_S`$ contains the probabilities that a row is not used by the random injection of $`S`$ with the weights $`W`$. For $`S=T`$ this vector is $`z`$. In the same way the vector $`u`$ of $`\partial_if_S`$ belongs to this random injection under the condition that row $`i`$ is not used.

For $`h\in T`$ let $`s^h`$ be the vector $`u`$ of $`f_{T\setminus h}`$, and let $`t^h`$ be the multiple of the column $`h`$ of $`W`$ with $`(s^h)^\top t^h=1`$. Then

```math
a_{ih}=s^h_i\,t^h_i,\qquad z=s^h-K_{T\setminus h}\,t^h ,\qquad\text{(10.2)}
```

where $`K_{T\setminus h}`$ is the matrix $`K`$ of $`f_{T\setminus h}`$. The first equation is the probability that $`h`$ goes into row $`i`$, and the second one is (c).

## 10.4 The numbers F and the pairs

**Definition.** For $`h\in T`$ and a row $`i`$ put

```math
w_h=K_{T\setminus h}[t^h],\qquad F_h=\frac{w_h-e}\alpha,\qquad\theta_{ih}=1-\frac{z_i}{\alpha\,s^h_i},\qquad\sigma_h=\sum_ia_{ih}\Big(a_{ih}-\frac{z_i}l\Big) .
```

So $`\sigma_h=\delta_h-\frac1la_h^\top z`$ compares the column with the average of the free columns. By (10.2) $`w_h=1-\sum_it^h_iz_i`$. Since $`a_{ih}z_i/s^h_i=t^h_iz_i`$, this gives

```math
\sum_ia_{ih}\theta_{ih}=F_h .\qquad\text{(10.3)}
```

By Lemma 10.2(b) for the degree $`l+1`$ we have $`w_h\ge e`$, and $`w_h\lt1`$ because $`z\gt0`$. By (a) $`w_h\ge\sum_i(s^h_it^h_i)^2=\delta_h`$. Hence

```math
0\le F_h\lt1,\qquad F_h\ \ge\ \delta_h-\frac{1-\delta_h}l .\qquad\text{(10.4)}
```

Now fix a row $`i`$. Let $`f_\ast=\partial_if_T`$, $`f_h=\partial_if_{T\setminus h}`$ and $`f_{hc}=\partial_if_{T\setminus\{h,c\}}`$ for $`h\ne c`$ in $`T`$. Their degrees are $`l-1`$, $`l`$ and $`l+1`$. We mark $`u,K,E,ℬ`$ in the same way. Let $`x_h`$ be the multiple of the column $`h`$ of $`W`$ (without row $`i`$) with $`u_h^\top x_h=1`$. Then $`f_\ast`$ arises from $`f_h`$ by inserting $`x_h`$. Put

```math
Y_h=K_h[x_h],\qquad\varepsilon_h=Y_h-\kappa,\qquad C_{hc}=1-\frac{f_{hc}(𝟏)\,f_\ast(𝟏)}{f_h(𝟏)\,f_c(𝟏)},\qquad\xi_{hc}=\frac{e-C_{hc}}\alpha .
```

All these numbers depend on $`i`$.

**Lemma 10.3.** Let $`l\ge2`$.

(a) $`0\le\varepsilon_h\le1-\kappa`$ and $`\displaystyle\varepsilon_h\le\frac{F_h-\theta_{ih}^2}{\alpha(1-\theta_{ih})^2}\le\frac{F_h}{\alpha(1-F_h)}`$.

(b) $`0\le C_{hc}\lt1`$, so $`\xi_{hc}\le\frac1l`$. Moreover $`\displaystyle\sum_{c\in T,\,c\ne h}a_{ic}\,\xi_{hc}=a_{ih}-\frac{z_i}l-\theta_{ih}`$.

(c) Let $`X_{hc}=\sum_ia_{ih}a_{ic}\,\xi_{hc}`$ for $`h\ne c`$ and $`X_{hh}=0`$. Then $`X`$ is symmetric, $`X_{hc}\le\frac1la_h^\top a_c`$, and

```math
\sigma_h=F_h+\sum_{c\in T}X_{hc} .\qquad\text{(10.5)}
```

*Proof.* (a) Let $`K,u`$ belong to $`f_{T\setminus h}`$, and put $`x=t^h-e𝟏`$. Then $`u^\top x=0`$, $`K[x]=w_h-e=\alpha F_h`$ and

```math
\frac{(Kx)_i}{u_i}=\frac{s^h_i-z_i}{s^h_i}-e=\alpha\theta_{ih} .
```

$`f_h`$ arises by inserting $`𝐞_i/u_i`$. So by Lemma 10.2(c) $`K_h[x]\le\alpha F_h-\alpha^2\theta_{ih}^2`$ and $`u_h^\top x=-\alpha\theta_{ih}`$, and

```math
E_h[t^h]=E_h[x]=K_h[x]-\tfrac1l(u_h^\top x)^2\ \le\ \alpha F_h-\alpha^2\theta_{ih}^2\big(1+\tfrac1l\big)=\alpha(F_h-\theta_{ih}^2) .
```

Moreover $`u_h^\top t^h=1-(s^h_i-z_i)/s^h_i=\alpha(1-\theta_{ih})`$, so $`x_h=t^h/(\alpha(1-\theta_{ih}))`$ up to the entry $`i`$, which plays no role. As $`\varepsilon_h=K_h[x_h]-\frac1l=E_h[x_h]`$, the first bound follows. The second one is equivalent to $`(\theta_{ih}-F_h)^2\ge0`$. Finally $`E_h[x_h]\ge0`$, and $`Y_h\le(u_h^\top x_h)^2=1`$ by Lemma 10.2(a).

(b) Let $`y=1-C_{hc}\gt0`$, and let $`a,b`$ be the multiples of the columns $`h`$ and $`c`$ of $`W`$ with $`u_{hc}^\top a=u_{hc}^\top b=1`$. The numbers $`f_c(𝟏)`$ and $`f_\ast(𝟏)`$ are $`f_{hc}(𝟏)\,u_{hc}^\top W_h`$ and $`f_h(𝟏)\,u_h^\top W_h`$, where $`W_h`$ is the column $`h`$ of $`W`$. So $`a=y\,x_h`$, and in the same way $`b=y\,x_c`$. Now $`f_h`$ arises from $`f_{hc}`$ by inserting $`b`$. Hence $`y=u_h^\top a=u_{hc}^\top a-K_{hc}(a,b)`$, that is

```math
C_{hc}=K_{hc}(a,b)\ \ge\ 0 .\qquad\text{(10.6)}
```

For the sum note $`a_{ic}=W_{ic}f_c(𝟏)/f_T(𝟏)`$ and $`z_i=f_\ast(𝟏)/f_T(𝟏)`$. So $`a_{ic}(1-C_{hc})=\frac{z_i}{f_h(𝟏)}W_{ic}f_{hc}(𝟏)`$. The sum of $`W_{ic}f_{hc}(𝟏)`$ over $`c\ne h`$ is the total weight of the injections of $`T\setminus h`$ that use row $`i`$. It is $`f_{T\setminus h}(𝟏)-f_h(𝟏)`$, and $`f_h(𝟏)/f_{T\setminus h}(𝟏)=s^h_i`$. Therefore

```math
\sum_{c\ne h}a_{ic}(1-C_{hc})=\frac{z_i}{s^h_i}-z_i=\alpha(1-\theta_{ih})-z_i .
```

With $`\sum_{c\ne h}a_{ic}=1-z_i-a_{ih}`$ and $`1-C_{hc}=\alpha(1+\xi_{hc})`$ this is the claim, because $`\frac1\alpha=1+\frac1l`$.

(c) The first two statements are clear. Multiply (b) by $`a_{ih}`$, sum over $`i`$ and use (10.3). $`\square`$

## 10.5 Two bounds for the pairs

Put

```math
D(\delta)=\frac{(1+\kappa)\,\delta}{(1-\kappa)(1-2\kappa)},\qquad B(\delta)=\frac{(4\kappa+2\kappa^3)(1-\delta)}{(1-\kappa)(1-2\kappa)} .\qquad\text{(10.7)}
```

**Lemma 10.4 (from above).** Let $`l\ge3`$, let $`R\subset T`$, and let $`0\le\mu_h\le1`$ be numbers for $`h\in R`$. Then

```math
\sum_{h,c\in R}\mu_h\mu_cX_{hc}\ \le\ \sum_{h\in R}F_h\big(D(\delta_h)\mu_h^2+B(\delta_h)\mu_h\big) .
```

*Proof.* Fix the row $`i`$ and $`h\ne c`$ in $`R`$, and write $`C=C_{hc}`$, $`y=1-C`$. Let $`a=yx_h`$, $`b=yx_c`$ as in the last proof. Put $`Q_{hc}=K_h(x_c,x_h)\ge0`$.

*Step 1: $`Q_{hc}\le C(1+Y_c)`$.* Put $`\beta=K_{hc}[b]`$ and $`\gamma=2ℬ_{hc}(a,b,b)`$, so $`\gamma\ge2C^2`$ by Lemma 10.2(b) and (10.6). Insert $`b`$ into $`f_{hc}`$, which gives $`f_h`$, or insert $`a`$, which gives $`f_c`$. By Lemma 10.2(c)

```math
y^2Q_{hc}=K_h(a,b)=C-\gamma+C\beta,\qquad y^2Y_c=K_c[b]=\beta-\gamma+C^2 .
```

The difference is $`y^2(Q_{hc}-Y_c)=(1-C)(C-\beta)`$, so

```math
\beta-C=y\,(Y_c-Q_{hc}) .\qquad\text{(10.8)}
```

Hence $`y^2Q_{hc}\le C-2C^2+C\beta=Cy+Cy(Y_c-Q_{hc})`$. Divide by $`y`$: $`(y+C)\,Q_{hc}\le C(1+Y_c)`$, and $`y+C=1`$.

*Step 2: after both insertions.* $`f_\ast`$ arises from $`f_h`$ by inserting $`x_h`$, so $`K_\ast(x_c,x_h)=(1+Y_h)Q_{hc}-2ℬ_h(x_c,x_h,x_h)`$. The number $`\Delta=u_h^\top x_c`$ satisfies $`u_\ast^\top x_c=\Delta-Q_{hc}`$. On the other hand $`f_\ast`$ arises from $`f_c`$ by inserting $`x_c`$, so $`u_\ast^\top x_c=1-Y_c`$. Together

```math
u_h^\top x_c=1-Y_c+Q_{hc} .\qquad\text{(10.9)}
```

By Lemma 10.2(b) for the direction $`x_c/\Delta`$ we have $`ℬ_h(x_c,x_h,x_h)\ge Q_{hc}^2/\Delta\ge2\kappa Q_{hc}-\kappa^2\Delta`$. So

```math
K_\ast(x_c,x_h)\ \le\ (1+Y_h-4\kappa+2\kappa^2)\,Q_{hc}+2\kappa^2(1-Y_c) .
```

By Lemma 10.3(a) $`Y_h\ge\kappa`$ and $`Y_c\ge\kappa`$. So the factor of $`Q_{hc}`$ is at least $`(1-\kappa)(1-2\kappa)\gt0`$, and step 1 may be used. Let $`\omega(Y)^2=(1+Y)(1+Y-4\kappa+2\kappa^2)`$ and $`\omega_h=\omega(Y_h)`$. The left side is symmetric in $`h`$ and $`c`$. So it is at most the smaller one of the two bounds, and hence at most their geometric mean:

```math
K_\ast(x_c,x_h)\ \le\ C\,\omega_h\omega_c+2\kappa^2(1-\kappa) .
```

*Step 3: centring.* The degree of $`f_\ast`$ is $`l-1`$ and $`u_\ast^\top x_h=1-Y_h=1-\kappa-\varepsilon_h`$. Since $`\frac{1-\kappa}{l-1}=\kappa`$,

```math
E_\ast(x_h,x_c)=K_\ast(x_h,x_c)-\kappa(1-\kappa)+\kappa(\varepsilon_h+\varepsilon_c)-\frac{\varepsilon_h\varepsilon_c}{l-1} .
```

Put $`\omega_0=\omega(\kappa)`$, so $`\omega_0^2=(1+\kappa)(1-\kappa)(1-2\kappa)`$ and $`\kappa(1-\kappa)-2\kappa^2(1-\kappa)=e\,\omega_0^2`$. We divide by $`\omega_h\omega_c`$ and get

```math
C-e\ \ge\ \frac{E_\ast(x_h,x_c)}{\omega_h\omega_c}-e\Big(1-\frac{\omega_0^2}{\omega_h\omega_c}\Big)-\frac{\kappa(\varepsilon_h+\varepsilon_c)}{\omega_h\omega_c} .\qquad\text{(10.10)}
```

*Step 4: the errors in terms of $`F`$.* By Lemma 10.3(a) $`\alpha\varepsilon_h\le\frac{F_h}{1-F_h}`$, so $`\frac{\varepsilon_h}{1+\alpha\varepsilon_h}\le\frac{F_h}\alpha`$. Both factors of $`\omega(Y)^2`$ grow by $`\varepsilon_h`$, and their values at $`\kappa`$ are $`1+\kappa=\frac1\alpha`$ and $`(1-\kappa)(1-2\kappa)\le\frac1\alpha`$. So $`\omega_h\ge\omega_0(1+\alpha\varepsilon_h)`$ and

```math
\frac{\varepsilon_h\,\omega_0}{\omega_h}\ \le\ \frac{F_h}\alpha .\qquad\text{(10.11)}
```

The function $`\omega`$ is the geometric mean of two positive affine functions, so it is concave, and it increases. Moreover $`\omega'(\kappa)\,\omega_0=1-\kappa+\kappa^2`$. Therefore

```math
1-\frac{\omega_0^2}{\omega_h\omega_c}\le\Big(1-\frac{\omega_0}{\omega_h}\Big)+\Big(1-\frac{\omega_0}{\omega_c}\Big),\qquad1-\frac{\omega_0}{\omega_h}\le\frac{\omega'(\kappa)\,\varepsilon_h}{\omega_h}\le\frac{1-\kappa+\kappa^2}{\omega_0^2}\cdot\frac{F_h}\alpha,\qquad\frac{\varepsilon_h}{\omega_h\omega_c}\le\frac{F_h}{\alpha\,\omega_0^2} .
```

So (10.10) gives

```math
C-e\ \ge\ \frac{E_\ast(x_h,x_c)}{\omega_h\omega_c}-\frac{𝔧}\alpha(F_h+F_c),\qquad𝔧=\frac{e(1-\kappa+\kappa^2)+\kappa}{\omega_0^2}=\frac{\kappa(2+\kappa^2)}{(1+\kappa)\,\omega_0^2} .
```

*Step 5: the sum over the pairs.* Multiply by $`a_{ih}\mu_h\,a_{ic}\mu_c`$ and sum over all $`h\ne c`$ in $`R`$. The form $`E_\ast`$ is positive semidefinite. So the sum of the first terms is at least minus the missing diagonal, and by Lemma 10.2(c) and (10.11) $`E_\ast[x_h]/\omega_h^2\le E_h[x_h]/\omega_h^2=\varepsilon_h/\omega_h^2\le F_h/(\alpha\omega_0^2)`$. In the other terms $`\sum_{c\ne h}a_{ic}\mu_c\le1-a_{ih}`$. Hence

```math
\sum_{h\ne c}a_{ih}a_{ic}\,\mu_h\mu_c\,(C_{hc}-e)\ \ge\ -\sum_{h\in R}F_h\Big[\frac{a_{ih}^2\,\mu_h^2}{\alpha\,\omega_0^2}+\frac{2𝔧}\alpha\,a_{ih}(1-a_{ih})\,\mu_h\Big] .
```

Now sum over the rows $`i`$ and divide by $`-\alpha`$. The coefficients are $`\frac{\delta_h}{\alpha^2\omega_0^2}=D(\delta_h)`$ and $`\frac{2𝔧}{\alpha^2}(1-\delta_h)=B(\delta_h)`$, because $`\alpha=\frac1{1+\kappa}`$. $`\square`$

**Lemma 10.5 (from below).** Let $`l\ge2`$. For every set $`R\subset T`$

```math
-\sum_{h,c\in R}X_{hc}\ \le\ \sum_{h\in R}F_h .
```

*Proof.* Fix the row $`i`$. We keep the notation of the last proof. The equations (10.8) and (10.9) were proved for $`l\ge2`$, only later steps of the last proof need $`l\ge3`$. Put $`\Delta_{hc}=u_h^\top x_c=1-Y_c+Q_{hc}`$, see (10.9).

*Step 1: $`\Delta_{hc}+\Delta_{ch}\le2`$.* By (10.8) and the same equation for $`a`$ in place of $`b`$

```math
y\,(Y_h+Y_c-Q_{hc}-Q_{ch})=K_{hc}[a]+K_{hc}[b]-2C_{hc}=K_{hc}[a-b]\ \ge\ 0 .
```

*Step 2: $`\eta_{hc}=1-\xi_{hc}-\Delta_{hc}\ge0`$.* By (10.8) $`\eta_{hc}=Y_c-Q_{hc}-\xi_{hc}=\frac{\beta-C}{1-C}-\frac{e-C}{1-e}`$ with $`\beta=K_{hc}[b]`$. Since $`\frac e{1-e}=\frac1l`$, this is

```math
\eta_{hc}=\frac1{1-C}\Big(\beta-C^2-\frac{(1-C)^2}l\Big) .\qquad\text{(10.12)}
```

So we need $`\beta\ge C^2+\frac{(1-C)^2}l`$.

Apply Lemma 10.2(b) to $`f_{hc}`$, $`t=a`$ and $`x=b`$. The $`l+1`$ numbers $`\lambda_\nu`$ have the sum 1, the sum of their squares is $`\beta`$, and $`C`$ is a weighted mean of them. Their arithmetic mean is $`e`$. So one of them, say $`\lambda`$, lies on the far side of $`C`$: $`\lambda\ge C`$ if $`C\ge e`$, and $`\lambda\le C`$ if $`C\le e`$. The other $`l`$ numbers have the sum $`1-\lambda`$, so $`\beta\ge\lambda^2+\frac{(1-\lambda)^2}l`$. This convex function of $`\lambda`$ is smallest at $`\lambda=e`$, so its value at $`\lambda`$ is at least its value at $`C`$.

*Step 3: a sum over $`h`$.* For a row $`r\ne i`$ the number $`a_{ih}(u_h)_r`$ is the probability that $`h`$ goes into row $`i`$ and row $`r`$ is not used. The sum over $`h\in T`$ is $`z_r-z_i(u_\ast)_r`$, because $`z_i(u_\ast)_r`$ is the probability that neither row is used. Since $`K_hx_h=u_h-u_\ast`$ and $`\sum_{h\in T}a_{ih}=1-z_i`$,

```math
\sum_{h\in T}a_{ih}\,K_hx_h=z-u_\ast\qquad\text{outside row }i .
```

Multiply by $`x_c=t^c/(\alpha(1-\theta_{ic}))`$. Outside row $`i`$ we have $`\sum_rz_rt^c_r=(1-w_c)-z_it^c_i=\alpha(1-F_c)-\alpha(1-\theta_{ic})\,a_{ic}`$, and $`u_\ast^\top x_c=1-Y_c`$. With $`Q_{cc}=Y_c`$ this is

```math
\sum_{h\in T}a_{ih}Q_{hc}=\frac{1-F_c}{1-\theta_{ic}}-a_{ic}-1+Y_c .
```

Together with Lemma 10.3(b)

```math
\sum_{h\in T,\,h\ne c}a_{ih}\,\eta_{hc}=\sum_{h\ne c}a_{ih}(Y_c-Q_{hc}-\xi_{hc})=1+\theta_{ic}-\frac{1-F_c}{1-\theta_{ic}}-z_i\varepsilon_c\ \le\ 1+\theta_{ic}-\frac{1-F_c}{1-\theta_{ic}} .
```

*Step 4: the end.* By step 1 $`\eta_{hc}+\eta_{ch}=2-2\xi_{hc}-\Delta_{hc}-\Delta_{ch}\ge-2\xi_{hc}`$. Sum this over all ordered pairs. The two orders give the same sum. All $`\eta_{hc}`$ are nonnegative, so $`h`$ may run over $`T\setminus c`$ in place of $`R\setminus c`$. So

```math
-\sum_{h,c\in R}X_{hc}\ \le\ \sum_{c\in R}\sum_ia_{ic}\sum_{h\in R,\,h\ne c}a_{ih}\,\eta_{hc}\ \le\ \sum_{c\in R}\Big[1+F_c-(1-F_c)\sum_i\frac{a_{ic}}{1-\theta_{ic}}\Big] ,
```

where (10.3) was used. By Jensen's inequality and (10.3) the last sum over $`i`$ is at least $`\frac1{1-F_c}`$. So the square bracket is at most $`F_c`$. $`\square`$

## 10.6 The price of a set of columns

Let $`l\ge3`$ and $`0\le\vartheta\lt1`$. With the functions (10.7) put

```math
𝒦(\delta)=1+D(\delta)+B(\delta),\qquad ℒ(\delta)=(1+D(\delta))\,\vartheta^2+B(\delta)\,\vartheta .
```

**Lemma 10.6.** Let $`I\subset T`$ be a set of columns, which may be empty, $`p=\sum_{c\in I}a_c`$ and $`R=T\setminus I`$. If $`I`$ is not empty, let $`\vartheta\ge\frac12`$. Then

```math
\sum_{h\in R}\sigma_h\ \le\ \sum_{h\in R}\min\big(𝒦(\delta_h)F_h,\ ℒ(\delta_h)F_h+2(1-\vartheta)\,\delta_h\big)+\frac1l\sum_{h\in R}a_h^\top p .\qquad\text{(10.13)}
```

*Proof.* Let $`B_0\subset R`$ be any subset. Put $`\nu_h=1-\vartheta`$ for $`h\in B_0`$, $`\nu_h=0`$ for the other $`h\in R`$, and $`\mu_h=1-\nu_h`$. Since $`X`$ is symmetric,

```math
\sum_{h,c\in R}X_{hc}=\sum_{h,c\in R}\mu_h\mu_cX_{hc}+2\sum_{h\in R}\nu_h\sum_{c\in R}X_{hc}-\sum_{h,c\in R}\nu_h\nu_cX_{hc} .
```

By (10.5) $`\sum_{c\in R}X_{hc}=\sigma_h-F_h-\sum_{c\in I}X_{hc}`$. We use (10.5) once more for the sum of all $`\sigma_h`$, Lemma 10.4 for the first sum, and Lemma 10.5 with the set $`B_0`$, on which $`\nu_h`$ is constant, for the last sum:

```math
\sum_{h\in R}\sigma_h\ \le\ \sum_{h\in R}F_h\big[1+D(\delta_h)\mu_h^2+B(\delta_h)\mu_h-2\nu_h+\nu_h^2\big]+2\sum_{h\in R}\nu_h\sigma_h+\sum_{h\in R}(1-2\nu_h)\sum_{c\in I}X_{hc} .
```

For $`h\notin B_0`$ the square bracket is $`𝒦(\delta_h)`$. For $`h\in B_0`$ it is $`(1-\nu_h)^2+D\vartheta^2+B\vartheta=ℒ(\delta_h)`$. We have $`\sigma_h\le\delta_h`$, because $`a_h^\top z\ge0`$. If $`I`$ is not empty, then $`0\le1-2\nu_h\le1`$, and $`X_{hc}\le\frac1la_h^\top a_c`$ by Lemma 10.3(c). So the last sum is at most $`\frac1l\sum_{h\in R}a_h^\top p`$. Now take for $`B_0`$ the set of those $`h`$ for which the second number in the minimum is the smaller one. $`\square`$

**The gain of one step.** For $`l\ge1`$ and $`0\le F\le1`$ let

```math
\psi_l(F)=-\log(1+x)-l\,\log\Big(1-\frac xl\Big),\qquad x=\alpha\sqrt F=\frac{l\sqrt F}{l+1} .
```

Since $`\psi_l'(F)=\frac\alpha2\big[(1+x)(1-\frac xl)\big]^{-1}`$, the function $`\psi_l`$ increases, and $`\psi_l(0)=0`$. The product $`(1+x)(1-\frac xl)`$ increases for $`x\le\frac{l-1}2`$. So for $`l\ge3`$ the function $`\psi_l`$ is concave on $`[0,1]`$.

As in part 6 let $`A^{ℱ}`$ arise from $`A`$ by replacing every column in $`ℱ`$ by the average of the columns in $`ℱ`$. For $`h\in T`$ the number $`g_h=G(A^{ℱ})-G(A^{ℱ\cup h})`$ is the gain when the column $`h`$ is put in.

**Lemma 10.7.** $`g_h\ge\psi_l(F_h)`$.

*Proof.* By the page on the [backward step](proofs/reverse_step.md), in its second use, there are numbers $`y_1,\dots,y_{l+1}\ge-\frac1{l+1}`$ with

```math
g_h\ge-\sum_\nu\log(1+y_\nu),\qquad\sum_\nu y_\nu=0,\qquad\sum_\nu y_\nu^2=w_h-e=\alpha F_h ,
```

as in the proof of Lemma 7 of part 6. By Cauchy's inequality $`\max y_\nu\le\sqrt{\alpha\cdot\alpha F_h}=x`$. If $`x=0`$, nothing is to prove. Otherwise let $`g(y)=-\log(1+y)`$, and let $`q`$ be the quadratic polynomial with $`q=g`$ at $`x`$ and at $`-\frac xl`$ and $`q'=g'`$ at $`-\frac xl`$. For $`-1\lt y\le x`$ we have $`g(y)-q(y)=\frac16g'''(\cdot)\,(y+\frac xl)^2(y-x)\ge0`$, because $`g'''\lt0`$. The sum of $`q(y_\nu)`$ depends only on $`\sum y_\nu`$ and $`\sum y_\nu^2`$. The numbers $`x,-\frac xl,\dots,-\frac xl`$ have the same two sums, and for them $`q=g`$. So $`g_h\ge g(x)+l\,g(-\frac xl)=\psi_l(F_h)`$. $`\square`$

**One column at one level.** Let $`\lambda\ge0`$. For $`0\le\delta\le1`$ put

```math
R_l(\delta;\lambda,\vartheta)=\min_{(\delta-\frac{1-\delta}l)_+\le F\le1}\Big[\psi_l(F)-\lambda\min\big(𝒦(\delta)F,\ ℒ(\delta)F+2(1-\vartheta)\delta\big)\Big] .\qquad\text{(10.14)}
```

By (10.4), Lemma 10.7 and (10.13)

```math
\sum_{h\in R}g_h\ \ge\ \lambda\sum_{h\in R}\sigma_h-\frac\lambda l\sum_{h\in R}a_h^\top p+\sum_{h\in R}R_l(\delta_h;\lambda,\vartheta) .\qquad\text{(10.15)}
```

This is the bound that was announced: apart from $`\sigma_h`$ and $`a_h^\top p`$, whose means are known, only the squared lengths of the columns appear.

## 10.7 The average over the order of the columns

From here on the letters $`m,S,q,\lambda`$ have the meaning that is given now, and not the one of the sections before. Let $`I`$ be a set of $`m`$ columns, $`0\le m\le n-4`$. They are put in first. Let $`N=n-m`$, let $`p`$ be the sum of the columns in $`I`$ and

```math
S=\sum_{h\in I}\delta_h,\qquad q=\frac{p^\top(𝟏-p)}N .
```

**Proposition 10.8.** Let $`A`$ be positive. For every $`3\le l\le N-1`$ let $`\lambda_l\ge0`$ and $`0\le\vartheta_l\lt1`$, and $`\vartheta_l\ge\frac12`$ if $`m\ge1`$. Then

```math
\log P(A)\ \ge\ \sum_{h\in I}H_h-E(n,m)+\sum_{l=3}^{N-1}\Big[\lambda_l\Big(\frac{v-S+q}{N-1}-\frac ql\Big)+\frac1N\sum_{h\notin I}R_l(\delta_h;\lambda_l,\vartheta_l)\Big] ,\qquad\text{(10.16)}
```

where $`E(n,m)`$ is the number in Proposition 2 of the page [a few rows or columns](proofs/few_lines.md). Every square bracket may be replaced by 0, or by a mean of such brackets for several pairs $`(\lambda,\vartheta)`$. Moreover $`v-S+q\ge0`$ and

```math
0\ \le\ q\ \le\ \min\Big(\frac mn,\ \frac{m-S}N\Big) .\qquad\text{(10.17)}
```

*Proof.* Put the $`N`$ columns outside $`I`$ into a random order. For $`1\le l\le N`$ let $`ℱ`$ consist of the last $`l`$ of them. For $`l=N`$ the proof of Lemma 5 in part 6 gives $`G(A^{ℱ})\ge\sum_{h\in I}H_h-E(n,m)`$. For $`l=1`$ we have $`A^{ℱ}=A`$, and $`\log P(A)\ge G(A)`$. In between, $`G(A)`$ is the score for $`l=N`$ plus the gains $`g_h`$ for $`l=N-1,\dots,1`$, where $`h`$ is the column just before $`ℱ`$. Given $`ℱ`$, this $`h`$ is uniformly distributed over the $`r=N-l`$ columns of $`R=T\setminus I`$. All gains are nonnegative by Lemma 10.7, so the levels $`l=1,2`$ and every other level may be left out.

We divide (10.15) by $`r`$ and take the mean over $`ℱ`$. Put $`\bar p=𝟏-p`$, the sum of the columns outside $`I`$. Every $`h\notin I`$ lies in $`R`$ with probability $`\frac rN`$. If it does, then $`ℱ`$ is a uniformly distributed set of $`l`$ of the other $`N-1`$ columns outside $`I`$, so the mean of $`\frac1lz`$ is $`\frac{\bar p-a_h}{N-1}`$ and the mean of $`\sigma_h`$ is $`\delta_h-\frac{a_h^\top(\bar p-a_h)}{N-1}`$. Hence

```math
\mathrm{mean}\ \frac1r\sum_{h\in R}\sigma_h=\frac1N\cdot\frac{N\sum_{h\notin I}\delta_h-\|\bar p\|^2}{N-1},\qquad \mathrm{mean}\ \frac1r\sum_{h\in R}a_h^\top p=\frac{\bar p^\top p}N=q .
```

Here $`\sum_{h\notin I}\delta_h=1+v-S`$ and $`\|\bar p\|^2=𝟏^\top\bar p-p^\top\bar p=N-Nq`$. So the first mean is $`\frac{v-S+q}{N-1}`$, which gives (10.16). It is nonnegative by Cauchy's inequality for the $`N`$ columns outside $`I`$. A mean of valid lower bounds is a valid lower bound.

For (10.17) note $`Nq=m-\|p\|^2`$. The entries are nonnegative, so $`\|p\|^2\ge S`$, and $`\|p\|^2\ge\frac{m^2}n`$ by Cauchy's inequality. $`\square`$

The set $`I`$ and the numbers $`\lambda_l,\vartheta_l`$ may depend on the matrix, but not on the order of the columns.

**Lemma 10.9.** For fixed $`\delta,\lambda,\vartheta`$ the number $`R_l(\delta;\lambda,\vartheta)`$ does not fall when $`l\ge3`$ rises.

*Proof.* The functions $`\frac{1+\kappa}{(1-\kappa)(1-2\kappa)}`$ and $`\frac{4\kappa+2\kappa^3}{(1-\kappa)(1-2\kappa)}`$ increase for $`0\lt\kappa\lt\frac12`$. So $`𝒦(\delta)`$ and $`ℒ(\delta)`$ do not rise with $`l`$, and the interval of $`F`$ in (10.14) becomes smaller. It remains to show that $`\psi_l(F)`$ rises with $`l`$. Put $`t=\frac1{l+1}\le\frac14`$ and $`s=\sqrt F`$. Then $`x=(1-t)s`$, $`\frac xl=ts`$ and

```math
\psi_l(F)=-\log(1+s-ts)+(1-t)\sum_{k\ge1}\frac{t^{k-1}s^k}k .
```

The derivative with respect to $`t`$ is

```math
\frac s{1+s-ts}-s+\frac{s^2}2-\sum_{k\ge2}t^{k-1}s^k\Big(1-\frac{ks}{k+1}\Big)\ \le\ s^2\Big[\frac12-\frac{1-t}{1+s(1-t)}-t\Big(1-\frac{2s}3\Big)\Big] .
```

The square bracket rises with $`s`$, and for $`s=1`$ it is $`\frac t{2(2-t)}-\frac t3\le0`$. $`\square`$

## 10.8 The entropy of one column

**Lemma 10.10.** Let a column of $`A`$ have the squared length $`\delta`$ and the entropy share $`H_j`$. Put $`a=\frac1n+\sqrt{(1-\frac1n)(\delta-\frac1n)}`$. Then $`h_-(\delta)\le H_j\le h_+(\delta)`$ with

```math
h_-(\delta)=\frac{h(\delta)}\delta-n\,h(\tfrac1n),\qquad h_+(\delta)=h(a)+(n-1)\,h\Big(\frac{1-a}{n-1}\Big)-n\,h(\tfrac1n) .
```

Both functions do not fall when $`\delta`$ rises, and for fixed $`\delta`$ they do not fall when $`n`$ rises.

*Proof.* If $`\delta=\frac1n`$, all entries are $`\frac1n`$ and $`h_-=H_j=h_+=0`$. If $`\delta=1`$, the column is a unit vector and $`h_-=H_j=h_+`$. So for the two bounds let $`\frac1n\lt\delta\lt1`$. The function $`h(x)/x=\sum_{k\ge2}\frac{x^{k-1}}{k(k-1)}`$ is convex. Jensen's inequality with the weights $`a_{ij}`$, $`1\le i\le n`$, gives the lower bound. For the upper bound note that every entry is at most $`a`$, by Cauchy's inequality for the other $`n-1`$ entries. Let $`b=\frac{1-a}{n-1}\lt a`$, and let $`Q`$ be the quadratic polynomial with $`Q(b)=h(b)`$, $`Q'(b)=h'(b)`$ and $`Q(a)=h(a)`$. The third derivative of $`h`$ is $`(1-x)^{-2}\gt0`$, so $`h(x)-Q(x)`$ is a nonnegative multiple of $`(x-b)^2(x-a)`$ and hence $`\le0`$ for $`0\le x\le a`$. The sum of $`Q`$ over the column depends only on the sum and the sum of squares of the entries. The column $`(a,b,\dots,b)`$ has the same two sums, and there $`Q=h`$.

The function $`h_-`$ rises with $`\delta`$. The derivative of $`h(a)+(n-1)h(\frac{1-a}{n-1})`$ with respect to $`a`$ is $`h'(a)-h'(b)\ge0`$. Finally $`n\,h(\frac1n)=\sum_{k\ge2}\frac{n^{1-k}}{k(k-1)}`$ falls when $`n`$ rises. The number $`h_+(\delta)+n\,h(\frac1n)`$ is the largest value of $`\sum_ih(x_i)`$ for $`n`$ nonnegative numbers with the sum 1 and the sum of squares $`\delta`$, and a zero may be added to such a list. $`\square`$

## 10.9 From matrices to one variable

Let $`n_1\le n\le n_2`$ be a *block* of orders. A *cell* is given by a number $`𝔡\gt1`$ and intervals

```math
v\in[v_1,v_2],\qquad H(A)\in[H',H''],\qquad m\in[m_1,m_2],\qquad\tau\in[\tau_1,\tau_2] .
```

For a matrix $`A`$ let $`I`$ be the set of its *heavy* columns, those with $`\delta_h\gt\delta_\ast=\frac{𝔡}{n_1}`$. The other columns are *light*. Let $`m=|I|`$, and let $`\tau`$ be the share of the heavy columns in $`v`$:

```math
\tau v=\sum_{h\in I}\Big(\delta_h-\frac1n\Big)=S-\frac mn .
```

These numbers belong to the matrix, so we may choose parameters for each cell. For a cell with $`m=0`$ put $`\pi=1`$ below, and leave out everything about heavy columns.

**The parameters.** We use (10.16) twice, once with no first columns and once with the heavy columns first. Let $`0\le\pi\le1`$. For every level $`l`$ choose finitely many pairs $`(\lambda,\vartheta)`$ with nonnegative weights of sum at most 1, one family for each of the two uses, and $`\vartheta\ge\frac12`$ in the second one. In the first use only levels $`3\le l\le n_1-1`$ get weights, in the second one only levels $`3\le l\le n_1-m_2-1`$. We require $`m_2\le n_1-5`$. The pairs and weights are the same for all orders of the block and all $`m`$ of the cell. Let $`ℛ^0(\delta)`$ and $`ℛ^1(\delta)`$ be the sums of the weighted numbers $`R_l(\delta;\lambda,\vartheta)`$ over all levels, let $`\Lambda^0`$ and $`\Lambda^1`$ be the sums of the weighted $`\lambda`$, and $`\Lambda^{1\prime}`$ the sum of the weighted $`\lambda/l`$ in the second use. Choose further $`𝔠\ge0`$ and real numbers $`𝔟_0,𝔟_1`$. Let $`𝔢`$ be a number with

```math
𝔢+𝔠H\ \ge\ \mathrm{need}(n,H)\qquad\text{for }n_1\le n\le n_2\text{ and }H\in[H',H'']\text{ with }\tfrac12V_1(n)\lt H\lt H_1(n) .
```

For $`n\gt1000`$ the constant $`c`$ of section 10.2 is the one that belongs to $`v_2`$.

**The two tests.** Let $`𝔞_0`$ and $`𝔞_1`$ be numbers such that for all orders $`n`$ of the block and all $`m`$ of the cell, with $`N=n-m`$,

```math
\frac\pi n\,ℛ^0(\delta)+\frac{1-\pi}N\,ℛ^1(\delta)-𝔠\,h_+(\delta)\ \ge\ 𝔞_0+𝔟_0\,\delta\qquad\text{for }\tfrac1n\le\delta\le\delta_\ast ,\qquad\text{(10.18)}
```

```math
\frac\pi n\,ℛ^0(\delta)+(1-\pi-𝔠)\,\eta\ \ge\ 𝔞_1+𝔟_1\,\delta\qquad\text{for }\delta_\ast\le\delta\le1,\ \eta\in\{h_-(\delta),h_+(\delta)\} .\qquad\text{(10.19)}
```

**Proposition 10.11.** For every matrix of the cell, with $`S=\tau v+\frac mn`$,

```math
\begin{aligned}
\log P(A)-\mathrm{need}(n,H(A))\ \ge\ &\pi\,\Lambda^0\,\frac v{n-1}+(1-\pi)\Big[\Lambda^1\,\frac{v-S+q}{N-1}-q\,\Lambda^{1\prime}-E(n,m)\Big]-𝔢\\
&+(n-m)\,𝔞_0+𝔟_0\,(1+v-S)+m\,𝔞_1+𝔟_1\,S .
\end{aligned}\qquad\text{(10.20)}
```

*Proof.* Let first $`A`$ be positive. Take $`\pi`$ times (10.16) without first columns, where $`S=q=0`$ and $`N=n`$, plus $`1-\pi`$ times (10.16) with the heavy columns first. Subtract $`𝔢+𝔠H(A)`$ and write $`H(A)=\sum_hH_h`$. Then a light column contributes at least the left side of (10.18) with $`\delta=\delta_h`$, since $`𝔠\ge0`$ and $`H_h\le h_+(\delta_h)`$. A heavy column contributes the left side of (10.19) with $`\eta=H_h`$. This is affine in $`\eta`$, so by Lemma 10.10 it is at least $`𝔞_1+𝔟_1\delta_h`$. The sum of $`\delta_h`$ over the light columns is $`1+v-S`$. This proves (10.20).

If $`A`$ has zeros, take $`A_\epsilon=(1-\epsilon)A+\epsilon J`$ with the same set $`I`$ and the same parameters. For $`\epsilon\to0`$ all numbers in (10.16) are continuous ($`R_l`$ is the minimum of a continuous function over an interval with continuous ends), so (10.16) holds for $`A`$, and the rest of the proof does not need positive entries. $`\square`$

**The smallest value on a cell.** We have $`\frac v{n-1}\ge\frac v{n_2-1}`$. Since $`v-S+q\ge0`$, the denominator $`N-1`$ may be replaced by $`n_2-m_1-1`$. The program checks that $`\frac{\Lambda^1}{n_2-m_1-1}\le\Lambda^{1\prime}`$. Then the right side does not rise with $`q`$, and $`q`$ may be replaced by one of the two upper bounds $`\frac{m_2}{n_1}`$ and $`\frac{m-S}{n_1-m_2}`$ from (10.17). The number $`E(n,m)`$ does not fall when $`m`$ rises and does not rise when $`n`$ rises, because the function $`g`$ on the page [a few rows or columns](proofs/few_lines.md) is increasing and concave. So $`E(n,m)\le E(n_1,m_2)`$. After these replacements the right side of (10.20), with $`S=\tau v+m\varrho`$ and $`\varrho=\frac1n`$ as a variable of its own, is affine in each of the variables $`v,\tau,m,n,\varrho`$. Its smallest value on the box is therefore attained at a corner. If it is positive at all corners, (LW) is proved for all matrices of the cell.

**All matrices.** By (10.1) every matrix that is left has $`V_1(n)\lt v\lt2H_1(n)`$ and $`\frac v2\le H(A)\lt H_1(n)`$. If $`m\ge1`$, then $`\tau v\gt m\frac{𝔡-1}{n_1}`$. So

```math
m\lt\frac{v\,n_1}{𝔡-1},\qquad\frac{m(𝔡-1)}{n_1v}\lt\tau\le\min\Big(1,\frac mv\Big(1-\frac1n\Big)\Big) .
```

The program checks with fractions that the cells contain all these values of $`v,H(A),m,\tau`$ for every order of the block.

## 10.10 The computation

**What the program does.** The orders 100 to 4,299 are divided into 560 blocks. For each block there is a list of cells with the parameters $`\pi,𝔠,𝔟_0,𝔟_1`$ and the pairs $`(\lambda,\vartheta)`$ with their weights for groups of levels. The parameters come from a linear program, but this plays no role for the proof: every allowed choice gives a true bound. The program [check.py](programs/middle/check.py) does the following for every cell.

1. It computes numbers $`𝔞_0`$ and $`𝔞_1`$ for (10.18) and (10.19). The range of $`\delta`$ is divided into intervals. For an interval $`[\delta',\delta'']`$ every function is replaced by a bound that holds for all $`\delta`$ in it: $`\delta''`$ is used in $`D`$, $`h_+`$ and the price $`2(1-\vartheta)\delta`$, and $`\delta'`$ in $`B`$, $`h_-`$ and the lower end of $`F`$ in (10.14). For all orders of a block at once, $`n_2`$ is used in $`h_+`$ and $`n_1`$ in $`h_-`$ (Lemma 10.10), and for the factors $`\frac1n`$, $`\frac1N`$ and the products $`𝔟_0\delta,𝔟_1\delta`$ the end that gives the smaller value. Intervals are halved until the bound is good enough.
2. For the minimum over $`F`$ in (10.14) it takes a number $`F_\ast`$ in the interval, uses $`𝒦F`$ below $`F_\ast`$ and $`ℒF+2(1-\vartheta)\delta`$ above it. Both are upper bounds of the minimum in (10.14). Since $`\psi_l`$ is concave, only the ends of the two pieces count.
3. Neighbouring levels $`l`$ are counted with the smallest one of them. This is allowed by Lemma 10.9. The sum of $`\lambda/l`$ is taken over the true levels.
4. It computes $`𝔢`$ from the tables of section 10.2, on each piece where they are linear, and the value of (10.20) at all corners.

It also checks that $`\lambda\ge0`$, $`0\le\vartheta\lt1`$, $`0\le\pi\le1`$, $`𝔠\ge0`$ and $`m_2\le n_1-5`$, that the weights are allowed, that $`\vartheta\ge\frac12`$ where this is needed, and that the cells contain all matrices.

**Rounding.** The program computes in double precision. In the functions of $`\delta`$ the result of every operation is moved by $`2^{-50}`$ of its size in the safe direction, and for sums over the levels a bound for the rounding of the whole sum is subtracted. The few numbers that do not depend on $`\delta`$, namely $`n\,h(\frac1n)`$, $`E(n,m)`$, $`𝔢`$ and the sum of $`\lambda/l`$, get a fixed margin between $`10^{-14}`$ and $`10^{-9}`$ instead. We assume that the function `log1p` of the machine has a relative error of at most $`2^{-50}`$. The corners, the sums of $`\lambda`$ and the test that nothing is missing use fractions.

**Result.** For all 560 blocks and 119,385 cells the value of (10.20) is positive at all corners. The smallest one is 0.00045, at order 105. So (LW) holds for every order from 100 to 4,299, and Theorem 10.1 is proved. $`\blacksquare`$

**Second program.** [second.py](programs/middle/second.py) was written from the text of part 10 and shares no code with the first program. Both use the same parameters, the same tables and the formula (10.20). The two tests (10.18) and (10.19) are done by another method. The second program treats every order and every level alone, so it does not use Lemma 10.9. The minimum over $`F`$ is taken exactly. For $`\delta`$ it uses fixed points, and between two points a bound for the second derivative. Every array carries a bound for its rounding error (the rules are in the class `Num` of the program), and the logarithm is computed from its series. So the program only assumes that the four basic operations and the square root are rounded correctly (IEEE 754). It also certifies every order from 100 to 4,299. Its smallest value is 0.00069, at order 105.

**Controls.** Both programs refuse a list without a cell that is needed, an order clearly below the range of a list, and constants $`𝒦,ℒ`$ that are 10 % too large. The second program also refuses a value of $`\mathrm{need}`$ that is 20 % too large.

**The inputs.** The numbers $`V_1(n)`$ were computed with whole numbers and fractions. The numbers $`H_1(n)`$ and the functions $`\mathrm{need}`$ rest on sums in double precision with a safety margin, see [part 4](part4_far_from_J.md) and [Which lower bound is enough](proofs/enough.md).

**Why the proof stops at 100.** Every step of the proof loses a little, and for smaller orders fewer steps are left to pay for it. Just above order 100 the smallest values are only just positive (0.00045 at order 105). The cells with the smallest values have about 5 to 13 heavy columns, with squared lengths above $`\frac3n`$ to $`\frac5n`$, and $`v`$ between .5 and 1. In [part 11](part11_orders_81_to_99.md) some of the losses become smaller, and the proof reaches the order 81. In [part 12](part12_orders_47_to_80.md) a smaller lower bound for the permanent is enough, and the proof reaches the order 47.

The proof uses these published theorems: Brändén's inequality for real stable polynomials of degree at most 1 in every variable [[Br](part0_intro.md#references)], the preservation of real stability under derivatives in nonnegative directions [[Wa](part0_intro.md#references)], and the theorems that are listed at the end of [part 6](part6_large_orders.md#10-what-is-computed-and-with-which-rounding) for the inputs of section 10.2.

## 10.11 Files

| Content | Page | Programs |
|---|---|---|
| Theorems 3 and 4 | [Part 4](part4_far_from_J.md), [part 5](part5_near_J.md) | [far](programs/far), [near](programs/near) |
| The functions need | [Which lower bound is enough](proofs/enough.md), [Proposition 4.4](part4_far_from_J.md#48-a-criterion-for-every-h) | [requirement.py](programs/enough/requirement.py), [requirement.json](programs/enough/requirement.json), [need.txt](programs/enough/need.txt) |
| The entropy score and the first columns | [The entropy score](proofs/score.md), [a few rows or columns](proofs/few_lines.md), [Lemma 5 of part 6](part6_large_orders.md#4-the-first-columns) | none |
| Lemma 10.7, first step | [The backward step](proofs/reverse_step.md) | none |
| Section 10.9 | this page | [check.py](programs/middle/check.py), [second.py](programs/middle/second.py), [parameters](programs/middle/parameters), [output](verification/middle) |

**The parameter files.** `index.json` contains lines with the first order, the last order, a width and a file name. The orders from the first to the last are checked in blocks of this width with the parameters of this file. The last block may be shorter. A parameter file contains:

- `nref` $`=n_r`$ and `buckets` $`=b_0,b_1,\dots`$ with $`b_0=3`$. In a block that starts at $`n_1`$ the group with number $`j`$ contains the levels $`\lceil b_jn_1/n_r\rceil\le l\lt\lceil b_{j+1}n_1/n_r\rceil`$. The first group starts at $`l=3`$, and the last one ends at the highest level that is allowed.
- `regions`: each one has the interval `v`, the interval `H`, the number `c` $`=𝔡`$ and a list `cells`.
- For a cell: `m` $`=m_1,m_2`$, or `mu` $`=\mu_1,\mu_2`$, then $`m`$ runs from $`\lceil\mu_1n_1\rceil`$ to $`\lceil\mu_2n_2\rceil-1`$. The interval `share` is $`[\tau_1,\tau_2]`$. Values that no matrix can have are cut off: $`m_2`$ is replaced by $`\min(m_2,\lfloor\frac{v_2n_1}{𝔡-1}\rfloor)`$, and then $`\tau_1`$ by $`\max(\tau_1,\frac{m_1(𝔡-1)}{n_1v_2})`$. If nothing is left, the cell is skipped.
- `pi` $`=\pi`$, `kappa` $`=𝔠`$, `beta_light` $`=𝔟_0`$, `beta_heavy` $`=𝔟_1`$. The number `q` is 0 if $`\frac{m_2}{n_1}`$ is used for $`q`$, and 1 for $`\frac{m-S}{n_1-m_2}`$.
- `first0` and `firstI`: for every group of levels the triples of $`\lambda`$, $`\vartheta`$ and a weight, for the use without first columns and for the one with the heavy columns first. If `firstI` has fewer groups, its last group goes up to the highest level. The weights of a group are divided by their sum. `first0` is empty if $`\pi=0`$, and `firstI` is empty if $`\pi=1`$. The programs may round the weights down and the other parameters to multiples of $`2^{-30}`$, since every allowed choice is valid.
- `tol`: how finely the first program divides the range of $`\delta`$. It has no influence on the proof.

The second program treats every order as a block of its own, $`n_1=n_2=n`$.

**The table [requirement.json](programs/enough/requirement.json).** `cells` is the list of the ends $`x_0\lt x_1\lt\dots`$ of the cells of $`H`$. `R` has for every order the pairs $`[y,y']`$: on $`[x_i,x_{i+1}]`$ the function is linear with these values at the ends. `null` occurs only outside of $`\frac12V_1(n)\lt H\lt H_1(n)`$.
