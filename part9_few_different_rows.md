# Part 9. At most four different rows

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

**Theorem 9.1.** Let $`n\ge22`$, and let $`A`$ be a doubly stochastic matrix of order $`n`$ with at most four different rows, or with at most four different columns. Then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$.

Every row may be repeated as often as one likes, and zero entries are allowed. For at most two different rows the statement holds from order 11 on, with a [much shorter proof](proofs/two_kinds.md). With three or four different rows the orders 12 to 21 are not covered here.

**The idea.**

1. By Theorems 3 and 4 only a middle range of $`H(A)`$ is left. There a lower bound $`\log P(A)\ge c\,H(A)`$ with a constant near $`.63`$ is enough.
2. The [entropy score](proofs/score.md) $`G(A)\le\log P(A)`$ grows when groups of equal columns are separated. We separate the four groups one after the other.
3. The gain of one separation has an exact formula: two relative entropies, and the probability that a sum of independent yes/no variables equals its mean.
4. The largest constant loss in a split comes from the dependence between the rows. Two independent copies of a random assignment show that it is small.
5. From order 100 on the resulting constants are good enough by hand. For the orders 22 to 99 a program goes through all sizes of the four groups.

## 9.1 Notation, and what is enough

By transposition we may assume that $`A`$ has at most four different columns. Form four groups of equal columns. If there are fewer kinds, divide a group. We write $`d_m=m!/m^m`$, $`P(A)=\mathrm{per}\,A/d_n`$, $`h(x)=x+(1-x)\log(1-x)`$, $`u=\frac1n`$, $`H(A)=\sum h(a_{ij})-n^2h(u)`$, and $`D(x\Vert y)=x\log\frac xy+(1-x)\log\frac{1-x}{1-y}`$ for the relative entropy of two yes/no laws.

For a set $`B`$ of groups let $`|B|`$ be the number of its columns, and $`x_{iB}`$ the sum of row $`i`$ over these columns. With $`\beta(y)=h(y)-h(u)-h'(u)(y-u)\ge0`$ put

```math
\varphi_B(i)=|B|\,\beta\Bigl(\frac{x_{iB}}{|B|}\Bigr) .
```

Let $`p`$ be a partition of the four groups into *blocks*. The matrix $`A_p`$ arises from $`A`$ by averaging the columns in every block. Since $`\sum_ix_{iB}=|B|`$, the linear terms cancel, and

```math
H(A_p)=\sum_i\sum_{B\in p}\varphi_B(i) .\qquad\text{(9.1)}
```

For the partition $`f`$ into the four single groups $`A_f=A`$, and for one block $`A_p=J`$ and $`G(J)=0`$. By [Proposition 2](proofs/score.md) $`0\le G(A_p)\le G(A_c)\le G(A)`$, if the partition $`c`$ divides blocks of $`p`$.

**Lemma 9.2 (what is enough).** Let $`V_1=V_1(n)`$ and $`H_1(n)`$ be the limits of Theorems 4 and 3, $`r=\frac n{n-1}`$ and

```math
s_n=\frac{rV_1}2\Bigl(1+\frac{V_1-1}{3(n-1)}\Bigr) .
```

(LW) holds for $`A`$ if $`H(A)\le s_n`$ or $`H(A)\ge H_1(n)`$. If $`s_n\lt H(A)\lt H_1(n)`$, it is enough that $`\log P(A)\ge c(n)H(A)`$, or that $`\log P(A)\ge L_n(H(A))`$. Here $`c(n)`$ is the constant of [Proposition 6](proofs/enough.md#6-constants-for-every-order-from-11-up), and $`L_n(H)`$ is the logarithm of $`1+\max F(v,z)`$ with the function $`F`$ of [Proposition 4](proofs/enough.md#4-a-sharper-bound-for-single-orders), where $`v`$ runs over all values from $`V_1`$ on with $`\frac{rv}2(1+\frac{v-1}{3(n-1)})\le H`$, and $`z=\min(\sqrt v,\rho^{-1}(\frac H{rv}))`$. The function $`L_n`$ does not fall.

*Proof.* If $`v(A)\le V_1`$, use Theorem 4. If $`v(A)\gt V_1`$, then $`H(A)\gt s_n`$ by (1) on [that page](proofs/enough.md#6-constants-for-every-order-from-11-up). So $`H(A)\le s_n`$ leads to Theorem 4, and $`H(A)\ge H_1(n)`$ is Theorem 3. In between the two bounds are the Propositions 6 and 4, where $`v(A)`$ is one of the values $`v`$ in the maximum. When $`H`$ grows, there are more values $`v`$, and $`z`$ grows for each of them. ∎

## 9.2 Two ways to start

Put $`c_{n,1}=\frac{n-2}{n-1}`$, $`c_{n,k}=1-\frac k{n(k-1)+1}`$ for $`2\le k\le\frac n2`$, and $`c_{n,k}=c_{n,n-k}`$ for $`k\gt\frac n2`$. For two blocks of sizes $`k`$ and $`n-k`$

```math
G(A_p)\ \ge\ c_{n,k}H(A_p),\qquad c_{n,k}\ge\frac{n-1}{n+1} ,\qquad\text{(9.2)}
```

by the Proposition on the page about [two kinds of columns](proofs/two_kinds.md). The next lemma says a little more, row by row.

**Lemma 9.3 (the first cut).** Let $`p`$ have two blocks $`B,B'`$ of sizes $`k,l\ge2`$, $`k+l=n`$. Put $`\kappa=\frac kn`$, $`\delta=\frac{n-1}{kl}`$ and

```math
g(x)=\int_{\kappa}^x\log\frac{1-\delta\kappa(1-t)}{1-\delta(1-\kappa)t}\,dt .
```

Then $`g\ge0`$ is convex on $`[0,1]`$, and $`G(A_p)\ge\sum_ig(x_{iB})`$.

*Proof.* Both $`G(A_p)`$ and the sum are functions of the masses $`x_i=x_{iB}`$ with $`\sum x_i=k`$. For two rows with the masses $`x\ge\kappa\ge y`$ let $`D`$ be the derivative in the first mass minus that in the second. Section 2 of [the same page](proofs/two_kinds.md) shows $`DG\ge\Lambda(x,y)`$ with

```math
\Lambda(x,y)=\log\Bigl(1+\frac{\delta(x-y)}{1-\delta x(1-y)}\Bigr)=\log\frac{1-\delta y(1-x)}{1-\delta x(1-y)} .
```

We claim $`\Lambda(x,\kappa)+\Lambda(\kappa,y)\le\Lambda(x,y)`$. Multiplied out this is

```math
(1-\delta\kappa(1-x))(1-\delta y(1-\kappa))(1-\delta x(1-y))\ \le\ (1-\delta x(1-\kappa))(1-\delta\kappa(1-y))(1-\delta y(1-x)) .
```

On both sides the three products behind $`\delta`$ have the same sum and the same product. So only the terms with $`\delta^2`$ differ, and the left side minus the right side is $`-\delta^2(x-\kappa)(\kappa-y)(x-y)\le0`$. Now $`g'(x)=\Lambda(x,\kappa)`$ for $`x\ge\kappa`$ and $`g'(y)=-\Lambda(\kappa,y)`$ for $`y\le\kappa`$. Hence $`D(G-\sum g)\ge0`$. Move mass from rows above $`\kappa`$ to rows below $`\kappa`$ until all masses are $`\kappa`$, as in section 3 of that page. The difference $`G-\sum g`$ does not rise on the way and is $`0`$ at the end. The logarithm under the integral increases in $`t`$ and vanishes at $`t=\kappa`$, so $`g`$ is convex and nonnegative. ∎

**Lemma 9.4 (kept columns).** Let $`S\in p`$ be a block with $`n-k\ge2`$ columns, $`k\ge1`$. With the number $`E(n,k)`$ of the page on [a few rows or columns](proofs/few_lines.md)

```math
G(A_p)\ \ge\ \sum_i\sum_{B\in p,\,B\ne S}\varphi_B(i)-E(n,k),\qquad\text{(9.3)}
```

```math
G(A_p)\ \ge\ \lambda_{n,k}\bigl(H(A_p)-E(n,k)\bigr),\qquad\lambda_{n,k}=c_{n,k}\Bigl/\Bigl(c_{n,k}+\frac kn\cdot\frac{n-k}{n-k-1}\Bigr) .\qquad\text{(9.4)}
```

*Proof.* The proof of [Lemma 5](part6_large_orders.md#4-the-first-columns) in part 6 holds for every set of $`k`$ columns. Applied to $`A_p`$ and the columns outside $`S`$ it gives (9.3), if $`E(n,k)`$ is kept instead of its bound $`\frac{k^2}{4n(n-k)}`$. For (9.4) put $`Y=\sum_i(x_{iS}-\frac{n-k}n)^2`$ and let $`B`$ be the matrix in which also the columns outside $`S`$ are averaged. We have $`h''(x)=\frac1{1-x}\ge1`$, and $`h''\le\frac{n-k}{n-k-1}`$ on $`[0,\frac1{n-k}]`$. So

```math
\sum_i\varphi_S(i)\le\frac Y{2(n-k-1)},\qquad H(B)\ge\frac Y2\Bigl(\frac1{n-k}+\frac1k\Bigr)=\frac{nY}{2k(n-k)} ,
```

and $`G(A_p)\ge G(B)\ge c_{n,k}H(B)\ge c_{n,k}\frac nk\cdot\frac{n-k-1}{n-k}\sum_i\varphi_S(i)`$. Take $`\lambda`$ times (9.3) plus $`1-\lambda`$ times this inequality. For $`\lambda=\lambda_{n,k}`$ the block $`S`$ gets the coefficient $`\lambda`$ as well. ∎

## 9.3 The gain of one split

Let $`c`$ arise from $`p`$ by dividing one block of size $`M=l+m`$ into two blocks of sizes $`2\le l\le m`$. Let $`g\in\{1,2\}`$ be the number of the other blocks, with the sizes $`k_1`$ or $`k_1,k_2`$. Put

```math
q=\frac lM\le\frac12,\qquad w=1-q,\qquad V_0=lw=qwM .
```

Let $`a_i,b_i`$ be the masses of row $`i`$ in the two new blocks, $`z_i^*=a_i+b_i`$ and $`\theta_i^*=a_i/z_i^*`$. We assume first that $`A`$ is positive.

An *assignment* for a partition gives every row one block, such that every block $`B`$ is used $`|B|`$ times. Let $`\mu_p`$ and $`\mu_c`$ be the laws of largest entropy among the random assignments for $`p`$ and $`c`$ in which row $`i`$ gets the block $`B`$ with probability $`x_{iB}`$. Given the blocks, the columns inside a block can be distributed uniformly. So

```math
G(A_p)=\mathcal H(\mu_p)+\sum_{i,B}x_{iB}\log x_{iB}-\log C_p,\qquad C_p=\frac{n!}{\prod_B|B|!}\prod_B\Bigl(\frac{|B|}n\Bigr)^{|B|} .\qquad\text{(9.5)}
```

The law $`\mu_c`$ has product weights: the probability of an assignment is proportional to $`\prod_iw_{iB(i)}`$ with $`w_{iB}\gt0`$. To see this, subtract a small multiple of $`J`$ from $`A`$ and use Birkhoff's theorem. This gives a feasible law with full support, so the maximizer has full support, and Lagrange multipliers give the weights.

**The comparison law.** Let $`\nu`$ be the random assignment for $`p`$ whose weights are those of $`\mu_c`$, with the sum of the two new weights for the undivided block. Let $`U`$ be the set of the $`M`$ rows that get the undivided block, $`\xi_i=1`$ for $`i\in U`$ and $`0`$ otherwise, and $`z_i=E\xi_i`$. Given $`U`$, mark every $`i\in U`$ independently with probability $`\theta_i`$, the first new weight divided by the sum of both. Let $`Y`$ be the number of marks. Given $`Y=l`$, the marks turn $`\nu`$ into $`\mu_c`$. All weights of the first new block may be multiplied by one number without changing $`\mu_c`$. We choose this number such that $`EY=l`$, which is possible because $`EY`$ runs continuously from $`0`$ to $`M`$.

**Lemma 9.5 (exact gain).** With $`\mathrm{Bin}(M,q)`$ for the binomial law

```math
G(A_c)-G(A_p)=D(\mu_p\Vert\nu)+\sum_iz_i^*D(\theta_i^*\Vert\theta_i)+\log\frac{\Pr(Y=l)}{\Pr(\mathrm{Bin}(M,q)=l)} .\qquad\text{(9.6)}
```

*Proof.* The probability of an assignment under $`\mu_c`$ is the probability of its parent under $`\nu`$, times $`\theta_i`$ for the marked and $`1-\theta_i`$ for the unmarked rows of $`U`$, divided by $`\Pr(Y=l)`$. The logarithm of the probability under $`\nu`$ is a sum over the rows plus a constant, so its mean depends only on the marginals and is the same under $`\mu_c`$ and $`\mu_p`$, namely $`-\mathcal H(\mu_p)-D(\mu_p\Vert\nu)`$. Therefore

```math
-\mathcal H(\mu_c)=-\mathcal H(\mu_p)-D(\mu_p\Vert\nu)+\sum_i\bigl[a_i\log\theta_i+b_i\log(1-\theta_i)\bigr]-\log\Pr(Y=l) .
```

Insert this in (9.5), and use $`C_c/C_p=\Pr(\mathrm{Bin}(M,q)=l)`$. ∎

## 9.4 The two relative entropies

**Stability.** For a block $`B`$ of $`p`$ with $`N`$ columns let $`F(x)`$ be the mean of $`\prod x_i`$ over the rows $`i`$ that get $`B`$ under $`\nu`$. It is a coefficient of a product of linear forms with positive coefficients. By T2 in the [introduction](part0_intro.md#05-a-lower-bound-for-the-permanent-of-a) it is real stable, and it is homogeneous of degree $`N`$ with $`F(1,\dots,1)=1`$. The same holds with degree $`n-N`$ for the rows that do not get $`B`$, because $`\prod_ix_i\cdot F(1/x)`$ is real stable as well. In both cases let $`\pi_i=\partial_iF(1,\dots,1)`$ be the probability that row $`i`$ is counted, and $`N`$ the degree. Then for all $`r_i\ge0`$

```math
F(r)\ \le\ \Bigl(\frac1N\sum_i\pi_ir_i\Bigr)^N .\qquad\text{(9.7)}
```

Indeed for positive $`r_i`$ the polynomial $`t\mapsto F(r+t\mathbf1)`$ has only negative zeros, its leading coefficient is $`1`$, and the coefficient of $`t^{N-1}`$ is $`\sum\pi_ir_i`$. Now use the inequality of the means.

**Lemma 9.6.** Let $`\varepsilon_{iB}`$ be the difference of the probabilities that row $`i`$ gets the block $`B\in p`$ under $`\mu_p`$ and under $`\nu`$. Let $`0\le\omega\lt1`$ and $`v_i=z_i(\theta_i-q)`$, $`v_i^*=a_i-qz_i^*`$.

(a) If $`g=1`$ put $`e^2=\sum_i\varepsilon_{i1}^2`$ and $`\omega'=\omega`$, and if $`g=2`$ put $`e^2=\sum_i(\varepsilon_{i1}^2+\varepsilon_{i2}^2)`$ and $`\omega'=\frac\omega2`$, where the numbers 1, 2 stand for the other blocks. Then

```math
D(\mu_p\Vert\nu)\ \ge\ \frac{1-\omega}2\sum_iD(z_i^*\Vert z_i)+\omega'e^2 .
```

(b) For every $`T\gt0`$ and every row

```math
\frac{1-\omega}2D(z_i^*\Vert z_i)+z_i^*D(\theta_i^*\Vert\theta_i)+Tv_i^2\ \ge\ \frac{T\,v_i^{*2}}{1+2TR_i} .\qquad\text{(9.8)}
```

Here $`\frac1{R_i}=\int_0^1\frac{2(1-t)}{\rho(z(t),\theta(t))}dt`$ with $`\rho(z,\theta)=z\theta(1-\theta)+\frac2{1-\omega}z(1-z)(\theta-q)^2`$. The point $`(z(t),\theta(t))`$ runs from a minimizer $`(z,\theta)`$ of the left side to $`(z_i^*,\theta_i^*)`$, on a straight line in the coordinates $`(z\theta,z(1-\theta))`$.

(c) $`R_i\le R=\max(\frac14,\frac{w^2}2)`$ for $`\omega=0`$.

(d) Drop the index $`i`$, and put $`d^*=|\theta^*-q|`$, $`k_z=\frac{4T}{1-\omega}v^{*2}`$, $`k_\theta=2Tz^*d^*`$. For the minimizer $`z\le z^*`$, $`\theta`$ lies between $`q`$ and $`\theta^*`$, and

```math
D(z^*\Vert z)\le\frac{2T}{1-\omega}v^{*2},\qquad D(\theta^*\Vert\theta)\le Tz^*d^{*2} .
```

If $`k_z\lt1`$, then $`1-z\le\frac{1-z^*}{1-k_z}`$. If $`k_\theta\lt1`$, then $`1-\theta\le\frac{1-\theta^*}{1-k_\theta}`$ for $`\theta^*\gt q`$ and $`\theta\le\frac{\theta^*}{1-k_\theta}`$ for $`\theta^*\lt q`$. On the way $`(1-t)z+tz^*\le z(t)\le z^*`$, and $`\theta(t)`$ has covered at least the part $`t`$ of the way from $`\theta`$ to $`\theta^*`$.

*Proof.* (a) For every positive function $`f`$ of the assignment $`D(\mu_p\Vert\nu)\ge E_{\mu_p}\log f-\log E_\nu f`$. Take the product of $`\pi_i^*/\pi_i`$ over the rows that get $`B`$, where $`\pi_i^*`$ and $`\pi_i`$ are the probabilities of this under $`\mu_p`$ and $`\nu`$. By (9.7) $`E_\nu f\le1`$. So $`D(\mu_p\Vert\nu)\ge\sum_i\pi_i^*\log(\pi_i^*/\pi_i)`$. The same holds for the rows that do not get $`B`$. The mean of both bounds is $`\frac12\sum_iD(\pi_i^*\Vert\pi_i)`$, and by $`D(x\Vert y)\ge2(x-y)^2`$ it is at least $`\sum_i\varepsilon_{iB}^2`$. Take the first form for the undivided block with weight $`1-\omega`$, and the second one for the other blocks with total weight $`\omega`$, shared equally. For $`g=1`$ there is one other block.

(b) In the coordinates $`x=z\theta`$, $`y=z(1-\theta)`$ the first two terms on the left are the Bregman divergence from $`(z,\theta)`$ to $`(z^*,\theta^*)`$ of the convex function

```math
\psi=\tfrac{1-\omega}2\bigl[z\log z+(1-z)\log(1-z)\bigr]+x\log\tfrac xz+y\log\tfrac yz,\qquad z=x+y .
```

So they are equal to $`\int_0^1(1-t)\,\psi''[\eta]\,dt`$ with the displacement $`\eta`$ on the line. The quadratic form is $`\psi''[\eta]=\frac{1-\omega}2\cdot\frac{dz^2}{z(1-z)}+\frac{z\,d\theta^2}{\theta(1-\theta)}`$. The number $`x-qz`$ is linear on the line, it runs from $`v`$ to $`v^*`$, and its differential is $`(\theta-q)dz+z\,d\theta`$. By Cauchy's inequality $`(v^*-v)^2\le\rho\,\psi''[\eta]`$ at every $`t`$. So the two terms are at least $`(v^*-v)^2/(2R_i)`$. The minimum of $`(v^*-v)^2/(2R_i)+Tv^2`$ over $`v`$ is the right side of (9.8).

(c) Let $`\omega=0`$, $`x=|\theta-q|`$ and $`\alpha=\theta(1-\theta)`$. The maximum of $`\rho`$ over $`z\in[0,1]`$ is $`\alpha\le\frac14`$ if $`\alpha\ge2x^2`$, and $`\frac18(\frac\alpha x+2x)^2`$ otherwise. On each side of $`q`$ the bracket is $`\frac{qw}x\pm(w-q)+x`$, which is positive and convex in $`x`$. So the largest value is taken where $`\alpha=2x^2`$, and there it is $`\alpha\le\frac14`$, or at $`\theta\in\{0,1\}`$, and there it is $`\frac{q^2}2`$ or $`\frac{w^2}2`$.

(d) If $`z\gt z^*`$, replacing $`z`$ by $`z^*`$ lowers the left side of (9.8). The same is true for moving $`\theta`$ to the nearer end of the interval between $`q`$ and $`\theta^*`$. At $`(z^*,\theta^*)`$ the left side is $`Tv^{*2}`$, which gives the two bounds on $`D`$. The derivative in $`z`$ gives $`z^*-z=\frac{4T}{1-\omega}z^2(1-z)(\theta-q)^2\le k_z(1-z)`$, and the derivative in $`\theta`$ gives $`\theta^*-\theta=\frac{2Tz^2}{z^*}\theta(1-\theta)(\theta-q)`$. The claims follow. If a coordinate of the minimizer is $`0`$ or $`1`$, the same equations show that the target has the same coordinate, or $`v^*=0`$. Finally $`z(t)`$ is affine in $`t`$, and $`\theta(t)`$ is the mean of $`\theta`$ and $`\theta^*`$, where $`\theta^*`$ has the weight $`\frac{tz^*}{(1-t)z+tz^*}\ge t`$. ∎

So $`R_i`$ can be bounded for a whole cell of targets $`(z^*,\theta^*)`$: divide $`[0,1]`$ into five parts and take on each part the largest value of $`\rho`$ over the rectangle that (d) allows.

## 9.5 The probability of the mean

For $`i,j\ge1`$ put $`v_{ij}=\frac{ij}{i+j}`$ and $`L_{ij}=\log d_i+\log d_j-\log d_{i+j}`$, the negative logarithm of $`\Pr(\mathrm{Bin}(i+j,\frac i{i+j})=i)`$. Put $`v_{00}=L_{00}=0`$. So $`V_0=v_{lm}`$.

**Lemma 9.7.** Let $`s\gt0`$ and $`T=\frac s{2V_0}`$. Then

```math
\log\frac{\Pr(Y=l)}{\Pr(\mathrm{Bin}(M,q)=l)}\ \ge\ T\,(V_0-\mathrm{Var}\,Y)-E_0(s),\qquad E_0(s)=\max_{i,j}\bigl\{L_{ij}-L_{lm}+T(V_0-v_{ij})\bigr\} ,\qquad\text{(9.9)}
```

where $`(i,j)`$ runs over $`(0,0)`$ and all pairs with $`1\le i\le l`$, $`1\le j\le m`$. If $`V_0\ge1`$, then

```math
E_0(1)\ \le\ \frac1{12M}+\frac1{36V_0^2}+\frac1{144l^2}+\frac1{144m^2} .\qquad\text{(9.10)}
```

*Proof.* The generating polynomial of $`Y`$ is $`F(1-\theta+x\theta)`$ with the polynomial $`F`$ of the undivided block. It has only real zeros, and none is positive. So $`Y`$ has the law of a sum of $`M`$ independent yes/no variables with probabilities $`y_1,\dots,y_M`$ of sum $`l`$. We minimize $`\log\Pr(Y=l)+T\,\mathrm{Var}\,Y`$ over all such probabilities. The minimum exists, since $`\Pr(Y=l)\gt0`$ for an integer mean $`l`$. Fix the sum of two of the probabilities. Then $`\Pr(Y=l)`$ and $`\mathrm{Var}\,Y`$ are affine in their product, so the function is concave in the product. Take a minimizer with the smallest number of probabilities strictly between $`0`$ and $`1`$. If two of these were different, their product would lie strictly inside its range, and the function would be constant on this range. At the lower end one of them is $`0`$ or $`1`$, a contradiction. So all of them are equal. If there are $`i+j`$ of them, and $`i`$ further successes are needed, then their common value is $`\frac i{i+j}`$, and the function has the value $`-L_{ij}+Tv_{ij}`$. This is (9.9).

For (9.10) write $`\log d_m=\frac12\log(2\pi m)-m+r_m`$. By Stirling's formula in the form of Robbins $`\frac1{12m+1}\lt r_m\lt\frac1{12m}`$. So $`L_{ij}=\frac12\log(2\pi v_{ij})+r_i+r_j-r_{i+j}`$, where the last three terms are together between $`0`$ and $`\frac1{12v_{ij}}`$, and

```math
L_{lm}\ge\tfrac12\log(2\pi V_0)+\frac1{12V_0}-\frac1{144l^2}-\frac1{144m^2}-\frac1{12M} .
```

Put $`x=v_{ij}/V_0\le1`$. For $`x\ge\frac12`$ use $`\log x\le-(1-x)-\frac12(1-x)^2`$ and $`\frac1x-1\le2(1-x)`$. With $`y=1-x`$ the value in (9.9) is at most $`-\frac{y^2}4+\frac y{6V_0}+\frac1{12M}+\frac1{144l^2}+\frac1{144m^2}`$, and $`-\frac{y^2}4+\frac y{6V_0}\le\frac1{36V_0^2}`$. For $`(i,j)\ne(0,0)`$ and $`x\lt\frac12`$ we have $`v_{ij}\ge\frac12`$. The function $`\frac12\log\frac v{V_0}+\frac12-\frac v{2V_0}+\frac1{12v}`$ increases for $`\frac12\le v\le\frac{V_0}2`$, and at $`v=\frac{V_0}2`$ it is $`\frac14-\frac12\log2+\frac1{6V_0}`$. After subtracting $`\frac1{12V_0}`$ this is negative for $`V_0\ge1`$. For $`(0,0)`$ the value is $`\frac12-L_{lm}\le\frac12-\frac12\log(2\pi V_0)\lt0`$. ∎

**The variance.** Put $`u_i=\theta_i-q\in[-q,w]`$, so $`v_i=z_iu_i`$. Since $`\sum_i\xi_i=M`$ and $`\sum_iz_iu_i=EY-qM=0`$,

```math
\mathrm{Var}\,Y=\sum_iz_i\theta_i(1-\theta_i)+\mathrm{Var}\sum_i\xi_iu_i=V_0-\sum_iv_i^2+X,\qquad X=\sum_{i\ne j}\mathrm{Cov}(\xi_i,\xi_j)\,u_iu_j .\qquad\text{(9.11)}
```

So (9.6) to (9.11) give for every $`s\gt0`$ and $`0\le\omega\lt1`$

```math
G(A_c)-G(A_p)\ \ge\ \sum_i\frac{T\,v_i^{*2}}{1+2TR_i}+\omega'e^2-T\,X-E_0(s) .\qquad\text{(9.12)}
```

## 9.6 The dependence between the rows

It remains to bound $`X`$ from above.

**Two copies.** $`X`$ is affine in every single $`u_i`$. For an upper bound we may therefore take all $`u_i\in\{w,-q\}`$. Let $`B,B'`$ be two independent assignments with the law $`\nu`$. Name the undivided block 0 and the others 1, 2. The rows in which the two assignments differ form three sets: the $`a`$ rows with the pair $`\{0,1\}`$, the $`b`$ rows with $`\{0,2\}`$ and the $`c`$ rows with $`\{1,2\}`$. Let $`p_a,p_b,p_c`$ be the numbers of rows with $`u_i=w`$ in them. Given the unordered pairs, all orders of the pairs that respect the sizes of the blocks are equally likely, since the product of the weights does not change. Let $`x`$ be the number of rows among the $`a`$ in which $`B`$ has the block 0. The sizes of the blocks then give the numbers for the other two sets, and $`x`$ has a law proportional to

```math
\binom ax\binom b{\frac{a+b}2-x}\binom c{\frac c2+x-\frac a2} .
```

Given $`x`$, the orders in the sets are uniform with these numbers. Let $`\varrho`$ be the mean of $`(2x-a)^2`$, and $`\bar u_a,\bar u_b`$ the means of $`u_i`$ on the first two sets. The variance of $`\sum\xi_iu_i`$ is half the mean of $`(\sum(\xi_i-\xi_i')u_i)^2`$, and the diagonal terms are half the mean of $`\sum u_i^2`$ over the first two sets. With the formula for sampling without replacement we get $`X=E\,\mathcal J`$ with

```math
\mathcal J=\frac12\Bigl[\varrho(\bar u_a-\bar u_b)^2+\sum_{\text{sets }a,b\text{ of size }t\ge2}\frac t{t-1}\Bigl(1-\frac\varrho{t^2}\Bigr)\sum(u_i-\bar u)^2-\sum u_i^2\Bigr] .\qquad\text{(9.13)}
```

If one of the first two sets is empty, $`\varrho=0`$. The number $`\mathcal J`$ depends only on the *configuration* $`(p_a,a,p_b,b,p_c,c)`$. The numbers $`a,b,c`$ are all even or all odd. For $`g=1`$ only the first set exists, and $`a`$ is even.

**Lemma 9.8.** (a) For every order $`X\le\Delta`$ with

```math
\Delta=\tfrac12\Bigl(qw+.586\,q-\frac{q^2}2\Bigr)\ \text{ for }g=1,\qquad\Delta=2qw\ \text{ for }g=2 .
```

(b) Let $`\mathbf M^+,\mathbf M^-`$ be positive semidefinite matrices with diagonal $`1`$, whose rows and columns belong to the blocks of $`p`$. For two assignments put $`\mathcal K(B,B')=\prod_{u_i=w}\mathbf M^+_{B(i)B'(i)}\prod_{u_i=-q}\mathbf M^-_{B(i)B'(i)}`$. Let $`\gamma_j\ge0`$ be numbers and $`\mathcal K_j`$ such kernels. If $`\mathcal J+\sum_j\gamma_j\mathcal K_j\le\Delta`$ for all configurations with $`a+b+c\le n`$, then $`X\le\Delta`$.

(c) Let $`\delta_{iB}`$ be the probability that row $`i`$ gets the block $`B\in p`$ under $`\nu`$, minus $`\frac{|B|}n`$, and $`\mathcal S=\sum_i\sum_{B\in p}\delta_{iB}^2/|B|`$. Let $`X\le\Delta`$ be known. Let $`\gamma_j,\vartheta_j\ge0`$, $`\tau_j\ge0`$, and let $`t_j`$, $`N_j`$, $`m_j`$ belong together as in one column of this table:

| set size $`t_j`$ | $`a`$ | $`b`$ | $`c`$ | $`a+b`$ | $`a+c`$ | $`b+c`$ |
|---|---|---|---|---|---|---|
| $`N_j`$ | $`\min(M,k_1)`$ | $`\min(M,k_2)`$ | $`\min(k_1,k_2)`$ | $`\min(M,n-M)`$ | $`\min(k_1,n-k_1)`$ | $`\min(k_2,n-k_2)`$ |
| $`m_j`$ | $`\sum\pi_{i0}\pi_{i1}`$ | $`\sum\pi_{i0}\pi_{i2}`$ | $`\sum\pi_{i1}\pi_{i2}`$ | $`\sum\pi_{i0}(1-\pi_{i0})`$ | $`\sum\pi_{i1}(1-\pi_{i1})`$ | $`\sum\pi_{i2}(1-\pi_{i2})`$ |

where $`\pi_{iB}`$ are the probabilities under $`\nu`$. Suppose that $`\mathcal J+\sum_j\gamma_j\mathcal K_j-\sum_j\vartheta_j\tau_j^{t_j}\le\mathcal D`$ for all configurations with $`a\le2\min(M,k_1)`$, $`b\le2\min(M,k_2)`$, $`c\le2\min(k_1,k_2)`$ and $`a+b+c\le n`$. Then

```math
X\ \le\ \mathcal D+\sum_j\vartheta_j\Bigl(1-\frac{m_j(1-\tau_j^2)}{N_j}\Bigr)_+^{N_j} .\qquad\text{(9.14)}
```

The right side is a convex function $`\Phi`$ of the matrix $`\Gamma=(\sum_i\delta_{iB}\delta_{iB'})`$, $`B,B'`$ in the other blocks, and $`\mathcal S`$ is linear in $`\Gamma`$. Let $`\eta\ge0`$ and $`r\gt0`$, and let the convex hull of $`0`$ and points $`\Gamma_1,\Gamma_2,\dots`$ with $`\mathcal S\ge r`$ contain all positive semidefinite $`\Gamma`$ with $`\mathcal S\le r`$. Then

```math
X\le\zeta+\eta\,\mathcal S,\qquad\zeta=\max\bigl(\Phi(0),\ \max_j\Phi(\Gamma_j)-\eta r,\ \Delta-\eta r\bigr) .\qquad\text{(9.15)}
```

*Proof of (a).* For one set of size $`t`$ with $`p`$ rows with $`u_i=w`$ and $`\varrho=0`$ the number (9.13) is

```math
\mathcal J(t,p)=pq-\frac{tq^2}2-\frac{p(p-1)}{2(t-1)}\qquad(t\ge2) ,
```

and it is not positive for $`t=1`$. For $`p=0`$ this is not positive, for $`p=1`$ it is at most $`q-q^2=qw`$. For $`p\ge2`$ the inequality of the means for $`\frac{(t-1)q^2}2`$ and $`\frac{p(p-1)}{2(t-1)}`$ gives $`\mathcal J(t,p)\le q(p-\sqrt{p(p-1)})-\frac{q^2}2\le.586\,q-\frac{q^2}2\le qw`$.

Let $`g=1`$. The parity of $`p_a`$ is that of the difference of two independent numbers with the same law, the numbers of rows of $`U`$ with $`u_i=w`$ for $`B`$ and for $`B'`$. So $`p_a`$ is odd with probability at most $`\frac12`$. For odd $`p_a`$ we have $`\mathcal J\le qw`$ and for even $`p_a`$ $`\mathcal J\le.586\,q-\frac{q^2}2`$.

Let $`g=2`$. If one of the first two sets is empty, $`\mathcal J\le qw`$. Otherwise the third binomial coefficient falls in $`|x-\frac a2|`$, so it does not raise the mean of $`(2x-a)^2`$. Hence $`0\le\varrho\le\frac{ab}{a+b-1}`$, the value without that factor. The number $`\mathcal J`$ is affine in $`\varrho`$. At the upper end it is the value for one set of size $`a+b`$ with $`\varrho=0`$, at most $`qw`$. At $`\varrho=0`$ it is the sum of the values for the two sets, at most $`2qw`$.

*Proof of (b).* A tensor product of positive semidefinite matrices is positive semidefinite. So $`\mathcal K(B,B')`$ is a scalar product of a vector of $`B`$ with the same vector of $`B'`$. For independent $`B,B'`$ with one law the mean is a squared length, and $`E\mathcal K\ge0`$. Rows in which $`B`$ and $`B'`$ agree give the factor $`1`$. So $`\mathcal K`$ depends only on the configuration, and $`X=E\mathcal J\le\Delta-\sum\gamma_jE\mathcal K_j\le\Delta`$.

*Proof of (c).* We need $`E\tau^{t_j}\le(1-m_j(1-\tau^2)/N_j)_+^{N_j}`$ for every $`\tau\ge0`$. Each of the six sizes is $`T_1+T_2`$, where $`T_1`$ counts the rows with $`B(i)\in\mathcal R`$ and $`B'(i)\in\mathcal R'`$, and $`T_2`$ is the same with $`B`$ and $`B'`$ exchanged. Here $`\mathcal R`$ is one block, and $`\mathcal R'`$ is another block or the set of all other blocks. By Cauchy's inequality $`E\tau^{T_1+T_2}\le E\tau^{2T_1}`$. Fix $`B'`$ first. The events $`B(i)\in\mathcal R`$ are negatively associated, because their generating polynomial is real stable (Borcea, Brändén and Liggett [BBL]). The factors $`1+(\tau^2-1)\mathbf1(B(i)\in\mathcal R)`$ are all falling or all rising in these events, so

```math
E\bigl[\tau^{2T_1}\,|\,B'\bigr]\ \le\ \prod_{i:\,B'(i)\in\mathcal R'}x_i,\qquad x_i=1+(\tau^2-1)\Pr(B(i)\in\mathcal R)\ge0 .
```

The number of factors is fixed, namely the number $`N'`$ of columns in $`\mathcal R'`$. By (9.7) for $`B'`$ and $`\mathcal R'`$ the mean over $`B'`$ is at most $`(\frac1{N'}\sum_i\Pr(B'(i)\in\mathcal R')x_i)^{N'}=(1-m_j(1-\tau^2)/N')^{N'}`$. In the other order one gets the number of columns in $`\mathcal R`$. Take the smaller one. As in (b) this gives (9.14).

The numbers $`m_j`$ are affine in $`\Gamma`$, because $`\sum_i\delta_{iB}=0`$ and $`\delta_{i0}=-\delta_{i1}-\delta_{i2}`$. The function $`m\mapsto(1-m(1-\tau^2)/N)_+^N`$ is convex, so $`\Phi`$ is convex, and so is $`\Phi-\eta\mathcal S`$. For $`\mathcal S\le r`$ it is at most its largest value at $`0`$ and the points $`\Gamma_j`$, where $`\eta\mathcal S\ge\eta r`$. For $`\mathcal S\ge r`$ we have $`X\le\Delta\le\zeta+\eta r`$. ∎

For two other blocks the positive semidefinite $`\Gamma`$ with $`\mathcal S=r`$ form a disk in suitable coordinates, and we take the corners of a polygon with 16 sides around it. For one other block $`\Gamma`$ is a number.

## 9.7 One split, in the form that is used

**Proposition 9.9.** Let $`A`$ be doubly stochastic with four groups of equal columns, zeros allowed, and let $`c`$ arise from $`p`$ by a split as in section 9.3. Let $`s\gt0`$ and $`T=\frac s{2V_0}`$.

(a) With $`\Delta`$ from Lemma 9.8, $`R=\max(\frac14,\frac{w^2}2)`$ and $`C=2V_0\max_{i=l,m}\frac{i\,h(1/i)-M\,h(1/M)}{(1-i/M)^2}`$

```math
G(A_c)-G(A_p)\ \ge\ b_s\bigl(H(A_c)-H(A_p)\bigr)-e_s,\qquad b_s=\frac s{C(1+sR/V_0)},\qquad e_s=E_0(s)+T\Delta .\qquad\text{(9.16)}
```

Moreover $`C\le1+\frac w{l-1}`$.

(b) With $`\omega=0`$ in Lemma 9.6

```math
G(A_c)-G(A_p)\ \ge\ \sum_i\frac{T\,v_i^{*2}}{1+2TR_i}-E_0(s)-T\Delta .\qquad\text{(9.17)}
```

(c) Let $`X\le\zeta+\eta\mathcal S`$ as in (9.15), let $`\Lambda`$ be the largest eigenvalue of the quadratic form $`\sum_{B\in p}\delta_B^2/|B|`$ in the deviations $`\delta_B`$ of the other blocks, $`c_1=\frac2{u^2}(-u-\log(1-u))`$, and suppose $`\omega'\gt T\eta\Lambda`$. Then

```math
G(A_c)-G(A_p)\ \ge\ \sum_i\frac{T\,v_i^{*2}}{1+2TR_i}-\sigma H(A_p)-E_0(s)-T\zeta,\qquad\sigma=\frac{2T\eta}{c_1}\cdot\frac{\omega'}{\omega'-T\eta\Lambda} .\qquad\text{(9.18)}
```

*Proof.* For positive $`A`$, (b) is (9.12) with $`\omega=0`$ and $`X\le\Delta`$. For (a) use $`R_i\le R`$ and

```math
H(A_c)-H(A_p)=\sum_i\Bigl[l\,h\Bigl(\frac{a_i}l\Bigr)+m\,h\Bigl(\frac{b_i}m\Bigr)-M\,h\Bigl(\frac{z_i^*}M\Bigr)\Bigr]\ \le\ \frac C{2V_0}\sum_iv_i^{*2} .
```

To prove the last inequality move from $`(qz^*,wz^*)`$ to $`(a,b)`$ in the direction $`(1,-1)`$. The first derivative vanishes at the start, so the bracket is $`v^{*2}\int_0^1(1-t)\bigl[\frac1{l-x(t)}+\frac1{m-y(t)}\bigr]dt`$ with $`x(t)=z^*((1-t)q+t\theta^*)`$ and $`y(t)=z^*((1-t)w+t(1-\theta^*))`$. The integral increases in $`z^*`$ and is convex in $`\theta^*`$. So it is largest at $`z^*=1`$ and $`\theta^*\in\{0,1\}`$, which gives $`C`$. The integrand is at most $`(1-t)(\frac1{l-1}+\frac1m)`$, and $`V_0(\frac1{l-1}+\frac1m)=1+\frac w{l-1}`$.

(c) Let $`\delta^*`$ be the deviations under $`\mu_p`$, that is $`\delta^*_{iB}=x_{iB}-\frac{|B|}n`$, and $`\mathcal S^*`$ the sum for them. In $`\varphi_B=\frac{\delta_B^{*2}}{|B|}\int_0^1(1-t)h''(u+t(\frac{x_B}{|B|}-u))dt`$ the integral is smallest for $`x_B=0`$, and there it is $`\frac{c_1}2`$. So $`\mathcal S^*\le\frac2{c_1}H(A_p)`$. The triangle inequality for $`\delta=\delta^*-\varepsilon`$ gives $`\mathcal S\le(\sqrt{\mathcal S^*}+\sqrt\Lambda e)^2\le(1+\alpha)\mathcal S^*+(1+\frac1\alpha)\Lambda e^2`$ for every $`\alpha\gt0`$. Choose $`\alpha`$ with $`T\eta\Lambda(1+\frac1\alpha)=\omega'`$. Then the terms with $`e^2`$ in (9.12) cancel, and $`1+\alpha=\frac{\omega'}{\omega'-T\eta\Lambda}`$.

If $`A`$ has zeros, take $`(1-\epsilon)A+\epsilon J`$ and let $`\epsilon\to0`$. The right sides are continuous, if for $`R_i`$ the bounds from Lemma 9.6(d) are used. For $`G(A_p)`$ and $`G(A_c)`$ note that $`G`$ is upper semicontinuous by compactness, and that mixing a law for $`A`$ with the uniform law gives $`\liminf G\ge G(A)`$. ∎

## 9.8 One chain of splits, and every order from 100 up

Start with (9.2) or (9.4) and add (9.16) for one or two splits, until the four groups are separated. All gains $`H(A_c)-H(A_p)`$ and $`G(A_c)-G(A_p)`$ are nonnegative. So

```math
G(A)\ \ge\ b\,H(A)-e,\qquad\text{(9.19)}
```

where $`b\le1`$ is the smallest of the coefficients and $`e`$ the sum of the errors. In the start (9.4) the error is $`\lambda_{n,k}E(n,k)`$.

**Proof of Theorem 9.1 for $`n\ge100`$.** By Lemma 9.2 we may assume $`H=H(A)\gt.187`$, and it is enough that $`G(A)\ge.628\,H`$: for $`100\le n\lt1000`$ the lists of [V₁(n)](programs/near/limits.txt) and [c(n)](programs/enough/constants.txt) give $`s_n\ge.1874`$ and $`c(n)\le.6277`$, and for $`n\ge1000`$ we have $`V_1(n)\ge.408`$ and $`c(n)=.6221`$. Let $`k\le l\le i\le j`$ be the sizes of the groups. We use $`c_{n,k}\ge\frac{99}{101}\ge.980`$ and $`E(n,k)\le\frac{k^2}{4n(n-k)}`$.

*Case 1: $`j\ge.72n`$.* Use (9.4) for the block $`S`$ of the largest group. The other groups have $`k'\le.28n`$ columns. So $`\frac{k'}n\cdot\frac{n-k'}{n-k'-1}\le.28\cdot\frac{72}{71}\le.2840`$, $`\lambda\ge\frac{.980}{1.264}\ge.775`$ and $`E\le\frac{.0784}{2.88}\le.0273`$. Hence $`G(A)-.628H\ge.147\cdot.187-.775\cdot.0273\gt.006`$.

*The last split in the other cases.* Let $`j\lt.72n`$. Then $`i\ge\frac{n-j}3\gt.0933n`$, so $`i\ge10`$. The last step is the split of $`i+j`$ columns into $`i`$ and $`j`$, with $`g=2`$ and $`s=1`$. Here $`w\le\frac{.72}{.8133}\le.886`$. Since $`j\ge\frac n4\ge25`$, $`V_0=\frac{ij}{i+j}\ge\frac{250}{35}\ge7.1`$. So $`C\le1+\frac{.886}9\le1.099`$ and $`\frac R{V_0}\le\max(\frac1{4V_0},\frac w{2i})\le.045`$, and the coefficient is at least $`\frac1{1.099\cdot1.045}\ge.870`$. For the error, $`T\Delta=\frac{2qw}{2V_0}=\frac1M`$. By (9.10) it is at most $`\frac{13}{12M}+.0007`$ with $`M=i+j`$.

*Case 2: $`j\lt.72n`$ and $`k+l\le.2n`$.* Start with (9.4) for the block of the groups $`i`$ and $`j`$. Here $`\lambda\ge\frac{.980}{.980+.2\cdot80/79}\ge.828`$ and $`\lambda E\le E\le\frac{.04}{3.2}=.0125`$. In the last split $`M\ge80`$, so its error is at most $`.0143`$. Hence $`G(A)-.628H\ge.200\cdot.187-.0268\gt.010`$.

*Case 3: $`j\lt.72n`$ and $`k+l\gt.2n`$.* Then $`l\gt.1n`$, so $`l\ge11`$. Start with (9.2) for the block of $`k`$ columns and the rest. Then split the rest, $`M'=n-k\ge75`$ columns, into $`l`$ and $`i+j`$ columns, with $`g=1`$ and $`s=1`$. Here $`.1\lt q'\le\frac13`$ and $`V_0'=lw'\ge7.3`$. So the coefficient is at least $`1/\bigl((1+\frac{.9}{10})(1+\max(\frac1{29.2},\frac{.9}{22}))\bigr)\ge.881`$. The term $`T\Delta`$ is $`\frac1{4M'}\bigl(1+\frac{.586-q'/2}{w'}\bigr)`$, which increases in $`q'`$ and is at most $`\frac{1.63}{4M'}\le.0055`$. With (9.10) the error is at most $`.0055+.0018=.0073`$. In the last split $`M\ge\frac n2\ge50`$, so its error is at most $`.0224`$. Hence $`G(A)-.628H\ge.242\cdot.187-.0297\gt.015`$. ∎

## 9.9 All orders of splitting at once

For $`n\lt30`$ one chain is not always enough. A matrix that is bad for one order of splitting is good for another one. So we add the inequalities for all orders with weights.

**Proposition 9.10.** Let a finite list of *starts* and *splits* be given. A start belongs to a partition $`p`$ and has the form $`G(A_p)\ge\sum_ir(i)-K`$, from Lemma 9.3, from (9.2) if one of the two blocks is a single column, or from (9.3). A split $`p\to c`$ has the form (9.17) or (9.18), that is $`G(A_c)-G(A_p)\ge\sum_ir(i)-\sigma H(A_p)-K`$. Let the starts and splits have weights $`\ge0`$ such that

- the weights of the starts have sum at most $`1`$,
- for every partition $`p\ne f`$ the splits that leave $`p`$ have together at most the weight of the starts and splits that arrive at $`p`$.

Suppose that for one $`\mu\ge0`$ and every possible row, that is for all masses $`x_1,\dots,x_4\ge0`$ with sum $`1`$,

```math
\sum_{\text{starts, splits}}(\text{weight})\cdot\Bigl(r-\sigma\sum_{B\in p}\varphi_B\Bigr)-\mu\sum_{B\in f}\varphi_B\ \ge\ 0 .\qquad\text{(9.20)}
```

Then $`G(A)\ge\mu H(A)-K`$, where $`K`$ is the sum of the constants times their weights.

*Proof.* Multiply all inequalities by their weights and add. On the left $`G(A_p)`$ has the coefficient (arriving weight) $`-`$ (leaving weight), which is $`\ge0`$ for $`p\ne f`$, and nothing leaves $`f`$. Since $`G(A_p)\le G(A)`$, the left side is at most $`G(A)`$ times the sum of all these coefficients. This sum is the weight of the starts, because every split arrives once and leaves once. So the left side is at most $`G(A)`$. On the right use (9.1) for $`H(A_p)`$ and (9.20) in every row, and $`\sum_i\sum_{B\in f}\varphi_B(i)=H(A)`$. ∎

**How (9.20) is checked for all rows.** There are three free masses $`x_1,x_2,x_3`$.

- *Near the mean*, for $`|x_a-\frac{k_a}n|\le\rho_0`$, $`a\le3`$: every term is the square of a deviation times an integral like $`\int_0^1(1-t)h''\,dt`$, which is monotone in the deviation or a sum of two monotone parts, or times $`\frac T{1+2TR_i}`$ with the largest $`R_i`$. So (9.20) follows if one symmetric $`3\times3`$ matrix is positive definite.
- *Elsewhere* the simplex is covered by boxes. On a box the functions with a positive factor are convex ($`\varphi_B`$, $`g`$, and $`v^{*2}`$ with the largest $`R_i`$ on the box), and a tangent is a lower bound. The functions with a negative factor are concave, and the chord is a lower bound. The sum is affine, and its minimum on the box is explicit. If it is negative, the box is divided into eight.

## 9.10 The orders 22 to 99

[check.py](programs/few_rows/check.py) goes through all sizes $`k\le l\le i\le j`$ of four groups with $`k+l+i+j=n`$ for $`22\le n\le99`$. It confirms $`G(A)\ge c(n)H`$ or $`G(A)\ge L_n(H)`$ for all $`s_n\lt H\lt H_1(n)`$, on cells of $`H`$. By Lemma 9.2 this proves Theorem 9.1.

| Orders | Lists of sizes | Large group | Chain | Certificate | Smallest room |
|---|---|---|---|---|---|
| 22 | 84 | 11 | 31 | 42 | .000306 |
| 23 | 94 | 16 | 46 | 32 | .000245 |
| 24 | 108 | 16 | 65 | 27 | .000493 |
| 25 | 120 | 16 | 86 | 18 | .000089 |
| 26 | 136 | 23 | 103 | 10 | .000655 |
| 27 | 150 | 23 | 123 | 4 | .002165 |
| 28 | 169 | 31 | 136 | 2 | .001822 |
| 29 | 185 | 31 | 153 | 1 | .003437 |
| 30 to 41 | 4 138 | 751 | 3 387 | 0 | .000034 |
| 42 to 99 | 171 221 | 21 067 | 150 154 | 0 | .000060 |
| together | 176 405 | 21 985 | 154 284 | 136 | .000034 |

- *Large group:* (9.4) for the partition into single groups, where $`S`$ is the largest group.
- *Chain:* (9.19), with ten values of $`s`$ between $`1`$ and $`1.22`$ in every split, with all orders of splitting that begin with (9.2), and with those that begin with (9.4) for three blocks, where $`S`$ is a merged block of two groups. For $`n\ge42`$ the constants $`\Delta`$ are those of Lemma 9.8(a). For $`n\le41`$ they come from Lemma 9.8(b), with kernels for each of the 225 proportions $`q=\frac l{l+m}`$ with $`l+m\le40`$. The matrices $`\mathbf M^\pm`$ are those of the scalar products of unit vectors in the plane at angles that are multiples of $`15`$ degrees. The program goes through all configurations with $`a+b+c\le41`$.
- *Certificate:* Proposition 9.10. The [weights](programs/few_rows/certificates) are part of the repository. Every certificate gives one line $`\mu H-K`$, which is compared with $`L_n(H)`$ and $`c(n)H`$ on all cells. The certificates for 16 lists of sizes with $`22\le n\le25`$ also use the linear bound of Lemma 9.8(c), for example the one for $`5,5,6,6`$. The others use only the constants $`\Delta`$.

**The arithmetic.** This check is not exact arithmetic. The numbers are computed in double precision, the rounding of single terms is covered by small additions in the unfavourable direction, and every final comparison needs a margin of at least $`10^{-6}`$. The smallest room in all comparisons is $`.000034`$, at the order 41. The weights in the certificates are decimal numbers. The program adds the error in the two conditions of Proposition 9.10, at most $`10^{-5}`$, with the factor $`3`$ to $`K`$. This is allowed, because we may assume $`G(A)\le3`$: for $`G(A)\gt3`$ we have $`\log P(A)\gt3\gt c(n)H_1(n)\gt c(n)H(A)`$, and Lemma 9.2 applies. The programs that found the weights and the kernels are not needed for the proof.

## 9.11 What is used

- Theorems 3 and 4 and Propositions 4 and 6 of the page [which bound is enough](proofs/enough.md), with the numbers $`V_1(n)`$, $`H_1(n)`$ and $`c(n)`$. Their computations are described in [part 4](part4_far_from_J.md), [part 5](part5_near_J.md) and on that page.
- The [entropy score](proofs/score.md), the page on [two kinds of columns](proofs/two_kinds.md), [Lemma 5 of part 6](part6_large_orders.md#4-the-first-columns) and the number $`E(n,k)`$ from [a few rows or columns](proofs/few_lines.md).
- Published theorems: Birkhoff's theorem, the facts T1 to T3 of the [introduction](part0_intro.md#05-a-lower-bound-for-the-permanent-of-a), Stirling's formula in the form of Robbins, and the negative association of real stable laws: [BBL] J. Borcea, P. Brändén, T. M. Liggett, *Negative dependence and the geometry of polynomials*, J. Amer. Math. Soc. 22 (2009), 521–567, [arXiv 0707.2340](https://arxiv.org/abs/0707.2340).
