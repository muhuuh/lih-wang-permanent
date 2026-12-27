# Which lower bound for the permanent of A is enough

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

Let $`A`$ be doubly stochastic of order $`n`$, $`B=A-J`$, $`v=\sum b_{ij}^2`$, $`P_A(t)=\mathrm{per}(J+tB)/\mathrm{per}\,J=1+\sum_{k\ge2}\gamma_kt^k`$, and

```math
H=H(A)=\sum_{i,j}h(a_{ij})-n^2h(\tfrac1n),\qquad h(x)=x+(1-x)\log(1-x) .
```

This page shows for which numbers $`c`$ a bound $`\log P_A(1)\ge cH(A)`$ proves (LW) for $`A`$ and all $`0\le t\le\frac12`$. The numbers are used in [part 6](../part6_large_orders.md), [part 10](../part10_orders_100_to_4299.md), [part 11](../part11_orders_81_to_99.md), [part 12](../part12_orders_47_to_80.md) and in most of the [special classes](../part7_classes.md).

## 1. The midpoint is enough

**Lemma 1.** Let $`g`$ be nondecreasing and convex on an interval $`[0,K]`$, $`g(0)=0`$. Suppose $`2(P_A(\frac12)-1)\le g(H(A))`$ for every $`A`$ of order $`n`$ with $`v(A)\le V`$ and $`H(A)\le K`$. If such an $`A`$ satisfies $`P_A(1)-1\ge g(H(A))`$, then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$.

*Proof.* Put $`w=2t`$. The matrix $`A_w=J+wB`$ has $`v(A_w)=w^2v`$ and $`H(A_w)\le wH(A)`$ by [Lemma 0.2](../part0_intro.md#04-two-inequalities-that-give-all-t). Hence

```math
P_A(t)-1=P_{A_w}(\tfrac12)-1\le\tfrac12g(H(A_w))\le\tfrac12g(wH(A))\le t\,g(H(A))\le t\,(P_A(1)-1) . \qquad\blacksquare
```

We use it with $`g(H)=e^{cH}-1`$.

## 2. The orders two, three and four

Put $`S_d=\sum b_{il}^d`$, $`R_i=\sum_lb_{il}^2`$, $`C_l=\sum_ib_{il}^2`$, and $`a_k=n^k/(n)_k`$ with $`(n)_k=n(n-1)\cdots(n-k+1)`$. Then

```math
\gamma_2=\frac{a_2v}2,\qquad\gamma_3=\frac{2a_3S_3}3,
```

```math
\frac{\gamma_4}{a_4}=\frac{v^2}8+\frac{\mathrm{tr}[(B^\top B)^2]}4-\frac34\Bigl(\sum R_i^2+\sum C_l^2\Bigr)+\frac32S_4\ \le\ \frac{3v^2}8 .
```

To see this, remove repeated indices on both sides by inclusion and exclusion over partitions. A block of size $`b`$ has the coefficient $`(-1)^{b-1}(b-1)!`$. Single indices vanish because the line sums of $`B`$ are $`0`$. At order four the three pairings on each side contribute three copies of $`v^2`$ and six of the trace. A block of four against a pairing contributes $`-6`$ times the row or column sum of squares in each of three pairings. Two blocks of four give $`36S_4`$. Divide by $`24`$. Both sums of squares are at least $`S_4`$, and the trace is at most $`v^2`$. The same rule gives the orders two and three.

With $`\alpha=1-\frac1n`$ and $`h^{(4)}(x)=2/(1-x)^3\ge2`$ Taylor's formula at $`\frac1n`$ gives

```math
H\ \ge\ \frac v{2\alpha}+\frac{S_3}{6\alpha^2}+\frac{S_4}{12},\qquad H\ge\frac v2 .
```

## 3. A table of sufficient constants

Let $`M_k`$ be numbers with $`|\gamma_k|\le M_kv^{k/2}`$ for all orders $`n\ge N`$, as in [part 5](../part5_near_J.md). Put $`D=\frac12\sum_{k\ge5}M_k(\sqrt V/2)^{k-2}`$ and $`a_{N,k}=N^k/(N)_k`$.

**Proposition 2.** Let $`n\ge N`$, $`0 \lt v\le V`$, $`\frac12\le c\le1`$ and $`x=\sqrt{S_4/v}`$. Then $`0\le x\le\sqrt V`$ and

```math
\frac{2(P_A(\frac12)-1)-(e^{cH}-1)}v\ \le\ \frac{\frac12-c}2+\Bigl(\frac{a_{N,3}-c}6x-\frac c{12}x^2\Bigr)+\max\Bigl(0,\frac{3a_{N,4}}{64}-\frac{c^2}8\Bigr)V+D .
```

*Proof.* By Cauchy's inequality $`|S_3|\le vx`$. Use $`e^{cH}-1\ge cH+\frac{c^2v^2}8`$ and section 2. The multiplier of $`S_3/v`$ is $`\frac16(a_3-\frac c{\alpha^2})`$. It is nonnegative since $`a_3\ge1/\alpha^2`$, and at most $`\frac16(a_{N,3}-c)`$. The constant term $`(\frac12-c)/(2\alpha)`$ is at most $`(\frac12-c)/2`$. In $`D`$ the factor $`\frac12`$ comes from $`2\cdot2^{-k}=\frac12\cdot2^{-(k-2)}`$. ∎

Where the right side is negative for all $`x\in[0,\sqrt V]`$, Lemma 1 applies with $`g(H)=e^{cH}-1`$. The program [half.py](../programs/enough/half.py) checks this with fractions. So **for $`n\ge N`$ and $`v(A)\le V`$ the bound $`\log P_A(1)\ge c\,H(A)`$ is enough**, with $`c`$ from this table:

| $`V`$ | $`N=40`$ | $`N=60`$ | $`N=80`$ | $`N=100`$ | $`N=151`$ | $`N=1000`$ |
|---|---|---|---|---|---|---|
| .1 | .555 | .551 | .55 | .549 | .547 | .545 |
| .12 | .56 | .556 | .554 | .553 | .552 | .549 |
| .15 | .567 | .562 | .56 | .559 | .557 | .554 |
| .2 | .578 | .572 | .569 | .568 | .566 | .562 |
| .25 | .588 | .581 | .578 | .576 | .574 | .57 |
| .3 | .599 | .591 | .587 | .585 | .582 | .577 |
| .315 | .602 | .593 | .589 | .587 | .584 | .579 |
| .34 | .608 | .598 | .594 | .591 | .588 | .583 |
| .4 | .621 | .61 | .604 | .601 | .598 | .591 |
| .45 | .633 | .62 | .614 | .61 | .606 | .599 |
| .5 | .647 | .631 | .624 | .62 | .615 | .607 |
| .55 | .662 | .643 | .635 | .63 | .624 | .615 |
| .6 | .684 | .658 | .648 | .643 | .637 | .626 |
| .7 | .746 | .698 | .683 | .676 | .666 | .652 |
| .8 | .868 | .755 | .729 | .718 | .704 | .685 |
| .9 | none | .845 | .793 | .773 | .753 | .725 |
| 1 | none | none | .889 | .851 | .817 | .775 |

## 4. A sharper bound for single orders

Put $`r=\frac n{n-1}`$, $`y_{ij}=r\,b_{ij}`$ and $`\rho(y)=h(y)/y^2=\int_0^1\frac{1-s}{1-sy}\,ds`$. The function $`\rho`$ is increasing and convex for $`y\le1`$, and $`\rho(0)=\frac12`$. Since $`1-a_{ij}=(1-y_{ij})/r`$ and $`\sum y_{ij}=0`$,

```math
H=\frac1r\sum_{i,j}h(y_{ij})=\frac1r\sum_{i,j}y_{ij}^2\rho(y_{ij}),\qquad\sum y_{ij}^2=r^2v .
```

**Lemma 3.** $`H\le r\,v\,\rho(\min(1,\sqrt v))`$.

*Proof.* One entry $`b`$ of $`B`$ forces $`v\ge b^2(1+\frac1{n-1})^2=y^2`$, by the rest of its row, of its column and the other $`(n-1)^2`$ entries. So every $`y_{ij}\le\min(1,\sqrt v)`$, and $`\rho`$ increases. ∎

**Proposition 4.** Let $`n\ge11`$, $`z=rS_3/v`$, and let $`T_5(v)\ge2\sum_{k\ge5}|\gamma_k|2^{-k}`$. Put

```math
F(v,z)=\frac{rv}4+\frac{n\,v\,z}{6(n-2)}+\frac{3a_4}{64}v^2+T_5(v) .
```

Then $`\rho(z)\le\frac H{rv}`$ and $`z\le\sqrt v`$. If $`P_A(1)-1\ge F(v,z)`$, then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$.

*Proof.* The number $`z`$ is the mean of the $`y_{ij}`$ with the weights $`y_{ij}^2/\sum y^2`$. Jensen's inequality for $`\rho`$ gives $`\rho(z)\le\frac H{rv}`$, and $`z\le\max y_{ij}\le\sqrt v`$. By section 2 the sum $`2\sum_k\gamma_k2^{-k}`$ is at most $`F(v,z)`$. For $`A_w=J+wB`$, $`0 \lt w\le1`$, the term of order $`k`$ is multiplied by $`w^k`$. So

```math
\frac{2(P_A(\frac w2)-1)}w\ \le\ w\frac{rv}4+w^2\frac{n\,v\,z}{6(n-2)}+w^3\frac{3a_4}{64}v^2+w^4T_5(v) .
```

The right side increases with $`w`$, also for negative $`z`$, since $`z\ge-\frac1{n-1}`$. At $`w=1`$ it is $`F(v,z)`$. With $`w=2t`$ we get $`P_A(t)-1\le tF(v,z)\le t(P_A(1)-1)`$. ∎

**As a function of H alone.** Let $`L(H)`$ be the logarithm of $`1+\max F(v,z)`$, where $`v`$ runs over all values with $`H\le rv\rho(\min(1,\sqrt v))`$ and $`v\le2H`$, and $`z=\min(\sqrt v,\rho^{-1}(\frac H{rv}))`$. If $`\log P_A(1)\ge L(H(A))`$, then (LW) holds for $`A`$ and all $`t`$. The function $`L`$ does not fall: let $`H \lt H'`$ and let $`v`$ be admissible for $`H`$. If $`v`$ is admissible for $`H'`$, then $`z`$ is at least as large there. If not, $`v`$ is smaller than the least admissible value $`v'`$ for $`H'`$, and $`F(v,\sqrt v)\le F(v',\sqrt{v'})`$. So for all $`A`$ with $`H_1\le H(A)\le H_2`$ the bound $`\log P_A(1)\ge cH(A)`$ with $`c=L(H_2)/H_1`$ is enough, and an interval of $`H`$ is covered by finitely many cells.

**If** $`v`$ **is known too,** a smaller number is enough. [Section 11.7](../part11_orders_81_to_99.md#117-less-is-enough-if-v-is-known) treats the largest entry of $`B`$ separately and has a sharper bound for $`\gamma_4`$. [Section 12.4](../part12_orders_47_to_80.md#124-one-bound-for-three-orders) bounds $`\gamma_3,\gamma_4`$ and $`\gamma_5`$ together, and [section 12.8](../part12_orders_47_to_80.md#128-the-two-bounds-together) has a sharper form of the bound for the whole integral.

## 5. One constant for every order from 1000 up

**Proposition 5.** Let $`n\ge1000`$ and $`.2\le H(A)\le1.71`$. If $`\log P_A(1)\ge.6221\,H(A)`$, then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$.

*Proof with a computer.* The range is divided at $`H=.4418`$.

- **From .2 to .4418** use Proposition 4 uniformly in $`n\ge1000`$: $`r\le\frac{1000}{999}`$, $`\frac n{n-2}\le\frac{1000}{998}`$, $`a_4\le a_{1000,4}`$, and the constants $`M_k`$ of [part 5](../part5_near_J.md) for all $`n\ge1000`$. On 397 cells the largest value of $`L(H_2)/H_1`$ is $`.621712`$. With a second, separately computed list of constants $`M_k`$ it is $`.620639`$.
- **From .4418 to 1.71** use the criterion of [part 4](../part4_far_from_J.md#48-a-criterion-for-every-h) uniformly in $`n\ge1000`$. On 187 cells the largest value needed is $`.622057`$.

These sums are evaluated in double precision with a safety margin. A second program was written independently, with another quadrature and other cells. It finds that $`.62207`$ is enough on the whole range. ∎

**Proposition 3 of [part 6](../part6_large_orders.md)** consists of the entries $`V=.45,.50,.55`$ of the last column of the table, that is $`.599`$, $`.607`$ and $`.615`$, and of Proposition 5.

## 6. Constants for every order from 11 up

Let $`V_1(n)`$ and $`H_1(n)`$ be the limits of Theorem 4 and Theorem 3.

**Proposition 6.** Let $`n\ge11`$ and let $`A`$ be doubly stochastic of order $`n`$ with $`v(A)\gt V_1(n)`$ and $`H(A)\lt H_1(n)`$. If $`\log P_A(1)\ge c(n)H(A)`$, then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$. Here $`c(n)=.6221`$ for all $`n\ge1000`$. For the orders from $`11`$ to $`1000`$ the values are in the [list](../programs/enough/constants.txt), for example

| $`n`$ | 11 | 12 | 13 | 14 | 15 | 16 | 20 | 40 | 60 | 80 | 100 | 151 | 300 | 1000 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $`c(n)`$ | .6747 | .6709 | .6665 | .6636 | .6605 | .6578 | .6509 | .6347 | .6295 | .6270 | .6255 | .6236 | .6218 | .6206 |

*Proof with a computer.* For $`y\ge-\frac1{n-1}`$ we have $`\rho(y)\ge\frac12+\frac y6`$, because the rest of the series is $`y^2(\frac1{12}+\frac y{20}+\cdots)\ge0`$. So $`H\ge\frac{rv}2(1+\frac z3)`$ with $`z=\frac{rS_3}v`$. From $`\sum(y_{ij}+\frac1{n-1})(y_{ij}-u)^2\ge0`$ with the best $`u`$ follows $`z\ge\frac{v-1}{n-1}`$. Hence

```math
H\ \ge\ \frac{rv}2\Bigl(1+\frac13\cdot\frac{v-1}{n-1}\Bigr) .\qquad\text{(1)}
```

So $`v\gt V_1(n)`$ gives a smallest value of $`H`$, for example $`.2320`$ for $`n=11`$. From there to $`H_1(n)`$ the range of $`H`$ is divided into cells. On each cell the smaller one of two bounds is used: $`L(H_2)/H_1`$ of section 4 for small $`H`$, and $`\mathrm{need}(n,H_2)/H_1`$ of [part 4](../part4_far_from_J.md#48-a-criterion-for-every-h) for larger $`H`$. The two bounds cross near $`H=.4`$, and there the constant is largest. For $`n\ge1000`$ this is Proposition 5. ∎

For matrices with a smaller value of $`H`$ less is enough. Then the table of section 3 or the function $`L(H)`$ is used.
