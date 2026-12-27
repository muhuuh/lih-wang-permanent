# Part 12. The orders 47 to 80

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

## 12.1 Statement

(LW) is the inequality

```math
\mathrm{per}\big((1-t)J+tA\big)\le(1-t)\mathrm{per}\,J+t\,\mathrm{per}\,A\qquad(0\le t\le\tfrac12),\qquad\text{(LW)}
```

where $`J`$ is the $`n\times n`$ matrix with all entries $`1/n`$.

**Theorem 12.1.** (LW) holds for every order $`47\le n\le80`$, every doubly stochastic $`A`$ of order $`n`$ and every $`0\le t\le\frac12`$.

Together with [part 11](part11_orders_81_to_99.md), [part 10](part10_orders_100_to_4299.md) and [part 6](part6_large_orders.md) this proves (LW) for **every order from 47 up**. There is no condition on the entries, and zeros are allowed. The proof is computer-assisted. Section 12.10 says what is computed and with which rounding.

**Plan.** The lower bound for $`\mathrm{per}\,A`$ is the one of [part 11](part11_orders_81_to_99.md), and this page assumes that part 11 has been read. What is new is mostly the other side: a smaller lower bound for $`\mathrm{per}\,A`$ is already enough. Four things are new.

1. The share of the heavy columns in $`v`$ also limits the length of a single one (Lemma 12.2).
2. The terms of degree 3, 4 and 5 in $`P_A(t)`$, below also called the orders 3, 4 and 5, are bounded together at $`t=\frac12`$, entry by entry (Proposition 12.6). Before, each of them had a worst case of its own, and no matrix has all of them at once.
3. The bound for the matching polynomial in [Theorem 4.1](part4_far_from_J.md#42-an-upper-bound-for-the-matching-polynomial) has one constant $`\mu`$ in front of the whole entropy. Now the sum of the squares of the entries and the rest of the entropy have constants of their own (Theorem 12.9). The first one is close to 1.
4. For small $`s`$ the matching polynomial is computed from its expansion at $`J`$. Both bounds are joined at a point $`s_0`$ (Proposition 12.13).

After that a computer answers the remaining question for each order, as in part 11.

## 12.2 Heavy columns

We use the cells of [section 11.8](part11_orders_81_to_99.md#118-the-cells). A column is heavy if its squared length $`\delta_h`$ is above $`\delta_\ast=\frac{𝔡}n`$, $`m`$ is the number of heavy columns, and $`\tau v`$ is the sum of the numbers $`\delta_h-\frac1n`$ over the heavy columns. Put $`\Delta=\delta_\ast-\frac1n`$ and $`\zeta_2=\tau_2v_2-m_1\Delta`$, as in section 11.5.

**Lemma 12.2.** Every heavy column of every matrix of the cell satisfies

```math
\delta_\ast\lt\delta_h\le\delta_{\max}:=\min(1,\delta_\ast+\zeta_2) .
```

So in Proposition 11.12 it is enough that (11.12) holds for $`\delta_\ast\le\delta\le\delta_{\max}`$.

*Proof.* The numbers $`\delta_h-\delta_\ast`$ of the heavy columns are positive. Their sum is $`\tau v-m\Delta\le\zeta_2`$, so each one is at most $`\zeta_2`$. And $`\delta_h\le1`$, because the entries of a column are nonnegative with sum 1.

In the proof of Proposition 11.12 the test (11.12) is used only for the heavy columns of $`A`$ itself, at $`\delta=\delta_h`$. If $`A`$ has zeros, the limit $`\epsilon\to0`$ is taken before (11.12) is used. $`\square`$

So a cell whose heavy columns are only a little longer than $`\delta_\ast`$ does not have to pay for one very long column.

## 12.3 The orders three, four and five

Let $`B=A-J=(b_{ij})`$, $`v=\sum b_{ij}^2`$, $`r=\frac n{n-1}`$ and $`a_k=n^k/(n)_k`$, as on the page [Which lower bound is enough](proofs/enough.md). Let $`\sigma_k`$ be the sum of the $`k\times k`$ subpermanents of $`B`$. So

```math
P_A(t)=\frac{\mathrm{per}(J+tB)}{\mathrm{per}\,J}=1+\sum_{k\ge2}\gamma_kt^k,\qquad\gamma_k=a_k\,\sigma_k .
```

Put $`S_k=\sum b_{ij}^k`$. Let $`R_i`$ and $`C_j`$ be the sums of $`b_{ij}^2`$ over the row $`i`$ and over the column $`j`$, and $`P_i`$ and $`Q_j`$ the same sums of $`b_{ij}^3`$.

**Lemma 12.3.** $`\sigma_2=\frac v2`$, $`\sigma_3=\frac23S_3`$, $`\sigma_4=\frac{v^2}8+\frac{E_4}4`$ with the number $`E_4`$ of section 11.7, and $`\sigma_5=\frac{v\,S_3}3+E_5`$ with

```math
E_5=\frac{24}5S_5-4\Big(\sum_iR_iP_i+\sum_jC_jQ_j\Big)+2T_1+T_2,\qquad T_1=\sum_{i,j}b_{ij}^2\,(BB^\top B)_{ij},\qquad T_2=\sum_{i,j}R_i\,b_{ij}\,C_j .\qquad\text{(12.1)}
```

*Proof.* The orders 2, 3 and 4 are in section 2 of that page. The same rule gives the order 5. The number $`5!\,\sigma_5`$ is the sum of the products $`b_{i_1j_1}\cdots b_{i_5j_5}`$ over different rows $`i_1,\dots,i_5`$ and different columns $`j_1,\dots,j_5`$. The condition on the rows is removed by a sum over all partitions of $`\{1,\dots,5\}`$: the rows are constant on the blocks, and a block of size $`q`$ has the factor $`(-1)^{q-1}(q-1)!`$. The same is done for the columns. A block of size 1 gives a line sum of $`B`$, which is 0. What remains is the partition with one block, with the factor 24, and the 10 partitions into a block of size 3 and one of size 2, with the factor $`-2`$.

- One block for the rows and for the columns gives $`24^2S_5=576\,S_5`$.
- One block against a partition $`3+2`$ gives $`24\cdot(-2)\cdot10=-480`$ times $`\sum R_iP_i`$ or $`\sum C_jQ_j`$.
- Let the rows be $`i`$ on the block $`K`$ of size 3 and $`i'`$ on the rest, and the columns $`j`$ on the block $`L`$ of size 3 and $`j'`$ on the rest. For $`K`$ fixed there are three cases. If $`L=K`$ (once), the sum is $`\sum b_{ij}^3\sum b_{i'j'}^2=v\,S_3`$. If $`|K\cap L|=2`$ (6 times), it is $`\sum b_{ij}^2b_{ij'}b_{i'j}b_{i'j'}=T_1`$. If $`|K\cap L|=1`$ (3 times), it is $`\sum b_{ij}b_{ij'}^2b_{i'j}^2=T_2`$. Together this is $`4\cdot10\,(v\,S_3+6T_1+3T_2)`$.

Division by 120 gives the formula. $`\square`$

For the next two lemmas we put, for every place $`(i,j)`$,

```math
\theta_{ij}=R_i+C_j-2b_{ij}^2\ \ge\ 0 .
```

This is the sum of the other squares in the row and in the column. So $`b_{ij}^2+\theta_{ij}\le v`$.

**Lemma 12.4 (order four).**

```math
E_4\ \le\ v^2-\sum_{b_{ij}\ne0}b_{ij}^2\Big[3\,\theta_{ij}+\Big(\sqrt{v-b_{ij}^2-\theta_{ij}}-\frac{\theta_{ij}}{2|b_{ij}|}\Big)_+^2\Big] .\qquad\text{(12.2)}
```

*Proof.* We have $`E_4=\mathrm{tr}[(B^\top B)^2]-3\Omega`$ with $`\Omega=\sum R_i^2+\sum C_j^2-2S_4=\sum b_{ij}^2\theta_{ij}`$. Since $`v=\mathrm{tr}(B^\top B)`$, the number $`v^2-\mathrm{tr}[(B^\top B)^2]`$ is twice the second elementary symmetric function of the eigenvalues of $`B^\top B`$. By the formula of Cauchy and Binet it is twice the sum of the squares of all $`2\times2`$ minors of $`B`$.

A minor $`b_eb_f-b_gb_h`$ has the square at least $`(|b_eb_f|-|b_gb_h|)^2=(|b_eb_f|-|b_gb_h|)_+^2+(|b_gb_h|-|b_eb_f|)_+^2`$. Now sum the numbers $`(|b_eb_f|-|b_gb_h|)_+^2`$ over all ordered pairs $`(e,f)`$ of places in different rows and different columns, where $`g`$ and $`h`$ are the other two places of the same $`2\times2`$ submatrix. Every submatrix gives each of its two terms twice. So

```math
v^2-\mathrm{tr}[(B^\top B)^2]\ \ge\ \sum_e\sum_f\big(|b_eb_f|-|b_gb_h|\big)_+^2 .
```

Fix $`e=(i,j)`$, and let $`B'`$ be $`B`$ without the row $`i`$ and the column $`j`$. Then $`f`$ runs over the places of $`B'`$, and the sum of the squares of $`B'`$ is $`v-R_i-C_j+b_{ij}^2=v-b_{ij}^2-\theta_{ij}`$. The vector $`X=(|b_eb_f|)_f`$ has the length $`|b_{ij}|\sqrt{v-b_{ij}^2-\theta_{ij}}`$. The vector $`Y=(|b_gb_h|)_f`$ has the length $`\sqrt{(R_i-b_{ij}^2)(C_j-b_{ij}^2)}\le\frac12\theta_{ij}`$. From $`X\le(X-Y)_++Y`$ in every place follows $`\|(X-Y)_+\|\ge(\|X\|-\|Y\|)_+`$. This gives (12.2). $`\square`$

**Lemma 12.5 (order five).** Let $`J+B`$ be doubly stochastic and $`\varsigma=\min(1,\sqrt v)`$. Then, with $`b=b_{ij}`$ and $`\theta=\theta_{ij}`$,

```math
E_5\ \le\ \sum_{i,j}b^2\Big[-\frac65\,b^3-2\,b\,\theta+\theta\,\min\big(1,\sqrt{v-b^2-\theta}\,\big)+\varsigma\Big(b^2+\frac\theta2\Big)\Big] .\qquad\text{(12.3)}
```

*Proof.* Since $`B=A(I-J)`$ and $`\|A\|\le1`$, the operator norm of $`B`$ is at most 1. It is also at most $`\sqrt v`$, so $`\|B\|\le\varsigma`$. We treat the terms of (12.1) one after the other.

- $`\sum R_iP_i+\sum C_jQ_j=\sum b^3(R_i+C_j)=\sum b^2\cdot b\,(2b^2+\theta)`$.
- In $`(BB^\top B)_{ij}=\sum_{i',j'}b_{ij'}b_{i'j'}b_{i'j}`$ the terms with $`i'=i`$ or $`j'=j`$ give $`b\,(R_i+C_j-b^2)=b\,(b^2+\theta)`$. The others are $`y^\top B'x`$, where $`x`$ and $`y`$ are the rest of the row $`i`$ and of the column $`j`$. As above $`\|x\|\|y\|\le\frac\theta2`$, and $`\|B'\|\le\min(1,\sqrt{v-b^2-\theta})`$. So $`2T_1\le\sum b^2\big[2b\,(b^2+\theta)+\theta\min(1,\sqrt{v-b^2-\theta})\big]`$.
- $`T_2\le\|B\|\,\|R\|\,\|C\|\le\frac\varsigma2\big(\sum R_i^2+\sum C_j^2\big)=\varsigma\sum b^2\big(b^2+\frac\theta2\big)`$.

The powers of $`b`$ add up to $`\frac{24}5-8+2=-\frac65`$, and the products $`b\,\theta`$ to $`-4+2=-2`$. $`\square`$

## 12.4 One bound for three orders

For numbers $`w_3,w_4,w_5\ge0`$ and $`0\lt b^2\le v`$ let

```math
\begin{aligned}
\Psi_v(b)=\max_{0\le\theta\le v-b^2}\Big\{&-\frac{w_4}4\Big[3\theta+\Big(\sqrt{v-b^2-\theta}-\frac\theta{2|b|}\Big)_+^2\Big]\\
&+w_5\Big[-\frac65b^3-2b\theta+\theta\min\big(1,\sqrt{v-b^2-\theta}\,\big)+\varsigma\Big(b^2+\frac\theta2\Big)\Big]\Big\}+\Big(\frac{2w_3}3+\frac{w_5v}3\Big)b .
\end{aligned}\qquad\text{(12.4)}
```

Recall $`\rho(y)=h(y)/y^2`$ and $`H(A)=r\sum b_{ij}^2\,\rho(r\,b_{ij})`$ from section 4 of the same page.

**Proposition 12.6.** Let $`A=J+B\ne J`$ be doubly stochastic of order $`n`$. For every $`\eta\ge0`$

```math
w_3\sigma_3+w_4\sigma_4+w_5\sigma_5\ \le\ \frac38w_4v^2+\eta\,\frac{H(A)}r+v\,\sup_b\big[\Psi_v(b)-\eta\,\rho(r\,b)\big] ,\qquad\text{(12.5)}
```

where $`b`$ runs over all numbers $`b\ne0`$ with $`-\frac1n\le b\le1-\frac1n`$ and $`b^2\le v`$.

*Proof.* By Lemmas 12.3 to 12.5 and $`S_3=\sum b_{ij}^2\,b_{ij}`$ the left side is at most $`\frac38w_4v^2+\sum b_{ij}^2\,\Psi_v(b_{ij})`$. The sum runs over the entries that are not 0. Write $`\Psi_v(b_{ij})=[\Psi_v(b_{ij})-\eta\rho(rb_{ij})]+\eta\rho(rb_{ij})`$. The second terms give $`\eta H(A)/r`$. The first terms are at most the supremum, and $`\sum b_{ij}^2=v`$. $`\square`$

So a matrix with a given $`H(A)`$ cannot have large terms of the orders 3, 4 and 5 all at the same time: all three are read off from the same list of entries, and $`H(A)`$ limits how much of $`v`$ large entries can carry.

**Lemma 12.7.** Let $`A=J+B`$ be doubly stochastic, $`v=\|B\|^2`$.

(a) Let $`R`$ be a number with $`2\big(P_{J+wB}(\frac12)-1\big)\le wR`$ for all $`0\lt w\le1`$. If $`P_A(1)-1\ge R`$, then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$.

(b) $`H(J+wB)\le w^2\max\big(H(A),\frac{rv}2\big)`$ for $`0\le w\le1`$.

*Proof.* (a) With $`w=2t`$ we get $`P_A(t)-1=P_{J+wB}(\frac12)-1\le\frac w2R=tR\le t\,(P_A(1)-1)`$. (b) The function $`w\mapsto\sum b_{ij}^2\rho(w\,r\,b_{ij})`$ is convex, because $`\rho`$ is convex. It is $`\frac v2`$ at $`w=0`$ and $`\frac{H(A)}r`$ at $`w=1`$. So for $`0\le w\le1`$ it is at most the larger one of these numbers, and $`H(J+wB)`$ is this function times $`rw^2`$. $`\square`$

Now let $`w_k=2^{1-k}a_k`$ for $`k=3,4,5`$. Then $`2(P_A(\frac12)-1)=\frac{rv}4+w_3\sigma_3+w_4\sigma_4+w_5\sigma_5+\sum_{k\ge6}2^{1-k}\gamma_k`$. For $`k\ge5`$ we use $`|\gamma_k|\le M_kv^{k/2}`$ with the constants $`M_k`$ of [part 5](part5_near_J.md), as in section 11.7.

**Proposition 12.8 (for a cell).** Let $`v_1\le v(A)\le v_2`$ and $`H(A)\le H''`$. Put

```math
\tilde H=\max\Big(H'',\ \min\Big(\frac{r\,v_2}2,\ \frac{H''}{2\,\rho(-\frac1{n-1})}\Big)\Big) ,
```

and let $`z_2=0`$ if $`H''\le\frac{rv_1}2`$, and else $`z_2=\rho^{-1}\big(\min(1,\frac{H''}{rv_1})\big)`$. Let $`v_2=x_0\gt x_1\gt\dots\gt x_k\gt0`$. For $`i\lt k`$ let $`g_i\ge0`$ be an upper bound of

```math
\frac{rv'}4+(\text{the right side of (12.5) with }v'\text{ and }H'\text{ in place of }v\text{ and }H(A))+2\sum_{j\ge6}M_j\Big(\frac{v'}4\Big)^{j/2}
```

for all $`x_{i+1}\le v'\le x_i`$ and $`H'=\min(1,\frac{x_i}{v_1})\tilde H`$. The number $`\eta`$ may depend on $`i`$. Let

```math
R=\max\Big\{\max_{i\lt k}\,g_i\sqrt{\frac{v_2}{x_{i+1}}}\ ,\ \ \sqrt{\frac{x_k}{v_1}}\Big[\frac{rv_2}4+\frac n{6(n-2)}v_2z_2+\frac{3a_4}{64}v_2^2+2\sum_{j\ge5}M_j\Big(\frac{v_2}4\Big)^{j/2}\Big]\Big\} .\qquad\text{(12.6)}
```

If $`\log P_A(1)\ge\log(1+R)`$, then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$.

*Proof.* We verify the condition in Lemma 12.7(a). Let $`v=v(A)`$, $`0\lt w\le1`$ and $`v'=w^2v=\|wB\|^2`$. Since $`\rho`$ increases and all $`rb_{ij}\ge-\frac1{n-1}`$, we have $`H(A)\ge rv\rho(-\frac1{n-1})`$. So $`\frac{rv}2\le\frac{H''}{2\rho(-1/(n-1))}`$, and Lemma 12.7(b) gives $`H(J+wB)\le w^2\tilde H`$.

Let $`x_{i+1}\le v'\le x_i`$. Then $`w^2=\frac{v'}v\le\min(1,\frac{x_i}{v_1})`$, so $`H(J+wB)\le H'`$. By (12.5) for $`J+wB`$ we get $`2(P_{J+wB}(\frac12)-1)\le g_i`$. And $`\frac1w=\sqrt{v/v'}\le\sqrt{v_2/x_{i+1}}`$.

Let $`v'\le x_k`$. Then $`w\le\sqrt{x_k/v_1}`$. By section 4 of the page the terms of order 2, 3 and 4 of $`2(P_{J+wB}(\frac12)-1)`$ are at most $`w^2\frac{rv}4`$, $`w^3\frac n{6(n-2)}v\,z`$ and $`w^4\frac{3a_4}{64}v^2`$, where $`\rho(z)\le\frac{H(A)}{rv}\le\frac{H''}{rv_1}`$ and $`z\le1`$. So $`z\le z_2`$. All terms with $`z_2`$ in place of $`z`$ are nonnegative and contain at least the factor $`w^2`$. Hence the sum is at most $`w^2[\cdots]\le w\sqrt{x_k/v_1}\,[\cdots]`$ with the bracket of (12.6). $`\square`$

## 12.5 Far from J with two constants

We use the notation of [part 4](part4_far_from_J.md): $`F_A(s)`$, $`z=\frac s{(1-s)^2}`$, $`\theta(s)`$, $`H^\ast(A)=\sum h(a_{ij})`$ and $`e_n=n^2h(\frac1n)`$. So $`\theta(s)`$ is the mean size of the random matching divided by $`n`$, and not the number $`\theta`$ of the last two sections. Let

```math
h_3(a)=h(a)-\frac{a^2}2=\sum_{k\ge3}\frac{a^k}{k(k-1)}\ \ge\ 0 .
```

This function is convex. Since $`\sum a_{ij}^2=1+v`$,

```math
\sum_{i,j}h_3(a_{ij})=H(A)+e_n-\frac{1+v}2 .\qquad\text{(12.7)}
```

**The constants.** Here are two tables. Between two nodes $`\mu_2`$ and $`\mu_3`$ are linear in $`s^2`$.

| $`s`$ | .2 | .25 | .3 | .35 | .4 | .45 | .5 | .55 | .6 | .65 |
|---|---|---|---|---|---|---|---|---|---|---|
| (a) $`\mu_2`$ | 1.01 | 1.015 | 1.015 | 1.015 | 1.015 | 1.015 | 1.015 | 1.015 | 1.015 | 1.015 |
| (a) $`\mu_3`$ | .768 | .972 | 1.139 | 1.386 | 1.697 | 2.104 | 2.638 | 3.351 | 4.322 | 5.695 |
| (b) $`\mu_2`$ | | 1.004 | 1.005 | 1.005 | 1.006 | 1.008 | 1.0105 | 1.0145 | 1.0265 | 1.052 |
| (b) $`\mu_3`$ | | .96 | 1.125 | 1.305 | 1.513 | 1.755 | 2.03 | 2.36 | 2.7 | 3.02 |

The third choice is (c) $`\mu_2=\mu_3=\mu`$ on $`[0,.88]`$ with the function $`\mu`$ of Theorem 4.1. For example $`\mu(.5)=1.162`$. So (a) and (b) are better than (c) if $`\sum h_3(a_{ij})`$ is small compared with $`\sum\frac12a_{ij}^2`$.

**Theorem 12.9.** Cut $`[0,.88]`$ at all nodes of the three choices. On every interval between neighbouring nodes choose one of the pairs $`(\mu_2,\mu_3)`$ that are defined there, and put $`\Lambda_k(s)=\int_0^s\mu_k(u)\frac{2u}{1-u^2}\,du`$. Then for every doubly stochastic $`A`$ of every order $`n`$ and all $`0\le s\le.88`$

```math
\log F_A(s)\ \le\ \Lambda_2(s)\,\frac{1+v}2+\Lambda_3(s)\Big(H(A)+e_n-\frac{1+v}2\Big) .\qquad\text{(12.8)}
```

*Proof.* Put $`g_s(a)=\mu_2(s)\frac{a^2}2+\mu_3(s)h_3(a)`$. We show for each of the three choices, on its whole range,

```math
n(\theta(s)-s)\ \le\ \frac{2s^2}{(1+s)^2}\sum_{i,j}g_s(a_{ij}) .\qquad\text{(12.9)}
```

As in section 4.2 we have $`s(\log F_A)'=n\frac{1+s}{1-s}(\theta-s)`$, so (12.9) gives $`(\log F_A)'\le\frac{2s}{1-s^2}\sum g_s(a_{ij})`$. This is a statement about each single $`s`$, so the choice may change from interval to interval. Integration from $`F_A(0)=1`$ and (12.7) give (12.8).

For (c), (12.9) is the inequality (D) of section 4.2. For (a) and (b) the proof is the one of Theorem 4.1 with other constants on the right side. The row view and the edge view do not contain the right side at all. So (12.9) follows from

```math
E[\psi_{\rm row}+\psi_{\rm column}\mid N]\ \le\ 2sa+\frac{4s^2}{(1+s)^2}\,g_s(a)\qquad\text{(12.10)}
```

for all $`0\lt a\le1`$, all $`x,y\in[0,1-a]`$ and all ways to split $`x`$, $`1-a-x`$, $`y`$ and $`1-a-y`$ into entries.

*The table (a).* We take $`\psi`$ of the same form as in section 4.2, with nine polynomials of degree 3 in $`X`$ whose coefficients are linear in $`s`$ on each of 18 intervals. They are given in [certificate_a.json](programs/orders47to80/certificate_a.json). Multiply (12.10) by $`\frac{p_0^4(1+s)^2}{s^2a}Z`$. On the right side $`\frac{g_s(a)}a`$ is replaced by the smaller number $`\mu_2\frac a2+\mu_3\sum_{k=3}^8\frac{a^{k-1}}{k(k-1)}`$. This is 0 at $`a=0`$, as before. So $`W_0`$ is the same quadratic form in $`\xi',\eta'`$, and the other entries, the point of equality and the finite check are treated as in section 4.2.

*The table (b).* Here we use more functions, which are described in the next section. $`\square`$

## 12.6 More functions

In section 4.2 the numbers $`D`$ and $`T`$ are affine in the sums $`S_2,S_3`$ of the squares and cubes of the free entries of the row, and in the sums $`C_2,C_3`$ of the covered ones. Now we also allow products of the sums of squares:

```math
\begin{aligned}
D&=D_0+S_2F_2+C_2H_2+S_3F_3+C_3H_3+S_2^2K_1+S_2C_2K_2+C_2^2K_3,\\
T&=\hat P_2S_2+P_3S_3+\hat Q_2C_2+Q_3C_3,\qquad\hat P_2=P_2+S_2P_2'+C_2P_2'',\quad\hat Q_2=Q_2+S_2Q_2'+C_2Q_2'' ,
\end{aligned}
```

and $`\psi`$ is defined as in section 4.2 with $`\hat P_2,\hat Q_2`$ in place of $`P_2,Q_2`$. The numbers $`D,\hat P_2,P_3,\hat Q_2,Q_3`$ are the same for all entries of the row. So the sum of $`\psi`$ over the row is again $`G+[X(1-X)-(1-X)X]D+T-T=G`$. There are 16 functions of $`X`$: the function $`E`$ in $`D_0`$, seven others in $`D`$, and eight in $`T`$. All of them except $`D_0`$ are $`\frac{s^2}{(1+s)^2N(X)}`$ times a polynomial, and all polynomials have degree 2 in $`X`$. Their coefficients are linear in $`s`$ on each of 16 intervals and are given in [certificate_b.json](programs/orders47to80/certificate_b.json).

After the multiplication with $`\frac{p_0^4(1+s)^2}{s^2a}Z`$ the right side minus the left side of (12.10) is a polynomial $`W`$ in $`s,a,x,y`$ and in the sums $`S_2,S_3,C_2,C_3`$ of the *other* entries of the row and of the column. If $`a`$ itself is free, $`a^2`$ and $`a^3`$ have been added to $`S_2`$ and $`S_3`$, and if it is covered, to $`C_2`$ and $`C_3`$. The part of the row contains only the monomials $`S_2,C_2,S_2^2,S_2C_2,C_2^2,S_3,C_3`$, and the same holds for the column. There are no products of a sum of the row with a sum of the column.

**Lemma 12.10.** (a) Let numbers $`b_j\ge0`$ have the sum $`x`$. Then $`\sum b_j^2=x^2\tau`$ and $`\sum b_j^3=x^3\zeta`$ with $`0\le\tau\le1`$ and $`\tau^2\le\zeta\le\tau`$.

(b) The largest value of

```math
A_1\tau+A_2\tau'+B_1\tau^2+M\tau\tau'+B_2\tau'^2+G_1\zeta+G_2\zeta'
```

over all $`\tau,\tau'\in[0,1]`$, $`\tau^2\le\zeta\le\tau`$, $`\tau'^2\le\zeta'\le\tau'`$ is the largest value on $`[0,1]^2`$ of the quadratic polynomial $`q`$ with the following coefficients, where $`(g)_+=\max(g,0)`$ and $`(g)_-=\max(-g,0)`$:

```math
A_1+(G_1)_+,\quad A_2+(G_2)_+,\quad B_1-(G_1)_-,\quad M,\quad B_2-(G_2)_- .
```

(c) This value is attained on one of the four sides of the square, or $`q`$ has $`B_1\lt0`$, $`B_2\lt0`$ and $`4B_1B_2-M^2\gt0`$ (with its own coefficients), and it is attained at the only critical point

```math
\tau=\frac{MA_2-2B_2A_1}{4B_1B_2-M^2},\qquad\tau'=\frac{MA_1-2B_1A_2}{4B_1B_2-M^2},\qquad q=\tfrac12(A_1\tau+A_2\tau') .
```

*Proof.* (a) Every $`b_j`$ is at most $`x`$, so $`\sum b_j^2\le x^2`$ and $`\sum b_j^3\le x\sum b_j^2`$. By Cauchy's inequality $`(\sum b_j^2)^2\le\sum b_j\sum b_j^3`$. (b) The expression is affine in $`\zeta`$ and in $`\zeta'`$. So $`\zeta=\tau`$ is best if $`G_1\ge0`$, and $`\zeta=\tau^2`$ if $`G_1\lt0`$. The same holds for $`\zeta'`$. (c) At a maximum inside the square the second derivatives are not positive: $`B_1,B_2\le0`$ and $`4B_1B_2\ge M^2`$. If $`4B_1B_2=M^2`$, then $`q`$ is constant on a line through this point, and the line meets a side. If $`4B_1B_2\gt M^2`$, there is one critical point, and there $`q`$ is half of its linear part. $`\square`$

*The finite check for (b).* Put $`x=(1-a)\xi`$ and $`y=(1-a)\eta`$ with $`\xi,\eta\in[0,1]`$, as in section 4.2. By (a) the sums are $`S_2=x^2\tau`$, $`S_3=x^3\zeta`$, $`C_2=(1-a-x)^2\tau'`$, $`C_3=(1-a-x)^3\zeta'`$, and the same for the column. For fixed numbers $`\tau,\tau',\zeta,\zeta'`$ of the row and of the column $`W`$ is a polynomial in $`(s,a,\xi,\eta)`$. Its Bernstein coefficient with the index $`m`$ is the Bernstein coefficient of $`W_b`$ minus the expressions in (b) for the row and for the column, formed with the Bernstein coefficients of $`A_1,\dots,G_2`$ with the same index $`m`$. So a box is accepted if for every $`m`$ the coefficient $`W_{b,m}`$ is larger than the sum of the two largest values. It is also accepted if $`W_{1,m}\gt0`$ for every $`m`$ and all these largest values are 0, because then $`W\ge W_0+aW_1\ge0`$. At $`a=0`$ and without the sums of the other entries only $`E`$ is left, so $`W_0`$ is the quadratic form of section 4.2. This ends the proof of Theorem 12.9. $`\blacksquare`$

## 12.7 The expansion at a small s

For small $`s`$ the bound (12.8) loses something that does not have to be lost: near $`J`$ the matching polynomial can be computed.

**Lemma 12.11.** Let $`A=J+B`$ be doubly stochastic of order $`n`$, and let $`\sigma_j`$ be the sum of the $`j\times j`$ subpermanents of $`B`$. For $`0\le s\lt1`$

```math
F_A(s)=\sum_{j=0}^ng_j(s)\,\sigma_j,\qquad g_j(s)=e^{ns}(1-s)^{2n}z^j\sum_{l=0}^{n-j}\binom{n-j}l^2\,l!\,\Big(\frac zn\Big)^l .\qquad\text{(12.11)}
```

*Proof.* A subpermanent of $`J+B`$ of order $`k`$ is the sum over all square parts of it of the permanent of $`B`$ on this part times the permanent of $`J`$ on the complementary rows and columns. A part of order $`j`$ of the whole matrix is contained in $`\binom{n-j}{k-j}^2`$ square submatrices of order $`k`$, and the complementary permanent is $`\frac{(k-j)!}{n^{k-j}}`$. So the sum of all $`k\times k`$ subpermanents of $`A`$ is $`\sum_j\sigma_j\binom{n-j}{k-j}^2\frac{(k-j)!}{n^{k-j}}`$. Multiply by $`z^k`$ and sum over $`k=j+l`$. $`\square`$

All $`g_j`$ are positive for $`s\gt0`$, $`\sigma_0=1`$, $`\sigma_1=0`$ and $`\sigma_2=\frac v2`$. The orders 3, 4 and 5 are bounded together by Proposition 12.6 with $`w_k=g_k(s)`$, and $`|\sigma_k|\le\frac{M_k}{a_k}v^{k/2}`$ for $`k\ge5`$.

**Proposition 12.12 (for a cell).** Let $`v_1\le v(A)\le v_2`$ and $`H(A)\le H''`$, and let $`\tilde H`$, $`z_2`$, $`x_0\gt\dots\gt x_k`$ and $`H'`$ be as in Proposition 12.8. For $`i\lt k`$ let $`G_i\ge0`$ be an upper bound of

```math
g_2(s)\frac{v'}2+(\text{the right side of (12.5) with }w_j=g_j(s),\ v',\ H')+\sum_{j\ge6}g_j(s)\frac{M_j}{a_j}v'^{j/2}\qquad(x_{i+1}\le v'\le x_i) .
```

Let $`\nu(s)`$ be the logarithm of

```math
g_0(s)+\max\Big\{\max_{i\lt k}G_i\ ,\ \ \frac{x_k}{v_1}\Big[g_2(s)\frac{v_2}2+\frac23g_3(s)\frac{v_2z_2}r+\frac38g_4(s)v_2^2+\sum_{j\ge5}g_j(s)\frac{M_j}{a_j}v_2^{j/2}\Big]\Big\} .
```

Then $`\log F_{J+wB}(s)\le\nu(s)`$ for all $`0\lt w\le1`$.

*Proof.* This is the proof of Proposition 12.8 without the division by $`w`$. For $`v'=w^2v\le x_k`$ all terms contain at least the factor $`w^2\le\frac{x_k}{v_1}`$. Here $`r\,S_3\le v\,z`$ by section 4 of the page [Which lower bound is enough](proofs/enough.md), and $`\sigma_4\le\frac38v^2`$ by Lemma 12.4. $`\square`$

## 12.8 The two bounds together

Let again $`v_1\le v(A)\le v_2`$ and $`H(A)\le H''`$. For a number $`v`$ put

```math
\ell_v(s)=\Lambda_2(s)\frac{1+v}2+\Lambda_3(s)\Big(H''+e_n-\frac{1+v}2\Big),\qquad v^\ast=2(H''+e_n)-1 .
```

By (12.7) and $`h_3\ge0`$ every matrix of the cell has $`v(A)\le v^\ast`$. So we may assume $`v_1\le v^\ast`$. Let $`s_0`$ run over a finite set of numbers in $`(0,.88)`$, and let $`\nu(s_0)`$ be the numbers of Proposition 12.12. Put

```math
\bar\Lambda(s)=\max_{v\in\{v_1,v_2\}}\Big[\Lambda_2(s)\frac{1+v}2+\Lambda_3(s)\Big(H''+e_n-\frac{1+v}2\Big)_+\Big],
```

```math
\epsilon(s)=\max\Big(0,\ \max_{s_0\lt s}\Big[\min_{v\in\{v_1,\,\min(v_2,v^\ast)\}}\ell_v(s_0)-\nu(s_0)\Big]\Big) .
```

**Proposition 12.13.** (a) For every matrix $`A=J+B`$ of the cell, every $`0\lt w\le1`$ and every $`0\le s\le.88`$

```math
\log F_{J+wB}(s)\ \le\ \bar\Lambda(s)-\epsilon(s) .\qquad\text{(12.12)}
```

(b) For $`0\lt t\le\frac12`$ let $`U(t)`$ be the upper sum of section 4.5 with $`\bar\Lambda(s)-\epsilon(s)`$ in place of $`H^\ast\Lambda(s)`$ in (m), and with $`q=\frac{1+v_2}n`$ in (c) and (o). In the part beyond the last node $`\bar\Lambda`$ is used in place of $`\bar\Lambda-\epsilon`$. The nodes contain all nodes of $`\mu_2,\mu_3`$ and all $`s_0`$. Put $`R=2(e^{U(1/2)}-1)(1+10^{-5})`$ and suppose that the steps $`t\mapsto\frac{e^{U(t)}-1}R`$, started at $`t=\frac12`$, reach a number that is at most $`\frac12\min\big(1,\sqrt{Z/v_2}\big)`$ with $`Z=.1058`$. If $`\log P_A(1)\ge\log(1+R)`$, then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$.

*Proof.* (a) Let $`v=v(A)`$ and $`A_w=J+wB`$. The sum of the squares of the entries of $`A_w`$ is $`1+w^2v\le1+v`$. Since $`h_3`$ is convex and the mean of the $`a_{ij}`$ is $`\frac1n`$,

```math
\sum h_3\big((A_w)_{ij}\big)\le(1-w)\,n^2h_3(\tfrac1n)+w\sum h_3(a_{ij})\le\sum h_3(a_{ij})\le H''+e_n-\frac{1+v}2 .
```

So the right side of (12.8) for $`A_w`$ is at most $`\ell_v(s)`$. The number in brackets in $`\bar\Lambda`$ is a convex function of $`v`$, and at $`v=v(A)`$ it is $`\ell_v(s)`$, because $`v\le v^\ast`$. Hence $`\ell_v(s)\le \bar\Lambda(s)`$. This is (12.12) if $`\epsilon(s)=0`$.

Let $`s_0\lt s`$ be the number that gives $`\epsilon(s)\gt0`$. The proof of Theorem 12.9, with the integration from $`s_0`$ instead of 0, gives

```math
\log F_{A_w}(s)\ \le\ \log F_{A_w}(s_0)+\ell_v(s)-\ell_v(s_0)\ \le\ \ell_v(s)-\big[\ell_v(s_0)-\nu(s_0)\big] .
```

Since $`\ell_v(s_0)`$ is affine in $`v`$ and $`v_1\le v\le\min(v_2,v^\ast)`$, the bracket is at least $`\epsilon(s)`$.

(b) We have $`\frac1n\sum a_{ij}^2=\frac{1+v}n\le\frac{1+v_2}n`$, also for $`A_w`$, and the bounds (c) and (o) rise with $`q`$. *The upper sum:* on a cell between two nodes $`\epsilon`$ is constant for $`s\gt s_0`$. At the node $`s_0`$ itself both values are upper bounds, the one with the new $`\epsilon`$ and the larger one without it, because $`\log F_{A_w}(s_0)\le\nu(s_0)`$. Both functions in $`\bar\Lambda`$ fall in $`y`$ and are convex in $`y`$ on the cell. Their derivative is $`-\frac{2s^3}{(1-s^2)^2}\big[\mu_2\frac{1+v}2+\mu_3(\cdots)_+\big]`$, and $`\mu_2`$ and $`\mu_3`$ are nonnegative and do not fall in $`s`$ between two nodes. The maximum of two such functions has the same properties. So the rule with the chord in section 4.5 and the estimate of the end part hold. For the end part note that $`\bar\Lambda`$ falls in $`y`$, so its value at the last node bounds $`\log F_{A_w}(s)`$ for all smaller $`s`$.

*All t:* for $`0\lt t'\le t`$ we have $`P_A(t')=P_{A_{t'/t}}(t)\le e^{U(t)}`$. So the steps of Proposition 4.4 work as there. They may stop at $`\frac12\min(1,\sqrt{Z/v_2})`$, because $`v(A_{2t})=4t^2v\le Z`$ for smaller $`t`$. $`\square`$

## 12.9 The cells

For a matrix with $`v_1\le v(A)\le v_2`$ and $`H'\le H(A)\le H''`$ we now have four numbers, and each of them is enough for $`\log P_A(1)`$:

1. $`\mathrm{need}(n,H)`$ from the table [requirement_47_80.json](programs/enough/requirement_47_80.json), which is made as in section 10.2 and depends on $`H`$ alone,
2. $`\log(1+F_{\max})`$ from Lemma 11.11,
3. $`\log(1+R)`$ from Proposition 12.8,
4. $`\log(1+R)`$ from Proposition 12.13.

**Proposition 12.14.** Let a cell of section 11.8 be given, with the parameters and the functions of that section. Let $`𝔢`$ be a number such that for every matrix $`A`$ of the cell with (10.1) the number $`𝔢+𝔠H(A)`$ is at least one of the numbers 1 to 4, taken for some intervals of $`v`$ and $`H`$ that contain $`v(A)`$ and $`H(A)`$. Let (11.11) hold, and (11.12) for $`\delta_\ast\le\delta\le\delta_{\max}`$. Then every matrix of the cell with (10.1) and (11.13) satisfies (LW) for all $`0\le t\le\frac12`$.

*Proof.* By Lemma 12.2 and the proof of Proposition 11.12 we have $`\log P(A)\gt𝔢+𝔠H(A)`$. So $`\log P_A(1)`$ is at least one of the numbers 1 to 4. $`\square`$

The smallest value on a cell and the test that no matrix is missing are those of section 11.8. Some pairs of intervals contain no matrix. By $`H(A)=r\sum b_{ij}^2\rho(r\,b_{ij})`$ and $`-\frac1{n-1}\le r\,b_{ij}\le\min(1,r\sqrt v)`$ every matrix satisfies

```math
r\,v\,\rho\Big(-\frac1{n-1}\Big)\ \le\ H(A)\ \le\ r\,v\,\rho\big(\min(1,r\sqrt v)\big),\qquad\text{(12.13)}
```

because $`\rho`$ increases. And for $`A\ne J`$ we have $`H(A)\gt\frac v2`$: by (12.7) $`H(A)-\frac v2=\sum h_3(a_{ij})-n^2h_3(\frac1n)`$, and $`h_3`$ is strictly convex. Where one of these inequalities excludes all matrices, nothing has to be proved.

## 12.10 The computation

For each order from 47 to 80 there is a list of cells with the parameters $`\pi,𝔠,𝔟_0,𝔟_1`$ and the lines for groups of levels, in the format of part 11. There are 26,184 cells in total, between 541 and 2,335 for each order. For the smallest orders the intervals of $`v`$, $`H`$ and $`m`$ are cut finer, so these lists are longer: 686 cells at the order 58, 1,011 at 52 and 2,335 at 47. The parameters come from a linear program, but this plays no role for the proof: every allowed choice gives a true bound.

**What is proved on paper and what is computed.** The lemmas and propositions on this page are proved above. Computed are three things: the finite check in the proof of Theorem 12.9, the four numbers of section 12.9, and the inequalities (11.11), (11.12) and (11.13) for every cell. The first one is done with whole numbers. The other two are done in double precision with safety margins.

**The certificates of Theorem 12.9.** [certificate_a.py](programs/orders47to80/certificate_a.py) and [certificate_b.py](programs/orders47to80/certificate_b.py) check the two tables with the method of section 4.2. All decisions are made with integers. [certificate_a_second.py](programs/orders47to80/certificate_a_second.py) and [certificate_b_second.py](programs/orders47to80/certificate_b_second.py) were written from the statements and not from the code of the first two. They build the polynomial $`W`$ in another way and compare it at random points with a direct evaluation of the definitions. The one for (a) decides with whole numbers. The one for (b) accepts a box in doubles only if the bound is larger than a proved bound for the rounding error, and decides the boxes near the point of equality with whole numbers.

**First program.** [check.py](programs/orders47to80/check.py) goes through the cells like the first program of part 11, and it uses the same functions for the lines, for $`\bar\Gamma`$, for $`h_\pm`$ and for the test that no matrix is missing. Two things are new. The range of $`\delta`$ in (11.12) ends at $`\delta_{\max}`$. And $`𝔢`$ is computed by [enough.py](programs/orders47to80/enough.py):

1. The interval of $`H`$ is divided into pieces, at the points of the table for $`\mathrm{need}`$ and between them, and the interval of $`v`$ into 6 parts. Parts that contain no matrix by (12.13) or by $`v\le2H(A)`$ are left out. For the others the program computes the numbers of section 12.9 that are likely to be small there, and all of them if a cell would be refused otherwise. The smallest one is used. Then $`𝔢`$ is the largest value of this number minus $`𝔠H`$ over all pieces.
2. In Proposition 12.8 the numbers $`x_i`$ are powers of 1.005. $`\Psi_v(b)`$ is bounded on 1,300 intervals of $`|b|`$ and 1,400 intervals of $`\theta`$, and every term is taken at its worse end. The number $`\eta\in[0,6]`$ is found by a search.
3. In Proposition 12.13 the integral has about 320 nodes for $`.88\le s\le1`$ and nodes with the same ratio down to $`s=.001`$. On every interval between two nodes of the tables the program takes the pair $`(\mu_2,\mu_3)`$ with the smallest value of $`\mu_2+\varkappa\,\mu_3`$, where $`\varkappa`$ is close to the ratio of the two sums in (12.8). For $`s_0`$ it tries two numbers between .2 and .45.

A cell is finished as soon as the left side of (11.13) is larger than $`10^{-5}`$ at all corners.

**Second program.** [second.py](programs/orders47to80/second.py) goes through the cells like the second program of part 11. The number $`𝔢`$ comes from [second_enough.py](programs/orders47to80/second_enough.py), which was written from the statements and proofs, and not from the code of the first program. It does not use the table for $`\mathrm{need}`$. A pair of intervals without a matrix is found by the three conditions in Lemma 11.11. The maximum over $`\theta`$ in $`\Psi_v(b)`$ is found from the fact that the function is concave on two pieces. In the integral the tangent at the middle of a cell is used for the concave exponent and for (c), and the chord for the convex function $`\bar\Lambda-\epsilon`$. For $`s_0`$ it tries seven numbers from .2 to .5, but only in the cells for which the bounds without the expansion are not enough. The interval of $`v`$ has 6 parts, or 16 parts if this is not enough. A cell is finished as soon as the bound is larger than $`10^{-4}`$.

**Rounding.** In both programs the functions of $`\delta`$ and $`u`$ are computed with the rules of section 11.9: in the first program with directed rounding for the functions of $`\delta`$ and a counted margin for the functions of $`u`$, in the second one with a counted margin only. The numbers $`\lambda`$ in the new lists are at most .5, as in part 11. The numbers of section 12.9 are computed in doubles that are **not** rounded step by step. Their sums have nonnegative terms, or terms that are not larger than about the result. A relative margin between $`10^{-12}`$ and $`10^{-9}`$ is added to every sum, and $`10^{-8}`$ to the logarithm of every integral, as in part 4. We assume that `log`, `log1p`, `exp`, `lgamma` and the square root of the machine have a relative error below $`10^{-14}`$. The corners, the sums of $`\lambda`$ and the test that nothing is missing use fractions.

**Result.** Both programs certify all 26,184 cells of all 34 orders, and find that no matrix is missing. All four programs for the certificates accept them. So Theorem 12.1 is proved. $`\blacksquare`$

The programs stop in a cell as soon as its bound is large enough. So the numbers that they print are true bounds, but they do not show how much room is left. The smallest orders are the tightest. At the order 47 the smallest bound of the second program is .000100, and 293 of the 2,335 cells need one of its finer steps. At the order 48 one cell ($`v`$ from 1.05 to 1.12, $`H`$ from .425 to .6, with 11 to 13 heavy columns) stays below the value at which this program stops: its bound there is .000065. Every positive number is enough.

**Controls.** Both programs refuse a list without a cell that is needed, a list without a whole region, and the list of order 70 for order 64. They also refuse a number $`𝔢`$ that is larger by .02, and a negative weight. The first program refuses new lines that are smaller by .001, and the second one lines in which every $`\lambda`$ is 3 % larger than in the gain. The second programs for the certificates refuse them if $`\mu_2`$ or $`\mu_3`$ is 7 % smaller or if one coefficient is 10 % larger.

**Smaller orders.** This page contains the orders for which both programs have checked a complete list. For general matrices the orders from 12 to 46 remain open.

The proof uses no published theorem beyond those that are listed at the end of [section 10.10](part10_orders_100_to_4299.md#1010-the-computation) and in [part 4](part4_far_from_J.md).

## 12.11 Files

| Content | Page | Programs |
|---|---|---|
| The lines, the cells, Lemmas 11.2 to 11.11 | [Part 11](part11_orders_81_to_99.md) | [orders81to99](programs/orders81to99) |
| $`V_1(n)`$ and $`H_1(n)`$ | [Part 5](part5_near_J.md), [part 4](part4_far_from_J.md) | [near](programs/near), [far](programs/far) |
| The function need for the orders 47 to 80 | [Which lower bound is enough](proofs/enough.md), section 10.2 | [requirement.py](programs/enough/requirement.py), [requirement_47_80.json](programs/enough/requirement_47_80.json) |
| The constants $`M_k`$ | [Part 5](part5_near_J.md) | [small_H.py](programs/enough/small_H.py) |
| Theorem 12.9 | this page | [certificate_a.json](programs/orders47to80/certificate_a.json), [certificate_b.json](programs/orders47to80/certificate_b.json) and the four programs above |
| Sections 12.2 to 12.9 | this page | [check.py](programs/orders47to80/check.py), [enough.py](programs/orders47to80/enough.py), [second.py](programs/orders47to80/second.py), [second_enough.py](programs/orders47to80/second_enough.py), [parameters](programs/orders47to80/parameters), [output](verification/orders47to80) |

The parameter files have the format of [section 11.10](part11_orders_81_to_99.md#1110-files).

**The certificate files.** `nodes` contains the numbers $`s`$, $`\mu_2`$ and $`\mu_3`$ of the table. `dg` is the degree in $`X`$: a list of nine numbers in the first file, one number in the second. Each entry of `pieces` has the ends of an interval of $`s`$ and the coefficients, which are rounded to multiples of 1/10,000. For every function, every power of $`X`$, beginning with $`X^0`$, has two numbers $`c_0,c_1`$ and the coefficient is $`c_0+c_1t`$, where $`t`$ runs from 0 to 1 on the interval. The order of the functions is $`E,F_2,F_3,H_2,H_3,P_2,P_3,Q_2,Q_3`$ in the first file and $`E,F_2,H_2,K_1,K_2,K_3,F_3,H_3,P_2,Q_2,P_2',Q_2',P_2'',Q_2'',P_3,Q_3`$ in the second.

**Names in the programs.** `t` in enough.py is $`\theta`$ in the functions for $`\Psi`$, and the number $`t`$ of $`P_A(t)`$ in the functions for the integral. `l` is $`\eta`$, `h_tilde` is $`\tilde H`$, `z_mean` is $`z_2`$, `A2` and `A3` are $`\Lambda_2`$ and $`\Lambda_3`$, `LU` is $`\bar\Lambda`$, `delta` is $`\epsilon`$, `low` is the minimum of $`\ell_v`$ in $`\epsilon`$, and `top` is $`\min(v_2,v^\ast)`$.
