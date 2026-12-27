# Part 4. Matrices far from J

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

This part proves Theorem 3. For every order $`n\ge8`$ the inequality (LW) holds for all $`0\le t\le\frac12`$ as soon as $`H(A)\ge H_1(n)`$. For large orders this means $`H(A)\ge1.454`$. The number $`H`$ runs from $`0`$ at $`J`$ to about $`n-\frac12`$ at a permutation matrix. Part of the proof is a computation. Section 4.9 says which numbers are exact and which are floating point sums with a safety margin.

The plan: $`P_A(t)`$ is an integral over the matching polynomial of $`A`$. An upper bound for that polynomial by $`H(A)`$ gives an upper bound for $`P_A(t)`$. The lower bound for $`P_A(1)`$ is Proposition 0.3, for orders beyond $`1000`$ in the form of Corollary 0.6. For large $`H(A)`$ they are far enough apart.

## 4.1 Notation

$`A`$ is doubly stochastic of order $`n`$, $`B=A-J`$, $`v=v(A)=\|B\|_F^2`$, $`d_n=n!/n^n`$. Put

```math
h(a)=a+(1-a)\log(1-a),\qquad h(1)=1,\qquad e_n=n^2h(\tfrac1n),\qquad H^*(A)=\sum_{i,j}h(a_{ij}) .
```

The sum of all entries is $`n`$, so $`H(A)=H^*(A)-e_n`$. Let $`\sigma_k(A)`$ be the sum of all $`k\times k`$ subpermanents and

```math
M_A(z)=\sum_k\sigma_k(A)z^k
```

the matching polynomial. For $`0\le s \lt 1`$ put $`z=\frac s{(1-s)^2}`$ and $`F_A(s)=e^{ns}(1-s)^{2n}M_A(z)`$. Let $`L(s)=-\log(1-s^2)`$.

## 4.2 An upper bound for the matching polynomial

**Theorem 4.1.** There is an increasing continuous function $`\mu`$ on $`[0,.88]`$ with

| $`s`$ | .1 | .2 | .3 | .4 | .5 | .6 | .64 | .7 | .76 | .82 | .88 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $`\mu(s)`$ | 1.005 | 1.0065 | 1.0295 | 1.0895 | 1.162 | 1.2505 | 1.294 | 1.3695 | 1.463 | 1.584 | 1.78 |

such that for every doubly stochastic $`A`$ of every order and all $`0\le s\le.88`$

```math
\log F_A(s)\ \le\ \Lambda(s)\,H^*(A),\qquad\Lambda(s)=\int_0^s\mu(u)\frac{2u}{1-u^2}\,du .
```

On each interval $`[S_i,S_{i+1}]`$ between two nodes $`\mu(s)=\alpha_i+\beta_is^2`$. The nodes and values are rational and are listed in [mu.py](programs/far/mu.py). So $`\Lambda(s)=\Lambda(S_i)+(\alpha_i+\beta_i)(L(s)-L(S_i))-\beta_i(s^2-S_i^2)`$ on this interval.

The proof uses the occupancy method of Davies, Jenssen, Perkins and Roberts [DJPR] with weights on the edges. Let $`M`$ be a random matching with probability proportional to $`\prod_{ij\in M}za_{ij}`$, and let $`\theta(s)`$ be its mean size divided by $`n`$. Since $`\frac{d\log z}{d\log s}=\frac{1+s}{1-s}`$, we have $`s(\log F_A)'=n\frac{1+s}{1-s}(\theta-s)`$. As $`F_A(0)=1`$, the theorem follows from

```math
n(\theta(s)-s)\ \le\ \mu(s)\,\frac{2s^2}{(1+s)^2}\,H^*(A) .\qquad\text{(D)}
```

**Row view.** Fix a row $`i`$ and the edges of $`M`$ in the other rows. Let $`S`$ be the set of columns that no other row uses, $`C`$ the set of the other columns, and $`X=\sum_{j\in S}a_{ij}`$. Row $`i`$ is matched with probability $`G(X)=\frac{zX}{1+zX}`$. So $`n\theta=\sum_iE\,G(X_i)`$, and the same holds with columns. Let $`S_2,S_3`$ be the sums of $`a_{ij}^2,a_{ij}^3`$ over $`S`$, and $`C_2,C_3`$ the sums over $`C`$. Let $`D_0,F_2,F_3,H_2,H_3,P_2,P_3,Q_2,Q_3`$ be any functions of $`X`$, which may depend on $`s`$, and put

```math
D=D_0+S_2F_2+S_3F_3+C_2H_2+C_3H_3,\qquad T=P_2S_2+P_3S_3+Q_2C_2+Q_3C_3 .
```

For $`a=a_{ij}`$ let

```math
\psi=\begin{cases}a[G+(1-X)D]+a^2P_2+a^3P_3-aT&(j\in S),\\ a[G-XD]+a^2Q_2+a^3Q_3-aT&(j\in C).\end{cases}
```

The sum of $`\psi`$ over the row is $`G+[X(1-X)-(1-X)X]D+T-T=G`$, because the row has sum $`1`$. So $`2n\theta=\sum_{ij}E[\psi_{\rm row}+\psi_{\rm column}]`$.

**Edge view.** Fix $`a_{ij}=a \gt 0`$ and the edges $`N`$ of $`M`$ outside row $`i`$ and column $`j`$. Let $`x`$ be the sum of $`a_{ik}`$ over the $`k\ne j`$ that $`N`$ does not use, and $`y`$ the sum of $`a_{kj}`$ over the $`k\ne i`$ that $`N`$ does not use. The extensions of $`N`$ either use $`ij`$, with weight $`za`$, or choose independently in row $`i`$ a free column or none, with weight $`1+zx`$, and in column $`j`$ a free row or none, with weight $`1+zy`$. The total weight is $`Z=za+(1+zx)(1+zy)`$. In the row view $`j`$ belongs to $`S`$ with weight $`1+zx+za`$, and then $`X=x+a`$. It belongs to $`C`$ with weight $`zy(1+zx)`$, and then $`X=x`$. The other entries of the row stay in their class. The column view is the same with $`x`$ and $`y`$ exchanged. As $`\sum a_{ij}=n`$, (D) follows from

```math
E[\psi_{\rm row}+\psi_{\rm column}\mid N]\ \le\ 2sa+4\mu\frac{s^2}{(1+s)^2}h(a)\qquad\text{(E)}
```

for all $`a\in(0,1]`$, all $`x,y\in[0,1-a]`$ and all ways to split $`x`$, $`1-a-x`$, $`y`$, $`1-a-y`$ into entries.

**The polynomial.** Put $`p_0=1-s`$ and $`N(X)=p_0^2+sX`$. We take

```math
D_0=\frac s{1+s}+\frac{s^2(X-p_0)E(X)}{(1+s)N(X)},
```

and each of the other eight functions as $`\frac{s^2}{(1+s)^2N(X)}`$ times a polynomial in $`X`$. All polynomials have degree $`3`$ in $`X`$, and their coefficients are linear in $`s`$ on each of $`34`$ intervals. They are given in [matching_bound.json](programs/far/matching_bound.json). Multiply (E) by $`\frac{p_0^4(1+s)^2}{s^2a}Z`$. The weights of the two classes contain exactly the denominators $`N(x+a)`$ and $`N(x)`$, so all denominators cancel. Replace $`\frac{h(a)}a`$ by the smaller sum $`\sum_{k=2}^8\frac{a^{k-1}}{k(k-1)}`$. Then right side minus left side of (E) becomes a polynomial $`W`$ in $`s,a,x,y`$ and in the sums of squares and cubes of the other entries.

*The other entries.* $`W`$ is affine in these sums, without mixed terms. For a group of entries $`b_j`$ with total $`g`$ its part of $`W`$ is $`-\sum_jb_j(A'b_j+B'b_j^2)\ge-g\max_{0\le t\le g}(A't+B't^2)`$. With $`t=g\tau`$ this gives

```math
W\ \ge\ W_b-\sum_{i=1}^4\max_{0\le\tau\le1}(A_i\tau+B_i\tau^2)
```

with polynomials $`W_b,A_i,B_i`$ in $`s,a,x,y`$. Now substitute $`x=(1-a)\xi`$ and $`y=(1-a)\eta`$ with $`\xi,\eta\in[0,1]`$. From here on $`W_b`$, $`A_i`$ and $`B_i`$ are polynomials in $`(s,a,\xi,\eta)`$.

*The point of equality.* At $`a=0`$, $`\xi=\eta=p_0`$ there is equality. Write $`W_b=W_0+aW_1`$ with $`W_0=W_b|_{a=0}`$. With $`\xi'=\xi-p_0`$, $`\eta'=\eta-p_0`$ and $`e(x)=1+E(x)`$

```math
W_0=(1+s)\bigl\lbrace p_0e(\xi)\xi'^2+p_0e(\eta)\eta'^2+s[\xi e(\xi)+\eta e(\eta)-2p_0]\xi'\eta'\bigr\rbrace .
```

The program checks this as an identity of polynomials. It also checks $`e \gt 0`$, and on every box either $`W_0 \gt 0`$ or $`4p_0^2e(\xi)e(\eta) \gt s^2[\xi e(\xi)+\eta e(\eta)-2p_0]^2`$. So $`W_0\ge0`$.

*The finite check.* A polynomial is positive on a box if all its Bernstein coefficients are. A box is accepted if

1. $`W_{b,m}-\sum_i\max_{0\le\tau\le1}(A_{i,m}\tau+B_{i,m}\tau^2) \gt 0`$ for the Bernstein coefficients with every index $`m`$, or
2. $`W_{1,m} \gt 0`$ for every $`m`$ and all these maxima are $`0`$. Then $`W\ge W_0+aW_1\ge0`$.

Otherwise the box is halved. Boxes with $`\xi\ge\eta`$ are left out by the symmetry between rows and columns. All numbers are integers. Each of the $`34`$ intervals of $`s`$ is covered after at most $`1701`$ boxes. ∎

**Corollary 4.2.** The bound $`\log F_D(s)\le\Lambda(s)H^*(D)`$ also holds for every nonnegative $`n\times n`$ matrix $`D`$ whose row and column sums are at most $`1`$.

*Proof.* Let $`\delta_i`$ and $`\epsilon_j`$ be the missing parts of the row and column sums, with the common sum $`\Delta \gt 0`$. Let $`B`$ consist of $`N`$ diagonal copies of $`D`$, plus $`\frac{\delta_i\epsilon_j}{N\Delta}`$ at the place $`((c,i),(c',j))`$ for all copies $`c,c'`$. $`B`$ is doubly stochastic. The entries in the diagonal copies change by $`O(\frac1N)`$, so their part of $`H^*`$ is $`NH^*(D)+O(\log N)`$. The other entries contribute at most the sum of their squares, since $`h(a)\le a^2`$, and this is at most $`1`$. Entry by entry $`B`$ is at least the direct sum of the copies, so $`F_B\ge F_D^N`$. Hence $`N\log F_D(s)\le\Lambda(s)(NH^*(D)+O(\log N))`$. Divide by $`N`$ and let $`N\to\infty`$. ∎

## 4.3 Four elementary facts

(a) $`h`$ is convex, $`h(a)\le a`$, and $`e_n=\frac12+\sum_{k\ge1}\frac{n^{-k}}{(k+1)(k+2)}`$ falls in $`n`$. So $`H^*\le n`$ and $`H\le n-e_n`$.

(b) Let $`q=\frac1n\sum a_{ij}^2`$. The function $`\kappa(x)=h(x)/x`$ is convex and rises on $`(0,1]`$. By Jensen's inequality $`\kappa(q)\le\frac1n\sum a_{ij}\kappa(a_{ij})=\frac{H^*}n`$. So $`q\le q(\frac{H^*}n)`$, where $`q(\cdot)`$ is the inverse function of $`\kappa`$, and $`q=1`$ for arguments at least $`1`$.

(c) For $`0 \lt t'\le t`$ and $`w=\frac{t'}t`$ the matrix $`A_w=J+wB`$ is doubly stochastic, $`P_A(t')=P_{A_w}(t)`$, $`H(A_w)\le wH(A)`$ and $`v(A_w)=w^2v(A)`$. (Lemma 0.2)

(d) $`H(A)\ge\frac12v(A)`$. (Lemma 0.2)

## 4.4 The integral and three bounds for the integrand

Let $`0 \lt t\le\frac12`$, $`\tau=\frac t{1-t}`$ and $`y=\frac{(1-s)^2}s`$. As $`y`$ goes from $`0`$ to $`\infty`$, $`s`$ falls from $`1`$ to $`0`$. Using $`\frac{(n-k)!}{n^{n-k}}=n\int_0^\infty e^{-nx}x^{n-k}dx`$ with $`x=\tau y`$

```math
P_A(t)=c_n\tau\int_0^\infty f(y)\,dy,\qquad f(y)=e^nt^ne^{-n\tau y}y^nM_A(\tfrac1y),\qquad c_n=\frac n{e^nd_n} .
```

Since $`y^nM_A(\frac1y)=e^{-ns}s^{-n}F_A(s)`$

```math
f=\exp\bigl(nE_t(s)\bigr)F_A(s),\qquad E_t=1-\tau y-s+\log\frac ts .
```

Here $`\frac{dE_t}{dy}=\frac s{1-s}-\tau`$ vanishes exactly at $`s=t`$, where $`E_t=0`$. As $`\frac d{dy}\frac s{1-s}=-\frac{s^2}{(1-s)^3(1+s)} \lt 0`$, $`E_t`$ is concave in $`y`$.

**(m)** For $`s\le.88`$, by Theorem 4.1, $`\log f\le nE_t(s)+H^*\Lambda(s)`$. Here $`\Lambda`$ is nonnegative, falls in $`y`$ and is convex in $`y`$, because $`\frac{d\Lambda}{dy}=-\frac{2\mu(s)s^3}{(1-s^2)^2}`$ rises to $`0`$ as $`s`$ falls.

**(c)** With $`p=\frac1{1+y}`$ and $`\psi(p)=p-\log(1+p)`$

```math
\log f\ \le\ n\bigl[1-\tau y+\log t+\log(1+y)-(1-q)\psi(p)\bigr] .
```

*Proof.* Let row $`i`$ choose column $`j`$ with probability $`pa_{ij}`$ and nothing with probability $`1-p`$, independently for all rows. Then $`y^nM_A(\frac1y)=(1+y)^n\Pr(\text{no column is chosen twice})`$. The events “column $`j`$ is chosen at most once” are decreasing events, so by negative association [JP, DR] the probability is at most the product of their probabilities. For one column with entries $`a_i`$ and $`q_j=\sum a_i^2`$ its probability is $`Q(p)=\prod(1-pa_i)(1+pS)`$ with $`b_i=\frac{a_i}{1-pa_i}`$ and $`S=\sum b_i\ge1`$, and $`-(\log Q)'=\frac{p\sum_{i\ne k}b_ib_k}{1+pS}`$. Write $`b_i=a_i+c_i`$ with $`c_i\ge0`$. Then $`\sum_{i\ne k}b_ib_k\ge1-q_j+2\sum c_i(1-a_i)\ge(1-q_j)S`$, because $`2(1-a_i)\ge1-a_i^2\ge1-q_j`$. So $`-(\log Q)'\ge(1-q_j)\frac{pS}{1+pS}\ge(1-q_j)\frac p{1+p}`$. Integrate from $`0`$ to $`p`$ and sum over $`j`$. ∎

**(o)** $`(\log f)'(y)\ge n\,g(y)`$ with $`g(y)=\dfrac{z(1+2z)}{1+3z+(1+q)z^2}-\tau`$ and $`z=\frac1y`$. The function $`g`$ falls in $`y`$ and in $`q`$.

*Proof.* $`(\log f)'=n(z\bar x-\tau)`$, where $`\bar x`$ is the mean probability that a row is unmatched in the random matching with weights $`\prod za_{ij}`$. For row $`i`$ this probability is $`x_i=\frac1{1+z\sum_ja_{ij}x_{j|i}}`$ with the conditional probabilities $`x_{j|i}`$ of the columns in the graph without row $`i`$. Now $`x_{j|i}\le\frac1{1+z(1-a_{ij})/(1+z)}=\frac{1+z}{1+2z-za_{ij}}\le\frac{1+z+za_{ij}}{1+2z}`$, since the middle term is convex in $`a_{ij}`$ and equals the last one at $`0`$ and $`1`$. So $`x_i\ge\frac{1+2z}{1+3z+(1+q_i)z^2}`$ with $`q_i=\sum_ja_{ij}^2`$. This is convex in $`q_i`$, and the mean of the $`q_i`$ is $`q`$. The derivative of $`\frac{z(1+2z)}{1+3z+(1+q)z^2}`$ in $`z`$ has the sign of $`1+4z+(5-q)z^2 \gt 0`$. ∎

All three bounds rise with $`H^*`$ and with $`q`$. So for every $`A`$ with $`H(A)\le K`$ they may be taken at $`H^*=K+e_n`$ and $`q=q(H^*/n)`$.

## 4.5 Upper sums

**$`X(n,K)\ge\log P_A(\frac12)`$ for all $`A`$ with $`H(A)\le K`$.** The interval $`0\le y\le4`$ is divided by $`52\,225`$ nodes. On a cell $`[y_i,y_{i+1}]`$ we use the least of three bounds. From (m): $`n\max(E(y_i),E(y_{i+1}))+H^*\Lambda(y_i)`$, since $`y=\frac12`$, the maximum of $`E=E_{1/2}`$, is a node. From (c): $`n[T(y_i)-(1-q)\psi(p_{i+1})]`$ with $`T=1-y+\log\frac{1+y}2`$. From (o): $`\max(u,u-n(y_{i+1}-y_i)g(y_{i+1}))`$ with a bound $`u`$ at the right node. For $`y \gt 4`$ use that $`T`$ is concave with $`T'(4)=-\frac45`$.

**$`U(n,K,t)\ge\log P_A(t)`$ for every $`t`$.** The nodes are geometric in $`s`$ from $`1`$ to $`.001`$. On a cell of length $`\ell`$ a function $`F`$ with $`F''\ge-C`$ lies below its chord plus $`\frac{C\ell^2}8`$. For (m) $`C=\frac{ns_i^2}{(1-s_i)^3(1+s_i)}`$, and for (c) $`C=n\bigl[p^2+(1-q)\frac{p^4(3+2p)}{(1+p)^2}\bigr]`$, both at the left node. The exponential of a linear function is integrated exactly. The part beyond a node with $`s \lt t`$ is at most $`\frac{\exp(\text{value at the node})}{n(\tau-s/(1-s))}`$, because $`E_t`$ is concave and $`\Lambda`$ falls.

Both rise in $`K`$. As a lower bound for $`\log P_A(1)`$ we use Proposition 0.3 in the form

```math
\mathrm{low}(n,H)=\max_{0\le k\le n}\Bigl[k\Bigl(\frac{H+e_n}n-1\Bigr)+\log\frac{d_{n-k}}{d_n}\Bigr],
```

which rises in $`H`$.

## 4.6 The orders 8 to 1000

**Close to $`J`$.** Put $`Z=.1058`$. By [Proposition 5.11](part5_near_J.md#57-convexity-close-to-j) $`P_M''(\frac12)\ge0`$ for every doubly stochastic $`M`$ of order $`n\ge8`$ with $`v(M)\le Z`$. Let $`u_0=\min(1,\sqrt{Z/v(A)})`$. For $`0 \lt t\le\frac{u_0}2`$ fact (c) with $`w=2t`$ gives $`P_A''(t)=(2t)^{-2}P_{A_{2t}}''(\frac12)\ge0`$, because $`v(A_{2t})=4t^2v(A)\le Z`$. So $`P_A`$ is convex on $`[0,\frac{u_0}2]`$, and $`P_A(0)=1`$. Hence if (LW) holds at $`t=\frac{u_0}2`$, it holds on $`[0,\frac{u_0}2]`$. By fact (d) $`u_0\ge\min(1,\sqrt{Z/(2b)})`$ for every $`b\ge H(A)`$.

**Lemma 4.3.** Let $`a\le H(A)\le b`$ and $`R=e^{\mathrm{low}(n,a)}-1 \gt 0`$. Let $`0 \lt u\le1`$ and $`u'=\frac{2(e^{X(n,ub)}-1)}R`$. Then (LW) holds at $`t=\frac r2`$ for every $`r\in[u',u]`$.

*Proof.* $`P_A(\frac r2)=P_{A_r}(\frac12)\le e^{X(n,rb)}\le e^{X(n,ub)}=1+\frac{u'R}2\le1+\frac r2R\le1+\frac r2(P_A(1)-1)`$. ∎

Start with $`u=1`$ and repeat the step $`u\to u'`$. If each $`u'`$ is smaller than $`u`$ and one of them is at most $`\sqrt{Z/(2b)}`$, then (LW) holds for all $`t`$ and all $`A`$ with $`a\le H(A)\le b`$. No grid in $`t`$ is needed. The program covers $`[H_1(n),n-e_n]`$ by such cells $`[a,b]`$ for each $`n=8,\dots,1000`$. This proves Theorem 3 for these orders. The limit always comes from $`u=1`$, that is from $`t=\frac12`$. A second, independent program does the same. In the [list of all limits](programs/far/limits.txt) every number is at least as large as the values of both programs.

## 4.7 All orders from 1000 on

Let $`n_0=1000`$.

**From $`H_1`$ to $`5.15`$.** Here $`c_n\le\sqrt{n/2\pi}`$ by Stirling's formula. Let $`t=\frac12`$, $`E=E_{1/2}`$ and write $`E=-\frac{u^2}2`$, where $`u`$ has the sign of $`y-\frac12`$. Put $`m=-\frac{dE}{dy}=\frac{1-2s}{1-s}`$ and $`D=\frac{dy}{du}=\frac{|u|}{|m|}`$. *$`D`$ rises in $`y`$:* $`D^2=\frac{2|E|}{m^2}`$ and $`(\frac{|E|}{m^2})'=\frac{K_0}{m^3}`$ with $`K_0=m^2-2m'|E|`$. Here $`K_0=0`$ at $`y=\frac12`$ and $`K_0'=-2m''|E| \gt 0`$, as $`m'=\frac{s^2}{(1-s)^3(1+s)}`$ falls in $`y`$. So $`K_0`$ and $`m`$ have the same sign.

Fix a node $`y_1`$ with $`s\le.88`$, $`E(y_1)\le-\frac1{2n_0}`$ and $`g \gt 0`$ on $`(0,y_1]`$. For $`y\ge y_1`$ the integral is at most $`\sqrt{\frac n{2\pi}}\int e^{-nu^2/2}\phi D\,du`$ with $`\phi=e^{H^*\Lambda}`$. On each cell $`\phi D`$ is at most $`\phi`$ at the left end times $`D`$ at the right end, taken at $`n_0`$. For larger $`n`$ these values only fall, since $`H^*=H+e_n`$ falls. Fold $`u`$ and $`-u`$, take the maximum on bins of $`|u|`$, and call the result $`S(|u|)`$. Replace $`S`$ by its running maximum for $`|u|\le n_0^{-1/2}`$, continue that constant beyond, and add the excess beyond. The normal mean of a rising function of $`|u|=|w|/\sqrt n`$ falls in $`n`$, and $`\sqrt ne^{-nu^2/2}`$ falls in $`n`$ for $`u^2\ge\frac1{n_0}`$. So this bound does not rise for $`n\ge n_0`$. For $`y \lt y_1`$ use (o): the bound $`\sqrt{\frac n{2\pi}}\int_0^{y_1}\exp\bigl(nE(y_1)+H^*\Lambda(y_1)-n\int_y^{y_1}g\bigr)dy`$ falls in $`n`$, because $`E(y_1)\le-\frac1{2n_0}`$ and $`g`$ rises when $`q`$ falls. Beyond the end of the grid at $`|u|=2.05`$ use (c). Together this gives a number $`B(n_0,K,\frac12)\ge\log P_A(\frac12)`$ for all $`n\ge n_0`$ and $`H(A)\le K`$. With $`\ell(n_0,H)`$ of Corollary 0.6, which rises in $`n`$, Lemma 4.3 holds for all $`n\ge n_0`$ at once. This settles $`1.454\le H\le5.15`$.

**$`H\ge5.15`$.** By the theorem of Heilmann and Lieb [HL] $`M_A`$ has only real negative zeros. So for $`t=\frac12`$ $`f(y)=\mathrm{const}\cdot e^{-ny}\prod_{i=1}^n(y+l_i)`$ with $`l_i\ge0`$. At a maximum $`y^*`$ the mean of $`\frac1{y^*+l_i}`$ is $`1`$, or at most $`1`$ if $`y^*=0`$. Hence $`y^*\le1`$, and by the inequality of the means $`f(y)\le f(y^*)e^{-n(y-y^*)}(1+y-y^*)^n`$. Since $`\int_{-1}^\infty e^{-nx}(1+x)^ndx=\frac1{c_n}`$, $`P_A(\frac12)\le\max f`$. The bounds of section 4.4 divided by $`n`$ depend only on $`\eta=H^*/n`$, so $`\log\max f\le n\,G_0(\eta)`$. The program shows

```math
G_0(\eta)\le.4443\,\eta\qquad(0 \lt \eta\le1) .
```

So $`P_{A_u}(\frac12)\le e^{c(uH+e_n)}`$ with $`c=.4443`$. This is convex in $`u`$, and $`1+\frac u2(e^\ell-1)`$ is linear in $`u`$. So for $`u\in[\sqrt{Z/(2H)},1]`$ it is enough to compare them at the two ends. With $`Y\le2`$, $`\ell\ge H-\frac12\log(1+2H)-\frac12(2-\log3)`$. At $`H=5.15`$ both ends hold, with room $`.283`$ and $`.019`$ in the logarithm. Both rooms rise in $`H`$, since $`1-c-\frac1{1+2H} \gt 0`$ and $`1-\frac1{1+2H}-\frac1{2H} \gt \frac{c\sqrt{Z/2}}{2\sqrt H}`$ from there on. With section 4.6, "Close to $`J`$", this gives all $`t`$. ∎

## 4.8 A criterion for every H

The same argument shows how large $`P_A(1)`$ has to be for a given $`H`$. For $`8\le n\le1000`$ put

```math
\mathrm{need}(n,K)=\log\Bigl(1+2\bigl(e^{U(n,K,1/2)}-1\bigr)(1+\delta)\Bigr)
```

with a small slack $`\delta`$, $`\delta=10^{-5}`$ for each single order. For all $`n\ge n_0`$ at once $`U(n,K,t)`$ is replaced by the bound $`B(n_0,K,t)`$ of section 4.7, made for every $`t`$ in the same way, and $`\delta=2\cdot10^{-4}`$.

**Proposition 4.4.** Let $`H(A)\le K`$, and suppose that the steps $`t\to t'`$ of the proof, started at $`t=\frac12`$, reach a number $`t'\le\frac12\min(1,\sqrt{Z/(2K)})`$. If $`\log P_A(1)\ge\mathrm{need}(n,K)`$, then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$.

*Proof.* Let $`R=2(e^{U(n,K,1/2)}-1)(1+\delta)`$, so $`P_A(1)-1\ge R`$. For $`t\in(0,\frac12]`$ put $`t'=\frac{e^{U(n,K,t)}-1}R`$. Then (LW) holds on $`[t',t]`$. For $`r\in[t',t]`$ fact (c) gives $`P_A(r)=P_{A_{r/t}}(t)\le e^{U(n,K,t)}=1+t'R\le1+r(P_A(1)-1)`$. Start at $`t=\frac12`$ and repeat $`t\to t'`$ until $`t'\le\frac12\min(1,\sqrt{Z/(2K)})`$. Then use the convexity close to $`J`$. ∎

The steps depend only on $`n`$ and $`K`$. The program checks the condition for every order from $`8`$ to $`1000`$, and for all $`n\ge60`$, $`n\ge100`$, $`n\ge300`$ and $`n\ge1000`$ at once, at $`K=.05,.10,\dots,2.30`$. It always holds, after at most $`12`$ steps. At every other value of $`K`$ that is used, the condition is checked there.

So for matrices between the two zones one lower bound for $`\mathrm{per}\,A`$ is enough. [Which lower bound is enough](proofs/enough.md) makes this explicit and sharpens it. [Section 12.5](part12_orders_47_to_80.md#125-far-from-j-with-two-constants) has a version of Theorem 4.1 with two constants, one for the squares of the entries and one for the rest of the entropy.

## 4.9 The checks

- **Exact.** The certificate of Theorem 4.1 is checked with integers by two programs that were written independently: [matching_bound.py](programs/far/matching_bound.py) and [matching_bound_second.py](programs/far/matching_bound_second.py).
- **Floating point with a safety margin.** $`X`$, $`U`$ and $`B`$ are sums of nonnegative doubles, and $`G_0`$ is a maximum of doubles. A margin is added to each upper bound and subtracted from each lower bound. It is $`10^{-8}`$, and $`10^{-9}`$ in the part $`H\ge5.15`$ of section 4.7. For $`X`$ and $`U`$ seven sums between the orders $`8`$ and $`1000`$ were repeated with $`40`$ digits. They differ by less than $`10^{-12}`$. Two programs with different nodes and different quadrature rules were run for all $`993`$ orders and for $`n\ge1000`$. The limits in the list are rounded up from the larger of the two results.

[How to repeat them](VERIFY.md).
