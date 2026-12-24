# Part 1. Orders 6, 7 and 8

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

This part proves Theorem 2 for $`n=6,7,8`$. For each order there are two exact identities. Each of them writes a quantity of [Lemma 0.1](part0_intro.md#04-two-inequalities-that-give-all-t) as an average of squares times nonnegative factors. The numbers of the identities are in the folder [certificates](programs/orders6to8/certificates).

## 1.1 The form of the identities

Let $`A`$ be doubly stochastic of order $`n`$, $`B=A-J`$, $`X=nB=nA-(\text{all ones})`$, $`v=\|B\|_F^2=\frac1{n^2}\sum X_{ij}^2`$ and $`P=P_A`$. All line sums of $`X`$ are $`0`$, and $`1+X_c=n\,a_c\ge0`$ for every cell $`c`$. Put

```math
\varphi=\tfrac12(1+P(1))-P(\tfrac12) .
```

**Identity 1.1.** For all real $`n\times n`$ matrices $`X`$ with zero line sums

```math
F-\varepsilon v=\sum_jm_j\,\mathrm{Avg}\Bigl[f_j(X)^2\prod_{c\in L_j}(1+X_c)\Bigr],\qquad m_j \gt 0 ,
```

where $`F`$ is $`\varphi`$ or $`P''(\frac12)`$. Here $`f_j`$ is a polynomial with whole coefficients, $`L_j`$ is a list of at most six cells, and $`\mathrm{Avg}`$ is the mean over all permutations of the rows, all permutations of the columns, and transposition. For $`n=8`$ and $`F=\varphi`$ there is an extra term, see section 1.4.

| order | $`F`$ | file | squares | largest degree | $`\varepsilon`$ (rounded down) |
|---|---|---|---|---|---|
| 6 | $`\varphi`$ | `order6_half.json` | 55 | 7 | .00858 |
| 6 | $`P''(\frac12)`$ | `order6_curvature.json` | 55 | 7 | .73297 |
| 7 | $`\varphi`$ | `order7_half.json` | 153 | 8 | .0062076 |
| 7 | $`P''(\frac12)`$ | `order7_curvature.json` | 59 | 7 | .56005 |
| 8 | $`\varphi`$ | `order8_half.json` | 384 | 9 | .017455 |
| 8 | $`P''(\frac12)`$ | `order8_curvature.json` | 160 | 8 | .87865 |

**Why this proves Theorem 2.** A permutation of rows, a permutation of columns or a transposition turns $`X`$ into $`nA'-1`$ with another doubly stochastic matrix $`A'`$. So every averaged value is a square times nonnegative numbers. Therefore $`\varphi\ge\varepsilon v`$ and $`P''(\frac12)\ge\varepsilon'v`$ for every doubly stochastic $`A`$ of order $`n`$. Since $`1+P(1)-2P(\frac12)=2\varphi`$, Lemma 0.1 gives Theorem 2 with $`\varepsilon_n=2\varepsilon`$, that is $`.0171`$, $`.0124`$ and $`.0349`$, rounded down.

For $`n=6`$ and $`n=7`$ no theorem from elsewhere is used.

## 1.2 Both sides as sums over graphs

**The left side.** With $`\sigma_k(X)`$ the sum of all $`k\times k`$ subpermanents,

```math
P(t)=\frac1{n!}\mathrm{per}(1+tX)=1+\sum_{k=2}^n\frac{(n-k)!}{n!}\,\sigma_k(X)\,t^k .
```

**Averages.** For a monomial in the entries of $`X`$ let $`M`$ be its bipartite multigraph with $`r`$ row vertices and $`c`$ column vertices. Let

```math
T_M(X)=\sum_{\sigma,\tau}\prod_{ij\in M}X_{\sigma(i)\tau(j)} ,
```

where $`\sigma`$ and $`\tau`$ run over the injective maps of the row vertices into the rows and of the column vertices into the columns.

**Lemma 1.2.** The average of the monomial is $`\dfrac{T_M(X)+T_M(X^\top)}{2\,(n)_r\,(n)_c}`$ with $`(n)_r=n(n-1)\cdots(n-r+1)`$.

*Proof.* A uniformly random permutation restricted to $`r`$ places is a uniformly random injective map. ∎

**Lemma 1.3.** Let the row vertex $`i`$ of $`M`$ have degree $`1`$ and be joined to the column vertex $`j`$. For matrices with zero line sums $`T_M=-\sum_{i'}T_{M(i')}`$, where $`i'`$ runs over the other row vertices and $`M(i')`$ arises by deleting $`i`$ and adding an edge $`i'j`$. The same holds for columns.

*Proof.* For fixed images of all other vertices $`\sigma(i)`$ runs over the rows that are not used, and the column $`\tau(j)`$ of $`X`$ has sum $`0`$. If $`r=n+1`$, there is no injective map, $`T_M=0`$, and the formula stays true because the sum over the empty complement is $`0`$. ∎

The number of vertices drops and the number of edges stays. So every average is a rational combination of the functions $`T_M`$ whose graphs $`M`$ have all degrees at least $`2`$. Both sides of Identity 1.1 become vectors of fractions, one for each such graph.

**Relations.** A graph with more than $`n`$ vertices on one side has $`T_M=0`$. The reduction of Lemma 1.3 then gives a linear relation among the remaining functions. The identity holds if the difference of both sides is a combination of these relations. The relations come from graphs whose edges all end in different row vertices of degree $`1`$:

| order | edges | column degrees of these graphs | relations |
|---|---|---|---|
| 6 | 7 | 7; 5+2; 4+3; 3+2+2 | 4 |
| 7, degree 8 | 8 | 8; 6+2; 5+3; 4+4; 4+2+2; 3+3+2; 2+2+2+2 | 7 |
| 7, degree 7 | – | none | 0 |
| 8, degree 8 | – | none | 0 |
| 8, degree 9 | 9 | partitions of 9 into parts of at least 2 | 8 |

For order $`8`$ and $`F=\varphi`$, for example, $`394`$ functions occur. Before the relations are used, $`233`$ coefficients of the two sides differ. Afterwards the difference is $`0`$.

## 1.3 A second way to decide the identities

Both sides of Identity 1.1 are polynomials in $`X`$ that do not change under permutations of rows, permutations of columns and transposition. So they lie in the space $`\mathcal V`$ of all such polynomials up to the given degree on the matrices with zero line sums. By Lemmas 1.2 and 1.3 the functions $`T_M`$ with all degrees at least $`2`$ span $`\mathcal V`$, after averaging over the transposition.

**Lemma 1.4.** For $`n=6`$ and degree at most $`7`$ the dimension of $`\mathcal V`$ is $`57`$, and an element of $`\mathcal V`$ that vanishes at the $`100`$ integer matrices used by the program [order6_points.py](programs/orders6to8/order6_points.py) is $`0`$.

*Proof with a computer.* There are $`61`$ graphs with at most $`7`$ edges and all degrees at least $`2`$, namely $`1,0,1,1,4,5,18,31`$ for $`0,\dots,7`$ edges. The four relations above are independent, so $`\dim\mathcal V\le57`$. The matrix of the $`61`$ functions at the $`100`$ points has rank at least $`57`$, computed modulo the prime $`2^{61}-1`$. So the combinations that vanish at all points form a space of dimension at most $`4`$, which is the space of the relations. ∎

Molien's formula gives separately $`1,0,1,1,4,5,18,27`$ invariants of degree $`0,\dots,7`$, with the sum $`57`$. So exact equality at the $`100`$ points proves both identities for $`n=6`$. In the same way $`75`$ points decide the identity for $`P''(\frac12)`$ at $`n=7`$ (dimension $`61`$), $`170`$ points the one for $`\varphi`$ at $`n=7`$ ($`162`$ graphs, $`7`$ relations, dimension $`155`$), and $`180`$ points the one for $`P''(\frac12)`$ at $`n=8`$ ($`162`$ graphs, no relation).

## 1.4 The extra term at order 8

For $`n=8`$ and $`F=\varphi`$ the identity is

```math
\varphi-\varepsilon v-w\bigl(P(1)-1-b\,h^2\bigr)=\sum_jm_j\,\mathrm{Avg}\Bigl[f_j^2\prod_{c\in L_j}(1+X_c)\Bigr]
```

with $`w=.18704\ldots \gt 0`$, $`b=\frac{299}{500}`$ and

```math
h(X)=\sum_{\text{cells}}X^2(c_0+c_1X+c_2X^2),\qquad(c_0,c_1,c_2)=\Bigl(\frac{111}{12500},\ \frac1{2500},\ \frac1{20000}\Bigr) .
```

**Lemma 1.5.** For every doubly stochastic $`A`$ of order $`8`$: $`P(1)-1\ge b\,h(X)^2`$.

*Proof.* Put $`f(a)=(1-a)\log(1-a)`$ and $`H=H(A)`$.

*Step 1: $`0\le h\le H`$.* With $`s=\frac X7\in[-\frac17,1]`$ and $`a=\frac{1+X}8`$

```math
f(a)-f(\tfrac18)-f'(\tfrac18)\tfrac X8=\tfrac78s^2\,\mathcal G(s),\qquad\mathcal G(s)=\sum_{k\ge0}\frac{s^k}{(k+1)(k+2)} .
```

The linear terms cancel in the sum over all cells. So $`h\le H`$ follows from $`\mathcal G(s)\ge56(c_0+7c_1s+49c_2s^2)`$ on $`[-\frac17,1]`$. A partial sum of $`\mathcal G`$ that ends at an odd power is a lower bound there, because for $`s \lt 0`$ the terms can be paired. The difference has only positive Bernstein coefficients, the smallest being $`7.79\cdot10^{-5}`$. Also $`c_0+c_1X+c_2X^2\ge.0085`$ on $`[-1,7]`$, so $`h\ge0`$.

*Step 2.* [Proposition 0.3](part0_intro.md#05-a-lower-bound-for-the-permanent-of-a) for $`n=8`$ reads $`P(1)\ge\max_kR_ke^{kH/8}`$ with the rational numbers $`R_k=\frac{d_{8-k}}{d_8}(\frac78)^{7k}`$, and $`R_1=1`$. We show

```math
\max_kR_ke^{kx/8}\ \ge\ 1+b\,x^2\qquad(0\le x\le h_8),\qquad h_8=-56\log\tfrac78 \lt 7.477758 .
```

For $`x\le\frac1{8b}`$ take $`k=1`$ and $`e^{x/8}\ge1+\frac x8\ge1+bx^2`$. From there to $`h_8`$ use $`990`$ subintervals with fractions, where $`e^y`$ is bounded from below by its Taylor sum. Every margin is at least $`6.5\cdot10^{-6}`$. Finally $`H\le h_8`$ because $`f\le0`$.

Together $`P(1)-1\ge bH^2\ge bh^2`$. ∎

So the extra term $`w(P(1)-1-bh^2)`$ is nonnegative, and $`\varphi\ge\varepsilon v`$ follows for $`n=8`$ as before.

## 1.5 The checks

1. [symbolic.py](programs/orders6to8/symbolic.py) multiplies out all squares for the orders $`6`$ and $`7`$ and for $`P''(\frac12)`$ at order $`8`$, reduces with Lemma 1.3 and compares all coefficients as fractions. [order8_symbolic.py](programs/orders6to8/order8_symbolic.py) and [order8_compare.py](programs/orders6to8/order8_compare.py) do the same for $`\varphi`$ at order $`8`$.
2. The point programs evaluate both sides at the points of section 1.3 in whole numbers.
3. [order8_one_variable.py](programs/orders6to8/order8_one_variable.py) checks the inequalities in one variable in Lemma 1.5 with fractions.
4. Controls: if one weight $`m_j`$ or $`\varepsilon`$ is changed by a relative $`10^{-6}`$ or less, or one coefficient of one $`f_j`$ by $`1`$, the programs reject the identity.

[How to repeat them](VERIFY.md).
