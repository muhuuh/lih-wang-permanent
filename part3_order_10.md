# Part 3. Order 10

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

This part proves Theorem 2 for $`n=10`$. The form of the proof is that of [part 2](part2_order_9.md), with two marked cells in some of the squares and with a small remainder that is bounded by hand. The numbers of the identities are in the folder [certificates](programs/order10/certificates).

## 3.1 Statement

Let $`n=10`$, $`B=A-J`$, $`X=10B`$, $`v=\|B\|_F^2=\frac1{100}\sum X_{ij}^2`$, so $`0\le v\le9`$. With $`\sigma_k(X)`$ the sum of all $`k\times k`$ subpermanents of $`X`$

```math
P(t)=1+\sum_{k=2}^{10}c_kt^k,\qquad c_k=\frac{(10-k)!}{10!}\sigma_k(X) .
```

**Theorem 3.1 (curvature).** For every doubly stochastic $`A`$ of order $`10`$: $`P''(\frac12)\ge.9012\,v`$.

**Theorem 3.2 (half).** For every doubly stochastic $`A`$ of order $`10`$: $`\Psi(A)=1+P(1)-2P(\frac12)\ge.0216\,v`$.

With [Lemma 0.1](part0_intro.md#04-two-inequalities-that-give-all-t) this gives Theorem 2 for $`n=10`$ with $`\varepsilon_{10}=.0216`$.

## 3.2 The form of one certificate

Let $`v_a\le v\le v_b`$ be the range. The target is $`\sum_kw_kc_k`$ with $`w_k=1-2^{1-k}`$ for $`\Psi`$ and $`w_k=k(k-1)2^{2-k}`$ for $`P''(\frac12)`$. For all real $`10\times10`$ matrices $`X`$ with zero line sums

```math
\text{target}=\sum_{\text{blocks}}\rho(v)\,\mathrm{Avg}[\mu S]+\sum_{\text{lines}}w\bigl(P(1)-1-\alpha-\beta h(X)\bigr)+e\,v+r(X) .\qquad\text{(ID)}
```

- $`\rho`$ is one of $`1`$, $`v_b-v`$, $`v-v_a`$, $`(v_b-v)(v-v_a)`$. If $`v_a=0`$, only the first two are used.
- $`\mathrm{Avg}`$ is the mean over all placements of the marked cells and over $`X`$ and $`X^\top`$.
- $`\mu`$ is the multiplier of the block. There are three kinds. Kind **c** has one marked cell $`c`$ and $`\mu=1`$. Kind **q** has one marked cell and $`\mu=(1+X_c)(9-X_c)=100a_c(1-a_c)\ge0`$. Kind **F** has two marked cells $`c,d`$ in different rows and different columns and $`\mu=(1+X_c)(1+X_d)=100a_ca_d\ge0`$.
- $`S`$ is a sum of squares of real polynomials in $`X`$ (section 3.3).
- The lines are nonnegative (section 3.5). They occur only in the ranges above $`v=\frac32`$.
- $`e \gt 0`$ is a number, and $`r(X)=r_0+\sum_gr_gI(g)`$ is a remainder with very small coefficients (section 3.4).

So for a doubly stochastic $`A`$ in the range the target is at least $`e\,v-|r(X)|`$. The total degree is at most $`10`$.

## 3.3 The squares

**Flags.** The rows and columns of the marked cells are marked. The other $`N`$ rows and $`N`$ columns are free, $`N=9`$ for the kinds c and q and $`N=8`$ for F. A flag is a product of powers of the marked cells, of one cell (marked row, free column) for each entry of a list `R0`, of one cell (free row, marked column) for each entry of a list `C0`, and of $`t`$ cells (free row, free column). All free rows used are different, and so are all free columns used. Some of the free rows ($`i`$ of them) and of the free columns ($`j`$ of them) are labelled. Then $`(i,j)`$ is the type. $`T_f(R,S)`$, for an $`i`$-subset $`R`$ of the free rows and a $`j`$-subset $`S`$ of the free columns, is the sum of the product over all injective placements for which the labelled rows fill $`R`$ and the labelled columns fill $`S`$.

**Symmetry for kind F.** Let $`\Gamma`$ be the group $`\lbrace1,\text{swap}\rbrace`$, and for $`i=j`$ the group $`\lbrace1,\text{swap},\text{transpose},\text{both}\rbrace`$. The swap exchanges the two marked cells, and the transpose replaces $`X`$ by $`X^\top`$ and exchanges the roles of rows and columns. For a character $`\chi`$ with values $`\pm1`$ put $`\hat f=\sum_{g\in\Gamma}\chi(g)\,gf`$. For the kinds c and q put $`\hat f=T_f`$ and $`|\Gamma|=1`$.

**Projection.** $`\Pi_i`$ is the orthogonal projection of the functions on the $`i`$-subsets of the $`N`$ free rows or columns onto those with $`\sum_{R\supseteq Q}h(R)=0`$ for all $`(i-1)`$-subsets $`Q`$. Its matrix is $`\Pi_i(R,R')=q(|R\cap R'|)`$ with

```math
q(m)=\frac{N-2i+1}{N-i+1}\cdot\frac{(-1)^{i-m}}{\binom{N-i}{i-m}} .
```

**Blocks.** For flags $`f_1,\dots,f_L`$ of one type and character and an integer matrix $`Z`$ with $`L`$ rows

```math
S=\frac1{|\Gamma|}\sum_{z}\sum_{R,S'}\Bigl[(\Pi_i\otimes\Pi_j)\sum_az_a10^{-18}\hat f_a(R,S')\Bigr]^2\ \ge\ 0 ,
```

where $`z`$ runs over the columns of $`Z`$. This is a sum of squares by its form. No definiteness has to be checked.

## 3.4 Graph sums and the remainder

For a matrix $`g`$ of nonnegative integers without zero lines let $`I(g)`$ be the mean over $`X`$ and $`X^\top`$ of the sum of $`\prod X^g`$ over all injective placements of the rows and columns of $`g`$. We read $`g`$ as a bipartite multigraph: its points are the rows and columns, and its entries are numbers of edges. If a line of $`g`$ has sum $`1`$, the zero line sums of $`X`$ remove it: $`I(g)=-\sum I(g')`$, where $`g'`$ runs over the matrices that arise by adding this line to another line of the same kind. So every $`I(g)`$ is an integer combination of those $`I(h)`$ for which all line sums of $`h`$ are at least $`2`$. Up to permutations of the rows, permutations of the columns and transposition there are $`1118`$ such $`h`$ with $`2`$ to $`10`$ edges. One of them is $`h=[[2]]`$ with $`I(h)=100v`$.

The product of two flags and of the cells of $`\mu`$ is a sum over all ways to identify free rows and free columns of the two flags. Each of them is a graph with at most $`10`$ edges. So every average in (ID) is a rational combination of the $`I(h)`$. The matrices $`Z`$ were found in floating point and rounded to $`18`$ decimals. (ID) then defines $`e`$ and $`r`$, and their coefficients are computed as fractions. Nothing about the way $`Z`$ was found has to be trusted.

**Names of graphs.** The program collects graphs under a $`64`$ bit name built from sums over edges and points, so isomorphic graphs have equal names.

**Lemma 3.3.** Any two graphs with at most $`10`$ edges that are not isomorphic (rows to rows, columns to columns) have different names.

*Proof with a computer.* Every graph with $`k`$ edges arises from a graph with $`k-1`$ edges by adding an edge. For $`k=1,\dots,10`$ the program [names.py](programs/order10/names.py) takes one graph for every name found with $`k-1`$ edges, adds one edge in all possible ways, and collects the names. By induction all classes with $`k`$ edges are reached. The number of different names is $`1,4,10,33,91,298,910,3017,9945,34207`$. The number of classes, computed separately by Burnside's formula

```math
\sum_{p,q\vdash k}[x^k]\prod_{a\in p,\,b\in q}\bigl(1-x^{\mathrm{lcm}(a,b)}\bigr)^{-\gcd(a,b)}\Big/(z_pz_q) ,
```

is the same for every $`k`$. So different classes have different names. The names for different $`k`$ are different too. ∎

**Lemma 3.4.** Let $`A`$ be doubly stochastic of order $`n`$ and let all line sums of $`g`$ be at least $`2`$. Let $`E`$ be the number of edges, $`V`$ the number of points and $`\kappa`$ the number of connected components of $`g`$. Then

```math
|I(g)|\ \le\ n^E\,v^\kappa\Bigl(\frac{2(n-1)}n\Bigr)^{V-2\kappa} .
```

*Proof.* Put $`b_{ij}=|a_{ij}-\frac1n|\le1`$. As $`X=n(A-J)`$, $`|I(g)|`$ is at most $`n^E`$ times the sum of $`\prod b^g`$ over all maps, also those that are not injective, for $`A`$ or $`A^\top`$. This sum is a product over the components. Every line sum of $`b`$ is at most $`s=2(1-\frac1n)`$, because $`\sum_j|a_{ij}-\frac1n|=2\sum_j(a_{ij}-\frac1n)^+`$, and if $`m\ge1`$ entries of the row exceed $`\frac1n`$, then $`\sum_j(a_{ij}-\frac1n)^+\le1-\frac mn`$. Let a component have $`V'`$ points. All degrees are at least $`2`$, so it contains a cycle, where a double edge counts as a cycle of length $`2`$. Take a cycle and add edges until a connected subgraph with exactly $`V'`$ edges contains all $`V'`$ points. Drop the other edges, since $`b\le1`$. Remove the leaves one after the other. Each gives a factor at most $`s`$. A cycle of length $`2l`$ remains, and its sum is $`\mathrm{tr}((bb^\top)^l)\le\|b\|_{\rm op}^{2l-2}\|b\|_F^2\le s^{2l-2}v`$. Together the component gives at most $`v\,s^{V'-2}`$. ∎

So $`|r(X)|\le Rv`$ for $`v\le v_b`$, where

```math
R=\sum_g|r_g|\,10^E\,v_b^{\kappa-1}\Bigl(\frac95\Bigr)^{V-2\kappa}+\frac{|r_0|}{v_a} .
```

The last term occurs only for $`v_a \gt 0`$. For $`v_a=0`$ no square contains a constant, and $`r_0=0`$. The certified number is $`\varepsilon=e-R`$.

## 3.5 The lines

As in [part 2](part2_order_9.md#24-the-lines), with $`H=H(A)`$ and $`d_m=m!/m^m`$. [Proposition 0.3](part0_intro.md#05-a-lower-bound-for-the-permanent-of-a) for $`n=10`$ reads $`P(1)\ge R_ke^{kH/10}`$ with $`R_k=\frac{d_{10-k}}{d_{10}}(\frac9{10})^{9k}`$. For $`Z \gt 0`$, $`\beta=\frac{Zk}{10}`$ and $`\frac Z{R_k}\le\exp(1-\frac{\alpha+1}Z)`$ this gives $`P(1)-1\ge\alpha+\beta H(A)`$. The minorants $`h(X)=\sum_{\text{cells}}(c_0X^2+c_1X^3+c_2X^4)\le H(A)`$ have the coefficients

- $`m_1`$: $`(\frac{11099}{2000000},\ \frac{10233}{50000000},\ \frac{1507}{100000000})`$,
- $`m_2`$: $`(\frac{276963}{50000000},\ \frac{19793}{100000000},\ \frac{929}{50000000})`$.

With $`s=\frac X9\in[-\frac19,1]`$ the condition is $`\mathcal G(s)\ge90(c_0+9c_1s+81c_2s^2)`$ for the series $`\mathcal G`$ of part 2. It is proved by a partial sum up to an odd power and Bernstein coefficients. Each line is used with both minorants.

| range | $`k`$ | $`Z`$ | $`\alpha`$ |
|---|---|---|---|
| $`\frac32`$ to $`2`$ | 6 | 10628/7619 | −25789527/100000000 |
| | 7 | 14786/9325 | −49471259/100000000 |
| | 7 | 3462/1907 | −16679339/25000000 |
| | 7 | 7281/3503 | −4501159/5000000 |
| $`2`$ to $`3`$ | 7 | 2095/1261 | −6851309/12500000 |
| | 8 | 7897/3764 | −120700603/100000000 |
| | 8 | 3235/1181 | −100036129/50000000 |
| | 8 | 8880/2483 | −1018823/312500 |
| $`3`$ to $`9`$ | 8 | 23178/9515 | −80205697/50000000 |
| | 9 | 63251/7300 | −817676521/50000000 |
| | 9 | 266079/7819 | −215707139/2000000 |
| | 9 | 992096/7423 | −301750759/500000 |

## 3.6 The certificates

| statement | range of $`v`$ | file | $`e`$ | $`R`$ | certified $`\varepsilon=e-R`$ | lines |
|---|---|---|---|---|---|---|
| $`P''(\frac12)\ge\varepsilon v`$ | 0 to 9 | `z10c_curv.json` | 0.901635543 | 0.000349 | **0.90128** | 0 |
| $`\Psi\ge\varepsilon v`$ | 0 to $`\frac32`$ | `z10c_half_a.json` | 0.165326585 | 0.006910 | **0.15841** | 0 |
| | $`\frac32`$ to 2 | `z10c_half_b.json` | 0.021958297 | 0.000292 | **0.02166** | 8 |
| | 2 to 3 | `z10c_half_c.json` | 0.041401261 | 0.001959 | **0.03944** | 8 |
| | 3 to 9 | `z10c_half_d.json` | 0.225125758 | 0.000135 | **0.22499** | 8 |

The ranges $`0\le v\le9`$ cover every doubly stochastic matrix of order $`10`$, which proves Theorems 3.1 and 3.2. For $`v\le\frac32`$ the proof uses no cited theorem.

## 3.7 The checks

1. [check_exact.py](programs/order10/check_exact.py) computes both sides of (ID) from the integers $`Z`$ with whole numbers and fractions, and finds $`e`$, $`r`$ and $`\varepsilon`$ again.
2. [names.py](programs/order10/names.py) proves Lemma 3.3.
3. A second reader wrote independent programs from the written proof alone, without graphs or names. They evaluated both sides of (ID) at full random $`10\times10`$ matrices modulo random primes. These programs are not part of this repository. If (ID) were false modulo such a prime $`p`$, a random point would hide it with probability at most $`\frac{10}p \lt 2\cdot10^{-8}`$. A change of one integer in $`Z`$ by $`1`$ was noticed.

[How to repeat them](VERIFY.md).

**Format of the files.** `n`, `va`, `vb`, `kind`, `q=18`, `eps`. `blocks` is a list of `{name, mult, type, character, flags, factor}`. A flag is `[[powers, R0, C0, t], la, ca]` with the labelled free rows `la` and columns `ca`. The free rows are numbered in the order of `C0` and then of the $`t`$ cells, and the free columns in the order of `R0` and then of the $`t`$ cells. `factor` gives $`Z`$ for each $`\rho`$ (`1`, `vb-v`, `v-va`, `prod`), one row per flag. `lines` is a list of `{k, Z, al, be, c, w}`. The numbers $`e`$, $`r_0`$ and $`r_g`$ are in the files `*_remainder.json`.
