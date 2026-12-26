# Part 7. The classes in between

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

Theorem 1 settles all orders from $`100`$ up, and Theorem 2 the orders 6 to 11. For the orders between them, Theorems 3 and 4 settle all matrices that are far from $`J`$ or close to $`J`$. This part collects the matrices in between for which we prove (LW). The proofs were found before Theorem 1 reached the order 100, and they do not use it. So for the orders from 100 up they are second proofs for these matrices.

Notation: $`H(A)`$ and $`v(A)=\|A-J\|_F^2`$ are as in the [introduction](part0_intro.md#01-the-question). In every class zero entries are allowed, unless a lower bound for the entries is a condition. (LW) holds for all $`0\le t\le\frac12`$. Since $`\mathrm{per}\,A=\mathrm{per}\,A^\top`$, all statements about columns also hold for rows.

## 7.1 Conditions on all entries

**(a) No large entries.** Every doubly stochastic $`A`$ with all entries at most $`\frac1{67}`$, for every order. For small orders the entries may be larger: at most $`\frac1{56}`$ for $`n\le100`$, $`\frac1{60}`$ for $`n\le151`$, $`\frac1{64}`$ for $`n\le250`$ and $`\frac1{66}`$ for $`n\le400`$. For $`34\le n\le100`$ still larger entries are allowed, from $`\frac1{25}`$ at order $`34`$ to $`\frac1{48}`$ at order $`100`$. [Statement and proof](proofs/small_entries.md)

**(b) No small entries.** Every $`A`$ whose entries are all at least $`\frac{f(n)}n`$. There is no condition on the largest entry. [Statement and proof](proofs/entry_floor.md)

| $`n`$ | 11 | 12 | 13 to 39 | 40 to 59 | 60 to 79 | 80 to 99 | 100 to 150 | 151 and up |
|---|---|---|---|---|---|---|---|---|
| $`f(n)`$ | .52 | .51 | .50 | .44 | .41 | .39 | .38 | .36 |

## 7.2 Conditions on the structure of A

**(c) Few kinds of rows or columns.** Every $`A`$ of order $`n\ge22`$ with at most four different rows, or with at most four different columns. Each row may be repeated as often as one likes. [Statement and proof](part9_few_different_rows.md). For at most two different rows or columns this holds for every $`n\ge11`$. [Statement and proof](proofs/two_kinds.md)

**(d) A small largest singular value.** Let $`s`$ be the largest singular value of $`A-J`$. For every $`n\ge12`$ it is enough that $`\sqrt n\,s`$ is at most the number in the third column, or that $`v(A)\le V`$ and $`\sqrt n\,s`$ is at most the number in the second column, with $`V=.60`$ for $`n=12`$ and $`V=.70`$ for $`n\ge13`$. [Statement and proof](proofs/spectral.md)

| $`n`$ | $`\sqrt n\,s`$ at most, if $`v\le V`$ | $`\sqrt n\,s`$ at most, for every $`v`$ |
|---|---|---|
| 12 | 1.24 | .93 |
| 13 to 15 | 1.24 | .97 |
| 16 to 19 | 1.29 | 1.02 |
| 20 to 29 | 1.34 | 1.07 |
| 30 to 39 | 1.44 | 1.16 |
| 40 to 59 | 1.51 | 1.21 |
| 60 to 99 | 1.60 | 1.29 |
| 100 to 149 | 1.69 | 1.38 |
| 150 and up | 1.70 | 1.40 |

**(e) Nearly two separate groups.** Let $`n\ge12`$. There are $`k\le\frac n2`$ columns with the row sums $`p_i`$ in these columns such that $`\sum_ip_i(1-p_i)\le fk`$, with $`f=.050`$ for $`n\le39`$, $`.070`$ for $`n\le99`$, $`.090`$ for $`n\le999`$ and $`.099`$ from $`1000`$ on. The sum is $`0`$ if $`A`$ splits into two doubly stochastic blocks. [Statement and proof](proofs/groups.md)

## 7.3 A few columns that may be arbitrary

**(f) A few columns that carry a fixed share of H.** Let $`n\ge11`$, and let $`S`$ be a set of $`k\lt n`$ columns with

```math
\sum_{j\in S}H_j\ \ge\ c(n)H(A)+\frac{k(k-1)}{4n(n-k)} ,
```

where $`H_j=\sum_i(a_{ij}+(1-a_{ij})\log(1-a_{ij}))-(1+(n-1)\log(1-\frac1n))`$ is the [share of the column](proofs/few_lines.md) in $`H(A)`$, $`c(n)=.6221`$ for $`n\ge1000`$, and $`c(n)`$ lies between $`.6206`$ and $`.6747`$ for $`11\le n\le1000`$ ([list](programs/enough/constants.txt)). There is no other condition. [Theorem 2 on this page](proofs/free_columns.md#1-results)

**(g) A few free columns, and only small entries in the others.** Up to $`k_1\le3`$ columns are arbitrary. A larger number of further columns, in most cases up to $`5\,\%`$ of all, is arbitrary too, if these columns together carry at most a given share of $`H(A)`$. Every other entry is at most $`\frac{r_i}d`$, where $`r_i`$ is what the row $`i`$ has left outside the first $`k_1`$ columns. The [table of Theorem 1](proofs/free_columns.md#1-results) has 23 rows. Two examples: one column is arbitrary and all other entries are at most $`\frac{r_i}{206}`$, for every $`n\ge1000`$; and one column is arbitrary at order $`60`$, with $`d=48`$.

**(h) Many free columns, and a spread rest.** $`n\ge1000k`$, $`k`$ columns are arbitrary, and every other entry is at most $`\frac{r_i}{800k}`$. [Statement and proof](proofs/spread_rest.md)

**(i) Many free columns, and enough common mass in the rest.** $`n\ge1000`$, $`k`$ columns are arbitrary, and every other entry is at most $`M\frac{r_i}{n-k}`$. The table goes from $`M=1.05`$ with $`k\le.085n`$ to $`M=1.67`$ with $`k\le.013n`$. If any two of the other columns have common mass at least $`.45`$, then $`M=2.10`$ with $`k\le.010n`$ is allowed. [Statement and proof](proofs/overlap.md)

**(j) Up to $`3.1\,\%`$ selected columns, and a rest that may be rough.** $`n\ge1000`$. The selected columns may contain large entries and zeros. They carry at most $`.39`$ of every row, and the sum of $`h(a_{ij})=a_{ij}+(1-a_{ij})\log(1-a_{ij})`$ over them has a given lower bound. All conditions are on the pages. The first two classes need a positive lower bound for the entries in the rest, [relative to their rows](proofs/corrected_sums.md#2-two-classes-for-all-orders-from-1000-up). The third class allows [many zeros](proofs/weighted.md#5-a-class-for-all-orders-from-1000-up). At order $`1000`$ there is a further class with [63 selected columns](proofs/weighted.md#6-a-test-at-order-1000-with-63-selected-columns). The pages contain seven explicit matrices of order $`1000`$ that satisfy the conditions, some with more than $`400{,}000`$ zeros. All doubly stochastic matrices near them satisfy (LW) too.

All these classes come from lower bounds for the permanent that hold for every doubly stochastic matrix with suitable free columns. A further general bound of this kind is [some columns first, with a reserve of rows](proofs/reserve.md).

## 7.4 Large entries in many rows and columns

**(k) Different large entries on a diagonal.** $`n\ge300`$. Half of the rows and columns can contain one large entry each, in different rows and different columns: up to $`.04`$, from $`n=1000`$ on up to $`.05`$ and from $`n=1200`$ on up to $`.06`$. The matrix is split into four blocks of half the size. Their row and column sums lie between $`.49`$ and $`.51`$ (for $`n\lt500`$ between $`.495`$ and $`.505`$), and all other entries are at most given multiples of the mean value. [Theorem 1 there](proofs/scattered.md#1-different-large-entries-on-a-diagonal)

**(l) Small rectangles with large entries.** The large entries lie in rectangles that share no row and no column. The shorter side is $`1`$ for $`n\ge700`$, at most $`2`$ for $`n\ge1000`$, at most $`3`$ for $`n\ge1200`$ and at most $`4`$ for $`n\ge2000`$. Each rectangle has total mass at most $`.04`$ to $`.065`$. The other entries and the sums of the four blocks are bounded as in (k). The exact conditions are on the page. [Theorem 3 there](proofs/scattered.md#7-small-rectangles-with-large-entries)

**(m) A constant large diagonal and three varying blocks.** Even $`n\ge1000`$. One quarter of the matrix has a constant diagonal entry of at most $`.036`$ and is otherwise constant. The other three blocks have row and column sums $`\frac12`$ and entries at most $`\frac2n`$, and the last block satisfies one spectral condition. [Statement and proof](proofs/diagonal.md)

**(n) A free square, constant cross rectangles.** $`n\ge160`$. A square of up to $`\frac n{10}`$ rows and columns, from $`n=1000`$ on up to $`\frac n5`$, is arbitrary. The entries next to it are constant along each line, and the remaining block has small entries after scaling. All matrices near such a matrix satisfy (LW) too, in a precise sense. [Theorems 1 and 2 there](proofs/free_square.md)

**(o) A free square, varying cross rectangles.** $`n\ge160`$. The square has at most $`3`$ rows at order $`160`$ and at most $`77`$ rows at order $`1000`$. The other blocks may vary within given factors. [Theorem 3 there](proofs/free_square.md#5-cross-rectangles-that-vary)

## 7.5 How the classes are proved

Outside the zones of Theorems 3 and 4 it is enough to prove $`\log P_A(1)\ge c\,H(A)`$ with a number $`c`$ between $`.62`$ and $`.68`$. The page [Which lower bound is enough](proofs/enough.md) gives these numbers. For a matrix with nearly separate groups a number close to $`1`$ is available, and for class (d) the terms of the expansion of $`P_A(t)`$ are estimated directly.

The lower bounds for $`P_A(1)`$ use one of these tools:

- the [entropy score](proofs/score.md) $`G(A)\le\log P_A(1)`$, which does not increase when columns are replaced by their mean,
- [random partial matchings](proofs/matching.md) with the largest entropy, which allow a few lines to be drawn first,
- the [backward step](proofs/backward_step_general.md), which reveals one more column and measures the gain,
- the [completion of a first matching](proofs/completion.md) by a doubly stochastic matrix with small entries.

The check programs for these classes are in [programs/classes](programs/classes), for four different rows in [programs/few_rows](programs/few_rows). [How to run them](VERIFY.md)
