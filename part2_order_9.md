# Part 2. Order 9

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

This part proves Theorem 2 for $`n=9`$. The proof is an exact identity on each of six ranges of $`v`$. The numbers of the identities are in the folder [certificates](programs/order9/certificates).

## 2.1 Statement

Let $`n=9`$, $`B=A-J`$, $`X=9B=9A-(\text{all ones})`$, $`v=\|B\|_F^2=\frac1{81}\sum X_{ij}^2`$, $`P=P_A`$ and

```math
\Psi(A)=1+P(1)-2P(\tfrac12) .
```

**Theorem 2.1.** For every doubly stochastic $`A`$ of order $`9`$ the inequality $`\Psi(A)\ge\varepsilon v`$ holds, with $`\varepsilon`$ depending on the range of $`v`$:

| range of $`v`$ (closed) | file | $`\varepsilon`$ | lines used (section 2.4) |
|---|---|---|---|
| $`0`$ to $`\frac32`$ | `s9_a.json` | $`\frac1{100}`$ | none |
| $`\frac32`$ to $`\frac{13}8`$ | `s9_b.json` | $`\frac1{2000}`$ | 4 |
| $`\frac{13}8`$ to $`\frac74`$ | `s9_c.json` | $`\frac1{500}`$ | 4 |
| $`\frac74`$ to $`\frac94`$ | `s9_d.json` | $`\frac1{200}`$ | 4 |
| $`\frac94`$ to $`3`$ | `s9_e.json` | $`\frac1{50}`$ | 9 |
| $`3`$ to $`8`$ | `s9_f.json` | $`\frac1{10}`$ | 6 |

**Theorem 2.2.** For every doubly stochastic $`A`$ of order $`9`$: $`P''(\frac12)\ge\frac12v`$.

The ranges cover every $`A`$, since $`0\le v=\sum a_{ij}^2-1\le\sum a_{ij}-1=8`$. So $`\Psi(A)\ge\frac v{2000}`$ always, and [Lemma 0.1](part0_intro.md#04-two-inequalities-that-give-all-t) gives Theorem 2 for $`n=9`$ with $`\varepsilon_9=\frac1{2000}`$.

## 2.2 The form of one identity

For a range $`v_a\le v\le v_b`$ the following is a polynomial identity for all real $`9\times9`$ matrices $`X`$ whose row sums and column sums are $`0`$:

```math
\Psi-\varepsilon v=\sum_\rho\rho(v)\cdot\mathrm{Avg}\bigl[(1+X_c)\,S_\rho\bigr]+\sum_jw_j\bigl(P(1)-1-\alpha_j-\beta_jh_j\bigr) .\qquad\text{(ID)}
```

- $`\rho`$ runs over $`1`$, $`v_b-v`$, $`v-v_a`$ and $`(v_b-v)(v-v_a)`$. On the first range $`v_a=0`$, and only $`1`$ and $`v_b-v`$ are used. All four are nonnegative on the range.
- $`\mathrm{Avg}`$ is the mean over the $`81`$ positions of a marked cell $`c`$ and over $`X`$ and its transpose $`X^\top`$. Transposition changes neither $`\Psi`$, $`v`$, $`P(1)`$ nor $`h_j`$, and $`A^\top`$ is doubly stochastic.
- $`1+X_c=9a_c\ge0`$.
- $`S_\rho`$ is a sum of squares (section 2.3).
- $`w_j\ge0`$, and every bracket is nonnegative (section 2.4).

So the right side is nonnegative for every doubly stochastic $`A`$ in the range, which proves Theorem 2.1. The total degree is at most $`9`$. So the functions in the squares have degree at most $`4`$ for $`\rho=1`$, at most $`3`$ for $`v_b-v`$ and $`v-v_a`$, and at most $`2`$ for the product.

## 2.3 The squares

Fix the marked cell $`c`$ and give its row and its column the number $`0`$. The other $`8`$ rows and $`8`$ columns are called free.

**Flags.** A flag of type $`(i,j)`$ is a matrix $`M`$ of nonnegative integers with rows $`0,\dots,p`$ and columns $`0,\dots,q`$, where $`p\ge i`$ and $`q\ge j`$. The rows $`1,\dots,i`$ and the columns $`1,\dots,j`$ are labelled. For an $`i`$-subset $`R`$ of the free rows and a $`j`$-subset $`S`$ of the free columns put

```math
T_M(R,S)=\sum_{r,s}\prod_{a,b}X_{r(a),s(b)}^{M_{ab}} .
```

Here $`r`$ runs over the injective maps of $`1,\dots,p`$ into the free rows that send $`1,\dots,i`$ onto $`R`$, and $`s`$ over the injective maps of $`1,\dots,q`$ into the free columns that send $`1,\dots,j`$ onto $`S`$. $`r(0)`$ and $`s(0)`$ are the row and the column of $`c`$. The degree of $`M`$ is the sum of its entries. The flag $`[[0]]`$ of type $`(0,0)`$ is the constant $`1`$.

**Projection.** $`\Pi_i`$ is the orthogonal projection of the functions on the $`i`$-subsets of an $`8`$-set onto the functions $`g`$ with $`\sum_{R\supseteq Q}g(R)=0`$ for every $`(i-1)`$-subset $`Q`$, and $`\Pi_0`$ is the identity. Put $`F_M=(\Pi_i\otimes\Pi_j)T_M`$.

**Gram matrices.** A block has a type $`(i,j)`$, basis functions $`f_a`$, which are rational combinations of the $`F_M`$, positive rational numbers $`d_a`$, and a symmetric rational matrix $`Q`$. It contributes

```math
\sum_{R,S}\sum_{a,e}Q_{ae}\,\frac{f_a(R,S)f_e(R,S)}{d_ad_e}
```

to $`S_\rho`$. This is nonnegative because $`Q`$ is positive definite, which is checked by exact elimination. The types are $`(0,0)`$, $`(0,1)`$, $`(1,1)`$, $`(2,2)`$, $`(3,3)`$ and $`(4,4)`$. The block sizes are $`24,29,49,29,9,1`$ for $`\rho=1`$ (first range $`23`$ instead of $`24`$), $`14,15,22,9,1`$ for $`v_b-v`$ and $`v-v_a`$ (first range $`13,15,22,9,1`$), and $`6,5,6,1`$ for the product. The projections are needed for the identity and not for the sign.

## 2.4 The lines

Put $`f(a)=(1-a)\log(1-a)`$, $`f(1)=0`$, $`H=H(A)=\sum f(a_{ij})-81f(\frac19)`$ and $`d_m=m!/m^m`$. [Proposition 0.3](part0_intro.md#05-a-lower-bound-for-the-permanent-of-a) for $`n=9`$ reads

```math
P(1)\ \ge\ R_ke^{kH/9},\qquad R_k=\frac{d_{9-k}}{d_9}\Bigl(\frac89\Bigr)^{8k}\qquad(0\le k\le9).
```

**Lines.** For $`Z \gt 0`$ and $`y=\frac{kH}9-\log\frac Z{R_k}`$ the inequality $`e^y\ge1+y`$ gives $`R_ke^{kH/9}\ge Z(1+\frac{kH}9-\log\frac Z{R_k})`$. So with $`\beta=\frac{Zk}9`$ and every $`\alpha`$ with $`\frac Z{R_k}\le\exp(1-\frac{\alpha+1}Z)`$

```math
P(1)-1\ \ge\ \alpha+\beta H(A) .
```

**Minorants.** Let $`h(X)=\sum_{\text{cells}}(c_0X^2+c_1X^3+c_2X^4)`$, where $`c_0X^2+c_1X^3+c_2X^4\le f(a)-f(\frac19)-f'(\frac19)\frac X9`$ for $`-1\le X\le8`$ and $`a=\frac{1+X}9`$. The linear terms sum to $`0`$, so $`h\le H(A)`$, and $`P(1)-1-\alpha-\beta h\ge0`$.

The condition on $`c_0,c_1,c_2`$ is proved as follows. With $`s=\frac X8`$ the right side is $`\frac89s^2\,\mathcal G(s)`$, where

```math
\mathcal G(s)=\sum_{m\ge0}\frac{s^m}{(m+1)(m+2)},\qquad-\tfrac18\le s\le1 .
```

So we need $`\mathcal G(s)\ge72(c_0+8c_1s+64c_2s^2)`$. A partial sum of $`\mathcal G`$ that ends at an odd power is a lower bound on $`[-\frac18,1]`$, since for $`s \lt 0`$ the terms can be paired. The remaining polynomial is positive on $`[-\frac18,1]`$ by its Bernstein coefficients on subintervals. The minorants are

- $`m_1`$: $`(\frac{43339}{6250000},\ \frac{23}{80000},\ \frac{2457}{100000000})`$,
- $`m_2`$: $`(\frac{346201}{50000000},\ \frac{14059}{50000000},\ \frac{89}{3125000})`$,
- $`m_3`$: $`(\frac{690019}{100000000},\ \frac{26423}{100000000},\ \frac{221}{6250000})`$.

| range | $`k`$ | $`Z`$ | $`\alpha`$ | minorants |
|---|---|---|---|---|
| $`\frac32`$ to $`\frac{13}8`$ | 6 | 14974/9687 | −20630121/50000000 | $`m_1,m_2`$ |
| | 6 | 4250/2713 | −42560513/100000000 | $`m_1,m_2`$ |
| $`\frac{13}8`$ to $`\frac74`$ | 6 | 6983/4428 | −43227643/100000000 | $`m_1,m_2`$ |
| | 6 | 15116/9333 | −46012359/100000000 | $`m_1,m_2`$ |
| $`\frac74`$ to $`\frac94`$ | 6 | 10439/6234 | −49764197/100000000 | $`m_1,m_2`$ |
| | 6 | 16829/9851 | −13041519/25000000 | $`m_1,m_2`$ |
| $`\frac94`$ to $`3`$ | 7 | 5097/2543 | −25556757/25000000 | $`m_1,m_2,m_3`$ |
| | 7 | 11168/5155 | −3726789/3125000 | $`m_1,m_2,m_3`$ |
| | 7 | 23227/9919 | −139027811/100000000 | $`m_1,m_2,m_3`$ |
| $`3`$ to $`8`$ | 7 | 971/369 | −3491147/2000000 | $`m_2,m_3`$ |
| | 7 | 28030/9479 | −5457063/2500000 | $`m_2,m_3`$ |
| | 7 | 20395/5053 | −387019811/100000000 | $`m_2,m_3`$ |

For $`v\le\frac32`$ no line is used. There the proof uses no cited theorem.

## 2.5 The curvature

Theorem 2.2 has the same form with the single multiplier $`\rho=1`$ and without lines:

```math
P''(\tfrac12)-\tfrac12v=\mathrm{Avg}\bigl[(1+X_c)\,S\bigr] .
```

Its numbers are in `s9_curvature.json`.

## 2.6 The two sides as polynomials

With $`\sigma_k(X)`$ the sum of all $`k\times k`$ subpermanents of $`X`$ and $`c_k=\frac{(9-k)!}{9!}\sigma_k(X)`$

```math
P(t)=1+\sum_{k=2}^9c_kt^k,\qquad\Psi=\sum_{k=2}^9(1-2^{1-k})c_k,\qquad P''(\tfrac12)=\sum_{k=2}^9k(k-1)2^{2-k}c_k .
```

**Comparing coefficients.** For a matrix $`g`$ of nonnegative integers let $`I(g)`$ be the sum of $`\prod X^g`$ over all injective placements of its rows and columns, averaged over $`X`$ and $`X^\top`$. It does not change if rows or columns of $`g`$ are permuted or $`g`$ is transposed. If a line of $`g`$ has sum $`1`$, the zero line sums of $`X`$ remove it. What remains are $`394`$ matrices $`g`$ with $`2`$ to $`9`$ edges, and the constant. Both sides of (ID) are rational combinations of these $`I(g)`$. The program compares every coefficient as a fraction. Equal coefficients are enough for the identity. It is not needed that the functions $`I(g)`$ are linearly independent.

## 2.7 The checks

1. [check_exact.py](programs/order9/check_exact.py) compares all coefficients of the seven identities as fractions. All differences are $`0`$. If $`\varepsilon`$ is changed by $`10^{-9}`$, the difference is noticed.
2. A second reader wrote independent programs from the written proof alone. They evaluated both sides at random matrices modulo random primes, checked that all $`Q`$ are positive definite by exact elimination, and checked every line and every minorant with fractions. These programs are not part of this repository.

[How to repeat them](VERIFY.md).

**Format of the files.** All numbers are strings `"p/q"`. The fields `n`, `va`, `vb`, `eps` give the range and $`\varepsilon`$. `regions` gives $`\rho`$ as a list of pairs of exponents and coefficients, where the list $`[k_1,k_2,\dots]`$ stands for the product of the power sums $`\sum X_{ij}^{k_1},\sum X_{ij}^{k_2},\dots`$. `lines` gives $`k`$, $`Z`$, $`\alpha`$ (`al`), $`\beta`$ (`be`) and $`(c_0,c_1,c_2)`$ (`c`). `blocks` gives `region`, $`i`$, $`j`$, `basis` and `d`. `Q` lists the entries `[block, a, e, value]` with $`a\le e`$. A block with the region `L0`, `L1`, … is the weight $`w=Q/d^2`$ of the line with that number. In `s9_curvature.json` the field `flags` stands in place of `basis`, and every basis function is one flag.
