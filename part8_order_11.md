# Part 8. Order 11

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

This part proves Theorem 2 for $`n=11`$: the inequality (LW) holds for every doubly stochastic matrix of order $`11`$ and all $`0\le t\le\frac12`$. The matrices are divided into three groups.

- **Far from $`J`$:** $`H(A)\ge1.651`$. This is Theorem 3, proved in [part 4](part4_far_from_J.md).
- **Near $`J`$:** $`v(A)\le.43`$. This is [Proposition 5.10](part5_near_J.md#56-order-11) in part 5.
- **In between:** new certificates of degree $`11`$, in the form of [part 3](part3_order_10.md). Their numbers are in the folder [certificates](programs/order11/certificates).

## 8.1 Statement

Let $`n=11`$, $`B=A-J`$, $`X=11B`$ and $`v=\|B\|_F^2=\frac1{121}\sum X_{ij}^2`$. With $`\sigma_k(X)`$ the sum of all $`k\times k`$ subpermanents of $`X`$

```math
P(t)=1+\sum_{k=2}^{11}c_kt^k,\qquad c_k=\frac{(11-k)!}{11!}\sigma_k(X) .
```

**Theorem 8.1 (curvature).** For every doubly stochastic $`A`$ of order $`11`$ with $`v\le3.302`$: $`P''(\frac12)\ge.2627\,v`$.

**Theorem 8.2 (half).** For every doubly stochastic $`A`$ of order $`11`$ with $`.43\le v\le3.302`$: $`\Psi(A)=1+P(1)-2P(\frac12)\ge.0013\,v`$.

**Theorem 8.3 (order 11).** For every doubly stochastic $`A`$ of order $`11`$ and all $`0\le t\le\frac12`$

```math
\mathrm{per}\,\bigl((1-t)J+tA\bigr)\ \le\ (1-t)\mathrm{per}\,J+t\mathrm{per}\,A .
```

*Proof of Theorem 8.3.* If $`H(A)\ge1.651`$, this is [Theorem 3](part0_intro.md#02-results) with $`H_1(11)=1.651`$. Let $`H(A) \lt 1.651`$. By Lemma 0.2 $`v(A)\le2H(A) \lt 3.302`$.

For $`0 \lt s\le1`$ the matrix $`A_s=J+s(A-J)`$ is doubly stochastic, $`P_{A_s}(t)=P_A(st)`$ and $`v(A_s)=s^2v(A) \lt 3.302`$. Theorem 8.1 for $`A_s`$ gives $`P_A''(\frac s2)\ge.2627\,v(A)\ge0`$. So $`P_A`$ is convex on $`[0,\frac12]`$. At $`t=\frac12`$ Theorem 8.2 gives $`\Psi(A)\ge0`$ for $`v(A)\ge.43`$, and Proposition 5.10 gives it for $`v(A)\le.43`$. From here the proof is that of [Lemma 0.1](part0_intro.md#04-two-inequalities-that-give-all-t): the function $`g(t)=1-t+tP_A(1)-P_A(t)`$ is concave on $`[0,\frac12]`$ with $`g(0)=0`$ and $`2g(\frac12)=\Psi(A)\ge0`$, so $`g\ge0`$. ∎

**The size of the difference.** For $`H(A) \lt 1.651`$ the same proof gives more. There $`\Psi(A)\ge\frac{v(A)}{1000}`$, so the right side exceeds the left side by at least $`\frac t{1000}\mathrm{per}\,J\ v(A)`$, and for $`0 \lt t\le\frac12`$ equality holds only at $`A=J`$. For $`H(A)\ge1.651`$ part 4 proves the inequality without such a lower bound. So the table of $`\varepsilon_n`$ in Theorem 2 has no entry for order $`11`$.

## 8.2 The form of one certificate

Let $`v_a\le v\le v_b`$ be the range. As in [section 3.2](part3_order_10.md#32-the-form-of-one-certificate) the target is $`\sum_kw_kc_k`$ with $`w_k=1-2^{1-k}`$ for $`\Psi`$ and $`w_k=k(k-1)2^{2-k}`$ for $`P''(\frac12)`$. For all real $`11\times11`$ matrices $`X`$ with zero line sums

```math
\text{target}=\sum_{\text{blocks}}\rho(v)\,\mathrm{Avg}[\mu S]+\sum_{\text{lines}}w\bigl(P(1)-1-\alpha-\beta h(X)\bigr)+e\,v+r(X) .\qquad\text{(ID)}
```

Here $`\rho`$, $`\mathrm{Avg}`$, $`e`$ and $`r`$ are as in part 3. For $`v_a=0`$ only $`\rho=1`$ and $`\rho=v_b-v`$ are used. There are four kinds of multipliers $`\mu`$, all nonnegative for a doubly stochastic $`A`$.

| Kind | Marked cells | $`\mu`$ | in terms of $`A`$ |
|---|---|---|---|
| **d** | one cell $`c`$ | $`1+X_c`$ | $`11a_c`$ |
| **e** | one cell $`c`$ | $`10-X_c`$ | $`11(1-a_c)`$ |
| **P** | two cells $`c,d`$ in different rows and different columns | $`(1+X_c)(1+X_d)(2+X_c+X_d)`$ | $`11^3a_ca_d(a_c+a_d)`$ |
| **M** | the same | $`(1+X_c)(1+X_d)(20-X_c-X_d)`$ | $`11^3a_ca_d(2-a_c-a_d)`$ |

So for a doubly stochastic $`A`$ in the range the target is at least $`e\,v-|r(X)|`$. A square of polynomials of degree $`m`$ has degree $`2m`$, the multipliers have degree $`1`$ or $`3`$, and $`\rho`$ has degree $`0`$, $`2`$ or $`4`$. The total degree is at most $`11`$.

**What is new against order 10.**

- The degree is $`11`$. As it is odd, we use multipliers of odd degree, the four kinds above.
- The range ends at $`v=3.302`$, not at $`v=n-1`$. The matrices beyond it are far from $`J`$, and Theorem 3 covers them.
- For $`\Psi`$ the certificates start at $`v=.43`$. Below that the proof uses Proposition 5.10.
- The symmetry under transposition is used for one marked cell too, and the types go up to $`(5,5)`$.

## 8.3 The squares

Flags, types, the functions $`T_f`$, the projections $`\Pi_i`$ and the form of $`S`$ are those of [section 3.3](part3_order_10.md#33-the-squares), with $`N=10`$ free rows and columns for the kinds d and e and $`N=9`$ for P and M.

The group $`\Gamma`$ is $`\lbrace1,\text{transpose}\rbrace`$ for one marked cell and $`i=j`$, and $`\lbrace1\rbrace`$ for one marked cell and $`i\ne j`$. For two marked cells it is $`\lbrace1,\text{swap},\text{transpose},\text{both}\rbrace`$ for $`i=j`$ and $`\lbrace1,\text{swap}\rbrace`$ for $`i\ne j`$. All multipliers are symmetric under $`\Gamma`$. For a character $`\chi`$ with values $`\pm1`$ put $`\hat f=\sum_{g\in\Gamma}\chi(g)\,gf`$. Then

```math
S=\frac1{|\Gamma|}\sum_{z}\sum_{R,S'}\Bigl[(\Pi_i\otimes\Pi_j)\sum_az_a10^{-18}\hat f_a(R,S')\Bigr]^2\ \ge\ 0 ,
```

where $`z`$ runs over the columns of the integer matrix $`Z`$. This is a sum of squares by its form. No definiteness has to be checked.

## 8.4 Graph sums and the remainder

The graph sums $`I(g)`$ and their reduction to line sums at least $`2`$ are those of [section 3.4](part3_order_10.md#34-graph-sums-and-the-remainder). Up to permutations of the rows, permutations of the columns and transposition there are $`3132`$ graphs with $`2`$ to $`11`$ edges and all line sums at least $`2`$. One of them is $`h=[[2]]`$ with $`I(h)=121v`$. The matrices $`Z`$ were found in floating point and rounded to $`18`$ decimals. (ID) then defines $`e`$ and $`r`$, and their coefficients are computed as fractions. Nothing about the way $`Z`$ was found has to be trusted.

**Lemma 8.4.** Any two graphs with at most $`11`$ edges that are not isomorphic (rows to rows, columns to columns) have different names.

*Proof with a computer.* This is Lemma 3.3 one level further, by the same proof ([names_11.py](programs/order11/names_11.py)). For $`11`$ edges there are $`119369`$ names and, by Burnside's formula, $`119369`$ classes. All $`167885`$ names for $`1`$ to $`11`$ edges are different. ∎

[Lemma 3.4](part3_order_10.md#34-graph-sums-and-the-remainder) holds for every order. For $`n=11`$ and $`v\le v_b`$ it gives $`|r(X)|\le Rv`$ with

```math
R=\sum_g|r_g|\,11^E\,v_b^{\kappa-1}\Bigl(\frac{20}{11}\Bigr)^{V-2\kappa}+\frac{|r_0|}{v_a} .
```

The last term occurs only for $`v_a \gt 0`$. For $`v_a=0`$ no square contains a constant, and $`r_0=0`$. The certified number is $`\varepsilon=e-R`$.

## 8.5 The lines

As in [section 3.5](part3_order_10.md#35-the-lines), with $`H=H(A)`$. [Proposition 0.3](part0_intro.md#05-a-lower-bound-for-the-permanent-of-a) for $`n=11`$ reads $`P(1)\ge R_ke^{kH/11}`$ with $`R_k=\frac{d_{11-k}}{d_{11}}(\frac{10}{11})^{10k}`$. For $`Z \gt 0`$, $`\beta=\frac{Zk}{11}`$ and $`\frac Z{R_k}\le\exp(1-\frac{\alpha+1}Z)`$ this gives $`P(1)-1\ge\alpha+\beta H(A)`$. The minorants $`h(X)=\sum_{\text{cells}}(c_0X^2+c_1X^3+c_2X^4)\le H(A)`$ have the coefficients

- $`m_1`$: $`(\frac{454229}{100000000},\ \frac{7561}{50000000},\ \frac{471}{50000000})`$,
- $`m_2`$: $`(\frac{7091}{1562500},\ \frac{14871}{100000000},\ \frac{219}{20000000})`$.

With $`s=\frac X{10}\in[-\frac1{10},1]`$ the condition is $`\mathcal G(s)\ge110(c_0+10c_1s+100c_2s^2)`$ for the series $`\mathcal G`$ of [part 2](part2_order_9.md#24-the-lines). It is proved by a partial sum up to an odd power and Bernstein coefficients. Each line is used with both minorants.

| range | $`k`$ | $`Z`$ | $`\alpha`$ |
|---|---|---|---|
| $`\frac32`$ to $`2`$ | 7 | 14655/9436 | −9645543/25000000 |
| | 8 | 15212/9309 | −58404281/100000000 |
| | 8 | 17152/9939 | −32742731/50000000 |
| $`2`$ to $`3.302`$ | 8 | 12546/7165 | −6752669/10000000 |
| | 8 | 11837/6378 | −19094829/25000000 |
| | 8 | 18081/9059 | −89113189/100000000 |
| | 8 | 14468/6643 | −107127777/100000000 |
| | 8 | 11055/4618 | −16308467/12500000 |

## 8.6 The certificates

| statement | range of $`v`$ | file | $`e`$ | $`R`$ | certified $`\varepsilon=e-R`$ | lines |
|---|---|---|---|---|---|---|
| $`P''(\frac12)\ge\varepsilon v`$ | 0 to 3.302 | `z11c_curv.json` | 0.910584245 | 0.647835 | **0.26274** | 0 |
| $`\Psi\ge\varepsilon v`$ | .43 to $`\frac32`$ | `z11c_half_a.json` | 0.180926012 | 0.000176 | **0.18074** | 0 |
| | $`\frac32`$ to 2 | `z11c_half_b.json` | 0.002854644 | 0.001508 | **0.00134** | 6 |
| | 2 to 3.302 | `z11c_half_c.json` | 0.026364991 | 0.000265 | **0.02609** | 10 |

The ranges join without a gap, which proves Theorems 8.1 and 8.2.

**The range from $`\frac32`$ to $`2`$.** Here the bound $`R`$ uses up more than half of $`e`$. It is still an exact upper bound for the whole remainder, computed with fractions, so $`e-R=.00134`$ is a proved number and not a question of rounding.

For $`.43\le v\le\frac32`$, and for the curvature on the whole range, the certificates use no cited theorem. The two upper ranges use Proposition 0.3 and with it the theorems T1 to T3.

## 8.7 The checks

1. [check_exact.py](programs/order11/check_exact.py) computes both sides of (ID) from the integers $`Z`$ with whole numbers and fractions, and finds $`e`$, $`r`$ and $`\varepsilon`$ again. It also checks the degrees, the lines and the minorants. All coefficients agree with those of an earlier program, which works with large tables.
2. [names_11.py](programs/order11/names_11.py) proves Lemma 8.4.
3. A second reader, who had not written the proof, derived the steps again and wrote an independent program from the written definitions, without graphs or names. It evaluated both sides of (ID) at two full random $`11\times11`$ matrices modulo two random primes. For all four files the two sides were equal both times. If (ID) were false modulo such a prime $`p`$, one random point would hide it with probability at most $`\frac{11}p \lt 2.1\cdot10^{-8}`$. In $`60`$ control runs one number was changed, for example one integer in $`Z`$ by $`1`$ or the end of a range by $`\frac1{1000}`$. All $`60`$ changes were noticed. This program is not part of this repository.
4. The two programs of [part 4](part4_far_from_J.md#49-the-checks) give $`1.6503`$ and $`1.651`$ for $`H_1(11)`$, and a reader's own program gave $`1.6501`$. These are floating point sums with a safety margin. The proofs of Theorem 3 and of Proposition 5.10 were read separately, before this part.

The readers are AI agents. [How to repeat the checks](VERIFY.md#order-11).

**Format of the files.** As in [section 3.7](part3_order_10.md#37-the-checks). The kinds are `d`, `e`, `P` and `M`. The list of flags may be different for every $`\rho`$, so `flags` gives one list for each of them.
