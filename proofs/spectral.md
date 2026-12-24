# A small largest singular value

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

Let $`A`$ be doubly stochastic of order $`n`$, $`B=A-J`$, $`v=\|B\|_F^2`$, let $`s`$ be the largest singular value of $`B`$ and $`D=\sqrt n\,s`$.

**Theorem.** (LW) holds for $`A`$ and all $`0\le t\le\frac12`$ if one of these two conditions is satisfied. The entries may be $`0`$.

| $`n`$ | $`D`$ at most, for $`v\le V`$ | $`V`$ | $`D`$ at most, for every $`v`$ |
|---|---|---|---|
| 12 | 1.24 | .60 | .93 |
| 13 to 15 | 1.24 | .70 | .97 |
| 16 to 19 | 1.29 | .70 | 1.02 |
| 20 to 29 | 1.34 | .70 | 1.07 |
| 30 to 39 | 1.44 | .70 | 1.16 |
| 40 to 59 | 1.51 | .70 | 1.21 |
| 60 to 99 | 1.60 | .70 | 1.29 |
| 100 to 149 | 1.69 | .70 | 1.38 |
| 150 and up | 1.70 | .70 | 1.40 |

*Example.* Let $`A`$ be the circulant matrix of order $`12`$ with zeros at the offsets $`0,1,3,7`$ and the entries $`\frac18`$ elsewhere. All its rows are different, $`v=\frac12`$ and $`s=\frac14`$. The nonzero differences of the four offsets cover every nonzero residue modulo $`12`$ once and the residue $`6`$ twice. So at a twelfth root of unity $`\omega\ne1`$ the sum of the four powers has the squared modulus $`3+\omega^6\le4`$. Divide the modulus by $`8`$. Hence $`D=\frac{\sqrt{12}}4\lt .93`$, and all doubly stochastic matrices close to $`A`$ are covered too.

The proof does not use the entropy bounds. It estimates the terms of the expansion

$`P_A(t)=\mathrm{per}(J+tB)/\mathrm{per}\,J=\sum_k t^k\gamma_k(B)`$ with the largest singular value.

## 1. A bound for each term

Write $`a_k=n^k/(n)_k`$ with a falling factorial. For $`g_k=\gamma_k(I-J)`$ one has

```math
|\gamma_k(B)|\le g_k\frac{\sum s_i^k}{n-1}\le g_k\frac{v s^{k-2}}{n-1}\qquad(k\ge2).
```

To see this, let W be the following tensor. On the zero-sum subspace let $`W`$ be the symmetric tensor of the elementary symmetric polynomial $`e_k`$. The coefficient is $`a_k k!\langle W,B^{\otimes k}W\rangle`$ by expanding the subpermanents, since projection of the input and output to that subspace leaves B unchanged. Insert the SVD of B. For each ordered tuple of indices use $`2|xy|\le x^2+y^2`$ on the two tensor coordinates in the two bases. Bound the product of k singular values by the mean of their k-th powers. In either basis the sum of squared coordinates with one index fixed is $`\|W\|^2/(n-1)`$. Indeed the corresponding one-index contraction commutes with every coordinate permutation and is scalar on the zero-sum subspace, and its trace is $`\|W\|^2`$. Finally $`a_k k!\|W\|^2=g_k`$.

By expanding on the diagonal, $`P_I(t)=\sum_{k=0}^n(nt)^k(1-t)^{n-k}/k!`$. Differentiate and compare coefficients in $`(1-t)^2P_I'=ntP_I-n^{n+1}t^n/n!`$ to get

```math
g_0=1,\quad g_1=0,\qquad
(k+1)g_{k+1}=2k g_k+(n+1-k)g_{k-1}\quad(1\le k \lt n).
```

Hence $`h_k=g_k s^{k-2}/(n-1)`$ for $`k\ge2`$ satisfies $`h_1=0`$ by convention, $`h_2=a_2/2`$ and

```math
(k+1)h_{k+1}=2ks h_k+(n+1-k)s^2h_{k-1}\quad(2\le k \lt n).
```

Use the upper value of D. Starting at $`n\ge N`$ one can also majorize these three inputs by $`a_2(N)/2`$, $`s\le D/\sqrt N`$, $`(n+1-k)s^2\le D^2`$. Beyond index 50 in this latter calculation use $`h_{k+1}\le a h_k+b h_{k-1}`$ with $`a=2D/\sqrt N`$, $`b=D^2/51`$. Then $`\sum_{k \gt 50}h_k\le[(a+b)h_{50}+b h_{49}]/(1-a-b)`$ when $`a+b \lt 1`$.

## 2. Low and moderate v

It is enough to bound $`\sum_{k\ge2}(1-t^{k-1})\gamma_k(B)`$ below by zero after division by t. For $`n\ge13`$ and $`v\le.70`$ the terms through order eight give at least $`.222v`$ by [Proposition 5.4](../part5_near_J.md#52-the-degrees-2-to-8). For the order $`13`$ and $`v`$ between $`.50`$ and $`.70`$ this uses seven more files of the same kind, which give $`.2223v`$. For the order $`12`$ and $`v\le.60`$ use $`.2206v`$. Subtract $`v\sum_{k\ge9}h_k`$. The first column of thresholds makes the difference nonnegative.

## 3. Large v, without using the order-eight certificates

Fix a lower bound $`v\ge V`$ from the table. Use the formulas of the [orders two, three and four](enough.md#2-the-orders-two-three-and-four). Since $`\sum a_{ij}^3\ge(\sum a_{ij}^2)^2/n`$ by Cauchy, $`\sum b_{ij}^3\ge v(v-1)/n`$. Consequently the combined terms of degrees two and three divided by v are at least

```math
(1-t)a_2/2+(1-t^2)(2a_3/3)(V-1)/n
\ \ge\ a_2/4+a_3(V-1)/(2n).
```

The lower polynomial is decreasing on the required interval, as $`n\ge12`$ and $`0\le V\le1`$.

Let $`M`$ be the larger of the sums of squared row energies and squared column energies of B, where a line's energy is its squared norm. Then $`\mathrm{tr}[(B^\top B)^2]\ge M`$, $`\sum b_{ij}^4\ge M/n`$ and $`M\le v(1-1/n)s^2`$ by centering. Therefore

```math
\gamma_4/(a_4v)\ge V/8-(5/4-3/(2n))(1-1/n)s^2=:w.
```

Use $`a_4\min(w,7w/8)`$ for the weighted term divided by v. Subtract $`\sum_{k\ge5}h_k`$ for the rest. In a uniform range $`n\ge N`$ use $`a_2\ge1`$, $`a_3/n\le a_3(N)/N`$, $`w\ge V/8-5D^2/(4N)`$ and $`1\le a_4\le a_4(N)`$ according to sign.

The program [spectral.py](../programs/classes/spectral.py) checks both tests with fractions. All individual orders before the last range are checked separately. For the last range the majorant covers every larger $`n`$. ∎
