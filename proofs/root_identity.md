# A directional identity for real stable polynomials

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

Let $`p`$ be a homogeneous real stable polynomial of degree $`m\ge3`$ in $`m`$ variables with nonnegative coefficients and $`p(\mathbf1)=1`$. Write

```math
H(y)=-D_y^2\log p(\mathbf1).
```

Let $`e_l`$ be a coordinate unit vector. The real-rooted expansion of $`p(\mathbf1+t y)`$ shows that $`H`$ is a positive semidefinite quadratic form. For coordinate $`j`$ write $`p(\mathbf1+z e_j)=\prod_i(1+z a_i)`$, padded to $`m`$ factors. Assume $`a_i\le\alpha \lt 1`$ for all $`i`$.

**Proposition.** For fixed $`j,y`$ put $`H_j(z)=-D_y^2\log p(\mathbf1+z e_j)`$. Then

```math
H_j(z)=\sum_{a,b}\frac{w_{ab}}{(1+za)(1+zb)},\qquad
w_{ab}\ge0, \qquad a,b\in\lbrace a_1,\ldots,a_m\rbrace .\qquad\text{(2)}
```

The weights depend on $`j,y`$. In particular $`B_j(y):=-H_j'(0)/2`$ is a positive semidefinite quadratic form, $`\sum_j B_j(y)=H(y)`$ by homogeneity, and

```math
H_j(-1)\ge H(y)+2B_j(y),\qquad -H_j'(-1)\le 2 B_j(y)/(1-\alpha)^3.
```

These last two comparisons follow term by term.

*Proof.* The proof uses only real-rootedness. Let $`\lambda_i(u)`$ be the decreasingly ordered roots in $`t`$ of $`p(t\mathbf1-e_j-u y)`$. For every real $`u`$ these roots are real, by stability and real coefficients. At $`u=0`$ they are the $`a_i`$. The sum of the $`h`$ largest roots is convex in $`u`$ for every $`h`$. An elementary argument follows.

Form the monic polynomial with roots all sums of $`h`$ distinct indexed roots. Its coefficients are symmetric polynomials in the original roots. The coefficient at distance $`r`$ from the leading term has degree at most $`r`$ in $`u`$, by homogeneity of the original polynomial. All its roots are real. For any such monic polynomial of degree $`N`$ the largest root is convex. Otherwise a generic affine line could be chosen above all roots at two endpoints and below the largest root somewhere between. At infinity the multiset of roots divided by $`u`$ tends on both sides to the roots of the same top homogeneous part with $`u=1`$. Choose the line slope different from these finitely many slopes. The number of roots above the line at negative infinity plus the number at positive infinity is then $`N`$. To get to zero at both endpoints takes at least $`N`$ crossings outside the interval. Two further crossings inside are impossible since substitution of the line gives degree at most $`N`$. To count crossings rigorously, factor the polynomial into distinct monic irreducible factors over the reals with multiplicities. Outside the finitely many parameter values of vanishing discriminant of the square-free part, distinct branches are simple. A generic intercept avoids all those exceptional crossings, and a branch of multiplicity $`r`$ uses at least $`r`$ zeros of the substituted polynomial. This proves convexity.

At parameters where the distinct branches of the original polynomial are simple after removal of repeated factors, derivatives exist and equal branches can be grouped. Put $`A_i=\lambda_i(u)`$ in decreasing order, $`b_i=\lambda_i'(u)`$, $`c_i=\lambda_i''(u)`$. The partial sums $`C_h=\sum_{i\le h}c_i`$ are nonnegative by the convexity just proved and $`C_m=0`$ since the trace is affine. For $`z\ne0`$, differentiate twice in $`t`$ at zero in

```math
p(\mathbf1+z(e_j+u y)+t y)=\prod_i(1+z\lambda_i(u+t/z)).
```

The negative logarithmic second derivative is

```math
\sum_i\frac{b_i^2}{(1+z A_i)^2}
-\frac1z\sum_i\frac{c_i}{1+z A_i}
=
\sum_i\frac{b_i^2}{(1+z A_i)^2}
+\sum_{h \lt m}\frac{C_h(A_h-A_{h+1})}{(1+z A_h)(1+z A_{h+1})}.
```

All numerators are nonnegative and their sum is $`H(y)`$ by evaluation at $`z=0`$ by continuity. Along regular $`u\to0`$ take a converging subsequence of these finitely many bounded numerators. This proves (2), including coincident roots. For $`-1\le z\le0`$ no denominator vanishes since $`\alpha \lt 1`$. ∎

The same proof works for a nonnegative vector in place of the coordinate vector $`e_j`$, and for a polynomial whose degree is different from the number of its variables.
