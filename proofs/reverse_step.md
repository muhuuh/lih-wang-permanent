# One step of the entropy score, read backwards

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

The [entropy score](score.md) $`G`$ is computed column by column. This page gives an exact formula for one step and a lower bound for it.

## A step on test matrices

Write $`F(B,W)=\log(\mathrm{per}\,W/d_n)-\sum b_{ij}\log(w_{ij}/b_{ij})`$ for doubly stochastic B and positive weights W. Column scaling W leaves F unchanged. $`F(B,B)=\log P(B)`$, and $`\inf_W F(B,W)=G(B)`$ by step 2 of [Proposition 2](score.md).

Start with a child B in which the last $`m-1`$ columns are equal, and W with the same symmetry. The column immediately preceding these is j. The earlier columns form S. Put $`u=1/m,\ \alpha=1-u`$. For the last m columns of B write $`r_i`$ for their sum in row i and $`p_i=b_{ij}/r_i`$. First take B positive. Write $`w_i`$ for the common entry in row i in the last $`m-1`$ columns of W.

Replace column j of W temporarily by w, and take the product-weighted permutation law. The restriction to S is a law $`\rho`$ on injections M proportional to

```math
\prod_{c\in S} W_{M(c),c}\prod_{i\in U} w_i
```

where U consists of m unused rows. Let X be its indicator vector, $`s=E_\rho X`$, $`K=\mathrm{Cov}_\rho X`$, and $`f(z)=E_\rho\prod_{i\in U}z_i`$. Scale the original column j of W to $`m w_i t_i`$, where t is the vector proportional to $`W_{ij}/w_i`$ satisfying $`s^\top t=1`$. Put $`y=\alpha\mathbf1+t`$ and $`q_i=t_i/y_i`$.

The parent $`\bar B`$ averages the last m columns, and $`\bar W`$ averages the last m columns **after scaling j**, giving $`w_i y_i`$. Then

```math
F(B,W)-F(\bar B,\bar W)
=-\log f(y)+\sum_i r_i D_{\rm Ber}(p_i\Vert q_i).\qquad\text{(R)}
```

Indeed relative to the temporary matrix the child permanent ratio is $`E_\rho\sum_{i\in U} t_i=1`$ by symmetry of assignments, and the parent ratio is $`f(y)`$. The log weight term splits row by row by the relative entropy chain rule. The conditional shares of column j are precisely p and q. The other shares are equal within each row on both sides.

## Both terms are nonnegative, with an explicit variance bound

The generating polynomial f is real stable by extracting the variables in S to degree one from the product of row forms with free term $`w_i z_i`$. Hence
$`f(\mathbf1+z t)=\prod_{\ell=1}^m(1+z\lambda_\ell)`$
with nonnegative parameters of sum one. For example, reality follows by stability and conjugation, and no positive zero is possible. By homogeneity $`f(y)=\prod_\ell(\alpha+\lambda_\ell)\le1`$.

Write $`b=t-u\mathbf1`$ and

```math
Q=b^\top(\mathrm{diag}\,s-K)b=\sum_\ell(\lambda_\ell-u)^2.
```

The equality follows by twice differentiating $`-\log f(\mathbf1+zb)`$ at zero, using either the subset expansion or the factorization. Define $`z_*=\min(\max_i b_i,\sqrt{\alpha Q})`$ and $`L(z)=(z-\log(1+z))/z^2`$ with $`L(0)=1/2`$. Then

```math
-\log f(y)\ \ge L(z_*)Q.\qquad\text{(Q)}
```

Indeed $`\max(\lambda_\ell-u)\le\sqrt{\alpha Q}`$ by the zero sum and Cauchy. Also $`\lambda_\ell\le\max t_i`$ since $`f(\mathbf1-z t) \gt 0`$ for $`0\le z \lt 1/\max t_i`$. Finally $`L(x)=\int_0^1 v/(1+vx)\,dv`$ decreases for $`x \gt -1`$. Apply this to each centered parameter and sum.

## Two uses

1. **Permanent.** Start at $`B=W=A`$. Iterate (R) backward, increasing m from 2 to n. End with $`\bar B=J`$ and identical columns in $`\bar W`$, so F ends at zero. Thus $`\log P(A)`$ is the sum of the two nonnegative terms in (R), for every order. Dropping steps or replacing the first term by (Q) is valid. Only weights and moments of the displayed law are required for the lower bound.
2. **Entropy.** Start one step with W realizing $`G(B)`$, with identical last columns by symmetry of the maximum entropy law and symmetrization of the log multipliers. Now the increment $`G(B)-G(\bar B)`$ equals the right side of (R) **plus** $`F(\bar B,\bar W)-G(\bar B)\ge0`$. This last term is precisely the relative entropy from the maximizing parent law to the product law of $`\bar W`$, by expanding the log density. In this application $`b_{ij}=s_i t_i`$ by the child law. The unused law here is obtained by replacing column j in the **child weights**. In general it is neither the maximum entropy parent law nor the law of the unscaled original matrix.

**Zeros.** Interpret (R) and (Q) by taking $`A_\epsilon=(1-\epsilon)A+\epsilon J`$ before every step. The summed lower bound passes to the limit superior by continuity of log permanent. At fixed order with $`W=A_\epsilon`$ the intermediate weights, marginals and moments are rational functions of $`\epsilon`$. In particular the bounded Q and bounded $`z_*`$ have limits (the minimum with the square root is bounded). For each Bernoulli term the arguments and complementary arguments are positive rational functions in $`(0,1)`$, so their logarithms grow at most logarithmically and the weighted terms have limits, finite by the bounded sum. This does not justify division by a zero weight at the endpoint. For G, continuity along this segment follows by mixing feasible permutation laws for the lower limit and compactness for the upper limit.
