# Random partial matchings

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

The proof uses theorem T3 of the [introduction](../part0_intro.md#05-a-lower-bound-for-the-permanent-of-a), the square Bethe bound of Schrijver and Gurvits, and Birkhoff's theorem.

**Theorem.** Let $`x=(x_{ij})`$ be nonnegative and substochastic on both sides, with row and column deficits $`r_i,c_j`$ of common total M. On its support take a law $`\nu`$ of maximum entropy among partial matchings with these edge marginals. Write $`\phi(z)=(1-z)\log(1-z)`$ and $`\mathcal H`$ for Shannon entropy. Then

```math
\mathcal H(\nu)+\sum x_{ij}\log x_{ij}\ \ge\
\sum\phi(x_{ij})-\sum r_i\log r_i-\sum c_j\log c_j .\qquad\text{(M)}
```

As usual $`0\log0=0`$.

*Proof.* First assume all deficits positive. The substochastic polytope is the convex hull of partial matchings, for instance by completing x to the doubly stochastic block matrix with opposite diagonal block $`x^\top`$ and off-diagonal blocks $`\mathrm{diag}\,r,\mathrm{diag}\,c`$, then applying Birkhoff. On the given support one can subtract a small component uniform on all matchings and renormalize. The maximizer therefore has full support and the form $`\nu(\omega)=\prod_{e\in\omega}w_e/Z`$ by entropy multipliers. For zero deficits apply the positive-deficit result to $`(1-\epsilon)x`$ and use compactness of the simplex and continuity of entropy. If x forces a column to be covered, the limiting law covers it automatically.

## The factorial cancels in expectation

Let L be the number of unmatched rows. The log of $`E z^L`$ is concave in $`z \gt 0`$. Indeed under the law tilted by $`z^L`$ the edges still have product weights, now $`w_e/z`$. Distinct unmatched row indicators have nonpositive covariance. To see the sign, take two independent matchings. Swapping the colors of each alternating path preserves their joint weight. For the product of the two differences of indicators, endpoints on distinct paths cancel, while two row endpoints of the same path give opposite signs. Thus $`\mathrm{Var}_z L\le E_z L`$, and the second derivative of $`\log E z^L`$ is $`(\mathrm{Var}_z L-E_z L)/z^2\le0`$. The tangent at 1 gives

```math
E z^L\le \exp(M(z-1)).
```

For p independent blocks let N be the sum of their L values. At $`z=j/(pM)`$ the single term at $`N=j`$ gives

```math
\Pr(N=j)\le e^{-pM}(epM/j)^j
```

with the limiting convention for $`j=0`$. Consequently

```math
E\frac{N!}{[(p-1)M]^N}\le \exp(-pM+o(p)).
```

Indeed $`j!(e/j)^j=O(\sqrt{j+1})`$ by Stirling, $`j\le pn`$, $`(p/(p-1))^j`$ stays bounded at fixed n, and there are only $`pn+1`$ terms.

## Transfer from the square Bethe bound

Take p copies. On diagonal blocks use x as trial marginals and $`w_{ij}r_i c_j`$ as weights. In each off-diagonal block use $`r_i c_j/[(p-1)M]`$ as both trial entries and weights. The trial matrix is doubly stochastic. By T3 the log permanent divided by p is at least

```math
\sum x\log(w/x)+\sum\phi(x)+
\sum(1-r_i)\log r_i+\sum(1-c_j)\log c_j-M
```

since $`\phi(a)\ge-a`$. On fixing the diagonal matchings, every row and column supplies its deficit factor once, and there are at most $`N!`$ completions. The upper bound on the same log permanent divided by p is therefore

```math
\log Z+\sum\log r_i+\sum\log c_j+
p^{-1}\log E\frac{N!}{[(p-1)M]^N}.
```

Compare, let p grow, and substitute $`\mathcal H(\nu)=\log Z-\sum x\log w`$. This proves (M). ∎

## A lower bound for the matching polynomial

For a nonnegative B, write $`Z_B(z)=\sum_\omega z^{|\omega|}\prod_{ij\in\omega}B_{ij}`$, summing over partial matchings. For doubly stochastic B, $`0 \lt y \lt 1`$, $`z \gt 0`$, use (M) with $`x=yB`$ and the log-sum inequality. With $`h(a)=a+\phi(a)`$ this gives

```math
\log Z_B(z)\ \ge\ n\,[y\log(z/y)-y-2(1-y)\log(1-y)]+\sum_{ij}h(yB_{ij}).\qquad\text{(Z)}
```

The number y may depend on z. The page on [matrices whose entries are not small](entry_floor.md) uses this freedom.
