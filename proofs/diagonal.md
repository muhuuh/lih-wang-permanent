# A constant large diagonal and three varying blocks

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

Here one quarter of the matrix has a constant large diagonal and is otherwise constant. The other three blocks may vary under the conditions of the theorem, and they may contain zeros.

**Theorem.** Let $`n=2m\ge1000`$ be even and, after separate permutations of rows and columns, let

```math
A=\begin{pmatrix}X&U\\ V&C\end{pmatrix},\qquad
X_{ii}=a,\quad X_{ij}=\frac{1/2-a}{m-1}\ (i\ne j),\quad 0\le a\le.036 .
```

Each of U,V,C may be **any** nonnegative m-square with all row and column sums $`1/2`$ and entries at most $`1/m`$. Assume either

```math
\|C-\tfrac12 J_m\|_{\rm op}\le .32
\quad\text{or}\quad
U=V^\top,\ C=C^\top,\ \lambda_{\min}(C)\ge-.32 ,
```

where $`J_m`$ has entries $`1/m`$. Then (LW) holds for A and all $`0\le t\le1/2`$. In the first case there is no symmetry assumption.

## 1. Select diagonal edges, with a cutoff on the count

Write $`r=1-a`$. Initially select the m diagonal positions of X independently with probability a. Let $`\ell`$ be their number, with binomial probabilities $`q_j`$, and let $`L=\lfloor .08m\rfloor`$. Modify the count law to be supported on $`0,\ldots,L`$, preserving $`E\ell=ma`$. Conditional on the count use a uniform subset. The new law $`\mu`$ has the same edge marginals as before. It can be taken to satisfy

```math
\mathrm{Var}_\mu\ell\le mar,\qquad
D(\mu\Vert\nu)\le .0002,\qquad\text{(1)}
```

where $`\nu`$ is the initial law.

For $`a=0`$ nothing is needed. Otherwise set

```math
t=\frac{E_\nu(\ell-L)_+}{E_\nu(L-\ell)_+}.
```

Multiply the probabilities below L by $`1-t`$ and put all remaining probability at L. The denominator exceeds the numerator by $`L-ma \gt 0`$. This preserves the mean. Every change removes mass away from L and moves it to L, so the second moment about L decreases and so does variance.

Since $`L/m\ge.078`$, the binomial atom $`q_L`$ is at most
$`\exp[-mD_{\rm Ber}(.078\Vert.036)] \lt .0001`$ by the exponential moment bound (optimize $`(r+a e^s)^m e^{-sL}`$ over $`s \gt 0`$). Successive probability ratios above and starting at L are at most
$`R=(1.002/.08-1)\cdot .036/.964 \lt .432`$, using $`L+1 \gt .08m`$. The new atom at L is at most

```math
q_L\left[\frac1{1-R}+\frac{R}{(1-R)^2(.078-.036)m}\right] \lt 2 q_L .
```

Here the extra term bounds t. All other retained probabilities have only decreased, giving (1).

## 2. Conditional matrix and correction

Let Y be the m-vector of selected indicators and $`h=m-\ell`$. The unused matrix has order $`N=m+h`$. On the upper square of the h surviving labels put zero on the diagonal and $`\alpha/(h-1)`$ off it, where $`\alpha=(.5-a)/r`$. On the two cross rectangles take the surviving rows of $`U/r`$ and columns of $`V/r`$. The upper rows and left columns now sum to one. Each off-diagonal entry of the first square has the desired mean since the pair survives with conditional probability $`h(h-1)/[m(m-1)]`$. The cross entries have the desired means since every label survives with probability r.

Write $`\xi=Y-a\mathbf1`$. The row and column corrections needed in the last square are respectively $`d=V\xi/r`$ and $`e=U^\top\xi/r`$. Solve

```math
\mathcal L\binom{z}{w}
=\begin{pmatrix}.5 I&C\\ C^\top&.5 I\end{pmatrix}\binom{z}{w}
=\binom d e .
```

The two right sides have the same mean $`\beta=(\ell/m-a)/(2r)`$. Take both vectors of potentials to have this same mean. On the two centered subspaces the symmetric operator has lower bound .18 under the first hypothesis. Under the second hypothesis $`d=e`$, so take $`z=w`$ and use $`.5I+C`$ with the same lower bound. In either case the inverse on the specified space is linear. Therefore $`Ez=Ew=0`$.

Fill the last square by $`C_{ij}(1+z_i+w_j)`$. Its row and column sums are correct by the equation and its entrywise means equal C. The first matching is recovered by inspecting the original diagonal of X, since the surviving diagonal is zero.

### Feasibility on every retained outcome

Put $`\delta=\ell/m\le.08`$. Each of $`d-\beta\mathbf1,e-\beta\mathbf1`$ has coordinates bounded in absolute value by $`\delta/(2r)`$, since each entry of the three blocks lies between zero and $`1/m`$. The combined Euclidean norm of the centered potentials is at most $`\sqrt{2m}\delta/(2r\cdot.18)`$. Every centered row and column of C has Euclidean norm at most $`1/(2\sqrt m)`$. Substitute the potential bound back into the equations for a single coordinate. This gives

```math
|z_i+w_j|\le 2|\beta|+\frac{\delta}{r}(2+\sqrt2/.18)
\le \theta:=\frac{.08+.08(2+\sqrt2/.18)}{.964} \lt .901 .
```

In particular the conditional matrix D is doubly stochastic with cap at most $`(1+\theta)/m\le1/260`$. Indeed $`h-1\ge .92m-1`$, $`\alpha\le.5`$ and the cross caps are $`1/(mr)`$. The squared norm is at most $`2(1+\theta) \lt 10`$, and $`N\ge960`$.

## 3. Price of the correction

Use Lemma 1 of the [general step](completion.md#1-the-general-step) with E = the diagonal of X and with the entropy loss (1). For the independent law (M) is an equality. In the price the ratio for a conditional entry equals the entry times its two unused probabilities divided by the original entry. Both cross ratios are one.

The upper-square cost is at most

```math
E\,h\alpha\log\frac{r(m-1)}{h-1}
\le\alpha\left(a+\frac{a}{m-L-1}+\frac{mar}{(m-L-1)^2}\right) \lt .51 a
```

for $`a \gt 0`$, with zero if $`a=0`$. Indeed use $`\log x\le x-1`$ and $`h/(h-1)=1+1/(h-1)`$. The centered remainder $`E[(\ell-ma)/(m-\ell-1)]`$ is bounded by the variance times the largest derivative of $`1/(m-\ell-1)`$ by subtracting its value at $`ma`$.

For the last square the entropy cost is at most

```math
c_\theta E\sum C_{ij}(z_i+w_j)^2=c_\theta E(z^\top d+w^\top e),\qquad c_\theta \lt .84 .
```

The linear terms vanish in expectation. The constant component of the energy is $`2mE\beta^2\le a/(2r)`$. Write $`y=\|U-.5 J_m\|_F^2+\|V-.5 J_m\|_F^2\le.5`$. The covariance of Y on the centered subspace is scalar by permutation symmetry, and that scalar is at most $`mar/(m-1)`$ since the full trace is mar. Thus the centered part of the mean energy is at most $`m a y/[(m-1)r\cdot.18]`$. In total this price is bounded by

```math
.84\frac{a}{2r}\left(1+\frac{2.005 y}{.18}\right).\qquad\text{(2)}
```

## 4. End of the proof

[Section 3 on the score of small entries](small_entries_score.md#3-uniform-finite-constants) at $`d=260,B=10,N_{\min}=960`$, 600 intervals, sharper penalty, gives $`G(D)\ge .79 H(D)`$. The factorial cost is at most $`ma/[2(2m-L)] \lt .261 a`$ for positive a. The change in the uniform reference term is at most $`1/(6\cdot959) \lt .00018`$. Use Lemma 2 of the general step with these price estimates. We may assume $`H \gt .204`$ by Theorem 4, so

```math
\begin{split}
G(A)-.6221H\ \ge\ &
.1679H+52.5a^2-.771 a-.00038
-.84\frac{a}{2r}\left(1+\frac{2.005 y}{.18}\right),\\
H\ \ge\ &\max\lbrace .204,[y+499(a-.001)_+^2]/2\rbrace .
\end{split}
```

Here $`(1-.79)m h(a)\ge52.5a^2`$. The centered squared norm of X alone is at least $`m(a-1/(2m))^2`$, which justifies the second line. Use 360 intervals of width .0001 for a with lower endpoints for positive terms and upper endpoints for costs. At fixed interval the bound is piecewise affine in y, so check both endpoints and the kink if inside. The program [diagonal.py](../programs/classes/diagonal.py) gives a smallest margin above .00468. This is [enough](enough.md) up to $`H=1.71`$, and Theorem 3 covers larger $`H`$. ∎
