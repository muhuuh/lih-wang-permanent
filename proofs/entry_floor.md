# Matrices without small entries

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

**Theorem.** Let $`n\ge11`$ and let $`A`$ be a doubly stochastic matrix of order $`n`$ whose entries are all at least $`\frac{f(n)}n`$, with

| $`n`$ | 11 | 12 | 13 to 39 | 40 to 59 | 60 to 79 | 80 to 99 | 100 to 150 | 151 and up |
|---|---|---|---|---|---|---|---|---|
| $`f(n)`$ | .52 | .51 | .50 | .44 | .41 | .39 | .38 | .36 |

Then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$. Nothing is assumed about the largest entry, about the rank or about symmetry.

The class contains an open set of matrices, also far away from the zone near $`J`$ of Theorem 4. For example, $`(1-s)J+sI`$ with $`s=(n-1)^{-1/2}`$ belongs to it for $`n\ge151`$, and there $`\|A-J\|_F^2=1`$.

## 1. A lower bound for the permanent

Write $`d_n=n!/n^n`$, $`P(A)=\mathrm{per}\,A/d_n`$, $`h(x)=x+(1-x)\log(1-x)`$, $`H=\sum h(a_{ij})-n^2h(1/n)`$ and $`v=\sum(a_{ij}-1/n)^2`$.

**Proposition.** Suppose $`A\ge(1-s)J`$ entrywise, $`0 \lt s \lt 1`$, and $`v\ge V\ge0`$. Let

```math
r=\frac{1-s}{n(1+s)},\quad q=\frac{s^2}{(1-s^2)^2},\quad Z=V+s^2,\qquad
C(X)=1-(1/8+2q)X-(q/2+8q^2)X^2-4q^2X^3-q^2 X^4/2 .
```

Let $`T=E[(1+Z X)C(X)]`$ with $`X`$ the square of a centered normal variable of variance $`r`$, so $`E X^j=(2j-1)!!\,r^j`$. If $`T \gt 0`$, then

```math
\log P(A)\ \ge\ (1-1/n)H+
\frac{s^2+\log(1-s^2)}2+\frac{s^3}{6n}-\frac1{12n}+\log T.\qquad\text{(F)}
```

The normal variable is only a way to write a polynomial of degree five in $`r`$.

## 2. An integral for the permanent

Put $`D=A-(1-s)J=sB`$ with B doubly stochastic. Multilinearity, summing over the edges taken from D, and the gamma integral for the factorial of the number of unassigned rows give the exact identity

```math
P(A)=\frac{n^{n+1}}{n!}\int_0^\infty e^{-nx}[(1-s)x]^n
Z_B\left(\frac{s}{(1-s)x}\right)\,dx .
```

Indeed a matching of size k in B gets factor $`s^k(n-k)![(1-s)/n]^{n-k}/d_n`$. In (Z) of [Random partial matchings](matching.md) use $`z=s/[(1-s)x]`$ and choose $`z(1-y)^2=y`$. Substitute $`w=s/y`$, so

```math
x=\frac{w(1-s/w)^2}{1-s},\qquad dx=\frac{1-s^2/w^2}{1-s}\,dw,\qquad s \lt w \lt \infty .
```

After extracting $`e^{-n}`$, the exponent divided by n apart from the entry terms is

```math
1-x-y+\log w=1-w+\log w-\frac{s(w-1)^2}{(1-s)w}.
```

It follows from $`n!\le\sqrt{2\pi n}(n/e)^n e^{1/(12n)}`$ that

```math
P(A)\ge e^{-1/(12n)}\sqrt{\frac n{2\pi}}
\int_s^\infty \frac{1-s^2/w^2}{1-s}
\exp\left(n[1-w+\log w-\tfrac{s(w-1)^2}{(1-s)w}]+\sum h(D_{ij}/w)\right)\,dw .\qquad\text{(I)}
```

## 3. Pair $`w`$ with $`1/w`$

Restrict the positive integrand to $`s\le w\le1/s`$. Set $`w=e^t`$, $`\tau=2\sinh(t/2)`$ and $`X=\tau^2`$. Pair t and $`-t`$ using arithmetic mean at least geometric mean. The average of the n-dependent exponents is $`-\tau^2/(2r)`$ exactly. The geometric mean of the Jacobians including the prefactor in the integrand, in the $`\tau`$ variable, is

```math
(1+s)\frac{\sqrt{1-d}}{\sqrt{1+X/4}},\qquad d=q(4X+X^2).
```

Indeed the two factors before division by $`\cosh(t/2)`$ are $`(e^{\pm t}-s^2 e^{\mp t})/(1-s)`$. The paired interval is exactly $`d\le1`$.

The average of the entry exponents is at least $`\sum h(D_{ij})+ZX`$. To see this, expand $`h(a)=\sum_{j\ge2}a^j/[j(j-1)]`$. Every term gains a factor $`\cosh(jt)\ge1`$. The quadratic terms alone gain $`\sum D_{ij}^2\sinh^2 t=(v+s^2)(X+X^2/4)`$. All arguments lie in $`[0,1]`$ including endpoints.

On the paired interval,

```math
\frac{\sqrt{1-d}}{\sqrt{1+X/4}}
\ge 1-d/2-d^2/2-X/8=C(X).
```

Here $`\sqrt{1-d}\ge1-d/2-d^2/2`$ follows by squaring, and $`(1+X/4)^{-1/2}\ge1-X/8`$. The product of two numbers in $`[0,1]`$ is at least their sum minus one. Outside the paired interval $`C(X)\le0`$. Thus we can integrate $`(1+ZX) C(X)`$ over the full real $`\tau`$ axis against the Gaussian. Where C is nonpositive the lower bound is automatic, and elsewhere use $`e^{ZX}\ge1+ZX`$. With $`(1+s)\sqrt{nr}=\sqrt{1-s^2}`$ this gives

```math
P(A)\ge e^{-1/(12n)}\sqrt{1-s^2}\exp\left(\sum h(D_{ij})\right)T.
```

## 4. Back to H(A)

For $`0\le x\le s`$ and $`a=(1-s)/n`$,

```math
\frac{h''(x)}{h''(x+a)}=1-\frac a{1-x}\ge1-1/n .
```

Apply Taylor's formula about $`s/n`$ and $`1/n`$ respectively. Linear terms cancel when summed. Hence $`\sum h(D_{ij})\ge(1-1/n)H+n^2h(s/n)`$, and $`n^2h(s/n)\ge s^2/2+s^3/(6n)`$. This proves (F). ∎

## 5. Proof of the theorem

Let $`V_1(n)`$ and $`H_1(n)`$ be the numbers of Theorem 4 and Theorem 3. If $`v\le V_1(n)`$ or $`H\ge H_1(n)`$, there is nothing to show. Otherwise $`H\ge\frac v2\gt \frac12V_1(n)`$. Use (F) with $`s=1-f(n)`$ and $`V=V_1(n)`$. With the constants $`c(n)`$ of [this page](enough.md#6-constants-for-every-order-from-11-up) the program checks

```math
\Bigl(1-\frac1n-c(n)\Bigr)\frac{V_1(n)}2+\frac{s^2+\log(1-s^2)}2+\frac{s^3}{6n}-\frac1{12n}+\log T\ \gt \ 0 .
```

The factor of $`H`$ in $`(1-\frac1n-c(n))H`$ is positive, so $`\log P(A)\ge c(n)H`$, and this is enough. For all $`n\ge1000`$ together take $`V_1=.408`$ and $`c=.6221`$. The terms of $`T`$ from the second power of $`r`$ on have negative coefficients, a positive linear term is left out, and $`\frac{s^3}6\lt \frac1{12}`$. So the value at $`n=1000`$ is a lower bound for all larger $`n`$. The program [entry_floor.py](../programs/classes/entry_floor.py) uses fractions and logarithms rounded downward. The smallest value is $`.0099`$, at $`n=161`$. ∎
