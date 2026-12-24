# A common lower bound for the backward steps

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

This page bounds the backward step of the [entropy score](reverse_step.md) from below. The bound combines the quadratic term and the Bernoulli relative entropy, before averaging. A different law is used for each deletion on the left. The proof compares them to one common law on the right.

Let A be positive doubly stochastic. Take a fixed set T of k active columns and let F be the l remaining columns, with $`k+l=n`$, $`k,l\ge1`$. Average F to get the child matrix $`B_T`$. Write $`a_j=A_{\cdot j}`$ for $`j\in T`$ and $`z=\sum_{j\in F}a_j`$. Put $`m=l+1`$, $`u=1/m`$ and $`\alpha=l/m`$. Suppose

```math
z_i\ge\rho \gt 0,\qquad a_{ij}/z_i\le\beta \lt 2/7\quad(j\in T).
```

Take $`\beta \gt 0`$. Define

```math
g=\frac{2(1-\rho)\beta}{\sqrt{\rho(1-7\beta/2)}},\quad
\lambda_0=(\sqrt{1+g^2/4}-g/2)^2,\quad
L_0=1-\tfrac23(\beta-u)_+,\quad
c=\frac1{1/(\lambda_0 L_0)+\beta(1+\beta)^2}.
```

For every $`j\in T`$ the entropy increment satisfies

```math
G(B_T)-G(B_{T\setminus j})\ \ge\
L(z_*)Q_j+\sum_i r_i D_{\rm Ber}(p_i\Vert q_i)
\ \ge\ \frac{c\alpha^2}{2}\,\|a_j-z/l\|_2^2 .\qquad\text{(1)}
```

The middle expression uses the law and the variables of [the backward step](reverse_step.md) at the child optimizer. The first inequality is proved there. The second is proved here. The statement about increments extends to zeros by mixing with J and taking limits, using slightly relaxed parameters if needed. No division at a zero free mass is intended.

## 1. Deleting a column from the common law

Use the maximum entropy injection of T with marginals $`a_j`$, with positive product weights obtained by absorbing the unused-row factors into the active edges. Write $`f`$ for the normalized generating polynomial of the l unused rows, $`f(\mathbf1)=1`$. Its gradient at one is z. Put $`D_x=\mathrm{diag}(x)`$ for any vector x. The negative Hessian of $`\log f`$ at one is $`C=D_z-\mathrm{Cov}(X)`$ for the unused indicator X.

For each j delete it from these weights and take the normalized generating polynomial $`f_j`$ of the m unused rows. This is the temporary law of the backward step, **not** the maximum entropy law of the parent. Let $`s=s^j=\nabla f_j(\mathbf1)`$ and $`C_j=-\nabla^2\log f_j(\mathbf1)`$. Write $`t=t^j`$ for the deleted weight vector rescaled so $`s^\top t=1`$. Then

```math
f=\partial_t f_j,\quad a_j=D_s t,\quad h_j=C_j t=s-z.\qquad\text{(2)}
```

Indeed the child selects one unused row i with factor $`t_i`$, followed by removal of i. Differentiate the logarithm of this directional derivative to obtain the last identity. The polynomials are homogeneous multiaffine and real stable by coefficient extraction on the row forms. Each $`C_j`$ is positive semidefinite by real-rootedness, entrywise nonnegative by nonpositive correlations of distinct unused indicators, and $`C_j\preceq D_s`$. The correlation sign also follows by swapping alternating paths between two independent injections. Homogeneity gives $`C_j\mathbf1=s`$. Hence $`s\ge z`$, $`t_i\le a_{ij}/z_i\le\beta`$ and $`0\le h_j\le\beta s`$.

## 2. A comparison of the Hessians

Write $`C_p(x,y)=-\partial_x\partial_y\log p`$ at one for a homogeneous real stable polynomial p as above and
$`B_{p,t}(x,y)=\tfrac12\partial_t\partial_x\partial_y\log p`$ there. Use square brackets for diagonal evaluation. For $`0\le t\le\beta\mathbf1`$,

```math
0\preceq B_{p,t}\preceq\beta C_p,\qquad
\partial_t B_{p,t}\succeq -3\beta B_{p,t}.\qquad\text{(3)}
```

The derivative in (3) varies the base point in direction t, keeping the directions fixed. These follow from equation (2) of the [directional identity](root_identity.md), with t in place of the coordinate direction. That proof works for a nonnegative vector, since every pencil $`p(v\mathbf1-t-a x)`$ still has all real roots in v for real a. The roots at $`a=0`$ belong to $`[0,\beta]`$ by positivity outside this interval and homogeneity. In detail the representation for $`C_p[x]`$ at $`\mathbf1+w t`$ is a nonnegative sum of $`1/[(1+w b)(1+w d)]`$ with $`0\le b,d\le\beta`$. At zero its negative half derivative uses $`(b+d)/2`$ and the derivative of that quantity along the base point uses $`-(b^2+bd+d^2)\ge-3\beta(b+d)/2`$. The proof does not require the degree to equal the number of variables. Also $`B_{p,t}`$ is linear in t, $`B_{p,\mathbf1}=C_p`$ and $`B_{p,t}(x,\mathbf1)=C_p(x,t)`$ by homogeneity.

Apply this to $`p=f_j`$. Temporarily write $`B=B_{p,t}`$, $`a=\partial_t\log p`$, $`v=C_p(x,t)`$, $`w=C_p[t]`$. At one $`a=1`$. Since $`\log f=\log p+\log a`$,

```math
C[x]=C_p[x]-2B[x]/a+v^2/a^2.
```

At one $`v^2\le B[x]`$ by Cauchy in B since $`B[\mathbf1]=1`$. Therefore the difference $`\Delta_j=C_j-C`$ satisfies

```math
B\preceq\Delta_j\preceq2B\preceq 2\beta C_j .\qquad\text{(4)}
```

For a comparison with **the same child** for all j, differentiate this formula for $`C[x]`$ before setting $`a=1`$. The derivatives are $`a'=-w`$, $`v'=-2B(x,t)`$. This gives

```math
B_{f,t}[x]= B[x]+\partial_t B[x]+w(B[x]-v^2)+2v B(x,t).
```

Here $`B(\mathbf1,t)=w`$ and $`B[t]\le\beta w`$, so $`0\le w\le\beta`$ and

```math
|B(x,t)-v w|\le\sqrt{(B[x]-v^2)w(\beta-w)} .
```

Thus $`2v B(x,t)\ge-\beta B[x]/2`$ by $`2|v|\sqrt{B[x]-v^2}\le B[x]`$. With (3), $`B_{f,t}\succeq (1-7\beta/2)B`$. Since $`\sum_j t_i^j\le(1-z_i)/z_i`$, positivity and linearity at the common child give

```math
\boxed{\quad\sum_{j\in T}\Delta_j\ \preceq\
\frac{2(1-\rho)}{\rho(1-7\beta/2)} C.\quad}\qquad\text{(5)}
```

## 3. Recovering a diagonal lower bound from the edge probabilities

The key identity is

```math
\boxed{\qquad D_z=C+\sum_{j\in T} M_j D_{s^j}^{-1} C_j,
\qquad M_j=D_{a_j}-a_j a_j^\top .\qquad}\qquad\text{(6)}
```

Indeed the probability in the child that j takes i and row b is free is $`a_{ij}s_b^j-t_i^j(C_j)_{ib}`$ even on the diagonal, where it is zero. Sum over j. The left probability summed equals $`(1-z_i)z_b+C_{ib}-\mathbf1_{i=b}z_b`$ by the child covariance identity. Cancel the products using $`s^j-z=C_j t^j`$ to obtain (6). The individual matrices in the sum need not be symmetric.

Let $`\lambda`$ be the smallest eigenvalue of $`D_z^{-1} C D_z^{-1}`$ and y a corresponding unit vector. Set $`x=D_z^{-1}y`$, so $`Cx=\lambda D_z y`$ and $`C[x]=\lambda`$. Test (6) on the left by $`y^\top`$ and on the right by x. The contributions from C, including the C part of every $`C_j`$, are at most $`\lambda`$, since

```math
y^\top M_j D_{s^j}^{-1}D_z y\le y^\top D_{a_j}y
```

by Cauchy for $`M_j`$, $`M_j\preceq D_{a_j}`$, and $`z\le s^j`$. The remaining sum is at most

```math
\left(\sum_j M_j[y]\right)^{1/2}
\left(\sum_j (\Delta_j x)^\top D_{s^j}^{-1} M_j D_{s^j}^{-1}(\Delta_j x)\right)^{1/2}
\le \sqrt{(1-\rho)2\beta^2\sum_j\Delta_j[x]} .
```

For the last inequality use $`M_j\preceq D_{a_j}\preceq\beta D_{s^j}`$ and $`\Delta_j D_{s^j}^{-1}\Delta_j\preceq2\beta\Delta_j`$ by (4). The left side of (6) tested this way is 1, so (5) gives $`1\le\lambda+g\sqrt\lambda`$. In particular

```math
C\succeq\lambda_0 D_z^2 .\qquad\text{(7)}
```

This bound also applies to the actual maximum-entropy law of any set of fixed columns satisfying the stated free mass and entry conditions.

## 4. Paying for the change of row weights with the Bernoulli term

Return to one j. Put $`b=t-u\mathbf1`$, $`Q_j=C_j[b]`$, $`h=C_jt`$ and $`\Lambda_i=h_i/s_i`$. Then $`r_i=a_{ij}+z_i=s_i(1+t_i-\Lambda_i)`$,
$`p_i=t_i/(1+t_i-\Lambda_i)`$ and $`q_i=t_i/(\alpha+t_i)`$. Using (2),

```math
\alpha(a_j-z/l)=D_z b+D_t C_j b .
```

By (4) and (7), $`\|D_z b\|^2\le Q_j/\lambda_0`$. Also $`L(z_*)\ge L_0/2`$ by integrating $`1/(1+x)\ge1-x`$ in the formula for $`L`$. For relative entropy use
$`D_{\rm Ber}(p\Vert q)\ge(p-q)^2/(2\max(p,q))`$, from its second derivative in p. Substitution gives

```math
r_i D_{\rm Ber}(p_i\Vert q_i)
\ge\frac{s_i t_i(\Lambda_i-u)^2}
{2(\alpha+t_i)\max(\alpha+t_i,1+t_i-\Lambda_i)}
\ge \frac{[(D_t C_j b)_i]^2}{2\beta(1+\beta)^2},
```

since $`s_i t_i=a_{ij}\le\beta`$. Add the two estimates and apply weighted Cauchy to the sum of the two vectors. This proves (1).

**Refinement.** If $`\max_{ij}a_{ij}\le M`$, the denominator $`1/(\lambda_0 L_0)+\beta(1+\beta)^2`$ in c can be replaced by $`1/(\lambda_0 L_0)+M(1+\beta)^2`$. In the preceding displayed comparison $`s_i t_i=a_{ij}\le M`$ suffices for the last inequality. No closeness to the matrix $`J`$ is assumed anywhere.
