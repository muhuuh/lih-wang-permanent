# The backward step when some rows have little free mass

[Homepage](../README.md) · [Illustrated guide](../ONE_PAGER.md) · [Full proof](../part0_intro.md) · [Verify](../VERIFY.md) · [History and credit](../HISTORY.md)

[A common lower bound for the backward steps](common_curvature.md) assumes that every row has free mass at least $`\rho`$ and that every active entry is small compared with it. Here neither condition is required in every single row. The missing free mass is measured by one number $`S`$, and entries that are large compared with the free mass by the numbers $`\beta_j`$ below, which must stay below $`\frac27`$. The result is used for the classes with [small entries](small_entries.md) and with [a few free columns](free_columns.md).

The notation is that of the page on the common bound: $`T`$ is the set of active columns, $`F`$ the set of the $`l`$ free ones, $`m=l+1`$, $`u=\frac1m`$, $`\alpha=\frac lm`$, $`z=\sum_{j\in F}a_j`$, $`f`$ the generating polynomial of the unused rows of the injection of $`T`$ with largest entropy, $`f_j`$ the one after the column $`j`$ is deleted, $`s=s^j`$, $`t=t^j`$, $`a_j=D_st`$, $`C_jt=s-z\ge0`$, $`C_j\mathbf1=s`$, $`0\le(C_j)_{ih}\le s_is_h`$, $`M_j=D_{a_j}-a_ja_j^\top`$ and $`\Delta_j=C_j-C`$. Put $`x_+=\max(x,0)`$. For $`0\lt \rho\lt1`$ let

```math
\mathcal G=\lbrace i:z_i\ge\rho\rbrace ,\qquad S=\sum_i(\rho-z_i)_+,\qquad\beta_j=\min_{\theta\ge0}\Bigl[\theta+\sum_i(a_{ij}-\theta z_i)_+\Bigr],\qquad\beta=\max_{j\in T}\beta_j .
```

If $`z_i\ge\rho`$ and $`a_{ij}\le bz_i`$ in every row, then $`S=0`$ and $`\beta\le b`$. This is the case of the common bound.

## 1. The largest root

**Lemma 1.** Let $`p`$ be homogeneous and real stable with nonnegative coefficients and $`p(\mathbf1)=1`$. For a real vector $`w`$ let $`\lambda_{\max}(w)`$ be the largest root of $`v\mapsto p(v\mathbf1-w)`$. If $`t,q\ge0`$, $`\theta\ge0`$ and $`t\le\theta\mathbf1+q`$ entrywise, then

```math
\lambda_{\max}(t)\ \le\ \theta+\lambda_{\max}(q)\ \le\ \theta+\partial_q\log p(\mathbf1) .
```

*Proof.* The component $`K`$ of $`\lbrace p\ne0\rbrace`$ that contains $`\mathbf1`$ is a convex cone, it contains the open positive orthant, and adding a nonnegative vector does not leave it (Gårding [G]). For $`v\gt \theta+\lambda_{\max}(q)`$ the point $`(v-\theta)\mathbf1-q`$ lies in $`K`$, because no zero is met when $`v`$ comes down from infinity. Then $`v\mathbf1-t=(v-\theta)\mathbf1-q+(\theta\mathbf1+q-t)`$ lies in $`K`$ too. For $`q\ge0`$ all roots are nonnegative and their sum is $`\partial_q\log p(\mathbf1)`$. ∎

*Two consequences.* (i) Take $`p=f_j`$ and $`q=(t-\theta)_+`$. Then $`\partial_q\log f_j(\mathbf1)=\sum_is_i(t_i-\theta)_+=\sum_i(a_{ij}-\theta s_i)_+\le\sum_i(a_{ij}-\theta z_i)_+`$. So $`\lambda_{\max}(t^j)\le\beta_j`$.
(ii) Take $`p=f`$ and $`\tau=\sum_{j\in T}t^j`$. Then $`\tau_i=\sum_ja_{ij}/s_i^j\le\frac{1-z_i}{z_i}`$. With $`\theta=\frac{1-\rho}\rho`$ we have $`z_i(\tau_i-\theta)_+\le(1-\frac{z_i}\rho)_+`$. So $`\lambda_{\max}(\tau)\le\frac{1-\rho+S}\rho`$ for the polynomial $`f`$.

## 2. The Hessians

**Lemma 2.** Let $`\beta\lt \frac27`$. Then for every $`j\in T`$

```math
0\preceq B_{f_j,t}\preceq\beta_jC_j,\qquad B_{f_j,t}\preceq\Delta_j\preceq2B_{f_j,t}\preceq2\beta_jC_j,\qquad B_{f,t}\succeq\bigl(1-\tfrac{7\beta_j}2\bigr)B_{f_j,t},
```

```math
\sum_{j\in T}\Delta_j\preceq K\,C,\qquad K=\frac{2(1-\rho+S)}{\rho(1-\frac{7\beta}2)} .
```

*Proof.* The proofs of (3) and (4) on the page on the common bound use $`t`$ only through the roots of $`v\mapsto p(v\mathbf1-t)`$. The numbers $`b,d`$ in the representation of $`C_p[x]`$ as a nonnegative sum of terms $`\frac1{(1+wb)(1+wd)}`$ are such roots, so they lie in $`[0,\beta_j]`$ by (i). In the passage from $`f_j`$ to $`f`$ the number $`w=C_p[t]`$ is the sum of the squares of the roots, so it is at most the largest root, and $`B[t]`$ is the sum of the cubes, at most the largest root times $`w`$. The rest is unchanged. The form $`B_{p,\tau}`$ is linear and monotone in $`\tau`$, and $`B_{p,\tau}\preceq\lambda_{\max}(\tau)C_p`$ by the same representation. Hence $`\sum\Delta_j\preceq2\sum B_{f_j,t^j}\preceq\frac2{1-7\beta/2}B_{f,\tau}\preceq\frac{2\lambda_{\max}(\tau)}{1-7\beta/2}C`$. Use (ii). ∎

## 3. A lower bound that only charges the affected rows

**Theorem 1.** Let $`\beta\lt \frac27`$ and let $`\mathcal G`$ be nonempty. With

```math
g=2\beta\sqrt{\frac{(1-\rho)(1-\rho+S)}{\rho(1-\frac{7\beta}2)}},\qquad\lambda_0=\Bigl(\sqrt{1+\tfrac{g^2}4}-\tfrac g2\Bigr)^2
```

we have for all vectors $`x`$

```math
C[x]\ \ge\ \lambda_0\sum_{i\in\mathcal G}z_i^2x_i^2 .\qquad\text{(1)}
```

*Proof.* Let $`x`$ minimize $`C[x]`$ under $`\sum_{\mathcal G}z_i^2x_i^2=1`$. The minimum exists since $`C\succeq0`$. Let $`\lambda=C[x]`$, and put $`y=D_zx`$ on $`\mathcal G`$ and $`y=0`$ elsewhere. Then $`|y|=1`$ and $`Cx=\lambda D_zy`$; outside $`\mathcal G`$ both sides are $`0`$. Test the identity (6) of the common bound, $`D_z=C+\sum_jM_jD_{s^j}^{-1}C_j`$, with $`y^\top`$ on the left and $`x`$ on the right:

```math
1=y^\top Cx+\sum_jy^\top M_jD_s^{-1}Cx+\sum_jy^\top M_jD_s^{-1}\Delta_jx .
```

The first two terms are at most $`\lambda\sum_i(z_i+\sum_ja_{ij})y_i^2=\lambda`$ by Cauchy's inequality and $`z\le s`$.

For the third term fix $`j`$. Let $`\bar y=a_j\cdot y`$, let $`\theta`$ be the minimizer for $`\beta_j`$, and $`E=\sum_i(a_{ij}-\theta s_i)_+\le\beta_j-\theta`$. Then

```math
y^\top M_jD_s^{-1}\Delta_jx=\sum_it_i(y_i-\bar y)(\Delta_jx)_i,\qquad t=\min(t,\theta)+(t-\theta)_+ .
```

The first part is at most $`\bigl(\theta\sum_is_i\min(t_i,\theta)(y_i-\bar y)^2\bigr)^{1/2}\bigl(\Delta_jD_s^{-1}\Delta_j[x]\bigr)^{1/2}`$, and the square of the last factor is at most $`2\beta_j\Delta_j[x]`$, since $`\Delta_j\preceq2\beta_jC_j\preceq2\beta_jD_s`$. The second part is $`\Delta_j(q,x)`$ with $`q_i=(t_i-\theta)_+(y_i-\bar y)`$. It is at most $`\Delta_j[q]^{1/2}\Delta_j[x]^{1/2}`$, and

```math
\Delta_j[q]\le2\beta_jC_j[q]\le2\beta_j\Bigl(\sum_is_i|q_i|\Bigr)^2\le2\beta_jE\sum_is_i(t_i-\theta)_+(y_i-\bar y)^2 .
```

By Cauchy's inequality for the two parts, their sum is at most $`\sqrt2\,\beta_j\,\mathrm{Var}_{a_j}(y)^{1/2}\Delta_j[x]^{1/2}`$. Now sum over $`j`$. We have $`\sum_j\mathrm{Var}_{a_j}(y)\le\sum_{\mathcal G}(1-z_i)y_i^2\le1-\rho`$ and $`\sum_j\Delta_j[x]\le K\lambda`$. So $`1\le\lambda+\sqrt2\,\beta\sqrt{(1-\rho)K\lambda}=\lambda+g\sqrt\lambda`$. ∎

Rows outside $`\mathcal G`$ may have any value $`x_i`$. They only do not contribute to the right side of (1).

## 4. The step

For $`x\gt -1`$ let $`L(x)=\int_0^1\frac s{1+sx}ds`$, that is $`L(x)=\frac{x-\log(1+x)}{x^2}`$ for $`x\ne0`$ and $`L(0)=\frac12`$. The function $`L`$ falls, and $`2L(x)\ge1-\frac{2x}3`$ for $`x\ge0`$.

**Theorem 2.** Let $`\beta\lt \frac27`$, $`j\in T`$ and $`L_0=2L\bigl((\beta_j-u)_+\bigr)`$. Then

```math
G(B_T)-G(B_{T\setminus j})\ \ge\ \frac{\alpha^2}2\sum_{i\in\mathcal G}c_i\Bigl(a_{ij}-\frac{z_i}l\Bigr)^2,\qquad c_i=\frac1{\frac1{\lambda_0L_0}+a_{ij}\bigl(1+\frac{a_{ij}}{z_i}\bigr)^2} .\qquad\text{(2)}
```

The smaller number $`L_0=1-\frac23(\beta_j-u)_+`$ may be used as well.

*Proof.* By [the backward step](reverse_step.md) the left side is at least $`-\log f_j(\alpha\mathbf1+t)+\sum_ir_iD_{\rm Ber}(p_i\Vert q_i)`$. Let $`\lambda_1,\dots,\lambda_{l+1}\ge0`$ be the roots for $`t`$. They have the sum $`1`$. Put $`x_h=\lambda_h-u`$. Then $`\sum x_h=0`$ and $`\sum x_h^2=Q_j=C_j[b]`$ with $`b=t-u\mathbf1`$. By (i) every $`x_h\le(\beta_j-u)_+`$, so

```math
-\log f_j(\alpha\mathbf1+t)=\sum_h\bigl(x_h-\log(1+x_h)\bigr)=\sum_hL(x_h)x_h^2\ \ge\ \frac{L_0}2Q_j .
```

As $`C_j\succeq C`$, (1) gives $`Q_j\ge\lambda_0\sum_{\mathcal G}(z_ib_i)^2`$. In every row $`\alpha(a_{ij}-\frac{z_i}l)=z_ib_i+t_i(C_jb)_i`$, and the Bernoulli term of this row is at least $`\frac{[t_i(C_jb)_i]^2}{2a_{ij}(1+t_i)^2}`$ with $`t_i\le\frac{a_{ij}}{z_i}`$. This was shown row by row in section 4 of the common bound. Use the weighted inequality of Cauchy in each row of $`\mathcal G`$. The terms of the other rows are nonnegative. ∎

If $`A`$ has zeros, apply this to $`(1-\delta)A+\delta J`$ with $`\rho-\delta`$ in place of $`\rho`$ and let $`\delta\to0`$. The rows of $`\mathcal G`$ stay in it, and all other quantities are continuous.
