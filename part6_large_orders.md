# Part 6. Every order from 5·10^11 up

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md)

## 1. Statement

Let $`J`$ be the $`n\times n`$ matrix with all entries $`1/n`$, and let $`A`$ be doubly stochastic of order $`n`$. As in the [introduction](part0_intro.md), (LW) is the inequality

```math
\mathrm{per}\big((1-t)J+tA\big)\le(1-t)\mathrm{per}\,J+t\mathrm{per}\,A\qquad(0\le t\le\tfrac12)\qquad\text{(LW)}
```

**Theorem 1.** (LW) holds for every $`n\ge5\cdot10^{11}`$, every doubly stochastic $`A`$ of order $`n`$ and every $`0\le t\le\frac12`$.

Zero entries are allowed. The proof is computer-assisted. Section 8 says which parts are computed and with which rounding. For general matrices of the orders from 11 up to $`5\cdot10^{11}`$ the inequality remains open.

**Plan.** Matrices close to $`J`$ and matrices far from $`J`$ are covered by Propositions 1 and 2. In between it is enough to prove $`\log(\mathrm{per}\,A/\mathrm{per}\,J)\ge .6221 H(A)`$, where $`H`$ is a relative entropy defined below (Proposition 3). Either a few rows or a few columns carry most of $`H`$, and then a known bound suffices (section 4). Or we use a list of lines, sorted by their share of $`H`$, and cut it at five places. Each cut gives a lower bound for the same quantity. If all five were too small, the lines of the list would carry more of $`H`$ than section 4 allows (sections 5 to 7).

## 2. Notation

$`A=(a_{ij})`$ is doubly stochastic of order $`n\ge2`$. A *line* is a row or a column. Put $`d_m=m!/m^m`$, $`d_0=1`$, so $`\mathrm{per}\,J=d_n`$, and

```math
v=\sum_{i,j}(a_{ij}-\tfrac1n)^2=\sum a_{ij}^2-1,\qquad h(x)=x+(1-x)\log(1-x)=\sum_{k\ge2}\frac{x^k}{k(k-1)}\quad(0\le x\le1),
```

```math
\beta_n(x)=h(x)-h(\tfrac1n)-h'(\tfrac1n)(x-\tfrac1n),\qquad H(A)=\sum_{i,j}h(a_{ij})-n^2h(\tfrac1n).
```

Conventions: $`0\log0=0`$, $`h(1)=1`$. Since $`h''(x)=1/(1-x)\ge1`$,

```math
\beta_n(x)\ge\tfrac12(x-\tfrac1n)^2 .\qquad\text{(2.1)}
```

All line sums of $`A`$ are 1, so the linear terms cancel and

```math
H(A)=\sum_{i,j}\beta_n(a_{ij})=\sum_{\text{rows}}H_i=\sum_{\text{columns}}H_j,\qquad H(A)\ge v/2,\qquad\text{(2.2)}
```

where $`H_i\ge0`$ is the sum of $`\beta_n`$ over the line $`i`$. For one line, (2.1) gives

```math
\sum_{\text{line }i}a^2\le 2H_i+\tfrac1n.\qquad\text{(2.3)}
```

**The score.** For a random permutation $`\sigma`$ with $`\Pr(\sigma(i)=j)=a_{ij}`$ for all $`i,j`$ we say that its law has marginals $`A`$. Let $`\mathcal H`$ denote Shannon entropy and

```math
G(A)=\max_{\text{laws with marginals }A}\mathcal H(\sigma)+\sum a_{ij}\log a_{ij}-\log d_n .
```

We write $`P(A)=\mathrm{per}\,A/d_n`$.

## 3. The inputs

Each proposition is stated with all its hypotheses. Proofs are in the files listed in section 9. Zero entries are allowed in all of them.

**Proposition 1 (near $`J`$).** Let $`n\ge1000`$ and $`v\le .408`$. Then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$. [F1]

*Method.* Write $`\mathrm{per}(J+t(A-J))/d_n=1+\sum_{k\ge2}\gamma_kt^k`$. The orders $`2\le k\le8`$ contribute at least $`.242455 v`$ to the difference of the two sides of (LW), divided by $`t d_n`$, uniformly in $`t`$. This is a sum-of-squares certificate for all $`n\ge40`$ and $`v\le.7`$. The orders $`k\ge9`$ contribute at most $`.241727 v`$ in absolute value for $`v\le.408`$, by Banach's theorem on symmetric multilinear forms and the permanent inequality of Carlen, Lieb and Loss.

**Proposition 2 (far from $`J`$).** Let $`n\ge1000`$ and $`H(A)\ge1.4532`$. Then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$. [F2]

**Proposition 3 (sufficient lower bounds).** Let $`n\ge1000`$ and let one of the following hold:

* $`v\le.45`$ and $`\log P(A)\ge.599 H(A)`$;
* $`v\le.50`$ and $`\log P(A)\ge.607 H(A)`$;
* $`v\le.55`$ and $`\log P(A)\ge.615 H(A)`$;
* $`.2\le H(A)\le1.71`$ and $`\log P(A)\ge.6221 H(A)`$.

Then (LW) holds for $`A`$ and all $`0\le t\le\frac12`$. [F3]

**Proposition 4 (few lines).** Let $`0\le k\le n-1`$ and let $`S`$ be a set of $`k`$ rows or a set of $`k`$ columns. Then

```math
\log P(A)\ge\sum_{i\in S}H_i-\frac{k^2}{4n(n-k)} .
```

[F4] This is a form of the multicolumn bound $`\mathrm{per}\,A\ge d_{n-k}\prod_{i}\prod_{j\in S}(1-a_{ij})^{1-a_{ij}}`$, which rests on Gurvits' capacity bound and on the square Bethe bound of Schrijver and Gurvits. It is known in substance (Gurvits, Lelarge, Davis).

**Proposition 5 (score and averaging).** (a) $`G(A)\le\log P(A)`$. (b) Let $`\bar A`$ arise from $`A`$ by replacing a set of columns by their average, or a set of rows by their average. Then $`G(A)\ge G(\bar A)`$. [F5]

**Proposition 6 (partial matchings).** Let $`x=(x_{ij})\ge0`$ have row sums $`1-r_i\le1`$ and column sums $`1-c_j\le1`$. Among the laws of random partial matchings $`\omega`$ with $`\Pr((i,j)\in\omega)=x_{ij}`$, contained in the support of $`x`$, let $`\nu`$ have the largest entropy. Then

```math
\mathcal H(\nu)+\sum x_{ij}\log x_{ij}\ \ge\ \sum(1-x_{ij})\log(1-x_{ij})-\sum r_i\log r_i-\sum c_j\log c_j .
```

[F6]

**Proposition 7 (matrices with small entries).** Let $`D`$ be doubly stochastic of order $`N'\ge10^6`$ with all entries at most $`1/d`$ and $`\sum D_{ij}^2\le10`$. Then $`G(D)\ge b H(D)`$ for each of the pairs

| $`d`$ | 810 | 9800 | 28000 | 36000 | 25000 |
|---|---|---|---|---|---|
| $`b`$ | .9054 | .9833 | .9914 | .9926 | .9907 |

[F7]

*Where the numbers come from.* Put $`N=10^6`$. For $`0 \lt p \lt 1`$ and an integer $`4\le r\le d-2`$ with $`\hat q=(r+1)/d \lt p`$ let $`\rho=r/d`$, $`\beta=1/r`$,

```math
g=\frac{2(1-\rho)\beta}{\sqrt{\rho(1-7\beta/2)}},\quad \lambda=\Big(\sqrt{1+g^2/4}-g/2\Big)^2,\quad c=\Big(\frac1{\lambda(1-2\beta/3)}+\frac{(1+\beta)^2}d\Big)^{-1},
```

```math
\tau=d\Big(\hat q\log\frac{\hat q}p+(1-\hat q)\log\frac{1-\hat q}{1-p}\Big),\qquad \epsilon'=\frac{20p}{(p-\hat q)^2} \tau e^{-\tau}\quad(\tau\ge1).
```

Let $`\psi(p)`$ be the largest value of $`c \frac{Np}{1+Np}(1-2\epsilon')`$ over the integers $`r`$ as above with $`\tau\ge1`$, or 0 if there is none or the value is negative, and $`I=\int_0^1\sup_{p'\le p}\psi(p') dp`$. Then $`G(D)\ge(1-\frac1d)\frac{NI-1}{N-1}H(D)`$.

## 4. Reduction to a middle range, and the stopping test

From here on $`n\ge n_{\ast}:=5\cdot10^{11}`$.

**Reduction.** If $`v\le.408`$, Proposition 1 applies. If $`v \gt .408`$, then $`H(A) \gt .204`$ by (2.2). If $`H(A)\ge1.455`$, Proposition 2 applies. So let

```math
.204 \lt H(A) \lt 1.455 .\qquad\text{(4.1)}
```

We may assume that all entries of $`A`$ are positive. Indeed $`A_\varepsilon=(1-\varepsilon)A+\varepsilon J`$ is positive and satisfies (4.1) for small $`\varepsilon \gt 0`$, because $`H`$ is continuous. If (LW) holds for all these $`A_\varepsilon`$, it holds for $`A`$ by letting $`\varepsilon\to0`$.

We write $`H=H(A)`$. By (2.2), $`\sum a_{ij}^2=1+v\le1+2H \lt 4`$.

**Lemma 8 (stopping test).** Let $`A`$ satisfy (4.1), and suppose that at most $`.0625 nH`$ lines of one side (all rows, or all columns) carry together at least $`\rho H`$, where $`\rho=.592`$. Then (LW) holds for $`A`$.

*Proof.* Choose $`x`$ and the needed coefficient $`\kappa`$ from this table.

| $`H`$ | $`x`$ | $`\kappa`$ | smallest value of (4.2) at the ends, $`n=n_{\ast}`$ |
|---|---|---|---|
| .204 to .225 | .060 | .599 | .60648 |
| .225 to .25 | .064 | .607 | .60736 |
| .25 to .275 | .100 | .615 | .61531 |
| .275 to 1.455 | .182 | .6221 | .62219 |

Let $`k_0\le.0625nH`$ be the number of the given lines, $`s_0\ge\rho`$ their share of $`H`$, and $`k=\lfloor xn\rfloor`$. In every range $`.0625H \lt x-1/n`$, so $`k_0\le k`$. Add the $`k-k_0`$ lines of the same side with the largest $`H_i`$ among the others. The $`k`$ lines carry at least the share

```math
s_0+(1-s_0)\frac{k-k_0}{n-k_0}\ \ge\ \rho+(1-\rho)\big(x-\tfrac1n-.0625H\big).
```

Since $`k\le xn`$, the loss in Proposition 4 is at most $`x^2/(4(1-x))`$. Hence

```math
\frac{\log P(A)}H\ \ge\ \rho+(1-\rho)\big(x-\tfrac1n-.0625H\big)-\frac{x^2}{4(1-x)H}.\qquad\text{(4.2)}
```

The right side is concave in $`H`$ and increases with $`n`$, so it suffices to check the ends of each range at $`n=n_{\ast}`$. The table shows that it exceeds $`\kappa`$. By $`v\le2H`$ we have $`v\le.45,.50,.55`$ in the first three ranges. Proposition 3 gives (LW). $`\square`$

## 5. Splitting off lines and single cells

Let $`A`$ be positive and doubly stochastic with $`\sum a_{ij}^2\le4`$.

**Setting.** Divide the rows into three sets $`R,I,U`$ and the columns into $`C,I',V`$. The lines in $`R\cup C`$ are called *first*, those in $`I\cup I'`$ *visible*, those in $`U\cup V`$ *reserve*. Let $`Q\subset I\times I'`$ be any set of cells, $`W=(I\times I')\setminus Q`$, and let $`E`$ consist of $`Q`$ and of all cells in a first line. (In front of a random variable $`E`$ denotes the expectation.) Put

```math
K=|R|+|C|,\qquad m=|Q|,\qquad s=\sum_Qa_{ij},\qquad N_0=n-K-m .
```

Replace the columns in $`V`$ by their average and then the rows in $`U`$ by their average, and call the result $`B=(b_{ij})`$. It agrees with $`A`$ on all cells without a reserve line. For a line $`i`$ that is not first let $`u_i`$ be the mass of $`B`$ on the cells of $`E`$ in this line. Write $`r_i=1-u_i`$ for rows and $`c_j=1-u_j`$ for columns. A first line of the other side contributes at most 1 to $`\sum u_i`$, and a cell of $`Q`$ counts twice, so

```math
\sum_{\text{not first}}u_i\le K+2s .\qquad\text{(5.1)}
```

Put $`f_i=\sum_{j\in V}b_{ij}`$ $`(i\in I)`$, $`g_j=\sum_{i\in U}b_{ij}`$ $`(j\in I')`$ and $`L=\sum_{U\times V}b_{ij}=\sum_{U\times V}a_{ij}`$.

**Hypotheses.** There are $`0 \lt \delta \lt q \lt 1`$, $`M \gt 0`$ and $`0\le b\le1`$ such that

1. $`u_i\le\delta`$ on all visible lines;
2. $`f_i\ge q r_i`$ for $`i\in I`$ and $`g_j\ge q c_j`$ for $`j\in I'`$;
3. $`a_{ij}\le M`$ on $`W`$;
4. $`L \gt 0`$, $`L\ge K+m+s`$, $`|U| \gt K`$, $`|V| \gt K`$ and $`N_0\ge2`$;
5. $`G(D)\ge b H(D)`$ for every doubly stochastic $`D`$ of an order between $`N_0`$ and $`n`$ whose entries are at most $`\max\lbrace \frac M{(1-\delta)^2},\frac1{|U|-K},\frac1{|V|-K}\rbrace`$ and whose sum of squares is at most $`\frac4{(1-\delta)^4}+3`$.

Put

```math
\ell=\frac{q-\delta}{1-\delta},\qquad B_{\ast}=\frac{q-\ell+\ell\log(\ell/q)}{(q-\ell)^2(1-\delta)^3},\qquad H_{\rm keep}=\sum_{(i,j): i\notin U,\ j\notin V}\beta_n(a_{ij}).
```

**Proposition 9.** Under these hypotheses

```math
G(A)\ \ge\ b H_{\rm keep}+(1-b)\sum_Eh(b_{ij})-B_{\ast}T-\frac{K+2s}{2L}-\frac{K+s}{2N_0}-\frac1{6(N_0-1)},\qquad\text{(5.2)}
```

```math
T=\sum_Wa_{ij}^2(u_i+u_j)\ \le\ 2\sum_{\text{visible}}u_iH_i+\frac{K+2s}n .\qquad\text{(5.3)}
```

The bound (5.3) follows from (2.3), used on whole lines, and (5.1). The proof of (5.2) has seven steps. By Proposition 5(b), used for columns and then for rows, $`G(A)\ge G(B)`$, so we bound $`G(B)`$.

**Step 1: a random matching on $`E`$.** Let $`\nu`$ be the law of largest entropy among the laws of random matchings $`\omega\subset E`$ with $`\Pr(e\in\omega)=b_e`$ for $`e\in E`$. Such laws exist by Birkhoff's theorem for matrices with line sums at most 1. A first line has all its mass on $`E`$, so $`\omega`$ covers every first line. Let $`\Omega`$ be the set of all matchings in $`E`$ which cover all first lines.

We claim that $`\nu`$ gives positive weight to every $`\omega\in\Omega`$ and has the form $`\nu(\omega)=\text{const}\cdot\prod_{e\in\omega}w_e`$ with $`w_e \gt 0`$. A line that is not first has mass less than 1 on $`E`$: for visible lines $`f_i\ge qr_i \gt 0`$ or $`g_j\ge qc_j \gt 0`$, and reserve lines have positive mass on $`U\times V`$ because $`A \gt 0`$. Let $`y`$ be the vector of edge probabilities of the uniform law on $`\Omega`$. For small $`\varepsilon \gt 0`$ the vector $`(b_E-\varepsilon y)/(1-\varepsilon)`$ is nonnegative, has sum 1 on the first lines and at most 1 on the others. So it is a mixture of matchings, all of them in $`\Omega`$. Hence some law with full support on $`\Omega`$ has the marginals $`b_E`$. Entropy has infinite slope at the boundary, so the maximizer has full support, and the Lagrange equations give the product form. The maximizer is unique by strict concavity.

Let $`X_i=1`$ if the row $`i\notin R`$ is not used by $`\omega`$, and $`X_i=0`$ otherwise. Define $`Y_j`$ in the same way for the columns $`j\notin C`$. Then $`EX_i=r_i`$ and $`EY_j=c_j`$.

**Step 2: signs of the covariances.** Take two independent copies $`\omega,\omega'`$ and colour their edges with two colours. The union consists of double edges, cycles and paths. First lines are covered in both copies, so all ends of paths are lines that are not first. Exchanging the two colours on one component keeps both matchings in $`\Omega`$ and keeps the product of the weights. So, given the union without colours, the colourings of the components are independent fair coins. A line that is not first has different indicators in the two copies exactly if it is an end of a path. In twice the covariance of two indicators, $`E(\chi_x-\chi_x')(\chi_y-\chi_y')`$, ends of different paths contribute 0. The two ends of one path have opposite signs if they lie on the same side (even number of edges), and equal signs if they lie on opposite sides (odd number). Hence

```math
\mathrm{Cov}(X_i,X_{i'})\le0,\qquad\mathrm{Cov}(Y_j,Y_{j'})\le0,\qquad w_{ij}:=E[X_iY_j]\ge r_ic_j .\qquad\text{(5.4)}
```

**Step 3: completing the matching.** Put $`p_{ij}=a_{ij}/w_{ij}`$ on $`W`$ and $`p_{ij}=0`$ on $`Q`$. For $`i\in I`$ and $`j\in I'`$ let

```math
R_i=1-\sum_{j\in I'}Y_jp_{ij},\qquad C_j=1-\sum_{i\in I}X_ip_{ij}.
```

The mass of row $`i`$ on $`W`$ is $`r_i-f_i`$. By (5.4) and hypotheses 1 and 2, $`\sum_jp_{ij}\le\frac{r_i-f_i}{r_i(1-\delta)}\le\frac{1-q}{1-\delta}`$. The same holds for columns. So

```math
\ell\le R_i\le1,\qquad\ell\le C_j\le1\qquad\text{for all 0/1 values of the }X_i,Y_j .\qquad\text{(5.5)}
```

Let $`x=\sum_UX_i`$, $`y=\sum_VY_j`$ and

```math
Z=y-\sum_{i\in I}X_i+\sum_WX_iY_jp_{ij}=y-\sum_IX_iR_i=x-\sum_{I'}Y_jC_j .
```

The last equality holds since equally many rows and columns that are not first are unused. The mean is $`EZ=\sum_Vc_j-\sum_Ir_i+\sum_Wa_{ij}=L`$, because $`\sum_Vc_j=\sum_If_i+L`$ and $`\sum_Ir_i=\sum_Wa_{ij}+\sum_If_i`$.

View $`Z`$ as a function on all 0/1 vectors $`(X,Y)`$. Raising one $`X_i`$ from 0 to 1 changes $`Z`$ by a number in $`[-1,0]`$, namely $`-R_i`$ or 0. Raising one $`Y_j`$ changes it by a number in $`[0,1]`$, namely $`1-C_j`$ or 1. At $`X=Y=1`$,

```math
Z(1,1)=|V|-|I|+\sum_Wp_{ij}\ \ge\ L-\sum_Iu_i\ \ge\ L-(|C|+s),
```

since $`p_{ij}\ge a_{ij}`$ and $`L\le|V|-|I|+\sum_Iu_i+\sum_Wa_{ij}`$. In an outcome $`\omega`$ at most $`|R|+m`$ columns that are not first are used, each lowers $`Z`$ by at most 1, and used rows do not lower $`Z`$. Hence $`Z\ge L-(K+m+s)\ge0`$ for every outcome. Also $`Z\le\min(x,y)`$ by (5.5). Cells of $`Q`$ use no reserve line, so $`x\ge|U|-|C| \gt 0`$ and $`y\ge|V|-|R| \gt 0`$.

On the unused rows and columns define the matrix $`D`$ with the entries

```math
D_{ij}=p_{ij}\ (I\times I'),\qquad \frac{R_i}y\ (I\times V),\qquad\frac{C_j}x\ (U\times I'),\qquad\frac Z{xy}\ (U\times V).
```

It is nonnegative and all its line sums are 1. For instance a row in $`U`$ has the sum $`\frac{x-Z}x+\frac Zx`$. Its entries respect the cap in hypothesis 5, since $`p_{ij}\le M/(1-\delta)^2`$ and $`Z\le\min(x,y)`$. Its sum of squares is at most $`4/(1-\delta)^4+3`$: each of the last three rectangles contributes at most 1, for instance $`\sum_IX_iR_i^2/y\le(y-Z)/y`$. Its order is $`N=n-|\omega|\in[N_0,n]`$.

**Step 4: the marginals.** We show $`E[D_{ij};\ i,j\text{ unused}]=b_{ij}`$ for all cells outside $`E`$. On $`W`$ this is the definition of $`p_{ij}`$. The law $`\nu`$ is unique and $`B`$, $`E`$ do not change under permutations of $`U`$ or of $`V`$, so $`\nu`$ is invariant under them. For $`i\in I`$ the $`|V|`$ means on $`\lbrace i\rbrace \times V`$ are therefore equal, with the sum $`E[X_iR_i]=r_i-\sum_{j:(i,j)\in W}a_{ij}=f_i`$. The same argument applies to $`U\times I'`$. On $`U\times V`$ all means are equal with the sum $`EZ=L`$.

Draw $`\omega`$ from $`\nu`$, and then on the unused lines a permutation whose law has marginals $`D`$ and the largest entropy. The union is a random permutation $`\sigma`$ of order $`n`$ with marginals $`B`$. Moreover $`\omega=\sigma\cap E`$, because $`D=0`$ on $`Q`$ and no unused line is first. So $`\mathcal H(\sigma)=\mathcal H(\nu)+E[G(D)-\sum D_{ij}\log D_{ij}+\log d_N]`$. We bound $`\mathcal H(\nu)`$ by Proposition 6 with $`x=b`$ on $`E`$. The deficits are $`r_i,c_j`$, and 0 on first lines. This gives

```math
G(B)\ \ge\ \sum_E(1-b_{ij})\log(1-b_{ij})+E\log\frac{d_N}{d_n}+E G(D)-\mathcal D,\qquad
\mathcal D=E\sum_{i,j\text{ unused}}D_{ij}\log\frac{D_{ij} r_ic_j}{b_{ij}} .\qquad\text{(5.6)}
```

Here we used that the rows and columns of $`D`$ sum to 1 and $`EX_i=r_i`$, $`EY_j=c_j`$.

**Step 5: the cost $`\mathcal D`$.** The part on $`W`$ is $`\sum_Wa_{ij}\log(r_ic_j/w_{ij})\le0`$ by (5.4). Put $`\mu_i=f_i/r_i`$, $`\lambda_j=g_j/c_j`$, $`\bar x=Ex`$, $`\bar y=Ey`$. The $`c_j`$ are equal on $`V`$, the $`r_i`$ are equal on $`U`$. So the ratio in (5.6) is $`\frac{R_i}{\mu_i}\frac{\bar y}y`$ on $`I\times V`$, $`\frac{C_j}{\lambda_j}\frac{\bar x}x`$ on $`U\times I'`$, and $`\frac ZL\frac{\bar x}x\frac{\bar y}y`$ on $`U\times V`$. Using $`\sum_IX_iR_i+Z=y`$ and $`\sum_{I'}Y_jC_j+Z=x`$ we get

```math
\mathcal D\le\sum_IE\Big[X_iR_i\log\frac{R_i}{\mu_i}\Big]+\sum_{I'}E\Big[Y_jC_j\log\frac{C_j}{\lambda_j}\Big]+E\Big[Z\log\frac ZL\Big]-E\Big[x\log\frac x{\bar x}\Big]-E\Big[y\log\frac y{\bar y}\Big].
```

The last two terms are at most 0 by Jensen's inequality.

*First two sums.* For $`z,\mu \gt 0`$

```math
z\log\frac z\mu-z+\mu=(z-\mu)^2\int_0^1\frac{1-\theta}{(1-\theta)\mu+\theta z} d\theta .
```

The integral decreases in $`z`$ and in $`\mu`$. For $`z\ge\ell`$, $`\mu\ge q`$ it is at most its value at $`(\ell,q)`$, which is $`(1-\delta)^3B_{\ast}`$. Since $`E[X_iR_i]=f_i=\mu_iE X_i`$, the linear terms cancel and

```math
E\Big[X_iR_i\log\frac{R_i}{\mu_i}\Big]\le(1-\delta)^3B_{\ast} E[X_i(R_i-\mu_i)^2]\le(1-\delta)^3B_{\ast}\mathrm{Var}\,R_i .
```

The last step holds because $`\mu_i`$ is the mean of $`R_i`$ given $`X_i=1`$, so replacing it by $`ER_i`$ can only increase the square, and then $`X_i\le1`$. By (5.4) and $`p_{ij}\ge0`$, $`\mathrm{Var}\,R_i\le\sum_jp_{ij}^2c_j(1-c_j)`$, and $`p_{ij}^2c_j\le a_{ij}^2/(r_i^2c_j)\le a_{ij}^2/(1-\delta)^3`$. With $`1-c_j=u_j`$ the first sum is at most $`B_{\ast}\sum_Wa_{ij}^2u_j`$. By symmetry the second is at most $`B_{\ast}\sum_Wa_{ij}^2u_i`$. Together they are at most $`B_{\ast}T`$.

*Third term.* By $`\log z\le z-1`$ it is at most $`\mathrm{Var}(Z)/L`$. We show

```math
\mathrm{Var}\,Z\le\tfrac12(K+2s).\qquad\text{(5.7)}
```

Take two independent copies as in Step 2 and let $`\Delta=Z-Z'`$. Given the union without colours, $`\Delta`$ is a function of independent fair coins, one for each component, and its conditional mean is 0, because exchanging all colours changes its sign. Only paths matter. Exchanging the colours of one path changes two indicators in each copy. If the two ends are on the same side, one indicator goes up and the other down. If they are on opposite sides, both go up or both go down. In each case the bounds of Step 3 on single changes, applied one after the other, show that $`Z`$ changes by a number in $`[-1,1]`$. The same is true for $`Z'`$, so $`\Delta`$ changes by at most 2. Reveal the coins one by one. Each martingale difference is at most 1 in absolute value, so the conditional variance of $`\Delta`$ is at most the number of paths. Every path has two ends, and a line is an end with probability $`2r_i(1-r_i)`$ or $`2c_j(1-c_j)`$. Hence

```math
2\mathrm{Var}\,Z=E\Delta^2\le E(\text{number of paths})=\sum r_i(1-r_i)+\sum c_j(1-c_j)\le K+2s
```

by (5.1). So the third term is at most $`(K+2s)/(2L)`$.

**Step 6: the factorials.** For $`j\ge2`$ we have $`\log(d_{j-1}/d_j)=(j-1)\log(1+\frac1{j-1})\ge1-\frac1{2(j-1)}`$. Summing over $`N \lt j\le n`$ and using $`E(n-N)=E|\omega|=\sum_Eb_{ij}\le K+s`$,

```math
\sum_E(1-b_{ij})\log(1-b_{ij})+E\log\frac{d_N}{d_n}\ \ge\ \sum_Eh(b_{ij})-\frac{K+s}{2N_0}.
```

**Step 7: the entropy of $`D`$.** By hypothesis 5, $`G(D)\ge bH(D)`$. Put $`D_{ij}=0`$ on used lines. Then $`D`$ has the mean $`b_{ij}`$ outside $`E`$, and Jensen's inequality for the convex function $`h`$ with $`h(0)=0`$ gives $`E\sum h(D_{ij})\ge\sum_{E^c}h(b_{ij})`$. With $`u(j)=j^2h(1/j)`$,

```math
\sum_Eh(b_{ij})+b E H(D)\ \ge\ (1-b)\sum_Eh(b_{ij})+b H(B)-b E[u(N)-u(n)] .
```

The series of $`h`$ gives $`u(j)=\frac12+\sum_{k\ge1}\frac{j^{-k}}{(k+1)(k+2)}`$, so $`0\le u(N)-u(n)\le\frac16\sum_{k\ge1}N_0^{-k}=\frac1{6(N_0-1)}`$. Finally $`H(B)\ge H_{\rm keep}`$, because $`\beta_n\ge0`$ and $`B=A`$ on the cells without a reserve line. Collecting Steps 4 to 7 proves (5.2). $`\square`$

## 6. One cut

Let $`A`$ be positive and satisfy (4.1), $`n\ge n_{\ast}`$. Let a set of $`K`$ first lines be given, on both sides together. Fix numbers $`d`$, $`b`$ from Proposition 7 and $`0 \lt \delta \lt q \lt p \lt 1`$, and put

```math
M=\frac{(1-\delta)^2}d,\qquad f=.95 p^2,\qquad\varepsilon=\exp\Big(-\frac{1-\delta}M\Big(p-q+q\log\frac qp\Big)\Big),\qquad\eta=.00002 .
```

A cell is *large* if $`a_{ij} \gt M`$. Let $`S`$ be the sum of all large entries and $`m_0`$ their number.

**Preliminary pressure and forced lines.** For a line $`i`$ that is not first let $`u_i^0`$ be its mass on first lines plus its large entries on lines that are not first. Then

```math
\sum_{\text{not first}}u_i^0\le K+2S.\qquad\text{(6.1)}
```

Call the line *forced* if $`u_i^0 \gt \delta`$. Let $`F`$ be the sum of $`H_i`$ over the forced lines, and $`\Pi`$ the sum of $`H_i`$ over the first lines.

**Lemma 10.** Suppose

```math
fn\ge K+m_0+S,\qquad fn \gt K+d,\qquad n-K-m_0\ge10^6,\qquad \frac4{(1-\delta)^4}+3\le10,\qquad\text{(6.2)}
```

```math
\frac{2p^3n+4p^2}{(p^2(n-K)-fn)^2}\le\eta,\qquad p^2(n-K) \gt fn .\qquad\text{(6.3)}
```

Put $`C=b [(1-p)^2-2\varepsilon-\eta]`$ (a number; the set $`C`$ of section 5 does not occur any more), suppose $`C\ge0`$, and let $`\Theta`$ be any number with $`0\le\Theta\le\min\lbrace \frac{1-\eta-C}2,\ 1-p-\varepsilon-\eta-C\rbrace`$. Then there is a choice of visible lines, none of them first or forced, such that with $`N_0=n-K-m_0`$

```math
G(A)\ge C(H-F)+\Theta(\Pi-F)-2B_{\ast}\sum_{\text{visible}}u_i^0H_i-(K+2S)\Big(\frac{B_{\ast}}n+\frac1{2fn}+\frac1{2N_0}\Big)-\frac{(1-b)K}n-\frac1{6(N_0-1)}.\qquad\text{(6.4)}
```

*Proof.* **The sample.** Mark every line that is not first, independently, with probability $`p`$. Let $`r_i^0=1-u_i^0`$. This is the mass of the *light* entries (at most $`M`$) of line $`i`$ on lines that are not first. Call a line that is neither first nor forced *deficient* if its light mass on marked lines of the other side is less than $`q r_i^0`$. The reserves $`U,V`$ consist of the rows and of the columns that are forced, marked or deficient. All other lines that are not first are visible. Let $`Q`$ be the set of the large cells in $`I\times I'`$.

**Deficient lines are rare.** Let $`\xi_j`$ be the marks and let the sum run over the light entries of the line $`i`$. For $`\theta=\frac1M\log\frac pq`$ convexity gives $`e^{-\theta a}-1\le\frac aM(\frac qp-1)`$ for $`0\le a\le M`$. So

```math
\Pr\Big(\sum a_{ij}\xi_j \lt qr_i^0\Big)\le e^{\theta qr_i^0}\prod\big(1+p(e^{-\theta a_{ij}}-1)\big)\le\exp\Big(-\frac{r_i^0}M\Big(p-q+q\log\frac qp\Big)\Big)\le\varepsilon,
```

because $`r_i^0\ge1-\delta`$.

**The marked rectangle is heavy.** Let $`Y^{\ast}`$ be the mass of $`A`$ on marked rows times marked columns. Its mean is at least $`p^2(n-K)`$. Write each mark as $`p`$ plus a centred variable. Then $`Y^{\ast}-EY^{\ast}`$ is a sum of a part linear in the row marks, a part linear in the column marks and a bilinear part. They are pairwise orthogonal. The line sums are at most 1 and $`\sum a_{ij}^2 \lt 4`$, so $`\mathrm{Var}\,Y^{\ast}\le2p^3n+4p^2`$. By Chebyshev's inequality and (6.3) the event $`\lbrace Y^{\ast}\ge fn\rbrace`$, called *good*, fails with probability at most $`\eta`$.

**The hypotheses of Proposition 9 hold in every good outcome.** The pressures of section 5 satisfy $`u_i\le u_i^0\le\delta`$ on visible lines. The difference $`u_i^0-u_i`$ is the large mass of the line on reserve lines. A visible line is not deficient, so $`f_i\ge qr_i^0+(u_i^0-u_i)\ge q(1-u_i)=qr_i`$, and likewise for columns. Entries on $`W`$ are at most $`M`$. Further $`L\ge Y^{\ast}\ge fn`$, $`m=|Q|\le m_0`$, $`s\le S`$, and $`|U|,|V|\ge L`$ since line sums are at most 1. With (6.2) this gives hypothesis 4, the cap $`1/d`$, the bound 10 for the sum of squares and an order of at least $`10^6`$, so hypothesis 5 is Proposition 7.

**What survives on average.** In a good outcome consider in (5.2) the sum $`bH_{\rm keep}+(1-b)\sum_Eh(b_{ij})`$. For a cell without a reserve line $`b_{ij}=a_{ij}`$. If it lies in a first line it contributes

```math
b\beta_n(a_{ij})+(1-b)h(a_{ij})\ge\beta_n(a_{ij})-\frac{1-b}{n^2},
```

since $`\beta_n(x)-h(x)\le-\frac1n-\log(1-\frac1n)\le\frac1{n^2}`$. There are at most $`Kn`$ such cells. All other terms with $`h`$ are nonnegative and we drop them. So the sum is at least $`\Gamma-(1-b)K/n`$, where

```math
\Gamma=\sum_{\text{cells without a reserve line}}\kappa_{ij}\beta_n(a_{ij}),\qquad\kappa_{ij}=1\text{ if the cell lies in a first line, else }b .
```

Take a cell without a forced line. The probability that the outcome is good and the cell has no reserve line is at least $`(1-p)^2-2\varepsilon-\eta`$ if the cell lies in no first line, at least $`1-p-\varepsilon-\eta`$ if it lies in exactly one, and at least $`1-\eta`$ if it lies in two. By the choice of $`C`$ and $`\Theta`$ its mean contribution to $`\Gamma\cdot1_{\rm good}`$ is at least $`(C+\Theta k)\beta_n(a_{ij})`$, where $`k\in\lbrace 0,1,2\rbrace`$ is the number of first lines through it. The cells without a forced line have total $`\beta_n`$ at least $`H-F`$. The sum of $`k \beta_n`$ over all cells is $`\Pi`$, and cells with a forced line have $`k\le1`$, so they account for at most $`F`$ of it. Hence $`E[\Gamma1_{\rm good}]\ge C(H-F)+\Theta(\Pi-F)`$. As $`\Gamma\ge0`$, some good outcome has $`\Gamma`$ at least as large. For this outcome (5.2) and (5.3) with $`u_i\le u_i^0`$, $`L\ge fn`$ give (6.4). $`\square`$

## 7. The five cuts

**Assumption.** Suppose that $`A`$ is positive, satisfies (4.1) and violates (LW). By Proposition 3 and Proposition 5(a),

```math
G(A)\le\log P(A) \lt .6221 H .\qquad\text{(7.1)}
```

By Lemma 8 every set of at most $`.0625nH`$ lines of one side carries less than $`\rho H`$.

**The list.** Sort all $`2n`$ lines, rows and columns together, by decreasing $`H_i`$. For $`t=0,\dots,4`$ use the following constants, and $`M,f,\varepsilon,B_{\ast},C`$ as defined before.

| $`t`$ | $`d`$ | $`b`$ | $`\delta`$ | $`p`$ | $`q`$ | $`\Theta`$ |
|---|---|---|---|---|---|---|
| 0 | 810 | .9054 | .0184 | .0578 | .0313 | 0 |
| 1 | 9800 | .9833 | .0311 | .0603 | .0511 | 0 |
| 2 | 28000 | .9914 | .0414 | .0774 | .0709 | largest allowed |
| 3 | 36000 | .9926 | .0532 | .1051 | .0984 | largest allowed |
| 4 | 25000 | .9907 | .0777 | .1890 | .1777 | largest allowed |

At cut $`t`$ the first lines are the first $`K_t`$ lines of the list, $`K_0=0`$. Let $`S_t`$ be the mass of the cells that are large for $`M=M_t`$. Batch $`t`$ consists of the next $`\lceil(K_t+2S_t)/\delta_t\rceil`$ lines, and $`K_{t+1}`$ is the number of lines up to its end. Let $`B_t`$ be the sum of $`H_i`$ over batch $`t`$, so that $`\Pi=B_0+\dots+B_{t-1}`$ at cut $`t`$. Nothing but the list is carried from one cut to the next.

**Sizes.** Put $`k_0=0`$ and

```math
m_t=\frac2{(M_t-1/n_{\ast})^2},\qquad A_t=k_t+2m_tM_t\rho,\qquad k_{t+1}=k_t+\frac{A_t}{\delta_t}+\frac1{.204}.
```

*Claim:* the number of large cells is at most $`m_tH`$, $`S_t\le m_tM_t\rho H`$, $`K_t\le k_tH`$ and $`K_t+2S_t\le A_tH`$.
By (2.1) a large cell has $`\beta_n(a) \gt \frac12(M_t-\frac1n)^2`$, which gives the first bound. By computation $`m_t \lt .0065 n_{\ast}`$. So the rows that contain large cells are fewer than $`.0625nH`$ and carry less than $`\rho H`$, and the large cells have total $`\beta_n`$ less than $`\rho H`$. For $`a \gt M_t`$ we have $`a\le\frac{2a}{(a-1/n)^2}\beta_n(a)\le m_tM_t \beta_n(a)`$, because $`a/(a-\frac1n)^2`$ decreases. This gives the second bound. The other two follow by induction, since rounding up costs at most $`1\le H/.204`$.

By computation $`k_5\le.0616 n_{\ast} \lt .0625 n_{\ast}`$. So the lines of the list up to the end of the last batch number at most $`.0625nH`$, and on each side they carry less than $`\rho H`$:

```math
\sum_{t=0}^4B_t \lt 2\rho H=1.184 H .\qquad\text{(7.2)}
```

**One cut.** The conditions (6.2) and (6.3) hold at every cut, also when $`K_t,m_0,S_t,H`$ are replaced by their upper bounds $`k_tH,\ m_tH,\ m_tM_tH`$ and $`1.455`$; moreover $`N_0\ge.98n`$, so $`\frac1{2N_0}\le\frac{.52}n`$ (section 8). By (6.1) the numbers $`\min(1,u_i^0/\delta_t)`$, over the lines that are not first, have a sum of at most $`(K_t+2S_t)/\delta_t`$, hence at most the length of batch $`t`$. They lie in $`[0,1]`$, and batch $`t`$ contains the largest $`H_i`$ among these lines. By computation $`2\delta_tB_{\ast} \lt C`$, in particular $`C \gt 0`$. Therefore

```math
(C+\Theta)F+2B_{\ast}\sum_{\text{visible}}u_i^0H_i\ \le\ (C+\Theta)\sum_{\text{not first}}\min\Big(1,\frac{u_i^0}{\delta_t}\Big)H_i\ \le\ (C+\Theta)B_t .
```

Insert this into (6.4) and use $`\frac1{6(N_0-1)}\le\frac1n\le\frac H{.204n}`$. With $`\Pi_t=(B_0+\dots+B_{t-1})/H`$,

```math
\frac{G(A)}H\ \ge\ C+\Theta \Pi_t-(C+\Theta)\frac{B_t}H-\Lambda_t,\qquad
\Lambda_t=\frac{A_t}{n_{\ast}}\Big(B_{\ast}+\frac1{2f}+.52\Big)+\frac{(1-b)k_t}{n_{\ast}}+\frac1{.204 n_{\ast}}.
```

All size terms decrease when $`n`$ grows, so $`n=n_{\ast}`$ is the worst case.

**Contradiction.** By (7.1) every cut forces

```math
\frac{B_t}H \gt \frac{C-.6221+\Theta \Pi_t-\Lambda_t}{C+\Theta}.\qquad\text{(7.3)}
```

Since $`\Theta\ge0`$, lower bounds for the earlier batches may be inserted for $`\Pi_t`$. The computation gives

| $`t`$ | $`C\ge`$ | $`B_{\ast}\le`$ | $`\Theta\ge`$ | $`\Lambda_t\le`$ | $`B_t/H \gt`$ | $`(B_0+\dots+B_t)/H \gt`$ |
|---|---|---|---|---|---|---|
| 0 | .799365 | 21.6561 | 0 | .0000008 | .22175 | .22175 |
| 1 | .867170 | 13.9215 | 0 | .0000424 | .28256 | .50431 |
| 2 | .843308 | 10.1828 | .078335 | .000879 | .28192 | .78624 |
| 3 | .794405 | 7.4056 | .100225 | .012458 | .26675 | 1.05300 |
| 4 | .651411 | 4.1724 | .159481 | .086237 | .13689 | **1.18990** |

So $`\sum B_t \gt 1.18990 H`$, against (7.2). This contradiction proves (LW) for all positive $`A`$ in the range (4.1). With the reduction in section 4, Theorem 1 follows. $`\blacksquare`$

## 8. What is computed, and with which rounding

* **Constants of sections 4 and 7.** All comparisons in the table of Lemma 8, the bounds $`m_t \lt .0065n_{\ast}`$, $`k_5 \lt .0616n_{\ast}`$, $`N_0\ge.98n_{\ast}`$, $`2\delta_tB_{\ast} \lt C`$, the conditions (6.2), (6.3), $`\Theta\ge0`$ and the last table were computed in interval arithmetic: 50 decimal digits, every operation rounded outward [F8]. Tables here are rounded in the safe direction. The narrowest places are the stopping test at $`H=1.455`$ (.62219 against .6221), the comparison $`2\delta_tB_{\ast} \lt C`$ at $`t=2`$ (.84313 against .84330), condition $`fn\ge K+m_0+S`$ at $`t=2`$ (95.2 percent of the allowed size), and the sum 1.18990 against 1.184.
* **Proposition 7.** For each $`d`$ the interval $`[0,1]`$ is divided into 400 parts. The integer $`r`$ at each grid point is proposed in floating point, and $`\psi`$ is then evaluated at this $`r`$ in the same outward rounding. The integral is bounded from below by the running maximum at the left end of each part. The results are .90565, .98348, .99159, .99281, .99098.
* **Proposition 1.** The certificates for the orders 2 to 8 are exact: integer matrices whose positive definiteness is checked by exact elimination, with exact bounds for the remainders. The bound for the orders from 9 on is computed in integers and fractions.
* **Proposition 2.** The upper bound for the generating function of the subpermanents comes from an exact certificate with 34 pieces. The one-variable comparisons that follow are sums in double precision with a safety margin, carried out by two independent programs. The first covers $`H\ge1.4513`$, the second $`H\ge1.4532`$. For small $`t`$ Propositions 2 and 3 use the convexity of $`t\mapsto\mathrm{per}(J+t(A-J))`$ near $`J`$, which rests on one more exact certificate [F2].
* **Proposition 3.** The first three lines are exact comparisons of fractions. The number .6221 rests on sums in double precision with a safety margin, evaluated on cells that cover $`.2\le H\le1.71`$, by two independent programs; above $`H=.45`$ both use the exact certificate named under Proposition 2. On their cells the coefficients .62172 and .62207 are sufficient.
* Propositions 4, 5, 6 and 9, Lemma 10, Lemma 8 apart from its table, and the analytic part of Proposition 7 are proved without a computer.

The proof uses these published theorems: Birkhoff's theorem; the van der Waerden bound (Egorychev, Falikman); Gurvits' capacity bound and the preservation of real stability; the square Bethe bound (Schrijver, Gurvits); Banach's theorem on symmetric multilinear forms; the permanent inequality of Carlen, Lieb and Loss; the theorem of Heilmann and Lieb (only for $`H\ge5.15`$); negative association of occupation numbers (Joag-Dev and Proschan, Dubhashi and Ranjan). Two coefficient lemmas of Lavi enter Propositions 2 and 3.

## 9. Files

| label | content | page | programs |
|---|---|---|---|
| F1 | Proposition 1 | [Part 5](part5_near_J.md) | [near](programs/near) |
| F2 | Proposition 2 | [Part 4](part4_far_from_J.md) | [far](programs/far) |
| F3 | Proposition 3 | [Which lower bound is enough](proofs/enough.md) | [from_1000.py](programs/enough/from_1000.py), [from_1000_second.py](programs/enough/from_1000_second.py) |
| F4 | Proposition 4 | [A few rows or columns](proofs/few_lines.md) | none |
| F5 | Proposition 5 | [The entropy score](proofs/score.md) | none |
| F6 | Proposition 6 | [Random partial matchings](proofs/matching.md) | none |
| F7 | Proposition 7 | [The score for small entries](proofs/small_entries_score.md) | [large](programs/large) |
| F8 | computations of sections 4 and 7 and of Proposition 7 | this page | [cuts.py](programs/large/cuts.py), [cuts_second.py](programs/large/cuts_second.py), [score_second.py](programs/large/score_second.py), [output](verification/large) |
