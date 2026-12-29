# The Lih–Wang permanent conjecture · One coin for everybody, or one coin each?

[![Program check](https://github.com/muhuuh/lih-wang-permanent/actions/workflows/programs.yml/badge.svg)](https://github.com/muhuuh/lih-wang-permanent/actions/workflows/programs.yml)

Six people each pick one of six chairs without talking. They win if nobody picks the same chair as somebody else. They have agreed on a plan, but a coin decides whether to follow it or to pick at random. **Is one coin for the whole group always at least as good as one coin each?**

Say the plan gives each of three pairs two chairs of its own, and each person picks one of the two at random. With one fair coin for the whole group, they win in 7.02 % of all cases. With one coin each, it is only 2.34 %. In 1982, K.-W. Lih and E. T. H. Wang conjectured that the common coin is never worse, for any number of people and for every plan that makes all chairs equally popular, as long as the coin chooses the plan at most half of the time.

In the language of mathematics, this is an inequality for the *permanent* of a matrix. Others have proved it for three and four people. **We prove it for every number of people from 47 up, and for 6, 7, 8, 9, 10 and 11 people, for all plans.** For these numbers of people it is the first proof that we know of.

**New in this work** ([what "new" means](#the-results))

- **Every order n ≥ 47**, for all matrices. This is the first proof that we know of with an explicit size from which on the conjecture holds.
- **The orders 6, 7, 8, 9, 10 and 11**, for all matrices. For the orders 6 to 10 this comes with the complete answer when the two sides are equal.
- **All matrices far from the even one**, for every order from 8 up, and **all matrices close to it**, for every order from 11 up.
- **Fifteen classes of matrices in between.** Six of them also settle many matrices of the orders 12 to 46, for example all matrices without small entries, all matrices of order 22 or more with at most four different rows, and nearly separate groups.

We found all of these proofs ourselves, between 22 and 26 December 2026.

[Illustrated guide](ONE_PAGER.md) · [Full mathematical proof](part0_intro.md) · [Verify](VERIFY.md) · [History and credit](HISTORY.md) · [DOI 10.5281/zenodo.25751838](https://doi.org/10.5281/zenodo.25751838)

[![Six people choose among six chairs. With one coin for the whole group the chance that all chairs are different grows along a straight line. With one coin each it stays below that line.](figures/coins.gif)](ONE_PAGER.md)

[Still image](figures/coins.png) · [Recreate the pictures](figures/draw.py)

**Status.** The proofs are written proofs with computer checks. A second AI agent read every proof and recomputed the main numbers. They are not checked in Lean yet, and no mathematician has reviewed them. They cover every order from 6 up, except general matrices of the orders 12 to 46. For those orders they cover all matrices far from J, all matrices close to J and, in given ranges, six classes in between. A [proof in Lean for every order](https://github.com/bdilouya/lih-wang-lean), which includes this last range, was published by B. Dilouya on 27 December 2026, after ours. [What the computer checked](#what-the-computer-checked) · [Which orders are proved, and by whom](#which-orders-are-proved-and-by-whom)

| Where to start | On this page | Details |
|---|---|---|
| A first encounter | [Six people and six chairs](#six-people-and-six-chairs) | [Illustrated guide](ONE_PAGER.md) |
| The mathematics | [The conjecture](#the-conjecture) · [The results](#the-results) · [Why it is hard](#why-it-is-hard) · [How the proofs work](#how-the-proofs-work) | [Full proof](part0_intro.md) |
| Verification | [What the computer checked](#what-the-computer-checked) · [Map of the files](#map-of-the-files) | [Check it yourself](VERIFY.md) |
| Context | [Which orders are proved, and by whom](#which-orders-are-proved-and-by-whom) · [Earlier work and credit](#earlier-work-and-credit) | [History](HISTORY.md) |

## Six people and six chairs

A plan tells each person which chairs to choose with which probability. All chairs must be equally popular when you add up all six people. The coin chooses the plan with probability t and the random pick with probability 1 − t. Here t = ½.

| Plan | Chance with the plan alone | One coin each | One coin for all |
|---|---:|---:|---:|
| Everyone has a chair of their own | 100 % | 5.90 % | **50.77 %** |
| Three pairs, each with two chairs | 12.5 % | 2.34 % | **7.02 %** |
| Two groups of three, each with three chairs | 4.94 % | 1.86 % | **3.24 %** |
| Everyone may take one of two neighbouring chairs in a circle | 3.13 % | 2.08 % | **2.33 %** |
| Everyone avoids one chair, each a different one | 1.70 % | 1.58 % | **1.62 %** |

In every line the common coin wins, sometimes by very little. There are infinitely many plans. For six people the common coin wins for all of them. This is proved here and new. Only the plan that is itself the random pick gives the same chance twice. [More on the example](ONE_PAGER.md)

## The conjecture

Write the plan as a matrix A of order n, with the probabilities of person i in row i. Its entries are nonnegative and every row and every column has sum 1. Such a matrix is called doubly stochastic. The chance that all chairs are different is the permanent

```math
\mathrm{per}\,A=\sum_{\sigma}a_{1\sigma(1)}a_{2\sigma(2)}\cdots a_{n\sigma(n)} ,
```

the sum over all permutations. Let J be the even matrix, with all entries 1/n. **The conjecture says that**

```math
\mathrm{per}\bigl((1-t)J+tA\bigr)\ \le\ (1-t)\,\mathrm{per}\,J+t\,\mathrm{per}\,A\qquad\text{for all } 0\le t\le\tfrac12 .
```

The left side is one coin each, the right side is one coin for all. It is number 34 on Minc's list of open problems on permanents. The limit ½ cannot be made larger for three people. [Exact statements](part0_intro.md#02-results)

## The results

Two numbers measure how far A is from J: the sum v(A) of the squares of all entries of A − J, and the entropy H(A) defined in the [introduction](part0_intro.md#01-the-question).

| | Statement | Kind of proof | Found |
|---|---|---|---|
| **1** | The conjecture holds for **every order n ≥ 47**, for all A and all t | Written proofs, one for each range: [47 to 80](part12_orders_47_to_80.md), [81 to 99](part11_orders_81_to_99.md), [100 to 4,299](part10_orders_100_to_4299.md) and [from 4,300 up](part6_large_orders.md). They use results 3 and 4 and computations with functions of a few variables | 25 and 26 December 2026, **new**: the first explicit size that we know of |
| **2** | It holds for the **orders 6, 7, 8, 9, 10 and 11**, for all A and all t. For the orders 6 to 10 the difference of the two sides is at least t · ε · per J · v(A) with an explicit ε > 0, so for 0 < t ≤ ½ equality holds only for A = J | Orders [6 to 8](part1_orders_6_to_8.md), [9](part2_order_9.md), [10](part3_order_10.md), [11](part8_order_11.md): exact identities found by computer and checked with whole numbers and fractions. Order 11 also uses results 3 and 4 | 22 to 24 December 2026, **new** |
| **3** | **Far from J:** for every n ≥ 8 it holds if H(A) is at least a number H₁(n) between 1.452 and 1.803, for example 1.803 at order 8 and 1.454 for all orders from 1000 up. H(A) goes up to about n − ½ | [Part 4](part4_far_from_J.md), written proof with an exact certificate and sums in floating point with a safety margin, two programs | 23 December 2026, **new** |
| **4** | **Near J:** for every n ≥ 11 it holds if v(A) is at most a number V₁(n) between .341 and .457 | [Part 5](part5_near_J.md), written proof with exact certificates | 23 and 24 December 2026, **new** |
| **5** | **In between:** it holds for **fifteen classes** of matrices, listed below | [Part 7](part7_classes.md), [part 9](part9_few_different_rows.md) for class (c) and the [pages of the classes](proofs/), written proofs with computer checks | 23 and 24 December 2026, **new** |

**The classes of result 5.** A or its transpose may belong to the class, and zeros are allowed except in (b).

| | Class | Orders |
|---|---|---|
| **a** | **No large entries:** all entries at most 1/67, for smaller orders up to 1/25 | every n |
| **b** | **No small entries:** all entries at least .36/n from order 151 on, below that a constant between .38 and .52 | every n ≥ 11 |
| **c** | **At most four different rows**, each repeated as often as you like | every n ≥ 22, for at most two different rows every n ≥ 11 |
| **d** | **A small largest singular value** of A − J, for example at most 1.4/√n from order 150 on | every n ≥ 12 |
| **e** | **Nearly two separate groups** | every n ≥ 12 |
| **f** | **A few columns carry a fixed share of H(A)**, between .62 and .68. All other entries are arbitrary | every n ≥ 11 |
| **g–i** | **Some completely arbitrary columns**, and the other columns without large entries, in three versions | n ≥ 1000, version (g) also for the orders 60 and 80 and for all orders from 105 on |
| **j** | **Up to 3.1 % selected columns** with large entries and zeros, and a rest that may be rough, with conditions on both parts | n ≥ 1000 |
| **k–m** | **Large entries in many rows and columns**, on a diagonal or in small rectangles. The four quarters of the matrix must be nearly balanced and the other entries small | n ≥ 300 for (k), later for (l) and (m) |
| **n, o** | **A completely arbitrary square block**, with conditions on the rest: (n) up to n/10 rows and columns, from order 1000 on up to n/5; (o) smaller, at most 77 rows at order 1000, but with more freedom next to the block | n ≥ 160 |

The proofs of the classes do not use result 1. So they are second proofs from order 47 up, and the classes (a) to (f) also contain matrices of the orders 12 to 46. [Exact conditions of all classes](part7_classes.md)

"New" means that, in our searches up to 27 December 2026, we found no earlier proof. [Dates, searches and overlaps](HISTORY.md#what-can-be-credited-to-this-work)

## Why it is hard

**The number of cases explodes.** For six people the permanent is a sum of 720 products, for ten people of 3,628,800 products. The number of unknown entries grows too, 25 free ones for order 6 and 81 for order 10. Trying many matrices proves nothing, because there are infinitely many.

**The two sides can be almost equal.** Close to J they differ by very little, and any estimate that loses a fixed amount fails there. For three people there is even a plan with exact equality at t = ½.

**Permanents are hard to compute.** Determinants look similar and are easy. For permanents no fast method is known, and good bounds from below are rare. Most of our proofs for general orders have to work with such bounds.

**Plans look very different.** Some matrices are nearly even, some have a few large entries, some split into groups, some mix all of this. A method that is sharp for one kind loses too much for another kind.

## How the proofs work

**1. Orders 6 to 11: a sum of squares.** It is enough to prove two inequalities at t = ½. For each of them we give an exact identity. One side is the difference that has to be nonnegative. The other side is an average of squares, multiplied by factors that cannot be negative. A computer found these identities. Checking them needs only whole numbers and fractions. At the orders 8 to 11 a known lower bound for permanents is used as well. At order 11 the identities cover the matrices in the middle, and results 3 and 4 cover the others. [Part 1](part1_orders_6_to_8.md) · [Part 2](part2_order_9.md) · [Part 3](part3_order_10.md) · [Part 8](part8_order_11.md)

**2. Far from J: a random matching.** The left side can be written as an average over random partial matchings of people and chairs. A local argument bounds this average by H(A). The permanent of A itself grows faster with H(A), so the inequality follows as soon as H(A) is large enough. [Part 4](part4_far_from_J.md)

**3. Near J: a power series.** The left side is a polynomial in t. The terms up to degree eight, at order 11 up to degree nine, are controlled by exact certificates. From order 40 on, one set of certificates works for all orders at once. Theorems of Banach and of Carlen, Lieb and Loss bound all further terms. [Part 5](part5_near_J.md)

**4. Large orders: one column after the other.** Take the random permutation with the largest entropy whose probabilities are A. Its entropy gives a lower bound for log(per A / per J). Keep the columns that carry the largest shares of H(A), and replace all others by their average. Then undo the averaging one column at a time, in random order. Every step can only add to the bound, and we prove how much it adds on average. How many columns are kept is decided after looking at the matrix. As soon as n ≥ 4,300, one of these numbers gives a large enough sum for every matrix. [Part 6](part6_large_orders.md)

**5. The orders 100 to 4,299: only the lengths of the columns count.** The gain of a step grows with one number between 0 and 1 for the new column. We prove a lower bound for the sum of these numbers over **every** set of columns, and it needs nothing but the squared lengths of the columns. So the matrix disappears, and a question about one column at a time remains. A computer answers it for each order. [Part 10](part10_orders_100_to_4299.md)

**6. The orders 47 to 99: smaller losses and a smaller target.** At order 100 the bound of step 5 has little room left. For the orders 81 to 99 it is made sharper. For example, one number for each column changes with the random order, and its mean and its variance are used instead of its largest value. [Part 11](part11_orders_81_to_99.md) For the orders 47 to 80 we mainly show that a smaller lower bound for per A is already enough. The terms of degree 3, 4 and 5 in t are bounded together, because no matrix has the worst case of all three at once. And the bound of step 2 for the random matching gets two constants instead of one. [Part 12](part12_orders_47_to_80.md)

**7. The classes in between.** The same entropy, and other lower bounds for the permanent, are compared with a number that is [enough for all t](proofs/enough.md). [Part 7](part7_classes.md) If there are at most four different rows, the groups of equal rows are separated one after the other, and each separation adds an amount that has an exact formula. [Part 9](part9_few_different_rows.md)

## What the computer checked

| Result | What a program checks | Arithmetic |
|---|---|---|
| **1** | Orders 47 to 80: the same inequalities as for the orders 81 to 99, the size of the lower bound for per A that is enough for all t, and that the 26,184 cells contain every matrix that results 3 and 4 leave open | floating point with safety margins, two separately written programs |
| **1** | Orders 47 to 80: the two new certificates for the matching polynomial | whole numbers, two programs for each certificate. One of the four programs also uses floating point with a proved bound for the rounding |
| **1** | Orders 81 to 99: inequalities for the squared length of a column at every step, and that the 11,402 cells contain every matrix that results 3 and 4 leave open | floating point, two separately written programs. The first one rounds in the safe direction or subtracts a fixed margin, the second one subtracts a fixed margin. The margins come from counting the operations |
| **1** | Orders 100 to 4,299: inequalities in one variable, the squared length of a column, and that the 119,385 cells contain every matrix that results 3 and 4 leave open | floating point with a bound for every rounding, two separately written programs |
| **1** | From order 4,300 up: the sum of the gains of all steps, for every possible H(A) and all possible shares of the largest columns, and an inequality in two variables for the 254 rows of a table | whole numbers rounded in the safe direction, a second program in floating point with every step rounded in the safe direction |
| **1** | The constant .6221 that is enough for all t, and result 3, which is used here | floating point with a safety margin, two programs each |
| **2** | Every identity, by comparing all coefficients, and that every quadratic form is positive | whole numbers and fractions |
| **2** | At order 11 also results 3 and 4, for the matrices far from J and near J | as in the lines below |
| **3** | The bound for the matching polynomial | exact certificate, two programs |
| **3** | The sums that turn it into the numbers H₁(n) | floating point with a safety margin, two independent programs |
| **4** | The certificates for the terms up to degree eight, and the numbers V₁(n) | whole numbers and fractions |
| **5** | Four different rows at the orders 22 to 99, for all sizes of the four groups | floating point with a safety margin |
| **5** | The tables of the other classes | fractions, intervals or floating point with a safety margin. Each page says which |

**What the programs do not check.** They check identities, inequalities between numbers and tables. The reasoning around them, for example that the two inequalities at t = ½ are enough, is written text. The proofs also use published theorems, which are [listed one by one](part0_intro.md#07-what-a-reader-has-to-trust).

GitHub repeats a selection of the checks whenever the programs change. The badge at the top shows the latest result. [Run them yourself](VERIFY.md) · [Recorded runs on a laptop](verification/programs.txt)

## Which orders are proved, and by whom

The table shows the first proof that we know of. It is a proof for all matrices, where nothing else is said.

| Orders | First proof that we know of | Public since |
|---|---|---|
| 3 | K.-W. Lih and E. T. H. Wang | 1982 |
| 4 | K. Udayan and K. Somasundaram | 2024 |
| 5 | Q. Zhu and J. Wang, and W. Zhu, in two texts that we have not checked | 29 November 2026 |
| **6 to 11** | **This work** | **24 December 2026** |
| **12 to 46**, for all matrices far from J, all matrices close to J and, [in given ranges](part0_intro.md#02-results), six classes in between | **This work** | **24 December 2026**, the class with at most four different rows since 25 December |
| 12 to 46, for all matrices | [B. Dilouya](https://github.com/bdilouya/lih-wang-lean), in Lean | 27 December 2026, 19:03 UTC |
| **47 and all larger orders** | **This work** | **27 December 2026, 07:32 UTC**, from order 100 up since 26 December, from order 28,000 up since 24 December |

On 21 November 2026, C. Davis stated the conjecture for all sufficiently large orders, without saying from which order on.

With the proof of B. Dilouya the conjecture is settled for every order. That proof covers every order on its own. We have not repeated its check.

For the orders 6 to 10 this work proves more than the conjecture: an explicit lower bound for the difference of the two sides, and so the complete answer when they are equal for 0 < t ≤ ½.

The next step here is a check of our own proofs in Lean. If you find an error or an earlier proof, please open an issue.

## Map of the files

| File | Content |
|---|---|
| [ONE_PAGER.md](ONE_PAGER.md) | Illustrated guide for a general audience |
| [part0_intro.md](part0_intro.md) | Introduction, exact statements, what was known, references |
| [part1_orders_6_to_8.md](part1_orders_6_to_8.md) · [part2_order_9.md](part2_order_9.md) · [part3_order_10.md](part3_order_10.md) · [part8_order_11.md](part8_order_11.md) | Result 2: proofs |
| [part4_far_from_J.md](part4_far_from_J.md) | Result 3: proof |
| [part5_near_J.md](part5_near_J.md) | Result 4: proof |
| [part6_large_orders.md](part6_large_orders.md) · [part10_orders_100_to_4299.md](part10_orders_100_to_4299.md) · [part11_orders_81_to_99.md](part11_orders_81_to_99.md) · [part12_orders_47_to_80.md](part12_orders_47_to_80.md) | Result 1: proofs from order 4,300 up, for the orders 100 to 4,299, for the orders 81 to 99 and for the orders 47 to 80 |
| [part7_classes.md](part7_classes.md) · [proofs/](proofs/) | Result 5: exact statements, and one page for each class and each tool |
| [part9_few_different_rows.md](part9_few_different_rows.md) | Result 5, class (c): proof for at most four different rows |
| [programs/](programs/README.md) | All check programs and certificates |
| [VERIFY.md](VERIFY.md) · [verification/](verification/) | How to check the results, and recorded runs |
| [HISTORY.md](HISTORY.md) | Dates, credit and how the proofs were found |

## Earlier work and credit

- K.-W. Lih and E. T. H. Wang asked the question in 1982 and answered it for order 3.
- Order 4 was settled by [K. Udayan and K. Somasundaram](https://doi.org/10.1515/spma-2024-0006) (2024) and by [Y. Lavi](https://yair-lavi.com/mincs-list/conjecture-34) (2026), with a [proof in Lean](https://github.com/KalleNikula-Gill/math-results) by K. Nikula-Gill. The abstract of [a text of 2023](https://arxiv.org/abs/2312.00464) says that order 6 is proved. The theorem in the text has extra conditions and covers only t ≤ .2164. For order 5 there are [two](https://hexagonmath.org/pdf/2611.01331v1) [texts](https://hexagonmath.org/pdf/2611.01376v1) of November 2026.
- [K. A. Kopotun](https://doi.org/10.1016/0024-3795%2894%2900228-2) (1996) has the positive semidefinite matrices. [C. Davis](https://github.com/1337isnot1337/solved-conjectures/tree/research/research/minc) (2026) states the conjecture for all sufficiently large orders, without a value. The idea to use a random matching far from J goes back to a public text by the same author.
- [B. Dilouya](https://github.com/bdilouya/lih-wang-lean) published a proof for every order in Lean on 27 December 2026, more than 11 hours after our proof for every order from 47 up. It is the first proof that we know of for all matrices of the orders 12 to 46.
- The proofs rest on theorems of S. Banach, L. Gurvits, A. Schrijver, E. Carlen, E. H. Lieb and M. Loss, O. J. Heilmann and E. H. Lieb, two lemmas of Y. Lavi, and others. [All references](part0_intro.md#references)
- [@muhuuh](https://github.com/muhuuh) chose the problem and directed the work. Claude agents and OpenAI Codex wrote the proofs and programs. Claude agents wrote these pages. [Contributors](HISTORY.md#contributors)

[Dates, evidence and other recent texts](HISTORY.md)

To cite this work, use [DOI 10.5281/zenodo.25751838](https://doi.org/10.5281/zenodo.25751838) or the [citation file](CITATION.cff). For the cases above please cite the papers named there. The files are available under the [Apache License 2.0](LICENSE). [Notice](NOTICE)

**More proofs:** [Nikolov–Rafailov conjecture](https://github.com/muhuuh/nikolov-rafailov-lean) · [Fejes Tóth's conjecture](https://github.com/muhuuh/fejes-toth-angle-sums) · [Van de Lune–te Riele conjecture](https://github.com/muhuuh/power-sum-ratios-lean) · [Three primes in arithmetic progression](https://github.com/muhuuh/prime-progressions-lean) · [Erdős Problem 967](https://github.com/muhuuh/erdos-967-lean) · [Erdős Problem 122](https://github.com/muhuuh/erdos-122-lean) · [All results](https://github.com/muhuuh/open_math_solved)
