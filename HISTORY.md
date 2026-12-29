# Dates, credit and how the proofs were found

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [Verification](VERIFY.md)

## Dates of our own work

All times are in UTC and come from our own work log. "Read" is the time when a second agent, which had not written the proof, had derived every step again and recomputed its main numbers. All readers are AI agents. No result has been checked in a proof assistant or by a mathematician yet.

| Result | Proved | Read |
|---|---|---|
| The work begins | 22 December 2026, 10:02 | |
| **Order 6** | 22 December, by 16:00 | 22 December, 16:05 |
| **Order 7** | 22 December, 16:19 | 22 December, 16:31 |
| **Order 8** | 23 December, 00:22 | 23 December, 01:16 |
| **Order 9** | 23 December, by 09:41 | 23 December, 10:08 |
| **Order 10** | 23 December, 14:26 | 23 December, 15:22 |
| **Order 11** | 24 December, 15:08 | 24 December, 15:56 |
| **Far from J**, every order from 8 up | 23 December, morning | 23 December, 09:59 |
| **Near J**, every order from 11 up | 23 December, and 24 December for the final values from order 12 to 40 | 24 December, 07:40 |
| **Every order above 2^999999**, the first explicit size | 23 December | 23 December, 22:22 |
| **Every order from 10¹² up** | 24 December, 06:54 | 24 December, 07:30 |
| **Every order from 5 · 10¹¹ up** | 24 December, 07:30 | 24 December, 07:33 |
| **Every order from 100,000 up** | 24 December, 12:53 | 24 December, 13:18, by two agents, one half each |
| **Every order from 28,000 up** | 24 December, 21:45 (the formula for the covariance at 21:23) | 24 December, 21:53 |
| **Every order from 10,400 up** | 24 December, 23:27 (the bound for one step at 22:05) | 24 December, by 23:47, in parts, and as a whole on 25 December, 00:12 |
| **Every order from 4,300 up** | 25 December, by 11:21 (the halved constant in Lemma 6 by 07:06, the two further estimates by 08:38) | 25 December: the halved constant at 07:38, the two further estimates by 10:15, these and the computation by an independent second reader at 11:54, and the whole of part 6 as it stands here, with its programs, at 12:46 |
| **Every order from 100 up** | 26 December, 11:36 (the bound for every set of columns by 09:20, the computation by 11:36) | 26 December: the bound for every set of columns at 09:40, the full text by 11:30, the second program for all orders at 11:47 |
| **Every order from 81 up** | 26 December, 14:06 (the first new order, 90, at 12:38) | 26 December: the bound with the exact overlap at 10:42, the other new estimates by 13:38, the second program for all orders from 81 to 99 by 14:35, both programs once more with the files as they stand here by 16:15, and the whole of part 11, with both programs, by 16:53 |
| **Every order from 47 up** | 26 December, 22:02 (the first new order, 80, at 14:36) | 26 December: the new steps by 17:28 and the second new certificate at 19:52. 27 December: the second program for all 34 orders by 00:31, the whole of part 12 by a further agent by 05:43, and both programs for all 34 orders with the files as they stand here by 06:53 |
| **Class (b)**, no small entries | 23 December, 22:52 | 23 December, 23:17 |
| **Class (c)**, two kinds of rows | 23 December, 22:13 | 23 December, 23:17 |
| **Class (c)**, at most four different rows | 24 December, 22:07 | 24 December, 23:02 |
| **Class (d)**, small singular value | 23 December, 23:37 | 24 December, 00:20 |
| **Class (a)**, no large entries | 24 December | 24 December, 05:16, and 09:27 for the orders 34 to 100 |
| **Class (e)**, nearly separate groups | 24 December, 07:22 | 24 December, 08:49 |
| **Classes (f) to (i)**, arbitrary columns | 23 December to 24 December, 07:12 | 24 December, 00:20 to 08:42 |
| **Class (j)**, selected columns and a rough rest | 24 December | 24 December, 07:57 and 09:47 |
| **Classes (k) to (m)**, large entries in many places | 24 December, 07:58 | 24 December, 09:05 |
| **Classes (n), (o)**, an arbitrary square block | 24 December | 24 December, 10:02 |

## What this work builds on

| Date | Event | Evidence |
|---|---|---|
| 1982 | K.-W. Lih and E. T. H. Wang state the conjecture and prove it for order 3. | Congr. Numer. 36, 189–198 |
| 1996 | K. A. Kopotun proves it for positive semidefinite matrices and more generally for normal matrices with eigenvalues in a small sector. | [Paper](https://doi.org/10.1016/0024-3795%2894%2900228-2) |
| 1998 to 2015 | A. Schrijver, L. Gurvits and M. Lelarge prove the lower bound for permanents that we use most, the square Bethe bound. | [References](part0_intro.md#references) |
| 2023 | A text on order 6. Its abstract says that the conjecture is proved for order 6. Theorem 2.2 in the text has extra conditions on A and covers only t ≤ .2164. | [arXiv 2312.00464](https://arxiv.org/abs/2312.00464) |
| 2024, 2026 | Order 4 is settled by K. Udayan and K. Somasundaram, by Y. Lavi, and in Lean by K. Nikula-Gill. | [Paper](https://doi.org/10.1515/spma-2024-0006) · [Lavi](https://yair-lavi.com/mincs-list/conjecture-34) · [Lean](https://github.com/KalleNikula-Gill/math-results) |
| 7 October 2026 | A text on matrices with per A ≥ 2^(2−n). | [Zenodo 23209046](https://zenodo.org/records/23209046) |
| 21 November 2026 | C. Davis states the conjecture for all sufficiently large orders, without a value for "large". | [Repository](https://github.com/1337isnot1337/solved-conjectures/tree/research/research/minc) |
| 29 November 2026 | Two texts claim order 5, with computer certificates. | [2611.01331](https://hexagonmath.org/pdf/2611.01331v1) · [2611.01376](https://hexagonmath.org/pdf/2611.01376v1) |
| 1 December 2026 | W. Li has the matrices with at most two nonzero entries in every row and column. | [Repository](https://github.com/VictorLiwentao/math) |
| 12 December 2026 | C. Davis states the inequality for all orders and 0 ≤ t ≤ 1/32. | The same repository |
| 27 December 2026, 19:03 UTC | B. Dilouya publishes a proof for every order in Lean. Our proof for every order from 47 up had been public since 07:32 UTC on the same day, and the orders 6 to 11 since 24 December. Our results for all matrices far from J, all matrices close to J and six classes at the orders 12 to 46 had been public since 24 and 25 December. The note to that proof names our results for the orders 6 to 11 and from 47 up. | [Repository](https://github.com/bdilouya/lih-wang-lean) |

We have not checked the texts from October to December 2026.

## What can be credited to this work?

"New" means that, in our searches up to 27 December 2026, we found no earlier proof. We searched arXiv, Zenodo, GitHub and the web. Journals behind a paywall and MathSciNet were not searched. We found all proofs ourselves. What we took from others is named below.

**Result 1, every order from 47 up.** New is the explicit size. That the conjecture holds for all sufficiently large orders was stated before by C. Davis, without a value. Our proof is a different one. It has been public since 27 December 2026, 07:32 UTC, more than 11 hours before the proof of B. Dilouya for every order.

**Result 2, the orders 6 to 11.** New for each of these six orders. For the orders 6 to 10 the lower bound for the difference of the two sides is new too. It shows that for 0 < t ≤ ½ equality holds only for A = J. The proofs have been public since 24 December 2026.

**Result 3, far from J.** New for every order from 8 up. The text of October 2026 has the matrices with per A ≥ 2^(2−n), which are much farther from J. The lower bound for per A in section 0.5 is known in substance and is not claimed as new. The idea to use a random matching model for this question goes back to a public text of C. Davis.

**Result 4, near J.** New for every order from 11 up and the whole range 0 ≤ t ≤ ½.

**Result 5, the classes in between.** New as results on this conjecture. Some of the general tools on the pages of the classes may be known. We have not searched for them one by one, and we mark none of them as new.

## Contributors

- K.-W. Lih and E. T. H. Wang asked the question. The authors in the table above and in the [references](part0_intro.md#references) proved the known cases and the tools that we use.
- [@muhuuh](https://github.com/muhuuh) chose the problem and directed the work.
- Claude agents and OpenAI Codex found and wrote the proofs:
  - **Orders 6 to 11, and the part far from J:** Claude agents.
  - **The part near J:** joint work.
  - **Every order from 4,300 up:** OpenAI Codex, except four contributions by Claude agents: the second bound of Lemma 9, the step from ξ to its lower bound y in Lemma 10, the choice of the number of first columns after looking at the matrix (Lemma 12), and the bounds (6.2) and (6.3) for the price of a row in the form used here. The proof uses the far part, the certificates near J and some lemmas by Claude agents.
  - **The orders 47 to 4,299:** the bound for every set of columns, on which all these orders rest, is by OpenAI Codex. The sharper estimates for the orders 81 to 99 (part 11) and for the orders 47 to 80 (part 12) are by Claude agents and build on this bound.
  - **The classes:** the classes (b) to (e) and (h) to (o), and the method behind class (a), are by OpenAI Codex. Class (a) at the orders 34 to 100, class (f) and most of class (g) are by Claude agents.
  - **At most four different rows:** the method of separating the groups one after the other, the exact formula for the gain and the comparison of two independent copies are by OpenAI Codex. The bounds with kernels, the weights for all orders of splitting and the program are by Claude agents.
- Claude agents read every proof as second readers, and wrote the check programs in this form and these pages.

## How the proofs were found

| When | Step |
|---|---|
| 22 December | Order 6. The two inequalities at t = ½ are written as an average of squares, and a computer finds the squares. The same method gives order 7 a few minutes later. |
| 23 December, night | Order 8. From here on the squares alone are not enough. A lower bound for the permanent of A helps for matrices far from J. |
| 23 December, morning | The part far from J, with a random matching. It works for every order from 8 up. Order 9 follows with a new form of the identity on six ranges. |
| 23 December, afternoon | Order 10, with marked cells in some of the squares. |
| 23 December, evening | The part near J for all orders from 40 up at once, the first classes in between, and a first proof for all large orders. It needed a size with 300,000 digits. |
| 24 December, morning | Treating single large entries separately, and cutting the list of rows and columns at several places, brought the size down to 10¹⁸, then to 10¹² and to 5 · 10¹¹. |
| 24 December, noon | More classes in between, and a new proof for the large orders. It takes the average over all orders of the columns, and one bound for the covariance of the unused rows holds for every matrix. This brought the size down to 100,000. The proof for 5 · 10¹¹ is in an [earlier version of this repository](https://github.com/muhuuh/lih-wang-permanent/blob/6ab5ccd/part6_large_orders.md). |
| 24 December, afternoon | Order 11. The method of order 10 with other factors at the marked cells. The new certificates cover only the matrices in the middle, because the parts far from J and near J already settle the others. |
| 24 December, evening | An exact formula for the covariance of the unused rows makes the loss in every step much smaller. OpenAI Codex found the formula, and a Claude agent noticed that two of its terms cancel. This brought the size down to 28,000. The proof for 100,000 is in an [earlier version of this repository](https://github.com/muhuuh/lih-wang-permanent/blob/2518790/part6_large_orders.md). The same evening the groups of equal rows are separated one after the other, which settles at most four different rows from order 22 on. |
| 24 December, night | A sharper bound for one step (Lemma 8 of part 6), by OpenAI Codex. All rows are treated in the same way, large entries no longer have to be cut off at a fixed height, and the largest loss of the earlier proof disappears. Claude agents then chose the number of first columns after looking at the matrix. Together this brought the size down to 10,400. The proof for 28,000 is in an [earlier version of this repository](https://github.com/muhuuh/lih-wang-permanent/blob/e08fe61/part6_large_orders.md). |
| 25 December | Three better estimates for one step, by OpenAI Codex. First the constant in Lemma 6 of part 6 was halved: a part of the loss cancels exactly, and a positive term that was left out before is used. Then this loss became smaller still for the columns with a small weight. And the price of a row (Lemma P) now takes into account how much of the row the first columns have used already. Claude agents read the proofs, wrote the price of a row in a form that is the same for all orders, and searched the numbers, wrote the programs and ran them. Together this brought the size from 10,400 down to 4,300. The proof for 10,400 is in an [earlier version of this repository](https://github.com/muhuuh/lih-wang-permanent/blob/35a620a/part6_large_orders.md). |
| 26 December | A bound for every set of columns, by OpenAI Codex. The squared length of a column, minus its product with the average of the free columns, is the number F plus a sum over pairs of columns. For the pairs there is a bound from below (Lemma 10.5) and one from above (Lemma 10.4), and both need no condition on the matrix. Together they need only the squared lengths of the columns. Claude agents read the proofs, treated the long columns separately, combined the levels and the two uses of the bound, wrote the programs and ran them for every order. This brought the size from 4,300 down to 100. Part 6 stays as it was and covers the orders from 4,300 up. |
| 26 December, afternoon | Sharper estimates for this bound, by Claude agents. The overlap of a column with the other columns is used exactly, and a second bound for the pairs also works when only two columns are free. The number that compares a column with the average of the free columns changes with the random order. Its mean and its variance are known, so its largest value is no longer used at every step. And if v is known, a smaller lower bound for the permanent is enough. This brought the size from 100 down to 81. Parts 6 and 10 stay as they were and cover the orders from 100 up. |
| 26 December, evening | A smaller lower bound for the permanent is enough, by Claude agents. The terms of degree 3, 4 and 5 in t are read off from the same entries and are bounded together. The bound for the matching polynomial gets two constants instead of one, with two new certificates, and for small s it is replaced by the expansion at J. And the share of the heavy columns in v also limits the length of a single one. This brought the size from 81 down to 47. Parts 6, 10 and 11 stay as they were and cover the orders from 81 up. |

## How to cite

Cite version 1.0.0 using [DOI 10.5281/zenodo.25751838](https://doi.org/10.5281/zenodo.25751838) or the [citation file](CITATION.cff). For the conjecture, cite Lih and Wang. For the known cases, cite the papers in the table above. For all matrices of the orders 12 to 46, cite [B. Dilouya](https://github.com/bdilouya/lih-wang-lean).
