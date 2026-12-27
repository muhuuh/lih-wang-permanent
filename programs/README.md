# The check programs

[Homepage](../README.md) · [How to run them](../VERIFY.md) · [Recorded runs](../verification/programs.txt)

Every program is started inside its own folder. It reads only files of this repository and prints a last line that says whether everything holds. The first lines of every file say what it checks and how it is started. [What you need](../VERIFY.md#what-you-need)

| Folder | Checks | Proof |
|---|---|---|
| [orders6to8](orders6to8) | the exact identities for the orders 6, 7 and 8, by two methods for order 6, order 7 and the curvature at order 8 | [Part 1](../part1_orders_6_to_8.md) |
| [order9](order9) | the seven exact identities for order 9 | [Part 2](../part2_order_9.md) |
| [order10](order10) | the five exact identities for order 10, and that the names of the graphs are different | [Part 3](../part3_order_10.md) |
| [order11](order11) | the four exact identities for order 11, their lines and remainders, and the names of the graphs up to 11 edges | [Part 8](../part8_order_11.md) |
| [far](far) | the certificate for the matching polynomial and the numbers H₁(n), each with two independent programs | [Part 4](../part4_far_from_J.md) |
| [near](near) | the identities up to degree eight for the orders 12 to 39 and for all orders from 40 up, the numbers V₁(n), order 11 near J and the convexity close to J | [Part 5](../part5_near_J.md) |
| [large](large) | the sum of the gains for the orders from 4,300 up, with two programs, and the table for the price of a row | [Part 6](../part6_large_orders.md) |
| [middle](middle) | the inequalities in one variable for every order from 100 to 4,299, with two separately written programs | [Part 10](../part10_orders_100_to_4299.md) |
| [orders81to99](orders81to99) | the inequalities for the squared length of a column at every step for the orders 81 to 99, with two separately written programs | [Part 11](../part11_orders_81_to_99.md) |
| [orders47to80](orders47to80) | the same for the orders 47 to 80, what is enough for all t on small cells of v and H(A), and two more certificates for the matching polynomial, with two separately written programs each | [Part 12](../part12_orders_47_to_80.md) |
| [enough](enough) | which lower bound for per A is enough for all t | [Which lower bound is enough](../proofs/enough.md) |
| [classes](classes) | the tables of the classes in between | [Part 7](../part7_classes.md) |
| [few_rows](few_rows) | at most four different rows: all sizes of the four groups for the orders 22 to 99 | [Part 9](../part9_few_different_rows.md) |
| [common](common) | graph sums, used for the orders 9, 10 and 11 | |

## Data files

| File | Content |
|---|---|
| `orders6to8/certificates`, `order9/certificates`, `order10/certificates`, `order11/certificates`, `near/certificates` | the certificates: whole numbers and fractions as text. The formats are described at the end of parts 2, 3 and 8 and in the programs |
| `far/matching_bound.json` | the certificate of Theorem 4.1 |
| `far/limits.txt` | the numbers H₁(n) of Theorem 3 for the orders 8 to 1000 |
| `near/limits.txt` | the numbers V₁(n) of Theorem 4 for the orders 11 to 1000 |
| `large/thresholds.txt`, `large/thresholds_second.txt` | for each interval of H the number of cells and the numbers τ_k of Lemma 12 in part 6, for the first and for the second program |
| `large/price_table.txt` | the rows of numbers for which inequality (6.3) of part 6 holds |
| `middle/parameters` | for blocks of orders the cells and the free parameters of section 10.9 of part 10. The format is described at the end of that part |
| `orders81to99/parameters` | for each order the cells and the free parameters of section 11.8 of part 11. The format is described at the end of that part |
| `orders47to80/parameters` | the same for the orders 47 to 80 |
| `orders47to80/certificate_a.json`, `orders47to80/certificate_b.json` | the certificates of Theorem 12.9. The format is described at the end of part 12 |
| `near/outer_factor.json`, `enough/outer_factor_second.json` | two tables of the numbers D_k of [part 5](../part5_near_J.md#55-the-orders-from-41-on) |
| `enough/constants.txt`, `enough/need.txt` | the numbers c(n) and the table for t = ½ of [proofs/enough.md](../proofs/enough.md) |
| `enough/requirement.json` | what is needed on small cells of H for the orders 60, 80 and 100 to 1000, written by `requirement.py` |
| `enough/requirement_81_99.json` | the same for the orders 81 to 99, written by `requirement.py 81 99` |
| `enough/requirement_47_80.json` | the same for the orders 47 to 80, written by `requirement.py 47 80` |
| `few_rows/certificates` | for the orders 22 to 29 the weights of Proposition 9.10, one line for each list of sizes: `g` the sizes, `mu` the coefficient, `cut`, `keep` and `split` the starts and splits. A block of groups is written as a number whose binary digits name the groups |
| `few_rows/dependence.json` | the kernels of Lemma 9.8: `constant` for the proportions l/(l+m), `linear` for the sizes n, l, m and the other blocks |

Some programs write a table into their own folder (`*.pkl`) the first time they run, so that the next run is faster. These files can be deleted at any time.
