# How to check the results

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [History and credit](HISTORY.md)

## Choose a check

| Goal | Start here |
|---|---|
| See what has been checked, and by whom | [What was checked](#what-was-checked) |
| See the automatic checks | [Program check](https://github.com/muhuuh/lih-wang-permanent/actions/workflows/programs.yml) · [what it does](#automatic-checks-on-github) |
| Read the recorded results | [verification/](verification/) · [overview](verification/programs.txt) |
| Repeat the orders 6 to 10 | [Orders 6 to 8](#the-orders-6-to-8), from 2 minutes · [order 9](#order-9), 4 minutes · [order 10](#order-10), 10 minutes |
| Repeat the part far from J | [Far from J](#far-from-j) |
| Repeat the part near J | [Near J](#near-j) |
| Repeat the large orders | [Large orders](#large-orders), 40 seconds |
| Repeat the classes in between | [The classes](#the-classes-in-between), most of them in seconds |
| See what comes next | [Still to do](#still-to-do) |

## What was checked

**The texts.** Every proof was read by a second AI agent that had not written it. It derived the steps again and recomputed the main numbers with its own programs. The proof for the large orders was read by two agents: one read the bound for a single step (sections 5 and 6), the other the start, the sum over all steps and the programs (sections 4 and 7 to 9). Both derived Lemma 9. Every reader took the earlier results that a proof uses as given, and most of the proofs of the published theorems were not read again.

**What the programs check.** They check identities between polynomials, inequalities between numbers, and tables. The reasoning around them is written text.

**What nobody has checked yet.** The proofs are not checked in Lean or another proof assistant, and no mathematician has reviewed them.

**The arithmetic.** The certificates and all identities are checked with whole numbers and fractions. The scalar comparisons for the large orders use whole numbers and decimal numbers, and every step is rounded in the safe direction. Three places use floating point numbers with a safety margin: the sums behind H₁(n) in part 4, the numbers that are [enough for all t](proofs/enough.md), and the table of some free columns for the orders 105 to 999, whose allowance for rounding is proved. The first two were computed by two independent programs.

## What you need

Python 3 with numpy, scipy, mpmath, sympy and numba. We used Python 3.13 on Windows 11. The internet is not needed. The times below are from a laptop with 24 threads and include the start of numba, which compiles some functions at the first run.

```
python -m pip install numpy scipy mpmath sympy numba
sha256sum -c SHA256SUMS.txt
```

`SHA256SUMS.txt` lists the checksums of all program, certificate and data files. Do not start Python with the option `-O`, because the programs use `assert`.

## The orders 6 to 8

[Part 1](part1_orders_6_to_8.md). Each order has two certificates, one for the inequality at t = ½ and one for the curvature.

```
cd programs/orders6to8
python symbolic.py certificates/order6_half.json 8
python symbolic.py certificates/order6_curvature.json 8
python symbolic.py certificates/order7_half.json 8
python symbolic.py certificates/order7_curvature.json 8
python symbolic.py certificates/order8_curvature.json 8
python order8_symbolic.py 8
python order8_compare.py
python order8_one_variable.py
```

The number 8 is the number of processes. `symbolic.py` multiplies out all squares and compares all coefficients as fractions. The line `RESULT` must end with `IDENTITY HOLDS`. The five runs take 8, 6, 35, 8 and 123 seconds. For the inequality at t = ½ of order 8, `order8_symbolic.py` (6 minutes) prepares the squares and `order8_compare.py` (2 minutes) compares all coefficients. `order8_one_variable.py` checks two inequalities in one variable.

A second method evaluates both sides at integer matrices that decide the identity, see [section 1.3](part1_orders_6_to_8.md#13-a-second-way-to-decide-the-identities):

```
python order6_points.py
python order6_symbolic.py
python points.py certificates/order7_curvature.json 2 75
python points.py certificates/order7_half.json 2 170
python points.py certificates/order8_curvature.json 2 180
```

The programs that compare both sides also change a number of the certificate on purpose and report that the changed identity is rejected.

## Order 9

[Part 2](part2_order_9.md). Four minutes. The last line must be `ALL IDENTITIES HOLD`.

```
cd programs/order9
python check_exact.py
```

The program compares every coefficient of the seven identities as fractions and checks that all matrices are positive definite. A second reader wrote programs from the text alone, evaluated both sides at random matrices modulo random primes, and got the same result. These programs are not in this repository.

## Order 10

[Part 3](part3_order_10.md). Ten minutes. The last lines must be `ALL CORRECT` and `LEMMA N HOLDS`.

```
cd programs/order10
python check_exact.py
python names.py
```

`check_exact.py` computes both sides of the five identities from the whole numbers in the certificates and finds the remainder and ε again. `names.py` proves that the short names of the graphs are different for different graphs. As for order 9, the second reader's own programs are not included.

## Far from J

[Part 4](part4_far_from_J.md).

```
cd programs/far
python matching_bound.py matching_bound.json
python matching_bound_second.py matching_bound.json
python orders.py 8:1001:1
python all_orders.py 1000
python second_orders.py matching_bound.json 2e-4 8 1000 1 .0001
python second_all_orders.py matching_bound.json 1000
```

| Program | Shows | Arithmetic |
|---|---|---|
| `matching_bound.py`, `matching_bound_second.py` | the certificate for the matching polynomial (Theorem 4.1), two independent programs. Last lines `RESULT True (exact)` and `ALL OK` | whole numbers and fractions |
| `orders.py`, `second_orders.py` | the numbers H₁(n) for every order from 8 to 1000 | floating point with a safety margin, two independent programs |
| `all_orders.py`, `second_all_orders.py` | the number H₁ = 1.4532 for all orders from 1000 up at once. The first program gives 1.4513, the second 1.4532 | the same |

For every order the number in the [list](programs/far/limits.txt) is at least as large as the values of both programs. `orders.py` takes about 20 minutes, `second_orders.py` about an hour. The other four take a few minutes each.

## Near J

[Part 5](part5_near_J.md).

```
cd programs/near
python identity.py 12,13,14
python orders12to40.py
python order12_wide.py
python family.py
python zone.py 41 1000
python zone_all_orders.py
python base_constants.py
python order11.py
python order11_second.py
python small_ball.py
```

| Program | Shows | Result line |
|---|---|---|
| `identity.py` | the identities (2) for single orders from 12 to 39, seven certificates for each order. About 2 minutes for one order | `ALL CERTIFICATES HOLD` |
| `family.py` | the same for all orders from 40 up at once: the identities are compared at 27 orders, one more than the degree in 1/n. About 50 minutes. With `family.py k 7` for k = 0 to 6 it runs in seven parts | `THE FAMILY HOLDS FOR ALL n >= 40` |
| `orders12to40.py`, `order12_wide.py` | the terms of degree nine and more for the orders 12 to 40. 30 seconds | `ALL ORDERS HOLD`, `ORDER 12 UP TO .457 HOLDS` |
| `zone.py`, `zone_all_orders.py`, `base_constants.py` | the numbers V₁(n) from order 41 on, and .408 for all orders from 1000 up | `ALL ORDERS HOLD`, `ALL ORDERS FROM 1000 ON HOLD` |
| `order11.py`, `order11_second.py` | order 11 up to .43. The first program compares all coefficients (5 minutes). The second evaluates both sides at a random matrix modulo a random prime (7 minutes) | `ORDER 11 HOLDS`, `BOTH IDENTITIES HOLD AT THIS POINT` |
| `small_ball.py` | the convexity close to J for all orders from 10 up, which part 4 uses. 75 seconds | `PROPOSITION 5.11 HOLDS` |

Everything here is computed with whole numbers and fractions, with roots and tables rounded in the safe direction.

## Large orders

[Part 6](part6_large_orders.md). 40 seconds. Each program must end with `ALL CHECKS PASSED`.

```
cd programs/large
python levels.py
python levels_second.py
```

`levels.py` computes the table of section 9 with whole numbers, and every step is rounded in the safe direction. `levels_second.py` was written from the formulas of the page only. It uses decimal numbers that are rounded up or down, and other cells. The proof also uses the parts far from J and near J and the constant .6221 from the next section.

## Which lower bound is enough

[Proofs](proofs/enough.md). These numbers are used for the large orders and for the classes.

```
cd programs/enough
python from_1000.py
python from_1000_second.py
python half.py
python single_orders.py 11 1000
```

| Program | Shows | Result line |
|---|---|---|
| `from_1000.py`, `from_1000_second.py` | the constant .6221 for every order from 1000 up. 40 seconds and 15 minutes, two independent programs, floating point with a safety margin | `log P >= .6221 H IS ENOUGH FOR EVERY n >= 1000 AND .2 <= H <= 1.71` |
| `half.py` | the table for t = ½, with fractions. 2 minutes | `EVERY PRINTED CONSTANT IS ENOUGH` |
| `single_orders.py` | the [constants](programs/enough/constants.txt) for the orders 11 to 1000 | `ALL CONSTANTS CONFIRMED` |

## The classes in between

[Part 7](part7_classes.md) lists the classes. All programs are in `programs/classes`.

| Class | Program | Time |
|---|---|---|
| (a) no large entries | `small_entries_large.py` for all orders from 1000 up, `small_entries_orders.py` for every single order up to 1000, `small_entries_34_100.py` for the larger entries at the orders 34 to 100 | 2, 40 and 17 minutes |
| (b) no small entries | `entry_floor.py` | seconds |
| (c) two kinds of rows | a proof without a computer, apart from the numbers that are [enough](#which-lower-bound-is-enough) | |
| (d) small singular value | `spectral.py` | seconds |
| (e) two separate groups | `groups.py` | seconds |
| (f) a few columns with a fixed share | a proof without a computer, apart from the constants c(n) | |
| (g) some free columns | `free_columns.py` and `one_free_column.py` for all orders from 1000 up, `free_columns_orders.py` for the orders below 1000. The last one reads `programs/enough/requirement.json`, which `requirement.py` computes in 13 minutes | 2 and 3 minutes, and about two hours on one core. It can be divided into parts |
| (h) a spread rest | `spread_rest.py` | seconds |
| (i) enough common mass | `overlap.py` | seconds |
| (j) selected columns, rough rest | `rough_blocks.py`, `many_zeros.py`, `zero_pattern.py` | a minute |
| (k) to (m) large entries in many places | `scattered.py`, `rectangles.py`, `diagonal.py` | a minute |
| (n), (o) a free square | `free_square.py`, `free_square_cross.py` | seconds |

Every program prints a last line in capitals that says that all comparisons hold. The programs for (b), (d), (e) and (h) to (o) compute with fractions and rational bounds for logarithms, `small_entries_*.py`, `one_free_column.py` and `free_columns.py` with intervals.

## Automatic checks on GitHub

The [program check](https://github.com/muhuuh/lih-wang-permanent/actions/workflows/programs.yml) runs on a fresh Linux machine whenever the programs change. It compares the checksums and runs the programs for the orders 6, 7 and 9, for order 8 only the curvature and the two inequalities in one variable, then the programs for the large orders, for the certificate of the matching bound with both programs, for a part of the checks near J, and thirteen programs for the classes. The other programs take longer and are run by hand.

## Still to do

- A proof in Lean.
- A review by a mathematician.
- The orders from 11 up to 99,999 for general matrices.
