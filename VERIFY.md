# How to check the results

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [History and credit](HISTORY.md)

## Choose a check

| Goal | Start here |
|---|---|
| See what has been checked, and by whom | [What was checked](#what-was-checked) |
| See the automatic checks | [Program check](https://github.com/muhuuh/lih-wang-permanent/actions/workflows/programs.yml) · [what it does](#automatic-checks-on-github) |
| Read the recorded results | [verification/](verification/) · [overview](verification/programs.txt) |
| Repeat the orders 6 to 11 | [Orders 6 to 8](#the-orders-6-to-8), from 2 minutes · [order 9](#order-9), 4 minutes · [order 10](#order-10), 10 minutes · [order 11](#order-11), 5 minutes |
| Repeat the part far from J | [Far from J](#far-from-j) |
| Repeat the part near J | [Near J](#near-j) |
| Repeat the large orders | [Large orders](#large-orders), 27 minutes |
| Repeat the orders 100 to 4,299 | [Orders 100 to 4,299](#orders-100-to-4299), about 14 and 7 minutes for the two programs with 8 parts side by side |
| Repeat the case of four different rows | [Four different rows](#four-different-rows), 7 minutes |
| Repeat the classes in between | [The classes](#the-classes-in-between), most of them in seconds |
| See what comes next | [Still to do](#still-to-do) |

## What was checked

**The texts.** Every proof was read by a second AI agent that had not written it. It derived the steps again and recomputed the main numbers with its own programs. The proof for the large orders was read in parts, by different agents: the start (Lemma 5) with an earlier version, Lemma 6, the second bound of Lemma 9, the bound for a single step and its average (Lemmas 7 to 10), and the average again with the sum over all steps and the choice of the number of first columns (sections 7 to 9). A further agent read the whole of part 6 in the version for 10,400. Three estimates are new since then: the bound 2W and the smaller budget in Lemma 6, and the price of a row (Lemma P). Each of them, with its use in Lemmas 8 and 10, was derived again by two agents. One of them also gave the bounds (6.2) and (6.3) their present form and wrote the programs for section 9. The other one, a Claude agent too, worked independently. It proved the 254 rows of the table by a second method, computed the number R at 300 random places with a third program, and checked the step from the order 4,300 to all larger orders. It found no error. After that, another agent derived every step of part 6 again from the page as it stands here and read the programs for section 9 line by line. It found no error either. All these programs evaluate the same formulas. The proof for the orders 100 to 4,299 (part 10) was read by two agents. The first derived the bound for every set of columns from the notes of its author. The second derived every step from the page as it stands here and compared the page with the first program. It also tested the formulas on small matrices, where the permanents can be computed exactly, and found no violation. The second program was written by another agent from the page, the notes for the first program and the format of the parameter files. It did not open the first program. Every reader took the earlier results that a proof uses as given, and most of the proofs of the published theorems were not read again.

**What the programs check.** They check identities between polynomials, inequalities between numbers, and tables. The reasoning around them is written text.

**What nobody has checked yet.** The proofs are not checked in Lean or another proof assistant, and no mathematician has reviewed them.

**The arithmetic.** The certificates and all identities are checked with whole numbers and fractions. The numbers R in section 9 of part 6 and the table for the price of a row are computed with whole numbers, and every step is rounded in the safe direction. Floating point only proposes constants there, and the program checks that they are allowed. A second program repeats the comparisons in floating point, with every step rounded in the safe direction. The inequalities for the orders 100 to 4,299 are checked in floating point by two separately written programs with the same parameters. The first one rounds every step in the safe direction, the second one carries a bound for the rounding error. Four places use floating point numbers with a safety margin: the sums behind H₁(n) in part 4, which order 11 uses too, the numbers that are [enough for all t](proofs/enough.md), the sizes of the groups for [four different rows](#four-different-rows), and the table of some free columns for the orders 105 to 999, whose allowance for rounding is proved. The first two were computed by two independent programs.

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

## Order 11

[Part 8](part8_order_11.md). Five minutes and 1.3 GB of memory, measured with 6 threads. The last lines must be `ALL CORRECT` and `LEMMA N HOLDS UP TO 11 EDGES`.

```
cd programs/order11
python check_exact.py
python names_11.py
```

`check_exact.py` computes both sides of the four identities from the whole numbers in the certificates, finds the remainder and ε again, and checks the degrees, the lines and the minorants. It compares all coefficients with the published ones, which an earlier program had computed with large tables. `python check_exact.py half_b` checks one of the four files (`curv`, `half_a`, `half_b`, `half_c`) in two minutes. `names_11.py` proves that the short names of the graphs are different up to 11 edges.

The second reader evaluated both sides at two full random matrices modulo two random primes, with an own program written from the definitions. The two sides were equal each time, for all four files. This program is not included.

The proof for order 11 also needs the number H₁(11) = 1.651 and the case v ≤ .43. These commands repeat both. The first one takes about 2 minutes at its first run, because it builds a table, and prints 1.651. The second takes a few seconds and prints 1.6503. The third takes 5 to 6 minutes and ends with `ORDER 11 HOLDS`.

```
cd programs/far
python orders.py 11:12:1
python second_orders.py matching_bound.json 2e-4 11 11 1 .0001
cd ../near
python order11.py
```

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

[Part 6](part6_large_orders.md). Three programs, with one process each: 1.5, 16 and 10 minutes. Each must end with `ALL CHECKS PASSED`.

```
cd programs/large
python price_table.py
python levels.py
python levels_second.py
```

`price_table.py` proves inequality (6.3) of part 6 for every row of `price_table.txt`, with whole numbers. `levels.py` uses these rows and checks the conditions of Lemma 12 for the numbers in `thresholds.txt`. It computes every number R with whole numbers, and every step is rounded in the safe direction. Some constants may be chosen freely in every cell. `proposals.py` proposes them in floating point, and `levels.py` checks that they are allowed.

`levels_second.py` was written from the formulas and not from the first program, by the same agent. It computes in double precision and moves every result one step in the safe direction. It makes and checks its own table for (6.3), and it uses other intervals of H, other constants and its own numbers τ_k in `thresholds_second.txt`. `python levels_second.py search 0 1` finds these numbers again, which takes about 60 minutes.

`python levels.py 0 4` checks only every fourth interval, so four processes with the first number 0, 1, 2 and 3 share the work. The other two programs take the same two numbers. The proof also uses the parts far from J and near J and the constant .6221 from [this page](proofs/enough.md). The sums for the part far from J and for .6221 are computed in floating point with a safety margin.

## Orders 100 to 4,299

[Part 10](part10_orders_100_to_4299.md). The first program takes about 14 minutes with 8 parts side by side, and about 106 minutes on one core. The second one takes about 7 minutes with 8 parts side by side.

```
cd programs/middle
python check.py list
python check.py all 1/8
python check.py controls
python second.py all 1/8
python second.py controls
```

`check.py list` shows the blocks of orders and that no order is missing. `check.py all 1/8` checks part 1 of 8 of all blocks, and the parts 1/8 to 8/8 can run side by side. The last line must end with `all certified: True`. `check.py 200 210` checks only these orders. `check.py controls` makes runs that must fail, for example without a cell that is needed, and says at the end whether they do.

`second.py` was written from the text of part 10 and shares no code with the first program. Both use the same parameters, the same tables and the formula (10.20). The two tests (10.18) and (10.19) are done by another method. The second program treats every order and every level alone, so it does not use Lemma 10.9. The minimum over $`F`$ is taken exactly. For $`\delta`$ it uses fixed points, and between two points a bound for the second derivative. Every array carries a bound for its rounding error (the rules are in the class `Num` of the program), and the logarithm is computed from its series. So the program only assumes that the four basic operations and the square root are rounded correctly (IEEE 754).

## Four different rows

[Part 9](part9_few_different_rows.md). 7 minutes, 0.25 GB of memory, measured with 2 threads. The last line must be `ALL CHECKS PASSED`.

```
cd programs/few_rows
python check.py
```

The program goes through all sizes of four groups of equal columns for the orders 22 to 99. For each of them it confirms the lower bound for per A that is enough. `python check.py 26 29` checks only the orders 26 to 29. The program computes in floating point with a safety margin, not in exact arithmetic. It reads the numbers V₁(n), H₁(n) and c(n) from the sections above, and the [certificates](programs/few_rows/certificates). From order 100 on the proof needs no program. The second reader repeated the check of all 176,405 lists of sizes and of all 136 certificates with own programs, written from the text of part 9, and got the same result. These programs are not included.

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
| (c) few kinds of rows | for two kinds a proof without a computer, apart from the numbers that are [enough](#which-lower-bound-is-enough). For three and four kinds `programs/few_rows/check.py`, see [above](#four-different-rows) | 7 minutes |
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

The [program check](https://github.com/muhuuh/lih-wang-permanent/actions/workflows/programs.yml) runs on a fresh Linux machine whenever the programs change. It compares the checksums and runs the programs for the orders 6, 7 and 9, for order 8 only the curvature and the two inequalities in one variable, then the programs for the large orders and for four different rows, both programs for a part of the orders 100 to 4,299, for the certificate of the matching bound with both programs, for a part of the checks near J, and thirteen programs for the classes. The other programs take longer and are run by hand.

## Still to do

- A proof in Lean.
- A review by a mathematician.
- The orders from 12 up to 99 for general matrices.
