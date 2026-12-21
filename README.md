# RegisterAlgebra

[![tests](https://github.com/rkalendar/RegisterAlgebra/actions/workflows/tests.yml/badge.svg)](https://github.com/rkalendar/RegisterAlgebra/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21630724.svg)](https://doi.org/10.5281/zenodo.21630724)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

🌐 **Online version:** <https://digitalgens.org/algebra.html>
(the copy kept in this repository, `docs/index.html`, is served at
<https://rkalendar.github.io/RegisterAlgebra/>)

Reference implementation of **Register Algebra** — an exact integer and rational
arithmetic in which every integer `N` is represented as a pair of integer
registers `(a, b)` under the evaluation map

```
N = 2a + 3b
```

and every rational is kept as an *unevaluated image of division*: an ordered
pair of register pairs whose denominator has non-zero **value**, and whose
quotient is never formed. The registers are arbitrary-precision integers
(Python `int`), not fixed-width machine words. All operations are closed over
the integers, and the arithmetic itself (`rau.py`) executes no floating-point
instruction of any kind — floats occur only in `reproduce_results.py`, where
wall-clock timings are measured. Exact integer division is used: halving in
`canonicalize`/`normalize`, the remainder steps of the Euclidean algorithm, and
the exact division by the gcd in `reduce_fraction`.

This code accompanies the manuscript:

> R. Kalendar. *Register Algebra: Numbers as Linear Functions of Two Bases for
> Exact Integer and Rational Arithmetic.* (under review, 2026)

<!-- Once the article is published, replace the line above with the full
     reference and add:  DOI: https://doi.org/XX.XXXX/XXXXX  -->

## Contents

| File | Description |
| --- | --- |
| `rau.py` | The Register Arithmetic Unit: transcription of Algorithms 1–3 of the paper, plus the lazy variants of formulas (7a)–(7d) and the classical rational operations of Section 11.4; also a reader for decimal input, not part of the paper |
| `reproduce_results.py` | Regenerates every number reported in Section 11 (Tables 9–12) from a fixed seed |
| `tests/test_rau.py` | Fast test suite (runs in a few seconds; used by continuous integration) |
| `results/section11_reference_log.txt` | Frozen output of the full experiment suite, as reported in the paper |
| `rau_bits.py`, `bench_bits.py`, `tests/test_rau_bits.py` | Shift-and-mask variants of the register operations, their benchmark and their tests — not part of the paper, see [below](#beyond-the-paper-shifts-masks-and-machine-words) |
| `rau_word.c` | The same operations in C with every register held in one 64-bit machine word — not part of the paper |
| `rau_frac.c`, `tests/test_rau_frac.py` | The rational layer and the additions of versions 1.4 and 1.5 in C on 64-bit words, with checked overflow, and the test that compares it with `rau.py` — not part of the paper, added in release 1.5.0 |
| `results/bench_bits_log.txt`, `results/rau_word_log.txt` | Output of the two benchmarks above |
| `docs/index.html` | Interactive demonstration page, a single self-contained file; published with GitHub Pages at <https://rkalendar.github.io/RegisterAlgebra/>, see [below](#the-demonstration-page) |

Requires Python ≥ 3.8. There are no dependencies beyond the standard library.
Continuous integration runs the worked example, the test suite, and experiments
`e1`–`e4` (including `e2t`) on CPython 3.8, 3.10, 3.12, and 3.13.

## Quick start

```python
from rau import from_ratio, frac_add, frac_mul, to_ratio

x = from_ratio(1, 3)          # image of division 1/3
y = from_ratio(1, 6)          # image of division 1/6
z = from_ratio(2, 1)

r = frac_mul(frac_add(x, y), z)
print(to_ratio(r))            # (1, 1) — exact; the quotient 1/3 is never formed
```

The integer layer is deliberately small:

```python
from rau import canonicalize, value, reg_add, reg_mul, reg_mul_norm

X = canonicalize(7)           # (2, 1),  since 2*2 + 3*1 = 7
Y = canonicalize(-4)          # (-2, 0)
value(reg_add(X, Y))          # 3
value(reg_mul(X, Y))          # -28
reg_mul(X, Y)                 # (-8, -4): the raw product is NOT canonical
reg_mul_norm(X, Y)            # (-14, 0): normalised product
```

A register fraction is *admissible* only if its denominator has non-zero value.
`Q != (0, 0)` is not enough — `(3, -2)` has value 0 — and every entry point
raises `ZeroDivisionError` for such a denominator.

A decimal, such as the printed result of an earlier computation, is read as a
ratio of integers before it enters the arithmetic. It is given as a string, so
that no floating-point value is formed:

```python
from rau import from_decimal, frac_add, to_ratio

x = from_decimal("0.333333")  # read as 1/3
y = from_decimal("0.166667")  # read as 1/6
to_ratio(frac_add(x, y))      # (1, 2)

to_ratio(from_decimal("0.166667", nearest=False))   # (166667, 1000000)
```

The rule is given [below](#decimal-input).

## The operation set

Everything `rau.py` exports, in the order the paper introduces it. A *register
integer* is a tuple `(a, b)`; a *register fraction* is a tuple of two of them.

| Layer | Functions | Notes |
| --- | --- | --- |
| Integers (Algorithm 1) | `value`, `canonicalize`, `reg_add`, `reg_sub`, `reg_mul` | Formulas (1), (3)–(5); thirteen lines in total. `reg_mul` returns the raw, generally non-canonical product |
| Normalisation (Algorithm 2) | `normalize`, `reg_mul_norm`, `gcd`, `reduce_fraction`, `is_admissible`, `is_normal` | `normalize` works in register space, formula (3d), without evaluating the pair; `reduce_fraction` evaluates the pair, strictly for cancellation, and rejects zero-valued denominators |
| Rationals (Algorithm 3) | `frac_add`, `frac_sub`, `frac_mul`, `frac_div`, `frac_eq` | Formulas (6b), (7a)–(7d); any admissible operands in, normal form out |
| Order | `frac_cmp` | Added in release 1.2.0. Returns −1, 0 or 1 from the two cross-products of (6b); no quotient is formed and nothing is reduced. Denominators of negative value are allowed |
| Powers | `frac_pow` | Added in release 1.3.0. `frac_pow(X, n)` raises an admissible fraction to a whole power `n` by repeated squaring; every product is formula (7c) followed by reduction. A negative exponent turns the base over first. `0` to the power `0` raises `ValueError` |
| Lazy variants | `frac_add_lazy`, `frac_sub_lazy`, `frac_mul_lazy`, `frac_div_lazy` | The same formulas without reduction — the growth studied by `e4`; zero-valued denominators and zero divisors are rejected here too |
| Classical variants (Section 11.4) | `frac_add_opt`, `frac_sub_opt`, `frac_mul_opt`, `frac_div_opt` | Decode the registers, run Knuth's algorithm with input-side cancellation on plain integers, re-encode. They do **not** execute formulas (7a)–(7d) and require operands in normal form |
| Constructors | `from_int`, `from_ratio`, `from_ratio_reduced`, `as_ratio`, `to_ratio` | Interface code, not part of the operation set. `from_ratio` encodes verbatim (unreduced); `from_ratio_reduced` returns normal form, like `Fraction(p, q)` |
| Decimal input | `from_decimal`, `decimal_to_ratio`, `simplest_between` | Interface code, added in release 1.2.0 and not part of the paper. Reads a decimal string as a ratio of integers; see [Decimal input](#decimal-input) |
| Continued fractions | `continued_fraction`, `convergents`, `from_continued_fraction` | Interface code, added in release 1.3.0 and not part of the paper. `continued_fraction(from_ratio(355, 113))` is `[3, 7, 16]`, and `convergents([3, 7, 16])` is `[(3, 1), (22, 7), (355, 113)]` |
| Functions | `frac_abs`, `frac_floor`, `frac_ceil`, `frac_min`, `frac_max`, `frac_gcd`, `frac_lcm`, `frac_sum`, `frac_prod` | Interface code, added in release 1.4.0 and not part of the paper, as are the rows below. `frac_floor` and `frac_ceil` return a Python `int`. `frac_gcd(1/2, 1/3)` is 1/6, the largest fraction of which both are whole multiples. `frac_sum` and `frac_prod` fold an iterable with `frac_add` and `frac_mul` |
| Written out | `expansion`, `factorize`, `frac_factors`, `is_probable_prime` | `expansion(from_ratio(1, 6))` is `(False, 0, [1, 6], 1)`, that is 0.1(6); any base from 2 up. `factorize` is trial division up to a bound and returns the prime powers with whatever composite is left unsplit |
| Linear algebra | `solve_linear`, `determinant`, `inverse` | Gauss–Jordan elimination, every step an operation of Algorithm 3. A singular matrix has determinant 0/1 exactly; `solve_linear` and `inverse` then raise `ValueError` |
| Polynomials | `poly_eval`, `poly_rational_roots` | Coefficients from the highest power down. `poly_eval` is Horner's scheme; `poly_rational_roots` returns every rational root with its multiplicity and the factor that is left |
| Any shape, any rank | `rank`, `null_space`, `solve_general` | Added in release 1.5.0, as are the two rows below. The matrix need not be square. `solve_general(A, b)` returns `None` when the system has no solution, and otherwise one solution, with the free unknowns at 0, and the basis of `null_space(A)`; the solution is unique exactly when that basis is empty |
| Polynomial arithmetic | `poly_add`, `poly_sub`, `poly_mul`, `poly_divmod`, `poly_derivative`, `poly_gcd` | Results carry no leading zeros; the zero polynomial is `[0/1]`. `poly_divmod` returns quotient and remainder; `poly_gcd` has leading coefficient 1, and `poly_gcd(p, poly_derivative(p))` collects the repeated factors of `p` |
| Real roots | `poly_sturm_chain`, `poly_count_real_roots`, `poly_real_roots` | Sturm's theorem on the square-free part. `poly_count_real_roots(p, lo, hi)` counts the distinct real roots in (lo, hi], all of them without the bounds. `poly_real_roots(p, digits=7)` returns each root as a pair of fractions: equal for a rational root, otherwise less than 1/10^digits apart with the root strictly between. Every sign is that of an exact value, so nothing is approximated |

## Decimal input

A register fraction is built from integers, so a decimal has to be read as a
ratio of integers first. This is a reading of the input, done before the
arithmetic; it is not part of the register formalism and not in the paper.

A decimal with `d` digits after the point is exactly `n / 10**d`, and
`from_decimal(text, nearest=False)` returns that ratio. By default
(`nearest=True`) the decimal is taken to be accurate to one unit of its last
digit, which covers both rounding and truncation. The fraction `p/q` of least
denominator in that interval replaces the decimal when

```
q*q <= 10**(d-1)
```

Two distinct fractions with denominators at most `q` differ by more than
`1/q**2`, which under this condition is at least ten units of the last digit,
while the interval is two units wide. So `p/q` is the only fraction of
denominator at most `q` in the interval: the digits given single it out. When
the condition fails, the decimal is kept as written.

| Input | Result | Reason |
| --- | --- | --- |
| `"0.166667"`, `"0.16666"` | 1/6 | rounded or truncated, 36 ≤ 10⁵ and 36 ≤ 10⁴ |
| `"0.3333"` | 1/3 | 9 ≤ 10³ |
| `"-0.6667"` | −2/3 | the sign is carried over |
| `"0.3"` | 3/10 | one digit does not single out 1/3 |
| `"3.14159"` | 314159/100000 | the nearest candidate, 355/113, needs 113² ≤ 10⁴ |
| `"12.125"` | 97/8 | already the simplest fraction in its interval |
| `"0.1(6)"`, `"0.(142857)"`, `"0.(9)"` | 1/6, 1/7, 1 | a repeating block in brackets: an exact value, whatever `nearest` is |

- `from_decimal(text, nearest=True)` returns a register fraction in normal form.
- `decimal_to_ratio(text, nearest=True)` returns the reduced pair `(p, q)` with
  `q > 0`.
- `simplest_between(ln, ld, hn, hd)` returns the fraction of least denominator
  strictly between `ln/ld` and `hn/hd`, for `0 <= ln/ld < hn/hd`, by descent
  along the continued fraction.

The decimal separator may be a point or a comma. A `float` argument raises
`TypeError`: `0.1` as a float is no longer 1/10. A string that is not a decimal,
including one in exponent notation such as `"1e5"`, raises `ValueError`. An
irrational number has no such fraction and can enter only through a rational
approximation: `"3.14159"` is the fraction 314159/100000, not π.

## The demonstration page

`docs/index.html` is a single self-contained file that runs the algorithms in
the browser on `BigInt`; it is served at
<https://rkalendar.github.io/RegisterAlgebra/> and needs no installation. It is
an illustration, not part of the paper, and its JavaScript is a separate
transcription of the algorithms, not `rau.py`.

| Section of the page | What it shows |
| --- | --- |
| Encode an integer | The canonical pair of any integer, with the operations it costs |
| Compute with fractions | One operation on two values, traced step by step: cross-products, formulas (7a)–(7d), evaluation and cancellation by the gcd, with the operation count. The result can be sent back to the first field to continue. The last entry of the operation list compares the two values (`<`, `=`, `>`) from the same cross-products, without a division |
| Chain the operations | A whole expression, such as `(1/3 + 1/6) × 2`, evaluated one operation at a time by Algorithm 3; nothing is rounded between the steps. It accepts `+ − × ÷` (or `*` and `/`), `^` for a power with a whole exponent between −512 and 512, brackets, integers, fractions and decimals, up to 12 operations. A power is computed by repeated squaring and counts as one operation. A value can be named and used again, `a = 1/3; a + a × 2`, and the last part may be a comparison, `1/3 + 1/6 = 1/2`, answered true or false. The expressions of a visit are listed under the field, and the trace can be copied as text or as LaTeX |
| Solve a linear system | Gaussian elimination by Algorithm 3 on a system of up to eight equations, with the same elimination repeated in double precision. On the 8 × 8 Hilbert matrix floating point is off by about 10⁻⁸ in relative terms; the exact solution is the integers it should be. A singular matrix is recognised with certainty: the page then gives its rank and its null space, and for a system says whether there is no solution or infinitely many, with the general solution in free parameters. Lines without a right-hand side are read as a square matrix, and the page gives its determinant and its inverse. With a bar before every right-hand side there may be more or fewer equations than unknowns, and a matrix need not be square: the page then gives its rank and its null space |
| A polynomial | Horner's scheme by Algorithm 3 at a rational point, repeated in double precision, and every rational root with its multiplicity. Beside the root 12 of the polynomial with the roots 1 to 12 floating point gets even the sign wrong. The number of real roots is counted by Sturm's theorem from the signs of exact values, and each real root is enclosed between two rationals: a rational root exactly, any other to seven decimals. Also the derivative, the repeated factors from gcd(p, p′) by Euclid's algorithm, and with a second polynomial the sum, product, quotient with remainder and greatest common divisor |
| The representative matters | Non-canonical pairs, normalisation in register space, and the growth of the raw product |
| Why reduction is not optional | Register size of a harmonic sum with and without reduction |
| Checks running in this page | A reduced version of the validation, about 559,000 checks, run in the visitor's browser |

A decimal typed into the page is read by the rule of the
[previous section](#decimal-input), or exactly as written if that is selected.
A repeating decimal may be typed with its block in brackets, `0.1(6)` or
`0.(142857)`; it is an exact fraction and is read as such in either setting
(`from_decimal` in `rau.py` reads the same notation).
In an expression a fraction written without spaces, `3/4`, is one number, except
directly after a division sign, so that `1 / 2/3` keeps its usual meaning
`(1 ÷ 2) ÷ 3`.

Under an exact result the page writes the value out in other forms:

- **the decimal expansion**, obtained by long division of the two integers after
  the computation is over, with the repeating block in brackets: 1/7 is
  `0.(142857)`, 5/6 is `0.8(3)`;
- **the continued fraction** with its convergents, the record of the Euclidean
  algorithm on the two integers: 355/113 is `[3; 7, 16]` with convergents 3,
  22/7, 355/113. These are the fractions the reading of a decimal chooses from;
- **the binary and hexadecimal expansions**, by the same long division with 2
  or 16 in place of 10: 1/10 is `0.0(0011)` in binary, which is why a double
  cannot hold it;
- **the prime factors** of numerator and denominator, 32/243 as `2^5 / 3^5`,
  for numbers of up to 40 digits. They are found by trial division; a large
  composite factor that it does not reach is shown unsplit;
- **a mixed number and a sum of unit fractions**, where they apply: 17/5 is
  `3 + 2/5` and `3 + 1/3 + 1/15`. The unit fractions are the greedy expansion and
  are left out when it runs past eight terms;
- **the same computation in double precision**, each operand first rounded to
  the nearest double, together with the exact distance between that outcome and
  the true value. For `0.1 + 0.2 − 0.3` the exact value is 0 and the double is
  `5.551115123125783e-17`.

The last line is the only place where the page uses floating point for a
value (the chart is the other use); the register arithmetic above it does not.

In an expression the parts are separated by semicolons. A part that opens with
a name and a single `=` sets a variable; the last part gives the result. It may
be a comparison with `<`, `>`, `=`, `≤`, `≥` or `≠` (also `<=`, `>=`, `!=`), which
is settled by cross-multiplication, as `frac_cmp` does; to compare a lone
variable write `==`. Nothing of the list of earlier expressions is stored once
the page is closed. **Copy as text** and **Copy as LaTeX** put the whole trace,
with the registers of every step, on the clipboard and into a box under the
field; the LaTeX is an `align*` block and needs `amsmath`.

Nine functions stay inside the rationals and may be used anywhere in an
expression: `abs`, `floor`, `ceil`, `num` and `den` take one value; `min`,
`max`, `gcd` and `lcm` take two or more, separated by commas. For fractions
`gcd(1/2, 1/3)` is 1/6, the largest number of which both are whole multiples,
and `lcm(1/2, 1/3)` is 1. Inside a function a decimal is written with a point,
since the comma separates the values.

A sum over a whole index is written `sum(k = 1..20, 1/k^2)` and a product
`prod(k = 1..10, k)`. The terms, up to 200 of them, are formed and accumulated
by Algorithm 3 and count as one step of the trace; the chart of the register
length then has one point for each term, so the growth of a harmonic sum can be
followed term by term.

The page follows the colour scheme of the system; the button at the top
switches between that, dark and light, and the choice is kept in the browser.

Under the trace of an expression a chart follows the length of the longest
register from step to step, once with the reduction of Algorithm 3 and once by
formulas (7a)–(7d) alone. The unreduced registers are not formed past 60,000
bits.

**Copy link** puts the current example into the part of the address after `#`,
so that it can be passed on:
<https://rkalendar.github.io/RegisterAlgebra/#e=0.1+%2B+0.2+%E2%88%92+0.3>
opens the page with that expression evaluated. The fields are `a`, `op`, `b` for
the single operation, `e` for an expression, `s` for a system or a matrix (its
lines joined by semicolons), `p`, `x` and `p2` for the polynomial section, and
`dec=exact` for the reading of decimals.

The last ten expressions are listed under the expression field and are kept
between visits. They are stored in the visitor's own browser and nowhere else;
**Clear** removes them.

## Reproducing the results of the paper

```bash
python3 rau.py                     # runs the worked example of Section 9
python3 reproduce_results.py       # full suite, about four minutes on one core
python3 reproduce_results.py e1 e4 # any subset of the experiments
python3 -m unittest discover tests # fast test suite
```

The suite performs the following, with the seed fixed at `20260713`:

| Experiment | What it establishes |
| --- | --- |
| `e1` | Exhaustive checks over every ordered pair drawn from the 961 register pairs with \|a\|, \|b\| ≤ 15 (923,521 combinations): homomorphism identities (4), (5), register-space normalisation (3d) and the normalised product; the canonical form on every integer in [−10⁵, 10⁵]; the closed forms of Table 3; ring properties of raw pairs — 4,803,343 checks |
| `e2` | Differential testing against Python's exact `fractions.Fraction` on 125,000 random operand sets of 32–256 bits, zero numerators included: Algorithm 3 with normal-form output, the equality predicate (6b), all four lazy operations, re-encoded operands, and the classical variants — 2,250,000 checks |
| `e2t` | Targeted cases: zero-valued denominators such as (3, −2), zero divisors, distinct representatives of zero, equal fractions with different encodings — 29,160 checks |
| `e3` | Literal integer-operation counts of the register operations in the unit-cost model (Table 5) |
| `e4` | Register growth without reduction: Θ(n log n) bits against Θ(n) for the reduced form |
| `e5` | Timings: isolated products by parity class, raw and normalised (Table 10); chains of products under three normalisation policies (Table 11); a chain of rational operations under matched invariants (Table 12). Every measurement is the fastest of three timed loops, repeated in seven independent runs; medians and ranges are reported |

Together, 7,082,503 individual checks, with zero discrepancies. Absolute timings
and, to a lesser degree, ratios depend on the machine; the processor and
interpreter are printed at the head of `e5`. The reference run in `results/`
records the machine on which it was produced.

## Beyond the paper: shifts, masks and machine words

The files in this section were added in release 1.2.0. They are not part of
the manuscript and not in the archive of version 1.1.0: every number in the paper comes
from `rau.py` and `reproduce_results.py`, and Algorithms 1–3 in `rau.py` are
unchanged (the only addition there is the [decimal reader](#decimal-input)). They answer
a follow-up question: how much do bit operations help, and can a register
operation be brought down to a single machine instruction?

**Python: `rau_bits.py`.** Each function returns exactly the pair its
counterpart in `rau.py` returns. Scaling by 2 is a left shift and scaling by 3 a
shift and an addition; halving and parity are `N >> 1` and `N & 1`; and for
canonical operands, whose second registers are 0 or 1, the products `a*d`, `b*c`
and `b*d` become the masks `a & -d`, `c & -b` and `b & d`, so that a single
multiplication remains. Time of the normalised product of two canonical pairs,
relative to native integer multiplication (median of seven runs):

| Operation | 64-bit | 1,024-bit | 16,384-bit |
| --- | --- | --- | --- |
| `reg_mul_norm` (reference, `rau.py`) | 5.40 | 1.56 | 1.06 |
| `reg_mul_canon` (shifts and masks, one multiplication) | 3.85 | 1.37 | 1.05 |
| `reg_mul_via_value` (decode, multiply, encode) | 4.86 | 1.45 | 1.04 |

Masks save about 30% at 64 bits and about 12% at 1,024 bits; at 16,384 bits the
one long multiplication dominates and the variants cannot be told apart.
Replacing only the scalings by 2 and 3 with shifts changes nothing measurable.
`canonicalize_bits` is up to four times faster than `canonicalize`, but that
step is a small fraction of a product.

**C: `rau_word.c`.** Every register is one signed 64-bit word and operand values
stay below 2^30, so that all products fit. Cost per operation in core cycles
(fastest of 15 runs; the three runs made agree to within 0.1 cycle):

| Operation | Throughput, cycles | Latency, cycles |
| --- | --- | --- |
| Native `x * y` | 1.1 | 3.0 |
| Formula (5), then normalisation (3d) | 5.6 | 10.8 |
| Shifts and masks, one multiplication | 3.4 | 7.2 |
| Decode, multiply, encode | 2.4 | 8.1 |
| Native `x + y` | 1.1 | 1.1 |
| Register sum (4), then normalisation (3d) | 2.8 | 2.7 |

Throughput is measured on independent operations, latency on a chain in which
each result is an operand of the next operation. No register operation runs in
one cycle. The best variants remain 2.2 to 2.7 times slower than the native
instruction: the register product contains the same machine multiplication,
preceded and followed by the instructions that encode and decode the pair.
Word-size registers also bound the range, and a chain of raw products overflows
at the sixth squaring of κ(1) = (−1, 1), so only normalised chains are timed.

```bash
python3 bench_bits.py                                        # about four minutes
gcc -O2 -fno-tree-vectorize -o rau_word rau_word.c && ./rau_word   # about one minute, x86-64
```

**C: `rau_frac.c`.** Added in release 1.5.0. Where `rau_word.c` times the
integer operations, this file carries the rest of `rau.py` over to 64-bit
words: Algorithm 3 with reduction, `frac_cmp` and `frac_pow`, and the additions
of versions 1.4 and 1.5 — the functions, `expansion`, prime factors,
`solve_linear`, `determinant`, `inverse`, `poly_eval`, `poly_rational_roots`,
rank, null space and general solution, the arithmetic of polynomials, and the
count and isolation of real roots by Sturm's theorem. It is plain C99
and builds with gcc, clang or MSVC. Every addition and multiplication is
checked: an operation whose exact result does not fit in a word sets an error
flag instead of wrapping around. Until that happens the registers are exactly
those of `rau.py`, which `tests/test_rau_frac.py` verifies on about 8,700 test
vectors. The range ends soon: with the reduction after every addition, the
harmonic number H₄₃ is the last whose computation fits, where `rau.py` has no
limit.

```bash
cc -O2 -o rau_frac rau_frac.c && ./rau_frac                  # self-test, and where the range ends
python3 -m unittest tests.test_rau_frac                      # the C vectors against rau.py
```

The two benchmarks verify their variants against the reference before timing
anything: `rau_word` checks 13.8 million cases against the native result, and
`./rau_word --dump` prints vectors that can be compared with `rau.py`. The
figures above were measured on the machine named at the head of each log in
`results/`. The time-stamp counter of that machine ticks at its nominal rate, so
cycles were obtained by calibration, taking the latency of a native 64-bit
multiplication as 3 cycles; the ratios to native do not depend on that
assumption.

## What this is, and what it is not

Register Algebra is an alternative encoding of ordinary exact arithmetic, not a
faster arithmetic and not a new algebraic structure: in canonical form the pair
(a, b) carries the same information as (⌊N/2⌋, N mod 2). The measurements in
this repository make the trade-offs explicit:

- Register multiplication costs 7 integer multiplications and 2 additions per
  product in the unit-cost model, of which four are products of two registers.
  These are operation counts, not running times: the registers are
  arbitrary-precision integers and every operation costs at least time linear
  in their length. For canonical operands (`b ∈ {0,1}`) only one full-size
  product remains, so at 16,384-bit operands canonical register multiplication
  cannot be distinguished from native multiplication within run-to-run
  variation; for balanced non-canonical operands the cost is four to five times
  native.
- The choice of representative matters. `reg_mul` applied to canonical pairs
  returns a non-canonical pair, and a chain of raw products is not bounded by
  the values it represents: squaring κ(1) = (−1, 1) twenty times with `reg_mul`
  yields a pair that still represents 1 and whose first register has 1,048,576
  bits. Normalising after every product (`reg_mul_norm`) keeps the pair
  canonical at the price of a linear-time step.
- A chain of 2,000 mixed rational operations executed with formulas (7a)–(7d)
  and `reduce_fraction` is about 60× slower than `fractions.Fraction`, because
  the full cross-multiplied pair is reduced at each step. The `*_opt` functions
  come within a factor of about 1.7 of `Fraction`, but they do so by decoding
  the registers and running the classical algorithm on plain integers; they
  measure the cost of the encoding as a storage format, not the speed of the
  register operations.

The value of the formalism is didactic: a small, fully executable example of a
non-injective encoding, its kernel, its canonical representatives and the
field-of-fractions construction — not performance.

## Citing

If you use this code, please cite both the software and the article. GitHub's
"Cite this repository" button renders the entry from `CITATION.cff`.

Software (version 1.1.0, GitHub release `v.1.1.0`):

> Kalendar, R. (2026). *RegisterAlgebra: reference implementation of exact
> register arithmetic* (Version 1.1.0) [Computer software]. Zenodo.
> https://doi.org/10.5281/zenodo.24434511

The DOI above identifies version 1.1.0, the version described in the revised
manuscript; cite it for anything the paper reports. For the additions listed
below, cite the version that contains them, by the DOI given in the table. The
latest is version 1.5.1 (GitHub release `v1.5.1`):

> Kalendar, R. (2026). *RegisterAlgebra: reference implementation of exact
> register arithmetic* (Version 1.5.1) [Computer software]. Zenodo.
> https://doi.org/10.5281/zenodo.21630724

https://doi.org/10.5281/zenodo.21630724 stands for all versions and resolves to
the latest one.

| Version | Released | DOI | What changed |
| --- | --- | --- | --- |
| 1.5.1 | 2026-12-21 | [10.5281/zenodo.21630724](https://doi.org/10.5281/zenodo.21630724) (all versions) | Code unchanged. Added to `tests/test_rau.py`: five tests of the embedding of the ring of raw pairs, (a, b) → (2a, 2a + 3b), into ℤ × ℤ — that it is an injective ring homomorphism whose image, the pairs (x, y) with x even and x ≡ y (mod 3), has index 6; the closed form (A/2, (N − A)/3) of a raw product; the growth of unnormalised chains; the absence of an identity, and the zero divisors. They are not among the checks counted by `reproduce_results.py` |
| 1.5.0 | 2026-12-21 | [10.5281/zenodo.25490895](https://doi.org/10.5281/zenodo.25490895) | Algorithms 1–3 unchanged. Added to `rau.py`: `rank`, `null_space` and `solve_general` for a matrix of any shape and rank; the polynomial arithmetic `poly_add`, `poly_sub`, `poly_mul`, `poly_divmod`, `poly_derivative` and `poly_gcd`; `poly_sturm_chain`, `poly_count_real_roots` and `poly_real_roots`. New file `rau_frac.c`, the rational layer and these additions on 64-bit words with checked overflow. The [demonstration page](#the-demonstration-page) gained rank, null space and the general solution, rectangular systems and matrices, the arithmetic of two polynomials, real roots by Sturm's theorem, links for every section and a history that is kept between visits |
| 1.4.0 | 2026-12-21 | [10.5281/zenodo.25477268](https://doi.org/10.5281/zenodo.25477268) | Algorithms 1–3 unchanged. Added to `rau.py`, so that it is level with the demonstration page: the functions `frac_abs`, `frac_floor`, `frac_ceil`, `frac_min`, `frac_max`, `frac_gcd`, `frac_lcm`, `frac_sum` and `frac_prod`; `expansion` in any base; prime factors; `solve_linear`, `determinant` and `inverse`; `poly_eval` and `poly_rational_roots`. The [demonstration page](#the-demonstration-page) gained binary and hexadecimal expansions, prime factors, functions, sums and products, a chart of register length, linear systems with determinant and inverse, polynomials, and a dark theme |
| 1.3.0 | 2026-12-21 | [10.5281/zenodo.25475297](https://doi.org/10.5281/zenodo.25475297) | Algorithms 1–3 unchanged. Added: `frac_pow`; `continued_fraction`, `convergents` and `from_continued_fraction`. The [demonstration page](#the-demonstration-page) gained whole powers, variables and comparisons inside an expression, the continued fraction, mixed number and unit fractions of a result, the list of earlier expressions, and the trace as text or LaTeX |
| 1.2.0 | 2026-12-21 | [10.5281/zenodo.25473950](https://doi.org/10.5281/zenodo.25473950) | Algorithms 1–3 unchanged. Added: the [decimal reader](#decimal-input), including repeating decimals; `frac_cmp`; the shift-and-mask and machine-word variants of [Beyond the paper](#beyond-the-paper-shifts-masks-and-machine-words). The [demonstration page](#the-demonstration-page) gained decimal input, expressions, comparison, written-out results and example links |
| 1.1.0 | 2026-11-22 | [10.5281/zenodo.24434511](https://doi.org/10.5281/zenodo.24434511) | The version described in the revised manuscript: admissibility by value, normalisation in register space, explicit invariants |
| 1.0.0 | 2026-07-27 | [10.5281/zenodo.21630725](https://doi.org/10.5281/zenodo.21630725) | First archived version |

Releases are also preserved in
[Software Heritage](https://archive.softwareheritage.org/).

## License

MIT — see `LICENSE`.
