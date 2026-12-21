"""rau.py — Reference implementation of the Register Arithmetic Unit (RAU).

Transcription of Algorithms 1-3 of the paper

    "Register Algebra: Numbers as Linear Functions of Two Bases for
     Exact Integer and Rational Arithmetic"  (R. Kalendar, 2026)

A register integer is a pair (a, b) of Python integers with semantic
value  2*a + 3*b   (formula (1)).  A register fraction is a pair (P, Q)
of register pairs with value(Q) != 0, whose semantic value is
value(P)/value(Q); the quotient of numerator by denominator is never
formed (Section 6, "image of division").

The registers are arbitrary-precision integers (Python int), not
fixed-width machine words.  Only integer arithmetic is used: the module
contains no floating-point operation of any kind.  Exact integer
division does occur, in three places: division by 2 in canonicalize and
normalize, the remainder steps of the Euclidean algorithm, and the exact
division by the gcd in reduce_fraction.

Version 1.1 (revision).  Changes with respect to 1.0:
  * a register fraction is admissible only if value(Q) != 0 (previously
    only Q != (0, 0) was excluded); every entry point enforces this and
    raises ZeroDivisionError otherwise, including the lazy variants;
  * normalize works in register space (formula (3d)) and no longer
    evaluates the pair; reg_mul_norm is the normalised product of Table 3;
  * the input/output invariants of every rational operation are stated
    explicitly, and from_ratio_reduced builds a fraction in normal form.

Version 1.2.  Additions with respect to 1.1; Algorithms 1-3 are unchanged
and every number reported in the paper is still produced by the same code:
  * decimal_to_ratio, from_decimal and simplest_between read a decimal
    string as a ratio of integers, "0.166667" as 1/6, and a decimal with
    its repeating block in brackets, "0.1(6)", exactly;
  * frac_cmp orders two admissible fractions from the cross-products of
    relation (6b).
These additions are interface code and are not described in the paper.

Version 1.3.  Additions with respect to 1.2, likewise outside the paper:
  * frac_pow raises an admissible fraction to a whole power by repeated
    squaring, every product being formula (7c);
  * continued_fraction, convergents and from_continued_fraction pass
    between a register fraction and its continued fraction.  The first of
    them runs the Euclidean algorithm on the two evaluated integers, a
    fourth place where exact integer division occurs.

Version 1.4.  Additions with respect to 1.3, likewise outside the paper;
they bring the module level with the demonstration page:
  * frac_abs, frac_floor, frac_ceil, frac_min, frac_max, frac_gcd and
    frac_lcm; frac_sum and frac_prod over an iterable of fractions;
  * expansion writes a fraction out in a base, with its repeating block;
  * factorize, frac_factors and is_probable_prime give prime factors by
    trial division;
  * solve_linear, determinant and inverse carry out Gaussian elimination
    with the operations of Algorithm 3;
  * poly_eval evaluates a polynomial by Horner's scheme and
    poly_rational_roots finds its rational roots with their multiplicities.
These work on the evaluated integers wherever the page does (floor, long
division, trial division), which adds further exact integer divisions; there
is still no floating-point operation in the module.

Version 1.5.  Additions with respect to 1.4, likewise outside the paper:
  * rank, null_space and solve_general treat a matrix of any shape and any
    rank: no solution, exactly one, or one solution and a basis of the rest;
  * poly_add, poly_sub, poly_mul, poly_divmod, poly_derivative and poly_gcd
    are the arithmetic of polynomials with register fractions as
    coefficients;
  * poly_sturm_chain, poly_count_real_roots and poly_real_roots count the
    real roots of a polynomial by Sturm's theorem and enclose each of them
    between two fractions.

Supplementary Material S1.  Requires Python >= 3.8; no dependencies.
"""

# --------------------------------------------------------------------------
# Algorithm 1 — fundamental operations on register integers  (Section 8.1)
# --------------------------------------------------------------------------
# The lines marked with  #core  constitute the complete operation set of
# the integer layer (cf. Table 8).

def value(R):                                            # formula (1)  #core
    return 2 * R[0] + 3 * R[1]                                          #core

def canonicalize(N):                                     # formula (3c) #core
    q, r = divmod(N, 2)                # N = 2q + r,  r in {0, 1}       #core
    return (q - r, r)                  # kappa(N) = (q - r, r)          #core

def reg_add(X, Y):                                       # formula (4)  #core
    return (X[0] + Y[0], X[1] + Y[1])                                   #core

def reg_sub(X, Y):                                                      #core
    return (X[0] - Y[0], X[1] - Y[1])                                   #core

def reg_mul(X, Y):                                       # formula (5)  #core
    """Raw product.  The result is in general NOT canonical, even when
    both operands are (Section 5.3)."""
    a1, b1 = X
    a2, b2 = Y
    return (2 * a1 * a2, 2 * (a1 * b2 + b1 * a2) + 3 * b1 * b2)         #core


# --------------------------------------------------------------------------
# Algorithm 2 — normalisation and GCD reduction  (Section 8.2)
# --------------------------------------------------------------------------

def normalize(R):                                        # formula (3d)
    """Canonical representative of the class of R, computed in register
    space:  (a, b) -> (a + 3k, b - 2k)  with  k = floor(b / 2).

    Equal to canonicalize(value(R)) (Proposition 2), but the pair is never
    evaluated: one halving of b, one scaling by 3 and one addition.
    """
    k, r = divmod(R[1], 2)
    return (R[0] + 3 * k, r)

def reg_mul_norm(X, Y):
    """Normalised product: normalize(reg_mul(X, Y)).  Canonical output for
    arbitrary operands; for canonical operands it agrees with the closed
    forms of Table 3."""
    return normalize(reg_mul(X, Y))

from math import gcd as _gcd    # C-implemented Euclidean gcd — the same
                                 # primitive Fraction uses, so benchmarks
                                 # isolate the register-layer overhead.

def gcd(x, y):
    """Euclidean algorithm (explicit loop, as spelled in Algorithm 2)."""
    x = abs(x); y = abs(y)
    while y != 0:
        x, y = y, x % y
    return x

def is_admissible(X):
    """A register fraction (P, Q) is admissible iff value(Q) != 0.

    Q != (0, 0) is NOT sufficient: every pair (3k, -2k) has value zero.
    """
    return value(X[1]) != 0

def _require_admissible(X):
    if value(X[1]) == 0:
        raise ZeroDivisionError("register fraction with a zero-valued denominator")

def reduce_fraction(P, Q):
    """Normal form of the admissible register fraction P/Q.

    Input : any register pairs P, Q with value(Q) != 0.
    Output: (P', Q') with P', Q' canonical, gcd(value(P'), value(Q')) = 1
            and value(Q') > 0.  Zero is returned as (0, 0)/(-1, 1) = 0/1.

    The integer values are evaluated here, strictly for cancellation.
    """
    num = value(P)
    den = value(Q)
    if den == 0:
        raise ZeroDivisionError("register fraction with a zero-valued denominator")
    g = _gcd(num, den)                # g >= 1 because den != 0
    if den < 0:                       # positive-denominator convention
        g = -g
    return (canonicalize(num // g), canonicalize(den // g))

def is_normal(X):
    """True iff X is in the normal form produced by reduce_fraction."""
    P, Q = X
    p, q = value(P), value(Q)
    return (P[1] in (0, 1) and Q[1] in (0, 1) and q > 0 and _gcd(p, q) == 1)


# --------------------------------------------------------------------------
# Algorithm 3 — rational arithmetic over register fractions  (Section 8.3)
# --------------------------------------------------------------------------
# A register fraction is represented as the pair (P, Q) of register pairs.
#
# Invariants of the three families of operations:
#
#   frac_*       input : any admissible fractions, any representatives
#                output: normal form (reduced, canonical, denominator > 0)
#   frac_*_lazy  input : any admissible fractions, any representatives
#                output: admissible, NOT reduced and NOT canonical in general
#   frac_*_opt   input : normal form (required)
#                output: normal form
#
# All of them raise ZeroDivisionError on a zero-valued denominator and on
# division by a zero-valued fraction.

def frac_add(X, Y):                                      # formula (7a)
    num = reg_add(reg_mul(X[0], Y[1]), reg_mul(Y[0], X[1]))
    den = reg_mul(X[1], Y[1])
    return reduce_fraction(num, den)

def frac_sub(X, Y):                                      # formula (7b)
    num = reg_sub(reg_mul(X[0], Y[1]), reg_mul(Y[0], X[1]))
    den = reg_mul(X[1], Y[1])
    return reduce_fraction(num, den)

def frac_mul(X, Y):                                      # formula (7c)
    return reduce_fraction(reg_mul(X[0], Y[0]), reg_mul(X[1], Y[1]))

def frac_div(X, Y):                                      # formula (7d)
    _require_admissible(Y)            # Y.Q moves to the numerator, so it
    if value(Y[0]) == 0:              # must be checked here explicitly
        raise ZeroDivisionError("division by a zero-valued register fraction")
    return reduce_fraction(reg_mul(X[0], Y[1]), reg_mul(X[1], Y[0]))

def frac_eq(X, Y):                                       # relation (6b)
    """Equality of values by cross-multiplication; no quotient is formed.

    Defined on admissible fractions only: on that domain the relation is
    an equivalence, whereas a zero-valued denominator would break
    transitivity (0/Q with value(Q) = 0 would equal every fraction).
    """
    _require_admissible(X); _require_admissible(Y)
    return value(reg_mul(X[0], Y[1])) == value(reg_mul(X[1], Y[0]))

def frac_cmp(X, Y):
    """Order of two admissible fractions: -1, 0 or 1 for X < Y, X = Y, X > Y.

    The same two cross-products as in relation (6b).  Their difference has
    the sign of X - Y when the two denominators have values of the same
    sign, and the opposite sign otherwise.  No quotient is formed and
    nothing is reduced.  frac_cmp(X, Y) == 0 exactly when frac_eq(X, Y).
    """
    _require_admissible(X); _require_admissible(Y)
    d = value(reg_mul(X[0], Y[1])) - value(reg_mul(Y[0], X[1]))
    s = (d > 0) - (d < 0)
    return -s if (value(X[1]) < 0) != (value(Y[1]) < 0) else s

def frac_pow(X, n):
    """X to the whole power n, in normal form.

    Binary exponentiation: about log2 |n| squarings and at most as many
    further multiplications, each of them frac_mul, that is formula (7c)
    followed by reduce_fraction.  A negative exponent turns the base over
    first, which exchanges the two register pairs and costs no arithmetic.

    n must be an int.  frac_pow(X, 0) is 1/1 for every X of non-zero value;
    0 to the power 0 is refused with ValueError, and a negative power of a
    zero-valued fraction with ZeroDivisionError.
    """
    if isinstance(n, bool) or not isinstance(n, int):
        raise TypeError("the exponent must be an int")
    _require_admissible(X)
    if value(X[0]) == 0:
        if n == 0:
            raise ValueError("0 to the power 0 is not defined")
        if n < 0:
            raise ZeroDivisionError("negative power of a zero-valued register fraction")
    base = (X[1], X[0]) if n < 0 else X
    n = abs(n)
    if n == 0:
        return (canonicalize(1), canonicalize(1))
    R = reduce_fraction(base[0], base[1])
    for bit in bin(n)[3:]:            # the binary digits after the leading 1
        R = frac_mul(R, R)
        if bit == "1":
            R = frac_mul(R, base)
    return R

# ---- lazy variants: formulas (7a)-(7d) without reduce_fraction ----------

def frac_add_lazy(X, Y):
    _require_admissible(X); _require_admissible(Y)
    return (reg_add(reg_mul(X[0], Y[1]), reg_mul(Y[0], X[1])),
            reg_mul(X[1], Y[1]))

def frac_sub_lazy(X, Y):
    _require_admissible(X); _require_admissible(Y)
    return (reg_sub(reg_mul(X[0], Y[1]), reg_mul(Y[0], X[1])),
            reg_mul(X[1], Y[1]))

def frac_mul_lazy(X, Y):
    _require_admissible(X); _require_admissible(Y)
    return (reg_mul(X[0], Y[0]), reg_mul(X[1], Y[1]))

def frac_div_lazy(X, Y):
    _require_admissible(X); _require_admissible(Y)
    if value(Y[0]) == 0:
        raise ZeroDivisionError("division by a zero-valued register fraction")
    return (reg_mul(X[0], Y[1]), reg_mul(X[1], Y[0]))


# --------------------------------------------------------------------------
# Convenience constructors (interface code, not part of the operation set)
# --------------------------------------------------------------------------

def from_int(n):
    """Encode a Python integer as a canonical register pair."""
    return canonicalize(n)

def from_ratio(p, q):
    """Encode p/q verbatim as an admissible register fraction (image of
    division).  The registers are canonical; the fraction is NOT reduced
    and the sign of q is kept."""
    if q == 0:
        raise ZeroDivisionError("zero denominator")
    return (canonicalize(p), canonicalize(q))

def from_ratio_reduced(p, q):
    """Encode p/q in normal form (reduced, denominator > 0), i.e. with the
    same construction-time invariant as fractions.Fraction(p, q)."""
    if q == 0:
        raise ZeroDivisionError("zero denominator")
    return reduce_fraction(canonicalize(p), canonicalize(q))

def as_ratio(X):
    """(numerator, denominator) exactly as stored — no reduction."""
    return value(X[0]), value(X[1])

def to_ratio(X):
    """(numerator, denominator) of a register fraction, reduced."""
    P, Q = reduce_fraction(X[0], X[1])
    return value(P), value(Q)

# ---- continued fractions -------------------------------------------------
# The continued fraction of p/q is the record of the Euclidean algorithm on
# p and q, the same remainder steps that reduce_fraction spends on the gcd.
# Its convergents are the best approximations of p/q by fractions of smaller
# denominator, and they are the fractions simplest_between chooses from.

def continued_fraction(X):
    """The continued fraction [a0; a1, a2, ...] of an admissible fraction.

    Returns the list of partial quotients of the reduced value, with floor
    division: a0 may be negative, every later term is >= 1, and the last
    term of a list of two or more is >= 2 (the short form).  A fraction of
    integer value gives a list of one term.
    """
    p, q = to_ratio(X)                # reduced, q > 0
    terms = []
    while q:
        a, r = divmod(p, q)
        terms.append(a)
        p, q = q, r
    return terms

def convergents(terms):
    """The convergents (h, k) of [a0; a1, a2, ...], each in lowest terms.

    terms is a non-empty sequence of ints with every term after the first
    >= 1.  Consecutive convergents satisfy h_i k_(i-1) - h_(i-1) k_i = +-1,
    and the last one is the value of the whole continued fraction.
    """
    terms = list(terms)
    if not terms:
        raise ValueError("a continued fraction needs at least one term")
    for i, a in enumerate(terms):
        if isinstance(a, bool) or not isinstance(a, int):
            raise TypeError("the terms of a continued fraction must be ints")
        if i and a < 1:
            raise ValueError("every term after the first must be at least 1")
    h0, k0, h1, k1 = 1, 0, terms[0], 1
    out = [(h1, k1)]
    for a in terms[1:]:
        h0, h1 = h1, a * h1 + h0
        k0, k1 = k1, a * k1 + k0
        out.append((h1, k1))
    return out

def from_continued_fraction(terms):
    """The register fraction, in normal form, with the given continued fraction."""
    return from_ratio_reduced(*convergents(terms)[-1])

# ---- decimal input -------------------------------------------------------
# A register fraction is built from integers, so a decimal such as
# "0.166667" (typically the printed result of an earlier computation) has
# to be read as a ratio of integers before it enters the arithmetic.  This
# is a reading of the input and not part of the register formalism.  The
# decimal is taken as a *string*: no floating-point value is ever formed.

def simplest_between(ln, ld, hn, hd):
    """The fraction of least denominator strictly between ln/ld and hn/hd.

    Requires 0 <= ln/ld < hn/hd.  Continued-fraction (Stern-Brocot)
    descent: an integer inside the interval wins; otherwise the integer
    part is common to both ends and the search continues on the
    reciprocals of the two remainders.  Returns (p, q) in lowest terms.
    """
    parts = []
    while True:
        fl = ln // ld
        if (fl + 1) * hd < hn:                # an integer lies inside
            p, q = fl + 1, 1
            break
        r1, r2 = ln - fl * ld, hn - fl * hd   # lo = fl + r1/ld, hi = fl + r2/hd
        if r1 == 0:                           # lo is an integer: fl + 1/t
            t = hd // r2 + 1
            p, q = fl * t + 1, t
            break
        parts.append(fl)
        ln, ld, hn, hd = hd, r2, ld, r1
    for fl in reversed(parts):
        p, q = fl * p + q, p
    return p, q

def decimal_to_ratio(text, nearest=True):
    """Read a decimal string as a ratio of integers (p, q), q > 0, reduced.

    A decimal with d digits after the point is exactly n / 10**d.  With
    nearest=False that ratio is returned.  With nearest=True the decimal
    is taken to be accurate to one unit of its last digit (which covers
    both rounding and truncation), and the fraction p/q of least
    denominator in that interval replaces it when  q*q <= 10**(d-1).
    Under that condition p/q is the only fraction of denominator <= q in
    the interval, so the digits given do single it out; otherwise the
    decimal is kept as written.

        "0.166667" -> (1, 6)      "0.3"     -> (3, 10)
        "0.3333"   -> (1, 3)      "3.14159" -> (314159, 100000)

    A repeating decimal is written with its repeating block in brackets.
    With s digits a before the block and L digits b in it, i.a(b) is
    exactly (i*10**s + a + b/(10**L - 1)) / 10**s; no interval and no
    choice are involved, so `nearest` has no effect on it.

        "0.1(6)" -> (1, 6)        "0.(142857)" -> (1, 7)        "0.(9)" -> (1, 1)

    The decimal separator may be a point or a comma.
    """
    if not isinstance(text, str):
        raise TypeError("the decimal must be given as a string, not as a float")
    s = "".join(text.split()).replace(",", ".")
    neg = s.startswith("-")
    body, rep = s.lstrip("+-"), None
    if body.endswith(")") and "(" in body:                 # i.a(b)
        body, _, rep = body[:-1].partition("(")
    whole, sep, frac = body.partition(".")
    digits = whole + frac + (rep or "")
    if (s[:1] in "+-" and s[1:2] in ("+", "-")) or not digits \
            or (sep and not frac and rep is None) \
            or (rep is not None and (not sep or not rep)) \
            or not digits.isascii() or not digits.isdigit():
        raise ValueError("not a decimal number: %r" % (text,))
    if rep is not None:
        D, N = 10 ** len(frac), 10 ** len(rep) - 1
        n = int(whole + frac or "0") * N + int(rep)
        g = _gcd(n, D * N)
        return (-n if neg else n) // g, D * N // g
    d = len(frac)
    D = 10 ** d
    n = int(whole + frac)
    g = _gcd(n, D)
    p, q = n // g, D // g
    if nearest and n != 0:
        sp, sq = simplest_between(n - 1, D, n + 1, D)
        if sq < q and 10 * sq * sq <= D:
            p, q = sp, sq
    return (-p if neg else p), q

def from_decimal(text, nearest=True):
    """Encode a decimal string as a register fraction; see decimal_to_ratio."""
    return from_ratio(*decimal_to_ratio(text, nearest))


# --------------------------------------------------------------------------
# Classical rational arithmetic behind a register interface (Section 11.4)
# --------------------------------------------------------------------------
# These functions do NOT execute formulas (7a)-(7d).  They decode the four
# registers with value(), run the classical integer algorithm with gcd
# cancellation on the *inputs* (Knuth, TAOCP vol. 2, sec. 4.5.1 [11]) and
# re-encode the result with canonicalize().  They are included to measure
# what the register encoding costs on top of the classical algorithm.
#
# Precondition: both operands in normal form (as returned by
# from_ratio_reduced, reduce_fraction or any frac_* / frac_*_opt call).
# For operands that are not reduced the result has the correct value but
# need not be reduced: 2/4 + 1/3 would be returned as 10/12.

def frac_add_opt(X, Y, _sub=False):
    p1, q1 = value(X[0]), value(X[1])
    p2, q2 = value(Y[0]), value(Y[1])
    if q1 == 0 or q2 == 0:
        raise ZeroDivisionError("register fraction with a zero-valued denominator")
    g = _gcd(q1, q2)
    if g == 1:
        num, den = p1 * q2 + (-p2 if _sub else p2) * q1, q1 * q2
    else:
        t = p1 * (q2 // g) + (-p2 if _sub else p2) * (q1 // g)
        g2 = _gcd(t, g)
        num, den = t // g2, (q1 // g) * (q2 // g2)
    if den < 0:
        num, den = -num, -den
    return (canonicalize(num), canonicalize(den))

def frac_sub_opt(X, Y):
    return frac_add_opt(X, Y, _sub=True)

def frac_mul_opt(X, Y):
    p1, q1 = value(X[0]), value(X[1])
    p2, q2 = value(Y[0]), value(Y[1])
    if q1 == 0 or q2 == 0:
        raise ZeroDivisionError("register fraction with a zero-valued denominator")
    g1 = _gcd(p1, q2); g2 = _gcd(p2, q1)
    num = (p1 // g1) * (p2 // g2)
    den = (q1 // g2) * (q2 // g1)
    if den < 0:
        num, den = -num, -den
    return (canonicalize(num), canonicalize(den))

def frac_div_opt(X, Y):
    _require_admissible(Y)
    if value(Y[0]) == 0:
        raise ZeroDivisionError("division by a zero-valued register fraction")
    return frac_mul_opt(X, (Y[1], Y[0]))


# --------------------------------------------------------------------------
# Applications (version 1.4; interface code, not described in the paper)
# --------------------------------------------------------------------------
# Everything in this section is built from the four operations of
# Algorithm 3 and the order relation, or works on the two integers of a
# reduced fraction.  It is what the demonstration page offers beyond the
# paper.  Results are register fractions in normal form unless stated.

_ZERO = (canonicalize(0), canonicalize(1))
_ONE = (canonicalize(1), canonicalize(1))

def _is_int(n):
    return isinstance(n, int) and not isinstance(n, bool)

# ---- functions that stay inside the rationals ----------------------------

def frac_abs(X):
    """The absolute value of an admissible fraction."""
    p, q = to_ratio(X)
    return (canonicalize(abs(p)), canonicalize(q))

def frac_floor(X):
    """The largest integer not above X, as a Python int."""
    p, q = to_ratio(X)                # q > 0
    return p // q

def frac_ceil(X):
    """The smallest integer not below X, as a Python int."""
    p, q = to_ratio(X)
    return -((-p) // q)

def frac_min(X, Y, *more):
    """The smallest of two or more admissible fractions, by frac_cmp."""
    best = X
    for Z in (Y,) + more:
        if frac_cmp(Z, best) < 0:
            best = Z
    return reduce_fraction(best[0], best[1])

def frac_max(X, Y, *more):
    """The largest of two or more admissible fractions, by frac_cmp."""
    best = X
    for Z in (Y,) + more:
        if frac_cmp(Z, best) > 0:
            best = Z
    return reduce_fraction(best[0], best[1])

def frac_gcd(X, Y, *more):
    """The largest fraction of which every argument is a whole multiple.

    gcd(p1/q1, p2/q2) = gcd(p1 q2, p2 q1) / (q1 q2); for integers this is
    the usual greatest common divisor.  The result is never negative, and
    it is zero only when every argument is zero.
    """
    p, q = to_ratio(X)
    for Z in (Y,) + more:
        p2, q2 = to_ratio(Z)
        p, q = to_ratio(from_ratio(_gcd(p * q2, p2 * q), q * q2))
    return from_ratio_reduced(abs(p), q)

def frac_lcm(X, Y, *more):
    """The smallest non-negative fraction that is a whole multiple of every
    argument: lcm(p1/q1, p2/q2) = lcm(p1 q2, p2 q1) / (q1 q2).  It is zero
    as soon as one argument is zero."""
    p, q = to_ratio(X)
    for Z in (Y,) + more:
        p2, q2 = to_ratio(Z)
        x, y = abs(p * q2), abs(p2 * q)
        g = _gcd(x, y)
        p, q = to_ratio(from_ratio(0 if g == 0 else x // g * y, q * q2))
    return from_ratio_reduced(abs(p), q)

def frac_sum(terms):
    """The sum of an iterable of admissible fractions; 0/1 when it is empty.
    Every addition is frac_add, formula (7a) followed by the reduction."""
    R = _ZERO
    for X in terms:
        R = frac_add(R, X)
    return R

def frac_prod(terms):
    """The product of an iterable of admissible fractions; 1/1 when it is
    empty.  Every multiplication is frac_mul, formula (7c) and reduction."""
    R = _ONE
    for X in terms:
        R = frac_mul(R, X)
    return R

# ---- a fraction written out in a base ------------------------------------

def expansion(X, base=10, limit=4000):
    """The digits of an admissible fraction in the given base, by long
    division of its two integers.

    Returns (negative, whole, digits, period): the sign, the integer part of
    the absolute value, the digits after the point as a list of ints, and
    the number of digits at the end of that list which repeat for ever.
    period is 0 when the expansion ends, and None when no repetition was
    found within limit digits (the list then holds the first limit digits).
    expansion(from_ratio(1, 6)) is (False, 0, [1, 6], 1), that is 0.1(6).
    """
    if not _is_int(base) or base < 2:
        raise ValueError("the base must be an int, at least 2")
    p, q = to_ratio(X)
    negative, p = p < 0, abs(p)
    whole, r = divmod(p, q)
    digits, seen = [], {}
    while r and r not in seen and len(digits) < limit:
        seen[r] = len(digits)
        d, r = divmod(r * base, q)
        digits.append(d)
    period = 0 if r == 0 else len(digits) - seen[r] if r in seen else None
    return negative, whole, digits, period

# ---- prime factors -------------------------------------------------------

_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)

def is_probable_prime(n):
    """Miller-Rabin test with the first thirteen primes as bases.  The
    answer is proved for n < 3 317 044 064 679 887 385 961 981; above that
    a True is a prime with overwhelming probability, and a False is certain."""
    if n < 2:
        return False
    for p in _MR_BASES:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2; s += 1
    for a in _MR_BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

def factorize(n, bound=1000000):
    """Prime factors of an integer n >= 1 by trial division up to bound.

    Returns (factors, rest): factors is a list of (prime, exponent) in
    increasing order of the primes, and rest is 1, or a composite number
    that trial division up to bound did not split.  n is always the
    product of the prime powers and rest.
    """
    if not _is_int(n) or n < 1:
        raise ValueError("factorize needs an int, at least 1")
    factors, d = [], 2
    while d * d <= n and d <= bound:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d; e += 1
            factors.append((d, e))
        d += 1 if d == 2 else 2
    if n == 1:
        return factors, 1
    if d * d > n or is_probable_prime(n):
        factors.append((n, 1))
        return factors, 1
    return factors, n

def frac_factors(X, bound=1000000):
    """The prime factorisation of a fraction of non-zero value.

    Returns (sign, factors, rest): factors is a list of (prime, exponent)
    with negative exponents for the primes of the denominator, and rest is
    the pair of unsplit composites left in numerator and denominator, (1, 1)
    when the factorisation is complete.  32/243 gives (1, [(2, 5), (3, -5)],
    (1, 1)).
    """
    p, q = to_ratio(X)
    if p == 0:
        raise ValueError("zero has no prime factorisation")
    top, rest_p = factorize(abs(p), bound)
    low, rest_q = factorize(q, bound)
    factors = sorted(top + [(prime, -e) for prime, e in low])
    return (1 if p > 0 else -1), factors, (rest_p, rest_q)

# ---- linear systems, determinants and inverses ---------------------------

def _eliminate(M, n):
    """Gauss-Jordan elimination, in place, on the rows of M (lists of
    register fractions with at least n entries): the first n columns become
    the identity matrix.  Returns the determinant of that n x n block, or
    None when it is singular.

    A pivot is the first entry of its column whose value is not zero; with
    exact arithmetic no larger one is needed.  The determinant is the
    product of the pivots, negated once for every exchange of rows.
    """
    det, odd = _ONE, False
    for k in range(n):
        pr = next((i for i in range(k, n) if value(M[i][k][0]) != 0), None)
        if pr is None:
            return None
        if pr != k:
            M[k], M[pr] = M[pr], M[k]
            odd = not odd
        piv = M[k][k]
        det = frac_mul(det, piv)
        M[k] = [frac_div(c, piv) for c in M[k]]
        for i in range(n):
            if i != k and value(M[i][k][0]) != 0:
                f = M[i][k]
                M[i] = [frac_sub(c, frac_mul(f, m)) for c, m in zip(M[i], M[k])]
    return frac_sub(_ZERO, det) if odd else det

def _square(A):
    rows = [[reduce_fraction(c[0], c[1]) for c in row] for row in A]
    if not rows or any(len(row) != len(rows) for row in rows):
        raise ValueError("a square matrix is needed: n rows of n register fractions")
    return rows

def solve_linear(A, b):
    """The solution x of A x = b as a list of register fractions.

    A is a list of n rows of n admissible fractions and b a list of n.
    Every operation of the elimination is one of Algorithm 3, so the
    solution is exact.  ValueError when A is singular: the system then has
    either no solution or infinitely many.
    """
    M = _square(A)
    b = [reduce_fraction(c[0], c[1]) for c in b]
    if len(b) != len(M):
        raise ValueError("the right-hand side needs one entry for every row")
    M = [row + [c] for row, c in zip(M, b)]
    if _eliminate(M, len(M)) is None:
        raise ValueError("the matrix is singular")
    return [row[-1] for row in M]

def determinant(A):
    """The determinant of a square matrix of admissible fractions.  A
    singular matrix gives 0/1, and this is certain: a pivot has the value
    zero exactly or not at all."""
    M = _square(A)
    det = _eliminate(M, len(M))
    return _ZERO if det is None else det

def inverse(A):
    """The inverse of a square matrix of admissible fractions, as a list of
    rows.  ValueError when the matrix is singular."""
    M = _square(A)
    n = len(M)
    M = [row + [_ONE if i == j else _ZERO for j in range(n)] for i, row in enumerate(M)]
    if _eliminate(M, n) is None:
        raise ValueError("the matrix is singular")
    return [row[n:] for row in M]

# ---- polynomials ---------------------------------------------------------
# A polynomial is the list of its coefficients, register fractions, from the
# highest power down: [2, -3, -11, 6] stands for 2x^3 - 3x^2 - 11x + 6.

def _horner(coeffs, x):
    """The running values of Horner's scheme; the last one is p(x), and the
    ones before it are the coefficients of the quotient by (x - x0)."""
    rows = [reduce_fraction(coeffs[0][0], coeffs[0][1])]
    for c in coeffs[1:]:
        rows.append(frac_add(frac_mul(rows[-1], x), c))
    return rows

def poly_eval(coeffs, x):
    """p(x) by Horner's scheme: one frac_mul and one frac_add for each
    coefficient after the first."""
    coeffs = list(coeffs)
    if not coeffs:
        raise ValueError("a polynomial needs at least one coefficient")
    return _horner(coeffs, x)[-1]

def _whole(ratios):
    """Integers proportional to the given ratios, without a common divisor."""
    L = 1
    for _, q in ratios:
        L = L // _gcd(L, q) * q
    ints = [p * (L // q) for p, q in ratios]
    g = 0
    for v in ints:
        g = _gcd(g, v)
    return [v // g for v in ints] if g else ints

def _divisors(n):
    factors, rest = factorize(n)
    if rest != 1:
        raise ValueError("a coefficient is too large to be split into prime factors")
    out = [1]
    for p, e in factors:
        out = [d * p ** i for i in range(e + 1) for d in out]
    return sorted(out)

def poly_rational_roots(coeffs):
    """Every rational root of a polynomial, with its multiplicity.

    Returns (roots, rest).  roots is a list of (X, m): a root as a register
    fraction in normal form and its multiplicity.  rest is the factor that
    is left once the roots are divided out, as a list of integers without a
    common divisor and with a positive leading one, highest power first; it
    has no rational root, and it is [1] when the polynomial splits into
    linear factors over the rationals.

    Once the coefficients are made whole, a root p/q in lowest terms has p
    dividing the constant term and q dividing the leading coefficient.
    Every such candidate is tried by Horner's scheme; it is a root exactly
    when the value is zero, and a root found is divided out and tried again.
    """
    ints = _whole([to_ratio(c) for c in coeffs])
    while len(ints) > 1 and ints[0] == 0:
        ints = ints[1:]                # leading zeros carry no degree
    if not ints or ints[0] == 0:
        raise ValueError("the zero polynomial has every number as a root")
    roots, zero = [], 0
    while len(ints) > 1 and ints[-1] == 0:
        ints = ints[:-1]; zero += 1
    if zero:
        roots.append((_ZERO, zero))
    cur = [from_ratio(v, 1) for v in ints]
    if len(ints) > 1:
        for p in _divisors(abs(ints[-1])):
            for q in _divisors(abs(ints[0])):
                if _gcd(p, q) != 1:
                    continue
                for sp in (p, -p):
                    x, m = from_ratio(sp, q), 0
                    while len(cur) > 1:
                        rows = _horner(cur, x)
                        if value(rows[-1][0]) != 0:
                            break
                        m += 1
                        cur = rows[:-1]
                    if m:
                        roots.append((x, m))
    rest = _whole([to_ratio(c) for c in cur])
    if rest[0] < 0:
        rest = [-v for v in rest]
    return roots, rest


# --------------------------------------------------------------------------
# Applications, continued (version 1.5; interface code, not in the paper)
# --------------------------------------------------------------------------

# ---- rank, null space and the general solution ---------------------------

def _rectangle(A):
    rows = [[reduce_fraction(c[0], c[1]) for c in row] for row in A]
    if not rows or not rows[0] or any(len(row) != len(rows[0]) for row in rows):
        raise ValueError("a matrix is needed: rows of equal length, each with at least one register fraction")
    return rows

def _reduce(M, nc):
    """Bring the rows of M, in place, to reduced row echelon form over the
    first nc columns, and return the pivot columns in order: row i of the
    result has its leading 1 in column pivots[i], and the rows after the
    last pivot are zero in the first nc columns.

    A column in which no row from the current one down has a non-zero value
    is passed over; it belongs to a free unknown.
    """
    pivots = []
    for k in range(nc):
        rk = len(pivots)
        pr = next((i for i in range(rk, len(M)) if value(M[i][k][0]) != 0), None)
        if pr is None:
            continue
        M[rk], M[pr] = M[pr], M[rk]
        piv = M[rk][k]
        M[rk] = [frac_div(c, piv) for c in M[rk]]
        for i in range(len(M)):
            if i != rk and value(M[i][k][0]) != 0:
                f = M[i][k]
                M[i] = [frac_sub(c, frac_mul(f, m)) for c, m in zip(M[i], M[rk])]
        pivots.append(k)
    return pivots

def _kernel(M, pivots, nc):
    """One vector for every column without a pivot: 1 in that place and, in
    the place of each pivot column, the entry of the free column in that
    pivot's row with its sign changed."""
    out = []
    for f in (k for k in range(nc) if k not in pivots):
        v = [_ZERO] * nc
        v[f] = _ONE
        for i, p in enumerate(pivots):
            if p < f:
                v[p] = frac_sub(_ZERO, M[i][f])
        out.append(v)
    return out

def rank(A):
    """The rank of a matrix of admissible fractions, of any shape: the number
    of pivots of the elimination.  It is exact, because a pivot has the
    value zero exactly or not at all."""
    M = _rectangle(A)
    return len(_reduce(M, len(M[0])))

def null_space(A):
    """A basis of the solutions of A x = 0, as a list of vectors (lists of
    register fractions).  It has as many vectors as A has columns less its
    rank, and is empty when only x = 0 solves the system."""
    M = _rectangle(A)
    nc = len(M[0])
    return _kernel(M, _reduce(M, nc), nc)

def solve_general(A, b):
    """Every solution of A x = b, for a matrix of any shape and any rank.

    Returns None when the system has no solution, and otherwise (x0, basis):
    one solution x0, in which the free unknowns are 0, and the basis of
    null_space(A).  The solutions are x0 plus any combination of the basis;
    the solution is unique exactly when the basis is empty.
    """
    M = _rectangle(A)
    nc = len(M[0])
    b = [reduce_fraction(c[0], c[1]) for c in b]
    if len(b) != len(M):
        raise ValueError("the right-hand side needs one entry for every row")
    M = [row + [c] for row, c in zip(M, b)]
    pivots = _reduce(M, nc)
    if any(value(row[nc][0]) != 0 for row in M[len(pivots):]):
        return None                    # a row reads 0 = c with c not zero
    x0 = [_ZERO] * nc
    for i, p in enumerate(pivots):
        x0[p] = M[i][nc]
    return x0, _kernel(M, pivots, nc)

# ---- arithmetic of polynomials -------------------------------------------
# Coefficients from the highest power down, as above.  A result carries no
# leading zeros; the zero polynomial is the list [0/1].

def _trim(c):
    i = 0
    while i < len(c) - 1 and value(c[i][0]) == 0:
        i += 1
    return c[i:]

def _poly(coeffs):
    c = [reduce_fraction(x[0], x[1]) for x in coeffs]
    if not c:
        raise ValueError("a polynomial needs at least one coefficient")
    return _trim(c)

def _poly_is_zero(c):
    return len(c) == 1 and value(c[0][0]) == 0

def _poly_addsub(a, b, op):
    a, b = _poly(a), _poly(b)
    n = max(len(a), len(b))
    a = [_ZERO] * (n - len(a)) + a
    b = [_ZERO] * (n - len(b)) + b
    return _trim([op(x, y) for x, y in zip(a, b)])

def poly_add(a, b):
    """The sum of two polynomials, coefficient by coefficient with frac_add."""
    return _poly_addsub(a, b, frac_add)

def poly_sub(a, b):
    """The difference of two polynomials."""
    return _poly_addsub(a, b, frac_sub)

def poly_mul(a, b):
    """The product of two polynomials: one frac_mul for every pair of
    coefficients, and the frac_add that collects equal powers."""
    a, b = _poly(a), _poly(b)
    out = [None] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            p = frac_mul(x, y)
            out[i + j] = p if out[i + j] is None else frac_add(out[i + j], p)
    return _trim(out)

def poly_divmod(a, b):
    """Long division: (quotient, remainder) with a = b * quotient + remainder
    and the remainder of lower degree than b.  ZeroDivisionError when b is
    the zero polynomial."""
    a, b = _poly(a), _poly(b)
    if _poly_is_zero(b):
        raise ZeroDivisionError("division by the zero polynomial")
    quo, rem = [], a
    while len(rem) >= len(b):
        f = frac_div(rem[0], b[0])
        quo.append(f)
        rem = [frac_sub(c, frac_mul(f, b[i])) if i < len(b) and value(f[0]) != 0 else c
               for i, c in enumerate(rem)][1:]
        if not rem:
            break
    return (_trim(quo) if quo else [_ZERO]), (_trim(rem) if rem else [_ZERO])

def poly_derivative(a):
    """The derivative of a polynomial."""
    a = _poly(a)
    n = len(a) - 1
    if n == 0:
        return [_ZERO]
    return _trim([frac_mul(c, from_ratio(n - i, 1)) for i, c in enumerate(a[:n])])

def poly_gcd(a, b):
    """The greatest common divisor of two polynomials by Euclid's algorithm,
    with leading coefficient 1; it is [0/1] only when both are zero.
    poly_gcd(p, poly_derivative(p)) collects the repeated factors of p."""
    a, b = _poly(a), _poly(b)
    while not _poly_is_zero(b):
        a, b = b, poly_divmod(a, b)[1]
    if not _poly_is_zero(a):
        a = [_ONE] + [frac_div(c, a[0]) for c in a[1:]]
    return a

# ---- real roots by Sturm's theorem ---------------------------------------
# s is p with its repeated factors divided out.  The sequence s, s', and then
# each time the remainder of the two before with its sign changed, ends in a
# constant.  The number of changes of sign along the sequence at a, less the
# number at b, is the number of real roots in (a, b].  Every sign is the sign
# of an exact value, so the count is certain.

def poly_sturm_chain(coeffs):
    """The Sturm sequence of the square-free part of a polynomial, as a list
    of polynomials; the first is the square-free part itself."""
    c = _poly(coeffs)
    if _poly_is_zero(c):
        raise ValueError("the zero polynomial has every number as a root")
    g = poly_gcd(c, poly_derivative(c))
    s = poly_divmod(c, g)[0] if len(g) > 1 else c
    chain = [s, poly_derivative(s)]
    while len(chain[-1]) > 1:
        chain.append([frac_sub(_ZERO, X) for X in poly_divmod(chain[-2], chain[-1])[1]])
    return chain

def _sign(X):
    v = value(X[0])                    # X in normal form: the denominator is positive
    return (v > 0) - (v < 0)

def _changes(signs):
    n = last = 0
    for v in signs:
        if v:
            n += last != 0 and v != last
            last = v
    return n

def _changes_at(chain, x):
    """Changes of sign of the sequence at the ratio x = (p, q), or at minus
    or plus infinity when x is -1 or 1."""
    if x == -1 or x == 1:
        return _changes([_sign(p[0]) * (-1 if x < 0 and (len(p) - 1) % 2 else 1) for p in chain])
    X = from_ratio(x[0], x[1])
    return _changes([_sign(_horner(p, X)[-1]) for p in chain])

def poly_count_real_roots(coeffs, lo=None, hi=None):
    """The number of distinct real roots of a polynomial that lie in (lo, hi]:
    above lo and not above hi.  lo and hi are admissible fractions; None
    stands for minus and plus infinity, so that without them the function
    counts all the real roots.  A repeated root counts once."""
    chain = poly_sturm_chain(coeffs)
    if lo is not None and hi is not None and frac_cmp(lo, hi) > 0:
        raise ValueError("the interval needs lo <= hi")
    return (_changes_at(chain, -1 if lo is None else to_ratio(lo))
            - _changes_at(chain, 1 if hi is None else to_ratio(hi)))

def _between(a, b, fn, fd):
    """a + (b - a) * fn/fd for two ratios, in lowest terms."""
    p, q = a[0] * b[1] * (fd - fn) + b[0] * a[1] * fn, a[1] * b[1] * fd
    g = _gcd(p, q)
    return p // g, q // g

def _splits():
    yield 1, 2
    k = 1
    while True:
        yield k, 2 * k + 1
        k += 1

def _isolate(chain):
    """Open intervals (lo, hi), as pairs of ratios in increasing order, each
    holding exactly one real root of chain[0]; no end of an interval is a
    root.  Every root lies inside (-B, B), where B is twice the largest of
    the roots |a_i / a_0|^(1/i), rounded up to a power of two."""
    s = chain[0]
    R = [to_ratio(c) for c in s]
    B = 1
    for i, (p, q) in enumerate(R):
        if i and p:
            while B ** i * q * abs(R[0][0]) < abs(p) * R[0][1]:
                B *= 2
    B *= 2
    at = lambda x: _sign(_horner(s, from_ratio(x[0], x[1]))[-1])
    cells = []
    def split(lo, hi, vlo, vhi):
        if vlo - vhi == 0:
            return
        if vlo - vhi == 1:
            cells.append((lo, hi))
            return
        for fn, fd in _splits():       # a point of division must not be a root itself
            m = _between(lo, hi, fn, fd)
            if at(m) != 0:
                break
        vm = _changes_at(chain, m)
        split(lo, m, vlo, vm)
        split(m, hi, vm, vhi)
    split((-B, 1), (B, 1), _changes_at(chain, (-B, 1)), _changes_at(chain, (B, 1)))
    return cells

def poly_real_roots(coeffs, digits=7):
    """Every distinct real root of a polynomial, in increasing order, each
    enclosed between two fractions.

    Returns a list of (lo, hi), register fractions in normal form.  For a
    rational root lo and hi are both the root itself.  Any other root lies
    strictly between lo and hi, with hi - lo < 1/10**digits; the interval is
    found by halving, and the sign of the polynomial at each midpoint is
    exact.  Nothing is approximated: the two fractions are a proof that the
    root is where they say.
    """
    if not _is_int(digits) or digits < 0:
        raise ValueError("digits must be an int, not negative")
    chain = poly_sturm_chain(coeffs)
    s = chain[0]
    try:
        known = [to_ratio(X) for X, _ in poly_rational_roots(s)[0]]
    except ValueError:                 # coefficients too large to split: halving still finds the roots
        known = []
    less = lambda a, b: a[0] * b[1] < b[0] * a[1]
    at = lambda x: _sign(_horner(s, from_ratio(x[0], x[1]))[-1])
    scale, out = 10 ** digits, []
    for lo, hi in _isolate(chain):
        exact = next((r for r in known if less(lo, r) and less(r, hi)), None)
        if exact is None:
            slo = at(lo)
            while (hi[0] * lo[1] - lo[0] * hi[1]) * scale >= hi[1] * lo[1]:
                m = _between(lo, hi, 1, 2)
                sm = at(m)
                if sm == 0:
                    exact = m
                    break
                if sm == slo:
                    lo = m
                else:
                    hi = m
        if exact is not None:
            lo = hi = exact
        out.append((from_ratio_reduced(*lo), from_ratio_reduced(*hi)))
    return out


if __name__ == "__main__":
    # The worked example of Section 9:  (1/3 + 1/6) * 2  =  1
    X = from_ratio(1, 3)
    Y = from_ratio(1, 6)
    Z = from_ratio(2, 1)
    R = frac_mul(frac_add(X, Y), Z)
    assert R == ((-1, 1), (-1, 1)) and to_ratio(R) == (1, 1)
    print("(1/3 + 1/6) x 2 =", "%d/%d" % to_ratio(R), "- Section 9 trace OK")
