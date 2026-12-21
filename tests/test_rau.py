"""Fast test suite for the Register Arithmetic Unit.

Runs in a few seconds and is intended for continuous integration; the
exhaustive experiments of the paper live in reproduce_results.py.

    python3 -m unittest discover tests
"""
import os
import random
import sys
import unittest
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(__file__), os.pardir))

from rau import (value, canonicalize, normalize, reg_mul_norm, gcd,
                 reg_add, reg_sub, reg_mul, reduce_fraction, is_admissible, is_normal,
                 frac_add, frac_sub, frac_mul, frac_div, frac_eq,
                 frac_add_lazy, frac_sub_lazy, frac_mul_lazy, frac_div_lazy,
                 frac_add_opt, frac_sub_opt, frac_mul_opt, frac_div_opt,
                 from_int, from_ratio, from_ratio_reduced, as_ratio, to_ratio,
                 simplest_between, decimal_to_ratio, from_decimal, frac_cmp,
                 frac_pow, continued_fraction, convergents, from_continued_fraction,
                 frac_abs, frac_floor, frac_ceil, frac_min, frac_max, frac_gcd, frac_lcm,
                 frac_sum, frac_prod, expansion, is_probable_prime, factorize, frac_factors,
                 solve_linear, determinant, inverse, poly_eval, poly_rational_roots,
                 rank, null_space, solve_general, poly_add, poly_sub, poly_mul, poly_divmod,
                 poly_derivative, poly_gcd, poly_sturm_chain, poly_count_real_roots, poly_real_roots)

SEED = 20260713


class CanonicalForm(unittest.TestCase):
    def test_recovers_value_and_is_canonical(self):
        for n in range(-5000, 5001):
            K = canonicalize(n)
            self.assertIn(K[1], (0, 1))
            self.assertEqual(value(K), n)
            self.assertEqual(normalize(K), K)      # idempotent

    def test_paper_examples(self):
        self.assertEqual(canonicalize(7), (2, 1))
        self.assertEqual(canonicalize(-1), (-2, 1))
        self.assertEqual(canonicalize(-3), (-3, 1))
        self.assertEqual(canonicalize(0), (0, 0))

    def test_large_magnitudes(self):
        for e in (64, 256, 1024):
            n = 2 ** e - 1
            self.assertEqual(value(canonicalize(n)), n)
            self.assertEqual(value(canonicalize(-n)), -n)

    def test_formulas_3a_3b_and_3c_agree(self):
        for n in range(-2000, 2001):
            expected = (n // 2, 0) if n % 2 == 0 else ((n - 3) // 2, 1)
            self.assertEqual(canonicalize(n), expected)

    def test_canonical_representative_is_unique(self):
        # no second pair with b in {0, 1} has the same value (Lemma 1)
        for n in range(-200, 201):
            hits = [(a, b) for b in (0, 1) for a in range(-400, 401)
                    if 2 * a + 3 * b == n]
            self.assertEqual(hits, [canonicalize(n)])

    def test_register_space_normalisation(self):
        # normalize never evaluates the pair, yet equals kappa(phi(R))
        for a in range(-40, 41):
            for b in range(-40, 41):
                self.assertEqual(normalize((a, b)), canonicalize(value((a, b))))


class IntegerHomomorphism(unittest.TestCase):
    def test_exhaustive_small(self):
        regs = [(a, b) for a in range(-8, 9) for b in range(-8, 9)]
        for X in regs:
            vx = value(X)
            for Y in regs:
                vy = value(Y)
                self.assertEqual(value(reg_add(X, Y)), vx + vy)
                self.assertEqual(value(reg_sub(X, Y)), vx - vy)
                self.assertEqual(value(reg_mul(X, Y)), vx * vy)

    def test_random_large(self):
        rng = random.Random(SEED)
        for _ in range(2000):
            X = (rng.getrandbits(128) - 2 ** 127, rng.getrandbits(128) - 2 ** 127)
            Y = (rng.getrandbits(128) - 2 ** 127, rng.getrandbits(128) - 2 ** 127)
            self.assertEqual(value(reg_mul(X, Y)), value(X) * value(Y))
            self.assertEqual(reg_mul_norm(X, Y), canonicalize(value(X) * value(Y)))

    def test_raw_product_is_not_canonical_table_3(self):
        # formula (5) returns the raw pair; Table 3 lists the normalised one
        self.assertEqual(reg_mul((1, 0), (0, 1)), (0, 2))        # 2 x 3, raw
        self.assertEqual(reg_mul_norm((1, 0), (0, 1)), (3, 0))   # 2 x 3, normalised
        for a in range(-20, 21):
            for c in range(-20, 21):
                self.assertEqual(reg_mul((a, 0), (c, 1)), (2*a*c, 2*a))
                self.assertEqual(reg_mul_norm((a, 0), (c, 0)), (2*a*c, 0))
                self.assertEqual(reg_mul_norm((a, 0), (c, 1)), (2*a*c + 3*a, 0))
                self.assertEqual(reg_mul_norm((a, 1), (c, 0)), (2*a*c + 3*c, 0))
                self.assertEqual(reg_mul_norm((a, 1), (c, 1)), (2*a*c + 3*a + 3*c + 3, 1))

    def test_repeated_squaring_of_one_grows_without_normalisation(self):
        # Section 5.3: every pair represents 1, the first register doubles in length
        acc, seen = (-1, 1), []
        for k in range(1, 11):
            acc = reg_mul(acc, acc)
            seen.append(acc)
            self.assertEqual(value(acc), 1)
            self.assertEqual(acc[0], 2 ** (2 ** k - 1))
            self.assertEqual(normalize(acc), (-1, 1))
        self.assertEqual(seen[:3], [(2, -1), (8, -5), (128, -85)])


def _theta(X):
    """The embedding of Proposition 3: (a, b) -> (2a, 2a + 3b)."""
    return (2 * X[0], value(X))


class RawRingEmbedding(unittest.TestCase):
    """Proposition 3 (Section 5.3): the raw pairs with formulas (4) and (5)
    embed in Z x Z, with componentwise operations, as the pairs (x, y) with
    x even and x = y (mod 3)."""

    def test_theta_is_a_ring_homomorphism(self):
        regs = [(a, b) for a in range(-8, 9) for b in range(-8, 9)]
        for X in regs:
            tx = _theta(X)
            for Y in regs:
                ty = _theta(Y)
                self.assertEqual(_theta(reg_add(X, Y)), (tx[0] + ty[0], tx[1] + ty[1]))
                self.assertEqual(_theta(reg_sub(X, Y)), (tx[0] - ty[0], tx[1] - ty[1]))
                self.assertEqual(_theta(reg_mul(X, Y)), (tx[0] * ty[0], tx[1] * ty[1]))
        rng = random.Random(SEED + 18)
        for _ in range(2000):
            X = (rng.getrandbits(128) - 2 ** 127, rng.getrandbits(128) - 2 ** 127)
            Y = (rng.getrandbits(128) - 2 ** 127, rng.getrandbits(128) - 2 ** 127)
            tx, ty = _theta(X), _theta(Y)
            self.assertEqual(_theta(reg_mul(X, Y)), (tx[0] * ty[0], tx[1] * ty[1]))

    def test_theta_is_injective_with_image_of_index_6(self):
        regs = [(a, b) for a in range(-40, 41) for b in range(-40, 41)]
        image = {_theta(X) for X in regs}
        self.assertEqual(len(image), len(regs))                  # injective
        box = [(x, y) for x in range(-30, 30) for y in range(-30, 30)]
        for x, y in box:                                         # every pre-image of the box lies in regs
            self.assertEqual((x, y) in image, x % 2 == 0 and (y - x) % 3 == 0)
        self.assertEqual(6 * sum(1 for P in box if P in image), len(box))
        for x, y in box:                                         # the pre-image, when there is one
            if (x, y) in image:
                self.assertEqual(_theta((x // 2, (y - x) // 3)), (x, y))

    def test_closed_form_of_a_raw_product(self):
        # X_1 (x) ... (x) X_n = (A/2, (N - A)/3), A the product of the 2a_i, N the product of the values
        rng = random.Random(SEED + 19)
        for _ in range(3000):
            pairs = [(rng.randint(-30, 30), rng.randint(-30, 30)) for _ in range(rng.randint(1, 9))]
            acc, A, N = pairs[0], 2 * pairs[0][0], value(pairs[0])
            for X in pairs[1:]:
                acc, A, N = reg_mul(acc, X), A * 2 * X[0], N * value(X)
            self.assertEqual((A % 2, (N - A) % 3), (0, 0))
            self.assertEqual(acc, (A // 2, (N - A) // 3))

    def test_growth_is_the_power_of_the_second_homomorphism(self):
        acc = (-1, 1)                                            # kappa(1), psi = -2
        for k in range(1, 13):
            acc = reg_mul(acc, acc)
            self.assertEqual(2 * acc[0], (-2) ** (2 ** k))
            self.assertEqual(acc[0], 2 ** (2 ** k - 1))
        acc = (-2, 1)                                            # kappa(-1), psi = -4
        for n in range(2, 60):
            acc = reg_mul(acc, (-2, 1))
            self.assertEqual(2 * acc[0], (-4) ** n)
            self.assertEqual(acc[0], (-1) ** n * 2 ** (2 * n - 1))
            self.assertEqual(value(acc), (-1) ** n)
            self.assertEqual(abs(acc[0]).bit_length(), 2 * n)

    def test_no_identity_and_zero_divisors(self):
        regs = [(a, b) for a in range(-30, 31) for b in range(-30, 31)]
        for E in regs:                                           # the first register of a product is even
            self.assertNotEqual(reg_mul(E, (1, 0)), (1, 0))
        for X in regs:                                           # (1/2, 0) would be the identity: (1, 0) doubles
            self.assertEqual(reg_mul((1, 0), X), reg_add(X, X))
        self.assertEqual(reg_mul((3, -2), (0, 1)), (0, 0))       # zero divisors: neither factor is (0, 0)
        for k in range(-20, 21):
            for b in range(-20, 21):                             # kernel of phi times kernel of psi
                self.assertEqual(reg_mul((3 * k, -2 * k), (0, b)), (0, 0))


class RationalArithmetic(unittest.TestCase):
    def test_section_9_trace(self):
        r = frac_mul(frac_add(from_ratio(1, 3), from_ratio(1, 6)), from_int_pair(2))
        self.assertEqual(to_ratio(r), (1, 1))

    def test_differential_against_fraction(self):
        rng = random.Random(SEED)
        for _ in range(3000):
            nb = rng.choice((32, 64, 128))
            p, q, r, s = (rng.getrandbits(nb) or 1 for _ in range(4))
            if rng.getrandbits(1):
                p = -p
            if rng.getrandbits(1):
                r = -r
            X, Y = from_ratio(p, q), from_ratio(r, s)
            F, G = Fraction(p, q), Fraction(r, s)
            self.assertEqual(to_ratio(frac_add(X, Y)), (F + G).as_integer_ratio())
            self.assertEqual(to_ratio(frac_sub(X, Y)), (F - G).as_integer_ratio())
            self.assertEqual(to_ratio(frac_mul(X, Y)), (F * G).as_integer_ratio())
            self.assertEqual(to_ratio(frac_div(X, Y)), (F / G).as_integer_ratio())
            self.assertEqual(frac_eq(X, Y), F == G)

    def test_lazy_variants_agree_semantically(self):
        rng = random.Random(SEED + 1)
        for _ in range(1000):
            p, q, r, s = (rng.getrandbits(64) or 1 for _ in range(4))
            X, Y = from_ratio(p, q), from_ratio(r, s)
            F, G = Fraction(p, q), Fraction(r, s)
            for lazy, expected in ((frac_add_lazy(X, Y), F + G),
                                   (frac_sub_lazy(X, Y), F - G),
                                   (frac_mul_lazy(X, Y), F * G),
                                   (frac_div_lazy(X, Y), F / G)):
                self.assertEqual(Fraction(value(lazy[0]), value(lazy[1])), expected)

    def test_optimised_variants_match_algorithm_3(self):
        rng = random.Random(SEED + 2)
        for _ in range(2000):
            p, q, r, s = (rng.getrandbits(96) or 1 for _ in range(4))
            if rng.getrandbits(1):
                p = -p
            if rng.getrandbits(1):
                r = -r
            X, Y = from_ratio(p, q), from_ratio(r, s)
            self.assertEqual(to_ratio(frac_add_opt(X, Y)), to_ratio(frac_add(X, Y)))
            self.assertEqual(to_ratio(frac_sub_opt(X, Y)), to_ratio(frac_sub(X, Y)))
            self.assertEqual(to_ratio(frac_mul_opt(X, Y)), to_ratio(frac_mul(X, Y)))
            self.assertEqual(to_ratio(frac_div_opt(X, Y)), to_ratio(frac_div(X, Y)))

    def test_denominator_sign_is_normalised(self):
        for p, q in ((1, -3), (-1, -3), (5, -10)):
            num, den = to_ratio(from_ratio(p, q))
            self.assertGreater(den, 0)
            self.assertEqual(Fraction(num, den), Fraction(p, q))

    def test_division_by_zero_valued_fraction_is_rejected(self):
        X = from_ratio(1, 2)
        for Z in (from_ratio(0, 1), ((3, -2), (-1, 1)), ((-6, 4), (1, 0))):
            for div in (frac_div, frac_div_lazy, frac_div_opt):
                with self.assertRaises(ZeroDivisionError):
                    div(X, Z)

    def test_zero_valued_denominator_is_rejected(self):
        # Q = (3, -2) is not (0, 0) but represents zero (Definition 2)
        self.assertEqual(value((3, -2)), 0)
        bad, half, one = ((-1, 1), (3, -2)), from_ratio(1, 2), from_ratio(1, 1)
        self.assertFalse(is_admissible(bad))
        with self.assertRaises(ZeroDivisionError):
            reduce_fraction((-1, 1), (3, -2))
        ops = (frac_add, frac_sub, frac_mul, frac_div, frac_eq,
               frac_add_lazy, frac_sub_lazy, frac_mul_lazy, frac_div_lazy,
               frac_add_opt, frac_sub_opt, frac_mul_opt, frac_div_opt)
        for op in ops:
            with self.assertRaises(ZeroDivisionError):
                op(bad, half)
            with self.assertRaises(ZeroDivisionError):
                op(half, bad)
        # the transitivity counter-example 0/1 ~ 0/(3,-2) ~ 1/1 cannot be formed
        with self.assertRaises(ZeroDivisionError):
            frac_eq(((0, 0), (3, -2)), one)

    def test_distinct_representatives_of_zero(self):
        zero, one, half = from_ratio(0, 1), from_ratio(1, 1), from_ratio(1, 2)
        for k in (1, -1, 5, -9):
            Z = ((3 * k, -2 * k), (2, 1))                 # 0/7
            self.assertTrue(frac_eq(Z, zero))
            self.assertFalse(frac_eq(Z, one))
            self.assertEqual(reduce_fraction(*Z), ((0, 0), (-1, 1)))
            self.assertEqual(frac_add(half, Z), half)

    def test_equal_fractions_with_different_encodings(self):
        rng = random.Random(SEED + 5)
        for _ in range(500):
            p = rng.randint(-10 ** 6, 10 ** 6); q = rng.randint(1, 10 ** 6)
            ref = from_ratio_reduced(p, q)
            self.assertTrue(is_normal(ref))
            self.assertEqual(as_ratio(ref), Fraction(p, q).as_integer_ratio())
            for m in (-5, -1, 2, 9):
                k1, k2 = rng.randint(-7, 7), rng.randint(-7, 7)
                a, b = canonicalize(p * m); c, d = canonicalize(q * m)
                E = ((a + 3 * k1, b - 2 * k1), (c + 3 * k2, d - 2 * k2))
                self.assertTrue(frac_eq(E, ref))
                self.assertEqual(reduce_fraction(*E), ref)
                self.assertEqual(frac_mul(E, E), frac_mul(ref, ref))

    def test_optimised_variants_return_normal_form(self):
        # normal-form inputs -> register tuples identical to Algorithm 3
        rng = random.Random(SEED + 6)
        for _ in range(1000):
            p, q, r, s = (rng.getrandbits(96) or 1 for _ in range(4))
            X, Y = from_ratio_reduced(-p, q), from_ratio_reduced(r, s)
            for opt, ref in ((frac_add_opt, frac_add), (frac_sub_opt, frac_sub),
                             (frac_mul_opt, frac_mul), (frac_div_opt, frac_div)):
                out = opt(X, Y)
                self.assertTrue(is_normal(out))
                self.assertEqual(out, ref(X, Y))
        # the precondition matters: unreduced inputs give an unreduced result
        self.assertEqual(as_ratio(frac_add_opt(from_ratio(2, 4), from_ratio(1, 3))), (10, 12))
        self.assertEqual(as_ratio(frac_add(from_ratio(2, 4), from_ratio(1, 3))), (5, 6))


class Helpers(unittest.TestCase):
    def test_gcd_matches_math_gcd(self):
        import math
        rng = random.Random(SEED + 3)
        for _ in range(2000):
            x, y = rng.getrandbits(64), rng.getrandbits(64)
            self.assertEqual(gcd(x, y), math.gcd(x, y))
            self.assertEqual(gcd(-x, y), math.gcd(x, y))

    def test_reduce_fraction_is_in_lowest_terms(self):
        import math
        rng = random.Random(SEED + 4)
        for _ in range(2000):
            p, q = rng.getrandbits(64) or 1, rng.getrandbits(64) or 1
            P, Q = reduce_fraction(canonicalize(p), canonicalize(q))
            self.assertEqual(math.gcd(value(P), value(Q)), 1)
            self.assertEqual(Fraction(value(P), value(Q)), Fraction(p, q))

    def test_from_int_round_trip(self):
        for n in (-2 ** 100, -7, 0, 1, 2, 3, 2 ** 100):
            self.assertEqual(value(from_int(n)), n)


class DecimalInput(unittest.TestCase):
    def test_examples(self):
        for text, want in (("0.16666", (1, 6)), ("0.166667", (1, 6)),
                           ("0,3333", (1, 3)), ("0.33", (1, 3)),
                           ("-0.6667", (-2, 3)), ("0.142857", (1, 7)),
                           ("0.3", (3, 10)), ("0.2", (1, 5)), ("0.1", (1, 10)),
                           ("3.14159", (314159, 100000)), ("1.4142", (7071, 5000)),
                           (".5", (1, 2)), ("0.000", (0, 1)), ("2.0", (2, 1)),
                           ("12.125", (97, 8)), ("42", (42, 1)), ("-7", (-7, 1))):
            self.assertEqual(decimal_to_ratio(text), want, text)
            self.assertEqual(to_ratio(from_decimal(text)), want, text)

    def test_rounded_and_truncated_digits_recover_the_fraction(self):
        # q*q <= 10**(d-1) holds for every q <= 31 at d = 4, 6, 9
        for d in (4, 6, 9):
            D = 10 ** d
            for q in range(1, 32):
                for p in range(-2 * q, 2 * q + 1):
                    want = Fraction(p, q).as_integer_ratio()
                    for digits in (abs(p) * D // q, (2 * abs(p) * D + q) // (2 * q)):
                        text = "%s%d.%0*d" % ("-" if p < 0 else "", digits // D, d, digits % D)
                        self.assertEqual(decimal_to_ratio(text), want, text)
                        exact = Fraction(-digits if p < 0 else digits, D)
                        self.assertEqual(decimal_to_ratio(text, nearest=False),
                                         exact.as_integer_ratio(), text)

    def test_simplest_between_is_minimal(self):
        rng = random.Random(SEED + 5)
        for _ in range(300):
            ld, hd = rng.randint(1, 60), rng.randint(1, 60)
            lo, hi = sorted((Fraction(rng.randint(0, 200), ld), Fraction(rng.randint(0, 200), hd)))
            if lo == hi:
                continue
            p, q = simplest_between(lo.numerator, lo.denominator, hi.numerator, hi.denominator)
            self.assertTrue(lo < Fraction(p, q) < hi)
            self.assertEqual(Fraction(p, q).denominator, q)
            for k in range(1, q):                  # no smaller denominator fits
                self.assertFalse((lo * k).__floor__() + 1 < hi * k, (lo, hi, k))

    def test_long_input_does_not_recurse(self):
        text = "0." + "142857" * 400
        self.assertEqual(decimal_to_ratio(text), (1, 7))

    def test_rejects_floats_and_garbage(self):
        with self.assertRaises(TypeError):
            decimal_to_ratio(0.5)
        for bad in ("", "-", ".", "1.", "1.2.3", "1e5", "abc", "--1", "1/3",
                    "0.(", "0.()", "0.(3", "0.1(6)7", "1(6)", "(3)", "0.((3))",
                    "0.(3)(3)", "0.(-3)", "0.(3.1)"):
            with self.assertRaises(ValueError):
                decimal_to_ratio(bad)

    def test_repeating_examples(self):
        for text, want in (("0.1(6)", (1, 6)), ("0.(3)", (1, 3)), (".(3)", (1, 3)),
                           ("0,(142857)", (1, 7)), ("0.(9)", (1, 1)), ("0.4(9)", (1, 2)),
                           ("-2.5(0)", (-5, 2)), ("1.(142857)", (8, 7)),
                           ("0.(0)", (0, 1)), ("-0.(0)", (0, 1)), ("12.34(56)", (61111, 4950)),
                           ("+0.08(3)", (1, 12))):
            for nearest in (True, False):          # an exact value either way
                self.assertEqual(decimal_to_ratio(text, nearest), want, text)
            self.assertEqual(to_ratio(from_decimal(text)), want, text)

    def test_repeating_expansion_gives_back_the_fraction(self):
        for q in range(1, 150):
            for p in range(-q - 3, 2 * q + 1, 1 + (q > 40) * 3):
                a, r, seen, digits = abs(p) // q, abs(p) % q, {}, ""
                while r and r not in seen:         # long division up to the period
                    seen[r] = len(digits)
                    r *= 10
                    digits += str(r // q)
                    r %= q
                start = seen[r] if r else len(digits)
                text = "%s%d.%s(%s)" % ("-" if p < 0 else "", a, digits[:start],
                                        digits[start:] or "0")
                self.assertEqual(decimal_to_ratio(text),
                                 Fraction(p, q).as_integer_ratio(), text)


class Order(unittest.TestCase):
    def test_examples(self):
        third, half = from_ratio(1, 3), from_ratio(1, 2)
        self.assertEqual(frac_cmp(third, half), -1)
        self.assertEqual(frac_cmp(half, third), 1)
        self.assertEqual(frac_cmp(from_ratio(2, 6), third), 0)
        self.assertEqual(frac_cmp(from_ratio(-1, 2), from_ratio(-1, 3)), -1)
        self.assertEqual(frac_cmp(from_ratio(1, -6), from_decimal("0.1(6)")), -1)

    def test_agrees_with_fraction(self):
        rng = random.Random(SEED + 6)
        for _ in range(4000):
            p, r = rng.randint(-40, 40), rng.randint(-40, 40)
            q, s = (rng.choice((-1, 1)) * rng.randint(1, 40) for _ in range(2))
            F, G = Fraction(p, q), Fraction(r, s)
            want = (F > G) - (F < G)
            X, Y = from_ratio(p, q), from_ratio(r, s)
            k, m = rng.randint(-5, 5), rng.randint(-5, 5)   # other pairs, same values
            X2 = ((X[0][0] + 3 * k, X[0][1] - 2 * k), (X[1][0] + 3 * m, X[1][1] - 2 * m))
            self.assertEqual(frac_cmp(X, Y), want, (p, q, r, s))
            self.assertEqual(frac_cmp(Y, X), -want, (p, q, r, s))
            self.assertEqual(frac_cmp(X2, Y), want, (p, q, r, s))
            self.assertEqual(frac_cmp(X, Y) == 0, frac_eq(X, Y))

    def test_rejects_zero_valued_denominators(self):
        bad, half = ((1, 0), (3, -2)), from_ratio(1, 2)
        for args in ((bad, half), (half, bad)):
            with self.assertRaises(ZeroDivisionError):
                frac_cmp(*args)

    def test_arithmetic_on_decimals(self):
        r = frac_add(from_decimal("0.333333"), from_decimal("0.166667"))
        self.assertEqual(to_ratio(r), (1, 2))


class Powers(unittest.TestCase):
    def test_examples(self):
        self.assertEqual(to_ratio(frac_pow(from_ratio(2, 3), 5)), (32, 243))
        self.assertEqual(to_ratio(frac_pow(from_ratio(2, 1), -3)), (1, 8))
        self.assertEqual(to_ratio(frac_pow(from_ratio(-2, 1), 2)), (4, 1))
        self.assertEqual(to_ratio(frac_pow(from_ratio(4, 6), 1)), (2, 3))
        self.assertEqual(to_ratio(frac_pow(from_ratio(2, -4), -1)), (-2, 1))
        self.assertEqual(to_ratio(frac_pow(from_decimal("0.(3)"), -2)), (9, 1))
        self.assertEqual(frac_pow(from_ratio(7, 5), 0), ((-1, 1), (-1, 1)))
        self.assertEqual(to_ratio(frac_pow(from_ratio(0, 5), 3)), (0, 1))
        self.assertEqual(to_ratio(frac_pow(from_ratio(1, 2), 100)), (1, 2 ** 100))

    def test_agrees_with_fraction(self):
        rng = random.Random(SEED + 7)
        for _ in range(3000):
            p = rng.randint(-30, 30)
            q = rng.choice((-1, 1)) * rng.randint(1, 30)
            n = rng.randint(-25, 25)
            if p == 0 and n <= 0:
                continue
            X = from_ratio(p, q)
            k, m = rng.randint(-5, 5), rng.randint(-5, 5)   # another pair, same value
            X2 = ((X[0][0] + 3 * k, X[0][1] - 2 * k), (X[1][0] + 3 * m, X[1][1] - 2 * m))
            want = Fraction(p, q) ** n
            for Z in (X, X2):
                R = frac_pow(Z, n)
                self.assertTrue(is_normal(R), (p, q, n))
                self.assertEqual(Fraction(*to_ratio(R)), want, (p, q, n))

    def test_agrees_with_repeated_multiplication(self):
        X = from_ratio(-3, 7)
        R = from_ratio_reduced(1, 1)
        for n in range(0, 40):
            self.assertEqual(frac_pow(X, n), R, n)
            R = frac_mul(R, X)

    def test_large_exponent(self):
        R = frac_pow(from_ratio(3, 2), 5000)
        self.assertEqual(to_ratio(R), (3 ** 5000, 2 ** 5000))
        self.assertEqual(to_ratio(frac_mul(R, frac_pow(from_ratio(3, 2), -5000))), (1, 1))

    def test_rejected_arguments(self):
        zero, half = from_ratio(0, 3), from_ratio(1, 2)
        with self.assertRaises(ValueError):
            frac_pow(zero, 0)
        with self.assertRaises(ZeroDivisionError):
            frac_pow(zero, -1)
        with self.assertRaises(ZeroDivisionError):
            frac_pow(((1, 0), (3, -2)), 2)
        for bad in (0.5, "2", None, True, Fraction(1, 2)):
            with self.assertRaises(TypeError):
                frac_pow(half, bad)


class ContinuedFractions(unittest.TestCase):
    def test_examples(self):
        self.assertEqual(continued_fraction(from_ratio(355, 113)), [3, 7, 16])
        self.assertEqual(convergents([3, 7, 16]), [(3, 1), (22, 7), (355, 113)])
        self.assertEqual(continued_fraction(from_ratio(-17, 5)), [-4, 1, 1, 2])
        self.assertEqual(continued_fraction(from_ratio(6, 3)), [2])
        self.assertEqual(continued_fraction(from_ratio(0, -4)), [0])
        self.assertEqual(continued_fraction(from_ratio(1, -6)), [-1, 1, 5])
        self.assertEqual(continued_fraction(from_decimal("3.14159", nearest=False)),
                         [3, 7, 15, 1, 25, 1, 7, 4])
        self.assertEqual(to_ratio(from_continued_fraction([0, 2, 10])), (10, 21))

    def test_round_trip_and_shape(self):
        rng = random.Random(SEED + 8)
        for _ in range(4000):
            p = rng.randint(-10 ** 6, 10 ** 6)
            q = rng.choice((-1, 1)) * rng.randint(1, 10 ** 6)
            X = from_ratio(p, q)
            terms = continued_fraction(X)
            self.assertTrue(all(a >= 1 for a in terms[1:]), (p, q))
            if len(terms) > 1:
                self.assertGreaterEqual(terms[-1], 2, (p, q))
            cv = convergents(terms)
            F = Fraction(p, q)
            self.assertEqual(cv[-1], (F.numerator, F.denominator))
            for i in range(1, len(cv)):
                det = cv[i][0] * cv[i - 1][1] - cv[i - 1][0] * cv[i][1]
                self.assertEqual(det, 1 if i % 2 else -1, (p, q, i))
            R = from_continued_fraction(terms)
            self.assertTrue(is_normal(R))
            self.assertTrue(frac_eq(R, X))

    def test_convergents_are_best_approximations(self):
        # no fraction of smaller denominator lies closer than a convergent
        for p, q in ((355, 113), (17, 5), (89, 55), (1000, 729), (7, 100)):
            F = Fraction(p, q)
            for h, k in convergents(continued_fraction(from_ratio(p, q))):
                err = abs(F - Fraction(h, k))
                for d in range(1, k):
                    n = round(F * d)
                    self.assertGreater(abs(F - Fraction(n, d)), err, (p, q, h, k, d))

    def test_simplest_between_returns_a_convergent_or_a_neighbour(self):
        # the reading of a decimal: 0.166667 is read as 1/6, a convergent
        # of the fraction written, 166667/1000000
        exact = from_decimal("0.166667", nearest=False)
        self.assertIn(decimal_to_ratio("0.166667"), convergents(continued_fraction(exact)))

    def test_rejected_arguments(self):
        with self.assertRaises(ValueError):
            convergents([])
        with self.assertRaises(ValueError):
            convergents([1, 0, 2])
        with self.assertRaises(ValueError):
            convergents([1, 2, -3])
        with self.assertRaises(TypeError):
            convergents([1, 2.0])
        with self.assertRaises(ZeroDivisionError):
            continued_fraction(((1, 0), (3, -2)))


def _F(X):
    """A register fraction as a fractions.Fraction, the independent reference."""
    p, q = to_ratio(X)
    return Fraction(p, q)


def _R(f):
    f = Fraction(f)
    return from_ratio(f.numerator, f.denominator)


class Functions(unittest.TestCase):
    def test_examples(self):
        self.assertEqual(to_ratio(frac_abs(from_ratio(3, -4))), (3, 4))
        self.assertEqual(frac_floor(from_ratio(7, 2)), 3)
        self.assertEqual(frac_floor(from_ratio(-7, 2)), -4)
        self.assertEqual(frac_ceil(from_ratio(7, 2)), 4)
        self.assertEqual(frac_ceil(from_ratio(-7, 2)), -3)
        self.assertEqual(frac_floor(from_ratio(6, 3)), 2)
        self.assertEqual(frac_ceil(from_ratio(6, -3)), -2)
        self.assertEqual(to_ratio(frac_min(_R("1/2"), _R("1/3"), _R("2/5"))), (1, 3))
        self.assertEqual(to_ratio(frac_max(from_ratio(1, -2), from_ratio(1, -3))), (-1, 3))
        self.assertEqual(to_ratio(frac_gcd(from_int_pair(12), from_int_pair(18))), (6, 1))
        self.assertEqual(to_ratio(frac_lcm(from_int_pair(4), from_int_pair(6))), (12, 1))
        self.assertEqual(to_ratio(frac_gcd(_R("1/2"), _R("1/3"))), (1, 6))
        self.assertEqual(to_ratio(frac_lcm(_R("1/2"), _R("1/3"))), (1, 1))
        self.assertEqual(to_ratio(frac_gcd(from_int_pair(0), from_int_pair(0))), (0, 1))
        self.assertEqual(to_ratio(frac_gcd(from_int_pair(0), from_int_pair(-5))), (5, 1))
        self.assertEqual(to_ratio(frac_lcm(from_int_pair(0), from_int_pair(5))), (0, 1))
        self.assertEqual(to_ratio(frac_gcd(*map(from_int_pair, (-12, 18, 30)))), (6, 1))
        self.assertEqual(to_ratio(frac_lcm(*map(from_int_pair, (2, 3, 4)))), (12, 1))

    def test_against_fraction(self):
        rng = random.Random(SEED + 9)
        for _ in range(3000):
            a = Fraction(rng.randint(-60, 60), rng.randint(1, 24))
            b = Fraction(rng.randint(-60, 60), rng.randint(1, 24))
            X = from_ratio(a.numerator * 3, a.denominator * 3)        # not reduced
            Y = from_ratio(-b.numerator, -b.denominator)              # negative denominator
            self.assertEqual(_F(frac_abs(X)), abs(a))
            self.assertTrue(is_normal(frac_abs(X)))
            self.assertEqual(frac_floor(X), a.numerator // a.denominator)
            self.assertEqual(frac_ceil(Y), -((-b.numerator) // b.denominator))
            self.assertEqual(_F(frac_min(X, Y)), min(a, b))
            self.assertEqual(_F(frac_max(X, Y)), max(a, b))
            g, m = frac_gcd(X, Y), frac_lcm(X, Y)
            self.assertTrue(is_normal(g) and is_normal(m))
            self.assertEqual(_F(g) * _F(m), abs(a * b))               # gcd . lcm = |a b|
            if _F(g):
                self.assertEqual((a / _F(g)).denominator, 1)
                self.assertEqual((b / _F(g)).denominator, 1)
                self.assertEqual(gcd((a / _F(g)).numerator, (b / _F(g)).numerator), 1)

    def test_sums_and_products(self):
        self.assertEqual(to_ratio(frac_sum([])), (0, 1))
        self.assertEqual(to_ratio(frac_prod([])), (1, 1))
        self.assertEqual(to_ratio(frac_sum(from_ratio(1, k) for k in range(1, 5))), (25, 12))
        self.assertEqual(to_ratio(frac_prod(from_int_pair(k) for k in range(1, 6))), (120, 1))
        # 1/(1.2) + ... + 1/(n(n+1)) = n/(n+1)
        for n in range(1, 80):
            self.assertEqual(to_ratio(frac_sum(from_ratio(1, k * (k + 1)) for k in range(1, n + 1))), (n, n + 1))
        # the thirtieth harmonic number, as on the demonstration page
        self.assertEqual(to_ratio(frac_sum(from_ratio(1, k) for k in range(1, 31))),
                         (9304682830147, 2329089562800))
        rng = random.Random(SEED + 10)
        for _ in range(300):
            fs = [Fraction(rng.randint(-30, 30), rng.randint(1, 30)) for _ in range(rng.randint(0, 12))]
            self.assertEqual(_F(frac_sum(map(_R, fs))), sum(fs, Fraction(0)))
            prod = Fraction(1)
            for f in fs:
                prod *= f
            self.assertEqual(_F(frac_prod(map(_R, fs))), prod)


class Expansions(unittest.TestCase):
    def test_examples(self):
        self.assertEqual(expansion(from_ratio(1, 6)), (False, 0, [1, 6], 1))
        self.assertEqual(expansion(from_ratio(-7, 4)), (True, 1, [7, 5], 0))
        self.assertEqual(expansion(from_ratio(5, 1)), (False, 5, [], 0))
        self.assertEqual(expansion(from_ratio(1, 7)), (False, 0, [1, 4, 2, 8, 5, 7], 6))
        self.assertEqual(expansion(from_ratio(1, 10), base=2), (False, 0, [0, 0, 0, 1, 1], 4))
        self.assertEqual(expansion(from_ratio(255, 16), base=16), (False, 15, [15], 0))
        self.assertEqual(expansion(from_ratio(1, 7), limit=3), (False, 0, [1, 4, 2], None))

    def test_round_trip(self):
        rng = random.Random(SEED + 11)
        for _ in range(1500):
            f = Fraction(rng.randint(-5000, 5000), rng.randint(1, 600))
            base = rng.choice((2, 3, 10, 16))
            neg, whole, digits, period = expansion(_R(f), base)
            head = digits[:len(digits) - period]
            v = Fraction(whole)
            for i, d in enumerate(head):
                self.assertTrue(0 <= d < base)
                v += Fraction(d, base ** (i + 1))
            if period:
                block = 0
                for d in digits[len(head):]:
                    block = block * base + d
                v += Fraction(block, (base ** period - 1) * base ** len(head))
            self.assertEqual(-v if neg else v, f, (f, base))

    def test_rejected_arguments(self):
        for bad in (1, 0, -10, 2.0, True):
            with self.assertRaises(ValueError):
                expansion(from_ratio(1, 3), base=bad)
        with self.assertRaises(ZeroDivisionError):
            expansion(((1, 0), (3, -2)))


class PrimeFactors(unittest.TestCase):
    def test_examples(self):
        self.assertEqual(factorize(1), ([], 1))
        self.assertEqual(factorize(1024), ([(2, 10)], 1))
        self.assertEqual(factorize(600851475143), ([(71, 1), (839, 1), (1471, 1), (6857, 1)], 1))
        self.assertEqual(factorize(2 ** 61 - 1), ([(2 ** 61 - 1, 1)], 1))
        big = (2 ** 31 - 1) * (2 ** 61 - 1)                # two primes beyond the bound
        self.assertEqual(factorize(big), ([], big))
        self.assertEqual(factorize(12 * big), ([(2, 2), (3, 1)], big))
        self.assertEqual(frac_factors(from_ratio(32, 243)), (1, [(2, 5), (3, -5)], (1, 1)))
        self.assertEqual(frac_factors(from_ratio(-12, 35)), (-1, [(2, 2), (3, 1), (5, -1), (7, -1)], (1, 1)))
        self.assertEqual(frac_factors(from_ratio(6, 6)), (1, [], (1, 1)))

    def test_products_and_primality(self):
        rng = random.Random(SEED + 12)
        sieve = [True] * 3000
        for i in range(2, 3000):
            if sieve[i]:
                for j in range(i * i, 3000, i):
                    sieve[j] = False
            self.assertEqual(is_probable_prime(i), sieve[i], i)
        for n in list(range(1, 400)) + [rng.randint(1, 10 ** 9) for _ in range(300)]:
            factors, rest = factorize(n)
            prod = rest
            for p, e in factors:
                self.assertTrue(is_probable_prime(p))
                prod *= p ** e
            self.assertEqual(prod, n)
            self.assertEqual(rest, 1)
            self.assertEqual(factors, sorted(factors))
        for carmichael in (561, 1105, 1729, 41041, 825265, 321197185):
            self.assertFalse(is_probable_prime(carmichael))

    def test_rejected_arguments(self):
        for bad in (0, -6, 2.0, True):
            with self.assertRaises(ValueError):
                factorize(bad)
        with self.assertRaises(ValueError):
            frac_factors(from_ratio(0, 5))


def _matrix(rows):
    return [[_R(c) for c in row] for row in rows]


def _det(M):
    """Determinant by cofactor expansion, on Fractions."""
    if len(M) == 1:
        return M[0][0]
    return sum(((-1) ** j) * M[0][j] * _det([row[:j] + row[j + 1:] for row in M[1:]]) for j in range(len(M)))


class LinearAlgebra(unittest.TestCase):
    def test_examples(self):
        A = _matrix([[2, 1, -1], [-3, -1, 2], [-2, 1, 2]])
        self.assertEqual([to_ratio(x) for x in solve_linear(A, _matrix([[8, -11, -3]])[0])], [(2, 1), (3, 1), (-1, 1)])
        self.assertEqual(to_ratio(determinant(A)), (-1, 1))
        self.assertEqual(to_ratio(determinant(_matrix([[0, 1], [1, 0]]))), (-1, 1))      # one exchange of rows
        self.assertEqual(to_ratio(determinant(_matrix([[1, 2, 3], [4, 5, 6], [7, 8, 9]]))), (0, 1))
        self.assertEqual([[to_ratio(c) for c in row] for row in inverse(_matrix([[2, 1, 1], [1, 3, 2], [1, 0, 0]]))],
                         [[(0, 1), (0, 1), (1, 1)], [(-2, 1), (1, 1), (3, 1)], [(3, 1), (-1, 1), (-5, 1)]])

    def test_hilbert(self):
        H = lambda n: [[from_ratio(1, i + j + 1) for j in range(n)] for i in range(n)]
        self.assertEqual(to_ratio(determinant(H(5))), (1, 266716800000))
        inv = [[to_ratio(c) for c in row] for row in inverse(H(5))]
        self.assertEqual(inv[0], [(25, 1), (-300, 1), (1050, 1), (-1400, 1), (630, 1)])
        self.assertEqual(inv[4][4], (44100, 1))
        x = solve_linear(H(8), [from_int_pair(1)] * 8)
        self.assertEqual([to_ratio(c)[0] for c in x], [-8, 504, -7560, 46200, -138600, 216216, -168168, 51480])
        self.assertTrue(all(to_ratio(c)[1] == 1 for c in x))

    def test_random_matrices(self):
        rng = random.Random(SEED + 13)
        for trial in range(250):
            n = rng.randint(1, 5)
            F = [[Fraction(rng.randint(-6, 6), rng.randint(1, 4)) for _ in range(n)] for _ in range(n)]
            if trial % 5 == 0 and n > 1:
                F[-1] = [c * Fraction(3, 2) for c in F[0]]           # a singular one
            b = [Fraction(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(n)]
            A, d = _matrix(F), _det(F)
            self.assertEqual(_F(determinant(A)), d)
            if d == 0:
                with self.assertRaises(ValueError):
                    solve_linear(A, [_R(c) for c in b])
                with self.assertRaises(ValueError):
                    inverse(A)
                continue
            x = [_F(c) for c in solve_linear(A, [_R(c) for c in b])]
            for row, rhs in zip(F, b):
                self.assertEqual(sum(a * v for a, v in zip(row, x)), rhs)
            inv = inverse(A)
            self.assertTrue(all(is_normal(c) for row in inv for c in row))
            G = [[_F(c) for c in row] for row in inv]
            for i in range(n):
                for j in range(n):
                    self.assertEqual(sum(F[i][k] * G[k][j] for k in range(n)), 1 if i == j else 0)

    def test_rejected_arguments(self):
        with self.assertRaises(ValueError):
            determinant([])
        with self.assertRaises(ValueError):
            determinant(_matrix([[1, 2], [3]]))
        with self.assertRaises(ValueError):
            inverse(_matrix([[1, 2, 3], [4, 5, 6]]))
        with self.assertRaises(ValueError):
            solve_linear(_matrix([[1, 2], [3, 4]]), [from_int_pair(1)])
        with self.assertRaises(ZeroDivisionError):
            determinant([[((1, 0), (3, -2))]])


def _poly_mul(P, Q):
    out = [Fraction(0)] * (len(P) + len(Q) - 1)
    for i, a in enumerate(P):
        for j, b in enumerate(Q):
            out[i + j] += a * b
    return out


def _poly_at(P, x):
    v = Fraction(0)
    for c in P:
        v = v * x + c
    return v


class Polynomials(unittest.TestCase):
    def roots(self, coeffs):
        roots, rest = poly_rational_roots([_R(c) for c in coeffs])
        return sorted((_F(X), m) for X, m in roots), rest

    def test_examples(self):
        P = [_R(c) for c in (2, -3, -11, 6)]
        self.assertEqual(to_ratio(poly_eval(P, from_ratio(1, 3))), (56, 27))
        self.assertEqual(to_ratio(poly_eval([_R(5)], from_ratio(7, 3))), (5, 1))
        self.assertEqual(self.roots((2, -3, -11, 6)), ([(-2, 1), (Fraction(1, 2), 1), (3, 1)], [1]))
        self.assertEqual(self.roots((1, 0, 0, 0, 1)), ([], [1, 0, 0, 0, 1]))
        self.assertEqual(self.roots((1, 0, 0)), ([(0, 2)], [1]))
        self.assertEqual(self.roots((5,)), ([], [1]))
        self.assertEqual(self.roots((0, 0, -3, 6)), ([(2, 1)], [1]))
        self.assertEqual(self.roots((4, -4, 5, -4, 1)), ([(Fraction(1, 2), 2)], [1, 0, 1]))
        self.assertEqual(self.roots(("1/2", "-5/12", "1/12")), ([(Fraction(1, 3), 1), (Fraction(1, 2), 1)], [1]))

    def test_the_roots_1_to_12(self):
        P = [Fraction(1)]
        for r in range(1, 13):
            P = _poly_mul(P, [Fraction(1), Fraction(-r)])
        self.assertEqual(self.roots(P), ([(r, 1) for r in range(1, 13)], [1]))
        # beside the root 12, where double precision gets even the sign wrong
        x = Fraction(1200000000001, 100000000000)
        got = poly_eval([_R(c) for c in P], _R(x))
        self.assertEqual(_F(got), _poly_at(P, x))
        self.assertGreater(_F(got), 0)
        self.assertTrue(is_normal(got))

    def test_horner_against_fraction(self):
        rng = random.Random(SEED + 14)
        for _ in range(600):
            P = [Fraction(rng.randint(-20, 20), rng.randint(1, 9)) for _ in range(rng.randint(1, 9))]
            x = Fraction(rng.randint(-20, 20), rng.randint(1, 9))
            self.assertEqual(_F(poly_eval([_R(c) for c in P], _R(x))), _poly_at(P, x))

    def test_roots_of_constructed_polynomials(self):
        rng = random.Random(SEED + 15)
        irreducible = ([1], [1, 0, 1], [1, 0, -2], [2, 1, 3], [1, 0, 0, 0, 1])
        for _ in range(200):
            rest = rng.choice(irreducible)
            P, want = [Fraction(c) for c in rest], {}
            for _ in range(rng.randint(0, 4)):
                r = Fraction(rng.randint(-5, 5), rng.randint(1, 4))
                want[r] = want.get(r, 0) + 1
                P = _poly_mul(P, [Fraction(1), -r])
            scale = Fraction(rng.choice((-1, 1)) * rng.randint(1, 9), rng.randint(1, 6))
            got, left = self.roots([c * scale for c in P])
            self.assertEqual(got, sorted(want.items()))
            self.assertEqual(left, list(rest))

    def test_rejected_arguments(self):
        with self.assertRaises(ValueError):
            poly_eval([], from_ratio(1, 2))
        with self.assertRaises(ValueError):
            poly_rational_roots([from_int_pair(0), from_int_pair(0)])
        with self.assertRaises(ValueError):                # a constant term beyond trial division
            poly_rational_roots([from_int_pair(1), from_int_pair(0), from_int_pair((2 ** 31 - 1) * (2 ** 61 - 1))])


class GeneralSolution(unittest.TestCase):
    """rank, null_space and solve_general against elimination on Fractions."""

    @staticmethod
    def reference_rank(A):
        M, rk = [row[:] for row in A], 0
        for k in range(len(M[0])):
            pr = next((i for i in range(rk, len(M)) if M[i][k] != 0), None)
            if pr is None:
                continue
            M[rk], M[pr] = M[pr], M[rk]
            for i in range(rk + 1, len(M)):
                f = M[i][k] / M[rk][k]
                M[i] = [x - f * y for x, y in zip(M[i], M[rk])]
            rk += 1
        return rk

    def test_examples(self):
        A = _matrix([[1, 2, 3], [4, 5, 6], [7, 8, 9]])
        self.assertEqual(rank(A), 2)
        self.assertEqual([[to_ratio(c) for c in v] for v in null_space(A)], [[(1, 1), (-2, 1), (1, 1)]])
        self.assertIsNone(solve_general(A, [_R(c) for c in (1, 2, 4)]))
        x0, basis = solve_general(A, [_R(c) for c in (6, 15, 24)])
        self.assertEqual([to_ratio(c) for c in x0], [(0, 1), (3, 1), (0, 1)])
        self.assertEqual(len(basis), 1)
        # two equations, three unknowns; three equations, two unknowns
        x0, basis = solve_general(_matrix([[1, 1, 1], [1, -1, 2]]), [_R(6), _R(5)])
        self.assertEqual([to_ratio(c) for c in x0], [(11, 2), (1, 2), (0, 1)])
        self.assertEqual([[to_ratio(c) for c in v] for v in basis], [[(-3, 2), (1, 2), (1, 1)]])
        x0, basis = solve_general(_matrix([[1, 1], [1, -1], [2, 1]]), [_R(3), _R(1), _R(5)])
        self.assertEqual(([to_ratio(c) for c in x0], basis), ([(2, 1), (1, 1)], []))
        self.assertIsNone(solve_general(_matrix([[1, 1], [1, -1], [2, 1]]), [_R(3), _R(1), _R(6)]))
        self.assertEqual(rank(_matrix([[1, 2, 3, 4], [1, 0, 1, 0]])), 2)
        self.assertEqual(rank(_matrix([[0, 0], [0, 0]])), 0)
        self.assertEqual(len(null_space(_matrix([[0, 0], [0, 0]]))), 2)
        self.assertEqual(null_space(_matrix([[1, 2], [3, 4]])), [])
        # a pivot found below the first row, and a free column in front
        self.assertEqual([[to_ratio(c) for c in v] for v in null_space(_matrix([[0, 0, 1], [0, 2, 4]]))], [[(1, 1), (0, 1), (0, 1)]])

    def test_random(self):
        rng = random.Random(SEED + 15)
        shapes = {}
        for _ in range(400):
            n, m = rng.randint(1, 5), rng.randint(1, 5)
            F = [[Fraction(rng.randint(-4, 4), rng.randint(1, 3)) for _ in range(m)] for _ in range(n)]
            for _ in range(rng.randint(0, 2)):                 # dependent rows make every rank occur
                i, j = rng.randrange(n), rng.randrange(n)
                if i != j:
                    F[i] = [x * 2 - y for x, y in zip(F[j], F[i])] if rng.random() < .5 else F[j][:]
            A = [[_R(c) for c in row] for row in F]
            rk = rank(A)
            self.assertEqual(rk, self.reference_rank(F))
            basis = null_space(A)
            self.assertEqual(len(basis), m - rk)
            for v in basis:
                self.assertTrue(all(is_normal(c) for c in v))
                self.assertTrue(all(sum(a * _F(c) for a, c in zip(row, v)) == 0 for row in F))
            self.assertEqual(self.reference_rank([[_F(c) for c in v] for v in basis]) if basis else 0, m - rk)
            consistent = rng.random() < .6
            if consistent:
                x = [Fraction(rng.randint(-5, 5), rng.randint(1, 4)) for _ in range(m)]
                b = [sum(a * c for a, c in zip(row, x)) for row in F]
            else:
                b = [Fraction(rng.randint(-5, 5), rng.randint(1, 4)) for _ in range(n)]
            solvable = self.reference_rank([row + [c] for row, c in zip(F, b)]) == rk
            got = solve_general(A, [_R(c) for c in b])
            self.assertEqual(got is not None, solvable)
            if got:
                x0, basis2 = got
                self.assertEqual(basis2, basis)
                self.assertTrue(all(is_normal(c) for c in x0))
                self.assertEqual([sum(a * _F(c) for a, c in zip(row, x0)) for row in F], b)
                if n == m and rk == n:
                    self.assertEqual(x0, solve_linear(A, [_R(c) for c in b]))
            shapes[(got is None, rk == m)] = shapes.get((got is None, rk == m), 0) + 1
        self.assertEqual(len(shapes), 4)                       # no solution or some, unique or not

    def test_rejects(self):
        for bad in ([], [[]], [[_R(1), _R(2)], [_R(3)]]):
            with self.assertRaises(ValueError):
                rank(bad)
        with self.assertRaises(ValueError):
            solve_general(_matrix([[1, 2], [3, 4]]), [_R(1)])
        with self.assertRaises(ZeroDivisionError):
            rank([[((1, 0), (0, 0))]])


def _pmul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def _ptrim(a):
    a = list(a)
    while len(a) > 1 and a[0] == 0:
        a.pop(0)
    return a


class PolynomialArithmetic(unittest.TestCase):
    P = staticmethod(lambda coeffs: [_R(c) for c in coeffs])
    F = staticmethod(lambda poly: [_F(c) for c in poly])

    def test_examples(self):
        P, F = self.P, self.F
        a, b = P((1, 0, -5, 0, 4)), P((2, -3, -2))
        self.assertEqual(F(poly_add(a, b)), [1, 0, -3, -3, 2])
        self.assertEqual(F(poly_sub(a, a)), [0])
        self.assertEqual(F(poly_mul(a, b)), [2, -3, -12, 15, 18, -12, -8])
        q, r = poly_divmod(a, b)
        self.assertEqual((F(q), F(r)), ([Fraction(1, 2), Fraction(3, 4), Fraction(-7, 8)], [Fraction(-9, 8), Fraction(9, 4)]))
        self.assertEqual(F(poly_gcd(a, b)), [1, -2])
        self.assertEqual(F(poly_derivative(a)), [4, 0, -10, 0])
        self.assertEqual(F(poly_derivative(P((7,)))), [0])
        self.assertEqual(F(poly_gcd(P((1, -3, 3, -1)), poly_derivative(P((1, -3, 3, -1))))), [1, -2, 1])
        self.assertEqual(F(poly_gcd(P((0,)), P((0,)))), [0])
        self.assertEqual(F(poly_gcd(P((0,)), P((3, 6)))), [1, 2])
        self.assertEqual((F(poly_divmod(b, a)[0]), F(poly_divmod(b, a)[1])), ([0], [2, -3, -2]))
        self.assertEqual(F(poly_add(P((0, 0, 1)), P((0,)))), [1])
        with self.assertRaises(ZeroDivisionError):
            poly_divmod(a, P((0, 0)))
        with self.assertRaises(ValueError):
            poly_add([], a)

    def test_random(self):
        rng = random.Random(SEED + 16)
        rnd = lambda k: [Fraction(rng.randint(-6, 6), rng.randint(1, 4)) for _ in range(k)]
        for _ in range(400):
            fa, fb = rnd(rng.randint(1, 6)), rnd(rng.randint(1, 5))
            a, b = self.P(fa), self.P(fb)
            n = max(len(fa), len(fb))
            pa, pb = [Fraction(0)] * (n - len(fa)) + fa, [Fraction(0)] * (n - len(fb)) + fb
            self.assertEqual(self.F(poly_add(a, b)), _ptrim([x + y for x, y in zip(pa, pb)]))
            self.assertEqual(self.F(poly_sub(a, b)), _ptrim([x - y for x, y in zip(pa, pb)]))
            prod = poly_mul(a, b)
            self.assertEqual(self.F(prod), _ptrim(_pmul(_ptrim(fa), _ptrim(fb))))
            self.assertTrue(all(is_normal(c) for c in prod))
            k = len(_ptrim(fa)) - 1
            self.assertEqual(self.F(poly_derivative(a)), _ptrim([c * (k - i) for i, c in enumerate(_ptrim(fa)[:k])] or [0]))
            if any(fb):
                q, r = poly_divmod(a, b)
                self.assertTrue(len(r) < len(_ptrim(fb)) or self.F(r) == [0] and len(_ptrim(fb)) == 1)
                self.assertEqual(self.F(poly_add(poly_mul(b, q), r)), _ptrim(fa))
                # a common factor is found again by the gcd
                c = self.P(rnd(rng.randint(2, 3)))
                if any(self.F(c)):
                    g = poly_gcd(poly_mul(a, c), poly_mul(b, c))
                    if any(fa):
                        self.assertEqual(self.F(g)[0], 1)
                        self.assertEqual(self.F(poly_divmod(g, c)[1]), [0])
                        self.assertEqual(self.F(poly_divmod(poly_mul(a, c), g)[1]), [0])
                        self.assertEqual(self.F(poly_divmod(poly_mul(b, c), g)[1]), [0])


class RealRoots(unittest.TestCase):
    P = staticmethod(lambda coeffs: [_R(c) for c in coeffs])

    def test_examples(self):
        P = self.P
        p = P((1, -1, -5, 5, 6, -6))                           # (x - 1)(x^2 - 2)(x^2 - 3)
        self.assertEqual(poly_count_real_roots(p), 5)
        self.assertEqual(poly_count_real_roots(p, _R(0), None), 3)
        self.assertEqual(poly_count_real_roots(p, _R(0), _R(1)), 1)      # the end hi belongs to the interval
        self.assertEqual(poly_count_real_roots(p, _R(1), _R("3/2")), 1)  # the end lo does not
        roots = poly_real_roots(p)
        self.assertEqual(len(roots), 5)
        self.assertEqual([lo == hi for lo, hi in roots], [False, False, True, False, False])
        self.assertEqual(to_ratio(roots[2][0]), (1, 1))
        for (lo, hi), square in zip(roots[:2] + roots[3:], (3, 2, 2, 3)):
            lo, hi = _F(lo), _F(hi)
            self.assertTrue(lo < hi and hi - lo < Fraction(1, 10 ** 7))
            self.assertTrue(min(lo * lo, hi * hi) < square < max(lo * lo, hi * hi))
        self.assertEqual(poly_count_real_roots(P((1, 0, 1))), 0)
        self.assertEqual(poly_real_roots(P((1, 0, 1))), [])
        self.assertEqual(poly_real_roots(P((5,))), [])
        self.assertEqual(poly_count_real_roots(P((1, -3, 3, -1))), 1)    # a triple root counts once
        self.assertEqual([to_ratio(lo) for lo, hi in poly_real_roots(P((1, -3, 3, -1)))], [(1, 1)])
        self.assertEqual(len(poly_sturm_chain(P((1, 0, -2)))), 3)
        lo, hi = poly_real_roots(P((1, 0, -2)), digits=30)[1]
        self.assertTrue(_F(lo) ** 2 < 2 < _F(hi) ** 2 and _F(hi) - _F(lo) < Fraction(1, 10 ** 30))
        lo, hi = poly_real_roots(P((1, 0, -2)), digits=0)[1]
        self.assertTrue(_F(hi) - _F(lo) < 1)
        for bad in ((0,), (0, 0)):
            with self.assertRaises(ValueError):
                poly_count_real_roots(P(bad))
        with self.assertRaises(ValueError):
            poly_count_real_roots(p, _R(2), _R(1))
        with self.assertRaises(ValueError):
            poly_real_roots(p, digits=-1)

    def test_random(self):
        rng = random.Random(SEED + 17)
        for _ in range(150):
            rational = sorted({Fraction(rng.randint(-8, 8), rng.randint(1, 4)) for _ in range(rng.randint(0, 4))})
            surds = sorted({rng.choice((2, 3, 5, 6, 7)) for _ in range(rng.randint(0, 2))})
            f = [Fraction(rng.randint(1, 3))]
            for r in rational:
                for _ in range(rng.randint(1, 2)):             # some roots twice
                    f = _pmul(f, [Fraction(1), -r])
            for d in surds:
                f = _pmul(f, [Fraction(1), Fraction(0), Fraction(-d)])
            if rng.random() < .4:
                f = _pmul(f, [Fraction(1), Fraction(rng.randint(-2, 2)), Fraction(rng.randint(3, 6))])   # no real root
            p = [_R(c) for c in f]
            self.assertEqual(poly_count_real_roots(p), len(rational) + 2 * len(surds))
            roots = poly_real_roots(p)
            self.assertEqual(len(roots), len(rational) + 2 * len(surds))
            ends = [(_F(lo), _F(hi)) for lo, hi in roots]
            self.assertTrue(all(a[1] < b[0] for a, b in zip(ends, ends[1:])))
            self.assertEqual(sorted(lo for lo, hi in ends if lo == hi), rational)
            found = sorted(lo for lo, hi in ends if lo != hi)
            self.assertEqual(len(found), 2 * len(surds))
            for lo, hi in ends:
                if lo != hi:
                    self.assertTrue(hi - lo < Fraction(1, 10 ** 7))
                    self.assertTrue(any(min(lo * lo, hi * hi) < d < max(lo * lo, hi * hi) for d in surds))
            # the count on an interval against the known roots, the ends included as stated
            a, b = sorted((Fraction(rng.randint(-9, 9), rng.randint(1, 3)), Fraction(rng.randint(-9, 9), rng.randint(1, 3))))
            inside = sum(1 for r in rational if a < r <= b) + sum(1 for d in surds for s in (1, -1) if (s > 0 and a * abs(a) < d and (b > 0 and b * b > d)) or (s < 0 and (a < 0 and a * a > d) and -b * abs(b) < d))
            self.assertEqual(poly_count_real_roots(p, _R(a), _R(b)), inside)

    def test_roots_1_to_12(self):
        f = [Fraction(1)]
        for r in range(1, 13):
            f = _pmul(f, [Fraction(1), Fraction(-r)])
        roots = poly_real_roots([_R(c) for c in f])
        self.assertEqual([to_ratio(lo) for lo, hi in roots], [(r, 1) for r in range(1, 13)])
        self.assertTrue(all(lo == hi for lo, hi in roots))


def from_int_pair(n):
    """The integer n as a register fraction n/1."""
    return from_ratio(n, 1)


if __name__ == "__main__":
    unittest.main(verbosity=2)
