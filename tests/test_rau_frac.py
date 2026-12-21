"""rau_frac.c must return exactly the register pairs rau.py returns.

The C program prints test vectors with --dump; every line is recomputed here
with rau.py.  The test needs a C compiler (cc, gcc or clang on the path), or
the path of an already built program in the environment variable
RAU_FRAC_EXE; it is skipped when neither is there.
"""
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = os.path.join(os.path.dirname(__file__), os.pardir)
sys.path.insert(0, ROOT)

from rau import (from_ratio, to_ratio, frac_add, frac_sub, frac_mul, frac_div, frac_cmp, frac_pow,
                 frac_abs, frac_floor, frac_ceil, frac_min, frac_max, frac_gcd, frac_lcm, frac_sum,
                 expansion, factorize, solve_linear, determinant, inverse, poly_eval, poly_rational_roots,
                 rank, null_space, solve_general, poly_add, poly_sub, poly_mul, poly_divmod,
                 poly_derivative, poly_gcd, poly_sturm_chain, poly_count_real_roots, _isolate)

BINARY = {"add": frac_add, "sub": frac_sub, "mul": frac_mul, "div": frac_div,
          "min": frac_min, "max": frac_max, "gcd": frac_gcd, "lcm": frac_lcm}


def flat(X):
    return [X[0][0], X[0][1], X[1][0], X[1][1]]


def build(folder):
    """The path of rau_frac, built in folder if need be; None without a compiler."""
    given = os.environ.get("RAU_FRAC_EXE")
    if given:
        return given
    for cc in (os.environ.get("CC"), "cc", "gcc", "clang"):
        if cc and shutil.which(cc):
            exe = os.path.join(folder, "rau_frac.exe" if os.name == "nt" else "rau_frac")
            subprocess.check_call([cc, "-O2", "-o", exe, os.path.join(ROOT, "rau_frac.c")])
            return exe
    return None


class WordSizeFractions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.folder = tempfile.mkdtemp()
        cls.exe = build(cls.folder)
        if cls.exe is None:
            shutil.rmtree(cls.folder, ignore_errors=True)
            raise unittest.SkipTest("no C compiler found and RAU_FRAC_EXE is not set")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.folder, ignore_errors=True)

    def test_self_test_passes(self):
        out = subprocess.check_output([self.exe], universal_newlines=True)
        self.assertIn("checks passed", out)
        # the last harmonic number that fits, as the program reports it
        n = int(out.split("H_")[1].split()[0])
        p, q = out.split("= ")[1].split()[0].split("/")
        self.assertEqual(to_ratio(frac_sum(from_ratio(1, k) for k in range(1, n + 1))), (int(p), int(q)))

    def test_vectors_agree_with_rau_py(self):
        out = subprocess.check_output([self.exe, "--dump"], universal_newlines=True)
        seen = {}
        for line in out.splitlines():
            left, right = line.split(" = ")
            name, args = left.split()[0], [int(v) for v in left.split()[1:]]
            got = [int(v) for v in right.split()]
            if name in BINARY:
                want = flat(BINARY[name](from_ratio(args[0], args[1]), from_ratio(args[2], args[3])))
            elif name == "cmp":
                want = [frac_cmp(from_ratio(args[0], args[1]), from_ratio(args[2], args[3]))]
            elif name == "abs":
                want = flat(frac_abs(from_ratio(*args)))
            elif name == "flo":
                want = [frac_floor(from_ratio(*args)), frac_ceil(from_ratio(*args))]
            elif name == "pow":
                want = flat(frac_pow(from_ratio(args[0], args[1]), args[2]))
            elif name == "exp":
                neg, whole, digits, period = expansion(from_ratio(args[0], args[1]), args[2], args[3])
                want = [int(neg), whole, -1 if period is None else period, len(digits)] + digits
            elif name == "fac":
                factors, rest = factorize(args[0])
                want = [len(factors)] + [v for pair in factors for v in pair] + [rest]
            elif name == "lin":
                n, cells = args[0], [from_ratio(args[i], args[i + 1]) for i in range(1, len(args), 2)]
                A, b = [cells[i * n:(i + 1) * n] for i in range(n)], cells[n * n:]
                det = determinant(A)
                regular = to_ratio(det)[0] != 0
                want = [int(regular)] + flat(det)
                if regular:
                    for x in solve_linear(A, b):
                        want += flat(x)
                    for row in inverse(A):
                        for c in row:
                            want += flat(c)
                else:
                    with self.assertRaises(ValueError):
                        solve_linear(A, b)
            elif name == "pol":
                k, d = args[0], args[1]
                coeffs = [from_ratio(w, d) for w in args[2:2 + k]]
                x = from_ratio(args[2 + k], args[3 + k])
                roots, rest = poly_rational_roots(coeffs)
                want = flat(poly_eval(coeffs, x)) + [len(roots)]
                for X, m in roots:
                    want += flat(X) + [m]
                want += [len(rest)] + rest
            elif name == "rnk":
                n, m = args[0], args[1]
                cells = [from_ratio(args[i], args[i + 1]) for i in range(2, len(args), 2)]
                A, b = [cells[i * m:(i + 1) * m] for i in range(n)], cells[n * m:]
                basis = null_space(A)
                want = [rank(A), len(basis)] + [v for vec in basis for c in vec for v in flat(c)]
                if got[-1] == -1:                  # the range ended inside solve_general
                    got, name = got[:-1], "rnk-cut"
                else:
                    general = solve_general(A, b)
                    want += [0] if general is None else [1] + [v for c in general[0] for v in flat(c)]
                    if general is not None:
                        self.assertEqual(general[1], basis)
            elif name == "par":
                ka, kb = args[0], args[1]
                cells = [from_ratio(args[i], args[i + 1]) for i in range(2, len(args), 2)]
                a, b = cells[:ka], cells[ka:]
                quo, rem = poly_divmod(a, b)
                polys = [poly_add(a, b), poly_sub(a, b), poly_mul(a, b), poly_derivative(a), poly_gcd(a, b), quo, rem]
                want = []
                for poly in polys:
                    want += [len(poly)] + [v for c in poly for v in flat(c)]
                want += [0]
                if got[-1] == -1:                  # the range ended: what was printed before must still agree
                    got, name = got[:-1], "par-cut"
                    want = want[:len(got)]
            elif name == "stu":
                k, d = args[0], args[1]
                coeffs = [from_ratio(w, d) for w in args[2:2 + k]]
                lo, hi = from_ratio(args[2 + k], args[3 + k]), from_ratio(args[4 + k], args[5 + k])
                want = [poly_count_real_roots(coeffs), poly_count_real_roots(coeffs, lo, hi)]
                if got[2] == -1:                   # the range ended while the roots were being isolated
                    got, name = got[:2], "stu-cut"
                else:
                    cut = _isolate(poly_sturm_chain(coeffs))
                    want += [len(cut)] + [v for a, b in cut for v in a + b]
                    self.assertEqual(len(cut), want[0])
            else:
                self.fail("unknown vector: " + line)
            seen[name] = seen.get(name, 0) + 1
            self.assertEqual(got, want, line)
        for name in list(BINARY) + ["cmp", "abs", "flo", "pow", "exp", "fac", "lin", "pol", "rnk", "par", "stu"]:
            self.assertGreater(seen.get(name, 0), 200, name)


if __name__ == "__main__":
    unittest.main(verbosity=2)
