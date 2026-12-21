/* rau_frac.c — register fractions on 64-bit words (not part of the paper).
 *
 * The rational layer of rau.py, Algorithm 3, and the additions of versions 1.4
 * (functions, expansion in a base, prime factors, linear systems, determinant
 * and inverse, polynomials) and 1.5 (rank, null space and general solution;
 * arithmetic of polynomials; real roots by Sturm's theorem), with every
 * register one signed 64-bit word.
 *
 * rau.py computes with arbitrary-precision integers; here the range is
 * bounded.  Every addition and multiplication is checked, and an operation
 * whose exact result does not fit sets RAU_OVERFLOW in rau_err instead of
 * wrapping around.  Until that happens the registers are exactly the ones
 * rau.py returns: "./rau_frac --dump" prints vectors that
 * tests/test_rau_frac.py compares with rau.py pair by pair.
 *
 *   cc -O2 -o rau_frac rau_frac.c        (C99; gcc, clang or MSVC)
 *   ./rau_frac            self-test, and where the 64-bit range ends
 *   ./rau_frac --dump     test vectors for cross-checking with rau.py
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct { int64_t a, b; } reg;          /* value 2a + 3b */
typedef struct { reg p, q; } frac;             /* value(p) / value(q), value(q) != 0 */

enum { RAU_OVERFLOW = 1,                       /* a result left the 64-bit range */
       RAU_ZERO = 2,                           /* zero-valued denominator or divisor */
       RAU_DOMAIN = 4 };                       /* 0^0, a singular matrix, a bad argument */
static int rau_err;                            /* sticky: cleared only by the caller */

#define MAXN 8                                 /* unknowns of a linear system */
#define MAXC 13                                /* coefficients of a polynomial: degree 12 */
#define MAXDIV 4096                            /* divisors of one coefficient */

/* ---- checked 64-bit arithmetic ------------------------------------------ */
static int64_t ck_add(int64_t x, int64_t y)
{
    if ((y > 0 && x > INT64_MAX - y) || (y < 0 && x < INT64_MIN - y)) { rau_err |= RAU_OVERFLOW; return 0; }
    return x + y;
}
static int64_t ck_neg(int64_t x)
{
    if (x == INT64_MIN) { rau_err |= RAU_OVERFLOW; return 0; }
    return -x;
}
static int64_t ck_sub(int64_t x, int64_t y)
{
    if ((y < 0 && x > INT64_MAX + y) || (y > 0 && x < INT64_MIN + y)) { rau_err |= RAU_OVERFLOW; return 0; }
    return x - y;
}
static int64_t ck_mul(int64_t x, int64_t y)
{
    int64_t r;
    if (x == 0 || y == 0) return 0;
    if (x == INT64_MIN || y == INT64_MIN) { rau_err |= RAU_OVERFLOW; return 0; }
    r = (int64_t)((uint64_t)x * (uint64_t)y);
    if (r == INT64_MIN || r / y != x) { rau_err |= RAU_OVERFLOW; return 0; }
    return r;
}
static int64_t ck_abs(int64_t x) { return x < 0 ? ck_neg(x) : x; }
static int64_t floor_div(int64_t p, int64_t q) /* q > 0 */
{ int64_t d = p / q; return (p % q < 0) ? d - 1 : d; }

/* ---- Algorithm 1: register integers -------------------------------------- */
static reg mk(int64_t a, int64_t b) { reg r; r.a = a; r.b = b; return r; }
static int64_t value(reg r)                    /* formula (1) */
{ return ck_add(ck_mul(2, r.a), ck_mul(3, r.b)); }
static reg canon(int64_t n)                    /* formula (3c): n = 2q + r, kappa = (q - r, r) */
{ int64_t r = n & 1, q = (n - r) / 2; return mk(q - r, r); }
static reg reg_add(reg x, reg y) { return mk(ck_add(x.a, y.a), ck_add(x.b, y.b)); }      /* (4) */
static reg reg_sub(reg x, reg y) { return mk(ck_sub(x.a, y.a), ck_sub(x.b, y.b)); }
static reg reg_mul(reg x, reg y)               /* formula (5) */
{
    return mk(ck_mul(2, ck_mul(x.a, y.a)),
              ck_add(ck_mul(2, ck_add(ck_mul(x.a, y.b), ck_mul(x.b, y.a))), ck_mul(3, ck_mul(x.b, y.b))));
}

/* ---- Algorithm 2: reduction ---------------------------------------------- */
static int64_t gcd64(int64_t x, int64_t y)
{
    x = ck_abs(x); y = ck_abs(y);
    while (y != 0) { int64_t t = x % y; x = y; y = t; }
    return x;
}
static frac mkf(reg p, reg q) { frac f; f.p = p; f.q = q; return f; }
static frac frac_zero(void) { return mkf(canon(0), canon(1)); }
static frac frac_one(void)  { return mkf(canon(1), canon(1)); }
static frac from_ratio(int64_t p, int64_t q)   /* verbatim: not reduced, sign of q kept */
{ if (q == 0) { rau_err |= RAU_ZERO; return frac_zero(); } return mkf(canon(p), canon(q)); }
static frac reduce_fraction(reg P, reg Q)      /* normal form: canonical, coprime, denominator > 0 */
{
    int64_t num = value(P), den = value(Q), g;
    if (den == 0) { rau_err |= RAU_ZERO; return frac_zero(); }
    g = gcd64(num, den);
    if (g == 0) return frac_zero();            /* only after an overflow */
    if (den < 0) g = -g;
    return mkf(canon(num / g), canon(den / g));
}
static void to_ratio(frac X, int64_t *p, int64_t *q)
{ frac R = reduce_fraction(X.p, X.q); *p = value(R.p); *q = value(R.q); }
static int is_zero(frac X) { return value(X.p) == 0; }
static int same_frac(frac X, frac Y)
{ return X.p.a == Y.p.a && X.p.b == Y.p.b && X.q.a == Y.q.a && X.q.b == Y.q.b; }

/* ---- Algorithm 3: rational arithmetic ------------------------------------ */
static frac frac_add(frac X, frac Y)           /* formula (7a) */
{ return reduce_fraction(reg_add(reg_mul(X.p, Y.q), reg_mul(Y.p, X.q)), reg_mul(X.q, Y.q)); }
static frac frac_sub(frac X, frac Y)           /* formula (7b) */
{ return reduce_fraction(reg_sub(reg_mul(X.p, Y.q), reg_mul(Y.p, X.q)), reg_mul(X.q, Y.q)); }
static frac frac_mul(frac X, frac Y)           /* formula (7c) */
{ return reduce_fraction(reg_mul(X.p, Y.p), reg_mul(X.q, Y.q)); }
static frac frac_div(frac X, frac Y)           /* formula (7d) */
{
    if (value(Y.q) == 0 || is_zero(Y)) { rau_err |= RAU_ZERO; return frac_zero(); }
    return reduce_fraction(reg_mul(X.p, Y.q), reg_mul(X.q, Y.p));
}
static int frac_cmp(frac X, frac Y)            /* -1, 0, 1 from the cross-products of (6b) */
{
    int64_t qx = value(X.q), qy = value(Y.q), l, r;
    int s;
    if (qx == 0 || qy == 0) { rau_err |= RAU_ZERO; return 0; }
    l = value(reg_mul(X.p, Y.q)); r = value(reg_mul(Y.p, X.q));
    s = (l > r) - (l < r);
    return ((qx < 0) != (qy < 0)) ? -s : s;
}
static frac frac_pow(frac X, int n)            /* repeated squaring, every product (7c) */
{
    frac base, R;
    unsigned m = n < 0 ? 0u - (unsigned)n : (unsigned)n, bit;
    if (value(X.q) == 0) { rau_err |= RAU_ZERO; return frac_zero(); }
    if (is_zero(X)) {
        if (n == 0) { rau_err |= RAU_DOMAIN; return frac_zero(); }
        if (n < 0)  { rau_err |= RAU_ZERO;   return frac_zero(); }
    }
    if (m == 0) return frac_one();
    base = n < 0 ? mkf(X.q, X.p) : X;
    R = reduce_fraction(base.p, base.q);
    for (bit = 1u << 31; !(m & bit); bit >>= 1) ;
    for (bit >>= 1; bit; bit >>= 1) {
        R = frac_mul(R, R);
        if (m & bit) R = frac_mul(R, base);
    }
    return R;
}

/* ---- version 1.4: functions ----------------------------------------------- */
static frac frac_abs(frac X)
{ int64_t p, q; to_ratio(X, &p, &q); return mkf(canon(ck_abs(p)), canon(q)); }
static int64_t frac_floor(frac X) { int64_t p, q; to_ratio(X, &p, &q); return floor_div(p, q); }
static int64_t frac_ceil(frac X)  { int64_t p, q; to_ratio(X, &p, &q); return -floor_div(ck_neg(p), q); }
static frac frac_min(frac X, frac Y) { frac B = frac_cmp(Y, X) < 0 ? Y : X; return reduce_fraction(B.p, B.q); }
static frac frac_max(frac X, frac Y) { frac B = frac_cmp(Y, X) > 0 ? Y : X; return reduce_fraction(B.p, B.q); }
/* gcd(p1/q1, p2/q2) = gcd(p1 q2, p2 q1) / (q1 q2); the lcm likewise */
static frac frac_gcd_lcm(frac X, frac Y, int want_lcm)
{
    int64_t p1, q1, p2, q2, x, y, g, num;
    to_ratio(X, &p1, &q1); to_ratio(Y, &p2, &q2);
    x = ck_abs(ck_mul(p1, q2)); y = ck_abs(ck_mul(p2, q1));
    g = gcd64(x, y);
    num = !want_lcm ? g : g == 0 ? 0 : ck_mul(x / g, y);
    return reduce_fraction(canon(num), canon(ck_mul(q1, q2)));
}
static frac frac_gcd(frac X, frac Y) { return frac_gcd_lcm(X, Y, 0); }
static frac frac_lcm(frac X, frac Y) { return frac_gcd_lcm(X, Y, 1); }
static frac frac_sum(const frac *t, int n)
{ frac R = frac_zero(); int i; for (i = 0; i < n; i++) R = frac_add(R, t[i]); return R; }
static frac frac_prod(const frac *t, int n)
{ frac R = frac_one(); int i; for (i = 0; i < n; i++) R = frac_mul(R, t[i]); return R; }

/* The digits of X in the given base, by long division.  At most limit digits
   are written to digits[]; rem[] is scratch of the same length.  *period is
   the number of digits at the end that repeat for ever, 0 when the expansion
   ends, -1 when no repetition was found within limit.  Returns the count. */
static int expansion(frac X, int base, int limit, int *neg, int64_t *whole, int *digits, int64_t *rem, int *period)
{
    int64_t p, q, r;
    int n = 0, i, at = -1;
    if (base < 2) { rau_err |= RAU_DOMAIN; return 0; }
    to_ratio(X, &p, &q);
    *neg = p < 0; p = ck_abs(p);
    *whole = p / q; r = p % q;
    while (r != 0 && n < limit) {
        int64_t t;
        for (i = 0, at = -1; i < n; i++) if (rem[i] == r) { at = i; break; }
        if (at >= 0) break;
        rem[n] = r;
        t = ck_mul(r, base);
        digits[n++] = (int)(t / q);
        r = t % q;
    }
    if (r != 0 && at < 0) for (i = 0; i < n; i++) if (rem[i] == r) { at = i; break; }
    *period = r == 0 ? 0 : at >= 0 ? n - at : -1;
    return n;
}

/* ---- version 1.4: prime factors ------------------------------------------- */
static uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m)   /* m < 2^63 */
{
    uint64_t r = 0;
    a %= m;
    while (b) { if (b & 1) { r += a; if (r >= m) r -= m; } a += a; if (a >= m) a -= m; b >>= 1; }
    return r;
}
static uint64_t powmod(uint64_t a, uint64_t e, uint64_t m)
{ uint64_t r = 1; a %= m; while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; } return r; }
static int is_prime64(int64_t n)               /* Miller-Rabin, proved for every 64-bit n */
{
    static const int B[13] = { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41 };
    uint64_t d, x, m = (uint64_t)n;
    int s = 0, i, j;
    if (n < 2) return 0;
    for (i = 0; i < 13; i++) if (n % B[i] == 0) return n == B[i];
    for (d = m - 1; !(d & 1); d >>= 1) s++;
    for (i = 0; i < 13; i++) {
        x = powmod((uint64_t)B[i], d, m);
        if (x == 1 || x == m - 1) continue;
        for (j = 1; j < s; j++) { x = mulmod(x, x, m); if (x == m - 1) break; }
        if (j >= s) return 0;
    }
    return 1;
}
/* n >= 1 by trial division up to bound: the prime powers, and in *rest 1 or
   the composite left unsplit.  Returns the number of primes (at most 15). */
static int factorize(int64_t n, int64_t bound, int64_t *prime, int *exp, int64_t *rest)
{
    int k = 0;
    int64_t d = 2;
    *rest = 1;
    if (n < 1) { rau_err |= RAU_DOMAIN; return 0; }
    while (d <= bound && d <= n / d) {
        if (n % d == 0) { int e = 0; while (n % d == 0) { n /= d; e++; } prime[k] = d; exp[k++] = e; }
        d += d == 2 ? 1 : 2;
    }
    if (n == 1) return k;
    if (d > n / d || is_prime64(n)) { prime[k] = n; exp[k++] = 1; }
    else *rest = n;
    return k;
}

/* ---- version 1.4: linear systems, determinant, inverse --------------------
   Gauss-Jordan elimination in place on n rows of w >= n fractions, row-major:
   the first n columns become the identity.  A pivot is the first entry of its
   column whose value is not zero.  The determinant is the product of the
   pivots, negated once for every exchange of rows.  Returns 0 when singular. */
static int eliminate(frac *M, int n, int w, frac *det)
{
    int k, i, j, odd = 0;
    frac d = frac_one();
    for (i = 0; i < n * w; i++) M[i] = reduce_fraction(M[i].p, M[i].q);
    for (k = 0; k < n; k++) {
        int pr = -1;
        frac piv;
        for (i = k; i < n; i++) if (!is_zero(M[i * w + k])) { pr = i; break; }
        if (pr < 0) { *det = frac_zero(); return 0; }
        if (pr != k) { for (j = 0; j < w; j++) { frac t = M[k * w + j]; M[k * w + j] = M[pr * w + j]; M[pr * w + j] = t; } odd = !odd; }
        piv = M[k * w + k];
        d = frac_mul(d, piv);
        for (j = 0; j < w; j++) M[k * w + j] = frac_div(M[k * w + j], piv);
        for (i = 0; i < n; i++) {
            frac f = M[i * w + k];
            if (i == k || is_zero(f)) continue;
            for (j = 0; j < w; j++) M[i * w + j] = frac_sub(M[i * w + j], frac_mul(f, M[k * w + j]));
        }
    }
    *det = odd ? frac_sub(frac_zero(), d) : d;
    return 1;
}
static int bad_size(int n) { if (n < 1 || n > MAXN) { rau_err |= RAU_DOMAIN; return 1; } return 0; }
static frac determinant(const frac *A, int n)  /* 0/1 exactly when A is singular */
{
    frac M[MAXN * MAXN], det = frac_zero();
    if (bad_size(n)) return det;
    memcpy(M, A, sizeof(frac) * (size_t)(n * n));
    eliminate(M, n, n, &det);
    return det;
}
static int solve_linear(const frac *A, const frac *b, int n, frac *x)   /* 0 when singular */
{
    frac M[MAXN * (MAXN + 1)], det;
    int i, j;
    if (bad_size(n)) return 0;
    for (i = 0; i < n; i++) { for (j = 0; j < n; j++) M[i * (n + 1) + j] = A[i * n + j]; M[i * (n + 1) + n] = b[i]; }
    if (!eliminate(M, n, n + 1, &det)) return 0;
    for (i = 0; i < n; i++) x[i] = M[i * (n + 1) + n];
    return 1;
}
static int inverse(const frac *A, int n, frac *inv)                      /* 0 when singular */
{
    frac M[MAXN * 2 * MAXN], det;
    int i, j;
    if (bad_size(n)) return 0;
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
        M[i * 2 * n + j] = A[i * n + j];
        M[i * 2 * n + n + j] = i == j ? frac_one() : frac_zero();
    }
    if (!eliminate(M, n, 2 * n, &det)) return 0;
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) inv[i * n + j] = M[i * 2 * n + n + j];
    return 1;
}

/* ---- version 1.4: polynomials ----------------------------------------------
   Coefficients from the highest power down.  horner() writes the running
   values to rows[]: the last is p(x), the others the quotient by (x - x0). */
static void horner(const frac *c, int k, frac x, frac *rows)
{
    int i;
    rows[0] = reduce_fraction(c[0].p, c[0].q);
    for (i = 1; i < k; i++) rows[i] = frac_add(frac_mul(rows[i - 1], x), c[i]);
}
static frac poly_eval(const frac *c, int k, frac x)
{
    frac rows[MAXC];
    if (k < 1 || k > MAXC) { rau_err |= RAU_DOMAIN; return frac_zero(); }
    horner(c, k, x, rows);
    return rows[k - 1];
}
static void whole(const frac *c, int k, int64_t *ints)    /* integers proportional to c, no common divisor */
{
    int64_t p[MAXC], q[MAXC], L = 1, g = 0;
    int i;
    for (i = 0; i < k; i++) { to_ratio(c[i], &p[i], &q[i]); L = ck_mul(L / gcd64(L, q[i]), q[i]); if (L == 0) L = 1; }
    for (i = 0; i < k; i++) { ints[i] = ck_mul(p[i], L / q[i]); g = gcd64(g, ints[i]); }
    if (g) for (i = 0; i < k; i++) ints[i] /= g;
}
static int cmp_i64(const void *x, const void *y)
{ int64_t a = *(const int64_t *)x, b = *(const int64_t *)y; return (a > b) - (a < b); }
static int divisors(int64_t n, int64_t *out)   /* sorted; -1 when n cannot be split or has too many */
{
    int64_t prime[16], rest;
    int exp[16], k, i, e, count = 1, m;
    k = factorize(n, 1000000, prime, exp, &rest);
    if (rest != 1) return -1;
    out[0] = 1;
    for (i = 0; i < k; i++) {
        int64_t pw = 1;
        m = count;
        if (count * (exp[i] + 1) > MAXDIV) return -1;
        for (e = 1; e <= exp[i]; e++) { int j; pw *= prime[i]; for (j = 0; j < m; j++) out[count++] = out[j] * pw; }
    }
    qsort(out, (size_t)count, sizeof(int64_t), cmp_i64);
    return count;
}
/* Every rational root with its multiplicity: roots[] and mult[], in the order
   found; rest[] receives the whole coefficients of the factor that is left,
   *nrest of them.  A root p/q in lowest terms has p dividing the constant
   term and q the leading coefficient; each candidate is tried by Horner's
   scheme and a root is divided out as often as it occurs.  Returns the
   number of distinct roots, or -1 with RAU_DOMAIN set. */
static int poly_rational_roots(const frac *c, int k, frac *roots, int *mult, int64_t *rest, int *nrest)
{
    static int64_t d0[MAXDIV], dn[MAXDIV];
    int64_t ints[MAXC];
    frac cur[MAXC], rows[MAXC];
    int n0, nn, i, j, s, len, nr = 0, zero = 0;
    if (k < 1 || k > MAXC) { rau_err |= RAU_DOMAIN; return -1; }
    whole(c, k, ints);
    for (i = 0; i < k && ints[i] == 0; i++) ;              /* leading zeros carry no degree */
    if (i == k) { rau_err |= RAU_DOMAIN; return -1; }      /* the zero polynomial */
    len = k - i;
    memmove(ints, ints + i, sizeof(int64_t) * (size_t)len);
    while (len > 1 && ints[len - 1] == 0) { len--; zero++; }
    if (zero) { roots[nr] = frac_zero(); mult[nr++] = zero; }
    for (i = 0; i < len; i++) cur[i] = from_ratio(ints[i], 1);
    if (len > 1) {
        n0 = divisors(ck_abs(ints[len - 1]), d0);
        nn = divisors(ck_abs(ints[0]), dn);
        if (n0 < 0 || nn < 0) { rau_err |= RAU_DOMAIN; return -1; }
        for (i = 0; i < n0 && len > 1; i++) for (j = 0; j < nn && len > 1; j++) {
            if (gcd64(d0[i], dn[j]) != 1) continue;
            for (s = 0; s < 2 && len > 1; s++) {
                frac x = from_ratio(s ? -d0[i] : d0[i], dn[j]);
                int m = 0;
                while (len > 1) {
                    horner(cur, len, x, rows);
                    if (!is_zero(rows[len - 1])) break;
                    m++; len--;
                    memcpy(cur, rows, sizeof(frac) * (size_t)len);
                }
                if (m) { roots[nr] = x; mult[nr++] = m; }
            }
        }
    }
    whole(cur, len, rest);
    if (rest[0] < 0) for (i = 0; i < len; i++) rest[i] = -rest[i];
    *nrest = len;
    return nr;
}

/* ---- version 1.5: rank, null space, general solution -----------------------
   reduce_rows() brings n rows of w fractions to reduced row echelon form over
   the first nc columns.  A column in which no row from the current one down
   has a non-zero value is passed over: it belongs to a free unknown.  piv[i]
   receives the pivot column of row i; the return value is the rank. */
static int reduce_rows(frac *M, int n, int w, int nc, int *piv)
{
    int k, i, j, rk = 0;
    for (i = 0; i < n * w; i++) M[i] = reduce_fraction(M[i].p, M[i].q);
    for (k = 0; k < nc; k++) {
        int pr = -1;
        frac pv;
        for (i = rk; i < n; i++) if (!is_zero(M[i * w + k])) { pr = i; break; }
        if (pr < 0) continue;
        if (pr != rk) for (j = 0; j < w; j++) { frac t = M[rk * w + j]; M[rk * w + j] = M[pr * w + j]; M[pr * w + j] = t; }
        pv = M[rk * w + k];
        for (j = 0; j < w; j++) M[rk * w + j] = frac_div(M[rk * w + j], pv);
        for (i = 0; i < n; i++) {
            frac f = M[i * w + k];
            if (i == rk || is_zero(f)) continue;
            for (j = 0; j < w; j++) M[i * w + j] = frac_sub(M[i * w + j], frac_mul(f, M[rk * w + j]));
        }
        piv[rk++] = k;
    }
    return rk;
}
/* One vector of nc entries for every column without a pivot, written to K one
   after another: 1 in that place and, in the place of each pivot column, the
   entry of the free column in that pivot's row with its sign changed. */
static int kernel(const frac *M, int w, int nc, const int *piv, int rk, frac *K)
{
    int f, i, j, count = 0;
    for (f = 0; f < nc; f++) {
        frac *v = K + count * nc;
        for (i = 0; i < rk && piv[i] != f; i++) ;
        if (i < rk) continue;
        for (j = 0; j < nc; j++) v[j] = frac_zero();
        v[f] = frac_one();
        for (i = 0; i < rk; i++) if (piv[i] < f) v[piv[i]] = frac_sub(frac_zero(), M[i * w + f]);
        count++;
    }
    return count;
}
static int bad_shape(int n, int m) { if (n < 1 || n > MAXN || m < 1 || m > MAXN) { rau_err |= RAU_DOMAIN; return 1; } return 0; }
static int rank_of(const frac *A, int n, int m)                /* A: n rows of m fractions */
{
    frac M[MAXN * MAXN];
    int piv[MAXN];
    if (bad_shape(n, m)) return 0;
    memcpy(M, A, sizeof(frac) * (size_t)(n * m));
    return reduce_rows(M, n, m, m, piv);
}
/* A basis of the solutions of A x = 0 in K (room for m vectors of m entries);
   returns the number of vectors, m less the rank. */
static int null_space(const frac *A, int n, int m, frac *K)
{
    frac M[MAXN * MAXN];
    int piv[MAXN], rk;
    if (bad_shape(n, m)) return 0;
    memcpy(M, A, sizeof(frac) * (size_t)(n * m));
    rk = reduce_rows(M, n, m, m, piv);
    return kernel(M, m, m, piv, rk, K);
}
/* Every solution of A x = b for n equations in m unknowns, of any rank.
   Returns 0 when there is none.  Otherwise x0 is the solution whose free
   unknowns are 0, K the basis of null_space(A) and *nfree its size: the
   solution is unique exactly when *nfree is 0. */
static int solve_general(const frac *A, const frac *b, int n, int m, frac *x0, frac *K, int *nfree)
{
    frac M[MAXN * (MAXN + 1)];
    int piv[MAXN], rk, i, j, w = m + 1;
    *nfree = 0;
    if (bad_shape(n, m)) return 0;
    for (i = 0; i < n; i++) { for (j = 0; j < m; j++) M[i * w + j] = A[i * m + j]; M[i * w + m] = b[i]; }
    rk = reduce_rows(M, n, w, m, piv);
    for (i = rk; i < n; i++) if (!is_zero(M[i * w + m])) return 0;          /* a row reads 0 = c, c not zero */
    for (j = 0; j < m; j++) x0[j] = frac_zero();
    for (i = 0; i < rk; i++) x0[piv[i]] = M[i * w + m];
    *nfree = kernel(M, w, m, piv, rk, K);
    return 1;
}

/* ---- version 1.5: arithmetic of polynomials ---------------------------------
   A polynomial is k coefficients from the highest power down, 1 <= k <= MAXC.
   Every function returns the number of coefficients of its result, which
   carries no leading zeros; the zero polynomial is the single coefficient
   0/1.  A result may be written over an operand. */
static int poly_trim(frac *c, int k)
{
    int i = 0;
    while (i < k - 1 && is_zero(c[i])) i++;
    if (i) memmove(c, c + i, sizeof(frac) * (size_t)(k - i));
    return k - i;
}
static int poly_is_zero(const frac *c, int k) { return k == 1 && is_zero(c[0]); }
static int poly_norm(const frac *in, int k, frac *out)       /* reduced and trimmed copy */
{
    int i;
    if (k < 1 || k > MAXC) { rau_err |= RAU_DOMAIN; out[0] = frac_zero(); return 1; }
    for (i = 0; i < k; i++) out[i] = reduce_fraction(in[i].p, in[i].q);
    return poly_trim(out, k);
}
static int poly_addsub(const frac *a0, int ka, const frac *b0, int kb, int subtract, frac *out)
{
    frac a[MAXC], b[MAXC];
    int n, i;
    ka = poly_norm(a0, ka, a); kb = poly_norm(b0, kb, b);
    n = ka > kb ? ka : kb;
    for (i = 0; i < n; i++) {
        frac x = i >= n - ka ? a[i - (n - ka)] : frac_zero(), y = i >= n - kb ? b[i - (n - kb)] : frac_zero();
        out[i] = subtract ? frac_sub(x, y) : frac_add(x, y);
    }
    return poly_trim(out, n);
}
static int poly_add(const frac *a, int ka, const frac *b, int kb, frac *out) { return poly_addsub(a, ka, b, kb, 0, out); }
static int poly_sub(const frac *a, int ka, const frac *b, int kb, frac *out) { return poly_addsub(a, ka, b, kb, 1, out); }
static int poly_mul(const frac *a0, int ka, const frac *b0, int kb, frac *out)   /* RAU_DOMAIN beyond MAXC coefficients */
{
    frac a[MAXC], b[MAXC], r[MAXC];
    int i, j, n;
    ka = poly_norm(a0, ka, a); kb = poly_norm(b0, kb, b);
    n = ka + kb - 1;
    if (n > MAXC) { rau_err |= RAU_DOMAIN; out[0] = frac_zero(); return 1; }
    for (i = 0; i < ka; i++) for (j = 0; j < kb; j++) {
        frac t = frac_mul(a[i], b[j]);
        r[i + j] = (i == 0 || j == kb - 1) ? t : frac_add(r[i + j], t);     /* the first product of each power */
    }
    memcpy(out, r, sizeof(frac) * (size_t)n);
    return poly_trim(out, n);
}
/* Long division: a = b * quo + rem, the remainder of lower degree than b.
   Returns the length of rem and stores that of quo in *kq.  RAU_ZERO when b
   is the zero polynomial. */
static int poly_divmod(const frac *a0, int ka, const frac *b0, int kb, frac *quo, int *kq, frac *rem)
{
    frac a[MAXC], b[MAXC], q[MAXC], *r = a;
    int nq = 0, i;
    ka = poly_norm(a0, ka, a); kb = poly_norm(b0, kb, b);
    if (poly_is_zero(b, kb)) { rau_err |= RAU_ZERO; quo[0] = rem[0] = frac_zero(); *kq = 1; return 1; }
    while (ka >= kb) {
        frac f = frac_div(r[0], b[0]);
        q[nq++] = f;
        if (!is_zero(f)) for (i = 1; i < kb; i++) r[i] = frac_sub(r[i], frac_mul(f, b[i]));
        r++; ka--;
    }
    if (nq) { memcpy(quo, q, sizeof(frac) * (size_t)nq); *kq = poly_trim(quo, nq); } else { quo[0] = frac_zero(); *kq = 1; }
    if (!ka) { rem[0] = frac_zero(); return 1; }
    memmove(rem, r, sizeof(frac) * (size_t)ka);
    return poly_trim(rem, ka);
}
static int poly_derivative(const frac *a0, int ka, frac *out)
{
    frac a[MAXC];
    int i, n;
    ka = poly_norm(a0, ka, a);
    n = ka - 1;
    if (n == 0) { out[0] = frac_zero(); return 1; }
    for (i = 0; i < n; i++) out[i] = frac_mul(a[i], from_ratio(n - i, 1));
    return poly_trim(out, n);
}
/* Euclid's algorithm; the result has leading coefficient 1, and is 0 only
   when both polynomials are. */
static int poly_gcd(const frac *a0, int ka, const frac *b0, int kb, frac *out)
{
    frac a[MAXC], b[MAXC], q[MAXC], r[MAXC];
    int kq, kr, i;
    ka = poly_norm(a0, ka, a); kb = poly_norm(b0, kb, b);
    while (!poly_is_zero(b, kb) && !rau_err) {
        kr = poly_divmod(a, ka, b, kb, q, &kq, r);
        memcpy(a, b, sizeof(frac) * (size_t)kb); ka = kb;
        memcpy(b, r, sizeof(frac) * (size_t)kr); kb = kr;
    }
    if (!poly_is_zero(a, ka)) { for (i = ka - 1; i >= 1; i--) a[i] = frac_div(a[i], a[0]); a[0] = frac_one(); }
    memcpy(out, a, sizeof(frac) * (size_t)ka);
    return ka;
}

/* ---- version 1.5: real roots by Sturm's theorem ------------------------------
   s is p with its repeated factors divided out.  The sequence s, s', and then
   each time the remainder of the two before with its sign changed, ends in a
   constant.  The number of changes of sign along the sequence at a, less the
   number at b, is the number of real roots in (a, b].  Every sign is that of
   an exact value.  The points of evaluation soon have long denominators, so
   on 64-bit words RAU_OVERFLOW ends the search early for all but small cases. */
typedef struct { frac p[MAXC][MAXC]; int len[MAXC]; int m; } sturm;
typedef struct { int64_t p, q; } ratio;

static int sturm_chain(const frac *c, int k, sturm *S)      /* returns the number of polynomials, 0 on error */
{
    frac a[MAXC], d[MAXC], g[MAXC], q[MAXC];
    int ka, kd, kg, kq, i;
    S->m = 0;
    ka = poly_norm(c, k, a);
    if (rau_err) return 0;
    if (poly_is_zero(a, ka)) { rau_err |= RAU_DOMAIN; return 0; }
    kd = poly_derivative(a, ka, d);
    kg = poly_gcd(a, ka, d, kd, g);
    if (kg > 1) ka = poly_divmod(a, ka, g, kg, a, &kq, q), ka = kq;      /* a becomes the quotient */
    memcpy(S->p[0], a, sizeof(frac) * (size_t)ka); S->len[0] = ka;
    S->len[1] = poly_derivative(a, ka, S->p[1]);
    S->m = 2;
    while (S->len[S->m - 1] > 1 && !rau_err) {
        int kr = poly_divmod(S->p[S->m - 2], S->len[S->m - 2], S->p[S->m - 1], S->len[S->m - 1], q, &kq, S->p[S->m]);
        for (i = 0; i < kr; i++) S->p[S->m][i] = frac_sub(frac_zero(), S->p[S->m][i]);
        S->len[S->m++] = kr;
    }
    return rau_err ? 0 : S->m;
}
static int sign_of(frac X) { int64_t v = value(X.p); return (v > 0) - (v < 0); }     /* X in normal form */
static int sign_at(const frac *c, int k, ratio x)
{
    frac rows[MAXC];
    horner(c, k, from_ratio(x.p, x.q), rows);
    return sign_of(rows[k - 1]);
}
/* changes of sign of the sequence at x, or at minus / plus infinity for inf = -1 / 1 */
static int changes_at(const sturm *S, ratio x, int inf)
{
    int i, n = 0, last = 0;
    for (i = 0; i < S->m; i++) {
        int v = inf ? sign_of(S->p[i][0]) * (inf < 0 && (S->len[i] - 1) % 2 ? -1 : 1) : sign_at(S->p[i], S->len[i], x);
        if (!v) continue;
        if (last && v != last) n++;
        last = v;
    }
    return n;
}
static ratio ratio_of(frac X) { ratio r; to_ratio(X, &r.p, &r.q); return r; }
/* The number of distinct real roots in (lo, hi]; NULL stands for minus or
   plus infinity.  A repeated root counts once.  -1 on error. */
static int poly_count_real_roots(const frac *c, int k, const frac *lo, const frac *hi)
{
    static sturm S;
    ratio none = { 0, 1 };
    int n;
    if (!sturm_chain(c, k, &S)) return -1;
    if (lo && hi && frac_cmp(*lo, *hi) > 0) { rau_err |= RAU_DOMAIN; return -1; }
    n = changes_at(&S, lo ? ratio_of(*lo) : none, lo ? 0 : -1) - changes_at(&S, hi ? ratio_of(*hi) : none, hi ? 0 : 1);
    return rau_err ? -1 : n;
}
static ratio between(ratio a, ratio b, int64_t fn, int64_t fd)   /* a + (b - a) * fn/fd, in lowest terms */
{
    ratio r;
    int64_t g;
    r.p = ck_add(ck_mul(ck_mul(a.p, b.q), fd - fn), ck_mul(ck_mul(b.p, a.q), fn));
    r.q = ck_mul(ck_mul(a.q, b.q), fd);
    g = gcd64(r.p, r.q);
    if (g > 1) { r.p /= g; r.q /= g; }
    if (r.q == 0) r.q = 1;                                       /* only after an overflow */
    return r;
}
typedef struct { const sturm *S; ratio *lo, *hi; int n; } cells;
static void split(cells *C, ratio lo, ratio hi, int vlo, int vhi)
{
    ratio m = lo;
    int k, vm;
    if (rau_err || vlo - vhi <= 0) return;
    if (vlo - vhi == 1) { if (C->n < MAXC) { C->lo[C->n] = lo; C->hi[C->n] = hi; C->n++; } return; }
    for (k = 0; k <= MAXC; k++) {                                /* a point of division must not be a root itself */
        m = between(lo, hi, k ? k : 1, k ? 2 * k + 1 : 2);
        if (sign_at(C->S->p[0], C->S->len[0], m) != 0) break;
    }
    vm = changes_at(C->S, m, 0);
    if (rau_err) return;
    split(C, lo, m, vlo, vm);
    split(C, m, hi, vm, vhi);
}
/* Open intervals (lo[i], hi[i]) in increasing order, each holding exactly one
   real root; no end of an interval is a root.  Every root lies inside
   (-B, B): B is twice the largest of the roots |a_i / a_0|^(1/i), rounded up
   to a power of two.  Returns the number of intervals, -1 on error. */
static int poly_isolate(const frac *c, int k, ratio *lo, ratio *hi)
{
    static sturm S;
    cells C;
    ratio a, b, r0;
    int64_t B = 1;
    int i, j;
    if (!sturm_chain(c, k, &S)) return -1;
    r0 = ratio_of(S.p[0][0]);
    for (i = 1; i < S.len[0]; i++) {
        ratio r = ratio_of(S.p[0][i]);
        int64_t num = ck_mul(ck_abs(r.p), r0.q), den = ck_mul(r.q, ck_abs(r0.p));
        if (r.p == 0) continue;
        for (;;) {
            int64_t pw = 1;
            for (j = 0; j < i; j++) pw = ck_mul(pw, B);
            if (rau_err || ck_mul(pw, den) >= num) break;
            B = ck_mul(B, 2);
        }
    }
    B = ck_mul(B, 2);
    a.p = -B; a.q = 1; b.p = B; b.q = 1;
    C.S = &S; C.lo = lo; C.hi = hi; C.n = 0;
    if (!rau_err) split(&C, a, b, changes_at(&S, a, 0), changes_at(&S, b, 0));
    return rau_err ? -1 : C.n;
}

/* ---- self-test -------------------------------------------------------------- */
static long checks;
static void expect(int ok, const char *what)
{
    if (!ok || rau_err) { fprintf(stderr, "SELF-TEST FAILED: %s (rau_err = %d)\n", what, rau_err); exit(1); }
    checks++;
}
static int is(frac X, int64_t p, int64_t q) { int64_t a, b; to_ratio(X, &a, &b); return a == p && b == q; }
static frac hilbert_entry(int i, int j) { return from_ratio(1, i + j + 1); }

static void self_test(void)
{
    int p1, q1, p2, q2, i, j, n;
    frac H[25], inv[25], x[8], A[9], b[3], c[MAXC], roots[MAXC], t[64];
    int mult[MAXC], nrest, digits[16], period, neg, e[16];
    int64_t rest[MAXC], rem[16], wholepart, pr[16], left;

    /* the worked example of Section 9: (1/3 + 1/6) x 2 = 1, the registers as in rau.py */
    { frac R = frac_mul(frac_add(from_ratio(1, 3), from_ratio(1, 6)), from_ratio(2, 1));
      expect(same_frac(R, frac_one()) && R.p.a == -1 && R.p.b == 1, "Section 9"); }

    /* the four operations and the order against plain integer cross-multiplication */
    for (p1 = -12; p1 <= 12; p1++) for (q1 = -6; q1 <= 6; q1++) for (p2 = -12; p2 <= 12; p2++) for (q2 = -6; q2 <= 6; q2++) {
        frac X, Y, S, D, M;
        int64_t sp, sq, s;
        if (q1 == 0 || q2 == 0) continue;
        X = from_ratio(p1, q1); Y = from_ratio(p2, q2);
        S = frac_add(X, Y); D = frac_sub(X, Y); M = frac_mul(X, Y);
        to_ratio(S, &sp, &sq);
        expect(sq > 0 && sp * q1 * q2 == (int64_t)(p1 * q2 + p2 * q1) * sq && gcd64(sp, sq) == 1, "frac_add");
        to_ratio(D, &sp, &sq);
        expect(sp * q1 * q2 == (int64_t)(p1 * q2 - p2 * q1) * sq, "frac_sub");
        to_ratio(M, &sp, &sq);
        expect(sp * q1 * q2 == (int64_t)(p1 * p2) * sq, "frac_mul");
        if (p2 != 0) { to_ratio(frac_div(X, Y), &sp, &sq); expect(sp * q1 * p2 == (int64_t)(p1 * q2) * sq, "frac_div"); }
        s = (int64_t)p1 * q2 * (q1 * q2 > 0 ? 1 : -1) - (int64_t)p2 * q1 * (q1 * q2 > 0 ? 1 : -1);
        expect(frac_cmp(X, Y) == (s > 0) - (s < 0), "frac_cmp");
        expect(same_frac(frac_add(D, Y), reduce_fraction(X.p, X.q)), "(X - Y) + Y = X");
    }

    /* functions */
    expect(is(frac_abs(from_ratio(3, -4)), 3, 4) && frac_floor(from_ratio(-7, 2)) == -4 && frac_ceil(from_ratio(-7, 2)) == -3, "abs, floor, ceil");
    expect(frac_floor(from_ratio(7, 2)) == 3 && frac_ceil(from_ratio(7, 2)) == 4 && frac_floor(from_ratio(6, 3)) == 2, "floor, ceil");
    expect(is(frac_min(from_ratio(1, 2), from_ratio(1, 3)), 1, 3) && is(frac_max(from_ratio(1, -2), from_ratio(1, -3)), -1, 3), "min, max");
    expect(is(frac_gcd(from_ratio(12, 1), from_ratio(18, 1)), 6, 1) && is(frac_lcm(from_ratio(4, 1), from_ratio(6, 1)), 12, 1), "gcd, lcm of integers");
    expect(is(frac_gcd(from_ratio(1, 2), from_ratio(1, 3)), 1, 6) && is(frac_lcm(from_ratio(1, 2), from_ratio(1, 3)), 1, 1), "gcd, lcm of fractions");
    expect(is(frac_gcd(from_ratio(0, 1), from_ratio(0, 1)), 0, 1) && is(frac_lcm(from_ratio(0, 1), from_ratio(5, 1)), 0, 1), "gcd, lcm with zero");
    expect(is(frac_pow(from_ratio(2, 3), 5), 32, 243) && is(frac_pow(from_ratio(2, 3), -2), 9, 4) && is(frac_pow(from_ratio(7, 5), 0), 1, 1), "frac_pow");

    /* sums: the thirtieth harmonic number, a telescoping sum, 20! */
    for (i = 0; i < 30; i++) t[i] = from_ratio(1, i + 1);
    expect(is(frac_sum(t, 30), INT64_C(9304682830147), INT64_C(2329089562800)), "H_30");
    for (n = 1; n <= 60; n++) { for (i = 0; i < n; i++) t[i] = from_ratio(1, (int64_t)(i + 1) * (i + 2)); expect(is(frac_sum(t, n), n, n + 1), "telescoping sum"); }
    for (i = 0; i < 20; i++) t[i] = from_ratio(i + 1, 1);
    expect(is(frac_prod(t, 20), INT64_C(2432902008176640000), 1) && is(frac_sum(t, 0), 0, 1) && is(frac_prod(t, 0), 1, 1), "20!, empty sum and product");

    /* expansion and prime factors */
    n = expansion(from_ratio(1, 6), 10, 16, &neg, &wholepart, digits, rem, &period);
    expect(n == 2 && digits[0] == 1 && digits[1] == 6 && period == 1 && !neg && wholepart == 0, "1/6 = 0.1(6)");
    n = expansion(from_ratio(1, 7), 10, 16, &neg, &wholepart, digits, rem, &period);
    expect(n == 6 && period == 6 && digits[5] == 7, "1/7 = 0.(142857)");
    n = expansion(from_ratio(-7, 4), 10, 16, &neg, &wholepart, digits, rem, &period);
    expect(n == 2 && period == 0 && neg && wholepart == 1 && digits[0] == 7 && digits[1] == 5, "-7/4 = -1.75");
    n = expansion(from_ratio(1, 10), 2, 16, &neg, &wholepart, digits, rem, &period);
    expect(n == 5 && period == 4, "1/10 in binary = 0.0(0011)");
    n = expansion(from_ratio(1, 7), 10, 3, &neg, &wholepart, digits, rem, &period);
    expect(n == 3 && period == -1, "expansion cut at the limit");
    n = factorize(INT64_C(600851475143), 1000000, pr, e, &left);
    expect(n == 4 && pr[0] == 71 && pr[1] == 839 && pr[2] == 1471 && pr[3] == 6857 && left == 1, "600851475143");
    n = factorize(INT64_C(2305843009213693951), 1000000, pr, e, &left);
    expect(n == 1 && pr[0] == INT64_C(2305843009213693951) && left == 1, "2^61 - 1 is prime");
    n = factorize(INT64_C(2147483647) * INT64_C(2147483629), 1000000, pr, e, &left);
    expect(n == 0 && left == INT64_C(2147483647) * INT64_C(2147483629), "two primes beyond the bound stay unsplit");
    n = factorize(1024, 1000000, pr, e, &left);
    expect(n == 1 && pr[0] == 2 && e[0] == 10 && left == 1 && factorize(1, 10, pr, e, &left) == 0, "1024 and 1");

    /* linear algebra: a small system, the 5 x 5 Hilbert matrix, a singular matrix */
    { static const int a[9] = { 2, 1, -1, -3, -1, 2, -2, 1, 2 }, r[3] = { 8, -11, -3 };
      for (i = 0; i < 9; i++) A[i] = from_ratio(a[i], 1);
      for (i = 0; i < 3; i++) b[i] = from_ratio(r[i], 1);
      expect(solve_linear(A, b, 3, x) && is(x[0], 2, 1) && is(x[1], 3, 1) && is(x[2], -1, 1) && is(determinant(A, 3), -1, 1), "3 x 3 system"); }
    for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) H[i * 5 + j] = hilbert_entry(i, j);
    expect(is(determinant(H, 5), 1, INT64_C(266716800000)), "determinant of the 5 x 5 Hilbert matrix");
    expect(inverse(H, 5, inv) && is(inv[0], 25, 1) && is(inv[1], -300, 1) && is(inv[4], 630, 1) && is(inv[24], 44100, 1), "its inverse is whole");
    for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {          /* H x inverse = identity */
        frac s = frac_zero();
        for (n = 0; n < 5; n++) s = frac_add(s, frac_mul(H[i * 5 + n], inv[n * 5 + j]));
        expect(is(s, i == j, 1), "H times its inverse");
    }
    for (i = 0; i < 9; i++) A[i] = from_ratio(i + 1, 1);
    expect(is(determinant(A, 3), 0, 1) && !inverse(A, 3, inv) && !solve_linear(A, b, 3, x), "singular matrix");
    A[0] = from_ratio(0, 1); A[1] = from_ratio(1, 1); A[2] = from_ratio(1, 1); A[3] = from_ratio(0, 1);
    expect(is(determinant(A, 2), -1, 1), "an exchange of rows changes the sign");

    /* polynomials */
    { static const int k3[4] = { 2, -3, -11, 6 };
      for (i = 0; i < 4; i++) c[i] = from_ratio(k3[i], 1);
      expect(is(poly_eval(c, 4, from_ratio(1, 3)), 56, 27), "Horner at 1/3");
      n = poly_rational_roots(c, 4, roots, mult, rest, &nrest);
      expect(n == 3 && is(roots[0], 1, 2) && is(roots[1], -2, 1) && is(roots[2], 3, 1) && nrest == 1 && rest[0] == 1, "roots of 2x^3 - 3x^2 - 11x + 6"); }
    { static const int k4[5] = { 4, -4, 5, -4, 1 };
      for (i = 0; i < 5; i++) c[i] = from_ratio(k4[i], 1);
      n = poly_rational_roots(c, 5, roots, mult, rest, &nrest);
      expect(n == 1 && is(roots[0], 1, 2) && mult[0] == 2 && nrest == 3 && rest[0] == 1 && rest[1] == 0 && rest[2] == 1, "(2x - 1)^2 (x^2 + 1)"); }
    { int64_t w[MAXC] = { 1 };                                  /* the roots 1 to 12 */
      for (n = 1; n <= 12; n++) for (i = n; i >= 1; i--) w[i] -= w[i - 1] * n;
      for (i = 0; i < 13; i++) c[i] = from_ratio(w[i], 1);
      n = poly_rational_roots(c, 13, roots, mult, rest, &nrest);
      expect(n == 12 && nrest == 1, "the roots 1 to 12: count");
      for (i = 0; i < 12; i++) expect(is(roots[i], i + 1, 1) && mult[i] == 1, "the roots 1 to 12"); }
    c[0] = from_ratio(1, 1); c[1] = from_ratio(0, 1); c[2] = from_ratio(0, 1);
    n = poly_rational_roots(c, 3, roots, mult, rest, &nrest);
    expect(n == 1 && is(roots[0], 0, 1) && mult[0] == 2 && nrest == 1, "x^2 has the double root 0");

    /* version 1.5: rank, null space, general solution */
    { static const int a[9] = { 1, 2, 3, 4, 5, 6, 7, 8, 9 }, r1[3] = { 6, 15, 24 }, r2[3] = { 1, 2, 4 };
      frac K[64], x0[8];
      int nf;
      for (i = 0; i < 9; i++) A[i] = from_ratio(a[i], 1);
      expect(rank_of(A, 3, 3) == 2 && null_space(A, 3, 3, K) == 1 && is(K[0], 1, 1) && is(K[1], -2, 1) && is(K[2], 1, 1), "rank and null space of a singular matrix");
      for (i = 0; i < 3; i++) b[i] = from_ratio(r1[i], 1);
      expect(solve_general(A, b, 3, 3, x0, K, &nf) && nf == 1 && is(x0[0], 0, 1) && is(x0[1], 3, 1) && is(x0[2], 0, 1), "infinitely many solutions");
      for (i = 0; i < 3; i++) b[i] = from_ratio(r2[i], 1);
      expect(!solve_general(A, b, 3, 3, x0, K, &nf), "no solution"); }
    { static const int a[6] = { 1, 1, 1, 1, -1, 2 }, o[6] = { 1, 1, 1, -1, 2, 1 };
      frac K[64], x0[8];
      int nf;
      for (i = 0; i < 6; i++) A[i] = from_ratio(a[i], 1);
      b[0] = from_ratio(6, 1); b[1] = from_ratio(5, 1);
      expect(solve_general(A, b, 2, 3, x0, K, &nf) && nf == 1 && is(x0[0], 11, 2) && is(x0[1], 1, 2) && is(x0[2], 0, 1)
             && is(K[0], -3, 2) && is(K[1], 1, 2) && is(K[2], 1, 1), "two equations, three unknowns");
      for (i = 0; i < 6; i++) A[i] = from_ratio(o[i], 1);
      b[0] = from_ratio(3, 1); b[1] = from_ratio(1, 1); b[2] = from_ratio(5, 1);
      expect(solve_general(A, b, 3, 2, x0, K, &nf) && nf == 0 && is(x0[0], 2, 1) && is(x0[1], 1, 1) && rank_of(A, 3, 2) == 2, "three equations, two unknowns");
      b[2] = from_ratio(6, 1);
      expect(!solve_general(A, b, 3, 2, x0, K, &nf), "three equations that disagree"); }
    for (n = 1; n <= 5; n++) {                                  /* the Hilbert matrix has full rank */
        for (i = 0; i < n; i++) for (j = 0; j < n; j++) H[i * n + j] = hilbert_entry(i, j);
        expect(rank_of(H, n, n) == n && null_space(H, n, n, inv) == 0, "rank of the Hilbert matrix");
    }

    /* version 1.5: arithmetic of polynomials */
    { static const int ka[5] = { 1, 0, -5, 0, 4 }, kb[3] = { 2, -3, -2 }, pr2[7] = { 2, -3, -12, 15, 18, -12, -8 };
      frac pa[MAXC], pb[MAXC], out[MAXC], q[MAXC], r[MAXC];
      int kq, kr, ok = 1;
      for (i = 0; i < 5; i++) pa[i] = from_ratio(ka[i], 1);
      for (i = 0; i < 3; i++) pb[i] = from_ratio(kb[i], 1);
      n = poly_add(pa, 5, pb, 3, out);
      expect(n == 5 && is(out[0], 1, 1) && is(out[2], -3, 1) && is(out[3], -3, 1) && is(out[4], 2, 1), "sum of polynomials");
      expect(poly_sub(pa, 5, pa, 5, out) == 1 && is(out[0], 0, 1), "p - p = 0");
      n = poly_mul(pa, 5, pb, 3, out);
      for (i = 0; i < 7; i++) ok = ok && is(out[i], pr2[i], 1);
      expect(n == 7 && ok, "product of polynomials");
      kr = poly_divmod(pa, 5, pb, 3, q, &kq, r);
      expect(kq == 3 && kr == 2 && is(q[0], 1, 2) && is(q[1], 3, 4) && is(q[2], -7, 8) && is(r[0], -9, 8) && is(r[1], 9, 4), "long division");
      n = poly_mul(pb, 3, q, kq, out); n = poly_add(out, n, r, kr, out);
      for (ok = n == 5, i = 0; i < 5 && ok; i++) ok = same_frac(out[i], pa[i]);
      expect(ok, "divisor x quotient + remainder");
      expect(poly_gcd(pa, 5, pb, 3, out) == 2 && is(out[0], 1, 1) && is(out[1], -2, 1), "gcd of polynomials");
      n = poly_derivative(pa, 5, out);
      expect(n == 4 && is(out[0], 4, 1) && is(out[2], -10, 1) && is(out[3], 0, 1), "derivative");
      kr = poly_divmod(pb, 3, pa, 5, q, &kq, r);
      expect(kq == 1 && is(q[0], 0, 1) && kr == 3 && is(r[0], 2, 1), "division by a polynomial of higher degree"); }

    /* version 1.5: real roots */
    { static const int k5[6] = { 1, -1, -5, 5, 6, -6 }, k2[3] = { 1, 0, 1 }, k3[4] = { 1, -3, 3, -1 };
      ratio lo[MAXC], hi[MAXC];
      frac zero = from_ratio(0, 1), one = from_ratio(1, 1), half3 = from_ratio(3, 2);
      for (i = 0; i < 6; i++) c[i] = from_ratio(k5[i], 1);        /* (x - 1)(x^2 - 2)(x^2 - 3) */
      expect(poly_count_real_roots(c, 6, NULL, NULL) == 5 && poly_count_real_roots(c, 6, &zero, NULL) == 3, "five real roots, three positive");
      expect(poly_count_real_roots(c, 6, &zero, &one) == 1 && poly_count_real_roots(c, 6, &one, &half3) == 1, "the interval is (lo, hi]");
      n = poly_isolate(c, 6, lo, hi);
      expect(n == 5, "five isolating intervals");
      for (i = 0; i < 5; i++) {
          static const int sq[5] = { 3, 2, 1, 2, 3 };
          int64_t l2 = lo[i].p * lo[i].p, lq = lo[i].q * lo[i].q, h2 = hi[i].p * hi[i].p, hq = hi[i].q * hi[i].q;
          expect(lo[i].p * hi[i].q < hi[i].p * lo[i].q && (l2 < sq[i] * lq) != (h2 < sq[i] * hq), "each interval holds its root");
      }
      for (i = 0; i < 3; i++) c[i] = from_ratio(k2[i], 1);
      expect(poly_count_real_roots(c, 3, NULL, NULL) == 0 && poly_isolate(c, 3, lo, hi) == 0, "x^2 + 1 has no real root");
      for (i = 0; i < 4; i++) c[i] = from_ratio(k3[i], 1);
      expect(poly_count_real_roots(c, 4, NULL, NULL) == 1, "a triple root counts once"); }

    /* the errors are reported, not wrapped around */
    frac_div(from_ratio(1, 2), from_ratio(0, 3));
    if (rau_err != RAU_ZERO) { fprintf(stderr, "SELF-TEST FAILED: division by zero not reported\n"); exit(1); }
    rau_err = 0;
    frac_pow(from_ratio(0, 1), 0);
    if (rau_err != RAU_DOMAIN) { fprintf(stderr, "SELF-TEST FAILED: 0^0 not reported\n"); exit(1); }
    rau_err = 0;
    frac_mul(from_ratio(INT64_C(3037000500), 1), from_ratio(INT64_C(3037000500), 1));
    if (rau_err != RAU_OVERFLOW) { fprintf(stderr, "SELF-TEST FAILED: overflow not reported\n"); exit(1); }
    rau_err = 0;
    checks += 3;
}

/* ---- test vectors for tests/test_rau_frac.py -------------------------------- */
static uint64_t rng_state = UINT64_C(20261221);
static uint64_t rnd(void)                        /* xorshift64* */
{
    rng_state ^= rng_state >> 12; rng_state ^= rng_state << 25; rng_state ^= rng_state >> 27;
    return rng_state * UINT64_C(2685821657736338717);
}
static int pick(int lo, int hi) { return lo + (int)((rnd() >> 33) % (uint64_t)(hi - lo + 1)); }
static int pick_den(int m) { int q = pick(1, m); return pick(0, 3) ? q : -q; }
static void put(frac X) { printf(" %lld %lld %lld %lld", (long long)X.p.a, (long long)X.p.b, (long long)X.q.a, (long long)X.q.b); }

static void dump(void)
{
    static const char *OPS[9] = { "add", "sub", "mul", "div", "min", "max", "gcd", "lcm", "cmp" };
    int i, j, k, n;
    for (i = 0; i < 4000; i++) {
        int op = i % 9, p1 = pick(-99, 99), q1 = pick_den(12), p2 = pick(-99, 99), q2 = pick_den(12);
        frac X = from_ratio(p1, q1), Y = from_ratio(p2, q2), R;
        if (op == 3 && p2 == 0) continue;
        rau_err = 0;
        if (op == 8) { int s = frac_cmp(X, Y); if (!rau_err) printf("cmp %d %d %d %d = %d\n", p1, q1, p2, q2, s); continue; }
        R = op == 0 ? frac_add(X, Y) : op == 1 ? frac_sub(X, Y) : op == 2 ? frac_mul(X, Y) : op == 3 ? frac_div(X, Y)
          : op == 4 ? frac_min(X, Y) : op == 5 ? frac_max(X, Y) : op == 6 ? frac_gcd(X, Y) : frac_lcm(X, Y);
        if (rau_err) continue;
        printf("%s %d %d %d %d =", OPS[op], p1, q1, p2, q2); put(R); printf("\n");
    }
    for (i = 0; i < 600; i++) {
        int p = pick(-30, 30), q = pick_den(9), e = pick(-9, 9);
        frac X = from_ratio(p, q), R;
        rau_err = 0;
        printf("abs %d %d =", p, q); put(frac_abs(X)); printf("\n");
        printf("flo %d %d = %lld %lld\n", p, q, (long long)frac_floor(X), (long long)frac_ceil(X));
        if (p == 0 && e <= 0) continue;
        R = frac_pow(X, e);
        if (rau_err) continue;
        printf("pow %d %d %d =", p, q, e); put(R); printf("\n");
    }
    for (i = 0; i < 400; i++) {
        static const int BASES[4] = { 2, 3, 10, 16 };
        int p = pick(-5000, 5000), q = pick(1, 600), base = BASES[pick(0, 3)], limit = pick(1, 3) == 1 ? 8 : 700;
        int digits[700], period, neg;
        int64_t rem[700], w;
        rau_err = 0;
        n = expansion(from_ratio(p, q), base, limit, &neg, &w, digits, rem, &period);
        if (rau_err) continue;
        printf("exp %d %d %d %d = %d %lld %d %d", p, q, base, limit, neg, (long long)w, period, n);
        for (j = 0; j < n; j++) printf(" %d", digits[j]);
        printf("\n");
    }
    for (i = 0; i < 300; i++) {
        int64_t v = i < 150 ? i + 1 : (int64_t)(rnd() >> (20 + pick(0, 30))) + 1, prime[16], rest;
        int e[16];
        rau_err = 0;
        n = factorize(v, 1000000, prime, e, &rest);
        printf("fac %lld = %d", (long long)v, n);
        for (j = 0; j < n; j++) printf(" %lld %d", (long long)prime[j], e[j]);
        printf(" %lld\n", (long long)rest);
    }
    for (i = 0; i < 300; i++) {
        frac A[16], b[4], x[4], inv[16], det;
        int in[40], m = 0, ok;
        n = pick(1, 4);
        for (j = 0; j < n * n; j++) { in[m] = pick(-6, 6); in[m + 1] = pick_den(4); A[j] = from_ratio(in[m], in[m + 1]); m += 2; }
        if (i % 5 == 0 && n > 1) for (j = 0; j < n; j++) { A[(n - 1) * n + j] = A[j]; in[2 * ((n - 1) * n + j)] = in[2 * j]; in[2 * ((n - 1) * n + j) + 1] = in[2 * j + 1]; }
        for (j = 0; j < n; j++) { in[m] = pick(-9, 9); in[m + 1] = pick_den(5); b[j] = from_ratio(in[m], in[m + 1]); m += 2; }
        rau_err = 0;
        det = determinant(A, n);
        ok = solve_linear(A, b, n, x);
        if (ok != inverse(A, n, inv)) { fprintf(stderr, "solve_linear and inverse disagree\n"); exit(1); }
        if (rau_err) continue;
        printf("lin %d", n);
        for (j = 0; j < m; j++) printf(" %d", in[j]);
        printf(" = %d", ok); put(det);
        if (ok) { for (j = 0; j < n; j++) put(x[j]); for (j = 0; j < n * n; j++) put(inv[j]); }
        printf("\n");
    }
    for (i = 0; i < 300; i++) {
        int64_t w[MAXC] = { 1 }, rest[MAXC];
        frac c[MAXC], roots[MAXC], x, v;
        int mult[MAXC], nrest, nr, len = 1, d = pick(1, 4), xp = pick(-9, 9), xq = pick_den(5);
        for (k = pick(0, 4); k > 0; k--) {                       /* a factor (q x - p) */
            int p = pick(-5, 5), q = pick(1, 3);
            w[len] = 0;
            for (j = len; j >= 1; j--) w[j] = w[j] * q - w[j - 1] * p;
            w[0] *= q; len++;
        }
        if (pick(0, 2) == 0) { w[len] = 0; w[len + 1] = 0; for (j = len + 1; j >= 2; j--) w[j] += w[j - 2]; len += 2; }   /* times (x^2 + 1) */
        if (pick(0, 5) == 0) for (j = 0; j < len; j++) w[j] = pick(-12, 12);                                          /* or anything */
        for (j = 0; j < len && w[j] == 0; j++) ;
        if (j == len) continue;
        for (j = 0; j < len; j++) c[j] = from_ratio(w[j], d);
        x = from_ratio(xp, xq);
        rau_err = 0;
        v = poly_eval(c, len, x);
        nr = poly_rational_roots(c, len, roots, mult, rest, &nrest);
        if (rau_err || nr < 0) continue;
        printf("pol %d %d", len, d);
        for (j = 0; j < len; j++) printf(" %lld", (long long)w[j]);
        printf(" %d %d =", xp, xq); put(v);
        printf(" %d", nr);
        for (j = 0; j < nr; j++) { put(roots[j]); printf(" %d", mult[j]); }
        printf(" %d", nrest);
        for (j = 0; j < nrest; j++) printf(" %lld", (long long)rest[j]);
        printf("\n");
    }
    for (i = 0; i < 500; i++) {                                 /* rank, null space, general solution */
        frac A[25], b[5], x0[5], K[25];
        int in[60], m = 0, cols, nf, nk, ok, rk;
        n = pick(1, 5); cols = pick(1, 5);
        for (j = 0; j < n * cols; j++) { in[m] = pick(-4, 4); in[m + 1] = pick_den(3); A[j] = from_ratio(in[m], in[m + 1]); m += 2; }
        if (i % 3 == 0 && n > 1) for (j = 0; j < cols; j++) { A[(n - 1) * cols + j] = A[j]; in[2 * ((n - 1) * cols + j)] = in[2 * j]; in[2 * ((n - 1) * cols + j) + 1] = in[2 * j + 1]; }
        for (j = 0; j < n; j++) { in[m] = pick(-9, 9); in[m + 1] = pick_den(5); b[j] = from_ratio(in[m], in[m + 1]); m += 2; }
        if (i % 3 == 0 && n > 1 && i % 2) { b[n - 1] = b[0]; in[m - 2] = in[2 * n * cols]; in[m - 1] = in[2 * n * cols + 1]; }
        rau_err = 0;
        rk = rank_of(A, n, cols);
        nk = null_space(A, n, cols, K);
        if (rau_err) continue;
        printf("rnk %d %d", n, cols);
        for (j = 0; j < m; j++) printf(" %d", in[j]);
        printf(" = %d %d", rk, nk);
        for (j = 0; j < nk * cols; j++) put(K[j]);
        ok = solve_general(A, b, n, cols, x0, K, &nf);
        if (rau_err) { printf(" -1\n"); continue; }
        printf(" %d", ok);
        if (ok) for (j = 0; j < cols; j++) put(x0[j]);
        printf("\n");
    }
    for (i = 0; i < 500; i++) {                                 /* arithmetic of polynomials */
        frac a[MAXC], b[MAXC], out[MAXC], q[MAXC];
        int in[40], m = 0, ka = pick(1, 6), kb = pick(1, 5), kq, kr;
        for (j = 0; j < ka; j++) { in[m] = pick(-6, 6); in[m + 1] = pick_den(4); a[j] = from_ratio(in[m], in[m + 1]); m += 2; }
        for (j = 0; j < kb; j++) { in[m] = pick(-6, 6); in[m + 1] = pick_den(4); b[j] = from_ratio(in[m], in[m + 1]); m += 2; }
        for (j = 0; j < kb && in[2 * ka + 2 * j] == 0; j++) ;
        if (j == kb) continue;                                  /* no division by the zero polynomial */
        rau_err = 0;
        printf("par %d %d", ka, kb);
        for (j = 0; j < m; j++) printf(" %d", in[j]);
        printf(" =");
        for (k = 0; k < 6 && !rau_err; k++) {
            n = k == 0 ? poly_add(a, ka, b, kb, out) : k == 1 ? poly_sub(a, ka, b, kb, out) : k == 2 ? poly_mul(a, ka, b, kb, out)
              : k == 3 ? poly_derivative(a, ka, out) : k == 4 ? poly_gcd(a, ka, b, kb, out) : 0;
            if (k == 5) {
                kr = poly_divmod(a, ka, b, kb, q, &kq, out);
                if (rau_err) break;
                printf(" %d", kq); for (j = 0; j < kq; j++) put(q[j]);
                n = kr;
            }
            if (rau_err) break;
            printf(" %d", n); for (j = 0; j < n; j++) put(out[j]);
        }
        printf(rau_err ? " -1\n" : " 0\n");                     /* -1: the line stops where the range ended */
    }
    for (i = 0; i < 700; i++) {                                 /* Sturm: counts and isolating intervals */
        int64_t w[MAXC] = { 1 };
        frac c[MAXC], flo, fhi;
        ratio lo[MAXC], hi[MAXC];
        int len = 1, d = pick(1, 3), total, part, nc, a1 = pick(-6, 6), a2 = pick(1, 3), b1 = pick(-6, 6), b2 = pick(1, 3);
        for (k = pick(0, 3); k > 0; k--) {                       /* a factor (q x - p) */
            int p = pick(-4, 4), q = pick(1, 2);
            w[len] = 0;
            for (j = len; j >= 1; j--) w[j] = w[j] * q - w[j - 1] * p;
            w[0] *= q; len++;
        }
        if (pick(0, 1)) { int e = pick(-3, 5); w[len] = 0; w[len + 1] = 0; for (j = len + 1; j >= 2; j--) w[j] -= w[j - 2] * e; len += 2; }   /* times (x^2 - e) */
        if (pick(0, 5) == 0) for (j = 0; j < len; j++) w[j] = pick(-9, 9);
        for (j = 0; j < len && w[j] == 0; j++) ;
        if (j == len) continue;
        if (a1 * b2 > b1 * a2) { int t = a1; a1 = b1; b1 = t; t = a2; a2 = b2; b2 = t; }
        for (j = 0; j < len; j++) c[j] = from_ratio(w[j], d);
        flo = from_ratio(a1, a2); fhi = from_ratio(b1, b2);
        rau_err = 0;
        total = poly_count_real_roots(c, len, NULL, NULL);
        part = poly_count_real_roots(c, len, &flo, &fhi);
        if (rau_err) continue;
        nc = poly_isolate(c, len, lo, hi);
        printf("stu %d %d", len, d);
        for (j = 0; j < len; j++) printf(" %lld", (long long)w[j]);
        printf(" %d %d %d %d = %d %d %d", a1, a2, b1, b2, total, part, nc);
        for (j = 0; j < nc; j++) printf(" %lld %lld %lld %lld", (long long)lo[j].p, (long long)lo[j].q, (long long)hi[j].p, (long long)hi[j].q);
        printf("\n");
    }
}

int main(int argc, char **argv)
{
    frac acc;
    int n;
    if (argc > 1 && strcmp(argv[1], "--dump") == 0) { dump(); return 0; }
    self_test();
    printf("self-test: %ld checks passed\n", checks);

    /* where the range ends: harmonic numbers, reduced after every addition */
    acc = frac_zero();
    for (n = 1; ; n++) {
        frac next = frac_add(acc, from_ratio(1, n));
        if (rau_err) break;
        acc = next;
    }
    { int64_t p, q; rau_err = 0; to_ratio(acc, &p, &q);
      printf("harmonic numbers: H_%d = %lld/%lld is the last whose computation fits;\n"
             "the sum for H_%d sets RAU_OVERFLOW (rau.py has no such limit)\n", n - 1, (long long)p, (long long)q, n); }
    return 0;
}
