"""Exact checks of the exponent arithmetic in
"Large values and zero density for angular Hecke characters of Q(i)".

Run:  python checks/verify_exponents.py
Every check is exact (sympy rationals / polynomial identities) except
section 5, a numerical sweep that re-derives the same facts independently.
Exits with status 1 if any check fails.
"""
import sys
from fractions import Fraction as Fr

import sympy as sp

s, z = sp.symbols("sigma z", real=True)
FAIL = []


def check(name, ok):
    print(("PASS  " if ok else "FAIL  ") + name)
    if not ok:
        FAIL.append(name)


def zero(expr):
    return sp.simplify(sp.together(expr)) == 0


def nonneg_on(expr, lo, hi, n=400):
    """expr >= 0 on [lo, hi]: exact on a rational grid plus sign of real roots."""
    expr = sp.together(expr)
    num, den = sp.fraction(expr)
    grid_ok = all(expr.subs(s, lo + (hi - lo) * sp.Rational(i, n)) >= 0 for i in range(n + 1))
    roots = [r for r in sp.Poly(num, s).real_roots() if lo < r < hi]
    # a sign change inside needs a root of odd multiplicity in the open interval
    odd = [r for r in set(roots) if roots.count(r) % 2 == 1]
    return grid_ok and not odd and all(den.subs(s, lo + (hi - lo) * sp.Rational(i, n)) != 0 for i in range(n + 1))


R = sp.Rational

# ---------------------------------------------------------------- 1. A(sigma)
A_pieces = [
    (R(1, 2), R(7, 10), 3 / (2 - s)),
    (R(7, 10), R(4, 5), 15 / (3 + 5 * s)),
    (R(4, 5), R(5, 6), 3 / (3 * s - 1)),
    (R(5, 6), 1, sp.Integer(2)),
]
A_cl_pieces = [
    (R(1, 2), R(3, 4), 3 / (2 - s)),
    (R(3, 4), R(5, 6), 3 / (3 * s - 1)),
    (R(5, 6), 1, sp.Integer(2)),
]

print("1. The density exponent A(sigma)")
for (a, b, f), (c, d, g) in zip(A_pieces, A_pieces[1:]):
    check(f"A continuous at sigma={b}", f.subs(s, b) == g.subs(s, c))
check("A(7/10) = 30/13", A_pieces[0][2].subs(s, R(7, 10)) == R(30, 13))
check("A increasing on (1/2,7/10]", nonneg_on(sp.diff(3 / (2 - s), s), R(1, 2), R(7, 10)))
check("A decreasing on [7/10,4/5]", nonneg_on(-sp.diff(15 / (3 + 5 * s), s), R(7, 10), R(4, 5)))
check("A decreasing on [4/5,5/6]", nonneg_on(-sp.diff(3 / (3 * s - 1), s), R(4, 5), R(5, 6)))
check("sup A = 30/13 (attained at 7/10)", max(f.subs(s, x) for a, b, f in A_pieces for x in (a, b)) == R(30, 13))

# ---------------------------------------------------------------- 2. Type I table
print("2. Type I covering table")
B1 = (2 * (1 - s) * z, 1 - (2 * s - 1) * z)          # (increasing, decreasing) branches
B2 = (2 * (1 - s) * z, 1 - (6 * s - 4) * z)
B3 = ((R(18, 5) - 4 * s) * z, 1 - (4 * s - R(12, 5)) * z)
rows = [
    (R(1, 2), R(7, 10), 3 / (2 - s), 1 / (2 - s), 3 / (2 * (2 - s)), B1),
    (R(7, 10), R(4, 5), 15 / (3 + 5 * s), 5 / (3 + 5 * s), 15 / (2 * (3 + 5 * s)), None),
    (R(4, 5), R(5, 6), 3 / (3 * s - 1), 1 / (3 * s - 1), 3 / (2 * (3 * s - 1)), B2),
    (R(5, 6), 1, sp.Integer(2), (2 * s - 1) / (6 * s - 4), sp.Integer(1), B2),
]
for i, (lo, hi, A, l, u, B) in enumerate(rows, 1):
    D = (1 - s) * A
    check(f"row {i}: l > 0", nonneg_on(l, lo, hi) and all(l.subs(s, x) > 0 for x in (lo, hi) if x < 1))
    check(f"row {i}: l <= 1", nonneg_on(1 - l, lo, hi))
    check(f"row {i}: u >= 1", nonneg_on(u - 1, lo, hi))
    check(f"row {i}: u >= 3l/2", nonneg_on(u - R(3, 2) * l, lo, hi))
    if B is not None:
        check(f"row {i}: decreasing branch at l equals D", zero(B[1].subs(z, l) - D))
        check(f"row {i}: increasing branch at u equals D", zero(B[0].subs(z, u) - D))
    else:
        a = D / (R(18, 5) - 4 * s)
        check("row 2: l <= a", nonneg_on(a - l, lo, hi))
        check("row 2: a <= u", nonneg_on(u - a, lo, hi))
        check("row 2: B3 decreasing branch at l equals D", zero(B3[1].subs(z, l) - D))
        check("row 2: B3 increasing branch at a equals D", zero(B3[0].subs(z, a) - D))
        check("row 2: B1 increasing branch at u equals D", zero(B1[0].subs(z, u) - D))
        ident = 5 * (3 + 5 * s) * (D * (2 * s - 1) - (1 - D) * (R(18, 5) - 4 * s))
        check("row 2: identity = 250(sigma-3/4)^2 + 3/8", zero(ident - (250 * (s - R(3, 4)) ** 2 + R(3, 8))))
        check("row 2: B1 decreasing branch at a is <= D", nonneg_on(D - B1[1].subs(z, a), lo, hi))

# ---------------------------------------------------------------- 3. classical comparison
print("3. Comparison with the classical curve")
check("classical sup A_cl = A_cl(3/4) = 12/5", A_cl_pieces[0][2].subs(s, R(3, 4)) == R(12, 5)
      and A_cl_pieces[1][2].subs(s, R(3, 4)) == R(12, 5))
check("30/13 < 12/5", R(30, 13) < R(12, 5))
g1 = (30 * s - 21) / ((2 - s) * (3 + 5 * s))
g2 = (24 - 30 * s) / ((3 * s - 1) * (3 + 5 * s))
check("gain formula on (7/10,3/4]", zero(3 / (2 - s) - 15 / (3 + 5 * s) - g1))
check("gain formula on [3/4,4/5)", zero(3 / (3 * s - 1) - 15 / (3 + 5 * s) - g2))
check("gain > 0 on (7/10,3/4]", nonneg_on(g1, R(7, 10), R(3, 4)) and g1.subs(s, R(3, 4)) > 0)
check("gain > 0 on [3/4,4/5)", nonneg_on(g2, R(3, 4), R(4, 5)) and g2.subs(s, R(3, 4)) > 0)
check("gain vanishes at 7/10 and 4/5", g1.subs(s, R(7, 10)) == 0 and g2.subs(s, R(4, 5)) == 0)
check("2/45 - (1-sigma)gain numerator ~ (4s-3)(335s-319) on left",
      sp.simplify(sp.numer(sp.together(R(2, 45) - (1 - s) * g1)) / ((4 * s - 3) * (335 * s - 319))).is_number)
check("2/45 - (1-sigma)gain numerator ~ (4s-3)(362-330s) on right",
      sp.simplify(sp.numer(sp.together(R(2, 45) - (1 - s) * g2)) / ((4 * s - 3) * (362 - 330 * s))).is_number)
check("max gain 2/45 attained only at 3/4", nonneg_on(R(2, 45) - (1 - s) * g1, R(7, 10), R(3, 4))
      and nonneg_on(R(2, 45) - (1 - s) * g2, R(3, 4), R(4, 5)) and ((1 - s) * g1).subs(s, R(3, 4)) == R(2, 45))
check("exponent at 3/4: classical 3/5, new 5/9",
      (1 - R(3, 4)) * R(12, 5) == R(3, 5) and (1 - R(3, 4)) * 15 / (3 + 5 * R(3, 4)) == R(5, 9))

# ---------------------------------------------------------------- 4. Theorem A shape
print("4. Large-values bound of Theorem A")
# The two terms N^{18/5-4s} and H N^{12/5-4s} of Theorem A give the two slopes of B3.
check("B3 increasing slope = 18/5 - 4 sigma matches first term", sp.diff(B3[0], z) == R(18, 5) - 4 * s)
check("B3 decreasing slope = -(4 sigma - 12/5) matches second term", sp.diff(B3[1], z) == -(4 * s - R(12, 5)))

# ---------------------------------------------------------------- 5. numeric sweep
print("5. Independent numerical sweep (exact rationals, 600 sigma x 400 z)")


def Dv(x):
    if x <= Fr(7, 10):
        return (1 - x) * 3 / (2 - x)
    if x <= Fr(4, 5):
        return (1 - x) * 15 / (3 + 5 * x)
    if x <= Fr(5, 6):
        return (1 - x) * 3 / (3 * x - 1)
    return 2 * (1 - x)


def b1(zz, x): return max(2 * (1 - x) * zz, 1 - (2 * x - 1) * zz)
def b2(zz, x): return max(2 * (1 - x) * zz, 1 - (6 * x - 4) * zz)
def b3(zz, x): return max((Fr(18, 5) - 4 * x) * zz, 1 - (4 * x - Fr(12, 5)) * zz)


worst = Fr(-10)
for i in range(1, 600):
    x = Fr(1, 2) + Fr(i, 1200)
    D = Dv(x)
    for lo, hi, A, l, u, B in rows:
        if lo <= x <= hi:
            L = Fr(str(sp.nsimplify(l.subs(s, sp.Rational(x.numerator, x.denominator)))))
            U = Fr(str(sp.nsimplify(u.subs(s, sp.Rational(x.numerator, x.denominator)))))
            for j in range(401):
                zz = L + (U - L) * Fr(j, 400)
                if lo == Fr(7, 10):
                    a = D / (Fr(18, 5) - 4 * x)
                    e = b3(zz, x) if zz <= a else b1(zz, x)
                elif lo == Fr(1, 2):
                    e = b1(zz, x)
                else:
                    e = b2(zz, x)
                worst = max(worst, e - D)
            break
check(f"every z in [l,u] has exponent <= D(sigma) (max excess {worst})", worst <= 0)

# ---------------------------------------------------------------- 6. arbitrary fixed number fields
# Theorem (large values / zero density over a fixed number field K of degree n):
# the same exponents as over Q(i), with H = (1+U)^n.
print("\n6. Arbitrary fixed number fields (degree n, H = (1+U)^n)")
n_, d_ = sp.symbols("n d", positive=True)
Rr, Xx, Nn, Vv = sp.symbols("R X N V", positive=True)
# solving R^3 V^6 N^-3 <= (each term) for R
sols = [sp.solve(sp.Eq(Rr**3 * Vv**6 / Nn**3, t), Rr) for t in
        (Xx**2 * Rr**R(3, 2), Xx * Nn**3 * Vv**-2 * Rr, Xx**R(3, 2) * Nn**2 * Vv**-2 * Rr**R(3, 2))]
want = [Xx**R(4, 3) * Nn**2 * Vv**-4, Xx**R(1, 2) * Nn**3 * Vv**-4, Xx * Nn**R(10, 3) * Vv**R(-16, 3)]
for i, (sl, w) in enumerate(zip(sols, want)):
    check(f"all fields: cubic-trace alternative {i+1} solves to the stated bound", any(sp.simplify(x - w) == 0 for x in sl))
# exponent pairs with X = N^{6/5}, V = N^sigma / F
F_ = sp.symbols("F", positive=True)
bounds = [Nn**2 * Vv**-2] + want
pairs = []
for b in bounds:
    e = sp.expand_log(sp.log(b.subs({Xx: Nn**R(6, 5), Vv: Nn**s / F_})), force=True)
    pairs.append((sp.simplify(e.coeff(sp.log(Nn))), sp.simplify(e.coeff(sp.log(F_)))))
target = [(2 - 2 * s, 2), (R(18, 5) - 4 * s, 4), (R(18, 5) - 4 * s, 4), (R(68, 15) - R(16, 3) * s, R(16, 3))]
check("all fields: exponent pairs of N and F match the table", all(zero(p[0] - t[0]) and zero(p[1] - t[1]) for p, t in zip(pairs, target)))
short = [sp.simplify(R(18, 5) - 4 * s - p[0]) for p in pairs]
check("all fields: shortfalls are 8/5-2s, 0, 0, (4/3)(s-7/10)",
      all(zero(a - b) for a, b in zip(short, [R(8, 5) - 2 * s, 0, 0, R(4, 3) * (s - R(7, 10))])))
check("all fields: shortfalls >= 0 on [7/10,4/5]", all(nonneg_on(x, R(7, 10), R(4, 5)) for x in short))
check("all fields: powers of F at most 6", all(p[1] <= 6 for p in pairs))
check("all fields: 18/5 - 6/5 = 12/5 (cube cover of size H/X)", R(18, 5) - R(6, 5) == R(12, 5))
# cover: (U/L)^n = H/X when L^n = X and H ~ U^n
Uu, Ll = sp.symbols("U L", positive=True)
check("all fields: (U/L)^n = U^n / X when X = L^n", sp.simplify((Uu / Ll)**n_ - Uu**n_ / Ll**n_) == 0)
# coordinate floor: (T m)^d >> N / L^{n-d} with L^n = N^{6/5}  =>  T m >> N^{(6d-n)/(5nd)}
floor_exp = (1 - R(6, 5) * (n_ - d_) / n_) / d_
check("all fields: coordinate floor exponent = (6d-n)/(5nd)", sp.simplify(floor_exp - (6 * d_ - n_) / (5 * n_ * d_)) == 0)
# degree independence: H-exponent A(s)(1-s) does not involve n; U-exponent is n A(s)(1-s)
check("all fields: A(sigma) pieces do not involve the degree n", all(n_ not in f.free_symbols for _, _, f in A_pieces))
check("all fields: degree 4 (e.g. Q(zeta_5)) sup U-exponent coefficient 4*30/13 = 120/13 vs classical 48/5",
      4 * R(30, 13) == R(120, 13) and 4 * R(12, 5) == R(48, 5) and R(120, 13) < R(48, 5))

print()
print("ALL CHECKS PASSED" if not FAIL else f"{len(FAIL)} CHECK(S) FAILED: {FAIL}")
sys.exit(1 if FAIL else 0)
