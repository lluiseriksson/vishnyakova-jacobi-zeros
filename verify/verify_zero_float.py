#!/usr/bin/env python3
"""
Zero-float exact rational verification suite for:
  "Resolution of Vishnyakova's Conjecture on Real Zeros of Truncated Jacobi
   Theta Series, Mod-4 Axial Zero Classification, Modular Asymptotics,
   and the Critical Exponent beta_c = 1"

Strict AST (0, 0, 0) compliance:
  - 0 float literals
  - 0 calls to float()
  - 0 floating-point module imports (math, cmath, numpy, scipy, mpmath, decimal)
All computations use Python exact arbitrary-precision int and fractions.Fraction.
"""

import ast
import os
import re
import sys
from fractions import Fraction


FORBIDDEN_IMPORTS = frozenset({
    "math", "cmath", "numpy", "scipy", "mpmath", "decimal", "statistics", "random",
})


def check_self_ast(filepath: str) -> tuple[int, int, int]:
    """Verify AST (0, 0, 0): 0 float literals, 0 float() calls, 0 forbidden imports."""
    with open(filepath, "r", encoding="utf-8") as fh:
        tree = ast.parse(fh.read(), filename=filepath)

    float_lits = 0
    float_calls = 0
    bad_imports = 0

    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_lits += 1
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "float":
                float_calls += 1
            elif isinstance(node.func, ast.Attribute) and node.func.attr == "float":
                float_calls += 1
        elif isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root in FORBIDDEN_IMPORTS:
                    bad_imports += 1
        elif isinstance(node, ast.ImportFrom):
            if node.module:
                root = node.module.split(".")[0]
                if root in FORBIDDEN_IMPORTS:
                    bad_imports += 1

    return (float_lits, float_calls, bad_imports)


# ============================================================================
# 1. Exact Integer Arithmetic & Rational Interval Bounds for exp, log, pi, sqrt
# ============================================================================

def int_gcd(a: int, b: int) -> int:
    a = abs(a)
    b = abs(b)
    while b:
        a, b = b, a % b
    return a


def exp_neg_interval(x: Fraction, terms: int = 40) -> tuple[Fraction, Fraction]:
    """
    Rigorous rational interval [lo, hi] containing exp(-x) for x >= 0.
    Uses range reduction exp(-x) = (exp(-x / 2^k))^(2^k) so y = x / 2^k <= 1/2,
    where the alternating Taylor series sum_{j=0}^N (-y)^j / j! brackets exp(-y)
    rigorously: even N gives upper bound, odd N gives lower bound (since y <= 1 < 2).
    """
    assert x >= 0, "exp_neg_interval requires x >= 0"
    if x == 0:
        return (Fraction(1), Fraction(1))
    k = 0
    y = x
    while y > Fraction(1, 2):
        y /= 2
        k += 1
    assert y < 1, "Range-reduced |y| must be < 1"
    # Ensure odd N for lower bound and even N+1 for upper bound
    n_odd = terms if terms % 2 == 1 else terms + 1
    s = Fraction(0)
    term = Fraction(1)
    lo = Fraction(0)
    hi = Fraction(0)
    for j in range(n_odd + 2):
        if j > 0:
            term = -term * y / j
        s += term
        if j == n_odd:
            lo = s
        elif j == n_odd + 1:
            hi = s
    assert 0 < lo <= hi, "Alternating bracket invariant failed"
    for _ in range(k):
        lo = lo * lo
        hi = hi * hi
    return (lo, hi)


def exp_pos_interval(x: Fraction, terms: int = 40) -> tuple[Fraction, Fraction]:
    """Rigorous rational interval [lo, hi] containing exp(x) for x >= 0."""
    assert x >= 0
    lo_n, hi_n = exp_neg_interval(x, terms=terms)
    return (Fraction(1) / hi_n, Fraction(1) / lo_n)


def pi_interval(terms: int = 20) -> tuple[Fraction, Fraction]:
    """
    Machin's formula: pi/4 = 4*arctan(1/5) - arctan(1/239).
    For 0 < y < 1, alternating Taylor series sum_{j=0}^N (-1)^j y^(2j+1)/(2j+1)
    strictly brackets arctan(y).
    """
    def atan_iv(y: Fraction, n_pairs: int) -> tuple[Fraction, Fraction]:
        assert 0 < y < 1
        s = Fraction(0)
        yp = y
        y2 = y * y
        lo = Fraction(0)
        hi = Fraction(0)
        for j in range(2 * n_pairs + 1):
            term = yp / (2 * j + 1)
            if j % 2 == 0:
                s += term
                if j == 2 * n_pairs:
                    hi = s
            else:
                s -= term
                if j == 2 * n_pairs - 1:
                    lo = s
            yp *= y2
        assert lo < hi
        return (lo, hi)

    a_lo, a_hi = atan_iv(Fraction(1, 5), terms)
    b_lo, b_hi = atan_iv(Fraction(1, 239), terms)
    return (4 * (4 * a_lo - b_hi), 4 * (4 * a_hi - b_lo))


def sqrt_interval(a: Fraction, iters: int = 12) -> tuple[Fraction, Fraction]:
    """Rigorous rational interval [lo, hi] containing sqrt(a) for a > 0."""
    assert a > 0
    hi = a + 1 if a < 1 else a
    for _ in range(iters):
        hi = (hi + a / hi) / 2
    lo = a / hi
    if lo > hi:
        lo, hi = hi, lo
    assert lo * lo <= a <= hi * hi
    return (lo, hi)


# ============================================================================
# 2. Exact Z[x] Vincent-Descartes Real Root Isolation & Counting (Zero Floats!)
# ============================================================================

def poly_trim(p: list[int]) -> list[int]:
    i = len(p) - 1
    while i > 0 and p[i] == 0:
        i -= 1
    return p[: i + 1]


def poly_eval_sign_frac(p: list[int], x: Fraction) -> int:
    """Exact sign of p(x) for x in Q."""
    val = Fraction(0)
    for c in reversed(p):
        val = val * x + c
    if val > 0:
        return 1
    if val < 0:
        return -1
    return 0


def sign_variations(coeffs: list[int]) -> int:
    nz = [1 if c > 0 else -1 for c in coeffs if c != 0]
    return sum(1 for i in range(len(nz) - 1) if nz[i] * nz[i + 1] < 0)


def poly_shift_1(p: list[int]) -> list[int]:
    """Compute p(t + 1) in exact Z[t] via synthetic Horner shift in O(d^2)."""
    res = list(p)
    d = len(res) - 1
    for i in range(d):
        for j in range(d - 1, i - 1, -1):
            res[j] += res[j + 1]
    return res


def poly_scale_int(p: list[int], num: int, den: int) -> list[int]:
    """Return den^d * p(num * t / den) in exact Z[t]."""
    d = len(p) - 1
    out = [0] * (d + 1)
    num_pow = 1
    den_pows = [1] * (d + 1)
    for k in range(1, d + 1):
        den_pows[k] = den_pows[k - 1] * den
    for k in range(d + 1):
        out[k] = p[k] * num_pow * den_pows[d - k]
        num_pow *= num
    return out


def descartes_bound_open_interval(p: list[int], a: Fraction, b: Fraction) -> int:
    """
    Exact Descartes sign-variation upper bound V(Q_{a,b}) for roots of p in (a, b),
    where Q_{a,b}(t) = (t+1)^d * p((a*t + b)/(t + 1)) (up to a positive integer factor).
    By Descartes' Rule of Signs:
      - V = 0  =>  EXACTLY 0 roots in (a, b) (with multiplicity).
      - V = 1  =>  EXACTLY 1 simple root in (a, b).
    """
    assert a < b
    p = poly_trim(p)
    d = len(p) - 1
    # Map (a, b) -> (0, 1) via x = a + (b - a) * y, then y = 1 / (t + 1) maps t in (0, inf) to y in (0, 1)!
    # Step 1: p_1(u) = D^d * p((A + u) / D) where a = A/D, b - a = W/D with common denominator D > 0.
    D = a.denominator * b.denominator // int_gcd(a.denominator, b.denominator)
    A = a.numerator * (D // a.denominator)
    B = b.numerator * (D // b.denominator)
    W = B - A
    assert W > 0
    # Compute q1(y) = D^d * p((A + W*y)/D) via Taylor/Horner shift in exact int!
    # First scale p_D(z) = D^d * p(z / D) = [p[k] * D^(d-k)]
    pD = [0] * (d + 1)
    dp = 1
    for k in range(d, -1, -1):
        pD[k] = p[k] * dp
        dp *= D
    # Shift z = A + w via Horner (for A != 0)
    if A != 0:
        for i in range(d):
            for j in range(d - 1, i - 1, -1):
                pD[j] += A * pD[j + 1]
    # Scale w = W * y -> coeffs[k] *= W^k
    wp = 1
    for k in range(d + 1):
        pD[k] *= wp
        wp *= W
    # Now y in (0, 1) <-> t in (0, inf) via y = 1/(t + 1):
    # Reverse coefficients to get y^d * q1(1/y) = q_rev(t + 1), then shift by +1!
    q_rev = list(reversed(pD))
    q_mobius = poly_shift_1(q_rev)
    return sign_variations(q_mobius)


def count_roots_open_interval(p: list[int], a: Fraction, b: Fraction | None, max_depth: int = 80) -> int:
    """
    Exact number of real roots (counted with multiplicity, certified simple when each
    isolating box reaches V = 1) of p in (a, b), or (a, +inf) if b is None.
    Requires p(a) != 0 and (b is None or p(b) != 0).
    """
    p = poly_trim(p)
    assert poly_eval_sign_frac(p, a) != 0
    if b is None:
        # Check (a, 1) and (1, +inf) if a < 1; for (1, +inf), substitute x = 1 + t (t > 0)!
        if a == 0:
            c01 = count_roots_open_interval(p, Fraction(0), Fraction(1), max_depth=max_depth)
            at1 = 1 if poly_eval_sign_frac(p, Fraction(1)) == 0 else 0
            p_gt1 = poly_shift_1(p)
            v_gt1 = sign_variations(p_gt1)
            assert v_gt1 == 0, f"Expected 0 roots in (1, +inf), got Descartes V={v_gt1}"
            return c01 + at1
        raise ValueError("Only a=0 supported for b=None")
    assert poly_eval_sign_frac(p, b) != 0

    def rec(lo: Fraction, hi: Fraction, depth: int) -> int:
        v = descartes_bound_open_interval(p, lo, hi)
        if v == 0:
            return 0
        if v == 1:
            return 1
        assert depth < max_depth, f"Vincent-Descartes exceeded max_depth on ({lo}, {hi}) with V={v}"
        mid = (lo + hi) / 2
        if poly_eval_sign_frac(p, mid) == 0:
            found = False
            for den in (5, 7, 11, 13, 17, 19):
                cand = ((den - 1) * lo + hi) / den
                if poly_eval_sign_frac(p, cand) != 0:
                    mid = cand
                    found = True
                    break
            assert found, f"Could not find non-root split in ({lo}, {hi})"
        return rec(lo, mid, depth + 1) + rec(mid, hi, depth + 1)

    return rec(a, b, 0)


def build_q_n(n: int) -> list[int]:
    """q_n(x) = sum_{k=0}^n (-1)^k (2k+1) x^{k(k+1)/2}."""
    deg = n * (n + 1) // 2
    coeffs = [0] * (deg + 1)
    for k in range(n + 1):
        exp = k * (k + 1) // 2
        coeffs[exp] = (2 * k + 1) if (k % 2 == 0) else -(2 * k + 1)
    return coeffs


def build_r_n(n: int) -> list[int]:
    """r_n(u) = q_n(-u) = sum_{k=0}^n (-1)^{k(k+3)/2} (2k+1) u^{k(k+1)/2}."""
    deg = n * (n + 1) // 2
    coeffs = [0] * (deg + 1)
    for k in range(n + 1):
        exp = k * (k + 1) // 2
        sgn = 1 if ((k * (k + 3) // 2) % 2 == 0) else -1
        coeffs[exp] = sgn * (2 * k + 1)
    return coeffs


# ============================================================================
# 3. Verification Certificates for Theorems 1, 2, 3, and 4
# ============================================================================

def verify_theorem1_constants() -> dict[str, object]:
    """Certify all rational constants in Theorem 1 (Vishnyakova Conjecture 8.1)."""
    # (a) e^{-15/8} > 1/7
    e_m15_8_lo, e_m15_8_hi = exp_neg_interval(Fraction(15, 8))
    assert e_m15_8_lo > Fraction(1, 7), f"e^(-15/8) lower bound failed: {e_m15_8_lo}"

    # (b) For 0 < t <= 3/16: 1/(1 - t/2) <= 32/29 < 6/5, and e^t - 1 < (6/5) t
    assert Fraction(32, 29) < Fraction(6, 5)
    e_3_16_lo, e_3_16_hi = exp_pos_interval(Fraction(3, 16))
    assert e_3_16_hi - 1 < Fraction(6, 5) * Fraction(3, 16)

    # (c) Algebraic Region B checks for odd n = 3, 5, ..., 101
    for n in range(3, 102, 2):
        # 2(3n+4)(n+1) < 3(n+2)(2n+3)  =>  t_d(n) < 3/(n+1)^2
        assert 2 * (3 * n + 4) * (n + 1) < 3 * (n + 2) * (2 * n + 3)
        # (7n+6)(n+1) > 6(n^2+n+2)  =>  (7n+6)/(n^2+n+2) > 6/(n+1)
        assert (7 * n + 6) * (n + 1) > 6 * (n * n + n + 2)
        # (5/6)(n+1)^2 > (7/6)(n+1)  =>  exp(-(5/6)(n+1)^2) < 6/(7(n+1))
        assert 5 * (n + 1) > 7

    # (d) Exact Vincent-Descartes certification of q_n(x) for n = 1..12 on (0, 1) and (0, +inf)
    q_counts = {}
    for n in range(1, 13):
        q = build_q_n(n)
        c_01 = count_roots_open_interval(q, Fraction(0), Fraction(1))
        c_0inf = count_roots_open_interval(q, Fraction(0), None)
        expected = 0 if (n % 2 == 0) else 1
        assert c_01 == expected, f"q_{n} root count on (0,1): got {c_01}, expected {expected}"
        assert c_0inf == expected, f"q_{n} root count on (0,inf): got {c_0inf}, expected {expected}"
        q_counts[n] = c_01

    return {
        "e_m15_8_gt_1_7": True,
        "q_vincent_descartes_1_to_12": q_counts,
    }


def verify_theorem3_peano_and_vincent_descartes() -> dict[str, object]:
    """
    Certify all finite base cases n = 1..12 (covering all n < 14 for n=4m+2
    and all n < 16 for n=4m) and all exact Peano / modular constants for
    Theorem 3 (Mod-4 purely imaginary zeros of p_n(z)).
    """
    # (a) Exact Vincent-Descartes certification of r_n(u) = q_n(-u) for n = 1..12 on (0, 1) and (0, +inf)
    expected_mod4 = {0: 2, 1: 0, 2: 1, 3: 1}
    r_counts = {}
    for n in range(1, 13):
        r = build_r_n(n)
        # Check r_n(1) exact mod-4 formula
        r1 = sum(r)
        if n % 4 == 0:
            assert r1 == 1
        elif n % 4 == 1:
            assert r1 == 2 * n + 2
        elif n % 4 == 2:
            assert r1 == -1
        else:
            assert r1 == -(2 * n + 2)
        c_01 = count_roots_open_interval(r, Fraction(0), Fraction(1))
        c_0inf = count_roots_open_interval(r, Fraction(0), None)
        exp_c = expected_mod4[n % 4]
        assert c_01 == exp_c, f"r_{n} root count on (0,1): got {c_01}, expected {exp_c}"
        assert c_0inf == exp_c, f"r_{n} root count on (0,inf): got {c_0inf}, expected {exp_c}"
        r_counts[n] = c_01

    # (a2) Certify exact compact dyadic Vincent-Descartes Table 3 partitions for n in {2, 4, 6, 8, 10, 12}
    #      and exact rational witness r_4(7/8) < -1/3 < 0.
    r4_val = Fraction(0)
    for c in reversed(build_r_n(4)):
        r4_val = r4_val * Fraction(7, 8) + c
    assert r4_val < Fraction(-1, 3), f"r_4(7/8) bound failed: {r4_val}"
    table3_specs = [
        (2, [Fraction(0), Fraction(1)], [1]),
        (4, [Fraction(0), Fraction(3, 4), Fraction(7, 8), Fraction(1)], [0, 1, 1]),
        (6, [Fraction(0), Fraction(3, 4), Fraction(1)], [0, 1]),
        (8, [Fraction(0), Fraction(3, 4), Fraction(7, 8), Fraction(1)], [0, 1, 1]),
        (10, [Fraction(0), Fraction(3, 4), Fraction(1)], [0, 1]),
        (12, [Fraction(0), Fraction(7, 8), Fraction(15, 16), Fraction(1)], [0, 1, 1]),
    ]
    for n, pts, exp_vs in table3_specs:
        r = build_r_n(n)
        for pt in pts:
            assert poly_eval_sign_frac(r, pt) != 0
        got_vs = [descartes_bound_open_interval(r, pts[i], pts[i + 1]) for i in range(len(pts) - 1)]
        assert got_vs == exp_vs, f"Table 3 partition mismatch for r_{n}: got {got_vs}, expected {exp_vs}"
        assert sign_variations(poly_shift_1(r)) == 0, f"V(r_{n}(1+t)) != 0"

    # (b) Exact Peano kernel constants:
    #     int_{-2}^2 P_2(v) dv = 3/2,  max_{v in [-2,2]} |P_3(v)| = 11/48
    #     Exact antiderivative check for C_4 = int_0^inf |G_1^{(4)}(y)| dy < 15:
    #     Use tight small-denominator rational brackets for sqrt(10) to avoid Fraction blowup!
    s10_lo = Fraction(31622, 10000)
    s10_hi = Fraction(31623, 10000)
    assert s10_lo * s10_lo < Fraction(10) < s10_hi * s10_hi
    u1_lo, u1_hi = 5 - s10_hi, 5 - s10_lo
    u2_lo, u2_hi = 5 + s10_lo, 5 + s10_hi
    _, exp_u1_hi = exp_neg_interval(u1_lo / 2, terms=20)
    g3_y1_hi = 2 * (4 * s10_hi - 8) * exp_u1_hi
    _, exp_u2_hi = exp_neg_interval(u2_lo / 2, terms=20)
    neg_g3_y2_hi = 2 * (4 * s10_hi + 8) * exp_u2_hi
    C4_hi = 6 + 2 * g3_y1_hi + 2 * neg_g3_y2_hi
    assert C4_hi < Fraction(15), f"C4 upper bound failed: {C4_hi}"
    assert Fraction(11, 48) * C4_hi < Fraction(55, 16)

    # (c) Exact hand-checkable brackets for Q(u) = u^3 - 18 u^2 + 75 u - 60 = 0
    #     matching Section 4: [1.048, 1.049], [4.653, 4.654], [12.298, 12.299]
    def Q_poly(u: Fraction) -> Fraction:
        return u * u * u - 18 * u * u + 75 * u - 60

    ua_lo, ua_hi = Fraction(1048, 1000), Fraction(1049, 1000)
    ub_lo, ub_hi = Fraction(4653, 1000), Fraction(4654, 1000)
    uc_lo, uc_hi = Fraction(12298, 1000), Fraction(12299, 1000)
    assert Q_poly(ua_lo) < 0 < Q_poly(ua_hi)
    assert Q_poly(ub_lo) > 0 > Q_poly(ub_hi)
    assert Q_poly(uc_lo) < 0 < Q_poly(uc_hi)

    def pf_iv(lo: Fraction, hi: Fraction) -> tuple[Fraction, Fraction]:
        p_lo = 6 + 12 * lo * lo - (27 * hi + hi * hi * hi)
        p_hi = 6 + 12 * hi * hi - (27 * lo + lo * lo * lo)
        return (p_lo, p_hi)

    pfa_lo, pfa_hi = pf_iv(ua_lo, ua_hi)
    pfb_lo, pfb_hi = pf_iv(ub_lo, ub_hi)
    pfc_lo, pfc_hi = pf_iv(uc_lo, uc_hi)
    assert pfa_hi < 0 and pfb_lo > 0 and pfc_hi < 0

    _, ea_hi = exp_neg_interval(ua_lo / 2, terms=20)
    _, eb_hi = exp_neg_interval(ub_lo / 2, terms=20)
    _, ec_hi = exp_neg_interval(uc_lo / 2, terms=20)

    # Check paper's hand-checkable bounds: |F1'''(ya)| < 6.10, |F1'''(yb)| < 3.87, |F1'''(yc)| < 0.80
    assert (-pfa_lo) * ea_hi < Fraction(610, 100)
    assert pfb_hi * eb_hi < Fraction(387, 100)
    assert (-pfc_lo) * ec_hi < Fraction(80, 100)

    D4_hi = 6 + 2 * (-pfa_lo) * ea_hi + 2 * pfb_hi * eb_hi + 2 * (-pfc_lo) * ec_hi
    assert D4_hi < Fraction(2754, 100) < Fraction(28), f"D4 upper bound failed: {D4_hi}"
    assert Fraction(11, 48) * D4_hi < Fraction(77, 12)

    # (d) Exact Peano analytic sign bounds for n = 4m >= 16 and n = 4m+2 >= 14:
    e_m1_lo, e_m1_hi = exp_neg_interval(Fraction(1), terms=20)
    e_m325_lo, e_m325_hi = exp_neg_interval(Fraction(13, 4), terms=20)
    assert Fraction(11, 2) * e_m325_lo > Fraction(213, 1000)
    assert e_m1_lo > Fraction(367, 1000)
    _, e_m3_hi = exp_neg_interval(Fraction(3), terms=20)
    assert 18 * e_m3_hi < Fraction(9, 10)
    err_val_16 = Fraction(9, 10 * 16) + Fraction(741, 32 * 16 * 16)
    assert err_val_16 < Fraction(213, 1000), f"Value error at n=16 failed: {err_val_16}"
    err_val_14_4m2 = Fraction(9, 10 * 14) + Fraction(57 * 3, 16 * 14 * 14)
    assert err_val_14_4m2 < Fraction(367, 1000)

    assert e_m1_lo / 2 > Fraction(183, 1000)
    assert 2 * e_m1_hi < Fraction(736, 1000)
    assert -pfa_lo * ea_hi < Fraction(8)
    assert pfb_hi * eb_hi < Fraction(8)
    assert -pfc_lo * ec_hi < Fraction(8)
    assert Fraction(77, 12) + Fraction(1, 6) + Fraction(1, 4) == Fraction(41, 6)
    assert Fraction(41, 6) < Fraction(7)
    assert -Fraction(183, 1000) * 144 + Fraction(736, 1000) * 12 + 7 < 0

    # (e) Self-dual modular derivative positivity on s in (0, 4/5]:
    pi_lo, pi_hi = pi_interval(terms=10)
    pi_small_lo = Fraction(31415, 10000)
    assert pi_small_lo < pi_lo
    poly_s08 = pi_small_lo * pi_small_lo - 12 * Fraction(4, 5) + Fraction(16, 25)
    assert poly_s08 > Fraction(9, 10), f"pi^2 - 12*0.8 + 0.64 bound failed: {poly_s08}"
    # pi^2 * 5/4 > 12 -> exp(-pi^2/(4/5)) < exp(-12) < 10^{-5}!
    assert pi_small_lo * pi_small_lo * Fraction(5, 4) > Fraction(12)
    _, w_hi = exp_neg_interval(Fraction(12), terms=20)
    assert w_hi < Fraction(1, 100000), f"w upper bound failed: {w_hi}"

    # (f) Large-s positivity for s >= 4/5 (u = e^{-s} <= e^{-4/5} < 9/20):
    _, u08_hi = exp_neg_interval(Fraction(4, 5), terms=20)
    assert u08_hi < Fraction(9, 20)
    #     Check 1 + 3*u - 5*u^3 - 7*u^6 > 0 on [0, 9/20] (since 5*u^3 + 7*u^6 <= 5*(9/20)^3 + 7*(9/20)^6 < 1!)
    u_cap = Fraction(9, 20)
    assert 5 * (u_cap ** 3) + 7 * (u_cap ** 6) < Fraction(1)

    # (g) H_s''(u) > 0 for all u >= 3 and s u^2 >= 13/2 (alpha = 6.5):
    #     alpha^2 - 7*alpha + 6 - (alpha/(4*u^2))*(alpha - 3) >= (13/2)^2 - 7*(13/2) + 6 - (13/72)*(7/2) > 2 > 0
    h2_min = Fraction(169, 4) - Fraction(91, 2) + 6 - Fraction(13, 72) * Fraction(7, 2)
    assert h2_min > Fraction(2), f"H_s'' bound failed: {h2_min}"

    # (h) n = 4m+3 Region B modular vs tail dominance for n >= 7 (u_n = n + 1 >= 8):
    #     2 * e^{3/512} * (pi/3)^{3/2} * 8^3 * e^{-(2/5)*64} < 1/7
    pi_small_hi = Fraction(31416, 10000)
    assert pi_hi < pi_small_hi
    _, e_3_512_hi = exp_pos_interval(Fraction(3, 512), terms=16)
    _, sqrt_pi_3_hi = sqrt_interval(pi_small_hi / 3, iters=10)
    pi_3_pow32_hi = (pi_small_hi / 3) * sqrt_pi_3_hi
    _, e_m128_5_hi = exp_neg_interval(Fraction(128, 5), terms=24)
    regB_4m3_hi = 2 * e_3_512_hi * pi_3_pow32_hi * 512 * e_m128_5_hi
    assert regB_4m3_hi < Fraction(1, 7), f"4m+3 Region B bound failed: {regB_4m3_hi}"

    return {
        "r_vincent_descartes_1_to_12": r_counts,
        "C4_lt_15": True,
        "D4_lt_28": True,
        "peano_cutoff_4m": 16,
        "peano_cutoff_4m2": 14,
        "modular_s08_margin_gt_0_9": True,
        "regB_4m3_lt_1_7": True,
    }


def verify_theorem4_supercritical() -> dict[str, object]:
    """Certify exact rational witness for Theorem 4 (beta >= 2 supercritical failure)."""
    # At beta = 2, x = 2/9:
    #   a_0 = 1, a_1 = 9*(2/9) = 2, a_2 = 25*(8/729) = 200/729
    #   a_0 - a_1 + a_2 = -529/729 < 0
    #   And for all k >= 2, a_{k+1}/a_k <= (7/5)^2 * (2/9)^3 = (49/25)*(8/729) = 392/18225 < 1!
    val_b2 = Fraction(1) - Fraction(2) + Fraction(200, 729)
    assert val_b2 == Fraction(-529, 729)
    ratio_b2 = Fraction(49, 25) * Fraction(8, 729)
    assert ratio_b2 == Fraction(392, 18225) < Fraction(1)
    # Also check base ratio (7/135) < 1 and 8*(7/135)^2 = 392/18225 < 1 for all beta >= 2:
    assert Fraction(7, 135) < Fraction(1)
    assert 8 * Fraction(7, 135) * Fraction(7, 135) == Fraction(392, 18225) < Fraction(1)
    return {
        "witness_beta2_upper_bound": "-529/729",
        "tail_ratio_beta2_upper_bound": "392/18225",
    }


def cross_check_tex(tex_path: str) -> None:
    """Verify key exact constants reported in paper/main.tex match verify_zero_float.py."""
    with open(tex_path, "r", encoding="utf-8") as fh:
        tex = fh.read()
    required_tokens = [
        "15/8",
        "5/6",
        "11/48",
        "55/16",
        "77/12",
        "529/729",
        "392/18225",
        "1.048",
        "4.653",
        "12.298",
        "15/16",
        "Lluis Eriksson",
    ]
    missing = [tok for tok in required_tokens if tok not in tex]
    # Also allow LaTeX \frac{a}{b} forms!
    still_missing = []
    for tok in missing:
        if "/" in tok:
            num, den = tok.split("/")
            frac_forms = [f"\\frac{{{num}}}{{{den}}}", f"\\tfrac{{{num}}}{{{den}}}"]
            if any(ff in tex for ff in frac_forms):
                continue
        still_missing.append(tok)
    assert not still_missing, f"Missing expected verified constants/tokens in {tex_path}: {still_missing}"
    # Check NO accented author name and NO em/en dashes in prose!
    assert "Lluís" not in tex and "Llu\\'is" not in tex and "Llu\\'\\i s" not in tex, "Accented author name found!"
    # Check no raw unicode em/en dashes
    assert "\u2014" not in tex and "\u2013" not in tex, "Unicode em/en dash found in main.tex!"
    print(f"TEX_CROSS_CHECK_PASS: {tex_path}")


def main() -> None:
    ast_counts = check_self_ast(os.path.abspath(__file__))
    assert ast_counts == (0, 0, 0), f"AST check failed: {ast_counts}"
    print(f"AST_CHECK_PASS: {ast_counts}")

    res1 = verify_theorem1_constants()
    print("THEOREM1_EXACT_PASS: q_n Vincent-Descartes n=1..12 verified, Region B rational bounds verified")

    res3 = verify_theorem3_peano_and_vincent_descartes()
    print("THEOREM3_EXACT_PASS: r_n Vincent-Descartes n=1..12 verified, Peano C4<15 & D4<28 verified, cutoffs (16, 14) verified")

    res4 = verify_theorem4_supercritical()
    print(f"THEOREM4_EXACT_PASS: supercritical witness {res4['witness_beta2_upper_bound']}, tail ratio {res4['tail_ratio_beta2_upper_bound']}")

    if len(sys.argv) >= 3 and sys.argv[1] == "--check-tex":
        cross_check_tex(sys.argv[2])

    print("ZERO_FLOAT_ALL_PASS")


if __name__ == "__main__":
    main()
