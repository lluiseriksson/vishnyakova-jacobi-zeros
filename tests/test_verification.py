#!/usr/bin/env python3
"""
Pytest verification suite with adversarial negative controls for:
  Vishnyakova's Conjecture 8.1, Mod-4 Axial Zeros, Modular Asymptotics,
  and Critical Exponent beta_c = 1.
Run with: pytest -W error
"""

import os
import sys
import tempfile
from fractions import Fraction
import pytest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO_ROOT, "verify"))

import verify_zero_float as vzf  # noqa: E402


def test_self_ast_is_strictly_zero_float():
    vzf_path = os.path.join(REPO_ROOT, "verify", "verify_zero_float.py")
    assert vzf.check_self_ast(vzf_path) == (0, 0, 0)


def test_negative_control_ast_catches_float_literal_and_import():
    bad_src = "import math\nx = 1.5\ny = float(3)\n"
    with tempfile.NamedTemporaryFile("w", suffix=".py", delete=False, encoding="utf-8") as tmp:
        tmp.write(bad_src)
        tmp_path = tmp.name
    try:
        fl, fc, bi = vzf.check_self_ast(tmp_path)
        assert fl == 1 and fc == 1 and bi == 1
    finally:
        os.unlink(tmp_path)


def test_exact_intervals_bracket_constants():
    lo, hi = vzf.exp_neg_interval(Fraction(1))
    # 1/e = 0.36787944...
    assert Fraction(367879, 1000000) < lo < hi < Fraction(367880, 1000000)
    pi_lo, pi_hi = vzf.pi_interval()
    assert Fraction(3141592, 1000000) < pi_lo < pi_hi < Fraction(3141593, 1000000)
    s2_lo, s2_hi = vzf.sqrt_interval(Fraction(2))
    assert s2_lo * s2_lo <= Fraction(2) <= s2_hi * s2_hi
    assert s2_hi - s2_lo < Fraction(1, 1000000)


def test_negative_control_exp_interval_rejects_negative_arg():
    with pytest.raises(AssertionError):
        vzf.exp_neg_interval(Fraction(-1))


def test_vincent_descartes_small_exact_polynomials_and_negative_controls():
    # (x - 1/2)(x - 1/3) = 6 x^2 - 5 x + 1 -> 2 simple roots in (0, 1)
    assert vzf.count_roots_open_interval([1, -5, 6], Fraction(0), Fraction(1)) == 2
    # x^2 + 1 -> 0 roots on (0, +inf)
    assert vzf.count_roots_open_interval([1, 0, 1], Fraction(0), None) == 0
    # Adversarial negative control: double root (3x - 1)^2 = 9x^2 - 6x + 1 has V=2 forever -> raises AssertionError!
    with pytest.raises(AssertionError):
        vzf.count_roots_open_interval([1, -6, 9], Fraction(0), Fraction(1), max_depth=15)


def test_theorem1_exact_certificates():
    res = vzf.verify_theorem1_constants()
    assert res["e_m15_8_gt_1_7"] is True
    counts = res["q_vincent_descartes_1_to_12"]
    for n in range(1, 13):
        assert counts[n] == (0 if n % 2 == 0 else 1)


def test_theorem3_peano_and_vincent_descartes_certificates():
    res = vzf.verify_theorem3_peano_and_vincent_descartes()
    assert res["C4_lt_15"] is True
    assert res["D4_lt_28"] is True
    assert res["peano_cutoff_4m"] == 16
    assert res["peano_cutoff_4m2"] == 14
    assert res["regB_4m3_lt_1_7"] is True
    expected_mod4 = {0: 2, 1: 0, 2: 1, 3: 1}
    for n, c in res["r_vincent_descartes_1_to_12"].items():
        assert c == expected_mod4[n % 4]


def test_theorem4_supercritical_counterexample_and_negative_control():
    res = vzf.verify_theorem4_supercritical()
    assert res["witness_beta2_upper_bound"] == "-529/729"
    # Adversarial negative control: for beta = 2, q_2^{(2)}(x) = 1 - 9x + 25x^3 MUST have 2 roots in (0, 1)!
    q2_beta2 = [1, -9, 0, 25]
    assert vzf.count_roots_open_interval(q2_beta2, Fraction(0), Fraction(1)) == 2
    # Also q_4^{(2)}(x) = 1 - 9x + 25x^3 - 49x^6 + 81x^10 MUST have 2 roots in (0, 1)!
    q4_beta2 = [0] * 11
    q4_beta2[0], q4_beta2[1], q4_beta2[3], q4_beta2[6], q4_beta2[10] = 1, -9, 25, -49, 81
    assert vzf.count_roots_open_interval(q4_beta2, Fraction(0), Fraction(1)) == 2


def test_r_n_mod4_values_at_one():
    for n in range(0, 40):
        r = vzf.build_r_n(n)
        val = sum(r)
        if n % 4 == 0:
            assert val == 1
        elif n % 4 == 1:
            assert val == 2 * n + 2
        elif n % 4 == 2:
            assert val == -1
        else:
            assert val == -(2 * n + 2)
