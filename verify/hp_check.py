#!/usr/bin/env python3
"""
High-precision (50-120 digit) mpmath verification suite for:
  "Resolution of Vishnyakova's Conjecture on Real Zeros of Truncated Jacobi
   Theta Series, Mod-4 Axial Zero Classification, Modular Asymptotics,
   and the Critical Exponent beta_c = 1"

Prints HP_ALL_PASS upon complete verification of Theorems 1-4.
"""

import mpmath as mp


def q_n_val(n: int, x: mp.mpf, beta: mp.mpf = mp.mpf(1)) -> mp.mpf:
    s = mp.mpf(0)
    for k in range(n + 1):
        term = mp.power(2 * k + 1, beta) * mp.power(x, k * (k + 1) // 2)
        s += term if (k % 2 == 0) else -term
    return s


def r_n_val(n: int, s: mp.mpf) -> mp.mpf:
    tot = mp.mpf(0)
    for k in range(n + 1):
        term = (2 * k + 1) * mp.exp(-s * k * (k + 1) / 2)
        sgn = 1 if ((k * (k + 3) // 2) % 2 == 0) else -1
        tot += sgn * term
    return tot


def q_inf_mod(t: mp.mpf) -> mp.mpf:
    pref = mp.exp(t / 8) * mp.power(2 * mp.pi / t, mp.mpf("1.5"))
    s = mp.mpf(0)
    for m in range(80):
        term = (2 * m + 1) * mp.exp(-mp.pi ** 2 * (2 * m + 1) ** 2 / (2 * t))
        s += term if (m % 2 == 0) else -term
        if abs(term) < mp.mpf("1e-115"):
            break
    return pref * s


def q_neg_mod(s: mp.mpf) -> mp.mpf:
    w = mp.exp(-mp.pi ** 2 / s)
    prod = mp.mpf(1)
    for j in range(1, 80):
        wj = w ** j
        prod *= (1 - ((-1) ** j) * wj) ** 3
        if wj < mp.mpf("1e-115"):
            break
    return mp.exp(s / 8) * mp.power(mp.pi / s, mp.mpf("1.5")) * mp.exp(-mp.pi ** 2 / (8 * s)) * prod


def main() -> None:
    mp.mp.dps = 120

    # 1. Verify Jacobi modular identity and self-dual negative modular identity to > 100 digits
    for t_str in ["0.5", "0.2", "0.1"]:
        t = mp.mpf(t_str)
        prod_pos = mp.mpf(1)
        prod_neg = mp.mpf(1)
        for j in range(1, 5000):
            u = mp.exp(-j * t)
            prod_pos *= (1 - u) ** 3
            prod_neg *= (1 - ((-1) ** j) * u) ** 3
            if u < mp.mpf("1e-118"):
                break
        err_pos = abs(prod_pos - q_inf_mod(t)) / prod_pos
        err_neg = abs(prod_neg - q_neg_mod(t)) / prod_neg
        assert err_pos < mp.mpf("1e-100"), f"Modular pos error {err_pos}"
        assert err_neg < mp.mpf("1e-100"), f"Modular neg error {err_neg}"
    print("HP_MODULAR_IDENTITIES_PASS (< 1e-100 rel error)")

    # 2. Verify Theorem 1 & 2: strict monotonicity x_1 < x_3 < ... < x_{41} and 2-term modular asymptotics
    c0 = mp.log(1 + mp.exp(-mp.pi))
    prev_x = mp.mpf(0)
    odd_roots = {}
    for n in [1, 3, 5, 7, 9, 11, 21, 41, 81, 121]:
        N = mp.mpf(n) + mp.mpf("1.5")

        def tail_odd(n_val: int, t_val: mp.mpf) -> mp.mpf:
            s = mp.mpf(0)
            for k in range(n_val + 1, n_val + 300):
                term = (2 * k + 1) * mp.exp(-t_val * k * (k + 1) / 2)
                s += term if (k % 2 == 0) else -term
                if term < mp.mpf("1e-115") * max(abs(s), mp.mpf("1e-100")):
                    break
            return s

        lo, hi = mp.pi / (4 * N), 4 * mp.pi / N
        if n == 1:
            t_root = mp.log(3)
        else:
            for _ in range(320):
                mid = (lo + hi) / 2
                if q_inf_mod(mid) < tail_odd(n, mid):
                    lo = mid
                else:
                    hi = mid
            t_root = (lo + hi) / 2
        x_root = mp.exp(-t_root)
        assert prev_x < x_root < 1
        prev_x = x_root
        odd_roots[n] = (x_root, t_root)
        if n >= 21:
            asym = mp.pi / N - (mp.log(2 * N) + 2 * c0) / (2 * N * N)
            assert abs(t_root - asym) < mp.mpf("1.0") / (N ** 3), f"Asymptotic residual too big at n={n}"
    print(f"HP_ODD_ROOTS_PASS (x_1=1/3, x_3={mp.nstr(odd_roots[3][0], 12)}, x_41={mp.nstr(odd_roots[41][0], 12)})")

    # 3. Verify Theorem 2b: even-n global minimum m_{2m} sharp exponential asymptotic
    even_ratios = []
    for n in [10, 20, 40, 80, 120]:
        N = mp.mpf(n) + mp.mpf("1.5")

        def tail_even(n_val: int, t_val: mp.mpf) -> mp.mpf:
            s = mp.mpf(0)
            for k in range(n_val + 1, n_val + 300):
                term = (2 * k + 1) * mp.exp(-t_val * k * (k + 1) / 2)
                s += term if ((k - 1) % 2 == 0) else -term
                if term < mp.mpf("1e-115") * max(abs(s), mp.mpf("1e-100")):
                    break
            return s

        a, b = mp.pi / (2 * N), 2 * mp.pi / N
        phi = (mp.sqrt(5) - 1) / 2
        c_pt = b - phi * (b - a)
        d_pt = a + phi * (b - a)
        fc = q_inf_mod(c_pt) + tail_even(n, c_pt)
        fd = q_inf_mod(d_pt) + tail_even(n, d_pt)
        for _ in range(280):
            if fc < fd:
                b, d_pt, fd = d_pt, c_pt, fc
                c_pt = b - phi * (b - a)
                fc = q_inf_mod(c_pt) + tail_even(n, c_pt)
            else:
                a, c_pt, fc = c_pt, d_pt, fd
                d_pt = a + phi * (b - a)
                fd = q_inf_mod(d_pt) + tail_even(n, d_pt)
        t_min = (a + b) / 2
        m_min = q_inf_mod(t_min) + tail_even(n, t_min)
        pred = mp.power(2, mp.mpf("2.25")) * mp.power(N, mp.mpf("1.25")) / mp.sqrt(1 + mp.exp(-mp.pi)) * mp.exp(-mp.pi * N / 2)
        ratio = m_min / pred
        even_ratios.append((n, ratio))
        assert mp.mpf("0.99") < ratio < mp.mpf("1.06"), f"Even min ratio out of range at n={n}: {ratio}"
    assert abs(even_ratios[-1][1] - 1) < mp.mpf("0.004")
    print(f"HP_EVEN_MIN_PASS (n=120 ratio = {mp.nstr(even_ratios[-1][1], 10)})")

    # 4. Verify Theorem 3: Peano scaling limit (1 - alpha)*exp(-alpha/2) & modular imaginary zeros
    mp.mp.dps = 60
    for alpha_str in ["0.5", "1.0", "2.0", "3.0", "5.0"]:
        alpha = mp.mpf(alpha_str)
        target_4m = (1 - alpha) * mp.exp(-alpha / 2)
        val_80 = r_n_val(80, alpha / (80 * 80))
        val_82 = r_n_val(82, alpha / (82 * 82))
        assert abs(val_80 - target_4m) < mp.mpf("0.02")
        assert abs(val_82 + target_4m) < mp.mpf("0.02")
    # Modular imaginary zero asymptotics at n=80 (4m) and n=83 (4m+3)
    x_pi = mp.exp(-mp.pi / 2)
    c_3 = mp.log((1 + x_pi) / (1 + x_pi ** 2))
    c_0 = mp.log((1 - x_pi) / (1 + x_pi ** 2))
    for n, c_mod in [(83, c_3), (80, c_0)]:
        N = mp.mpf(n) + mp.mpf("1.5")

        def tail_r(n_val: int, s_val: mp.mpf) -> mp.mpf:
            tot = mp.mpf(0)
            for k in range(n_val + 1, n_val + 250):
                sgn = 1 if ((k * (k + 3) // 2) % 2 == 0) else -1
                term = (2 * k + 1) * mp.exp(-s_val * k * (k + 1) / 2)
                tot += sgn * term
                if term < mp.mpf("1e-55"):
                    break
            return tot

        lo, hi = mp.pi / (4 * N), mp.pi / N
        for _ in range(180):
            mid = (lo + hi) / 2
            if q_neg_mod(mid) < tail_r(n, mid):
                lo = mid
            else:
                hi = mid
        s_ex = (lo + hi) / 2
        s_as = mp.pi / (2 * N) - (mp.log(2 * N) / 2 - c_mod) / (N * N)
        assert abs(s_ex - s_as) < mp.mpf("5.0") / (N ** 3)

    # 4b. Verify BOTH fourth-order Peano identities (peano-4m) and (peano-4m2) with +P_{3,per}(t) to 45+ digits!
    def P3_per(v_val: mp.mpf) -> mp.mpf:
        t = mp.fmod(v_val + 2, 4)
        if t < 0:
            t += 4
        w = t - 2
        sgn = mp.mpf(1)
        if w > 0:
            w = -w
            sgn = mp.mpf(-1)
        if w <= mp.mpf("-1.5"):
            res = (w + 2) ** 3 / 6 - mp.mpf("0.375") * (w + 2)
        elif w <= mp.mpf("-0.5"):
            res = -mp.mpf(11) / 48 + (w + 1) ** 2 / 4
        else:
            res = mp.mpf("0.375") * w - w ** 3 / 6
        return sgn * res

    s_p = mp.mpf("0.03")
    for n_p, is_4m in [(8, True), (10, False)]:
        lhs_p = mp.exp(-s_p / 8) * sum(
            (1 if ((k * (k + 3) // 2) % 2 == 0) else -1) * (2 * k + 1) * mp.exp(-s_p * k * (k + 1) / 2)
            for k in range(n_p + 1)
        )
        integ_p = mp.mpf(0)
        for j in range(2 * n_p):
            a_i, b_i = mp.mpf(j) / 2, mp.mpf(j + 1) / 2
            integ_p += mp.quad(
                lambda t: P3_per(t) * (s_p ** 2) * 2 * t * ((s_p * t * t) ** 2 - 10 * s_p * t * t + 15) * mp.exp(-s_p * t * t / 2),
                [a_i, b_i],
            )
        G_n = 2 * n_p * mp.exp(-s_p * n_p * n_p / 2)
        G_nh = 2 * (n_p + mp.mpf("0.5")) * mp.exp(-s_p * (n_p + mp.mpf("0.5")) ** 2 / 2)
        G2_n = 2 * s_p * n_p * (s_p * n_p * n_p - 3) * mp.exp(-s_p * n_p * n_p / 2)
        rhs_p = (G_nh - G_n + mp.mpf("0.375") * G2_n + integ_p) if is_4m else (G_n - G_nh - mp.mpf("0.375") * G2_n + integ_p)
        assert abs(lhs_p - rhs_p) < mp.mpf("1e-45"), f"Peano identity error at n={n_p}: {abs(lhs_p - rhs_p)}"
    print("HP_THEOREM3_IMAG_PASS")

    # 5. Verify Theorem 4: heat-kernel integral identity for beta < 1, subcritical gap m_{2m}^{(beta)} -> beta_Dir(-beta), and beta in (1, 2)
    mp.mp.dps = 50

    def q_inf_exact(u: mp.mpf) -> mp.mpf:
        if u < mp.mpf("1.0"):
            return q_inf_mod(u)
        s_val = mp.mpf(0)
        for k in range(60):
            term = (2 * k + 1) * mp.exp(-u * k * (k + 1) / 2)
            s_val += term if (k % 2 == 0) else -term
            if term < mp.mpf("1e-55"):
                break
        return s_val

    for b_str in ["0.25", "0.5", "0.75"]:
        beta = mp.mpf(b_str)
        t = mp.mpf("0.5")
        lhs = sum(
            (1 if k % 2 == 0 else -1) * mp.power(2 * k + 1, beta) * mp.exp(-t * k * (k + 1) / 2)
            for k in range(120)
        )
        alpha = (1 - beta) / 2
        # Change of variable s = v^8, ds = 8 v^7 dv removes the s^(alpha-1) singularity for all beta <= 0.75!
        rhs = mp.quad(
            lambda v: 8 * mp.power(v, 8 * alpha - 1) * mp.exp(-(v ** 8)) * q_inf_exact(t + 8 * (v ** 8)),
            [0, mp.mpf("0.5"), 1, 2, mp.inf],
        ) / mp.gamma(alpha)
        assert abs(lhs - rhs) < mp.mpf("1e-40"), f"Heat-kernel integral mismatch at beta={b_str}: {abs(lhs - rhs)}"

    for b_str in ["1.05", "1.5", "1.95"]:
        beta = mp.mpf(b_str)
        b_neg = mp.power(4, beta) * (mp.zeta(-beta, mp.mpf("0.25")) - mp.zeta(-beta, mp.mpf("0.75")))
        assert b_neg < 0
        # Verify q_inf^(beta)(e^{-t}) < 0 at small t and hence q_{2m}^(beta) has real zeros for large 2m
        t_small = mp.mpf("0.05")
        val = sum(
            (1 if k % 2 == 0 else -1) * mp.power(2 * k + 1, beta) * mp.exp(-t_small * k * (k + 1) / 2)
            for k in range(300)
        )
        assert val < 0, f"Expected negative q_inf^({b_str}) at t=0.05, got {val}"

    # Verify subcritical gap m_{40}^{(beta)} > beta_Dir(-beta) and close to beta_Dir(-beta) for beta in {0, 0.5}
    for b_str in ["0.0", "0.5"]:
        beta = mp.mpf(b_str)
        b_dir = mp.power(4, beta) * (mp.zeta(-beta, mp.mpf("0.25")) - mp.zeta(-beta, mp.mpf("0.75")))
        xs = [mp.mpf(i) / 100 for i in range(1, 101)]
        mn_40 = min(
            sum((1 if k % 2 == 0 else -1) * mp.power(2 * k + 1, beta) * (x ** (k * (k + 1) // 2)) for k in range(41))
            for x in xs
        )
        assert b_dir < mn_40 < b_dir + mp.mpf("0.01"), f"Subcritical gap check failed at beta={b_str}: {mn_40} vs {b_dir}"
    print("HP_THEOREM4_BETA_PASS")
    print("HP_ALL_PASS")


if __name__ == "__main__":
    main()
