"""
Exact rational (fractions.Fraction) verification of:
  1. Theorem 1.2 (Q_3 = 1 semiprimes, purely analytic, no computer certification)
  2. Lemma 3.1 (Q_3 = 1 double well-factorable level across the continuum
     sigma in [0.30, 0.495] used in Theorem 1.1 for the full rough set M*(varpi))
in v2.0.0 of:
  "Improved Unconditional Exponents for the Goldbach and Shifted-Prime Jacobsthal Functions"

Checks every hypothesis of:
  - Lichtman (arXiv:2309.08522) Proposition 5.2, Lemma 4.4, Proposition 4.5,
    Lemmas 4.6 and 4.7 at (sigma, q1, q2, q3) = (103/256, 103/256 - 2*eps, 50/256 - 16*eps, 0),
    yielding level D = x^{153/256 - 18*eps} uniformly in 0 < |a_0| < x^{1+eps},
    varpi = 0.2986 < 153/512, and J(k) << k^{3.35}.
  - Pascadi (arXiv:2505.00653v2) Proposition 4.4 (eqs. (4.15)-(4.17)) and Maynard
    (arXiv:2006.07088) Lemmas 6.7-6.10 at (sigma, q1, q2, q3) = (3/8, 3/8 - eps, 1/4 - 15*eps, 0),
    yielding level D = x^{5/8 - 16*eps}, varpi = 0.31245 < 5/16, and J^{(2h)}(k) <<_h k^{3.201}.
  - Continuum Lemma 3.1 over all sigma in [0.30, 0.495], verifying the exact two-piece
    concave formulas theta_tw(sigma) = min((2 + 3*sigma)/5, 1 - sigma) and
    theta_GB(sigma) = min((2 - theta + 3*sigma)/5, 1 - sigma).
"""

from fractions import Fraction

th = Fraction(7, 32)  # Kim-Sarnak bound


def check_goldbach_semiprime():
    print("=== THEOREM 1.2(a): GOLDBACH SEMIPRIMES (Lichtman Prop. 5.2, Q3 = 1) ===")
    eps = Fraction(1, 100000)  # 1e-5
    a = Fraction(103, 256)
    m = 1 - a                  # 153/256
    q1 = a - 2 * eps           # strictly < a - eps
    q2 = Fraction(50, 256) - 16 * eps
    q3 = Fraction(0, 1)
    D_exp = q1 + q2            # 153/256 - 18*eps
    varpi = Fraction(2986, 10000)  # 0.2986

    # All four Prop. 5.2 constraints (monotone increasing in q1, q2 since 5 - 2*th = 73/16 > 0)
    c1 = (a - eps) - q1
    c2 = (1 - 8 * eps) - (2 * a + q2 + 2 * q3)
    c3 = (2 - 15 * eps) - (th + a + q1 + 5 * q2 + 2 * q3)
    c4 = (2 - 15 * eps) - ((1 + 2 * th) * a + q1 + (5 - 2 * th) * q2 + (2 + 2 * th) * q3)
    # Internal checks in Lemma 4.6 & Lemma 4.7
    l46_1 = Fraction(2, 3) - (q1 + q2 + q3)
    l46_2 = (m + 1 - 3 * eps) - (q1 + 2 * (q2 + q3))
    l47_1 = (1 - 2 * eps) - (Fraction(3, 2) * a + q2 + q3)
    l47_2 = (1 - 2 * eps) - (q1 + q2 + q3)
    # Automatic lower bounds on non-BV dyadic boxes (q1' + q2' > 1/2 - eps)
    q1_min_nonbv = Fraction(1, 2) - eps - q2
    q2_min_nonbv = Fraction(1, 2) - eps - q1
    # Sieve & geometric checks
    s_sieve = D_exp / varpi
    p_minus_ok = a - varpi
    p_coll_ok = (1 - m)  # colliding primes remove O(N^m) = O(N^{153/256}) << N/(log N)^3
    exp_val = Fraction(1, 1) / varpi

    checks = [
        ("Prop 5.2 (1): q1 < a - eps", c1),
        ("Prop 5.2 (2): 2a + q2 < 1 - 8*eps", c2),
        ("Prop 5.2 (3): th + a + q1 + 5*q2 < 2 - 15*eps", c3),
        ("Prop 5.2 (4): (1+2th)a + q1 + (5-2th)q2 < 2 - 15*eps", c4),
        ("Lemma 4.6 (4.1): q1 + q2 < 2/3", l46_1),
        ("Lemma 4.6 (4.2): q1 + 2*q2 < m + 1 - 3*eps", l46_2),
        ("Lemma 4.7 (4.3): (3/2)a + q2 < 1 - 2*eps", l47_1),
        ("Lemma 4.7 (4.4): q1 + q2 < 1 - 2*eps", l47_2),
        ("Non-BV box min q1' > 0", q1_min_nonbv),
        ("Non-BV box min q2' > 0", q2_min_nonbv),
        ("Roughness of m=p1*p2: a > varpi", p_minus_ok),
        ("Linear sieve parameter s = D_exp/varpi > 2", s_sieve - 2),
        ("Exponent 1/varpi < 3.35", Fraction(335, 100) - exp_val),
    ]
    for name, val in checks:
        assert val > 0, f"FAILED {name}: {val}"
        print(f"  [PASS] {name:50s} slack = {float(val):+.8f}")
    print(f"  Summary: D = x^{float(D_exp):.8f}, varpi = {float(varpi):.4f}, s = {float(s_sieve):.6f} > 2, 1/varpi = {float(exp_val):.6f} < 3.35")
    print(f"           Non-BV boxes satisfy q1' >= {float(q1_min_nonbv):.6f}, q2' >= {float(q2_min_nonbv):.6f}\n")


def check_fixed_shift_semiprime():
    print("=== THEOREM 1.2(b): FIXED-SHIFT SEMIPRIMES (Pascadi Prop. 4.4, Q3 = 1) ===")
    eps = Fraction(1, 1000000)  # 1e-6
    a = Fraction(3, 8)
    m = 1 - a                  # 5/8
    q1 = a - eps
    q2 = Fraction(1, 4) - 15 * eps
    q3 = Fraction(0, 1)
    D_exp = q1 + q2            # 5/8 - 16*eps
    varpi = Fraction(31245, 100000)  # 0.31245

    c1 = (a - eps) - q1  # == 0 (allow >= 0)
    c2 = (1 - 15 * eps) - (2 * a + q2 + 2 * q3)
    c3 = (2 - 40 * eps) - (2 * a + 5 * q2 + 2 * q3)
    e1_1 = (1 - 2 * eps) - (Fraction(3, 2) * a + q2 + q3)
    e1_2 = (1 - 2 * eps) - (q1 + q2 + q3)
    m51 = Fraction(2, 3) - (q1 + q2 + q3)
    m52 = (m + 1 - 2 * eps) - (q1 + 2 * (q2 + q3))
    q1_min_nonbv = Fraction(1, 2) - eps - q2
    q2_min_nonbv = Fraction(1, 2) - eps - q1
    s_sieve = D_exp / varpi
    p_minus_ok = a - varpi
    exp_val = Fraction(1, 1) / varpi

    checks = [
        ("Prop 4.4 (1): q1 <= a - eps", c1),
        ("Prop 4.4 (2): 2a + q2 <= 1 - 15*eps", c2),
        ("Prop 4.4 (3): 2a + 5*q2 <= 2 - 40*eps", c3),
        ("Proof E1 (1): (3/2)a + q2 <= 1 - 2*eps", e1_1),
        ("Proof E1 (2): q1 + q2 <= 1 - 2*eps", e1_2),
        ("Maynard (5.1): q1 + q2 <= 2/3", m51),
        ("Maynard (5.2): q1 + 2*q2 <= m + 1 - 2*eps", m52),
        ("Non-BV box min q1' > 0", q1_min_nonbv),
        ("Non-BV box min q2' > 0", q2_min_nonbv),
        ("Roughness of m=p1*p2: a > varpi", p_minus_ok),
        ("Linear sieve parameter s = D_exp/varpi > 2", s_sieve - 2),
        ("Exponent 1/varpi < 3.201", Fraction(3201, 1000) - exp_val),
    ]
    for name, val in checks:
        assert val >= 0, f"FAILED {name}: {val}"
        print(f"  [PASS] {name:50s} slack = {float(val):+.8f}")
    print(f"  Summary: D = x^{float(D_exp):.8f}, varpi = {float(varpi):.5f}, s = {float(s_sieve):.6f} > 2, 1/varpi = {float(exp_val):.6f} < 3.201")
    print(f"           Non-BV boxes satisfy q1' >= {float(q1_min_nonbv):.6f}, q2' >= {float(q2_min_nonbv):.6f}\n")


def check_continuum_lemma_31():
    print("=== LEMMA 3.1: CONTINUUM Q3 = 1 AUDIT OVER sigma in [0.30, 0.495] ===")
    # Check exact rational endpoints & critical kink points (0.30, 1/3, 3/8, 103/256, 0.495)
    # and a dense rational grid sigma = k/200 in [0.30, 0.495].
    test_pts = sorted(set(
        [Fraction(3, 10), Fraction(1, 3), Fraction(3, 8), Fraction(103, 256), Fraction(495, 1000)]
        + [Fraction(k, 200) for k in range(60, 100)]
    ))
    eps_gb = Fraction(1, 100000)
    eps_tw = Fraction(1, 1000000)
    for sig in test_pts:
        m = 1 - sig
        # --- Goldbach (Lichtman Prop. 5.2) ---
        q1_gb = sig - 2 * eps_gb
        q2_raw_gb = min(1 - 2 * sig, (2 - th - 2 * sig) / 5)
        q2_raw_gb_c4 = (2 - (2 + 2 * th) * sig) / (5 - 2 * th)
        assert q2_raw_gb < q2_raw_gb_c4, f"GB c4 unexpectedly tighter at sig={sig}"
        q2_gb = q2_raw_gb - 16 * eps_gb
        assert q1_gb < sig - eps_gb
        assert 2 * sig + q2_gb < 1 - 8 * eps_gb
        assert th + sig + q1_gb + 5 * q2_gb < 2 - 15 * eps_gb
        assert (1 + 2 * th) * sig + q1_gb + (5 - 2 * th) * q2_gb < 2 - 15 * eps_gb
        assert q1_gb + q2_gb < Fraction(2, 3)
        assert q1_gb + 2 * q2_gb < m + 1 - 3 * eps_gb
        assert Fraction(3, 2) * sig + q2_gb < 1 - 2 * eps_gb
        assert Fraction(1, 2) - eps_gb - q2_gb > Fraction(1, 5)
        assert Fraction(1, 2) - eps_gb - q1_gb > Fraction(1, 200)
        # Verify two-piece closed form
        D_exact_gb = min((2 - th + 3 * sig) / 5, 1 - sig)
        assert sig + q2_raw_gb == D_exact_gb

        # --- Fixed shift (Pascadi Prop. 4.4) ---
        q1_tw = sig - 2 * eps_tw
        q2_raw_tw = min(1 - 2 * sig, (2 - 2 * sig) / 5)
        q2_tw = q2_raw_tw - 15 * eps_tw
        assert q1_tw <= sig - eps_tw
        assert 2 * sig + q2_tw <= 1 - 15 * eps_tw
        assert 2 * sig + 5 * q2_tw <= 2 - 40 * eps_tw
        assert Fraction(3, 2) * sig + q2_tw <= 1 - 2 * eps_tw
        assert q1_tw + q2_tw <= Fraction(2, 3)
        assert q1_tw + 2 * q2_tw <= m + 1 - 2 * eps_tw
        assert Fraction(1, 2) - eps_tw - q2_tw > Fraction(1, 5)
        assert Fraction(1, 2) - eps_tw - q1_tw > Fraction(1, 200)
        D_exact_tw = min((2 + 3 * sig) / 5, 1 - sig)
        assert sig + q2_raw_tw == D_exact_tw
        # On sigma in [1/3, 3/8], confirm D_exact_tw >= 3/5 (covers switching above 1/3!)
        if Fraction(1, 3) <= sig <= Fraction(3, 8):
            assert D_exact_tw >= Fraction(3, 5)

    print(f"  [PASS] Verified all Prop. 5.2 (Lichtman) and Prop. 4.4 (Pascadi) hypotheses")
    print(f"         and internal conditions across {len(test_pts)} exact rational points in [0.30, 0.495].")
    print(f"  [PASS] Exact two-piece formulas confirmed: theta_tw(sig) = min((2+3*sig)/5, 1-sig),")
    print(f"         theta_GB(sig) = min((57/32 + 3*sig)/5, 1-sig), and theta_tw(sig) >= 3/5 on [1/3, 3/8].\n")


if __name__ == "__main__":
    check_goldbach_semiprime()
    check_fixed_shift_semiprime()
    check_continuum_lemma_31()
    print("ALL EXACT RATIONAL CHECKS FOR THEOREM 1.2 AND LEMMA 3.1 PASSED!")
