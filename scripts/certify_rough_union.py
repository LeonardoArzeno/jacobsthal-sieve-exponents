"""
Continuum-certified verification of Theorem 1.1 (a), (b), (c) in v2.0.0 of:
  "Improved Unconditional Exponents for the Goldbach and Shifted-Prime Jacobsthal Functions"

Certifies lower bounds on S(M*(varpi) + a_0, N^varpi) / Pi_{a_0}(N) for the full
rough set M*(varpi) := {2 <= n <= N : P^-(n) >= N^varpi}, partitioned disjointly
into primes p in [N^varpi, N] plus composite slices M_sigma = {p_1 m <= N :
p_1 ~ N^sigma, P^-(m) >= p_1} (sigma in [varpi, 1/2]), under unified Chen-Iwaniec
switching S(B, z_*) with z_* < N^{u_sw} < N^varpi:

  - Theorem 1.1(a) (Pure Bombieri-Vinogradov, theta = 1/2, zero Kloostermania):
      varpi_BV = 0.2820  ==>  J(k) << k^3.55  and  J^{(2h)}(k) <<_h k^3.55
  - Theorem 1.1(b) (Goldbach J(k), Lichtman Prop. 5.2 Q_3=1 + Prop. 6.6 3-step):
      varpi_GB* = 0.3260 ==>  J(k) << k^3.07
  - Theorem 1.1(c) (Fixed-shift J^{(2h)}(k), Pascadi Prop. 4.4 Q_3=1 + Thm. 5.4 3-step):
      varpi_tw* = 0.3370 > 1/3 ==>  J^{(2h)}(k) <<_h k^2.97 < k^3
      (every surviving pair has n in P_2 and n + 2h in P_2 simultaneously!)

All Buchstab omega(t), linear-sieve F_1(s), f_1(s), and 3D level-of-distribution
bounds are continuum-certified via monotone interval brackets in IEEE-754 float64
with explicit relative safety factors (1 +- 10^{-11}).
"""

from __future__ import annotations

import math
import os
import sys
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

from certify_all_exponents import (
    CertifiedLinearSieve,
    EG_HI,
    EG_LO,
    EPS_FP,
    certify_goldbach_Csw,
    tha_box_lo,
    theta3_box_lo_refined,
)

TH_KS = 7.0 / 32.0


# ---------------------------------------------------------------------------
# 1. Exact finite-N sanity check of the Buchstab switching identity on M*(w)
# ---------------------------------------------------------------------------
def verify_finite_N_identity(N: int = 50000, shift: int = 2, z0: int = 20, z1: int = 50) -> None:
    spf = list(range(N + shift + 5))
    for i in range(2, int((N + shift + 5) ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, N + shift + 5, i):
                if spf[j] == j:
                    spf[j] = i

    def lpf(n: int) -> int:
        return 10**18 if n <= 1 else spf[n]

    M_star = [n for n in range(2, N + 1) if lpf(n) >= z1]
    S_z1 = sum(1 for n in M_star if lpf(n + shift) >= z1)
    S_z0 = sum(1 for n in M_star if lpf(n + shift) >= z0)
    B_set = [k - shift for k in range(2 + shift, N + shift + 1) if z0 <= lpf(k) < z1]
    S_B_z1 = sum(1 for x in B_set if lpf(x) >= z1)

    primes_M = sum(1 for n in M_star if spf[n] == n)
    comp_M = sum(1 for n in M_star if spf[n] < n)
    assert S_z1 == S_z0 - S_B_z1, f"Identity failed: {S_z1} != {S_z0} - {S_B_z1}"
    assert len(M_star) == primes_M + comp_M
    print(f"[FINITE-N SANITY CHECK] N={N}, shift={shift}, z0={z0}, z1={z1}:")
    print(f"  S(M*+2, z1) = {S_z1} == S(M*+2, z0) - S(B, z1) = {S_z0} - {S_B_z1} [EXACT MATCH]")
    print(f"  Disjoint partition |M*| = {len(M_star)} == primes ({primes_M}) + composites ({comp_M}) [EXACT MATCH]\n")


# ---------------------------------------------------------------------------
# 2. Rigorous continuum brackets [omega_lo, omega_hi] for Buchstab's omega(t)
#    Exact closed forms on [1, 2] and [2, 3]; on [3, t_max], (t*omega(t))' = omega(t-1) >= 0
#    guarantees t*omega(t) is strictly increasing!
# ---------------------------------------------------------------------------
class CertifiedBuchstabOmega:
    def __init__(self, dt: float = 0.0002, t_max: float = 7.0):
        self.dt = dt
        self.n = int(round((t_max - 1.0) / dt))
        self.ts = np.linspace(1.0, 1.0 + self.n * dt, self.n + 1)
        self.om_lo = np.zeros(self.n + 1)
        self.om_hi = np.zeros(self.n + 1)
        self.cell_lo = np.zeros(self.n)
        self.cell_hi = np.zeros(self.n)
        step1 = int(round(1.0 / dt))

        for i in range(self.n + 1):
            t = float(self.ts[i])
            if t <= 2.0 + 1e-12:
                self.om_lo[i] = (1.0 / t) * (1.0 - 5.0 * EPS_FP)
                self.om_hi[i] = (1.0 / t) * (1.0 + 5.0 * EPS_FP)
            elif t <= 3.0 + 1e-12:
                v = (1.0 + math.log(t - 1.0)) / t
                self.om_lo[i] = v * (1.0 - 10.0 * EPS_FP)
                self.om_hi[i] = v * (1.0 + 10.0 * EPS_FP)
            else:
                c_idx = i - 1 - step1
                t_prev = float(self.ts[i - 1])
                lo_num = t_prev * self.om_lo[i - 1] + dt * self.cell_lo[c_idx]
                hi_num = t_prev * self.om_hi[i - 1] + dt * self.cell_hi[c_idx]
                self.om_lo[i] = (lo_num / t) * (1.0 - 10.0 * EPS_FP)
                self.om_hi[i] = (hi_num / t) * (1.0 + 10.0 * EPS_FP)

            if i >= 1:
                t0, t1 = float(self.ts[i - 1]), float(self.ts[i])
                if t1 <= 2.0 + 1e-12:
                    self.cell_lo[i - 1] = (1.0 / t1) * (1.0 - 5.0 * EPS_FP)
                    self.cell_hi[i - 1] = (1.0 / t0) * (1.0 + 5.0 * EPS_FP)
                else:
                    self.cell_lo[i - 1] = (t0 * self.om_lo[i - 1] / t1) * (1.0 - 10.0 * EPS_FP)
                    self.cell_hi[i - 1] = (t1 * self.om_hi[i] / t0) * (1.0 + 10.0 * EPS_FP)

    def bounds_on_interval(self, t_a: float, t_b: float) -> tuple[float, float]:
        i_a = max(0, int(math.floor((t_a - 1.0) / self.dt)))
        i_b = min(self.n - 1, int(math.ceil((t_b - 1.0) / self.dt)) - 1)
        if i_b < i_a:
            i_b = i_a
        return float(np.min(self.cell_lo[i_a:i_b + 1])), float(np.max(self.cell_hi[i_a:i_b + 1]))

    def point_bounds(self, t: float) -> tuple[float, float]:
        return self.bounds_on_interval(t, t)


# ---------------------------------------------------------------------------
# 3. Continuum-certified composite & switching integrals for M*(varpi)
# ---------------------------------------------------------------------------
def theta_q3_1_box_lo(mode: str, sig_lo: float, sig_hi: float) -> float:
    """Guaranteed lower bound on theta_{Q_3=1}(sigma) over [sig_lo, sig_hi].
    On [0.30, 0.495], theta_{Q_3=1} is concave piecewise linear, so its minimum
    is attained at an endpoint; on (0.495, 0.50], we drop to the BV floor 1/2.
    """
    if sig_hi > 0.495:
        return 0.5
    if mode == 'twin':
        f = lambda s: max(0.5, min((2.0 + 3.0 * s) / 5.0, 1.0 - s))
    else:
        f = lambda s: max(0.5, min((2.0 - TH_KS + 3.0 * s) / 5.0, 1.0 - s))
    return min(f(sig_lo), f(sig_hi)) * (1.0 - 10.0 * EPS_FP)


def certified_L_comp(mode: str, varpi: float, u_sw: float,
                     sieve: CertifiedLinearSieve, om_cert: CertifiedBuchstabOmega,
                     n_boxes: int = 800) -> float:
    sigs = np.linspace(varpi, 0.50, n_boxes + 1)
    total_lo = 0.0
    for m in range(n_boxes):
        s0, s1 = float(sigs[m]), float(sigs[m + 1])
        om_lo, _ = om_cert.bounds_on_interval(1.0 / s1 - 1.0, 1.0 / s0 - 1.0)
        th_lo = theta_q3_1_box_lo(mode, s0, s1)
        f_lo = sieve.f_lower(th_lo / u_sw - EPS_FP)
        inv_lo = (1.0 / s0 - 1.0 / s1) * (1.0 - 10.0 * EPS_FP)
        total_lo += (1.0 / EG_HI) * (f_lo / u_sw) * om_lo * inv_lo * (1.0 - 10.0 * EPS_FP)
    return total_lo


def certified_sw_upper(u_sw: float, varpi: float, C_sw_hi: float,
                       om_cert: CertifiedBuchstabOmega, n_boxes: int = 800) -> float:
    uu = np.linspace(u_sw, varpi, n_boxes + 1)
    total_hi = 0.0
    for m in range(n_boxes):
        u0, u1 = float(uu[m]), float(uu[m + 1])
        _, om_hi = om_cert.bounds_on_interval(1.0 / u1 - 1.0, 1.0 / u0 - 1.0)
        inv_hi = (1.0 / u0 - 1.0 / u1) * (1.0 + 10.0 * EPS_FP)
        total_hi += C_sw_hi * om_hi * inv_hi * (1.0 + 10.0 * EPS_FP)
    return total_hi


# ---------------------------------------------------------------------------
# 4. Continuum-certified 3-step prime lower bound L_p(u_sw) (strictly in D^-(D))
# ---------------------------------------------------------------------------
def certified_Lp_3step(mode: str, u_sw: float, sieve: CertifiedLinearSieve,
                       N_grid: int, refine_sub: int = 2) -> tuple[float, float, float, float]:
    mu = 0.25 if mode == 'twin' else (1.0 - TH_KS) / 4.0
    us = np.linspace(0.0, mu, N_grid + 1)
    h = mu / N_grid

    th3_lo = np.zeros((N_grid, N_grid, N_grid))
    th2_lo = np.ones((N_grid, N_grid))
    env_lo = np.ones(N_grid)
    for i in range(N_grid):
        a1, b1 = float(us[i]), float(us[i + 1])
        for j in range(i + 1):
            a2, b2 = float(us[j]), float(us[j + 1])
            mn_j = 1.0
            for k in range(j + 1):
                a3, b3 = float(us[k]), float(us[k + 1])
                sub = refine_sub if (b1 >= 0.095 and b2 >= 0.035) else 1
                val = theta3_box_lo_refined(mode, a1, b1, a2, b2, a3, b3, sub=sub)
                th3_lo[i, j, k] = val
                if val < mn_j:
                    mn_j = val
            th2_lo[i, j] = mn_j
            if mn_j < env_lo[i]:
                env_lo[i] = mn_j

    i0 = int(math.ceil(0.08 / h))
    u0 = float(us[i0])
    th0_lo = float(np.min(env_lo[:i0]))
    L0_lo = (1.0 / EG_HI) * sieve.f_lower(th0_lo / u0 - EPS_FP) / u0 * (1.0 - 10.0 * EPS_FP)

    i_stop = N_grid if u_sw >= mu else int(math.ceil(u_sw / h))
    int3_hi = np.zeros(N_grid)

    for i in range(i0, i_stop):
        a1, b1 = float(us[i]), float(us[i + 1])
        log_u_hi = math.log(b1 / a1) * (1.0 + 10.0 * EPS_FP)
        log_u_lo = math.log(b1 / a1) * (1.0 - 10.0 * EPS_FP)
        th1_lo = max(0.5, tha_box_lo(mode, a1, b1), env_lo[i])
        I1 = sieve.int_F_over_u2_upper(a1, b1, th1_lo)
        int3_hi[i] = I1

        lb3_vint = np.zeros(i)
        for j in range(1, i):
            a2, b2 = float(us[j]), float(us[j + 1])
            inv_v_lo = (1.0 / a2 - 1.0 / b2) * (1.0 - 10.0 * EPS_FP)
            log_v_lo = math.log(b2 / a2) * (1.0 - 10.0 * EPS_FP)
            log_v_hi = math.log(b2 / a2) * (1.0 + 10.0 * EPS_FP)
            th2 = th2_lo[i, j]
            if b1 + 3.0 * b2 <= th2:
                s_dir = (th2 - b1 - b2) / b2 - EPS_FP
                if s_dir > 2.0:
                    lb3_vint[j] = (1.0 / EG_HI) * sieve.f_lower(s_dir) * inv_v_lo

            if j >= 8:
                th3_row = th3_lo[i, j, :j + 1]
                cum_min = np.minimum.accumulate(th3_row)
                ub_k_int = np.full(j + 1, 1e18)
                for k in range(1, j + 1):
                    a3, b3 = float(us[k]), float(us[k + 1])
                    th_w = float(th3_row[k])
                    if b1 + 3.0 * b2 <= th_w:
                        rem_lo = th_w - b1 - b2 - EPS_FP
                        if b3 < rem_lo:
                            if k < j:
                                ub_k_int[k] = sieve.int_F_over_u2_upper(a3, b3, rem_lo) * log_v_hi * (1.0 + 10.0 * EPS_FP)
                            else:
                                sw_lo = (rem_lo - b3) / b3 - EPS_FP
                                if sw_lo > 0.0:
                                    F_hi_w = (1.0 / EG_LO) * sieve.F_upper(sw_lo)
                                    tri_hi = (math.log(b2 / a2) / a2 - (1.0 / a2 - 1.0 / b2)) * (1.0 + 20.0 * EPS_FP)
                                    ub_k_int[k] = F_hi_w * tri_hi

                for k0 in range(max(2, int(0.03 / h)), j):
                    w0 = float(us[k0])
                    th_k0 = float(cum_min[k0 - 1])
                    if b1 + 3.0 * b2 > th_k0:
                        continue
                    rem0 = th_k0 - b1 - b2 - EPS_FP
                    s0 = rem0 / w0 - EPS_FP
                    if s0 <= 2.0:
                        continue
                    sub_hi = float(np.sum(ub_k_int[k0:j + 1]))
                    if sub_hi > 1e15:
                        continue
                    cand = (1.0 / EG_HI) * sieve.f_lower(s0) * log_v_lo / w0 * (1.0 - 10.0 * EPS_FP) - sub_hi
                    if cand > lb3_vint[j]:
                        lb3_vint[j] = cand

        for j0 in range(max(2, int(0.04 / h)), i):
            v0 = float(us[j0])
            th_v0 = float(np.min(th2_lo[i, :j0]))
            if b1 + v0 >= th_v0:
                continue
            s_v0 = (th_v0 - b1) / v0 - EPS_FP
            if s_v0 <= 0.0:
                continue
            ub_v0 = (1.0 / EG_LO) * sieve.F_upper(s_v0) * log_u_hi / v0 * (1.0 + 10.0 * EPS_FP)
            sub_lo = float(np.sum(lb3_vint[j0:i])) * log_u_lo * (1.0 - 10.0 * EPS_FP)
            cand = ub_v0 - sub_lo
            if cand < int3_hi[i]:
                int3_hi[i] = cand

    U_hi = float(np.sum(int3_hi[i0:i_stop]))
    if u_sw > mu:
        n_ext = 80
        ue = np.linspace(mu, u_sw, n_ext + 1)
        for m in range(n_ext):
            th_e = max(0.5, tha_box_lo(mode, float(ue[m]), float(ue[m + 1])))
            U_hi += sieve.int_F_over_u2_upper(float(ue[m]), float(ue[m + 1]), th_e)
        u_actual = u_sw
    else:
        u_actual = float(us[i_stop])

    Lp_lo = L0_lo - U_hi
    return u_actual, Lp_lo, L0_lo, u0


def main() -> None:
    verify_finite_N_identity()

    print("Building certified linear-sieve & Buchstab omega(t) tables (dt=ds=0.0002)...")
    sieve = CertifiedLinearSieve(ds=0.0002)
    om_cert = CertifiedBuchstabOmega(dt=0.0002, t_max=7.0)
    lo3, hi3 = om_cert.point_bounds(3.0)
    lo5, hi5 = om_cert.point_bounds(5.0)
    print(f"  Sanity check omega(3) in [{lo3:.6f}, {hi3:.6f}] (exact={(1.0 + math.log(2.0))/3.0:.6f})")
    print(f"  Sanity check omega(5) in [{lo5:.6f}, {hi5:.6f}]\n")

    # ------------------------------------------------------------------
    # THEOREM 1.1(a): PURE BOMBIERI-VINOGRADOV ONLY (theta = 1/2)
    # ------------------------------------------------------------------
    u_bv = 0.1740
    w_bv = 0.2820
    assert u_bv > 1.0 / 6.0  # z_* = N^{1/6} < N^{u_bv}
    om_w_lo, _ = om_cert.point_bounds(1.0 / w_bv)
    _, om_u_hi = om_cert.point_bounds(1.0 / u_bv)
    L_tot_bv = (om_w_lo / w_bv) * 4.0 * math.log(0.5 / u_bv - 1.0) * (1.0 - 10.0 * EPS_FP)
    SW_bv = 4.0 * (om_u_hi / u_bv - om_w_lo / w_bv) * (1.0 + 10.0 * EPS_FP)
    margin_bv = L_tot_bv - SW_bv
    # Also display the 1-line reduced inequality: (om(1/w)/w)*(1 + log(0.5/u - 1)) > om(1/u)/u
    lhs_1line = (om_w_lo / w_bv) * (1.0 + math.log(0.5 / u_bv - 1.0)) * (1.0 - 10.0 * EPS_FP)
    rhs_1line = (om_u_hi / u_bv) * (1.0 + 10.0 * EPS_FP)
    assert margin_bv > 0.04 and lhs_1line > rhs_1line
    print("=== THEOREM 1.1(a): PURE BOMBIERI-VINOGRADOV (theta = 1/2, ZERO KLOOSTERMANIA) ===")
    print(f"  u_sw = {u_bv:.4f} (> z_* = 1/6), varpi_BV = {w_bv:.4f} (1/varpi = {1.0/w_bv:.5f} < 3.55)")
    print(f"  1-line check: (om(1/w)/w)*(1+log(1/(2u)-1)) >= {lhs_1line:.6f} > om(1/u)/u <= {rhs_1line:.6f}")
    print(f"  L_total_lo = {L_tot_bv:.6f}, SW_hi = {SW_bv:.6f}, MARGIN = {margin_bv:+.6f} [CERTIFIED PASS]\n")

    # ------------------------------------------------------------------
    # THEOREM 1.1(b): GOLDBACH FULL ROUGH SET M*(0.3260) ==> J(k) << k^3.07
    # ------------------------------------------------------------------
    C_sw_gb_hi = certify_goldbach_Csw(sieve)
    assert C_sw_gb_hi < 3.4421
    w_gb = 0.3260
    u_gb_target = 0.2035
    assert u_gb_target > 25.0 / 128.0  # z_* = 0.1953125 < u_sw
    assert w_gb < 1.0 / 3.0 - 0.005    # strictly inside Lichtman Prop. 6.1 range [delta, 1/3 - delta/2]
    u_gb, Lp_gb, L0_gb, u0_gb = certified_Lp_3step('gb', u_gb_target, sieve, N_grid=180, refine_sub=2)
    Lc_gb = certified_L_comp('gb', w_gb, u_gb, sieve, om_cert, n_boxes=800)
    Sw_gb = certified_sw_upper(u_gb, w_gb, 3.4421, om_cert, n_boxes=800)
    margin_gb = Lp_gb + Lc_gb - Sw_gb
    assert margin_gb > 0.02
    print(f"\n=== THEOREM 1.1(b): GOLDBACH M*({w_gb:.4f}) ==> J(k) << k^{1.0/w_gb:.5f} (k^3.07) ===")
    print(f"  Prime 3-step (N_grid=180, sub=2, u0={u0_gb:.6f}, L0_lo={L0_gb:.6f}):")
    print(f"  u_sw = {u_gb:.6f} (> z_* = 0.1953125), C_sw_hi = 3.4421 (> {C_sw_gb_hi:.6f})")
    print(f"  L_prime_lo = {Lp_gb:.6f}, L_comp_lo = {Lc_gb:.6f}, SW_hi = {Sw_gb:.6f}")
    print(f"  CERTIFIED MARGIN = {margin_gb:+.6f} (> 0.02) [CERTIFIED PASS]\n")

    # ------------------------------------------------------------------
    # THEOREM 1.1(c): FIXED SHIFT FULL ROUGH SET M*(0.3370) ==> J^(2h)(k) <<_h k^2.97 < k^3
    # ------------------------------------------------------------------
    w_tw = 0.3370
    assert w_tw > 1.0 / 3.0  # 3 * w_tw = 1.011 > 1 ==> BOTH n and n+2h are in P_2!
    u_tw_target = 182 * (0.25 / 220.0)  # Exact grid node 0.20681818... > 0.2000 = z_*!
    assert u_tw_target > 0.2000
    u_tw, Lp_tw, L0_tw, u0_tw = certified_Lp_3step('twin', u_tw_target, sieve, N_grid=220, refine_sub=2)
    Lc_tw = certified_L_comp('twin', w_tw, u_tw, sieve, om_cert, n_boxes=800)
    Sw_tw = certified_sw_upper(u_tw, w_tw, 10.0 / 3.0, om_cert, n_boxes=800)
    margin_tw = Lp_tw + Lc_tw - Sw_tw
    assert margin_tw > 0.02
    print(f"=== THEOREM 1.1(c): FIXED SHIFT M*({w_tw:.4f}) ==> J^(2h)(k) <<_h k^{1.0/w_tw:.5f} (k^2.97 < k^3!) ===")
    print(f"  Prime 3-step (N_grid=220, sub=2, u0={u0_tw:.6f}, L0_lo={L0_tw:.6f}):")
    print(f"  u_sw = {u_tw:.6f} (> z_* = 0.200000), C_sw = 10/3 (Pascadi Prop. 5.2 on <=1/3, Q3=1 on [1/3, 0.337])")
    print(f"  L_prime_lo = {Lp_tw:.6f}, L_comp_lo = {Lc_tw:.6f}, SW_hi = {Sw_tw:.6f}")
    print(f"  CERTIFIED MARGIN = {margin_tw:+.6f} (> 0.02) [CERTIFIED PASS]")
    print(f"  P2-P2 property: 3 * {w_tw:.4f} = {3.0 * w_tw:.4f} > 1 ==> n in P_2 AND n + 2h in P_2!\n")

    print("================ FINAL CERTIFIED SUMMARY FOR THEOREM 1.1 ================")
    print(f"  Theorem 1.1(a) Pure BV only:      varpi = {w_bv:.4f}  ==>  J(k), J^(2h)(k) << k^3.55  (margin {margin_bv:+.6f})")
    print(f"  Theorem 1.1(b) Goldbach M*(w):    varpi = {w_gb:.4f}  ==>  J(k)            << k^3.07  (margin {margin_gb:+.6f})")
    print(f"  Theorem 1.1(c) Fixed-shift M*(w): varpi = {w_tw:.4f}  ==>  J^(2h)(k)       << k^2.97  (margin {margin_tw:+.6f})")


if __name__ == "__main__":
    main()
