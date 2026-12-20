# -*- coding: utf-8 -*-
"""Exact computation of the 1D and 2D primorial-wheel Jacobsthal max-gap functions
j_1(P_r) and j_2(P_r) on Z / P_r Z for r = 1..8 (P_8 = 9,699,690), accompanying
jacobsthal_exponents v2.1.0.
"""
import math
import pathlib
import numpy as np


def compute_j1_j2(primes):
    P = 1
    for p in primes:
        P *= p
    free1 = np.ones(P, dtype=np.bool_)
    free2 = np.ones(P, dtype=np.bool_)
    for p in primes:
        free1[::p] = False
        if p == 2:
            free2[1::2] = False
        else:
            free2[1::p] = False
            free2[(p - 1)::p] = False
    idx1 = np.flatnonzero(free1)
    idx2 = np.flatnonzero(free2)
    gaps1 = np.diff(np.append(idx1, idx1[0] + P))
    gaps2 = np.diff(np.append(idx2, idx2[0] + P))
    j1 = int(np.max(gaps1))
    j2 = int(np.max(gaps2))
    wpos = int(np.argmax(gaps2))
    ws = int(idx2[wpos])
    we = int(idx2[wpos + 1] if wpos + 1 < len(idx2) else idx2[0] + P)
    return P, j1, j2, ws, we


def main():
    primes_all = [2, 3, 5, 7, 11, 13, 17, 19, 23]
    C2 = 0.6601618158468695
    lines = [
        "=== Exact Primorial-Wheel Jacobsthal Functions j_1(P_r) and j_2(P_r) (r = 1..8) ===",
        " r | p_r |      P_r  | j_1(P_r) | j_2(P_r) | mirror p_{r+1}^2-p_r-1 | Cramer p_r*log^2(p_r)/(2C_2) | worst j_2 gap",
    ]
    for r in range(1, 9):
        ps = primes_all[:r]
        pr, pr_next = ps[-1], primes_all[r]
        P, j1, j2, ws, we = compute_j1_j2(ps)
        mirror = pr_next * pr_next - pr - 1
        cramer = pr * (math.log(pr) ** 2) / (2.0 * C2) if pr >= 3 else 2.0
        assert j2 < mirror
        lines.append(
            f"{r:2d} | {pr:3d} | {P:9,d} | {j1:8d} | {j2:8d} | {mirror:22d} | {cramer:28.1f} | ({ws}..{we})"
        )
    out = "\n".join(lines) + "\n"
    pathlib.Path(__file__).with_name("verify_primorial_j2_output.txt").write_text(out, encoding="utf-8")
    print(out)


if __name__ == "__main__":
    main()
