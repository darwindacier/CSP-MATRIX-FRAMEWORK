"""
verify_aoql_theorem.py -- Paper 6 (added 2026-06-14)

Machine-precision check of Theorem (CSP-2 minimises cost under a binding AOQL).

For each verification depth k the sampling fraction f_k is set so that the AOQL
binds (AFI = A* = 1 - AOQL/p).  The theorem gives, with u = (1-q^i)/(p q^i),

    N_trans(0) = Q A* p / (1 + p u)
    N_trans(k) = Q A* p / (1 + p u + 1/(1 - q^k))      (k >= 1)
    ETC(k)     = K0 + c_rej * N_trans(k),  K0 independent of k,

and predicts the unique minimiser k = 1 (CSP-2).  We confirm the closed forms
against the matrix model / general-k measures, and that k=1 wins, across a grid
of regimes.  Prints PASS/FAIL.
"""
import numpy as np
from scipy.optimize import brentq
from csp_matrix_framework import afi_closed_form

C_INS, C_ESC, C_REJ, C_REW = 1.0, 50.0, 500.0, 20.0
Q = 1000.0
P_STAR = C_INS / (C_ESC - C_REW)          # 1/30


def measures(i, f, p, k):
    """Independent general-k closed form (same as optimize_aoql.py)."""
    q = 1.0 - p
    qi = q ** i
    afi = afi_closed_form(i, f, p, k)
    aoq = p * (1.0 - afi)
    if k == 0:
        pi_S0 = f * p / (f + (1.0 - f) * qi)
    else:
        qk = q ** k
        pi_S0 = f * p * (1.0 - qk) / (f * (1.0 - qk) + qi)
    n_trans = Q * qi * pi_S0
    n_found = p * afi * Q
    etc = C_INS * afi * Q + C_ESC * aoq * Q + C_REJ * n_trans + C_REW * n_found
    return afi, aoq, n_trans, etc


def ntrans_theorem(i, f_unused, p, k, astar):
    q = 1.0 - p
    u = (1.0 - q ** i) / (p * q ** i)
    den = 1.0 + p * u + (0.0 if k == 0 else 1.0 / (1.0 - q ** k))
    return Q * astar * p / den


def k0_theorem(p, astar):
    return Q * C_ESC * p + Q * (C_INS - p * (C_ESC - C_REW)) * astar


def main():
    regimes = [(0.02, 0.010, 100), (0.03, 0.020, 100), (0.02, 0.015, 80),
               (0.01, 0.005, 150), (0.025, 0.012, 120), (0.03, 0.015, 60)]
    max_err = 0.0
    all_ok = True
    print(f"p* = c_ins/(c_esc-c_rew) = {P_STAR:.5f}")
    print(f"{'p':>6}{'AOQL':>7}{'i':>5} | closed-form vs measures()  | argmin_k ETC")
    for (p, aoql, i) in regimes:
        assert aoql < p < P_STAR, "regime must satisfy AOQL < p < p*"
        astar = 1.0 - aoql / p
        etcs = {}
        worst = 0.0
        for k in range(6):
            f = brentq(lambda ff: afi_closed_form(i, ff, p, k) - astar, 1e-7, 1.0)
            _, _, ntr_m, etc_m = measures(i, f, p, k)
            ntr_t = ntrans_theorem(i, f, p, k, astar)
            etc_t = k0_theorem(p, astar) + C_REJ * ntr_t
            worst = max(worst, abs(ntr_m - ntr_t), abs(etc_m - etc_t))
            etcs[k] = etc_m
        max_err = max(max_err, worst)
        kbest = min(etcs, key=etcs.get)
        ok = (kbest == 1) and (worst < 1e-6)
        all_ok &= ok
        print(f"{p:>6.3f}{aoql:>7.3f}{i:>5} | max|err| = {worst:.2e}      | "
              f"k*={kbest} (CSP-{kbest+1})  {'OK' if ok else 'FAIL'}")
    print("-" * 64)
    print(f"max abs error closed-form vs model: {max_err:.3e}")
    print("OVERALL:", "ALL TESTS PASSED" if all_ok else "SOME TESTS FAILED")
    return all_ok


if __name__ == "__main__":
    main()
