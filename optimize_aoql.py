"""
optimize_aoql.py -- Paper 6, Phase 2 (added 2026-06-13)

Constrained economic design: minimise the four-component ETC subject to an
Average Outgoing Quality Limit (AOQ <= AOQL).  Unlike the unconstrained problem
(Proposition threshold), which is degenerate (corner solutions f->f_min or f=1),
the AOQL constraint yields INTERIOR optima (i*, f*) -- the practically relevant
fractional sampling plans.

All performance measures use the general-k closed form (Props 1-4), so the search
is fast and matrix-free.  AFI uses the machine-precision self-tested
afi_closed_form; N_trans uses Theorem 1 (N_trans = Q q^i pi_S0).
Writes aoql_optimization.csv.
"""
import os, csv
import numpy as np
from csp_matrix_framework import afi_closed_form

# base cost structure (same as the paper)
C_INS, C_ESC, C_REJ, C_REW = 1.0, 50.0, 500.0, 20.0
Q = 1000.0


def measures(i, f, p, k):
    """Closed-form AFI, AOQ, N_trans, ETC for CSP-(k+1)."""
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


def optimise(p, k, aoql, i_grid=range(1, 101), f_grid=None):
    if f_grid is None:
        f_grid = np.concatenate([np.linspace(0.005, 0.2, 80),
                                 np.linspace(0.2, 1.0, 80)])
    best = None
    for i in i_grid:
        for f in f_grid:
            afi, aoq, ntr, etc = measures(i, f, p, k)
            if aoq <= aoql + 1e-12:                  # feasible
                if best is None or etc < best["ETC"]:
                    best = {"k": k, "plan": f"CSP-{k+1}", "p": p, "AOQL": aoql,
                            "i": i, "f": round(float(f), 4),
                            "AFI": round(afi, 4), "AOQ": round(aoq, 4),
                            "Ntr": round(ntr, 4), "ETC": round(etc, 1)}
    return best


def main():
    # AOQL < p < p* (=1/30=0.0333) so the constraint binds in the sampling regime
    scenarios = [(0.02, 0.010), (0.02, 0.015),
                 (0.03, 0.015), (0.03, 0.020)]
    rows = []
    print(f"Constrained design: min ETC s.t. AOQ<=AOQL  (p*=1/30~0.0333; base costs)")
    print(f"{'plan':>6} {'p':>5} {'AOQL':>6} | {'i*':>3} {'f*':>6} "
          f"{'AFI':>7} {'AOQ':>7} {'Ntr':>7} {'ETC':>8} {'interior?':>9}")
    for (p, aoql) in scenarios:
        for k in (0, 1, 2, 3, 4):
            b = optimise(p, k, aoql)
            if b is None:
                continue
            interior = "yes" if (b["i"] > 1 and 0.005 < b["f"] < 1.0) else "no"
            b["interior"] = interior
            rows.append(b)
            print(f"{b['plan']:>6} {b['p']:>5.3f} {b['AOQL']:>6.3f} | "
                  f"{b['i']:>3} {b['f']:>6.3f} {b['AFI']:>7.4f} {b['AOQ']:>7.4f} "
                  f"{b['Ntr']:>7.4f} {b['ETC']:>8.1f} {interior:>9}")
        print()

    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "aoql_optimization.csv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print(f"CSV saved: {path}")


if __name__ == "__main__":
    main()
