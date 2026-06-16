"""
sensitivity_crej.py — Paper 4/6 (added 2026-06-12)

Honest reframing of the hybrid "only-last-reverts" advantage.

Under the base linear cost the hybrid's OPTIMISED total-cost advantage over
standard CSP-4 is small (<1%), because the cost-optimal design pushes the plan
to a corner (minimal sampling or full inspection) where reversions are rare.
The hybrid mechanism -- cutting the reversion rate by ~50-65% -- only pays off
in TOTAL COST when a reversion to 100% screening is expensive.

This script optimises CSP-4 and Hybrid-3 in (i,f) for a sweep of the reversion
cost c_rej and reports the optimised-cost saving, demonstrating that the
hybrid's economic value scales with c_rej.  Writes sensitivity_crej.csv.
"""
import os
import csv
from scipy.optimize import minimize_scalar
from csp_matrix_framework import CSPMatrixModel
from csp_hybrid import CSPHybridModel

Q = 1000.0
C_INS, C_ESC, C_REW = 1.0, 50.0, 20.0
I_MAX = 100
F_BOUNDS = (0.01, 1.0)


def optimise(model_cls, p, c_rej, **kw):
    C = (C_INS, C_ESC, c_rej, C_REW)
    best = None
    for i in range(1, I_MAX + 1):
        def obj(f):
            m = model_cls(i=i, f=f, p_prime=p, lot_size=Q, **kw)
            return m.expected_total_cost(*C)
        r = minimize_scalar(obj, bounds=F_BOUNDS, method="bounded")
        if best is None or r.fun < best["etc"]:
            m = model_cls(i=i, f=float(r.x), p_prime=p, lot_size=Q, **kw)
            best = {"i": i, "f": float(r.x), "etc": float(r.fun),
                    "n_trans": m.transition_rate}
    return best


def main():
    p = 0.03                      # sampling regime (p < p* = 1/30)
    c_rej_values = [100, 500, 1000, 2000, 5000, 10000, 20000]
    rows = []
    print(f"Hybrid-3 vs CSP-4 optimised-cost saving vs reversion cost (p={p})")
    print(" c_rej | CSP-4 ETC | Hyb ETC | saving% | Ntr CSP-4 | Ntr Hyb | Ntr cut%")
    for c_rej in c_rej_values:
        c4 = optimise(CSPMatrixModel, p, c_rej, k=3)
        hy = optimise(CSPHybridModel, p, c_rej, k=3,
                      revert_on_defect=[False, False, True])
        saving = 100 * (c4["etc"] - hy["etc"]) / c4["etc"]
        ntr_cut = 100 * (c4["n_trans"] - hy["n_trans"]) / c4["n_trans"]
        rows.append({"c_rej": c_rej, "etc_csp4": round(c4["etc"], 2),
                     "etc_hybrid": round(hy["etc"], 2),
                     "saving_pct": round(saving, 2),
                     "ntr_csp4": round(c4["n_trans"], 4),
                     "ntr_hybrid": round(hy["n_trans"], 4),
                     "ntr_cut_pct": round(ntr_cut, 1)})
        print(f" {c_rej:>6}| {c4['etc']:9.2f} | {hy['etc']:8.2f} | {saving:6.2f}% |"
              f" {c4['n_trans']:9.4f} | {hy['n_trans']:7.4f} | {ntr_cut:6.1f}%")

    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "sensitivity_crej.csv")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print(f"\nCSV saved: {path}")


if __name__ == "__main__":
    main()
