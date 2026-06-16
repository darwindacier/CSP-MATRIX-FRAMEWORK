"""
optimize_matrix.py — Paper 4/6, Task T2  (REVISED 2026-06-12)

Grid search on (i, k) + Brent optimisation on f for the matrix framework.
Covers:
  (1) CSP-4 and CSP-5 (k=3,4; no closed form)
  (2) Hybrid non-standard plan (k=3, only last stage reverts)
  (3) Classical CSP-2 via state-space extension

KEY FIX over the previous version
---------------------------------
The grid on i now matches the text (i = 1..I_MAX, I_MAX = 100, *not* 60).
More importantly, under the 4-component LINEAR cost the optimum is ALWAYS a
corner solution -- there is no interior optimum.  Two regimes, separated by the
analytic threshold

        p* = c_ins / (c_esc - c_rew),                                   (T)

emerge from the per-unit trade-off "inspect one more unit vs. let it escape":
inspecting a sampled unit costs c_ins and, if defective (prob p), replaces an
escape (c_esc) by a rework (c_rew); hence inspection pays off iff
        c_ins < p (c_esc - c_rew)  <=>  p > p*.

  * p < p*  : escapes are cheap  -> sample as little as possible
              (i* = 1, f* -> lower bound).  GENUINE SAMPLING regime.
  * p > p*  : escapes dominate   -> inspect everything (f* = 1).  The CSP
              DEGENERATES to ~100% screening; the optimal i is UNBOUNDED, with
              ETC decreasing monotonically towards the full-screening asymptote
                    ETC_inf = Q (c_ins + p c_rew).                       (A)
              Any finite "i*" reported here is a grid-boundary ARTIFACT, not an
              optimum.

Therefore we no longer report a spurious finite i*; we classify the regime and,
in the degenerate regime, report the asymptote (A) instead of the grid edge.

Outputs: optimization_results.csv with optimal (i, f, k), AFI, AOQ, N_trans,
ETC, the regime label, and boundary flags.
"""
import os
import sys
import csv
import time
from scipy.optimize import minimize_scalar

# Relative imports from same directory
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from csp_matrix_framework import CSPMatrixModel
from csp_hybrid import CSPHybridModel
from csp_classic2_matrix import CSPClassic2MatrixModel

Q = 1000.0
C_INS, C_ESC, C_REJ, C_REW = 1.0, 50.0, 500.0, 20.0

I_MAX = 100                      # matches the text (was 60 -> caused false optima)
F_BOUNDS = (0.01, 1.0)
F_LO, F_HI = F_BOUNDS

# Analytic full-inspection threshold (T) and asymptote (A)
P_STAR = C_INS / (C_ESC - C_REW)


def etc_asymptote(p):
    """Full-screening (i -> inf) cost limit, eq. (A)."""
    return Q * (C_INS + p * C_REW)


def classify_regime(best, p):
    """Return (regime, i_at_bound, f_at_bound) for a best-dict."""
    f_hi = abs(best["f"] - F_HI) < 1e-3
    f_lo = abs(best["f"] - F_LO) < 1e-3
    i_hi = best["i"] >= I_MAX
    if f_hi:                         # full inspection
        return "full-inspection (i unbounded)", i_hi, True
    if f_lo and best["i"] == 1:
        return "minimal-sampling corner", False, True
    return ("interior" if not i_hi else "grid-edge (i unbounded)"), i_hi, f_lo


def optimize_csp_matrix(i_max, p_prime, model_cls, **model_kwargs):
    """Grid on i=1..i_max, Brent on f.  Returns the best dict (lowest ETC)."""
    k = model_kwargs.get('k', None)
    results = []
    for i in range(1, i_max + 1):
        def obj(f):
            m = model_cls(i=i, f=f, p_prime=p_prime, lot_size=Q, **model_kwargs)
            return m.expected_total_cost(C_INS, C_ESC, C_REJ, C_REW)

        res = minimize_scalar(obj, bounds=F_BOUNDS, method="bounded")
        if res.success:
            f_opt = float(res.x)
            cost = float(res.fun)
            m_opt = model_cls(i=i, f=f_opt, p_prime=p_prime, lot_size=Q, **model_kwargs)
            results.append({
                "i": i,
                "f": round(f_opt, 6),
                "k": k,
                "afi": round(m_opt.afi, 8),
                "aoq": round(m_opt.aoq, 8),
                "n_trans": round(m_opt.transition_rate, 6),
                "etc": round(cost, 4),
            })
    if not results:
        return None
    return min(results, key=lambda x: x["etc"])


def run_optimization(p_prime_values):
    """Run optimizer for all plan variants and p' values."""
    all_rows = []
    header = ["plan", "p_prime", "i", "f", "k", "afi", "aoq", "n_trans",
              "etc", "regime", "etc_asymptote", "i_at_bound", "time_sec"]

    print(f"Full-inspection threshold p* = c_ins/(c_esc-c_rew) = {P_STAR:.5f}")
    print("(p < p*  -> sampling regime;  p > p*  -> full-inspection / degenerate)\n")

    plan_specs = [
        ("CSP-4",          CSPMatrixModel,        dict(k=3)),
        ("CSP-5",          CSPMatrixModel,        dict(k=4)),
        ("Hybrid-3",       CSPHybridModel,        dict(k=3, revert_on_defect=[False, False, True])),
        ("CSP-2-classic",  CSPClassic2MatrixModel, dict()),
    ]

    for p_prime in p_prime_values:
        reg_tag = "SAMPLING" if p_prime < P_STAR else "FULL-INSPECTION"
        print(f"--- p' = {p_prime}   ({reg_tag}, asymptote={etc_asymptote(p_prime):.1f}) ---")
        for plan, cls, kw in plan_specs:
            t0 = time.time()
            best = optimize_csp_matrix(I_MAX, p_prime, cls, **kw)
            t1 = time.time()
            if not best:
                continue
            regime, i_bound, _ = classify_regime(best, p_prime)
            row = {"plan": plan, "p_prime": p_prime, **best,
                   "regime": regime,
                   "etc_asymptote": round(etc_asymptote(p_prime), 4) if i_bound else "",
                   "i_at_bound": int(i_bound),
                   "time_sec": round(t1 - t0, 3)}
            all_rows.append(row)
            edge = "  <-- i at grid edge (artefact)" if i_bound else ""
            print(f"  {plan:>13}: i={best['i']:>3} f={best['f']:.4f} "
                  f"AFI={best['afi']:.4f} Ntr={best['n_trans']:.3f} "
                  f"ETC={best['etc']:.2f} [{regime}]{edge}")
        print()

    csv_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "optimization_results.csv")
    with open(csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=header)
        writer.writeheader()
        writer.writerows(all_rows)
    print(f"CSV saved: {csv_path}")
    return all_rows


if __name__ == "__main__":
    # Bracket the threshold p* = 0.0333 to expose the regime change.
    p_values = [0.02, 0.03, 0.04, 0.05, 0.08, 0.10]
    run_optimization(p_values)
