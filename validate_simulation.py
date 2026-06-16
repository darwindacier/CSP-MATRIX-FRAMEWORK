"""
validate_simulation.py — Paper 4/6 (added 2026-06-12)

Multi-seed Monte Carlo validation of the matrix framework for the plans whose
closed form is FIRST derived in this paper (CSP-4 = k3, CSP-5 = k4).  Replaces
the earlier single-seed "<1%" check with a proper 30-seed 95% confidence
interval, and reports the standardised gap |matrix - sim_mean| / CI_halfwidth.

The matrix AFI / N_trans are the closed-form values implied by
Propositions 1-4 (general k); the simulation is an independent cross-check.
Writes validation_montecarlo.csv.
"""
import os
import csv
import numpy as np
from csp_matrix_framework import CSPMatrixModel, simulate_plan

Q = 1000.0
N_UNITS = 1_000_000
N_SEEDS = 30


def ci_validate(i, f, p, k, n_units=N_UNITS, n_seeds=N_SEEDS):
    m = CSPMatrixModel(i=i, f=f, p_prime=p, k=k, lot_size=Q)
    afis, ntrs = [], []
    for s in range(n_seeds):
        sim = simulate_plan(i, f, p, k=k, lot_size=Q, n_units=n_units, seed=1000 + s)
        afis.append(sim["afi"])
        ntrs.append(sim["n_trans"])
    afis, ntrs = np.array(afis), np.array(ntrs)

    def stats(arr, matrix_val):
        mean = arr.mean()
        hw = 1.96 * arr.std(ddof=1) / np.sqrt(len(arr))   # 95% CI half-width
        z = abs(matrix_val - mean) / hw if hw > 0 else float("nan")
        return mean, hw, z

    a_mean, a_hw, a_z = stats(afis, m.afi)
    n_mean, n_hw, n_z = stats(ntrs, m.transition_rate)
    return {
        "plan": {3: "CSP-4", 4: "CSP-5"}.get(k, f"k={k}"),
        "i": i, "f": f, "p_prime": p, "k": k,
        "afi_matrix": round(m.afi, 6),
        "afi_sim_mean": round(a_mean, 6), "afi_ci95": round(a_hw, 6), "afi_z": round(a_z, 2),
        "ntr_matrix": round(m.transition_rate, 4),
        "ntr_sim_mean": round(n_mean, 4), "ntr_ci95": round(n_hw, 4), "ntr_z": round(n_z, 2),
    }


def main():
    # Diverse parameter coverage (R2/R4): p in {0.01,0.03,0.05,0.10},
    # i in {5,10,20,50}, f in {0.05,0.10,0.20}, for CSP-4 (k=3) and CSP-5 (k=4).
    scenarios = [(5, 0.20, 0.01, 3), (20, 0.10, 0.03, 3), (50, 0.05, 0.03, 3),
                 (10, 0.10, 0.05, 3), (20, 0.20, 0.10, 3),
                 (5, 0.20, 0.01, 4), (20, 0.10, 0.03, 4), (50, 0.05, 0.03, 4),
                 (10, 0.10, 0.05, 4), (20, 0.20, 0.10, 4)]
    rows = [ci_validate(*sc) for sc in scenarios]
    print(f"Multi-seed MC validation ({N_SEEDS} seeds x {N_UNITS:,} units, 95% CI)")
    print(f"{'plan':>6} {'i':>3} {'f':>5} {'p':>5} | "
          f"{'AFI_mat':>9} {'AFI_sim':>9} {'CI95':>8} {'z':>5} | "
          f"{'Ntr_mat':>8} {'Ntr_sim':>8} {'CI95':>7} {'z':>5}")
    for r in rows:
        print(f"{r['plan']:>6} {r['i']:>3} {r['f']:>5.2f} {r['p_prime']:>5.3f} | "
              f"{r['afi_matrix']:>9.6f} {r['afi_sim_mean']:>9.6f} {r['afi_ci95']:>8.6f} {r['afi_z']:>5.2f} | "
              f"{r['ntr_matrix']:>8.4f} {r['ntr_sim_mean']:>8.4f} {r['ntr_ci95']:>7.4f} {r['ntr_z']:>5.2f}")
    print("\n(z = |matrix - sim_mean| / CI_halfwidth; z<1 means the closed form "
          "lies inside the 95% CI)")

    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "validation_montecarlo.csv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print(f"CSV saved: {path}")


if __name__ == "__main__":
    main()
