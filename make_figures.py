"""
make_figures.py — Paper 4/6 (added 2026-06-12)

Regenerates the two result figures so they are reproducible and consistent with
the corrected optimisation study:

  fig_etc_heatmap.png  : ETC landscape in the (i,f) plane for CSP-4, shown in
                         BOTH regimes -- sampling (p'=0.03, optimum at the
                         minimal-sampling corner) and full inspection
                         (p'=0.05, optimum on the f=1 edge).  Threshold
                         p* = c_ins/(c_esc-c_rew) = 1/30.
  fig_sensitivity.png  : optimal ETC of CSP-4, Hybrid-3 and CSP-2-classic as
                         each cost parameter is varied by +/-50% (p'=0.03,
                         sampling regime), showing that the hybrid stays
                         marginally below CSP-4 throughout.

(The state-transition diagram fig_state_graph.png is structural and is not
regenerated here.)
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import minimize_scalar

from csp_matrix_framework import CSPMatrixModel
from csp_hybrid import CSPHybridModel
from csp_classic2_matrix import CSPClassic2MatrixModel

HERE = os.path.dirname(os.path.abspath(__file__))
Q = 1000.0
C_INS, C_ESC, C_REJ, C_REW = 1.0, 50.0, 500.0, 20.0
P_STAR = C_INS / (C_ESC - C_REW)
F_BOUNDS = (0.01, 1.0)


def etc_grid(p, i_vals, f_vals, k=3):
    Z = np.zeros((len(f_vals), len(i_vals)))
    for a, f in enumerate(f_vals):
        for b, i in enumerate(i_vals):
            m = CSPMatrixModel(i=int(i), f=float(f), p_prime=p, k=k, lot_size=Q)
            Z[a, b] = m.expected_total_cost(C_INS, C_ESC, C_REJ, C_REW)
    return Z


def heatmap():
    f_vals = np.linspace(0.01, 1.0, 60)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    # Left: sampling regime, optimum at i=1 corner (i up to 60 suffices).
    # Right: full-inspection regime, optimum at f=1 with i unbounded; the i-range
    # must reach far enough (i up to 200) for the f=1 edge to become the minimum,
    # otherwise the displayed min is the grid-boundary artefact we are warning about.
    panels = [(axes[0], 0.03, np.arange(1, 61), "Sampling regime ($p'=0.03<p^*$)"),
              (axes[1], 0.05, np.arange(1, 201, 2), "Full-inspection regime ($p'=0.05>p^*$)")]
    for ax, p, i_vals, tag in panels:
        Z = etc_grid(p, i_vals, f_vals)
        im = ax.pcolormesh(i_vals, f_vals, Z, shading="auto", cmap="viridis")
        # global minimum on the grid
        a, b = np.unravel_index(np.argmin(Z), Z.shape)
        ax.plot(i_vals[b], f_vals[a], "r*", ms=16, mec="white",
                label=f"min ETC={Z[a,b]:.0f}")
        ax.set_xlabel("Clearance number $i$")
        ax.set_ylabel("Sampling fraction $f$")
        ax.set_title(tag)
        ax.legend(loc="upper right")
        fig.colorbar(im, ax=ax, label="ETC")
    fig.suptitle(f"CSP-4 expected-total-cost landscape "
                 f"($k=3$; threshold $p^*=c_{{ins}}/(c_{{esc}}-c_{{rew}})=1/30$)")
    fig.tight_layout()
    out = os.path.join(HERE, "fig_etc_heatmap.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("saved", out)


def optimise(model_cls, p, costs, i_max=60, **kw):
    best = np.inf
    for i in range(1, i_max + 1):
        def obj(f):
            m = model_cls(i=i, f=f, p_prime=p, lot_size=Q, **kw)
            return m.expected_total_cost(*costs)
        r = minimize_scalar(obj, bounds=F_BOUNDS, method="bounded")
        best = min(best, float(r.fun))
    return best


def sensitivity():
    p = 0.03
    mult = np.linspace(0.5, 1.5, 11)
    base = {"c_ins": C_INS, "c_esc": C_ESC, "c_rej": C_REJ, "c_rew": C_REW}
    params = [("c_ins", "Inspection cost"),
              ("c_esc", "Escape cost"),
              ("c_rej", "Reversion cost")]
    plans = [("CSP-4", CSPMatrixModel, dict(k=3)),
             ("Hybrid-3", CSPHybridModel, dict(k=3, revert_on_defect=[False, False, True])),
             ("CSP-2-classic", CSPClassic2MatrixModel, dict())]

    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    for ax, (key, title) in zip(axes, params):
        for name, cls, kw in plans:
            ys = []
            for mm in mult:
                c = dict(base); c[key] = base[key] * mm
                costs = (c["c_ins"], c["c_esc"], c["c_rej"], c["c_rew"])
                ys.append(optimise(cls, p, costs, **kw))
            ax.plot(mult, ys, "o-", ms=4, label=name)
        ax.axvline(1.0, ls="--", color="grey", alpha=0.7)
        ax.set_xlabel("Cost multiplier")
        ax.set_ylabel("Optimal ETC")
        ax.set_title(title)
        ax.grid(True, ls="--", alpha=0.4)
    axes[0].legend(fontsize=8)
    fig.suptitle(f"Sensitivity of optimal ETC to $\\pm50\\%$ cost variation "
                 f"($p'=0.03$, sampling regime)")
    fig.tight_layout()
    out = os.path.join(HERE, "fig_sensitivity.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("saved", out)


if __name__ == "__main__":
    print(f"p* = {P_STAR:.5f}")
    heatmap()
    sensitivity()
