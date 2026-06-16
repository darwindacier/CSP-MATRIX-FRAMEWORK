"""
compute_comparison.py — Paper 4, Task T3

Computational comparison: matrix null-space solve vs closed form (when it exists)
and dense vs sparse solver for large i.

Outputs:
  - comparison_table.csv
  - fig_time_vs_i.png (300 dpi)
"""
import os
import sys
import time
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from csp_matrix_framework import CSPMatrixModel, afi_closed_form
from csp_hybrid import CSPHybridModel
from csp_classic2_matrix import CSPClassic2MatrixModel

Q = 1000.0
REPS = 5


def time_matrix_model(i, f, p, k, reps=REPS):
    t0 = time.time()
    for _ in range(reps):
        m = CSPMatrixModel(i=i, f=f, p_prime=p, k=k, lot_size=Q)
        _ = m.afi
    return (time.time() - t0) / reps


def time_closed_form(i, f, p, k, reps=REPS):
    t0 = time.time()
    for _ in range(reps):
        _ = afi_closed_form(i, f, p, k)
    return (time.time() - t0) / reps


def time_sparse_model(i, f, p, k, reps=REPS):
    """Sparse eigenvalue solve using scipy.sparse."""
    from scipy.sparse import csr_matrix
    from scipy.sparse.linalg import eigs

    t_build = 0.0
    t_solve = 0.0
    for _ in range(reps):
        t0 = time.time()
        p_obj = CSPMatrixModel(i=i, f=f, p_prime=p, k=k, lot_size=Q)
        # Rebuild sparse matrix
        P = p_obj.pi  # dummy to force build? No, need to access internal matrix
        # Let's rebuild manually for fair timing
        from csp_matrix_framework import build_transition_matrix
        P_dense, _ = build_transition_matrix(i, f, p, k)
        P_sparse = csr_matrix(P_dense.T - np.eye(P_dense.shape[0]))
        t_build += (time.time() - t0)

        t0 = time.time()
        # Find null vector of sparse matrix: smallest singular value vector
        # or eigenvector of P^T with eigenvalue 1
        P_sparse_T = csr_matrix(P_dense.T)
        vals, vecs = eigs(P_sparse_T, k=1, sigma=1.0)
        pi = np.real(vecs[:, 0])
        pi = pi / pi.sum()
        t_solve += (time.time() - t0)
    return (t_build + t_solve) / reps


def run_comparison():
    print("=" * 80)
    print("COMPUTATIONAL COMPARISON: matrix vs closed form")
    print("=" * 80)

    scenarios = [
        ("CSP-1", 0, 20, 0.10, 0.05),
        ("CSP-2", 1, 20, 0.10, 0.05),
        ("CSP-3", 2, 20, 0.10, 0.05),
        ("CSP-1", 0, 100, 0.10, 0.05),
        ("CSP-2", 1, 100, 0.10, 0.05),
        ("CSP-3", 2, 100, 0.10, 0.05),
    ]

    rows = []
    print(f"  {'plan':>8} {'i':>4} {'f':>5} {'p':>5} | {'t_mat_ms':>10} {'t_cf_ms':>10} {'err_afi':>12} | note")
    for (name, k, i, f, p) in scenarios:
        t_mat = time_matrix_model(i, f, p, k, reps=REPS) * 1000
        t_cf = time_closed_form(i, f, p, k, reps=1000) * 1000
        m = CSPMatrixModel(i=i, f=f, p_prime=p, k=k, lot_size=Q)
        cf = afi_closed_form(i, f, p, k)
        err = abs(m.afi - cf)
        note = "closed form exists"
        print(f"  {name:>8} {i:>4} {f:>5.2f} {p:>5.3f} | {t_mat:>10.3f} {t_cf:>10.3f} {err:>12.2e} | {note}")
        rows.append({
            "plan": name, "i": i, "f": f, "p_prime": p, "k": k,
            "t_matrix_ms": round(t_mat, 4),
            "t_closed_ms": round(t_cf, 4),
            "err_afi": f"{err:.2e}",
            "note": note,
        })

    # Cases where ONLY matrix applies
    only_matrix = [
        ("CSP-4", 3, 20, 0.10, 0.05),
        ("Hybrid-3", 3, 20, 0.10, 0.05),
        ("CSP-2-classic", None, 20, 0.10, 0.05),
    ]
    print()
    for (name, k, i, f, p) in only_matrix:
        if name == "CSP-2-classic":
            t_mat = time.time()
            for _ in range(REPS):
                m = CSPClassic2MatrixModel(i=i, f=f, p_prime=p, lot_size=Q)
                _ = m.afi
            t_mat = (time.time() - t_mat) / REPS * 1000
        elif name == "Hybrid-3":
            t_mat = time.time()
            for _ in range(REPS):
                m = CSPHybridModel(i=i, f=f, p_prime=p, k=3,
                                   revert_on_defect=[False, False, True], lot_size=Q)
                _ = m.afi
            t_mat = (time.time() - t_mat) / REPS * 1000
        else:
            t_mat = time_matrix_model(i, f, p, k, reps=REPS) * 1000
        print(f"  {name:>14} {i:>4} {f:>5.2f} {p:>5.3f} | {t_mat:>10.3f} {'N/A':>10} {'N/A':>12} | matrix only")
        rows.append({
            "plan": name, "i": i, "f": f, "p_prime": p, "k": k,
            "t_matrix_ms": round(t_mat, 4),
            "t_closed_ms": "N/A",
            "err_afi": "N/A",
            "note": "matrix only",
        })

    csv_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "comparison_table.csv")
    with open(csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["plan", "i", "f", "p_prime", "k",
                                                "t_matrix_ms", "t_closed_ms", "err_afi", "note"])
        writer.writeheader()
        writer.writerows(rows)
    print(f"\nCSV saved: {csv_path}")

    # Dense vs sparse timing vs i
    print("\n" + "=" * 80)
    print("DENSE vs SPARSE solve time vs i")
    print("=" * 80)
    i_vals = [10, 20, 50, 100, 150, 200, 300]
    f, p, k = 0.10, 0.05, 3
    dense_times = []
    sparse_times = []

    for i in i_vals:
        td = time_matrix_model(i, f, p, k, reps=3) * 1000
        dense_times.append(td)
        try:
            ts = time_sparse_model(i, f, p, k, reps=3) * 1000
        except Exception as e:
            ts = np.nan
            print(f"  Sparse failed at i={i}: {e}")
        sparse_times.append(ts)
        print(f"  i={i:>3}  dense={td:>10.3f} ms  sparse={ts:>10.3f} ms")

    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(i_vals, dense_times, 'o-', label='Dense null_space')
    ax.plot(i_vals, sparse_times, 's-', label='Sparse eigs')
    ax.set_xlabel('Clearance number $i$')
    ax.set_ylabel('Time per solve (ms)')
    ax.set_title(f"Dense vs sparse solve (k={k}, f={f}, p'={p})")
    ax.legend()
    ax.grid(True, ls='--', alpha=0.5)
    fig.tight_layout()
    fig_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "fig_time_vs_i.png")
    fig.savefig(fig_path, dpi=300)
    print(f"Figure saved: {fig_path}")
    plt.close(fig)


if __name__ == "__main__":
    run_comparison()
