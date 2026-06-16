"""
csp_classic2_matrix.py — Paper 4, Task T2 (part 3)

Classical CSP-2 (MIL-STD-1235, Dodge & Torrey 1951) as a finite Markov chain
by EXTENDING the state space with ALERT states A_0..A_{i-1}.

Rule (single level, clearance i, sampling fraction f):
  - Screening S_0..S_{i-1}: identical to the k-verification framework.
  - Sampling M: each unit is inspected w.p. f.
  - On a sampled defective: enter ALERT (state A_0).  Do NOT revert yet.
  - In alert: keep sampling.  If a SECOND sampled defective occurs before
    i sampled conforming units have accumulated, revert to S_0.
  - If i sampled conforming units pass without a second defect, clear alert
    and return to M.

State space (n = 2i + 1 states):
  S_0, ..., S_{i-1}  : 100% screening
  M                  : fractional sampling (normal)
  A_0, ..., A_{i-1}  : alert (counting sampled conforming units since 1st defect)

Transitions per produced unit (p = p', q = 1-p):
  S_j : p -> S_0,  q -> S_{j+1} (S_{i-1} -> M)
  M   : (1-fp) -> M,  fp -> A_0          [sampled defective opens alert]
  A_j : fp -> S_0   (2nd sampled defective -> revert)
        f q -> A_{j+1}  (sampled conforming -> advance; A_{i-1} -> M)
        1-f -> A_j      (not inspected -> stay in alert)
"""
import numpy as np
from scipy.linalg import null_space

Q = 1000.0


def build_transition_matrix_classic2(i, f, p_prime):
    """Return (P, idx) for classical CSP-2."""
    p = p_prime
    q = 1.0 - p
    n = 2 * i + 1
    P = np.zeros((n, n))

    S = list(range(0, i))
    M = i
    A = list(range(i + 1, 2 * i + 1))

    # Screening
    for j in range(i):
        P[S[j], S[0]] += p
        dest = S[j + 1] if j + 1 < i else M
        P[S[j], dest] += q

    # Sampling (normal)
    P[M, M] += 1.0 - f * p
    P[M, A[0]] += f * p

    # Alert states
    for j in range(i):
        # Sampled defective -> revert
        P[A[j], S[0]] += f * p
        # Not inspected -> stay in alert
        P[A[j], A[j]] += 1.0 - f
        # Sampled conforming -> advance or clear
        if j + 1 < i:
            P[A[j], A[j + 1]] += f * q
        else:
            P[A[j], M] += f * q

    return P, {'S': S, 'M': M, 'A': A}


class CSPClassic2MatrixModel:
    def __init__(self, i=50, f=0.10, p_prime=0.02, lot_size=1000):
        self.i = int(max(1, round(i)))
        self.f = float(max(1e-4, min(1.0, f)))
        self.p_prime = float(p_prime)
        self.lot_size = float(lot_size)
        self._solve()

    def _solve(self):
        p = self.p_prime
        P, idx = build_transition_matrix_classic2(self.i, self.f, p)
        ns = null_space(P.T - np.eye(P.shape[0]))
        if ns.shape[1] == 0:
            vals, vecs = np.linalg.eig(P.T)
            jstar = int(np.argmin(np.abs(vals - 1.0)))
            pi = np.real(vecs[:, jstar])
        else:
            pi = ns[:, 0]
        pi = pi / pi.sum()
        pi = np.clip(pi, 0.0, None)
        pi = pi / pi.sum()
        self.pi = pi

        S, M, A = idx['S'], idx['M'], idx['A']
        self.afi = pi[S].sum() + self.f * pi[M] + self.f * pi[A].sum()
        self.aoq = p * (1.0 - self.afi)
        # Reverts happen only from alert states on a sampled defective
        trans_rate = self.f * p * pi[A].sum()
        self.n_inspected = self.afi * self.lot_size
        self.n_escaped = self.aoq * self.lot_size
        self.n_found = p * self.afi * self.lot_size
        self.transition_rate = trans_rate * self.lot_size

    def expected_total_cost(self, c_ins=1.0, c_esc=50.0, c_rej=500.0, c_rew=20.0):
        return (c_ins * self.n_inspected + c_esc * self.n_escaped
                + c_rej * self.transition_rate + c_rew * self.n_found)


def validate_against_classic():
    """Validate matrix classical CSP-2 against ClassicCSPModel from Paper 3."""
    import sys
    import os
    # Relative path to Paper 3 directory
    paper3_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                              "..", "05_CSP_MultiPlan_Comparison")
    sys.path.insert(0, os.path.abspath(paper3_dir))
    from csp_classic_plans import ClassicCSPModel

    ok = True
    max_err = 0.0
    scenarios = [
        (10, 0.10, 0.05),
        (20, 0.15, 0.03),
        (8,  0.20, 0.08),
        (50, 0.05, 0.02),
        (5,  0.50, 0.10),
    ]

    print("=" * 80)
    print("VALIDATE CLASSIC CSP-2 MATRIX vs Paper 3 ClassicCSPModel")
    print("=" * 80)
    print(f"  {'i':>3} {'f':>5} {'p':>5} | {'AFI_mat':>10} {'AFI_cls':>10} | {'Ntr_mat':>10} {'Ntr_cls':>10} | {'err':>10} | flag")

    for (i, f, p) in scenarios:
        mat = CSPClassic2MatrixModel(i=i, f=f, p_prime=p, lot_size=Q)
        cls = ClassicCSPModel(i=i, f=f, p_prime=p, plan="CSP-2", lot_size=Q)

        err_afi = abs(mat.afi - cls.afi)
        err_ntr = abs(mat.transition_rate - cls.transition_rate)
        err = max(err_afi, err_ntr)
        max_err = max(max_err, err)

        flag = "OK" if err < 1e-6 else "FAIL"
        ok &= flag == "OK"
        print(f"  {i:>3} {f:>5.2f} {p:>5.3f} | {mat.afi:>10.6f} {cls.afi:>10.6f} | "
              f"{mat.transition_rate:>10.4f} {cls.transition_rate:>10.4f} | {err:>10.2e} | {flag}")

    print("=" * 80)
    print(f"MAX ERROR: {max_err:.2e}")
    print(f"OVERALL: {'ALL TESTS PASSED' if ok else 'SOME TESTS FAILED'}")
    print("=" * 80)
    return ok, max_err


if __name__ == "__main__":
    validate_against_classic()
