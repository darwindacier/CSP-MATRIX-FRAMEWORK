"""
csp_hybrid.py — Paper 4, Task T2 (part 2)

Non-standard hybrid verification plans.

Example hybrid (used in the paper):
  k=3 verification stages, but only the LAST stage triggers a revert on defect.
  V_1 and V_2: on defect -> advance to next V (never revert).
  V_3: on defect -> revert to S_0 (standard).

General rule per V_j:
  - revert_on_defect[j] = True  => p -> S_0
  - revert_on_defect[j] = False => p -> V_{j+1} (or M if j is last)
  - conforming always advances (q -> V_{j+1} or M).
"""
import numpy as np
from scipy.linalg import null_space

Q = 1000.0


def build_transition_matrix_hybrid(i, f, p_prime, k, revert_on_defect):
    """
    Build transition matrix for a hybrid k-verification plan.

    Parameters
    ----------
    i, f, p_prime, k : same as build_transition_matrix
    revert_on_defect : list/tuple of length k of bool
        revert_on_defect[j] = True  => V_{j+1} reverts on defect.
    """
    assert len(revert_on_defect) == k
    p = p_prime
    q = 1.0 - p
    n = i + 1 + k
    P = np.zeros((n, n))

    S = list(range(0, i))
    M = i
    V = list(range(i + 1, i + 1 + k))

    # Screening (standard)
    for j in range(i):
        P[S[j], S[0]] += p
        dest = S[j + 1] if j + 1 < i else M
        P[S[j], dest] += q

    # Sampling (standard)
    P[M, M] += 1.0 - f * p
    P[M, (S[0] if k == 0 else V[0])] += f * p

    # Verification (hybrid)
    for j in range(k):
        if revert_on_defect[j]:
            P[V[j], S[0]] += p
        else:
            dest = V[j + 1] if j + 1 < k else M
            P[V[j], dest] += p
        dest = V[j + 1] if j + 1 < k else M
        P[V[j], dest] += q

    return P, {'S': S, 'M': M, 'V': V}


class CSPHybridModel:
    def __init__(self, i=50, f=0.10, p_prime=0.02, k=3,
                 revert_on_defect=None, lot_size=1000):
        self.i = int(max(1, round(i)))
        self.f = float(max(1e-4, min(1.0, f)))
        self.p_prime = float(p_prime)
        self.k = int(max(0, k))
        self.lot_size = float(lot_size)
        if revert_on_defect is None:
            # Default: standard plan (all revert on defect)
            revert_on_defect = [True] * self.k
        self.revert_on_defect = list(revert_on_defect)
        self._solve()

    def _solve(self):
        p = self.p_prime
        P, idx = build_transition_matrix_hybrid(
            self.i, self.f, p, self.k, self.revert_on_defect)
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

        S, M, V = idx['S'], idx['M'], idx['V']
        self.afi = pi[S].sum() + self.f * pi[M] + (pi[V].sum() if V else 0.0)
        self.aoq = p * (1.0 - self.afi)
        if self.k == 0:
            trans_rate = self.f * p * pi[M]
        else:
            # Reverts come only from V_j where revert_on_defect[j] is True
            trans_rate = p * sum(pi[V[j]] for j in range(self.k)
                                 if self.revert_on_defect[j])
        self.n_inspected = self.afi * self.lot_size
        self.n_escaped = self.aoq * self.lot_size
        self.n_found = p * self.afi * self.lot_size
        self.transition_rate = trans_rate * self.lot_size

    def expected_total_cost(self, c_ins=1.0, c_esc=50.0, c_rej=500.0, c_rew=20.0):
        return (c_ins * self.n_inspected + c_esc * self.n_escaped
                + c_rej * self.transition_rate + c_rew * self.n_found)


def demo():
    """Compare the hybrid "only-last-reverts" plan with standard CSP-3 and CSP-4."""
    from csp_matrix_framework import CSPMatrixModel

    print("=" * 80)
    print("HYBRID PLAN DEMO: only V_3 reverts on defect (V_1,V_2 never revert)")
    print("=" * 80)

    scenarios = [
        (10, 0.10, 0.05),
        (20, 0.15, 0.03),
        (8,  0.20, 0.08),
    ]

    print(f"  {'i':>3} {'f':>5} {'p':>5} | {'plan':>12} | {'AFI':>10} {'AOQ':>10} {'N_trans':>10} {'ETC':>10}")
    for (i, f, p) in scenarios:
        # Standard CSP-3 (k=2)
        m3 = CSPMatrixModel(i=i, f=f, p_prime=p, k=2, lot_size=Q)
        etc3 = m3.expected_total_cost()
        print(f"  {i:>3} {f:>5.2f} {p:>5.3f} | {'CSP-3':>12} | {m3.afi:>10.6f} {m3.aoq:>10.6f} {m3.transition_rate:>10.3f} {etc3:>10.2f}")

        # Standard CSP-4 (k=3)
        m4 = CSPMatrixModel(i=i, f=f, p_prime=p, k=3, lot_size=Q)
        etc4 = m4.expected_total_cost()
        print(f"  {i:>3} {f:>5.2f} {p:>5.3f} | {'CSP-4':>12} | {m4.afi:>10.6f} {m4.aoq:>10.6f} {m4.transition_rate:>10.3f} {etc4:>10.2f}")

        # Hybrid: k=3, only last reverts
        hy = CSPHybridModel(i=i, f=f, p_prime=p, k=3,
                            revert_on_defect=[False, False, True], lot_size=Q)
        etchy = hy.expected_total_cost()
        print(f"  {i:>3} {f:>5.2f} {p:>5.3f} | {'Hybrid-3':>12} | {hy.afi:>10.6f} {hy.aoq:>10.6f} {hy.transition_rate:>10.3f} {etchy:>10.2f}")
        print()

    print("=" * 80)


if __name__ == "__main__":
    demo()
