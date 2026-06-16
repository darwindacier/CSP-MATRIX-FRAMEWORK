"""
A matrix-analytic framework for economic design of CSP-k continuous sampling
plans (Paper 4).

CSP-1, CSP-2, CSP-3 and any k-stage-verification plan CSP-(k+1) are special cases
of a single finite Markov chain at the unit level.  For a clearance number i the
state space is

    S_0, ..., S_{i-1}   : 100% screening, with j consecutive conforming observed
    M                    : fractional sampling (each unit inspected w.p. f)
    V_1, ..., V_k        : 100% verification of the j-th unit after a sampling defect

so the generator is block-structured by the screening counter (a finite QBD).  We
build the transition matrix P explicitly and solve the stationary equation pi P = pi
by linear algebra.  This is exact for finite i and reproduces the closed-form
characteristics of Papers 1 and 3; crucially, it ALSO handles arbitrary k (e.g.
CSP-4, k=3) for which no closed form was derived -- the generality is the point.

Transitions per produced unit (p = p', q = 1 - p):
    S_j  : defective (p) -> S_0 ;  conforming (q) -> S_{j+1}  (S_{i-1} -> M)
    M    : prob (1-f)+fq = 1-fp -> M ;  fp -> (S_0 if k=0 else V_1)
    V_j  : defective (p) -> S_0 ;  conforming (q) -> V_{j+1}  (V_k -> M)

AFI     = sum pi(S_j) + f pi(M) + sum pi(V_j)
N_trans = Q * (f p pi(M)          if k=0
               else p * sum pi(V_j))          [reverts come only from sampling/verif]
AOQ     = p (1 - AFI),  N_found = p AFI Q     (perfect inspection)
"""
import numpy as np
from scipy.linalg import null_space

PLAN_NAME = {0: "CSP-1", 1: "CSP-2", 2: "CSP-3", 3: "CSP-4"}


def build_transition_matrix(i, f, p_prime, k):
    """Return (P, idx) where P is the n x n unit-level transition matrix and idx is a
    dict of state-group index ranges: 'S' (list), 'M' (int), 'V' (list)."""
    p = p_prime
    q = 1.0 - p
    n = i + 1 + k
    P = np.zeros((n, n))

    S = list(range(0, i))      # screening states S_0..S_{i-1}
    M = i                      # sampling state
    V = list(range(i + 1, i + 1 + k))  # verification states V_1..V_k

    # Screening
    for j in range(i):
        P[S[j], S[0]] += p                      # defective -> reset
        dest = S[j + 1] if j + 1 < i else M     # conforming -> advance / clear
        P[S[j], dest] += q

    # Sampling
    P[M, M] += 1.0 - f * p
    P[M, (S[0] if k == 0 else V[0])] += f * p

    # Verification
    for j in range(k):
        P[V[j], S[0]] += p                      # defective -> revert
        dest = V[j + 1] if j + 1 < k else M     # conforming -> next / resume
        P[V[j], dest] += q

    return P, {'S': S, 'M': M, 'V': V}


class CSPMatrixModel:
    def __init__(self, i=50, f=0.10, p_prime=0.02, k=0, lot_size=1000):
        self.i = int(max(1, round(i)))
        self.f = float(max(1e-4, min(1.0, f)))
        self.p_prime = float(p_prime)
        self.k = int(max(0, k))
        self.lot_size = float(lot_size)
        self._solve()

    def _solve(self):
        p = self.p_prime
        P, idx = build_transition_matrix(self.i, self.f, p, self.k)
        # Stationary distribution: pi (P - I) = 0  <=>  (P^T - I) pi^T = 0
        ns = null_space(P.T - np.eye(P.shape[0]))
        if ns.shape[1] == 0:                     # numerical fallback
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
            trans_rate = p * pi[V].sum()
        self.n_inspected = self.afi * self.lot_size
        self.n_escaped = self.aoq * self.lot_size
        self.n_found = p * self.afi * self.lot_size
        self.transition_rate = trans_rate * self.lot_size

    def expected_total_cost(self, c_ins=1.0, c_esc=50.0, c_rej=500.0, c_rew=20.0):
        return (c_ins * self.n_inspected + c_esc * self.n_escaped
                + c_rej * self.transition_rate + c_rew * self.n_found)


# --- independent closed forms (Papers 1 & 3) for cross-validation --------------
def afi_closed_form(i, f, p, k):
    q = 1.0 - p
    qi = q ** i
    u = (1.0 - qi) / (p * qi)
    if k == 0:
        L_S, I_S = 1.0 / (f * p), 1.0 / p
    else:
        qk = q ** k
        L_S = 1.0 / (f * p * (1.0 - qk)) + 1.0 / p
        I_S = 1.0 / (p * (1.0 - qk)) + 1.0 / p
    return (u + I_S) / (u + L_S)


def simulate_plan(i, f, p_prime, k=0, lot_size=1000, n_units=1_000_000, seed=2024):
    """Discrete-event simulation of the k-verification CSP plan (general k)."""
    rng = np.random.default_rng(seed)
    mode, sc, vc = 'screen', 0, 0
    n_ins = n_esc = n_found = n_trans = 0
    chunk, drawn = 200_000, 0
    while drawn < n_units:
        m = min(chunk, n_units - drawn)
        ud, us = rng.random(m), rng.random(m)
        for t in range(m):
            td = ud[t] < p_prime
            if mode == 'screen':
                n_ins += 1
                if td:
                    n_found += 1; sc = 0
                else:
                    sc += 1
                    if sc >= i:
                        mode = 'sample'
            elif mode == 'sample':
                if us[t] < f:
                    n_ins += 1
                    if td:
                        n_found += 1
                        if k == 0:
                            mode = 'screen'; sc = 0; n_trans += 1
                        else:
                            mode = 'verify'; vc = 0
                elif td:
                    n_esc += 1
            else:  # verify
                n_ins += 1
                if td:
                    n_found += 1; mode = 'screen'; sc = 0; n_trans += 1
                else:
                    vc += 1
                    if vc >= k:
                        mode = 'sample'
        drawn += m
    sc_ = lot_size / n_units
    return {'afi': n_ins / n_units, 'aoq': n_esc / n_units,
            'n_found': n_found * sc_, 'n_trans': n_trans * sc_}


# --------------------------------------------------------------------------- #
#  Self-test
# --------------------------------------------------------------------------- #
def _run_self_test():
    ok = True
    Q = 1000

    print("=" * 74)
    print("SELF-TEST 1 - Matrix framework vs Dodge closed form, CSP-1 (k=0)")
    print("=" * 74)
    for (i, f, p) in [(5, 0.10, 0.02), (50, 0.10, 0.05), (20, 0.10, 0.05)]:
        m = CSPMatrixModel(i=i, f=f, p_prime=p, k=0, lot_size=Q)
        dodge = f / (f + (1 - f) * (1 - p) ** i)
        d = abs(m.afi - dodge)
        flag = "OK" if d < 1e-9 else "FAIL"; ok &= flag == "OK"
        print(f"  i={i:>3} f={f} p'={p} | AFI_matrix={m.afi:.8f} Dodge={dodge:.8f} | {flag}")

    print("\n" + "=" * 74)
    print("SELF-TEST 2 - Matrix vs regenerative closed form, CSP-1/2/3 (k=0,1,2)")
    print("=" * 74)
    for (k, i, f, p) in [(0, 10, 0.10, 0.05), (1, 10, 0.10, 0.05),
                         (2, 10, 0.10, 0.05), (1, 30, 0.15, 0.03),
                         (2, 8, 0.20, 0.08)]:
        m = CSPMatrixModel(i=i, f=f, p_prime=p, k=k, lot_size=Q)
        cf = afi_closed_form(i, f, p, k)
        d = abs(m.afi - cf)
        flag = "OK" if d < 1e-9 else "FAIL"; ok &= flag == "OK"
        print(f"  {PLAN_NAME[k]:>5} i={i:>3} f={f} p'={p} | "
              f"AFI_matrix={m.afi:.8f} closed={cf:.8f} | {flag}")

    print("\n" + "=" * 74)
    print("SELF-TEST 3 - Generality: CSP-4 (k=3, NO closed form) vs Monte Carlo")
    print("=" * 74)
    for (i, f, p) in [(10, 0.10, 0.05), (15, 0.20, 0.08)]:
        m = CSPMatrixModel(i=i, f=f, p_prime=p, k=3, lot_size=Q)
        s = simulate_plan(i, f, p, k=3, lot_size=Q, n_units=1_000_000)
        d_afi = abs(m.afi - s['afi'])
        d_ntr = abs(m.transition_rate - s['n_trans'])
        flag = "OK" if (d_afi < 0.01 and d_ntr < max(0.05 * m.transition_rate, 0.5)) else "CHECK"
        ok &= flag == "OK"
        print(f"  CSP-4 i={i:>3} f={f} p'={p} | AFI_mat={m.afi:.4f} AFI_sim={s['afi']:.4f} "
              f"Ntr_mat={m.transition_rate:.3f} Ntr_sim={s['n_trans']:.3f} | {flag}")

    print("\n" + "=" * 74)
    print("SELF-TEST 4 - Transition rate (matrix) vs CSP-1 closed form Q/L")
    print("=" * 74)
    for (i, f, p) in [(5, 0.10, 0.02), (20, 0.10, 0.05)]:
        m = CSPMatrixModel(i=i, f=f, p_prime=p, k=0, lot_size=Q)
        q = 1 - p; qi = q ** i
        L = (1 - qi) / (p * qi) + 1.0 / (f * p)
        ntr_cf = Q / L
        d = abs(m.transition_rate - ntr_cf)
        flag = "OK" if d < 1e-6 else "FAIL"; ok &= flag == "OK"
        print(f"  i={i:>3} f={f} p'={p} | Ntr_matrix={m.transition_rate:.6f} "
              f"Q/L={ntr_cf:.6f} | {flag}")

    print("\n" + "=" * 74)
    print(f"OVERALL: {'ALL TESTS PASSED' if ok else 'SOME TESTS FAILED'}")
    print("=" * 74)
    return ok


if __name__ == "__main__":
    _run_self_test()
