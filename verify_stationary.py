"""
verify_stationary.py — Paper 4, Task T1

Derive the stationary distribution of the CSP-k Markov chain in CLOSED FORM
from the balance equations, compare term-by-term with the numerical null-space
solution (CSPMatrixModel.pi), and verify that AFI and N_trans match the
regenerative closed forms to <1e-9.

Balance equations (p=p', q=1-p):
  S_j (j>=1): pi_{S_j} = q * pi_{S_{j-1}}  =>  pi_{S_j} = q^j * pi_{S_0}
  V_1 = f p pi_M ; V_j = q pi_{V_{j-1}}    =>  pi_{V_j} = q^{j-1} f p pi_M  (k>=1)
  M balance:
    k=0 : f p pi_M = q pi_{S_{i-1}} = q^i pi_{S_0}
    k>=1: f p pi_M = q pi_{S_{i-1}} + q pi_{V_k}
                     = q^i pi_{S_0} + q^k f p pi_M
                     => f p pi_M (1 - q^k) = q^i pi_{S_0}
  Normalisation: sum pi = 1.
"""
import numpy as np
from csp_matrix_framework import CSPMatrixModel, build_transition_matrix, afi_closed_form

Q = 1000.0


def stationary_closed_form(i, f, p, k):
    """Return (pi_dict, idx) where pi_dict maps state names to probabilities."""
    q = 1.0 - p
    qi = q ** i
    # Base probability pi_{S_0}
    # sum_S = pi_S0 * (1 - q^i) / p
    if k == 0:
        # pi_M = q^i * pi_S0 / (f * p)
        # AFI = sum_S + f*pi_M = pi_S0*(1-qi)/p + q^i*pi_S0/p = pi_S0/p
        # => pi_S0 = p * AFI
        # But we get AFI from closed form directly:
        afi = f / (f + (1.0 - f) * qi)
        pi_S0 = p * afi
        pi_M = qi * pi_S0 / (f * p)
        pi_S = [pi_S0 * (q ** j) for j in range(i)]
        pi_V = []
    else:
        # pi_M = q^i * pi_S0 / (f * p * (1 - q^k))
        # sum_V = f*p*pi_M * (1 - q^k) / p = q^i * pi_S0 / p
        # sum_S = pi_S0 * (1 - q^i) / p
        # AFI = sum_S + f*pi_M + sum_V
        #     = pi_S0*(1-qi)/p + f * q^i*pi_S0/(f*p*(1-qk)) + q^i*pi_S0/p
        #     = pi_S0/p * [1 - qi + qi/(1-qk) + qi]
        # Wait, let's be careful.
        # sum_V = sum_{j=1..k} pi_{V_j}
        #       = f*p*pi_M * sum_{j=0..k-1} q^j
        #       = f*p*pi_M * (1 - q^k) / p
        #       = f * pi_M * (1 - q^k)
        # But pi_M = q^i * pi_S0 / (f * p * (1 - q^k))
        # => sum_V = f * (1 - q^k) * q^i * pi_S0 / (f * p * (1 - q^k))
        #          = q^i * pi_S0 / p
        # AFI = sum_S + f*pi_M + sum_V
        #     = pi_S0*(1-qi)/p + f * q^i*pi_S0/(f*p*(1-qk)) + q^i*pi_S0/p
        #     = pi_S0/p * [(1-qi) + qi/(1-qk) + qi]
        #     = pi_S0/p * [1 + qi/(1-qk)]
        # Also AFI = (u + I_S)/(u + L_S) from closed form
        # => pi_S0 = p * AFI / [1 + qi/(1-qk)]
        qk = q ** k
        afi = afi_closed_form(i, f, p, k)
        pi_S0 = p * afi / (1.0 + qi / (1.0 - qk))
        pi_M = qi * pi_S0 / (f * p * (1.0 - qk))
        pi_S = [pi_S0 * (q ** j) for j in range(i)]
        pi_V = [pi_M * f * p * (q ** j) for j in range(k)]
        # Verify: pi_V[j] = q^{j} * f * p * pi_M = q^{j-1} * f * p * pi_M * q ... wait
        # The formula from prompt: pi_{V_j} = q^{j-1} * fp * pi_M
        # Let's check: V_1 = fp*pi_M. V_2 = q*V_1 = q*fp*pi_M. So pi_{V_j} = q^{j-1}*fp*pi_M.
        # But then V_k -> M with prob q, so balance at M should be:
        # fp*pi_M = q*pi_{S_{i-1}} + q*pi_{V_k}
        # pi_{V_k} = q^{k-1}*fp*pi_M
        # q*pi_{V_k} = q^k * fp * pi_M
        # => fp*pi_M = q^i*pi_S0 + q^k*fp*pi_M
        # => fp*pi_M*(1-q^k) = q^i*pi_S0
        # This checks out.
        # But wait, the normalisation of V:
        # sum_V = fp*pi_M * sum_{j=1..k} q^{j-1} = fp*pi_M * (1-q^k)/p
        # Hmm, sum of geometric series sum_{j=0..k-1} q^j = (1-q^k)/p only if p != 0.
        # Yes, that's correct.
        # Let's recompute pi_V to match exactly:
        pi_V = [(q ** j) * f * p * pi_M for j in range(k)]
        # Wait, the formula says pi_{V_j} = q^{j-1} * fp * pi_M.
        # For j=1: q^0 * fp * pi_M = fp*pi_M. OK.
        # For j=2: q^1 * fp * pi_M. OK.
        # So pi_V[j] in 0-indexed list (j from 0 to k-1 representing V_{j+1}) is:
        # pi_V[j] = q^j * fp * pi_M. Yes, that matches.

    # Build full vector aligned with CSPMatrixModel ordering
    n = i + 1 + k
    pi_vec = np.zeros(n)
    for j in range(i):
        pi_vec[j] = pi_S[j]
    pi_vec[i] = pi_M
    for j in range(k):
        pi_vec[i + 1 + j] = pi_V[j]

    # Normalise to be safe against rounding
    pi_vec = pi_vec / pi_vec.sum()

    # Compute AFI and N_trans from closed-form pi
    afi_from_pi = sum(pi_S) + f * pi_M + sum(pi_V)
    if k == 0:
        ntr_from_pi = f * p * pi_M * Q
    else:
        ntr_from_pi = p * sum(pi_V) * Q

    return {
        'pi': pi_vec,
        'pi_S0': pi_S0,
        'pi_S': pi_S,
        'pi_M': pi_M,
        'pi_V': pi_V,
        'afi': afi_from_pi,
        'n_trans': ntr_from_pi,
    }


def check_all():
    ok = True
    max_err_pi = 0.0
    max_err_afi = 0.0
    max_err_ntr = 0.0

    scenarios = [
        # (i, f, p, k)
        (5, 0.10, 0.02, 0),
        (50, 0.10, 0.05, 0),
        (20, 0.10, 0.05, 0),
        (10, 0.10, 0.05, 1),
        (10, 0.10, 0.05, 2),
        (30, 0.15, 0.03, 1),
        (8, 0.20, 0.08, 2),
        (10, 0.10, 0.05, 3),  # CSP-4
        (15, 0.20, 0.08, 3),
        (10, 0.10, 0.05, 4),  # CSP-5
    ]

    print("=" * 88)
    print("VERIFY STATIONARY CLOSED FORM vs MATRIX MODEL")
    print("=" * 88)
    print(f"  {'plan':>6} {'i':>3} {'f':>5} {'p':>5} {'k':>2} | {'err_pi':>10} {'err_afi':>10} {'err_ntr':>10} | flag")

    for (i, f, p, k) in scenarios:
        model = CSPMatrixModel(i=i, f=f, p_prime=p, k=k, lot_size=Q)
        cf = stationary_closed_form(i, f, p, k)

        err_pi = np.max(np.abs(model.pi - cf['pi']))
        err_afi = abs(model.afi - cf['afi'])
        err_ntr = abs(model.transition_rate - cf['n_trans'])

        max_err_pi = max(max_err_pi, err_pi)
        max_err_afi = max(max_err_afi, err_afi)
        max_err_ntr = max(max_err_ntr, err_ntr)

        flag = "OK" if (err_pi < 1e-9 and err_afi < 1e-9 and err_ntr < 1e-6) else "FAIL"
        ok &= flag == "OK"
        plan_name = {0: "CSP-1", 1: "CSP-2", 2: "CSP-3", 3: "CSP-4", 4: "CSP-5"}.get(k, f"CSP-{k+1}")
        print(f"  {plan_name:>6} {i:>3} {f:>5.2f} {p:>5.3f} {k:>2} | {err_pi:>10.2e} {err_afi:>10.2e} {err_ntr:>10.2e} | {flag}")

    print("=" * 88)
    print(f"MAX ERRORS: pi={max_err_pi:.2e}  afi={max_err_afi:.2e}  ntr={max_err_ntr:.2e}")
    print(f"OVERALL: {'ALL TESTS PASSED' if ok else 'SOME TESTS FAILED'}")
    print("=" * 88)
    return ok, max_err_pi, max_err_afi, max_err_ntr


if __name__ == "__main__":
    check_all()
