"""V10: Ist die Ungleichung aus V7 relativ zum Kempe-Kegel induktiv?

L_k(N) = 2^(k-3) * M(N) - P(N) mit P = Anzahl aller Färbungen und M = Summe der
fehlenden Ringfarben. Die Vermutung lautet L_k(N_G) >= 0 für jede
Fast-Triangulierung G mit Ring k. Unter einem E-Schritt gilt L_(k+1)(E N) = 2 L_k(N).

Ein Induktionsbeweis auf der Ebene der Zählvektoren bräuchte für den C-Schritt:
    N im Kempe-Kegel zum Ring k+1 und L_(k+1)(N) >= 0  =>  L_k(C_i N) >= 0.
Das LP minimiert L_k(C_0 N) unter diesen Voraussetzungen. Wegen der
Diedersymmetrie des Kegels genügt die Ecke 0. Ein negatives Minimum zeigt, dass
die Voraussetzungen nicht reichen.
"""
import json
import math
import sys
from fractions import Fraction

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

from ringlib import C_table, n_types, ring_types
from v4_cone import lp_matrices


def weights(k):
    mult, miss = [], []
    for t in ring_types(k):
        nc = max(t) + 1
        mult.append(math.factorial(4) // math.factorial(4 - nc))
        miss.append(4 - nc)
    return np.array(mult, dtype=float), np.array(miss, dtype=float)


def L_vector(k):
    """Koeffizienten von L_k als Vektor über den Typen."""
    mult, miss = weights(k)
    return 2 ** (k - 3) * mult * miss - mult


def pullback(k_small, coeff):
    """Koeffizienten der Funktion N -> coeff . (C_0 N) über den Typen des Rings k_small + 1."""
    a, b = C_table(k_small + 1, 0)
    out = np.zeros(n_types(k_small + 1))
    np.add.at(out, a, coeff)
    np.add.at(out, b, coeff)
    return out


def step(k, use_hypothesis=True):
    """Minimiert L_k(C_0 N) / P(N) über den Kempe-Kegel zum Ring k+1."""
    A, T, R, nb = lp_matrices(k + 1, False)
    nv = T + R + nb
    c = np.zeros(nv)
    c[:T] = pullback(k, L_vector(k))
    mult_big, _ = weights(k + 1)
    norm = sp.csr_matrix((mult_big, (np.zeros(T, dtype=int), np.arange(T))), shape=(1, nv))
    A_eq = sp.vstack([A, norm]).tocsr()
    b_eq = np.zeros(A.shape[0] + 1)
    b_eq[-1] = 1.0                       # P(N) = 1
    A_ub = b_ub = None
    if use_hypothesis:
        A_ub = sp.csr_matrix((-L_vector(k + 1), (np.zeros(T, dtype=int), np.arange(T))), shape=(1, nv))
        b_ub = [0.0]                     # L_(k+1)(N) >= 0
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    assert res.status == 0, res.message
    n = res.x[:T]
    a, b = C_table(k + 1, 0)
    img = n[a] + n[b]
    mult_s, miss_s = weights(k)
    P_img = float((mult_s * img).sum())
    M_img = float((mult_s * miss_s * img).sum())
    return {
        "k_from": k + 1, "k_to": k, "hypothesis": use_hypothesis,
        "min_L_over_P": float(res.fun),
        "as_fraction": str(Fraction(float(res.fun)).limit_denominator(2000)),
        "L_before": float(L_vector(k + 1) @ n),
        "surviving_share": P_img,
        "mu_after": (2 ** (k - 3) * M_img / P_img) if P_img > 1e-12 else None,
        "support": [("".join(map(str, ring_types(k + 1)[t])), round(float(n[t]), 6))
                    for t in np.flatnonzero(n > 1e-9)],
    }


def main():
    k_max = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    out = []
    for k in range(4, k_max + 1):
        for hyp in (False, True):
            r = step(k, hyp)
            out.append(r)
            mu = "–" if r["mu_after"] is None else f"{r['mu_after']:.4f}"
            print(f"Ring {k + 1} -> {k}, Voraussetzung L >= 0: {'ja' if hyp else 'nein':4s} "
                  f"min L/P = {r['min_L_over_P']:+.6f} (~ {r['as_fraction']}), "
                  f"überlebender Anteil {r['surviving_share']:.4f}, mu danach {mu}, "
                  f"Träger {len(r['support'])} Typen")
    json.dump(out, open("../results/v10_induktiv.json", "w"), indent=1)


if __name__ == "__main__":
    main()
