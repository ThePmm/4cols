"""V22, Teil A: Gegenprobe der Dualitätsaussage mit dem direkten LP über beide
Zählvektoren.

Die Dualitätsaussage (siehe notes/v22.md) lautet: Sei T ein kleinster
Gegenbeweis zu S, v ein Knoten mit deg v = d <= 5, an dem S verletzt ist, K eine
Konfiguration mit Ring k, die v nicht enthält, R = T - int K, a = N_R und
b = N_(R - v). Dann gilt für jede kleinere Füllung K* desselben Rings
w . (mult * N_K*) >= 0 und w . (mult * N_K) < 0 mit w = 2^(d-3) a - b.

`v22_staerker.py` prüft die hinreichende Bedingung, dass w beliebig ist: liegt
mult * N_K in der nichtnegativen Hülle der mult * N_K*, so ist K
ausgeschlossen. Dieses Skript prüft dieselbe Aussage mit dem engeren zulässigen
Bereich für w, nämlich w = 2^(d-3) a - b mit a, b im Kempe-Kegel aus V4. Ist das
Minimum von w . (mult * N_K) unter den Nebenbedingungen nicht negativ, so ist K
ausgeschlossen.

Vier Varianten der Nebenbedingungen an (a, b):

- `frei`: nur der Kempe-Kegel. Das ist die gültige Fassung.
- `faser`: zusätzlich a <= 4 b. Gültig, weil jede Färbung von R - v höchstens
  vier Fortsetzungen auf R hat, also a_t <= 4 b_t je Typ (nachgerechnet in
  `v22_nachrechnung.py`).
- `notiz`: zusätzlich a <= b. Diese Bedingung stand in `notes/fortsetzung.md`
  zur Diskussion; sie ist falsch (Rad auf vier Ringknoten: a = 2, b = 1 im Typ
  0101). Die Variante läuft nur mit, um zu zeigen, dass sie nichts ändert.
- `entartet`: wie `frei`, aber die Füllungen schliessen zusätzlich die Vektoren
  aus `contracted` ein, bei denen Ringknoten zusammenfallen. Diese Vektoren sind
  keine Konfigurationen des Rings und im Beweis nicht gedeckt; die Variante
  misst nur, was sie ändern.

Aufruf aus `src`:  python3 v22_dualitaet.py [K_MAX] [N_MAX]
Schreibt results/v22_dualitaet.json für 7 7, sonst mit den Grenzen im Namen.
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

from v4_cone import completion_from_entry, lp_matrices
from v10_induktiv import weights
from v22_staerker import RESULTS, contracted, counts, fillings, part_a, relabel, save_result

TOL = 1e-7          # Schwellwert für "Minimum ist nicht negativ"
MODES = ("frei", "faser", "notiz", "entartet")


def kempe(k):
    """Kegelmatrizen des Kempe-Kegels: A v = 0, v >= 0, v = (n, blockzahlen)."""
    A, T, R, nb = lp_matrices(k, False)
    return A.tocsc(), T, nb


def solve(k, A, T, nb, mult, N_K, gens, d, mode):
    """Minimiert (2^(d-3) a - b) . (mult * N_K) über a, b im Kempe-Kegel.

    Nebenbedingungen: (2^(d-3) a - b) . (mult * g) >= 0 für jede kleinere
    Füllung g, die Normierung mult . (a + b) = 1 und je nach `mode` eine
    Bedingung zwischen a und b.
    """
    kap = 2 ** (d - 3)
    nv = T + nb
    A_eq = sp.bmat([[A, None], [None, A]], format="csc")
    # Auf die T Typen folgen in jedem Block nb Hilfsvariablen.
    # Nur die Typen gehen in mult · (a + b) ein.
    one = np.concatenate([mult, np.zeros(nb)])
    row = sp.csr_matrix(np.tile(one, 2).reshape(1, 2 * nv))
    A_eq = sp.vstack([A_eq, row]).tocsc()
    b_eq = np.zeros(A_eq.shape[0])
    b_eq[-1] = 1.0

    blocks, rhs = [], []
    if mode in ("faser", "notiz"):
        # a - c*b <= 0 in den n-Koordinaten, c = 4 (Faser) oder 1 (Notiz)
        c = 4.0 if mode == "faser" else 1.0
        blocks.append(sp.hstack([sp.identity(T), sp.csr_matrix((T, nb)),
                                 -c * sp.identity(T), sp.csr_matrix((T, nb))], format="csr"))
        rhs.append(np.zeros(T))
    cond = []
    for g in gens:
        co = mult * np.asarray(g, dtype=float)
        co = co / (np.abs(co).sum() or 1.0)
        full = np.zeros(2 * nv)
        full[:T] = -kap * co
        full[nv:nv + T] = co
        cond.append(full)
    if cond:
        blocks.append(sp.csr_matrix(np.array(cond)))
        rhs.append(np.zeros(len(cond)))
    A_ub = sp.vstack(blocks, format="csc") if blocks else None
    b_ub = np.concatenate(rhs) if rhs else None

    obj = mult * np.asarray(N_K, dtype=float)
    obj = obj / (np.abs(obj).sum() or 1.0)
    c = np.zeros(2 * nv)
    c[:T] = kap * obj
    c[nv:nv + T] = -obj

    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq.tocsr(), b_eq=b_eq,
                  bounds=(0, None), method="highs")
    if res.success:
        a, b = res.x[:T], res.x[nv:nv + T]
        if abs(mult @ (a + b) - 1) > TOL:
            raise ValueError(f"Normierung verletzt (k={k}, d={d}, {mode})")
    return (float(res.fun) if res.status == 0 else None), res.status


def main():
    k_max = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    n_max = int(sys.argv[2]) if len(sys.argv) > 2 else 7
    limit = {5: 4, 6: 3, 7: 2, 8: 1}
    census = json.loads((RESULTS / "v2_census.json").read_text())
    out = {"limit": limit, "tolerance": TOL, "modes": list(MODES), "rows": []}
    t0 = time.time()
    for k in range(5, k_max + 1):
        A, T, nb = kempe(k)
        mult, _ = weights(k)
        F = [fillings(k, m) for m in range(limit[k] + 1)]
        cont = contracted(k)
        print(f"Ring {k}: Typen {T}, Blockvariablen {nb}, Füllungen "
              f"{[len(g) for g, _ in F]}, entartet {len(cont)}, {time.time() - t0:.0f} s", flush=True)
        for e in [e for e in census if e["k"] == k and e["n"] <= n_max]:
            edges, m = relabel(completion_from_entry(e))
            use = range(min(m - 1, limit[k]) + 1)
            gens = [v for j in use for v in F[j][0].values()]
            N_K = counts(k, m, edges)[0]
            rec = {"k": k, "n": m, "gamma": "-".join(map(str, e["gamma"])),
                   "d_reducible": e["d_reducible"], "filling": len(gens),
                   "distance": part_a(e, gens),
                   "distance_entartet": part_a(e, gens + cont),
                   "q": {}, "excluded": {}}
            for d in (4, 5):
                vals = {}
                for mode in MODES:
                    gs = gens + cont if mode == "entartet" else gens
                    val, status = solve(k, A, T, nb, mult, N_K, gs, d, mode)
                    if status != 0 or val is None:
                        raise RuntimeError(f"LP fehlgeschlagen: Ring {k}, d={d}, {mode}, Status {status}")
                    vals[mode] = {"value": val, "status": int(status)}
                    rec["excluded"].setdefault(str(d), {})[mode] = bool(val >= -TOL)
                rec["q"][str(d)] = vals
            out["rows"].append(rec)
        rows = [r for r in out["rows"] if r["k"] == k]
        print(f"  Ring {k}: von {len(rows)} Konfigurationen darstellbar "
              f"{sum(r['distance'] < TOL for r in rows)} ohne entartete Füllungen, "
              f"{sum(r['distance_entartet'] < TOL for r in rows)} mit", flush=True)
        for d in ("4", "5"):
            print("    d = " + d + ": " + ", ".join(
                f"{mode} {sum(r['excluded'][d][mode] for r in rows)}" for mode in MODES), flush=True)
    tot = out["rows"]
    print(f"Total {len(tot)}: darstellbar {sum(r['distance'] < TOL for r in tot)} bzw. "
          f"{sum(r['distance_entartet'] < TOL for r in tot)} (mit entarteten Füllungen)")
    for d in ("4", "5"):
        print("  d = " + d + ": " + ", ".join(
            f"{mode} {sum(r['excluded'][d][mode] for r in tot)}" for mode in MODES))
    flip = [r for r in tot if len({r["excluded"][d][m] for d in ("4", "5")
                                   for m in ("frei", "faser", "notiz")}) > 1]
    print(f"Fälle mit abweichendem Entscheid unter frei, faser und notiz: {len(flip)}")
    save_result("v22_dualitaet", (k_max, n_max), out)
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
