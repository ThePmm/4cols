"""V15: Wachstumssuche auf den Trägern der Endlösungen von Stufe b.

Die Suche aus v14_floor lässt einen Flicken Dreieck für Dreieck wachsen. Erlaubt
sind nur die Typen und Paarmuster im Träger der gespeicherten Lösung. Sie
beantwortet, ob es eine Triangulierung mit höchstens n_max Knoten gibt, die nur
aus diesen Typen und Paarmustern besteht, und wie weit sich die lokale Struktur
um einen Starttyp vollständig fortsetzen lässt.

Aufruf: python3 v15_floor.py [Knotengrenze je Start]
Schreibt results/v15_floor.json.
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np

from v12_model import BIG
from v14_floor import Search, make_pair_ok, selftest
from v14_model import Model14

TOL = 1e-9
CASES = [("own", 9), ("own", 12), ("own", 16), ("pub", 9), ("pub", 16)]


def main():
    node_limit = int(sys.argv[1]) if len(sys.argv) > 1 else 300000
    model = Model14()
    m = model.m
    out = {"node_limit": node_limit, "selftest": selftest(model), "cases": {}}
    print("Selbsttest:", out["selftest"], flush=True)
    for variant, k in CASES:
        st = np.load(f"../results/v15_b_{variant}_state_K{k}.npz")
        opt = json.load(open(f"../results/v15_b_{variant}_K{k}.json"))["final_optimum"]
        sup = [int(ti) for ti in np.flatnonzero(st["x"] > TOL)]
        entry = {"optimum": opt, "twelve_over_optimum": 12 / opt, "support_types": len(sup),
                 "support_pairs": int((st["w"] > TOL).sum()), "roots": []}
        out["cases"][f"{variant}_K{k}"] = entry
        if any(BIG in m.types[ti][1] for ti in sup) or st["y"].sum() > TOL:
            entry["search"] = "ausgelassen: Träger mit grossen Knoten"
            continue
        # Ohne grosse Knoten hat eine Triangulierung mit n Knoten den Wert 12 / n. Eine
        # Triangulierung aus dem Träger mit dem Wert des Optimums hat genau 12 / Optimum Knoten.
        n_exact = 12 / opt
        n_max = int(round(n_exact)) if abs(n_exact - round(n_exact)) < 1e-6 else int(n_exact) + 1
        entry["n_max"] = n_max
        pair_ok = make_pair_ok(m, st["w"] > TOL)
        types = sorted((m.types[ti] for ti in sup), key=lambda t: (sum(1 for u in sup if m.types[u][0] == t[0]), t))
        allowed = list(types)
        found = 0
        for root in types:
            s = Search(allowed, n_max, pair_ok)
            t0 = time.time()
            status = s.run(root, node_limit=node_limit)
            entry["roots"].append({"root": m.type_label(m.type_index[root]), "allowed_types": len(allowed),
                                   "status": status, "nodes": s.nodes, "largest_patch": s.max_vertices,
                                   "complete_radius": s.radius, "seconds": round(time.time() - t0, 1)})
            print(variant, k, entry["roots"][-1], flush=True)
            if status == "found":
                found += 1
            elif status == "exhausted":
                allowed = [t for t in allowed if t != root]
        entry["types_left"] = len(allowed)
        entry["realisations_found"] = found
        entry["no_realisation_up_to_n_max"] = not found and not allowed
        with open("../results/v15_floor.json", "w") as f:
            json.dump(out, f, indent=1)
    with open("../results/v15_floor.json", "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
