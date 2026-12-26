"""V14: Endwert des LP, wenn jeder kleine Knoten mindestens einen grossen Nachbarn hat.

Die Endlösungen von V14 enthalten keine grossen Knoten. Dieses Skript misst, wie
weit Lösungen mit grossen Knoten vom Endwert entfernt sind. Dazu werden im
Endzustand jeder Ringschranke alle kleinen Typen ohne Nachbarklasse B entfernt.
Übrig bleiben Lösungen in der Art des abgestumpften Würfels aus V12. Danach
läuft dasselbe Schnittebenenverfahren wie in v14_run weiter, bis der Träger
keinen Schnitt mehr liefert. Das ist nötig, weil die grossen Typen dieser
Lösungen in den Hauptläufen nie im Träger lagen und deshalb dort nicht
vollständig geprüft wurden.

Für jede Endlösung, deren grosse Knoten alle den Grad 8 haben, sucht das Skript
mit der Wachstumssuche aus v14_floor eine echte Triangulierung mit genau den
Typen des Trägers.

Aufruf: python3 v14_bigonly.py
Schreibt results/v14_bigonly.json. Die Kataloge der Hauptläufe werden gelesen,
aber nicht verändert.
"""
from __future__ import annotations

import json
import multiprocessing as mp
import random
from fractions import Fraction

import numpy as np

import fastred
import v12_frag
import v14_run
from v12_model import BIG
from v12_run import Oracle, load_published
from v14_floor import Search, to_triangulation
from v14_model import Model14
from v14_run import State, run_K

TOL = 1e-9
KS = (9, 10, 11, 12, 14, 16)


def realise(model, sol):
    """Echte Triangulierung mit den Typen des Trägers. Rückgabe: (Triangulierung oder None, Status)."""
    m = model.m
    if sol["y"].sum() > TOL or any(sol["xb"][D].sum() > TOL for D in model.big_degrees if D != 8):
        return None, "skipped: big vertices of degree above 8"
    types = [m.types[int(ti)] for ti in np.flatnonzero(sol["x"] > TOL)]
    types += [(8, tuple(int(c) for c in model.words[8][ti])) for ti in np.flatnonzero(sol["xb"][8] > TOL)]
    n = 12 / sol["opt"] * (sol["x"].sum() + sol["xb"][8].sum())
    if abs(n - round(n)) > 1e-6:
        return None, "vertex count not integral"
    for root in types:
        s = Search(types, int(round(n)))
        if s.run(root, node_limit=10 ** 6) == "found":
            return to_triangulation(s.solutions[0]), "found"
    return None, "none"


def main():
    model = Model14()
    m = model.m
    has_big = np.array([BIG in seq for _, seq in m.types])
    fastred.prepare(*range(4, max(KS) + 1))
    v12_frag.SHELLING = "fastred"
    out = {}
    for variant in ("own", "pub"):
        pub = load_published() if variant == "pub" else {}
        v14_run.K_LOOKUP = 16 if variant == "pub" else 0
        with mp.get_context("fork").Pool(16) as pool:
            oracle = Oracle(pool, v12_frag.reducible_ops_fastred, f"../results/v14_catalog_{variant}.json", pub)
            oracle.load()
            for k in KS:
                saved = np.load(f"../results/v14_{variant}_state_K{k}.npz")
                st = State(model, True)
                st.at, st.ap = m.propagate(saved["at"] & has_big, saved["ap"].copy())
                st.big = {D: saved[f"big{D}"].copy() for D in model.big_degrees}
                res, sol = run_K(model, st, oracle, pool, k, random.Random(14 + k), log=lambda s: None)
                sup_big = [(model.word_label(D, int(ti)), float(sol["xb"][D][ti]))
                           for D in model.big_degrees for ti in np.flatnonzero(sol["xb"][D] > TOL)]
                sup_small = [(m.type_label(int(ti)), float(sol["x"][ti])) for ti in np.flatnonzero(sol["x"] > TOL)]
                e = {"optimum": float(sol["opt"]), "fraction": str(Fraction(float(sol["opt"])).limit_denominator(10 ** 5)),
                     "start_optimum": res["rounds"][0]["optimum"], "rounds": len(res["rounds"]),
                     "big_templates_added": res["big_templates"],
                     "y_total": float(sol["y"].sum()),
                     "big_mass_by_degree": {str(D): float(D * sol["xb"][D].sum()) for D in model.big_degrees},
                     "support_small": sorted(sup_small, key=lambda t: -t[1])[:16],
                     "support_big": sorted(sup_big, key=lambda t: -t[1])[:16]}
                t, status = realise(model, sol)
                e["realisation"] = status
                if t is not None:
                    degs = t.degrees()
                    e["realisation_n"] = t.n
                    e["realisation_degrees"] = {str(d): degs.count(d) for d in sorted(set(degs))}
                    e["realisation_triangles"] = sorted(list(x) for x in t.tris)
                out[f"{variant}_K{k}"] = e
                print(f"{variant} K={k}: Endwert {e['optimum']:.6f} ({e['fraction']}) nach {e['rounds']} Runden, "
                      f"Start {e['start_optimum']:.6f}, y {e['y_total']:.3f}, Masse grosser Naben {e['big_mass_by_degree']}, "
                      f"echte Triangulierung: {status}" + (f", n = {t.n}" if t is not None else ""), flush=True)
    with open("../results/v14_bigonly.json", "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
