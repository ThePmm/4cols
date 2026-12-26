"""Zensus kleiner Konfigurationen: Aufzählung, Phi(K) und D-Reduzierbarkeit.

Aufruf: python3 v2_census.py [n_max]   (Vorgabe n_max = 8, Ring 5 bis 10)

Schreibt results/v2_census.json, eine Liste von Objekten mit den Feldern
`core`, `gamma`, `k`, `n`, `phi_size`, `types`, `d_reducible`, `rest_size`.
`core` ist "vertex", "edge" oder die Operatorfolge des Kerns als Liste von
[op, i]. Die leere Liste steht für das Dreieck. `gamma` folgt der Knotenzählung
von configs.core_from_ops.
"""
from __future__ import annotations

import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

from configs import (canonical_config_key, core_from_ops, d_reducible, edge_core,
                     enumerate_disk_ops, free_completion, gamma_assignments, ring_size,
                     vertex_core)
from ringlib import kempe_orbits, n_types

ROOT = Path(__file__).resolve().parent.parent
CENSUS = ROOT / "results" / "v2_census.json"
DEGREES = (5, 6, 7, 8)
K_MIN, K_MAX = 5, 10
WORKERS = 18


def make_core(spec):
    """Kern zum Feld `core` des Zensus ("vertex", "edge" oder Operatorfolge)."""
    if spec == "vertex":
        return vertex_core()
    if spec == "edge":
        return edge_core()
    return core_from_ops(tuple((op, i) for op, i in spec))


def configs_of_core(spec):
    """Paare (gamma, k) für einen Kern, je ein Vertreter pro Isomorphieklasse."""
    core = make_core(spec)
    seen = {}
    raw = 0
    for gamma in gamma_assignments(core, DEGREES, K_MAX, K_MIN):
        raw += 1
        seen.setdefault(canonical_config_key(core, gamma), (gamma, ring_size(core, gamma)))
    return spec, raw, list(seen.values())


def evaluate(job):
    """Kennzahlen einer Konfiguration. None, wenn keine freie Vervollständigung existiert."""
    spec, gamma, k = job
    comp = free_completion(make_core(spec), gamma)
    if comp is None:
        return None
    assert comp.k == k
    phi = comp.phi()
    ok, rest = d_reducible(comp, phi)
    return {"core": spec, "gamma": list(gamma), "k": k, "n": comp.n_core,
            "phi_size": int(phi.sum()), "types": n_types(k),
            "d_reducible": bool(ok), "rest_size": int(rest.sum())}


def warm_up():
    """Füllt den Cache von kempe_orbits einmal pro Prozess."""
    for k in range(K_MIN, K_MAX + 1):
        kempe_orbits(k)


def main():
    n_max = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    t0 = time.time()
    ops = enumerate_disk_ops(n_max)
    sizes = [3 + sum(op == "E" for op, _ in o) for o in ops]
    print("Scheiben je Knotenzahl:", {n: sizes.count(n) for n in range(3, n_max + 1)})
    specs = ["vertex", "edge"] + [[list(x) for x in o] for o in ops]
    with mp.Pool(WORKERS, initializer=warm_up) as pool:
        jobs, raw = [], 0
        for spec, r, lst in pool.imap(configs_of_core, specs, chunksize=8):
            raw += r
            jobs += [(spec, g, k) for g, k in lst]
        res = pool.map(evaluate, jobs, chunksize=8)
    ok = [r for r in res if r is not None]
    ok.sort(key=lambda r: (r["n"], r["k"], str(r["core"]), r["gamma"]))
    with open(CENSUS, "w") as f:
        f.write("[\n" + ",\n".join(json.dumps(r) for r in ok) + "\n]\n")
    print(f"{len(specs)} Kerne, {raw} Sollgrad-Vektoren, {len(jobs)} Konfigurationen ohne "
          f"Duplikate, davon {len(jobs) - len(ok)} ohne freie Vervollständigung")
    print(f"{len(ok)} ausgewertet, {sum(r['d_reducible'] for r in ok)} D-reduzierbar, "
          f"{time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
