"""V22, Teil A: Einzelprüfung der Konfiguration 5-5-5-5-5-5-7 mit Ring 7.

Diese Konfiguration ist die einzige, die nach Teil A ausgeschlossen wäre und
nach dem Zensus aus V2 nicht D-reduzierbar ist. Geprüft wird sie mit beiden
unabhängigen Prüfern: `configs.d_reducible` (Mengen von Ringfärbungen, wie im
Zensus) und `fastred` (C-Prüfer über den Kempe-Kegel, siehe notes/fastred.md).

Aufruf aus `src`:  python3 v22_einzelfall.py
Schreibt results/v22_einzelfall.json.
"""
from __future__ import annotations

import json

from configs import core_from_ops, d_reducible, free_completion
import fastred

CORE = (("E", 0), ("E", 0), ("E", 0), ("E", 1), ("C", 0))
GAMMA = (5, 5, 5, 5, 5, 5, 7)


def main():
    core = core_from_ops(CORE)
    comp = free_completion(core, GAMMA)
    ok, rest = d_reducible(comp)
    r = fastred.check_config(core, GAMMA)
    out = {"core": [[op, i] for op, i in CORE], "gamma": list(GAMMA), "k": comp.k,
           "vertices": comp.n,
           "python": {"d_reducible": bool(ok), "rest": int(rest.sum()),
                      "phi": int(comp.phi().sum())},
           "fastred": {k: v for k, v in r.items() if k != "ops"},
           "agree": bool(ok) == bool(r["d_reducible"]) and int(rest.sum()) == r["rest"]}
    print(f"Ring {comp.k}, {comp.n} Knoten, Phi(K) = {out['python']['phi']} Ringfärbungen")
    print(f"python  : D-reduzierbar {ok}, Rest {out['python']['rest']}")
    print(f"fastred : D-reduzierbar {r['d_reducible']}, Rest {r['rest']}")
    print(f"beide Prüfer stimmen überein: {out['agree']}")
    json.dump(out, open("../results/v22_einzelfall.json", "w"), indent=1)


if __name__ == "__main__":
    main()
