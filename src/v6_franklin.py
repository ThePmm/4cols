"""V6, Kontrollfall: Knoten vom Grad 6 mit sechs Nachbarn vom Grad 6 (Ring 12).

Laut Literatur (Franklin 1922) ist diese Konfiguration C-reduzierbar, aber nicht
D-reduzierbar. Der Lauf prüft die zweite Aussage mit der eigenen Pipeline.
"""
import json
import time

from configs import core_from_ops, d_reducible, free_completion

t0 = time.time()
ops = (('E', 2), ('E', 3), ('E', 4), ('E', 5), ('C', 0))
core = core_from_ops(ops, "Rad W6")
comp = free_completion(core, (6,) * 7)
phi = comp.phi()
ok, rest = d_reducible(comp, phi)
out = {"k": comp.k, "n": comp.n_core, "phi": int(phi.sum()), "types": int(len(phi)),
       "d_reducible": bool(ok), "rest": int(rest.sum()), "seconds": round(time.time() - t0, 1)}
print(out)
json.dump(out, open("../results/v6_franklin.json", "w"))
