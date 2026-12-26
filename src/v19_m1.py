"""V19: Probe einer Regeldatei an echten Triangulierungen (wie M1 in V17).

Geprüft wird für die Regeldatei REGELN:

- Die Outlets für die Grade 5 bis 12 stimmen mit der Outlet-Datei des
  Referenzprogramms überein.
- Die Summe der Endladungen ist in jeder Triangulierung 120.
- Die Endladung aus dem Cartwheel stimmt mit der globalen Rechnung überein.
- Mit einer Konfigurationsliste LISTE: Jeder Knoten mit positiver Endladung
  und Grad bis 11 hat in seinem Cartwheel eine Konfiguration der Liste, und
  kein Knoten mit Grad ab 12 hat positive Endladung. Der Rechenkern sucht die
  Konfiguration. Findet er keine, sucht zusätzlich das Prüfskript.

Aufruf:  python3 v19_m1.py REGELN NAME [Anzahl je Grösse] [LISTE]
Ergebnis: results/v19_<NAME>_m1.json
"""
import collections
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

import triangulations as T
from discharge import v19_core  # noqa: F401  (grösserer Rechenkern für mehr als 400 Outlets)
from discharge import v17_base as B
from discharge import v17_core as C
from discharge import v17_real as R
from discharge import v17_ref
import v17_m1 as M1

ROOT = Path(__file__).resolve().parent.parent


def main():
    path, name = sys.argv[1], sys.argv[2]
    per_size = int(sys.argv[3]) if len(sys.argv) > 3 else 25
    rules = B.read_rules(path)
    base = B.read_rules(B.DATA / "steinberger_L_42")
    res = {"rules": path, "entries": len(rules), "outlets": {}, "sizes": list(M1.SIZES)}
    for d in range(5, 13):
        mine = B.outlet_text(B.make_outlets(d, rules))
        ref = v17_ref.outlets(d, rules=path)
        res["outlets"][d] = {"count": mine.count("\n\n"), "equal": mine == ref,
                             "count_L42": len(B.make_outlets(d, base))}
        print(f"Outlets Grad {d}: {res['outlets'][d]}", flush=True)
    conf_path = sys.argv[4] if len(sys.argv) > 4 else None
    positive = collections.defaultdict(list)     # Grad -> exakte Axles positiver Knoten
    rng = random.Random(1919)
    stats = collections.Counter()
    outs, outs0 = {}, {}
    t0 = time.time()
    for n in M1.SIZES:
        for k in range(per_size):
            t = T.random_min5(n, rng)
            if k % 2:
                stats["stirred"] += 1
                stats["flips"] += M1.stir(t, rng, n)
            nxt = R.orient(t)
            ch = R.global_charge(t, nxt, rules)
            ch0 = R.global_charge(t, nxt, base)
            stats["triangulations"] += 1
            stats["vertices"] += t.n
            stats["sum_fail"] += sum(ch) != 120
            for v in range(t.n):
                d, gamma, vert, honest = R.cartwheel(t, nxt, v)
                if d not in outs:
                    outs[d] = B.make_outlets(d, rules)
                stats["cartwheel_mismatch"] += R.cartwheel_charge(d, gamma, outs[d]) != ch[v]
                stats["changed_by_new_rules"] += ch[v] != ch0[v]
                stats["positive"] += ch[v] > 0
                stats["positive_L42"] += ch0[v] > 0
                if ch[v] > 0:
                    if d >= 12:
                        stats["positive_deg12"] += 1
                    else:
                        positive[d].append(R.exact_axle(d, gamma))
    if conf_path:
        import v17_check as K
        confs = B.read_confs(conf_path)
        kconfs = K.load_confs(conf_path)
        res["configurations"] = {"file": conf_path, "count": len(confs)}
        for d in sorted(positive):
            C.setup(d, rules=rules, confs=confs)
            for low, upp in positive[d]:
                h, _ = C.semi(np.array(low, dtype=np.int32), np.array(upp, dtype=np.int32))
                stats["positive_checked"] += 1
                if h < 0:
                    stats["positive_without_config_core"] += 1
                    if K.find_config(d, low, upp, kconfs) is None:
                        stats["positive_without_config"] += 1
            print(f"Grad {d}: {len(positive[d])} positive Knoten geprüft", flush=True)
    res["stats"] = dict(stats)
    res["seconds"] = round(time.time() - t0, 1)
    res["passed"] = (all(o["equal"] for o in res["outlets"].values())
                     and stats["sum_fail"] == 0 and stats["cartwheel_mismatch"] == 0
                     and stats["positive_deg12"] == 0 and stats["positive_without_config"] == 0)
    print(json.dumps(res, indent=1))
    (ROOT / "results" / f"v19_{name}_m1.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
