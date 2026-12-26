"""V20: Knoten mit positiver Endladung ohne Konfiguration, nach Grad.

Das Skript wiederholt die Probe an Triangulierungen aus v19_m1.py (gleicher
Startwert) mit einer Regeldatei und einer Konfigurationsliste. Es zählt je
Grad der Nabe die Knoten mit positiver Endladung und die, in deren Cartwheel
der Rechenkern keine Konfiguration der Liste findet. Für einen Grad, dessen
Skript bestätigt ist, darf es keinen solchen Knoten geben.

Aufruf:  python3 v20_positiv.py REGELN LISTE NAME [Anzahl je Grösse]
Ergebnis: results/v20_<NAME>_positiv.json
"""
import collections
import json
import random
import sys

import numpy as np

import v20_loop as L20   # grösserer Rechenkern
import triangulations as T
from discharge import v17_base as B
from discharge import v17_core as C
from discharge import v17_real as R
import v17_m1 as M1


def main():
    path, conf_path, name = sys.argv[1], sys.argv[2], sys.argv[3]
    per_size = int(sys.argv[4]) if len(sys.argv) > 4 else 10
    rules = B.read_rules(path)
    confs = B.read_confs(conf_path)
    rng = random.Random(1919)
    positive = collections.defaultdict(list)
    big = 0
    n_tri = n_vert = 0
    for n in M1.SIZES:
        for k in range(per_size):
            t = T.random_min5(n, rng)
            if k % 2:
                M1.stir(t, rng, n)
            nxt = R.orient(t)
            ch = R.global_charge(t, nxt, rules)
            n_tri += 1
            n_vert += t.n
            for v in range(t.n):
                if ch[v] > 0:
                    d, gamma, vert, honest = R.cartwheel(t, nxt, v)
                    if d >= 12:
                        big += 1
                    else:
                        positive[d].append(R.exact_axle(d, gamma))
    out = {}
    for d in sorted(positive):
        C.setup(d, rules=rules, confs=confs)
        miss = 0
        for low, upp in positive[d]:
            h, _ = C.semi(np.array(low, dtype=np.int32), np.array(upp, dtype=np.int32))
            miss += h < 0
        out[str(d)] = dict(positiv=len(positive[d]), ohne_konfiguration=int(miss))
    res = dict(rules=path, liste=conf_path, konfigurationen=len(confs), triangulierungen=n_tri, knoten=n_vert,
               positiv_grad_ab_12=big, nach_grad=out)
    (L20.ROOT / "results" / f"v20_{name}_positiv.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res))


if __name__ == "__main__":
    main()
