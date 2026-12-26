"""V21, Vorversuch: LP auf den bekannten offenen Fällen aus V20.

Prüft zuerst die Kantentabelle gegen den Rechenkern und löst dann das LP mit
Spaltenerzeugung. Es läuft kein Suchlauf, das Ergebnis ist nur eine notwendige
Bedingung.

Aufruf:  python3 v21_probe.py
"""
import glob
import json
import time

import numpy as np
import scipy.sparse as sp

import v21_lp as L
from discharge import v17_base as B
from discharge import v17_core as C
from discharge import v21_core as W

WORK = "../results/v20_work"


def main():
    t0 = time.time()
    T = L.EdgeTable()
    base = B.read_rules(B.DATA / "steinberger_L_42")
    opened = json.load(open(f"{WORK}/s0/offen7.json")) + json.load(open(f"{WORK}/s0/offen8.json"))
    for o in opened:
        T.add(o["degree"], o["low_plus"], o["upp"], o["charge"])
    T.arrays()
    print(f"{len(opened)} Fälle, {len(T.rows)} bis auf Drehung, {len(T.vec)} Einträge, {time.time() - t0:.0f} s", flush=True)
    cols, keys = [], set()
    for f in sorted(glob.glob(f"{WORK}/k*_shared.jsonl")):
        for line in open(f):
            if line.strip():
                e = L.norm(json.loads(line))
                if L.valid(e) and L.mirror(e) not in keys:
                    keys.add(L.mirror(e))
                    cols.append(e)
    print(f"{len(cols)} Regeln aus V20", flush=True)
    A = [T.column(e) for e in cols]
    # Vergleich mit dem Rechenkern an 5 Regeln und 200 Zeilen.
    rng = np.random.default_rng(1)
    bad = 0
    for k in rng.choice(len(cols), 5, replace=False):
        for d in (7, 8):
            C.setup(d, rules=base, confs=[])
            W.load(d, [(cols[k], 1, L.symmetric(cols[k]))], 1)
            idx = [i for i, r in enumerate(T.rows) if r[0] == d]
            hit = [i for i in idx if A[k][i] != 0]
            for i in list(rng.choice(idx, 60)) + hit[:60]:
                f, a = C.forced(np.array(T.rows[i][1], dtype=np.int32), np.array(T.rows[i][2], dtype=np.int32))
                bad += int(f.sum() + a.sum()) != int(A[k][i])
    print("Abweichungen zum Rechenkern:", bad, flush=True)
    for it in range(12):
        M = sp.csr_matrix(np.array(A).T)
        cost = np.full(len(cols), 1.0)
        v, x, y = L.solve(M, T.c0, cost)
        new = L.price(T, y, rng)
        add = [e for g, e in new if L.mirror(e) not in keys]
        print(f"Schritt {it}: Verstösse {v:.3f}, Regeln mit Gewicht {int((x > 1e-7).sum())}, Summe {x.sum():.1f}, "
              f"aktive Fälle {int((y > 1e-9).sum())}, neue Muster {len(add)}, {time.time() - t0:.0f} s", flush=True)
        if v < 1e-6 or not add:
            break
        for e in add:
            keys.add(L.mirror(e))
            cols.append(e)
            A.append(T.column(e))


if __name__ == "__main__":
    main()
