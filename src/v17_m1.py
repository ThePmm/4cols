"""V17, Meilenstein M1: Regeln, Outlets und Konfigurationen an echten Triangulierungen.

Geprüft wird je Triangulierung mit Minimalgrad 5:

1. Die Summe der Endladungen ist 120.
2. Die Endladung jedes Knotens aus seinem Cartwheel (Outlets) stimmt mit der
   globalen Anwendung der Regeln überein.
3. Jeder Knoten mit positiver Endladung und Grad bis 11 hat in seinem
   Cartwheel eine Konfiguration der Liste. Gesucht wird mit dem Kern
   `v17_core` (Verfahren des Referenzprogramms) und mit der unabhängigen Suche
   aus `v17_check`.
4. Kein Knoten mit Grad ab 12 hat positive Endladung.

Davor vergleicht das Skript die eigenen Outlets für die Grade 5 bis 11 mit der
Outlet-Datei des Referenzprogramms.

Die Hälfte der Triangulierungen stammt unverändert aus `random_min5`. Die
andere Hälfte wird danach mit zufälligen Kantenflips durchmischt, die den
Minimalgrad 5 erhalten. Das ergibt breiter gestreute Grade und auch
Triangulierungen mit kurzen trennenden Kreisen.

Aufruf:  python3 v17_m1.py [Anzahl je Grösse]
"""
from __future__ import annotations

import collections
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

import triangulations as T
from discharge import v17_base as B
from discharge import v17_core as C
from discharge import v17_real as R
from discharge import v17_ref

ROOT = Path(__file__).resolve().parent.parent
SIZES = (14, 20, 30, 45, 60, 90, 130, 200, 300)


def stir(t, rng, steps):
    """Zufällige Kantenflips, die den Minimalgrad 5 erhalten."""
    done = 0
    for _ in range(40 * steps):
        if done >= steps:
            break
        u, w = rng.choice(t.edges())
        if t.deg(u) <= 5 or t.deg(w) <= 5:
            continue
        if t.flip(u, w):
            done += 1
    t.check()
    assert min(t.degrees()) >= 5
    return done


def main():
    per_size = int(sys.argv[1]) if len(sys.argv) > 1 else 25
    rules = B.read_rules(B.DATA / "steinberger_L_42")
    res = {"outlets": {}, "sizes": list(SIZES), "per_size": per_size}

    for d in range(5, 12):
        mine = B.outlet_text(B.make_outlets(d, rules))
        ref = v17_ref.outlets(d)
        res["outlets"][d] = {"count": mine.count("\n\n"), "equal": mine == ref}
        print(f"Outlets Grad {d}: {res['outlets'][d]}", flush=True)

    outs = {}
    rng = random.Random(1717)
    t0 = time.time()
    stats = collections.Counter()
    positive = collections.defaultdict(list)     # Grad -> Liste von (low, upp)
    deg_hist = collections.Counter()
    pos_hist = collections.Counter()
    for n in SIZES:
        for k in range(per_size):
            t = T.random_min5(n, rng)
            if k % 2:
                stats["stirred"] += 1
                stats["flips"] += stir(t, rng, n)
            nxt = R.orient(t)
            ch = R.global_charge(t, nxt, rules)
            stats["triangulations"] += 1
            stats["vertices"] += t.n
            if sum(ch) != 120:
                stats["sum_fail"] += 1
            for v in range(t.n):
                d, gamma, vert, honest = R.cartwheel(t, nxt, v)
                deg_hist[min(d, 12)] += 1
                if d not in outs:
                    outs[d] = B.make_outlets(d, rules)
                cw = R.cartwheel_charge(d, gamma, outs[d])
                if cw != ch[v]:
                    stats["cartwheel_mismatch"] += 1
                if not honest:
                    stats["cartwheel_degenerate"] += 1
                if ch[v] > 0:
                    stats["positive"] += 1
                    pos_hist[min(d, 12)] += 1
                    if not honest:
                        stats["positive_degenerate"] += 1
                    if d >= 12:
                        stats["positive_deg12"] += 1
                    else:
                        positive[d].append(R.exact_axle(d, gamma))
        print(f"n = {n}: {dict(stats)}  ({time.time() - t0:.0f} s)", flush=True)

    # Punkt 3: Konfiguration im Cartwheel jedes Knotens mit positiver Ladung.
    import v17_check as K
    confs = B.read_confs(B.CONF_DIR / "steinberger_2822.conf")
    kconfs = K.load_confs(B.CONF_DIR / "steinberger_2822.conf")
    for d in sorted(positive):
        C.setup(d, rules=rules, confs=confs)
        for low, upp in positive[d]:
            la = np.array(low, dtype=np.int32)
            ua = np.array(upp, dtype=np.int32)
            h, _ = C.semi(la, ua)
            hk = K.find_config(d, low, upp, kconfs)
            stats["positive_checked"] += 1
            if h < 0:
                stats["positive_without_config_core"] += 1
            if hk is None:
                stats["positive_without_config_check"] += 1
            if (h < 0) != (hk is None):
                stats["core_check_disagree"] += 1
    res["stats"] = dict(stats)
    res["degrees"] = dict(sorted(deg_hist.items()))
    res["positive_by_degree"] = dict(sorted(pos_hist.items()))
    res["seconds"] = round(time.time() - t0, 1)
    ok = (all(o["equal"] for o in res["outlets"].values())
          and not any(stats[k] for k in ("sum_fail", "cartwheel_mismatch", "positive_deg12",
                                         "positive_without_config_core",
                                         "positive_without_config_check", "core_check_disagree")))
    res["passed"] = ok
    print(json.dumps(res, indent=1))
    (ROOT / "results" / "v17_m1.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
