"""V19: gierige Suche nach neuen Regeln, die offene Fälle schliessen.

Ausgangspunkt sind die offenen Fälle einer Regelmenge bei Ringschranke KMAX
(Datei offen.json aus v19_loop.py). Jeder offene Fall ist ein Axle W mit Nabe
vom Grad 7, in dem alle Outlets entschieden sind und die Endladung positiv
ist. Eine neue Regel mit der Nabe als Quelle und einer Speiche als Senke
senkt die Endladung von W um 1, wenn ihre Bedingungen in ganz W gelten.

Die Kandidaten haben drei Schärfen:

    A  Grade aller Nachbarn der Quelle
    B  A und die vier Hüte neben der Kante (v_6, v_7, v_8, v_9)
    C  B und Fächer neben der Kante (v_10, v_11, v_18, v_21)

Die Bedingungen sind die Gradintervalle von W. Eine Regel mit Senke vom Grad
5 oder 6 hat für Naben vom Grad 7 nur Outlets mit Wert -1. Die Endladung
einer Nabe vom Grad 7 kann durch sie nur sinken. Zu prüfen bleibt die Seite
der Senke: Der Prüfer muss den Grad der Senke mit der erweiterten Regelmenge
neu schliessen. Ein Kandidat wird angenommen, wenn dort kein offener Fall
entsteht.

Aufruf:
    python3 v19_greedy.py OFFEN.json NAME [--minuten 30] [--senken 6 5]

Protokoll: results/v19_work/<NAME>/greedy.jsonl, Regeldatei
results/v19_work/<NAME>/rules.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np

from discharge import v17_base as B
from discharge import v17_core as C
from discharge import v19_rules as R
import v19_loop as L

BASE = B.DATA / "steinberger_L_42"
LEVELS = {"A": [], "B": [6, 7, 8, 9], "C": [6, 7, 8, 9, 10, 11, 18, 21]}


def cls(lo, up):
    return "9" if lo >= 9 else (str(lo) if lo == up else f"[{lo},{up}]")


def pattern(o):
    """Grade der Speichen bis auf Drehung und Spiegelung."""
    d = o["degree"]
    seq = tuple(cls(o["low"][i], o["upp"][i]) for i in range(1, d + 1))
    best = None
    for s in (seq, seq[::-1]):
        for r in range(d):
            t = s[r:] + s[:r]
            if best is None or t < best:
                best = t
    return "".join(best)


def region_candidate(o, x, level):
    """Regel mit den Gradintervallen der Region. Vakuöse Bedingungen bleiben
    nur stehen, wenn ein späterer Index sie als Bezug braucht."""
    d = o["degree"]
    low, upp = o["low"], o["upp"]
    phi = R.rule_map(d, low, upp, x, True)
    # Reihenfolge so, dass jeder Index nach seinen beiden Bezugsknoten steht.
    order = [2, 3, 4, 5, 12, 13, 17, 6, 7, 8, 9, 10, 11, 18, 21]
    idx = sorted(set(R.source_ring(d) + LEVELS[level]), key=order.index)
    ent = [(0, d, d), (1, low[x], upp[x])]
    for z in idx:
        if z not in phi:
            continue
        p = phi[z]
        if p > 2 * d and not B.fan_exists(d, low, upp, p):
            continue
        ent.append((z, low[p], upp[p]))
    # Hintere vakuöse Einträge entfernen, solange kein anderer Eintrag sie braucht.
    used = {B.U[z] for z, _, _ in ent[2:]} | {B.V[z] for z, _, _ in ent[2:]}
    ent = ent[:2] + [e for e in ent[2:] if (e[1], e[2]) != (5, B.INF) or e[0] in used]
    return ent


def region_charge(o, rules):
    """Obere Schranke für die Endladung der Nabe in der Region."""
    d = o["degree"]
    C.setup(d, rule_file=str(rules), confs=[])
    f, a = C.forced(np.array(o["low"], dtype=np.int32), np.array(o["upp"], dtype=np.int32))
    return int(10 * (6 - d) + f.sum() + a.sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("offen")
    ap.add_argument("name")
    ap.add_argument("--minuten", type=float, default=30)
    ap.add_argument("--senken", type=int, nargs="*", default=[6, 5])
    ap.add_argument("--stufen", nargs="*", default=["A", "B", "C"])
    ap.add_argument("--kmax", type=int, default=15)
    a = ap.parse_args()
    work = L.WORK / a.name
    work.mkdir(parents=True, exist_ok=True)
    rules = work / "rules"
    trial = work / "rules_trial"
    logf = work / "greedy.jsonl"
    opened = [o for o in json.load(open(a.offen)) if not o.get("hit_not_reduced")]
    accepted = []
    if logf.exists():
        for line in logf.read_text().split("\n"):
            if line.strip():
                r = json.loads(line)
                if r["accepted"]:
                    accepted.append(([tuple(e) for e in r["rule"]], r["comment"]))
    R.write_rules(BASE, accepted, rules)
    t0 = time.time()
    tried = set()
    stats = dict(regions=len(opened), fixed=0, accepted=len(accepted), rejected=0, skipped=0)
    for n, o in enumerate(opened):
        if region_charge(o, rules) <= 0:
            stats["fixed"] += 1
            continue
        if time.time() - t0 > 60 * a.minuten:
            stats["skipped"] += 1
            continue
        d = o["degree"]
        done = False
        for level in a.stufen:
            for sink in a.senken:
                for x in range(1, d + 1):
                    if (o["low"][x], o["upp"][x]) != (sink, sink):
                        continue
                    ent = region_candidate(o, x, level)
                    key = json.dumps(sorted(ent))
                    if key in tried:
                        continue
                    tried.add(key)
                    comment = f"V19 {pattern(o)} Senke {sink} Stufe {level}"
                    R.write_rules(BASE, accepted + [(ent, comment)], trial)
                    t1 = time.time()
                    res, op2 = L.collect(sink, trial, a.kmax, cap=0, log=lambda s: None)
                    ok = res["closed"]
                    rec = dict(region=n, pattern=pattern(o), sink=sink, spoke=x, level=level,
                               rule=ent, comment=comment, accepted=ok,
                               sink_open=res["open_count"], seconds=round(time.time() - t1, 1),
                               text=R.describe(ent))
                    with open(logf, "a") as f:
                        f.write(json.dumps(rec) + "\n")
                    print(f"Region {n} {pattern(o)} Senke {sink} (Speiche {x}) Stufe {level}: "
                          f"{'angenommen' if ok else 'verworfen'} "
                          f"({res['open_count']} offen, {rec['seconds']} s)", flush=True)
                    if ok:
                        accepted.append((ent, comment))
                        R.write_rules(BASE, accepted, rules)
                        stats["accepted"] += 1
                        done = True
                        break
                    stats["rejected"] += 1
                if done:
                    break
            if done:
                break
        if done and region_charge(o, rules) <= 0:
            stats["fixed"] += 1
    stats["seconds"] = round(time.time() - t0, 1)
    (work / "greedy_summary.json").write_text(json.dumps(stats, indent=1))
    print(stats, flush=True)


if __name__ == "__main__":
    main()
