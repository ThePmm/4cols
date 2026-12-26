"""V20: Fortschrittsmass für eine Regelmenge ohne vollständigen Lauf.

Ein vollständiger Lauf für den Grad 7 dauert bei Ringschranke 14 lange, weil
jede nicht ganz geschlossene Region der Ausgangslage in viele Teilfälle
zerfällt. Dieses Skript misst den Stand an einer festen Zufallsauswahl der
Regionen der Ausgangslage (L_42, Ring bis 14). Für jede Region der Auswahl
läuft die Sammelsuche nur auf dem Axle der Region. Sie liefert die Teilfälle,
die mit der Regelmenge offen bleiben.

- Eine Region ist geschlossen, wenn kein Teilfall offen bleibt.
- «Grenze» heisst, dass die Suche die Knoten- oder Fallgrenze erreicht hat.

Die Auswahl ist bei gleichem Startwert für jede Regelmenge dieselbe.

Aufruf:
    python3 v20_mass.py REGELDATEI NAME [--anzahl 200] [--teil I N]

Ergebnis: results/v20_work/mass_<NAME>[_I].json
"""
from __future__ import annotations

import argparse
import collections
import json
import random
import time

from discharge import v19_core  # noqa: F401  (grösserer Rechenkern, vor allen Rechnungen)
import v19_chain as CH
import v20_chain as C20
import v20_loop as L20

WORK = L20.WORK


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rules")
    ap.add_argument("name")
    ap.add_argument("--anzahl", type=int, default=200)
    ap.add_argument("--knoten", type=int, default=600)
    ap.add_argument("--faelle", type=int, default=80)
    ap.add_argument("--teil", type=int, nargs=2, default=None)
    ap.add_argument("--offen", nargs="*", default=[str(WORK / "s0" / "offen7.json"), str(WORK / "s0" / "offen8.json")])
    a = ap.parse_args()
    opened = []
    for f in a.offen:
        opened += json.load(open(f))
    rng = random.Random(2020)
    idx = sorted(rng.sample(range(len(opened)), min(a.anzahl, len(opened))))
    if a.teil:
        idx = [i for k, i in enumerate(idx) if k % a.teil[1] == a.teil[0]]
    ev = CH.Evaluator(14)
    rows = []
    t0 = time.time()
    for i in idx:
        o = opened[i]
        sub = ev.restricted(o["degree"], o["low"], o["upp"], a.rules, a.knoten, a.faelle)
        rows.append(dict(region=i, degree=o["degree"], pattern=C20.pattern(o),
                         open=None if sub is None else len(sub)))
    by = collections.Counter()
    for r in rows:
        by[(r["degree"], "grenze" if r["open"] is None else ("geschlossen" if r["open"] == 0 else "offen"))] += 1
    res = dict(rules=a.rules, regionen=len(rows),
               geschlossen=sum(1 for r in rows if r["open"] == 0),
               offen=sum(1 for r in rows if r["open"]),
               grenze=sum(1 for r in rows if r["open"] is None),
               teilfaelle_offen=sum(r["open"] or 0 for r in rows),
               nach_grad={f"{d}:{k}": v for (d, k), v in sorted(by.items())},
               sekunden=round(time.time() - t0, 1), rows=rows)
    name = f"mass_{a.name}" + (f"_{a.teil[0]}" if a.teil else "")
    (WORK / f"{name}.json").write_text(json.dumps(res))
    print(json.dumps({k: v for k, v in res.items() if k != "rows"}), flush=True)


if __name__ == "__main__":
    main()
