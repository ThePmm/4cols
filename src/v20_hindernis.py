"""V20: Untersuchung einzelner offener Fälle.

Für eine Region W prüft das Skript jede Speiche als Senke einer neuen Regel in
den Stufen A bis D. Die Probe läuft auf der Seite der Senke (wie in
v19_chain.py). Das Ergebnis je Kandidat ist «nimmt auf» (kein offener Fall),
die Liste der offenen Fälle auf der Seite der Senke oder «Grenze» (Knoten-
oder Fallgrenze erreicht). Mit --tiefe 2 wird jeder offene Fall der Senke
ebenso untersucht. So entsteht die Kette der offenen Fälle.

Aufruf:
    python3 v20_hindernis.py NAME REGELDATEI OFFEN.json INDEX [INDEX ...]
        [--knoten 600] [--faelle 30] [--tiefe 1] [--stufen A B C D]

Ergebnis: results/v20_work/<NAME>.json
"""
from __future__ import annotations

import argparse
import json
import time

from discharge import v19_core  # noqa: F401  (grösserer Rechenkern, vor allen Rechnungen)
from discharge import v19_rules as R
from discharge import v20_rules as V
import v19_chain as CH
import v19_stage as ST
import v20_chain as C20
import v20_loop as L20

WORK = L20.WORK


def probe(ev, base, tmp, o, a, depth, exclude=None, seen=()):
    """Untersucht alle Senken der Region o."""
    d = o["degree"]
    comp = C20.completion(o)
    out = dict(muster=C20.pattern(o), ladung=o["charge"], kandidaten=[])
    for x in range(1, d + 1):
        if x == exclude:
            continue
        lo, up = comp["low"][x], comp["upp"][x]
        if not (lo >= 9 or lo == up):
            continue
        keys = set()
        for level in a.stufen:
            ent = CH.candidate(comp, x, level)
            if ent is None:
                continue
            key = ST.mirror_key(ent)
            if key in keys:
                continue
            keys.add(key)
            rec = dict(speiche=x, senke=f"{lo}" if lo < 9 else "9+", stufe=level, regel=R.describe(ent),
                       spiegel=V.relation(ent), bedingungen=len(ent) - 2)
            R.write_rules(base, [(ent, "Probe")], tmp)
            t0 = time.time()
            res = []
            limit = False
            for e in ((9, 10, 11) if lo >= 9 else (lo,)):
                ax = CH.sink_axle(ent, e)
                if ax is None:
                    continue
                opened = ev.restricted(e, ax[0], ax[1], tmp, a.knoten, a.faelle)
                if opened is None:
                    limit = True
                    break
                res += opened
            rec["sekunden"] = round(time.time() - t0, 1)
            if limit:
                rec["ergebnis"] = "Grenze"
            elif not res:
                rec["ergebnis"] = "nimmt auf"
                if lo >= 9:
                    ax = CH.sink_axle(ent, 12)
                    rec["schranke12"] = ev.bound12(ax[0], ax[1], tmp) if ax else None
            else:
                rec["ergebnis"] = f"{len(res)} offen"
                rec["offen"] = [dict(muster=C20.pattern(v), ladung=v["charge"]) for v in res]
                rec["kreis"] = any(C20.pattern(v) in seen + (out["muster"],) for v in res)
                if depth > 1:
                    rec["weiter"] = [probe(ev, tmp_rules(base, ent, tmp), tmp.with_suffix(f".{depth}"), v, a,
                                           depth - 1, exclude=1, seen=seen + (out["muster"],))
                                     for v in res[:a.breite]]
            out["kandidaten"].append(rec)
            print(f"{'  ' * (a.tiefe - depth)}{out['muster']} Speiche {x} ({rec['senke']}) Stufe {level} "
                  f"[{rec['spiegel']}]: {rec['ergebnis']}"
                  + (f" {[v['muster'] for v in rec['offen']][:8]}" if "offen" in rec else "")
                  + f", {rec['sekunden']} s", flush=True)
    return out


def tmp_rules(base, ent, tmp):
    """Regeldatei mit der Kandidatenregel als neue Basis für die nächste Stufe der Kette."""
    path = tmp.with_suffix(".basis")
    R.write_rules(base, [(ent, "Kette")], path)
    return path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("rules")
    ap.add_argument("offen")
    ap.add_argument("index", type=int, nargs="+")
    ap.add_argument("--knoten", type=int, default=600)
    ap.add_argument("--faelle", type=int, default=30)
    ap.add_argument("--tiefe", type=int, default=1)
    ap.add_argument("--breite", type=int, default=3)
    ap.add_argument("--kmax", type=int, default=14)
    ap.add_argument("--stufen", nargs="*", default=["A", "B", "C", "D"])
    a = ap.parse_args()
    opened = json.load(open(a.offen))
    ev = CH.Evaluator(a.kmax)
    tmp = WORK / f"{a.name}.rules"
    res = []
    for i in a.index:
        print(f"Region {i}", flush=True)
        res.append(dict(index=i, **probe(ev, a.rules, tmp, opened[i], a, a.tiefe)))
        (WORK / f"{a.name}.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
