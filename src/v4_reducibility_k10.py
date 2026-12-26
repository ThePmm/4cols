"""V4, Punkt 3, Ring 10: Stufen (S) und (B) für die Konfigurationen des Zensus.

Die LPs für Ring 10 laufen bei zulässigen Fällen lange. Das Skript arbeitet
deshalb mit Zeitbudget und ist fortsetzbar: Es liest vorhandene Ergebnisse,
rechnet die fehlenden Konfigurationen (kleine LPs zuerst) und schreibt nach
Ablauf des Budgets den Zwischenstand. Stufe (P) entfällt, weil (B) im NC-Raum
liegt (v4_structure.py).

Aufruf: python3 v4_reducibility_k10.py [Sekunden]
        python3 v4_reducibility_k10.py [Sekunden] retry   (unentschiedene LPs wiederholen)
Eingabe: results/v2_census.json
Ausgabe: results/v4_reducibility_k10.json
"""
import json
import os
import sys
import time
from multiprocessing import Pool

from configs import d_reducible
from v4_cone import completion_from_entry, cone_infeasible_by_status, lp_reducible

CENSUS = "../results/v2_census.json"
OUT = "../results/v4_reducibility_k10.json"


METHOD = "highs-ipm"
LIMIT = 90


def work(args):
    i, entry = args
    comp = completion_from_entry(entry)
    phi = comp.phi()
    s, rest = d_reducible(comp, phi)
    how = "Maximierung"
    try:
        b = bool(lp_reducible(comp.k, False, phi, method=METHOD, time_limit=LIMIT)[0])
    except RuntimeError:
        # Maximierung endet nicht in der Zeitgrenze. Zweite Formulierung: Zulässigkeits-LP.
        b = True if cone_infeasible_by_status(comp.k, False, phi) else None
        how = "Zulässigkeits-LP"
    return {"idx": i, "k": comp.k, "n": entry["n"], "gamma": entry["gamma"], "core": entry["core"],
            "rest_size": int(rest.sum()), "S": bool(s), "B": b, "B_method": how,
            "census_S_agrees": bool(s == entry["d_reducible"])}


if len(sys.argv) > 2 and sys.argv[2] == "retry":
    LIMIT = 20

if __name__ == "__main__":
    budget = float(sys.argv[1]) if len(sys.argv) > 1 else 480.0
    census = json.load(open(CENSUS))
    done = {}
    if os.path.exists(OUT):
        done = {r["idx"]: r for r in json.load(open(OUT))["rows"]}
    if len(sys.argv) > 2 and sys.argv[2] == "retry":
        # Unentschiedene Fälle wiederholen. Sie fallen nach kurzer Zeitgrenze auf das Zulässigkeits-LP zurück.
        done = {i: r for i, r in done.items() if r["B"] is not None}
    tasks = [(i, e) for i, e in enumerate(census) if e["k"] == 10 and i not in done]
    # Viele Kernknoten bedeuten kleine Restmengen und schnelle LPs.
    tasks.sort(key=lambda a: -a[1]["n"])
    total = sum(1 for e in census if e["k"] == 10)
    print(f"{len(done)} von {total} vorhanden, {len(tasks)} offen, Budget {budget:.0f}s", flush=True)
    t0 = time.time()
    with Pool(12) as pool:
        pending = [(t, pool.apply_async(work, (t,))) for t in tasks]
        for t, res in pending:
            remaining = budget - (time.time() - t0)
            if remaining <= 0:
                break
            try:
                r = res.get(timeout=remaining)
                done[r["idx"]] = r
            except Exception as exc:        # Zeitüberschreitung oder LP nicht entscheidbar
                if type(exc).__name__ != "TimeoutError":
                    print("Fehler bei", t[0], exc, flush=True)
                break
        # Bereits fertige Ergebnisse hinter der Abbruchstelle mitnehmen.
        for t, res in pending:
            if t[0] not in done and res.ready() and res.successful():
                r = res.get()
                done[r["idx"]] = r
        pool.terminate()
    rows = [done[i] for i in sorted(done)]
    summary = {"gesamt_im_zensus": total, "gerechnet": len(rows),
               "S": sum(r["S"] for r in rows),
               "nur B": sum((not r["S"]) and r["B"] is True for r in rows),
               "keine": sum((not r["S"]) and r["B"] is False for r in rows),
               "B_unentschieden": sum(r["B"] is None for r in rows),
               "B_ueber_Zulaessigkeits_LP": sum(r.get("B_method") == "Zulässigkeits-LP" for r in rows),
               "verletzungen_S_impliziert_B": sum(r["S"] and r["B"] is False for r in rows),
               "abweichungen_vom_zensus": sum(not r["census_S_agrees"] for r in rows)}
    with open(OUT, "w") as f:
        json.dump({"summary": summary, "rows": rows}, f)
    print(summary, f"({time.time() - t0:.0f}s)")
