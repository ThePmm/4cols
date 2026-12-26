"""V4, Punkt 3: drei Stufen der Reduzierbarkeit auf den Kontrollfällen und dem Zensus aus V2.

(S) mengenbasierte D-Reduzierbarkeit, (B) Kempe-Kegel, (P) Kempe-Kegel im NC-Raum.

Aufruf: python3 v4_reducibility.py [k_max] [p_bis]
Standard ist k_max = 9. Ring 10 wird wegen der Laufzeit getrennt und nur auf den
Stufen (S) und (B) gerechnet, siehe v4_reducibility_k10.py. Für Ringe grösser als
p_bis (Standard 9) entfällt Stufe (P), die Einträge tragen dann P_computed = false.
Eingabe: results/v2_census.json
Ausgabe: results/v4_reducibility.json
"""
import hashlib
import json
import sys
import time
from multiprocessing import Pool

from configs import d_reducible, free_completion, named_examples
from v4_cone import completion_from_entry, lp_reducible

CENSUS = "../results/v2_census.json"
P_MAX = int(sys.argv[2]) if len(sys.argv) > 2 else 9


def classify(s, b, p):
    if s:
        return "S"
    if b:
        return "nur B"
    if p:
        return "nur P"
    return "keine"


def work(args):
    i, entry = args
    comp = completion_from_entry(entry)
    k = comp.k
    phi = comp.phi()
    s, rest = d_reducible(comp, phi)
    # Für grosse Ringe ist das Innere-Punkte-Verfahren deutlich schneller. Die
    # Entscheidung fällt über den Zielwert (0 oder 1), nicht über den Solver-Status.
    method = "highs-ipm" if k >= 9 else "highs"
    b, vb = lp_reducible(k, False, phi, method=method)
    p_computed = k <= P_MAX
    p = lp_reducible(k, True, phi, method=method)[0] if p_computed else b
    return {
        "idx": i, "core": entry["core"], "gamma": entry["gamma"], "k": k, "n": entry["n"],
        "phi_size": int(phi.sum()), "rest_size": int(rest.sum()),
        "S": bool(s), "B": bool(b), "P": bool(p), "P_computed": p_computed,
        "census_S_agrees": bool(s == entry["d_reducible"]),
        "census_phi_agrees": bool(int(phi.sum()) == entry["phi_size"]),
        "class": classify(s, b, p),
    }


def controls():
    out = []
    for name, core, gamma in named_examples():
        comp = free_completion(core, gamma)
        phi = comp.phi()
        s, _ = d_reducible(comp, phi)
        b, _ = lp_reducible(comp.k, False, phi)
        p, _ = lp_reducible(comp.k, True, phi)
        out.append({"name": name, "k": comp.k, "S": bool(s), "B": bool(b), "P": bool(p),
                    "class": classify(s, b, p)})
        print(f"{name:36s} Ring {comp.k}  S {'ja' if s else 'nein':4s}  B {'ja' if b else 'nein':4s}  "
              f"P {'ja' if p else 'nein'}")
    return out


if __name__ == "__main__":
    k_max = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    raw = open(CENSUS, "rb").read()
    census = json.loads(raw)
    tasks = [(i, e) for i, e in enumerate(census) if e["k"] <= k_max]
    # Grosse Ringe zuerst, damit die Last gleichmässig verteilt wird.
    tasks.sort(key=lambda a: (-a[1]["k"], a[1]["n"]))
    print(f"{len(tasks)} Konfigurationen mit Ring <= {k_max} aus {CENSUS}")
    ctrl = controls()
    t0 = time.time()
    with Pool(12) as pool:
        rows = []
        for j, r in enumerate(pool.imap_unordered(work, tasks, chunksize=1)):
            rows.append(r)
            if (j + 1) % 400 == 0:
                print(f"  {j + 1} von {len(tasks)} nach {time.time() - t0:.0f}s", flush=True)
    rows.sort(key=lambda r: r["idx"])
    elapsed = time.time() - t0

    summary = {}
    for r in rows:
        d = summary.setdefault(r["k"], {"S": 0, "nur B": 0, "nur P": 0, "keine": 0, "gesamt": 0})
        d[r["class"]] += 1
        d["gesamt"] += 1
    viol_sb = [r["idx"] for r in rows if r["S"] and not r["B"]]
    viol_bp = [r["idx"] for r in rows if r["B"] and not r["P"]]
    only_b = [r for r in rows if r["class"] == "nur B"]
    only_p = [r for r in rows if r["class"] == "nur P"]
    print(f"Laufzeit {elapsed:.0f}s")
    print("Ring   gesamt      S  nur B  nur P  keine")
    for k in sorted(summary):
        d = summary[k]
        print(f"{k:4d} {d['gesamt']:8d} {d['S']:6d} {d['nur B']:6d} {d['nur P']:6d} {d['keine']:6d}")
    print("Verletzungen S => B:", len(viol_sb), " B => P:", len(viol_bp))
    print("Abweichungen vom Zensus (S):", sum(not r["census_S_agrees"] for r in rows),
          " (|Phi|):", sum(not r["census_phi_agrees"] for r in rows))
    out = {
        "census_file": CENSUS, "census_sha256": hashlib.sha256(raw).hexdigest(),
        "census_entries": len(census), "k_max": k_max, "p_max": P_MAX, "configs": len(rows),
        "elapsed_seconds": round(elapsed, 1),
        "controls": ctrl,
        "summary": {str(k): v for k, v in sorted(summary.items())},
        "violations_S_implies_B": viol_sb, "violations_B_implies_P": viol_bp,
        "census_S_disagreements": [r["idx"] for r in rows if not r["census_S_agrees"]],
        "census_phi_disagreements": [r["idx"] for r in rows if not r["census_phi_agrees"]],
        "only_B": only_b, "only_P": only_p,
        "rows": [{k: r[k] for k in ("idx", "k", "n", "S", "B", "P", "P_computed", "class", "rest_size")} for r in rows],
    }
    with open("../results/v4_reducibility.json", "w") as f:
        json.dump(out, f)
    print("geschrieben: results/v4_reducibility.json")
