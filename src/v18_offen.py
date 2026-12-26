"""V18: Offenen Fall einer Suche mit Ringschranke vollständig nachprüfen.

Die Suche meldet einen offenen Fall, wenn alle Grade bestimmt sind, die
Endladung positiv ist und das Orakel keine reduzierbare Konfiguration findet.
Das Orakel aus V17 prüft je Anfrage höchstens 40 Kandidaten. Dieses Skript
zählt im Skelett des offenen Axle alle zusammenhängenden Mengen ohne diese
Grenze auf und prüft jede Scheibe mit fastred, einmal mit der Ringschranke des
Laufs und einmal mit Ringschranke 16.

Speicher: ein Prozess, unter 1 GB.

Aufruf:
    python3 v18_offen.py ERGEBNIS.json GRAD
"""
import ctypes
import json
import sys

import fastred
from discharge import v17_base as B
from discharge import v17_oracle as O


def exhaustive(d, low, upp, kmax, size_max=20, cap=4_000_000, node_cap=400_000_000):
    deg = list(upp)
    deg[0] = d
    P = [0]
    for p in range(1, 5 * d + 1):
        # Wie im Orakel: nur Positionen mit bestimmtem Grad bis 8, Fächer nur an bestimmten Speichen.
        if deg[p] > 8 or low[p] != upp[p]:
            continue
        if p > 2 * d:
            i = (p - 1) % d + 1
            if low[i] != upp[i] or low[i] < (p - 1) // d + 4:
                continue
        P.append(p)
    sk = O.Skeleton(d, low, upp)
    idx = {p: i for i, p in enumerate(P)}
    adj = (ctypes.c_uint64 * len(P))()
    for (u, v) in sk.adjacent:
        if u in idx and v in idx:
            adj[idx[u]] |= 1 << idx[v]
    gamma = (ctypes.c_int * len(P))(*[deg[p] for p in P])
    out = (ctypes.c_uint64 * cap)()
    complete = ctypes.c_int(0)
    cnt = O._lib.v17_enum(len(P), adj, gamma, -1, 4, size_max, kmax, out, cap, node_cap, ctypes.byref(complete))
    ring_of = O.all_slots(sk, P)
    seen = {}
    built = found = 0
    hits = []
    for c in range(cnt):
        mask = out[c]
        S = [P[i] for i in range(len(P)) if mask >> i & 1]
        conf = O.build_conf(sk, S, ring_of, 6, kmax)
        if conf is None:
            continue
        built += 1
        key = O.canonical(*conf)
        if key not in seen:
            ring, tris = O.disk(*conf)
            seen[key] = bool(fastred.check_disk(ring, tris)["d_reducible"])
        if seen[key]:
            found += 1
            hits.append({"ring": conf[1], "inner": len(S)})
    return {"kmax": kmax, "positions": len(P), "sets": int(cnt), "enumeration_complete": bool(complete.value),
            "configurations_built": built, "distinct_tested": len(seen), "d_reducible": found,
            "smallest_hits": sorted(hits, key=lambda h: (h["ring"], h["inner"]))[:5]}


def main():
    path, d = sys.argv[1], int(sys.argv[2])
    res = json.load(open(path))
    entry = res["runde1"][str(d)]
    axle = entry["open"]["axle"]
    low, upp = B.trivial_axle(d)
    for p, (lo, up) in axle.items():
        low[int(p)], upp[int(p)] = lo, up
    fastred.prepare(*range(5, 17))
    kmax = int(path.split("ring")[1].split(".")[0])
    out = {"degree": d, "axle": axle, "runs": [exhaustive(d, low, upp, kmax), exhaustive(d, low, upp, 16)]}
    for r in out["runs"]:
        print(f"Ringschranke {r['kmax']}: {r['positions']} Positionen, {r['sets']} Mengen "
              f"(vollständig: {r['enumeration_complete']}), {r['configurations_built']} Konfigurationen, "
              f"{r['distinct_tested']} verschiedene getestet, D-reduzierbar: {r['d_reducible']}, kleinste: {r['smallest_hits'][:2]}")
    json.dump(out, open(path.replace(".json", f"_offen{d}.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
