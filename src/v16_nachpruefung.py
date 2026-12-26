"""V16: Nachprüfung der Lösungen mit grossen Nachbarn mit einem stärkeren Orakel.

Die untere Schranke aus v16_grossnachbarn.py gilt für das Stern-Orakel mit den
Grenzen aus V15 (Kerne bis 12 Knoten, eigene Tests bis Ring 13, Filter
Ring - |S| <= 5). Dieses Skript prüft die Sterne und die grossen Typen im Träger
der Lösungen noch einmal ohne Filter: alle zusammenhängenden Mengen kleiner
Knoten bis 14 Knoten und Ring 16. Bleibt jeder Fund aus, enthält die Lösung
keine D-reduzierbare Scheibe, die dieses Modell sehen kann.

Speicher: ein Prozess, gemessen unter 3 GB.
"""
import json
import re
import sys

import fastred
import v12_frag
import v14_run
import v15_star
from v12_model import BIG
from v14_run import scan_big
from v15_model import Model15

K = 16


def word_of(label):
    """Grad und Klassenfolge aus einer Beschriftung wie '(8; 6,7,5,7,6,5,5,5)'."""
    d, seq = re.fullmatch(r"\((\d+); (.*)\)", label).groups()
    return int(d), tuple(BIG if c == "8+" else int(c) for c in seq.split(","))


def main():
    variants = sys.argv[1:] or ["own", "pub"]
    fastred.prepare(*range(4, 17))
    v12_frag.SHELLING = "fastred"
    model = Model15("b")
    v15_star.MODEL = model
    v15_star.EXCLUDE_PAIRS = False
    v15_star.K_RING = K
    v15_star.K_STAR = K
    v15_star.K_LOOKUP = 0
    v15_star.S_MAX = 14
    # Filter Ring - |S| abschalten, damit jede Menge bis Ring 16 getestet wird.
    v14_run.DIFF_SMALL_RING = 99
    v14_run.DIFF_BIG_RING = 99
    v14_run.K_LOOKUP = 0
    cache = {}
    out = {}
    for variant in variants:
        d = json.load(open(f"../results/v16_grossnachbarn_{variant}_K{K}.json"))
        tested = found = sets = incomplete = 0
        hits = []
        for s in d["support"]["stars"]:
            cands, info = v15_star.scan_star((s["type_index"], tuple(s["star"])))
            sets += info["sets"]
            if info["complete_size"] < min(v15_star.S_MAX, info["small_vertices"]):
                incomplete += 1
            for lagen, h, k, ops, ok in cands:
                if not ok or ops is None:
                    continue
                if h not in cache:
                    cache[h] = fastred.check(ops)["d_reducible"]
                tested += 1
                if cache[h]:
                    found += 1
                    hits.append({"star_type": s["type"], "ring": k, "size": len(lagen)})
        big_tested = big_found = 0
        for b in d["support"]["big_types"]:
            D, word = word_of(b["label"])
            for S, h, k, ops, ok in scan_big((D, word, K)):
                if not ok or ops is None:
                    continue
                if h not in cache:
                    cache[h] = fastred.check(ops)["d_reducible"]
                big_tested += 1
                if cache[h]:
                    big_found += 1
                    hits.append({"big_type": b["label"], "ring": k, "size": len(S)})
        out[variant] = {"lower_bound": d["lower_bound_fraction"], "stars": len(d["support"]["stars"]),
                        "connected_sets": sets, "stars_with_incomplete_enumeration": incomplete,
                        "disks_tested": tested, "d_reducible": found,
                        "big_types": len(d["support"]["big_types"]), "big_disks_tested": big_tested,
                        "big_d_reducible": big_found, "hits": hits[:20], "distinct_disks": len(cache)}
        print(f"{variant}: {len(d['support']['stars'])} Sterne, {sets} Mengen, {tested} Scheiben getestet, "
              f"{found} D-reduzierbar, {incomplete} Sterne unvollständig aufgezählt; "
              f"{len(d['support']['big_types'])} grosse Typen, {big_tested} Scheiben getestet, {big_found} D-reduzierbar",
              flush=True)
    json.dump(out, open(f"../results/v16_nachpruefung.json", "w"), indent=1)


if __name__ == "__main__":
    main()
