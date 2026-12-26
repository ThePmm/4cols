"""V5-Gegenprobe: Wie gut decken die echten Triangulierungen aus v5_run.py die
y-Spalten (grosse Knoten) ab? Verwendet dieselbe Stichprobe wie v5_run.py im
Modell D = 8 (gleicher Seed, gleiche Reihenfolge).

Aufruf: python3 v5_check_samples.py
"""
import json
import random

from v5_model import Model
from v5_run import SEED, real_samples


def main():
    m = Model(8)
    samples = real_samples(m, random.Random(SEED))
    nt = len(m.types)
    by_n = {}
    hit = set()
    for e in samples:
        big = any(j >= nt for j in e["z"])
        a = by_n.setdefault(str(e["n"]), [0, 0])
        a[0] += int(big)
        a[1] += 1
        hit |= {j for j in e["z"] if j >= nt}
    out = {
        "seed": SEED,
        "triangulations": len(samples),
        "with_big_vertex": sum(a[0] for a in by_n.values()),
        "with_big_vertex_by_n": by_n,
        "y_columns_hit": len(hit),
        "y_columns": len(m.ycols),
        "small_types_hit": len({j for e in samples for j in e["z"] if j < nt}),
        "small_types": nt,
    }
    with open("../results/v5_check_samples.json", "w") as f:
        json.dump(out, f, indent=1)
    print(out)


if __name__ == "__main__":
    main()
