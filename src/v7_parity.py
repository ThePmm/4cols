"""Zusammenhang zwischen Parität von c(T) und Symmetrie. Schreibt results/v7_parity.json.

Für jede Isomorphieklasse der Stichprobe mit n <= 60 wird die Ordnung der
Automorphismengruppe bestimmt. Geprüft wird, ob der Überschuss gerader Werte
auch bei Triangulierungen ohne Symmetrie besteht."""
import json
import multiprocessing as mp

from scipy.stats import binomtest

from triangulations import icosahedron
from v7_lib import canonical_code, sample


def job(a):
    n, i, c = a
    _, order = canonical_code(icosahedron() if n == 12 else sample(n, i), True)
    return n, c, order


def main():
    data = json.load(open("../results/v7_sample.json"))["daten"]
    uniq = {}
    for r in data:
        if r["n"] <= 60:
            uniq.setdefault(r["code"], (r["n"], r["i"], r["c"]))
    with mp.Pool(18) as pool:
        res = pool.map(job, list(uniq.values()), chunksize=16)
    assert [o for n, _, o in res if n == 12] == [120]
    out = {}
    for name, lo, hi in (("n<=20", 12, 20), ("21..24", 21, 24), ("26..30", 26, 30), ("32..40", 32, 40), ("42..60", 42, 60)):
        for sym in (False, True):
            sel = [c for n, c, o in res if lo <= n <= hi and (o > 1) == sym]
            if sel:
                e = sum(c % 2 == 0 for c in sel)
                out[f"{name}, {'mit' if sym else 'ohne'} Symmetrie"] = {
                    "klassen": len(sel), "gerade": e, "anteil": e / len(sel),
                    "p_gegen_1/2": binomtest(e, len(sel)).pvalue}
    json.dump(out, open("../results/v7_parity.json", "w"), indent=1)
    for k, v in out.items():
        print(k, v)


if __name__ == "__main__":
    main()
