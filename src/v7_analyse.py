"""Kennzahlen aus den Rohdaten von V7. Schreibt results/v7_summary.json."""
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction

import numpy as np
from scipy.stats import chisquare

R = "../results/"


def quant(a):
    q = np.quantile(a, [0, 0.01, 0.05, 0.5, 0.95, 1])
    return {k: float(x) for k, x in zip(("min", "p1", "p5", "median", "p95", "max"), q)}


def load_classes():
    """Stichprobe ohne Wiederholungen. Isomorphe Triangulierungen zählen einmal,
    weil bei kleinem n wenige Klassen sehr oft gezogen werden. Für n > 60 wurde
    kein kanonischer Code berechnet."""
    raw = json.load(open(R + "v7_sample.json"))["daten"]
    uniq = {}
    for r in raw:
        # Ringmessungen liegen nur bei den ersten Stichproben vor.
        key = r["code"] or (r["n"], r["i"])
        if key not in uniq or (r["r5"] and not uniq[key]["r5"]):
            uniq[key] = r
    return raw, list(uniq.values())


def main():
    raw, data = load_classes()
    drawn = Counter(r["n"] for r in raw)
    by = defaultdict(list)
    for r in data:
        by[r["n"]].append(r)
    S = {}

    # a. Wachstum
    rows = []
    for n, rs in sorted(by.items()):
        cs = sorted(r["c"] for r in rs)
        lg = [math.log10(c) for c in cs]
        rows.append({"n": n, "stichproben": drawn[n], "klassen": len(cs), "c_min": cs[0],
                     "c_median": float(np.median(cs)), "c_max": cs[-1], "lg_median": float(np.median(lg)),
                     "lg_min": lg[0]})
    S["wachstum"] = rows

    def slope(key, lo):
        xs = [r["n"] for r in rows if r["n"] >= lo]
        ys = [r[key] for r in rows if r["n"] >= lo]
        b, a = np.polyfit(xs, ys, 1)
        return {"ab_n": lo, "steigung_log10": float(b), "faktor_pro_knoten": float(10 ** b), "achse": float(a)}
    S["steigung"] = {"median": [slope("lg_median", x) for x in (12, 30)],
                     "minimum": [slope("lg_min", x) for x in (12, 30)]}
    S["groesste_abweichung_median"] = max(abs(r["lg_median"] - S["steigung"]["median"][1]["achse"]
                                             - r["n"] * S["steigung"]["median"][1]["steigung_log10"])
                                         for r in rows if r["n"] >= 30)
    S["trennend"] = {"mit_dreieck": sum(r["s3"] > 0 for r in data), "mit_3_oder_4": sum(r["s3"] + r["s4"] > 0 for r in data)}

    # b. Reste
    S["klassen_gesamt"] = len(data)
    S["reste"] = {}
    for m in (2, 3, 4, 5, 6, 7, 8, 9):
        for name, sel in (("n<=24", lambda n: n <= 24), ("n>=26", lambda n: n >= 26), ("n>=40", lambda n: n >= 40)):
            cnt = Counter(r["c"] % m for r in data if sel(r["n"]))
            v = [cnt[j] for j in range(m)]
            S["reste"][f"mod {m}, {name}"] = {"anzahl": v, "p_gleichverteilt": float(chisquare(v).pvalue)}
    S["gerade_je_n"] = {n: [sum(r["c"] % 2 == 0 for r in data if r["n"] == n),
                            sum(r["n"] == n for r in data)] for n in by}
    S["durch3_je_n"] = {n: [sum(r["c"] % 3 == 0 for r in data if r["n"] == n),
                            sum(r["n"] == n for r in data)] for n in by}

    # c. Grad 5
    F, rr, per_n, rho = [], [], defaultdict(list), []
    neg = zero = 0
    worst = None
    for r in data:
        for v, x, y in r["r5"]:
            X, Y = sum(x), sum(y)
            g = x[0] + x[1] - y[0]
            f = Y / (X + Y)
            F.append(f)
            rr.append(g / X)
            rho.append((3 * X + Y) / (X + 2 * Y))
            neg += g < 0
            zero += g == 0
            if g <= 0:
                assert 3 * Y >= 2 * (X + Y)
            assert Fraction(Y, X + Y) == (2 - 5 * Fraction(g, X)) / (3 - 5 * Fraction(g, X))
            per_n[r["n"]].append(f)
            if worst is None or f < worst[0]:
                worst = (f, r["n"], r["i"], v, x, y, r["s3"], r["s4"])
    S["F5"] = {"anzahl": len(F), **quant(F), "minimum_bei": worst, "je_n": {n: quant(a) for n, a in per_n.items()}}
    S["gamma"] = {"negativ": neg, "null": zero, "positiv": len(F) - neg - zero, "anteil_g<=0": (neg + zero) / len(F),
                  "relativ_zu_X": quant(rr), "rho": quant(rho),
                  "null_bei_n": dict(Counter(r["n"] for r in data for _, x, y in r["r5"] if x[0] + x[1] == y[0])),
                  "negativ_bei_n": dict(Counter(r["n"] for r in data for _, x, y in r["r5"] if x[0] + x[1] < y[0]))}

    # d. Grad 6
    F6, per6, w6 = [], defaultdict(list), None
    for r in data:
        for v, good, tot in r["r6"]:
            f = good / tot
            F6.append(f)
            per6[r["n"]].append(f)
            if w6 is None or f < w6[0]:
                w6 = (f, r["n"], r["i"], v, good, tot, r["s3"], r["s4"])
    S["F6"] = {"anzahl": len(F6), **quant(F6), "minimum_bei": w6, "je_n": {n: quant(a) for n, a in per6.items()}}
    # Bester Knoten vom Grad 5 pro Triangulierung
    bestv = [max(sum(y) / (sum(x) + sum(y)) for _, x, y in r["r5"]) for r in data if r["r5"]]
    S["F5_bester_knoten"] = quant(bestv)
    json.dump(S, open(R + "v7_summary.json", "w"), indent=1)
    return S


if __name__ == "__main__":
    S = main()
    for k, v in S.items():
        if k in ("wachstum",):
            for r in v:
                print(r)
        elif isinstance(v, dict):
            print("==", k)
            for a, b in v.items():
                print("  ", a, b)
        else:
            print(k, v)
    ann = json.load(open(R + "v7_anneal.json"))["daten"]
    print("== gezielte Suche: Modus, n, Minimum, Anzahl Läufe am Minimum, s3, s4, c")
    for m in ("F5", "F5z", "F6", "F6z", "c", "cz"):
        for n in sorted({r["n"] for r in ann}):
            rs = [r for r in ann if r["mode"] == m and r["n"] == n and r["best"] is not None]
            if rs:
                b = min(rs, key=lambda r: (r["best"], r["s3"] + r["s4"]))
                print("  ", m, n, round(b["best"], 4), sum(abs(r["best"] - b["best"]) < 1e-12 for r in rs),
                      "/", len(rs), b["s3"], b["s4"], b["c"])
    for g in json.load(open(R + "v7_geodesic.json")):
        out = [g["f"], g["n"], g["c"], round(math.log10(g["c"]), 4), [g["c"] % m for m in (2, 3, 4, 5)]]
        if "ring5" in g:
            X, Y = map(sum, g["ring5"])
            gam = g["ring5"][0][0] * 2 - g["ring5"][1][0]
            out += ["F5", round(Y / (X + Y), 4), "gamma/X", round(gam / X, 4), "F6", [round(a / b, 4) for a, b in g["ring6"]]]
        print("geodätisch", *out)
