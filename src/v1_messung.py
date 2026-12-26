"""Misst, wie oft Kempes Verfahren auf zufälligen Triangulierungen scheitert.

Jeder Lauf erzeugt eine neue Triangulierung und eine zufällige
Eliminationsreihenfolge. Darauf laufen zwei Varianten der Farbwahl: `zufall`
wählt gleichverteilt unter den freien Farben, `kleinste` nimmt die Farbe mit der
kleinsten Nummer. Ein Lauf endet beim ersten Fehlschlag. Jeder Lauf hat einen
eigenen Seed, das Ergebnis hängt deshalb nicht von der Prozesszahl ab.

Aufruf: python3 v1_messung.py [Läufe pro Punkt], für n = 320 die Hälfte
Ergebnis: ../results/v1_messung.json
"""
import json
import math
import multiprocessing as mp
import random
import sys
import time
from collections import Counter

from triangulations import four_color, random_min5, random_triangulation
from v1_kempe import elimination_order, kempe_color, links

SEED = 1879
SIZES = (20, 40, 80, 160, 320)
FAMILIES = {"min5": random_min5, "zufall": random_triangulation}
POLICIES = ("zufall", "kleinste")
KEYS = ("free", "deg4", "deg5_adjacent", "deg5_single", "double", "double_fail",
        "double_fail_rev", "double_fail_both", "sim_fail", "sim_overlap")


class _Budget(Exception):
    pass


class _Limited:
    """Sicht auf eine Triangulierung, die `four_color` nach einem Knotenbudget abbricht.

    `four_color` liest `n` zweimal pro Suchknoten. Das Zählen dieser Zugriffe
    ergibt eine reproduzierbare Limite, die nicht von der Rechnerlast abhängt."""

    def __init__(self, t, perm, budget):
        self.adj = {perm[v]: {perm[u] for u in t.adj[v]} for v in range(t.n)}
        self._n, self._left = t.n, 2 * budget

    @property
    def n(self):
        self._left -= 1
        if self._left < 0:
            raise _Budget
        return self._n


def exact_color(t, rng, tries=10):
    """Eigentliche 4-Färbung als Zertifikat. Rückgabe: (Färbung, Weg).

    Zuerst läuft `four_color` mit höchstens 3n Suchknoten, bei Abbruch erneut
    nach zufälliger Umnummerierung. Der Aufwand von `four_color` streut bei
    grossem n stark. Nach `tries` Abbrüchen wird Kempes Verfahren mit anderen
    Eliminationsreihenfolgen wiederholt, bis ein Lauf ohne Fehlschlag endet."""
    perm = list(range(t.n))
    for _ in range(tries):
        try:
            c = four_color(_Limited(t, perm, 3 * t.n))
        except _Budget:
            rng.shuffle(perm)
            continue
        return (None if c is None else {v: c[perm[v]] for v in range(t.n)}), "four_color"
    while True:
        col, _, err = kempe_color(t, elimination_order(t, rng), rng.choice)
        if err is None:
            return col, "neue_reihenfolge"


def one_run(args):
    fam, n, j = args
    key = f"{SEED}-{fam}-{n}-{j}"
    rng = random.Random(key)
    t = FAMILIES[fam](n, rng)
    if fam == "min5":
        assert min(t.degrees()) >= 5
    order = elimination_order(t, rng)
    lk = links(t)
    out = {}
    for pol in POLICIES:
        crng = random.Random(f"{key}-{pol}")
        sizes = []
        _, stat, err = kempe_color(t, order, crng.choice if pol == "zufall" else min, lk,
                                   on_double=lambda s, d: sizes.append((s, d["fail"])))
        if err:
            err.pop("before")
        out[pol] = ([stat[k] for k in KEYS], sizes, err)
    colorable = None
    if any(o[2] for o in out.values()):
        c, how = exact_color(t, rng)
        assert c is not None and len(c) == t.n and all(c[u] != c[w] for u, w in t.edges())
        colorable = how
    return fam, n, j, out, colorable


def wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    m = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [m - h, m + h]


def ratio_ci(sd, sf, sdd, sdf, sff, runs, z=1.96):
    """Konfidenzintervall für sum(f)/sum(d) mit Läufen als unabhängigen Einheiten."""
    q = sf / sd
    var = (sff - 2 * q * sdf + q * q * sdd) * runs / (runs - 1)
    h = z * math.sqrt(var) / sd
    return [q - h, q + h]


def main(runs_base):
    t0 = time.time()
    points = {}
    with mp.Pool() as pool:
        for fam in FAMILIES:
            for n in SIZES:
                runs = runs_base // 2 if n == 320 else runs_base
                agg = {p: dict(tot=Counter(), fail_runs=0, double_runs=0, sim_runs=0,
                               m=Counter(), size_double=Counter(), size_fail=Counter(),
                               examples=[]) for p in POLICIES}
                checked = Counter()
                jobs = ((fam, n, j) for j in range(runs))
                for _, _, j, out, ok in pool.imap(one_run, jobs, chunksize=50):
                    if ok is not None:
                        checked[ok] += 1
                    for p, (vals, sizes, err) in out.items():
                        a, s = agg[p], dict(zip(KEYS, vals))
                        a["tot"].update(s)
                        a["fail_runs"] += err is not None
                        a["double_runs"] += s["double"] > 0
                        a["sim_runs"] += s["sim_fail"] > 0
                        d, f = s["double"], s["double_fail"]
                        a["m"].update(dd=d * d, df=d * f, ff=f * f)
                        for size, fail in sizes:
                            a["size_double"][size] += 1
                            a["size_fail"][size] += fail
                        if err and len(a["examples"]) < 5:
                            a["examples"].append(dict(run=j, **err))
                for p, a in agg.items():
                    T, m = a["tot"], a["m"]
                    D, F = T["double"], T["double_fail"]
                    failsizes = [s for s, c in a["size_fail"].items() if c]
                    points[f"{fam}/{n}/{p}"] = r = dict(
                        family=fam, n=n, policy=p, runs=runs, fail_runs=a["fail_runs"],
                        fail_rate=a["fail_runs"] / runs, fail_ci=wilson(a["fail_runs"], runs),
                        double_runs=a["double_runs"], sim_fail_runs=a["sim_runs"],
                        totals=dict(T), moments=dict(m),
                        double_fail_rate=F / D,
                        double_fail_ci=ratio_ci(D, F, m["dd"], m["df"], m["ff"], runs),
                        sim_fail_rate=T["sim_fail"] / D,
                        smallest_failing_size=min(failsizes, default=None),
                        failing_instances_certified=dict(checked),
                        size_double=dict(sorted(a["size_double"].items())),
                        size_fail=dict(sorted((k, v) for k, v in a["size_fail"].items() if v)),
                        examples=a["examples"])
                    print(f"{fam:7s} n={n:3d} {p:9s} Läufe mit Fehlschlag {r['fail_rate']:.4f} "
                          f"[{r['fail_ci'][0]:.4f},{r['fail_ci'][1]:.4f}]  Doppeltausch {D} "
                          f"davon gescheitert {F / D:.4f} [{r['double_fail_ci'][0]:.4f},"
                          f"{r['double_fail_ci'][1]:.4f}] rev {T['double_fail_rev'] / D:.4f} "
                          f"beide {T['double_fail_both'] / D:.4f} sim {T['sim_fail'] / D:.4f} "
                          f"kleinste {r['smallest_failing_size']} färbbar {dict(checked)} "
                          f"({time.time() - t0:.0f}s)", flush=True)
    with open("../results/v1_messung.json", "w") as fh:
        json.dump(dict(seed=SEED, runs=runs_base, points=points), fh, indent=1)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 10000)
