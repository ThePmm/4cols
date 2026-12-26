"""Gegenproben und Laufzeitmessung für fastred.

Aufruf: python3 fastred_test.py            alle Gegenproben und Messungen
        python3 fastred_test.py NAME ...   nur die genannten Teile

Teile: types, closure, census, disks, franklin, v19, literature, shelling,
       naive, fork, errors, bench.
Jeder Teil schreibt results/fastred_NAME.json und bricht bei einer Abweichung ab.
"""
from __future__ import annotations

import json
import multiprocessing as mp
import random
import statistics
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

import fastred
from ringlib import largest_consistent_subset, n_types, ring_types, run_ops

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
DATA = ROOT / "src" / "fastred" / "data"


def test_types():
    """Typenzahlen gegen Aufzählung (k <= 13) und gegen Burnside (k <= K_MAX).

    Unter S_4 hat die Identität 3^k + 3(-1)^k Fixpunkte auf den eigentlichen
    Färbungen des Kreises. Jede der sechs Transpositionen fixiert die Färbungen
    mit den beiden übrigen Farben, also 1 + (-1)^k. Alle anderen Permutationen
    lassen höchstens eine Farbe fest und haben keine Fixpunkte."""
    counts = {}
    for k in range(3, fastred.K_MAX + 1):
        sg = (-1) ** k
        num = 3 ** k + 3 * sg + 6 * (1 + sg)
        assert num % 24 == 0
        counts[k] = fastred.n_types(k)
        assert counts[k] == num // 24, k
        fastred.prepare(k)      # prüft intern, dass die Aufzählung dieselbe Zahl liefert
        if k <= 13:
            assert counts[k] == len(ring_types(k)), k
    return {"counts": counts, "enumerated_up_to": 13, "burnside_up_to": fastred.K_MAX}


def test_closure():
    """Hülle beliebiger Typmengen und Phi als Mengen gegen ringlib.

    Zufallsmengen aus Komplementen weniger Typen treffen auch Fälle, die bei
    Phi-Komplementen echter Scheiben nicht vorkommen."""
    rng = np.random.default_rng(5)
    n = nonempty = 0
    for k in range(4, 10):
        for _ in range(60):
            mask = rng.random(n_types(k)) < rng.choice([0.5, 0.8, 0.9, 0.95, 0.98, 0.995])
            a, b = largest_consistent_subset(k, mask), fastred.largest_consistent_subset(k, mask)
            assert (a == b).all()
            n += 1
            nonempty += bool(a.any() and (a != mask).any())
    return {"random_masks": n, "partial_results": nonempty}


def test_census():
    """Alle Einträge des Zensus aus V2 über den expliziten Graphen.

    Bis Ring 8 vergleicht der Test zusätzlich die Mengen selbst. Das prüft auch
    die Umrechnung auf die Reihenfolge des übergebenen Rings."""
    from v4_cone import completion_from_entry

    entries = json.load(open(RESULTS / "v2_census.json"))
    per_k, masks = {}, 0
    for e in entries:
        comp = completion_from_entry(e)
        r = fastred.check_disk(*fastred.completion_disk(comp), want_rest=True, want_phi=True)
        assert (r["k"], r["types"], r["phi"], r["d_reducible"], r["rest"]) == (
            e["k"], e["types"], e["phi_size"], e["d_reducible"], e["rest_size"]), e
        if r["k"] <= 8:
            phi = comp.phi()
            assert (phi == r["phi_mask"]).all(), e
            assert (largest_consistent_subset(r["k"], ~phi) == r["rest_mask"]).all(), e
            masks += 1
        per_k[r["k"]] = per_k.get(r["k"], 0) + 1
    return {"configurations": len(entries), "per_ring": dict(sorted(per_k.items())),
            "compared_as_sets": masks,
            "d_reducible": sum(e["d_reducible"] for e in entries)}


def test_disks():
    """Alle verschiedenen Schälfolgen aus V6 gegen die gespeicherten Werte.

    Für 200 davon vergleicht der Test Phi zusätzlich als Menge mit run_ops."""
    seen = {}
    for e in json.load(open(RESULTS / "v6_disks.json")):
        seen.setdefault(json.dumps(e["ops"]), e)
    per_k = {}
    for e in seen.values():
        r = fastred.check(e["ops"])
        assert (r["k"], r["types"], r["phi"], r["d_reducible"], r["rest"]) == (
            e["k"], e["types"], e["phi"], e["d_reducible"], e["rest"]), e
        per_k[r["k"]] = per_k.get(r["k"], 0) + 1
    sample = random.Random(1).sample(list(seen.values()), 200)
    for e in sample:
        k, v = run_ops(e["ops"], dtype=np.float64)
        assert ((v > 0) == fastred.check(e["ops"], want_phi=True)["phi_mask"]).all(), e
    return {"distinct_disks": len(seen), "per_ring": dict(sorted(per_k.items())),
            "phi_compared_as_sets": len(sample),
            "d_reducible": sum(e["d_reducible"] for e in seen.values())}


def test_franklin():
    from configs import core_from_ops

    core = core_from_ops((("E", 2), ("E", 3), ("E", 4), ("E", 5), ("C", 0)))
    r = fastred.check_config(core, (6,) * 7)
    assert (r["k"], r["types"], r["phi"], r["d_reducible"], r["rest"]) == (
        12, 22144, 2756, False, 14061)
    return {x: r[x] for x in ("k", "types", "phi", "d_reducible", "rest", "seconds")}


def read_conf(path):
    """Liest das Konfigurationsformat von Robertson, Sanders, Seymour und Thomas.

    Kopfzeile: Knotenzahl der freien Vervollständigung, Ringgrösse, Zahl der
    fortsetzbaren Ringfärbungen, Grösse der grössten konsistenten Restmenge.
    Danach folgen eine Zeile mit dem Kontrakt, die Nachbarlisten in Drehrichtung
    (Knoten 1..r bilden den Ring) und Koordinaten. Rückgabe: Liste von
    (Name, ring, tris, phi, rest)."""
    out = []
    for block in path.read_text().split("\n\n"):
        lines = [ln for ln in block.splitlines() if ln.strip()]
        if not lines:
            continue
        n, r, phi, rest = map(int, lines[1].split())
        tris = set()
        for ln in lines[3:3 + n]:
            v, d, *nb = map(int, ln.split())
            assert len(nb) == d
            pairs = list(zip(nb, nb[1:]))
            if v > r:
                pairs.append((nb[-1], nb[0]))
            tris |= {tuple(sorted((v, a, b))) for a, b in pairs}
        out.append((lines[0].strip(), list(range(1, r + 1)), sorted(tris), phi, rest))
    return out


def test_v19():
    """Alle 6929 Listenkerne ohne externe Regeldatei oder Referenzprogramme."""
    items = read_conf(RESULTS / "v19_work/s5_kopf.conf")
    if len(items) != 6929:
        raise ValueError("Unvollständige V19-Liste")
    counts = {}
    for i, (ident, ring, tris, phi, rest) in enumerate(items, 1):
        result = fastred.check_disk(ring, tris)
        if (int(ident) != i or result["k"] != len(ring) or result["phi"] != phi
                or result["rest"] != rest or rest or not result["d_reducible"]):
            raise ValueError(f"Fehler bei Kern {ident}: {result}")
        counts[len(ring)] = counts.get(len(ring), 0) + 1
        if i % 1000 == 0:
            print(f"V19: {i} von {len(items)}", flush=True)
    return {"configurations": len(items), "d_reducible": len(items),
            "matching_extensions": len(items), "per_ring": dict(sorted(counts.items()))}


def test_literature():
    """Die 633 Konfigurationen von RSST (1997) und die 2822 von Steinberger (2009).

    Beide Dateien nennen pro Konfiguration |Phi| und die Grösse der Restmenge.
    Das zugehörige Programm reduce.c prüft beide Werte. Sie sind deshalb eine
    von diesem Projekt unabhängige Referenz."""
    out = {}
    for name, count in (("rsst_633", 633), ("steinberger_2822", 2822)):
        confs = read_conf(DATA / f"{name}.conf")
        assert len(confs) == count
        per_k = {}
        for ident, ring, tris, phi, rest in confs:
            r = fastred.check_disk(ring, tris)
            assert (r["phi"], r["rest"]) == (phi, rest), (name, ident, r, phi, rest)
            a = per_k.setdefault(r["k"], {"count": 0, "d_reducible": 0, "ms": []})
            a["count"] += 1
            a["d_reducible"] += r["d_reducible"]
            a["ms"].append(1e3 * r["seconds"])
        for a in per_k.values():
            ms = a.pop("ms")
            a["ms_median"], a["ms_max"] = round(statistics.median(ms), 2), round(max(ms), 2)
        out[name] = {"configurations": count,
                     "d_reducible": sum(a["d_reducible"] for a in per_k.values()),
                     "per_ring": dict(sorted(per_k.items()))}
    return out


def test_shelling():
    """Länge der Zwischenringe auf den veröffentlichten Konfigurationen.

    Zählt, wie oft v6_disks.shelling_ops mit einer Grenze von K_MAX scheitert, und
    misst den Überschuss des Zwischenrings über den Endring für fastred.shelling."""
    import v6_disks

    out = {}
    saved = v6_disks.K_WORK_MAX
    for name in ("rsst_633", "steinberger_2822"):
        failed, excess = 0, {}
        for _, ring, tris, _, _ in read_conf(DATA / f"{name}.conf"):
            v6_disks.K_WORK_MAX = fastred.K_MAX
            failed += v6_disks.shelling_ops(ring, tris) is None
            v6_disks.K_WORK_MAX = saved
            peak = fastred._peak_and_cost(fastred.shelling(ring, tris)[0])[0]
            excess[peak - len(ring)] = excess.get(peak - len(ring), 0) + 1
        out[name] = {"shelling_ops_failed": failed, "excess": dict(sorted(excess.items()))}
    return out


# ---------------------------------------------------------------------------
# Zufällige Scheiben mit grossem Ring
# ---------------------------------------------------------------------------

def random_disks(k, count, seed, slack):
    """Scheiben mit Ring k aus Triangulierungen mit Minimalgrad 5.

    slack begrenzt k - n (n: Zahl der inneren Knoten). Kleine Werte liefern
    dicke Scheiben, die meist D-reduzierbar sind."""
    from triangulations import random_min5
    from v6_disks import disk_of, grow

    rng = random.Random(seed)
    out = []
    while len(out) < count:
        t = random_min5(rng.choice([40, 60, 80]), rng)
        for _ in range(60):
            n = rng.randrange(max(1, k - slack[1]), k - slack[0] + 1)
            S = grow(t, rng, n)
            d = disk_of(t, S)
            if d is not None and len(d[0]) == k:
                out.append((d[0], d[1], n))
                break
    return out[:count]


def fnv(mask):
    h = 1469598103934665603
    for x in mask.tolist():
        h = (h ^ int(x)) * 1099511628211 & (1 << 64) - 1
    return f"{h:016x}"


def _naive(job):
    ring, tris, n = job
    ops = fastred.check_disk(ring, tris)["ops"]
    r = fastred.check(ops, want_rest=True)
    line = " ".join(f"{op}{i}" for op, i in ops)
    t0 = time.time()
    p = subprocess.run([str(DATA.parent / "naive")], input=line + "\n", text=True,
                       capture_output=True, check=True)
    k, types, phi, rest, h = p.stdout.split()
    assert (int(k), int(types), int(phi), int(rest)) == (r["k"], r["types"], r["phi"], r["rest"]), ops
    assert h == fnv(r["rest_mask"]), ops
    return {"k": r["k"], "n_int": n, "phi": r["phi"], "rest": r["rest"],
            "seconds_fastred": round(r["seconds"], 4), "seconds_naive": round(time.time() - t0, 1)}


def test_naive():
    """Ring 11 bis 16 gegen das unabhängige C-Programm naive.c.

    Verglichen werden |Phi|, die Grösse der Restmenge und ein Hash der Restmenge."""
    subprocess.run(["make", "-s", "-C", str(DATA.parent), "naive"], check=True)
    jobs = []
    for k, c in ((16, 4), (15, 6), (14, 10), (13, 20), (12, 30), (11, 30)):
        jobs += random_disks(k, c, 100 + k, (1, 6))
    fastred.prepare(*range(11, 17))
    with mp.get_context("fork").Pool(12) as pool:
        rows = pool.map(_naive, jobs, chunksize=1)
    per_k = {}
    for r in rows:
        a = per_k.setdefault(r["k"], {"disks": 0, "empty": 0, "nonempty": 0})
        a["disks"] += 1
        a["nonempty" if r["rest"] else "empty"] += 1
    return {"per_ring": dict(sorted(per_k.items())), "rows": rows}


def _fork_job(ops):
    r = fastred.check(ops)
    return r["k"], r["phi"], r["rest"]


def test_fork():
    """Gleiche Ergebnisse seriell und in 16 Prozessen, mit und ohne prepare."""
    entries = json.load(open(RESULTS / "v6_disks.json"))[::40]
    ops = [e["ops"] for e in entries]
    ref = [(e["k"], e["phi"], e["rest"]) for e in entries]
    code = ("import sys, json, multiprocessing as mp, fastred_test as t\n"
            "ops = json.load(sys.stdin)\n"
            "with mp.get_context('fork').Pool(16) as p:\n"
            "    print(json.dumps(p.map(t._fork_job, ops, chunksize=5)))\n")
    cold = subprocess.run([sys.executable, "-c", code], input=json.dumps(ops), text=True,
                          capture_output=True, check=True, cwd=ROOT / "src")
    assert [tuple(x) for x in json.loads(cold.stdout)] == ref
    fastred.prepare(*range(4, 12))
    with mp.get_context("fork").Pool(16) as pool:
        assert pool.map(_fork_job, ops, chunksize=5) == ref
    return {"disks": len(ops), "processes": 16}


def test_errors():
    """Ungültige Eingaben müssen eine Ausnahme auslösen und nicht abstürzen."""
    bad = [lambda: fastred.check([("C", 0)]), lambda: fastred.check([("E", 3)]),
           lambda: fastred.check([("E", 0)] * 16), lambda: fastred.check([("X", 0)]),
           lambda: fastred.check_disk([0, 1, 2, 3], [(0, 1, 2)]),
           lambda: fastred.check_disk([0, 2, 1, 3], [(0, 1, 2), (0, 2, 3)]),
           lambda: fastred.largest_consistent_subset(5, np.ones(3, bool)),
           lambda: fastred.n_types(2)]
    for f in bad:
        try:
            f()
        except ValueError:
            continue
        raise AssertionError("ungültige Eingabe wurde angenommen")
    return {"cases": len(bad)}


def bench():
    """Laufzeiten pro Scheibe für Ring 10 bis 16, ein Prozess, ohne Tabellenaufbau."""
    out = {}
    for k in range(10, 17):
        code = f"import time, fastred; t = time.time(); fastred.prepare({k}); print(time.time() - t)"
        cold = float(subprocess.run([sys.executable, "-c", code], text=True, capture_output=True,
                                    check=True, cwd=ROOT / "src").stdout)
        fastred.prepare(k)
        rows = []
        for ring, tris, n in random_disks(k, 60, 500 + k, (0, 6)):
            t0 = time.perf_counter()
            r = fastred.check_disk(ring, tris)
            r["total"] = time.perf_counter() - t0
            r["n_int"] = n
            rows.append(r)
        o = {"types": rows[0]["types"], "disks": len(rows), "table_seconds": round(cold, 3),
             "d_reducible": sum(r["d_reducible"] for r in rows),
             "peak_ring_max": max(r["peak_ring"] for r in rows)}
        for key in ("seconds_phi", "seconds_kempe", "seconds", "total"):
            v = [1e3 * r[key] for r in rows]
            o["ms_" + key.replace("seconds_", "").replace("seconds", "c")] = {
                "median": round(statistics.median(v), 2), "max": round(max(v), 2)}
        out[k] = o
        print(k, o)
    return out


PARTS = {"types": test_types, "closure": test_closure, "census": test_census,
         "disks": test_disks, "franklin": test_franklin, "literature": test_literature,
         "shelling": test_shelling, "v19": test_v19,
         "naive": test_naive, "fork": test_fork, "errors": test_errors, "bench": bench}


def main():
    names = sys.argv[1:] or list(PARTS)
    for name in names:
        t0 = time.time()
        res = PARTS[name]()
        dt = time.time() - t0
        with open(RESULTS / f"fastred_{name}.json", "w") as f:
            json.dump(res, f, indent=1)
        short = {a: b for a, b in res.items() if a != "rows"} if name != "bench" else ""
        print(f"ok  {name} ({dt:.1f} s) {short}", flush=True)


if __name__ == "__main__":
    main()
