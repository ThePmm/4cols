"""V17, Meilenstein M4: Fallunterscheidung mit eigenem Orakel statt Liste.

Ablauf:

1. Runde 1 (Entdeckung): Die Suche aus M3 läuft mit leerer Liste. Wo die
   Liste nicht reicht, sucht das Orakel `v17_oracle` im Skelett nach
   D-reduzierbaren Konfigurationen (Ring bis 16, Prüfung mit fastred). Alle
   Ergebnisse stehen in einer gemeinsamen Datei.
2. Runde 2: Die gefundenen Konfigurationen bilden die Liste L1. Mit ihr läuft
   die Suche aus M3 ohne Orakel und erzeugt die Skripte.
3. U' ist die Menge der Konfigurationen, die der Kern beim Nachrechnen der
   Skripte tatsächlich findet. Das Referenzprogramm und das Prüfskript prüfen
   die Skripte gegen U'.
4. Jede Konfiguration aus U' wird einzeln mit fastred geprüft, die mit kleinem
   Ring zusätzlich mit naive.c. U' wird mit U_2822 verglichen.

Aufruf:
    python3 v17_m4.py runde1 [Grade]             Entdeckung
    python3 v17_m4.py runde2 [Grade]             Skripte mit L1, U', Prüfungen
    python3 v17_m4.py pruefen fastred            U' einzeln mit fastred prüfen
    python3 v17_m4.py pruefen naive VON BIS [N]  U' mit naive.c prüfen, Ringe VON
                                                 bis BIS, je Ring höchstens N
    python3 v17_m4.py vergleich                  U' mit U_2822 vergleichen
"""
from __future__ import annotations

import collections
import json
import multiprocessing as mp
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from discharge import v17_base as B
from discharge import v17_core as C
from discharge import v17_ref
import v17_check as K
import v17_prove as P

ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / "results" / "v17_work" / "m4"
SHARE = WORK / "discovered.jsonl"
OUT = ROOT / "results" / "v17_m4.json"
UPRIME = ROOT / "results" / "v17_m4_uprime.json"
ORACLE = dict(kmax=16, size_max=14, max_tests=40)


def log(s):
    print(s, flush=True)


def load_result():
    return json.loads(OUT.read_text()) if OUT.exists() else {}


def save_result(res):
    OUT.write_text(json.dumps(res, indent=1))


def discovered():
    """Alle geprüften Konfigurationen aus der gemeinsamen Datei, ohne
    Wiederholungen. Liefert (reduzierbare als Liste, Zahl der geprüften)."""
    seen = {}
    if SHARE.exists():
        for line in SHARE.read_text().split("\n"):
            if line.strip():
                key, red, conf = json.loads(line)
                seen.setdefault(json.dumps(key), (red, conf))
    good = [c for red, c in seen.values() if red]
    return good, len(seen)


def write_list(confs, path):
    B.write_confs(path, [(str(i + 1), n, r, adj) for i, (n, r, adj) in enumerate(confs)])


def runde1(degrees, workers=8):
    WORK.mkdir(parents=True, exist_ok=True)
    res = load_result()
    r1 = res.setdefault("runde1", {})
    for d in degrees:
        t0 = time.time()
        before = discovered()
        tree, info = P.search_tree(d, str(v17_ref.RULES), None, workers, 2, dict(P.OPTS), log,
                                   oracle=dict(ORACLE, share=str(SHARE)))
        good, tested = discovered()
        entry = dict(closed=info["closed"], seconds=round(time.time() - t0, 1),
                     cpu_seconds=info["cpu_seconds_search"], tasks=info["tasks"],
                     tested_total=tested, reducible_total=len(good),
                     tested_new=tested - before[1], reducible_new=len(good) - len(before[0]))
        if tree is not None:
            entry["tree"] = P.S.count_leaves(tree)
        else:
            entry["open"] = {k: v for k, v in info["open"][0].items() if k not in ("low", "upp")}
        r1[str(d)] = entry
        save_result(res)
        log(f"Runde 1, Grad {d}: {entry}")


def used_in_script(d, script, confs_path):
    """Indizes der Konfigurationen, die der Kern beim Nachrechnen des Skripts
    findet. Jede R-Zeile und jedes Hubcap-Glied wird dabei noch einmal mit dem
    Kern bestätigt."""
    C.setup(d, conf_file=confs_path)
    C.track_used(True)
    C.clear_used()
    bad = 0
    for lineno, kind, raw, low, upp, syms, _ in K.walk(script):
        la = np.array(low, dtype=np.int32)
        ua = np.array(upp, dtype=np.int32)
        if kind == "R":
            bad += not C.reduce(la, ua)
        elif kind == "H":
            import re
            for x, y, v in re.findall(r"\((\d+),(\d+),(-?\d+)\)", raw):
                bad += C.bound_ok(la, ua, int(x), int(y), int(v)) != 1
    used = C.used_confs()
    C.track_used(False)
    return used, bad


def runde2(degrees, workers=8):
    res = load_result()
    good, tested = discovered()
    # Feste Reihenfolge: kleiner Ring zuerst. Reduce nimmt die erste passende
    # Konfiguration der Liste. U' bevorzugt dadurch kleine Ringe, und das
    # Ergebnis hängt nicht von der Reihenfolge der Entdeckung ab.
    good.sort(key=lambda c: (c[1], c[0], c[2]))
    l1 = WORK / "L1.conf"
    write_list(good, l1)
    r2 = res.setdefault("runde2", {})
    r2["L1"] = len(good)
    r2["L1_tested"] = tested
    r2["L1_rings"] = dict(sorted(collections.Counter(c[1] for c in good).items()))
    log(f"Runde 2: L1 hat {len(good)} Konfigurationen ({tested} geprüft)")
    work = WORK / "r2"
    used = set()
    by_degree = {}
    for d in degrees:
        r = P.prove_degree(d, work, str(v17_ref.RULES), str(l1), workers, check=False, log=log)
        entry = {k: r.get(k) for k in ("closed", "lines", "count", "max_level", "max_symmetries",
                                       "seconds_search", "cpu_seconds_search", "tasks",
                                       "seconds_search_all_tries", "layout_tries")}
        if r["closed"] and r.get("lines"):
            u, bad = used_in_script(d, work / f"present{d}", str(l1))
            entry["used"] = len(u)
            entry["core_rejects"] = bad
            by_degree[d] = sorted(u)
            used |= set(u)
        else:
            entry["open"] = [{k: v for k, v in o.items() if k not in ("low", "upp")}
                             for o in r.get("open", [])]
        r2[str(d)] = entry
        save_result(res)
    # U' und die Prüfungen gegen U'. Die Teillisten behalten die Reihenfolge
    # von L1. Reduce findet deshalb in ihnen dieselbe erste Konfiguration wie
    # in L1 und rechnet dieselben Teil-Axles durch.
    uprime = [good[i] for i in sorted(used)]
    up = WORK / "U_prime.conf"
    write_list(uprime, up)
    r2["U_prime"] = len(uprime)
    for d in degrees:
        script = work / f"present{d}"
        if not script.exists() or not r2[str(d)].get("closed"):
            continue
        # Das Referenzprogramm liest höchstens 4000 Konfigurationen. Es erhält
        # je Grad die Teilliste der bei diesem Grad benutzten Konfigurationen.
        own = WORK / f"U_prime_{d}.conf"
        write_list([good[i] for i in by_degree[d]], own)
        t0 = time.time()
        ok, out, _ = v17_ref.run(script, own, v17_ref.RULES)
        r2[str(d)]["reference"] = dict(verified=ok, seconds=round(time.time() - t0, 1),
                                       configurations=len(by_degree[d]))
        if not ok:
            r2[str(d)]["reference"]["output"] = out[-300:]
        t0 = time.time()
        chk = K.check_script(script, v17_ref.RULES, up, jobs=workers)
        r2[str(d)]["check"] = dict(confirmed=chk["confirmed"], failed=chk["failed"][:10],
                                   dispositions=chk["dispositions"],
                                   seconds=round(time.time() - t0, 1))
        save_result(res)
        log(f"Runde 2, Grad {d}: {r2[str(d)]['lines']} Zeilen, Referenzprogramm "
            f"{'bestätigt' if ok else 'LEHNT AB'}, Prüfskript "
            f"{'bestätigt' if chk['confirmed'] else 'LEHNT AB'}")


def _recheck(job):
    """Prüft eine Konfiguration aus U' neu. `kind` ist "fastred" oder "naive".
    naive.c läuft als eigener Prozess und teilt keinen Code mit fastred.c.
    Verglichen werden dort Ringgrösse, Zahl der Typen, |Phi|, Grösse der
    Restmenge und ein Hash der Restmenge."""
    idx, n, r, adj, kind = job
    import fastred
    from discharge import v17_oracle as O
    ring, tris = O.disk(n, r, adj)
    a = fastred.check_disk(ring, tris)
    out = dict(index=idx, kind=kind, ring=r, inner=n - r, fastred=bool(a["d_reducible"]),
               seconds_fastred=round(a["seconds"], 3))
    if kind == "naive":
        from fastred_test import fnv
        full = fastred.check(a["ops"], want_rest=True)
        line = " ".join(f"{op}{i}" for op, i in a["ops"])
        t0 = time.time()
        p = subprocess.run([str(ROOT / "src" / "fastred" / "naive")], input=line + "\n",
                           text=True, capture_output=True, check=True)
        k, types, phi, rest, h = p.stdout.split()
        out["naive"] = (int(rest) == 0)
        out["naive_agrees"] = ((int(k), int(types), int(phi), int(rest))
                               == (full["k"], full["types"], full["phi"], full["rest"])
                               and h == fnv(full["rest_mask"]))
        out["seconds_naive"] = round(time.time() - t0, 1)
    return out


RECHECK = WORK / "recheck.jsonl"


def recheck_rows():
    rows = {}
    if RECHECK.exists():
        for line in RECHECK.read_text().split("\n"):
            if line.strip():
                r = json.loads(line)
                rows[(r["index"], r["kind"])] = r
    return rows


def pruefen(kind, ring_lo=0, ring_hi=99, sample=None, workers=8):
    """Prüft die Konfigurationen aus U' einzeln. Die Ergebnisse kommen laufend
    in die Datei recheck.jsonl. Schon geprüfte Konfigurationen werden
    übersprungen. Mit `sample` wird je Ringgrösse nur eine Zufallsauswahl
    dieser Grösse geprüft."""
    import random
    up = B.read_confs(WORK / "U_prime.conf")
    done = recheck_rows()
    todo = [i for i, c in enumerate(up) if ring_lo <= c[2] <= ring_hi]
    if sample is not None:
        rng = random.Random(20261224)
        pick = []
        for k in sorted({up[i][2] for i in todo}):
            grp = [i for i in todo if up[i][2] == k]
            pick += sorted(rng.sample(grp, min(sample, len(grp))))
        todo = pick
    jobs = [(i, up[i][1], up[i][2], up[i][3], kind) for i in todo if (i, kind) not in done]
    if kind == "naive":
        subprocess.run(["make", "-s", "-C", str(ROOT / "src" / "fastred"), "naive"], check=True)
        jobs.sort(key=lambda j: -j[2])       # grosse Ringe zuerst, gleichmässigere Auslastung
    log(f"{kind}: {len(jobs)} Konfigurationen zu prüfen")
    t0 = time.time()
    with mp.Pool(workers, maxtasksperchild=200) as pool, open(RECHECK, "a") as f:
        for n, row in enumerate(pool.imap_unordered(_recheck, jobs, chunksize=1)):
            f.write(json.dumps(row) + "\n")
            f.flush()
            if (n + 1) % 500 == 0:
                log(f"{kind}: {n + 1} von {len(jobs)}, {time.time() - t0:.0f} s")
    log(f"{kind}: fertig nach {time.time() - t0:.0f} s")
    vergleich()


def vergleich():
    """Fasst die Einzelprüfung zusammen und vergleicht U' mit U_2822."""
    from discharge import v17_oracle as O
    res = load_result()
    up = B.read_confs(WORK / "U_prime.conf")
    pub = B.read_confs(v17_ref.CONFS)
    keys_u = {O.canonical(n, r, adj) for _, n, r, adj in up}
    keys_p = {O.canonical(n, r, adj) for _, n, r, adj in pub}
    good, _ = discovered()
    keys_l = {O.canonical(n, r, adj) for n, r, adj in good}
    count = lambda xs: dict(sorted(collections.Counter(xs).items()))
    common = [c for c in up if O.canonical(c[1], c[2], c[3]) in keys_p]
    res["vergleich"] = dict(
        U_prime=len(up), U_prime_distinct=len(keys_u), U_2822=len(pub),
        U_2822_distinct=len(keys_p), common=len(keys_u & keys_p),
        U_2822_in_L1=len(keys_p & keys_l),
        rings_U_prime=count(c[2] for c in up), rings_U_2822=count(c[2] for c in pub),
        rings_common=count(c[2] for c in common),
        inner_U_prime=count(c[1] - c[2] for c in up),
        inner_U_2822=count(c[1] - c[2] for c in pub),
        max_degree_U_prime=max(len(a) for c in up for a in c[3][c[2] + 1:]),
        max_degree_U_2822=max(len(a) for c in pub for a in c[3][c[2] + 1:]))
    rows = recheck_rows()
    fr = [r for (i, k), r in rows.items() if k == "fastred"]
    nv = [r for (i, k), r in rows.items() if k == "naive"]
    res["einzelpruefung"] = dict(
        configurations=len(up),
        fastred_checked=len(fr), fastred_reducible=sum(r["fastred"] for r in fr),
        naive_checked=len(nv), naive_reducible=sum(r["naive"] for r in nv),
        naive_agrees=sum(r["naive_agrees"] for r in nv),
        naive_by_ring=count(r["ring"] for r in nv),
        seconds_fastred=round(sum(r["seconds_fastred"] for r in fr), 1),
        seconds_naive=round(sum(r["seconds_naive"] for r in nv), 1),
        max_seconds_naive=max((r["seconds_naive"] for r in nv), default=0))
    save_result(res)
    # U' als eigene Ergebnisdatei: je Konfiguration Zahl der Knoten, Ringgrösse
    # und Nachbarlisten wie in den Konfigurationsdateien (Ring 1..r, danach
    # die inneren Knoten, Nachbarn im Uhrzeigersinn).
    UPRIME.write_text(json.dumps(dict(
        format="[n, r, adj] mit adj[v] für v = 1..n, Ring 1..r, Nachbarn im Uhrzeigersinn",
        configurations=[[n, r, adj[1:]] for _, n, r, adj in up])))
    log(f"Vergleich: {res['vergleich']}")
    log(f"Einzelprüfung: {res['einzelpruefung']}")


def main():
    cmd = sys.argv[1]
    degs = [5, 6, 7, 8, 9, 10, 11]
    if cmd in ("runde1", "runde2"):
        degs = [int(a) for a in sys.argv[2:] if a.isdigit()] or degs
    if cmd == "runde1":
        runde1(degs)
    elif cmd == "runde2":
        runde2(degs)
    elif cmd == "pruefen":
        # pruefen fastred | pruefen naive RING_VON RING_BIS [AUSWAHL JE RING]
        kind = sys.argv[2]
        nums = [int(a) for a in sys.argv[3:]]
        if kind == "fastred":
            pruefen("fastred")
        else:
            pruefen("naive", nums[0], nums[1], nums[2] if len(nums) > 2 else None)
    elif cmd == "vergleich":
        vergleich()
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
