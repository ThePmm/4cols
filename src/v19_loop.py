"""V19: offene Fälle einer Regelmenge bei beschränkter Ringgrösse sammeln.

Das Skript lässt die Suche aus V17 mit einer Regeldatei und einem Orakel mit
Ringschranke KMAX laufen. Anders als in V17 bricht die Suche beim ersten
offenen Fall nicht ab. Sie sammelt alle offenen Fälle eines Grades (siehe
discharge/v19_search.py) bis zu einer Obergrenze.

Alle Prozesse teilen die geprüften Konfigurationen über die Datei
results/v19_work/discovered_<KMAX>.jsonl. Der Startbestand stammt aus V18.

Speicher: 8 Prozesse mit je rund 0,3 GB.

Aufruf:
    python3 v19_loop.py offen REGELDATEI NAME [--kmax 15] [--cap 400] [Grade]

Ergebnis: results/v19_work/<NAME>/offen.json (alle offenen Fälle) und
results/v19_<NAME>.json (Zusammenfassung).
"""
from __future__ import annotations

import argparse
import json
import os
import multiprocessing as mp
import queue
import shutil
import time
from pathlib import Path

import numpy as np

from discharge import v19_core  # noqa: F401  (grösserer Rechenkern, vor allen Rechnungen)
from discharge import v17_base as B
from discharge import v17_core as C
from discharge import v17_search as S
from discharge import v19_search as S19
import v17_prove as P

ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / "results" / "v19_work"
SEED = {15: ROOT / "results" / "v18_work" / "ring15" / "discovered.jsonl"}
ORACLE = dict(size_max=14, max_tests=40)

_ctx = {}


def share_file(kmax):
    """Gemeinsame Datei der geprüften Konfigurationen. Beim ersten Aufruf
    entsteht sie aus dem Bestand von V18 (Ring bis 15), für kleinere
    Schranken gefiltert nach der Ringgrösse im Schlüssel."""
    WORK.mkdir(parents=True, exist_ok=True)
    path = WORK / f"discovered_{kmax}.jsonl"
    if not path.exists():
        src = SEED[15]
        if kmax == 15:
            shutil.copy(src, path)
        else:
            with open(src) as f, open(path, "w") as g:
                for line in f:
                    if line.strip() and sum(1 for e in json.loads(line)[0] if e[0] == 0) <= kmax:
                        g.write(line)
    return path


def _init(d, rules, opts, oracle):
    C.setup(d, rule_file=rules, confs=[])
    _ctx.update(d=d, opts=opts, oracle=S19.Oracle19(d, **oracle))
    _ctx["oracle"].sync()


def _task(args):
    task, rel = args
    d = _ctx["d"]
    t0 = time.time()
    syms = [S.Sym.unpack(t) for t in task["syms"]]
    sub = []
    s = S19.Collector(d, defer=task["depth"] + rel, tasks=sub, prefix=f"{task['id']}.",
                      oracle=_ctx["oracle"], **_ctx["opts"])
    tree = s.explore(np.array(task["low"], dtype=np.int32),
                     np.array(task["upp"], dtype=np.int32), syms, task["depth"])
    return dict(id=task["id"], tree=tree, open=s.opened, tasks=sub, stat=s.stat,
                seconds=time.time() - t0)


def axle_dict(d, low, upp):
    return {int(p): [int(low[p]), int(upp[p])] for p in range(1, 5 * d + 1)
            if (low[p], upp[p]) != (5, B.INF)}


def collect(d, rules, kmax=15, workers=8, cap=400, log=print, defer=2):
    """Sucht den Baum für den Grad d und sammelt die offenen Fälle. Bricht ab,
    sobald mehr als `cap` offene Fälle gefunden sind."""
    t0 = time.time()
    oracle = dict(ORACLE, kmax=kmax, share=str(share_file(kmax)))
    opts = dict(P.OPTS)
    _init(d, str(rules), opts, oracle)
    tasks = []
    s = S19.Collector(d, defer=defer, tasks=tasks, oracle=_ctx["oracle"], **opts)
    low, upp = C.axle(d)
    tree = s.explore(low, upp, [])
    opened = list(s.opened)
    fragments = {}
    cpu = time.time() - t0
    ntasks = 0
    aborted = False
    if tasks:
        results = queue.Queue()
        with mp.Pool(workers, initializer=_init, initargs=(d, str(rules), opts, oracle),
                     maxtasksperchild=500) as pool:
            def submit(t):
                pool.apply_async(_task, ((t, defer),), callback=results.put,
                                 error_callback=results.put)
            pending = 0
            for t in tasks:
                submit(t)
                pending += 1
            last = time.time()
            while pending:
                r = results.get()
                pending -= 1
                ntasks += 1
                if isinstance(r, BaseException):
                    pool.terminate()
                    raise r
                cpu += r["seconds"]
                opened += r["open"]
                fragments[r["id"]] = r["tree"]
                if len(opened) > cap:
                    aborted = True
                    pool.terminate()
                    break
                for t in r["tasks"]:
                    submit(t)
                    pending += 1
                if time.time() - last > 60:
                    last = time.time()
                    log(f"Grad {d}: {ntasks} Aufgaben fertig, {pending} wartend, "
                        f"{len(opened)} offene Fälle, {time.time() - t0:.0f} s")
    res = dict(degree=d, kmax=kmax, seconds=round(time.time() - t0, 1), cpu_seconds=round(cpu, 1),
               tasks=ntasks, aborted=aborted, open_count=len(opened),
               closed=not opened and not aborted)
    if not aborted:
        tree = S.resolve(tree, fragments)
        res["tree"] = S19.count_leaves(tree)
    for o in opened:
        o["degree"] = d
        o["axle"] = axle_dict(d, o["low_plus"], o["upp"])
        o["region"] = axle_dict(d, o["low"], o["upp"])
    return res, opened


def run(rules, name, degrees, kmax=15, cap=400, log=print, workers=8):
    work = WORK / name
    work.mkdir(parents=True, exist_ok=True)
    summary = dict(rules=os.path.relpath(rules, ROOT), kmax=kmax, degrees={})
    all_open = []
    for d in degrees:
        res, opened = collect(d, rules, kmax, workers=workers, cap=cap, log=log)
        summary["degrees"][str(d)] = res
        all_open += opened
        log(f"[{name}] Grad {d}: {res}")
        (work / "offen.json").write_text(json.dumps(all_open))
        (ROOT / "results" / f"v19_{name}.json").write_text(json.dumps(summary, indent=1))
    return summary, all_open


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("rules")
    ap.add_argument("name")
    ap.add_argument("degrees", nargs="*", type=int)
    ap.add_argument("--kmax", type=int, default=15)
    ap.add_argument("--cap", type=int, default=400)
    a = ap.parse_args()
    if a.cmd != "offen":
        raise SystemExit(__doc__)
    run(a.rules, a.name, a.degrees or [5, 6, 7, 8, 9, 10, 11], a.kmax, a.cap,
        log=lambda s: print(s, flush=True))


if __name__ == "__main__":
    main()
