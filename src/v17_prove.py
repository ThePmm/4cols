"""V17, Meilensteine M2 und M3: erzeugt eine Fallunterscheidung je Nabengrad.

Ablauf für einen Grad d:

1. Der Hauptprozess beginnt die Suche und gibt tiefere Teilbäume als Aufgaben
   an einen Pool. Jede Aufgabe bearbeitet einen Knoten und dessen Kinder und
   gibt die Teilbäume darunter als neue Aufgaben zurück.
2. Die Teilbäume werden zu einem Baum zusammengesetzt. `Layout` ordnet ihn so
   an, dass das Skript die Grenzen des Referenzprogramms einhält (17 Stufen,
   50 gemerkte Symmetrien).
3. Das Skript wird im Format der Beweisskripte von Robertson et al.
   geschrieben.
4. Das Referenzprogramm und das getrennte Prüfskript `v17_check.py` prüfen
   das Skript.

Aufruf:
    python3 v17_prove.py 5 6 7 8 9 10 11 [--workers 8] [--tag NAME]
                         [--rules DATEI] [--confs DATEI] [--no-check]

Ergebnis: results/v17_work/<tag>/present<d> und results/v17_<tag>.json.
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import queue
import sys
import time
from pathlib import Path

import numpy as np

from discharge import v17_base as B
from discharge import v17_core as C
from discharge import v17_ref
from discharge import v17_search as S
import v17_check

ROOT = Path(__file__).resolve().parent.parent
PUBLISHED = {5: 96, 6: 1656, 7: 76098, 8: 69592, 9: 14240, 10: 3118, 11: 442}
OPTS = dict(look_k=4, look_slack=8, slack=12)

_ctx = {}


def _init(d, rules, confs, opts, oracle=None):
    """Lädt Regeln und Liste. `confs` ist ein Dateiname oder None für eine
    leere Liste. Mit `oracle` (Einstellungen für v17_oracle.Oracle) erhält der
    Prozess ein eigenes Orakel (M4)."""
    if confs is None:
        C.setup(d, rule_file=rules, confs=[])
    else:
        C.setup(d, rule_file=rules, conf_file=confs)
    _ctx.update(d=d, opts=opts, oracle=None)
    if oracle is not None:
        from discharge import v17_oracle
        _ctx["oracle"] = v17_oracle.Oracle(d, **oracle)


def open_report(d, e):
    """Beschreibt einen offenen Fall: Axle, Grund und Schranken für die
    Endladung der Nabe. `forced_charge` zählt nur erzwungene Outlets,
    `upper_bound` zusätzlich alle zulässigen mit positivem Wert. Sind alle
    Grade bestimmt, stimmen beide überein und sind die Endladung."""
    low = np.array(e.low, dtype=np.int32)
    upp = np.array(e.upp, dtype=np.int32)
    f, a = C.forced(low, upp)
    return dict(reason=e.info,
                axle={int(p): [int(low[p]), int(upp[p])] for p in range(1, 5 * d + 1)
                      if (low[p], upp[p]) != (5, B.INF)},
                low=[int(x) for x in low], upp=[int(x) for x in upp],
                forced_charge=int(10 * (6 - d) + f.sum()),
                upper_bound=int(10 * (6 - d) + f.sum() + a.sum()),
                reducible=bool(C.reduce(low, upp)))


def _task(args):
    task, rel = args
    d = _ctx["d"]
    t0 = time.time()
    syms = [S.Sym.unpack(t) for t in task["syms"]]
    res = dict(id=task["id"], open=None, tree=None)
    sub = []
    s = S.Searcher(d, defer=task["depth"] + rel, tasks=sub, prefix=f"{task['id']}.",
                   oracle=_ctx["oracle"], **_ctx["opts"])
    try:
        res["tree"] = s.explore(np.array(task["low"], dtype=np.int32),
                                np.array(task["upp"], dtype=np.int32), syms, task["depth"])
    except S.Open as e:
        res["open"] = open_report(d, e)
    res.update(stat=s.stat, tasks=sub, seconds=time.time() - t0, counters=C.counters())
    if _ctx["oracle"] is not None:
        res["oracle"] = dict(_ctx["oracle"].stat)
    return res


def search_tree(d, rules, confs, workers=8, defer=2, opts=None, log=print, oracle=None):
    """Sucht den Baum der Fälle für den Grad d. Liefert (Baum oder None,
    Angaben zum Lauf)."""
    opts = dict(OPTS if opts is None else opts)
    info = dict(degree=d, options=opts)
    t0 = time.time()
    _init(d, rules, confs, opts, oracle)
    tasks = []
    opened = []
    tree = None
    s = S.Searcher(d, defer=defer, tasks=tasks, oracle=_ctx["oracle"], **opts)
    low, upp = C.axle(d)
    try:
        tree = s.explore(low, upp, [])
    except S.Open as e:
        opened.append(open_report(d, e))
    cpu = time.time() - t0
    counters = C.counters()
    fragments = {}
    ntasks = 0
    if tasks and not opened:
        results = queue.Queue()
        with mp.Pool(workers, initializer=_init, initargs=(d, rules, confs, opts, oracle),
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
                for k in ("isofail", "stackov", "elistov", "abort"):
                    counters[k] = max(counters.get(k, 0), r["counters"].get(k, 0))
                if r["open"] is not None:
                    opened.append(r["open"])
                    pool.terminate()
                    break
                fragments[r["id"]] = r["tree"]
                for t in r["tasks"]:
                    submit(t)
                    pending += 1
                if time.time() - last > 60:
                    last = time.time()
                    log(f"Grad {d}: {ntasks} Aufgaben fertig, {pending} offen, "
                        f"{time.time() - t0:.0f} s seit Beginn")
    info["seconds_search"] = round(time.time() - t0, 1)
    info["cpu_seconds_search"] = round(cpu, 1)
    info["tasks"] = ntasks
    info["core_events"] = {k: counters.get(k, 0) for k in ("isofail", "stackov", "elistov", "abort")}
    info["open"] = opened
    info["closed"] = not opened
    if opened:
        return None, info
    return S.resolve(tree, fragments), info


def prove_degree(d, work, rules, confs, workers=8, defer=2, opts=None, check=True, log=print):
    """Sucht die Fallunterscheidung für den Grad d, schreibt das Skript und
    prüft es."""
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    opts = dict(OPTS if opts is None else opts)
    # Passt das Skript nicht in die Grenzen des Referenzprogramms, wird die
    # Suche mit weniger tief verschachtelten Symmetrie-Zeugen wiederholt.
    tries = []
    t_all = time.time()
    for wit_depth in (opts.get("wit_depth"), 12, 10, 8, 6, 4, 2):
        if wit_depth in [t[0] for t in tries]:
            continue
        o = dict(opts, wit_depth=wit_depth)
        tree, res = search_tree(d, rules, confs, workers, defer, o, log)
        res["published_lines"] = PUBLISHED.get(d)
        if tree is None:
            log(f"Grad {d}: NICHT geschlossen, offener Fall: "
                f"{ {k: v for k, v in res['open'][0].items() if k not in ('low', 'upp')} }")
            return res
        t1 = time.time()
        lay = S.Layout(d, tree, S.used_witnesses(tree))
        need = lay.need()
        res["tree"] = S.count_leaves(tree)
        tries.append((wit_depth, res["tree"], need))
        if need is not None:
            break
        log(f"Grad {d}: Zeugentiefe {wit_depth}: geschlossen ({res['tree']}), aber das Skript "
            f"braucht mehr als {S.MAXLEV} Stufen")
    res["layout_tries"] = [dict(wit_depth=t[0], tree=t[1], fits=t[2] is not None) for t in tries]
    res["seconds_search_all_tries"] = round(time.time() - t_all, 1)
    if need is None:
        res["layout"] = None
        return res
    script = work / f"present{d}"
    with open(script, "w") as f:
        cnt = lay.write(f)
    res["seconds_layout"] = round(time.time() - t1, 1)
    res["lines"] = cnt["lines"]
    res["count"] = {k: cnt[k] for k in "CRSH"}
    res["max_level"] = cnt["maxlev"]
    res["max_symmetries"] = cnt["maxsym"]
    res["script"] = str(script.relative_to(ROOT))
    log(f"Grad {d}: geschlossen, {cnt['lines']} Zeilen ({res['count']}), "
        f"Suche {res['seconds_search']} s (CPU {res['cpu_seconds_search']} s), "
        f"{res['tasks']} Aufgaben, Stufe bis {cnt['maxlev']}, Symmetrien bis {cnt['maxsym']}")
    if check:
        t1 = time.time()
        ok, out, _ = v17_ref.run(script, confs, rules)
        res["reference"] = dict(verified=ok, seconds=round(time.time() - t1, 1))
        if not ok:
            res["reference"]["output"] = out[-400:]
        t1 = time.time()
        chk = v17_check.check_script(script, rules, confs, jobs=workers)
        res["check"] = dict(confirmed=chk["confirmed"], failed=chk["failed"][:20],
                            dispositions=chk["dispositions"], R=chk["R"], H=chk["H"], S=chk["S"],
                            members=chk["members"], skeleton_tests=chk["skeleton_tests"],
                            checkbound_nodes=chk["checkbound_nodes"],
                            seconds=round(time.time() - t1, 1))
        log(f"Grad {d}: Referenzprogramm {'bestätigt' if ok else 'LEHNT AB'} "
            f"({res['reference']['seconds']} s), Prüfskript "
            f"{'bestätigt' if chk['confirmed'] else 'LEHNT AB'} ({res['check']['seconds']} s)")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("degrees", nargs="*", type=int, default=[5, 6, 7, 8, 9, 10, 11])
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--defer", type=int, default=2)
    ap.add_argument("--tag", default="m3")
    ap.add_argument("--rules", default=str(v17_ref.RULES))
    ap.add_argument("--confs", default=str(v17_ref.CONFS))
    ap.add_argument("--no-check", action="store_true")
    a = ap.parse_args()
    if a.workers > 8:
        raise SystemExit("höchstens 8 Worker")
    work = ROOT / "results" / "v17_work" / a.tag
    out = ROOT / "results" / f"v17_{a.tag}.json"
    allres = json.loads(out.read_text()) if out.exists() else {}
    for d in a.degrees:
        r = prove_degree(d, work, a.rules, a.confs, a.workers, a.defer, check=not a.no_check,
                         log=lambda s: print(s, flush=True))
        allres[str(d)] = r
        out.write_text(json.dumps(allres, indent=1))


if __name__ == "__main__":
    main()
