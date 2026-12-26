"""V20: Regelmengen kürzen und als Ganzes prüfen.

    python3 v20_stage.py kuerzen NAME GEMEINSAM OFFEN.json [...] --basis REGELDATEI
        Liest die Regeln aus results/v20_work/GEMEINSAM (eine Regel je Zeile,
        von v20_chain.py), streicht entbehrliche und schreibt
        results/v20_work/NAME/rules und rules.json.

    python3 v20_stage.py auswahl NAME GEMEINSAM[,GEMEINSAM2] OFFEN.json [...] --basis REGELDATEI
        Wählt aus den gefundenen Regeln gierig eine kleine Menge aus, prüft
        jede gewählte Regel auf der Seite der Senke nach und schreibt
        results/v20_work/NAME/rules, rules.json und auswahl.json.

    python3 v20_stage.py pruefung NAME GEMEINSAM --basis REGELDATEI [--workers 8]
        Prüft jede Regel auf der Seite der Senke mit der ganzen Regelmenge,
        streicht Regeln, die nicht bestehen, und schreibt
        results/v20_work/NAME/rules, rules.json und pruefung.json.

    python3 v20_stage.py folge NAME GEMEINSAM --basis REGELDATEI [--vorab RULES.json] [--minuten 20]
        Prüft die Regeln der Reihe nach, jede mit der Basis und den bisher
        behaltenen, und schreibt results/v20_work/NAME/rules, rules.json und
        folge.json.

    python3 v20_stage.py abdeckung REGELDATEI OFFEN.json [...] [--out DATEI]
        Zählt die Regionen, die eine Regeldatei ganz oder in der Ergänzung
        schliesst.

    python3 v20_stage.py pruefen NAME [Grade] [--zwoelf] [--workers 8] [--cap N]
        Lässt die Sammelsuche mit results/v20_work/NAME/rules laufen und
        berechnet auf Wunsch die Schranke je Speiche für den Grad 12.

    python3 v20_stage.py muster OFFEN.json [...]
        Fasst offene Fälle nach Speichenmuster zusammen.
"""
from __future__ import annotations

import argparse
import collections
import json

import numpy as np

from discharge import v19_core  # noqa: F401  (grösserer Rechenkern, vor allen Rechnungen)
from discharge import v17_base as B
from discharge import v17_core as C
from discharge import v19_rules as R
from discharge import v20_rules as V
import v19_greedy as G
import v19_stage as ST
import v20_loop as L20

WORK = L20.WORK


def load_open(files):
    opened = []
    for f in files:
        opened += json.load(open(f))
    return opened


def pattern(o):
    return f"{o['degree']}:{G.pattern(dict(o, low=o['low_plus']))}"


def charges(base, adds, opened, tmp):
    """Endladung der Ergänzung jeder Region mit der Basis und den Regeln adds."""
    R.write_rules(base, [(e, "x") for e in adds], tmp)
    out = np.zeros(len(opened), dtype=np.int64)
    for d in sorted({o["degree"] for o in opened}):
        C.setup(d, rule_file=str(tmp), confs=[])
        for i, o in enumerate(opened):
            if o["degree"] == d:
                f, al = C.forced(np.array(o["low_plus"], dtype=np.int32), np.array(o["upp"], dtype=np.int32))
                out[i] = 10 * (6 - d) + f.sum() + al.sum()
    return out


def prune(a):
    """Entfernt Regeln, die für die offenen Fälle entbehrlich sind. Die
    Wirkungen der Regeln auf die Endladung einer Ergänzung addieren sich,
    weil dort alle Outlets entschieden sind. Regeln mit der kleinsten Wirkung
    je Outlet werden zuerst gestrichen, solange jede geschlossene Region
    geschlossen bleibt."""
    work = WORK / a.name
    work.mkdir(parents=True, exist_ok=True)
    seen = {}
    for line in open(WORK / a.gemeinsam):
        if line.strip():
            ent = [tuple(e) for e in json.loads(line)]
            seen.setdefault(ST.mirror_key(ent), ent)
    rules = list(seen.values())
    opened = load_open(a.offen)
    tmp = work / "rules_tmp"
    base = charges(a.basis, [], opened, tmp)
    if rules:
        net = np.array([base - charges(a.basis, [r], opened, tmp) for r in rules])
        total = base - net.sum(axis=0)
    else:
        net = np.zeros((0, len(opened)), dtype=np.int64)
        total = base.copy()
    closed = total <= 0
    keep = [True] * len(rules)
    cost = [sum(V.outlet_count(r, d) for d in (7, 8)) for r in rules]
    order = sorted(range(len(rules)), key=lambda i: int(np.maximum(net[i], 0).sum()) / max(cost[i], 1))
    for i in order:
        if np.all((total + net[i])[closed] <= 0):
            total = total + net[i]
            keep[i] = False
    kept = [r for r, k in zip(rules, keep) if k]
    nums = R.write_rules(a.basis, [(e, f"V20 Regel {a.name} {i + 1}") for i, e in enumerate(kept)],
                         work / "rules")
    (work / "rules.json").write_text(json.dumps(
        [dict(number=n, entries=e, text=R.describe(e), mirror=V.relation(e)) for n, e in zip(nums, kept)],
        indent=1))
    allr = B.read_rules(work / "rules")
    outs = {d: len(B.make_outlets(d, allr)) for d in (7, 8, 9)}
    res = dict(gefunden=len(rules), behalten=len(kept), regionen=len(opened),
               geschlossen=int(closed.sum()), outlets=outs)
    (work / "kuerzen.json").write_text(json.dumps(res))
    print(json.dumps(res))


def effects(rules, opened, field="low_plus"):
    """net[k, i]: Zahl der Einheiten, die die Regel k samt Spiegelbild der Nabe
    der Region i nimmt. Gerechnet wird mit den Outlets für die Nabe als
    Quelle. Ein Outlet ist erzwungen, wenn jedes Intervall der Region im
    Intervall der Regel liegt. Mit field="low_plus" zählt die Ergänzung der
    Region, mit field="low" die ganze Region. Die Drehung um eine Speiche
    verschiebt den Index in jeder Schicht des Cartwheels."""
    net = np.zeros((len(rules), len(opened)), dtype=np.int32)
    by_deg = collections.defaultdict(list)
    for i, o in enumerate(opened):
        by_deg[o["degree"]].append(i)
    for d, idx in by_deg.items():
        low = np.array([opened[i][field] for i in idx])
        upp = np.array([opened[i]["upp"] for i in idx])
        for k, ent in enumerate(rules):
            for m in ((False,) if R.is_symmetric(ent) else (False, True)):
                t = B.make_outlet(d, -1, m, ent)
                if t is None:
                    continue
                for x in range(d):
                    ok = np.ones(len(idx), dtype=bool)
                    for p, lo, up in zip(t.pos, t.low, t.upp):
                        layer, j = divmod(int(p) - 1, d)
                        q = layer * d + (j + x) % d + 1
                        ok &= (low[:, q] >= lo) & (upp[:, q] <= up)
                    net[k, idx] += ok
    return net


def select(a):
    """Wählt aus den gefundenen Regeln eine kleine Menge aus, die möglichst
    viele offene Fälle schliesst, und prüft jede gewählte Regel nach.

    Auswahl: gierig nach der Ladung, die eine Regel den noch offenen Regionen
    nimmt, geteilt durch die Zahl ihrer Outlets bei Grad 7 und 8. Eine Regel,
    die in der ganzen Region greift, zählt voll. Eine Regel, die nur in der
    Ergänzung greift, zählt mit dem Gewicht 0,2.

    Nachprüfung: Die Probe auf der Seite der Senke läuft mit der Basis, den
    schon gewählten Regeln und der Regel selbst. Bei dieser Reihenfolge deckt
    die Probe der zuletzt gewählten Regel jedes Cartwheel ab, in dem mehrere
    neue Regeln zugleich in dieselbe Nabe führen. Parallele Läufe von
    v20_chain.py kennen die Regeln der anderen Läufe nur verzögert, deshalb
    ist die Nachprüfung nötig."""
    import time
    import v19_chain as CH
    import v20_chain as C20
    work = WORK / a.name
    work.mkdir(parents=True, exist_ok=True)
    seen = {}
    for g in a.gemeinsam.split(","):
        for line in open(WORK / g):
            if line.strip():
                ent = [tuple(e) for e in json.loads(line)]
                seen.setdefault(ST.mirror_key(ent), ent)
    rules = list(seen.values())
    opened = load_open(a.offen)
    tmp = work / "rules_tmp"
    base = charges(a.basis, [], opened, tmp)
    net = effects(rules, opened)
    net_whole = effects(rules, opened, "low")
    if a.probe and rules:
        # Gegenprobe des Vergleichs in `effects` mit dem Rechenkern an einigen Regeln.
        for k in range(0, len(rules), max(1, len(rules) // 5)):
            ref = base - charges(a.basis, [rules[k]], opened, tmp)
            assert np.array_equal(ref, net[k]), f"Wirkung der Regel {k} weicht vom Rechenkern ab"
    cost = np.array([max(1, V.outlet_count(r, 7) + V.outlet_count(r, 8)) for r in rules])
    ev = CH.Evaluator(a.kmax)
    ch = C20.Chain20(ev, work, a.basis, 0, 10 ** 9, print)
    ch.node_limit = ch.node_limit0 = a.knoten
    ch.cap = ch.cap0 = 0
    ch.region_seconds = 10 ** 9
    need = np.maximum(base, 0)
    need_whole = need.copy()
    open0 = int((need > 0).sum())
    alive = np.ones(len(rules), dtype=bool)
    selected, rejected = [], 0
    t0 = time.time()
    while alive.any():
        gain = (np.minimum(need_whole[None, :], net_whole).sum(axis=1)
                + 0.2 * np.minimum(need[None, :], net).sum(axis=1)) / cost
        gain[~alive] = -1
        k = int(gain.argmax())
        if gain[k] <= 0:
            break
        alive[k] = False
        ch.budget = 10 ** 9
        ch.t_region = time.time()
        if ch.try_rule(rules[k], selected, 0) == []:
            selected.append(rules[k])
            need = np.maximum(need - net[k], 0)
            need_whole = np.maximum(need_whole - net_whole[k], 0)
        else:
            rejected += 1
    nums = R.write_rules(a.basis, [(e, f"V20 Regel {a.name} {i + 1}") for i, e in enumerate(selected)],
                         work / "rules")
    (work / "rules.json").write_text(json.dumps(
        [dict(number=n, entries=e, text=R.describe(e), mirror=V.relation(e)) for n, e in zip(nums, selected)],
        indent=1))
    allr = B.read_rules(work / "rules")
    res = dict(gefunden=len(rules), gewaehlt=len(selected), nachpruefung_verworfen=rejected,
               ohne_nutzen=int(alive.sum()), regionen=len(opened), offen_vorher=open0,
               offen_nachher=int((need_whole > 0).sum()), ergaenzung_offen_nachher=int((need > 0).sum()),
               outlets={d: len(B.make_outlets(d, allr)) for d in (7, 8, 9)},
               sekunden=round(time.time() - t0, 1))
    (work / "auswahl.json").write_text(json.dumps(res))
    print(json.dumps(res), flush=True)


_VAL = {}


def _val_init(kmax, knoten):
    import v19_chain as CH
    _VAL.update(ev=CH.Evaluator(kmax), knoten=knoten, key=None)


def _val_task(args):
    """Probe einer Regel auf der Seite der Senke mit der Regeldatei der
    Runde. Der Rechenkern wird je Prozess nur neu aufgebaut, wenn die Runde
    oder der Grad der Senke wechselt."""
    import v19_chain as CH
    import v17_prove as P
    from discharge import v17_search as S
    from discharge import v19_search as S19
    k, ent, path, rnd = args
    ev = _VAL["ev"]
    lo = ent[1][1]
    for e in ((9, 10, 11) if lo >= 9 else (lo,)):
        ax = CH.sink_axle(ent, e)
        if ax is None:
            continue
        if _VAL["key"] != (rnd, e):
            _VAL["orc"] = ev.setup(e, path)
            _VAL["key"] = (rnd, e)
        _VAL["orc"].sync()
        srch = S19.Collector(e, oracle=_VAL["orc"], node_limit=_VAL["knoten"], **P.OPTS)
        srch.open_cap = 0
        try:
            srch.explore(np.array(ax[0], dtype=np.int32), np.array(ax[1], dtype=np.int32), [])
        except S.Open:
            return k, False
        if srch.opened:
            return k, False
    if lo >= 9:
        ax = CH.sink_axle(ent, 12)
        _VAL["key"] = None
        if ax is not None and ev.bound12(ax[0], ax[1], path) > 5:
            return k, False
    return k, True


def validate(a):
    """Prüft jede Regel auf der Seite der Senke mit der ganzen Regelmenge.

    Die Probe einer Regel läuft mit der Basis und allen anderen Regeln der
    Menge. Besteht jede Regel, dann ist jedes Cartwheel geschlossen, in dem
    eine neue Regel in die Nabe führt. Regeln, die nicht bestehen, werden
    gestrichen. Das kann andere Regeln treffen, deren Senke von einer
    gestrichenen Regel Ladung abgegeben hat. Deshalb wiederholt sich die
    Prüfung, bis eine Runde nichts mehr streicht. Die Proben einer Runde
    laufen parallel."""
    import multiprocessing as mp
    import time
    work = WORK / a.name
    work.mkdir(parents=True, exist_ok=True)
    seen = {}
    for g in a.gemeinsam.split(","):
        for line in open(WORK / g):
            if line.strip():
                ent = [tuple(e) for e in json.loads(line)]
                seen.setdefault(ST.mirror_key(ent), ent)
    rules = list(seen.values())
    rounds = []
    t0 = time.time()
    ctx = mp.get_context("spawn")
    with ctx.Pool(a.workers, initializer=_val_init, initargs=(a.kmax, a.knoten), maxtasksperchild=2000) as pool:
        while rules and len(rounds) < a.runden:
            path = work / f"rules_runde{len(rounds) + 1}"
            R.write_rules(a.basis, [(e, "x") for e in rules], path)
            # Nach dem Grad der Senke geordnet, damit ein Prozess den Kern selten neu aufbaut.
            order = sorted(range(len(rules)), key=lambda k: (rules[k][1][1], k))
            tasks = [(k, rules[k], str(path), len(rounds)) for k in order]
            res = dict(pool.imap(_val_task, tasks, chunksize=max(1, len(tasks) // (4 * a.workers))))
            bad = [k for k, ok in res.items() if not ok]
            rounds.append(dict(regeln=len(rules), gestrichen=len(bad), sekunden=round(time.time() - t0, 1)))
            print(json.dumps(rounds[-1]), flush=True)
            if not bad:
                break
            rules = [r for k, r in enumerate(rules) if res[k]]
    stable = bool(rounds) and rounds[-1]["gestrichen"] == 0
    nums = R.write_rules(a.basis, [(e, f"V20 Regel {a.name} {i + 1}") for i, e in enumerate(rules)],
                         work / "rules")
    (work / "rules.json").write_text(json.dumps(
        [dict(number=n, entries=e, text=R.describe(e), mirror=V.relation(e)) for n, e in zip(nums, rules)],
        indent=1))
    allr = B.read_rules(work / "rules")
    out = dict(gefunden=len(seen), behalten=len(rules), runden=rounds, stabil=stable,
               outlets={d: len(B.make_outlets(d, allr)) for d in (7, 8, 9)})
    (work / "pruefung.json").write_text(json.dumps(out))
    print(json.dumps(out), flush=True)


def sequence(a):
    """Prüft Regeln der Reihe nach und behält die, die bestehen.

    Die Regeln aus `--vorab` (rules.json eines früheren Stands) gelten als
    geprüft und stehen am Anfang. Jede weitere Regel aus der gemeinsamen Datei
    wird mit der Basis und allen bisher behaltenen Regeln auf der Seite der
    Senke geprüft. Bei dieser Reihenfolge deckt die Probe der zuletzt
    behaltenen Regel jedes Cartwheel ab, in dem mehrere neue Regeln in
    dieselbe Nabe führen. Der Lauf endet nach `--minuten`."""
    import time
    import v19_chain as CH
    import v20_chain as C20
    work = WORK / a.name
    work.mkdir(parents=True, exist_ok=True)
    kept, keys = [], set()
    if a.vorab:
        for x in json.load(open(a.vorab)):
            ent = [tuple(e) for e in x["entries"]]
            kept.append(ent)
            keys.add(ST.mirror_key(ent))
    n0 = len(kept)
    todo = []
    for line in open(WORK / a.gemeinsam):
        if line.strip():
            ent = [tuple(e) for e in json.loads(line)]
            key = ST.mirror_key(ent)
            if key not in keys:
                keys.add(key)
                todo.append(ent)
    ch = C20.Chain20(CH.Evaluator(a.kmax), work, a.basis, 0, 10 ** 9, lambda s: None)
    ch.node_limit = ch.node_limit0 = a.knoten
    ch.cap = ch.cap0 = 0
    ch.region_seconds = 10 ** 9
    t0 = time.time()
    tested = rejected = 0
    for ent in todo:
        if time.time() - t0 > 60 * a.minuten:
            break
        tested += 1
        ch.budget = 10 ** 9
        ch.t_region = time.time()
        if ch.try_rule(ent, kept, 0) == []:
            kept.append(ent)
        else:
            rejected += 1
        if tested % 20 == 0:
            print(f"{tested} geprüft, {len(kept) - n0} behalten, {rejected} verworfen, "
                  f"{time.time() - t0:.0f} s", flush=True)
    nums = R.write_rules(a.basis, [(e, f"V20 Regel {a.name} {i + 1}") for i, e in enumerate(kept)],
                         work / "rules")
    (work / "rules.json").write_text(json.dumps(
        [dict(number=n, entries=e, text=R.describe(e), mirror=V.relation(e)) for n, e in zip(nums, kept)],
        indent=1))
    allr = B.read_rules(work / "rules")
    out = dict(vorab=n0, weitere=len(todo), geprueft=tested, behalten=len(kept) - n0, verworfen=rejected,
               nicht_geprueft=len(todo) - tested, regeln=len(kept),
               outlets={d: len(B.make_outlets(d, allr)) for d in (7, 8, 9)},
               sekunden=round(time.time() - t0, 1))
    (work / "folge.json").write_text(json.dumps(out))
    print(json.dumps(out), flush=True)


def coverage(a):
    """Zählt, wie viele Regionen eine Regeldatei ganz und wie viele sie in der
    Ergänzung schliesst (Schranke aus den erzwungenen Outlets)."""
    opened = load_open(a.offen)
    tmp = WORK / "cov_tmp.rules"
    out = {}
    for field in ("low", "low_plus"):
        R.write_rules(a.rules, [], tmp)
        ch = np.zeros(len(opened), dtype=np.int64)
        for d in sorted({o["degree"] for o in opened}):
            C.setup(d, rule_file=str(tmp), confs=[])
            for i, o in enumerate(opened):
                if o["degree"] == d:
                    f, al = C.forced(np.array(o[field], dtype=np.int32), np.array(o["upp"], dtype=np.int32))
                    ch[i] = 10 * (6 - d) + f.sum() + al.sum()
        out["ganz" if field == "low" else "ergaenzung"] = {
            str(d): int(sum(1 for i, o in enumerate(opened) if o["degree"] == d and ch[i] <= 0))
            for d in sorted({o["degree"] for o in opened})}
    out["regionen"] = {str(d): sum(1 for o in opened if o["degree"] == d) for d in sorted({o["degree"] for o in opened})}
    allr = B.read_rules(a.rules)
    out["outlets"] = {d: len(B.make_outlets(d, allr)) for d in (7, 8, 9)}
    out["eintraege"] = len(allr)
    print(json.dumps(out))
    if a.out:
        (WORK / a.out).write_text(json.dumps(out))


def check(a):
    rules = WORK / a.name / "rules"
    degs = a.grade or [5, 6, 7, 8, 9, 10, 11]
    tag = a.tag or a.name
    summary, _ = L20.run(rules, tag, degs, a.kmax, a.cap, a.workers, log=lambda s: print(s, flush=True))
    if a.zwoelf:
        summary["bound12"] = ST.bound12(rules, a.kmax)
        print(f"[{tag}] Grad 12: kleinste Schranke je Speiche {summary['bound12']}", flush=True)
        (L20.ROOT / "results" / f"v20_{tag}.json").write_text(json.dumps(summary, indent=1))


def patterns(a):
    opened = load_open(a.offen)
    cnt = collections.Counter(pattern(o) for o in opened)
    chg = collections.Counter(o["charge"] for o in opened)
    big = sum(1 for o in opened if any(o["low_plus"][i] >= 9 for i in range(1, o["degree"] + 1)))
    eight = sum(1 for o in opened if any(o["low_plus"][i] == 8 for i in range(1, o["degree"] + 1)))
    print(json.dumps(dict(regionen=len(opened), muster=len(cnt), ladung=dict(chg), mit_speiche_9plus=big,
                          mit_speiche_8=eight, unvollstaendig=sum(1 for o in opened if not o["complete"]),
                          haeufigste=cnt.most_common(25))))


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    k = sub.add_parser("kuerzen")
    k.add_argument("name")
    k.add_argument("gemeinsam")
    k.add_argument("offen", nargs="+")
    k.add_argument("--basis", required=True)
    c = sub.add_parser("pruefen")
    c.add_argument("name")
    c.add_argument("grade", nargs="*", type=int)
    c.add_argument("--cap", type=int, default=10 ** 9)
    c.add_argument("--kmax", type=int, default=14)
    c.add_argument("--zwoelf", action="store_true")
    c.add_argument("--workers", type=int, default=8)
    c.add_argument("--tag")
    w = sub.add_parser("auswahl")
    w.add_argument("name")
    w.add_argument("gemeinsam", help="Dateien unter results/v20_work, durch Komma getrennt")
    w.add_argument("offen", nargs="+")
    w.add_argument("--basis", required=True)
    w.add_argument("--kmax", type=int, default=14)
    w.add_argument("--knoten", type=int, default=150)
    w.add_argument("--probe", action="store_true")
    v = sub.add_parser("pruefung")
    v.add_argument("name")
    v.add_argument("gemeinsam")
    v.add_argument("--basis", required=True)
    v.add_argument("--kmax", type=int, default=14)
    v.add_argument("--knoten", type=int, default=150)
    v.add_argument("--workers", type=int, default=8)
    v.add_argument("--runden", type=int, default=8)
    sq = sub.add_parser("folge")
    sq.add_argument("name")
    sq.add_argument("gemeinsam")
    sq.add_argument("--basis", required=True)
    sq.add_argument("--vorab")
    sq.add_argument("--kmax", type=int, default=14)
    sq.add_argument("--knoten", type=int, default=150)
    sq.add_argument("--minuten", type=float, default=20)
    cv = sub.add_parser("abdeckung")
    cv.add_argument("rules")
    cv.add_argument("offen", nargs="+")
    cv.add_argument("--out")
    m = sub.add_parser("muster")
    m.add_argument("offen", nargs="+")
    a = ap.parse_args()
    {"kuerzen": prune, "pruefen": check, "muster": patterns, "auswahl": select,
     "pruefung": validate, "abdeckung": coverage, "folge": sequence}[a.cmd](a)


if __name__ == "__main__":
    main()
