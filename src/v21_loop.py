"""V21: Schleife aus LP, neuen Regelmustern und Prüfer für Ring bis 14.

Ein Durchgang besteht aus drei Schritten:

1. Das LP (v21_lp) bestimmt die Gewichte aller Regeln gemeinsam. Bleiben
   Verstösse, erzeugt es neue Muster aus den Dualwerten.
2. Der Prüfer sucht je Grad für eine begrenzte Zeit in zufälliger Reihenfolge
   nach Cartwheels mit positiver Endladung ohne reduzierbare Konfiguration.
3. Jeder Fund wird eine neue Ungleichung.

Die Schleife endet, wenn der Prüfer alle Grade vollständig schliesst oder das
LP auch mit neuen Mustern Verstösse behält. Im zweiten Fall sind die Dualwerte
ein Beleg, dass die erreichbaren Muster auf den bekannten Fällen nicht genügen.

Speicher: 8 Prozesse mit je unter 0,6 GB.

Aufruf:
    python3 v21_loop.py NAME [--runden 20] [--sek7 90] [--sek 25] [--k 60]
"""
from __future__ import annotations

import argparse
import glob
import json
import multiprocessing as mp
import pickle
import queue
import random
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

import v17_prove as P
import v21_lp as L
from discharge import v17_base as B
from discharge import v17_core as C
from discharge import v17_search as S
from discharge import v19_search as S19
from discharge import v21_core as W

ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / "results" / "v21_work"
V20 = ROOT / "results" / "v20_work"
KMAX = 14
BASE = B.read_rules(B.DATA / "steinberger_L_42")
_ctx = {}


def base_weighted():
    """L_42 als gewichtete Liste: jeder Eintrag einzeln, die Spiegelbilder sind
    in der Datei eigene Einträge."""
    return [(ent, mir) for _, mir, ent in BASE]


def load(d, rules, unit):
    """Lädt L_42 mit Gewicht 1 und die neuen Regeln mit Gewicht k / unit."""
    outs = []
    for i, (ent, mir) in enumerate(base_weighted(), start=1):
        for sgn in (1, -1):
            t = B.make_outlet(d, sgn * i, mir, ent)
            if t is not None:
                t.value *= unit
                outs.append(t)
    for i, (ent, k) in enumerate(rules, start=1000):
        for m in ((False,) if L.symmetric(ent) else (False, True)):
            for sgn in (1, -1):
                t = B.make_outlet(d, sgn * i, m, ent)
                if t is not None:
                    t.value *= int(k)
                    outs.append(t)
    W.install(d, outs, unit)
    return outs


class Collector(S19.Collector):
    """Sammelsuche aus V19 mit der Ladungseinheit `unit`."""

    unit = 1

    def decided_cut(self, low, upp):
        d = self.d
        sc = C.cuts(low, upp)
        cl = self.cut_list(low, upp)
        best, arg = 0.0, None
        for n, t in cl:
            s = sc[n, t - 6]
            if s > best + 1e-9:
                best, arg = s, (n, t)
        if arg is not None:
            return arg
        for n, t in cl:
            if upp[n] <= 8:
                return (n, t)
        lowp = low.copy()
        for p in range(1, 5 * d + 1):
            if low[p] < upp[p] and B.fan_exists(d, low, upp, p):
                lowp[p] = 9
        f, a = C.forced(lowp, upp)
        charge = int(10 * self.unit * (6 - d) + f.sum())
        if charge <= 0 or a.sum() != 0:
            self.stat["fallback"] += 1
            if not cl:
                raise S.Open(low, upp, "kein Schnitt")
            return cl[0]
        hit, complete = self.oracle.exhaustive(low, upp)
        if hit:
            if self.oracle.reduce_banning(low, upp):
                return "reduced"
            hit, complete = self.oracle.exhaustive(low, upp)
            if hit:
                self.stat["fallback"] += 1
                if cl:
                    return cl[0]
        self.opened.append(dict(low_plus=[int(x) for x in lowp], upp=[int(x) for x in upp],
                                charge=charge, complete=bool(complete), hit=bool(hit)))
        return "open"


def _init(d, rules, unit, opts, oracle):
    C.setup(d, rules=[], confs=[])
    load(d, rules, unit)
    Collector.unit = unit
    _ctx.update(d=d, opts=opts, oracle=S19.Oracle19(d, **oracle))
    _ctx["oracle"].sync()


def _task(args):
    task, rel = args
    sub = []
    s = Collector(_ctx["d"], defer=task["depth"] + rel, tasks=sub, prefix=f"{task['id']}.",
                  oracle=_ctx["oracle"], **_ctx["opts"])
    err = None
    try:
        s.explore(np.array(task["low"], dtype=np.int32), np.array(task["upp"], dtype=np.int32),
                  [S.Sym.unpack(t) for t in task["syms"]], task["depth"])
    except S.Open as e:
        err = str(e)
    return getattr(s, "opened", []), sub, err


def separate(d, rules, unit, seconds, cap, workers=8, seed=0):
    """Sucht höchstens `seconds` lang nach Verstössen. Liefert (Funde,
    vollständig, Zahl erledigter Aufgaben, wartende Aufgaben, Fehler)."""
    opts = dict(P.OPTS)
    for key in ("slack", "look_slack"):
        opts[key] = opts[key] * unit
    oracle = dict(size_max=14, max_tests=40, kmax=KMAX, share=str(WORK / f"discovered_{KMAX}.jsonl"))
    rng = random.Random(seed)
    low, upp = B.trivial_axle(d)
    waiting = [dict(id="", depth=0, low=low, upp=upp, syms=[])]
    found, errors, done, flying = [], [], 0, 0
    results = queue.Queue()
    # Probe im Elternprozess: Ein Fehler beim Laden würde die Arbeitsprozesse endlos neu starten.
    load(d, rules, unit)
    t0 = time.time()
    with mp.Pool(workers, initializer=_init, initargs=(d, rules, unit, opts, oracle)) as pool:
        while waiting or flying:
            while waiting and flying < 2 * workers:
                task = waiting.pop(rng.randrange(len(waiting)))
                pool.apply_async(_task, ((task, 2),), callback=results.put, error_callback=results.put)
                flying += 1
            try:
                r = results.get(timeout=max(0.1, t0 + seconds - time.time()))
            except queue.Empty:
                break
            flying -= 1
            if isinstance(r, BaseException):
                pool.terminate()
                raise r
            done += 1
            found += r[0]
            waiting += r[1]
            if r[2]:
                errors.append(r[2])
            if len(found) >= cap or time.time() - t0 > seconds:
                break
        pool.terminate()
    return found, not waiting and not flying and not found and not errors, done, len(waiting) + flying, errors


_outs42 = {}


def charge42(d, lows, upps):
    """Endladung der Nabe nach L_42 für vollständig bestimmte Fälle, blockweise."""
    if d not in _outs42:
        rows = []
        for t in B.make_outlets(d, BASE):
            for x in range(d):
                pos = [((p - 1) // d) * d + ((p - 1) % d + x) % d + 1 for p in map(int, t.pos)]
                rows.append((t.value, np.array(pos), np.array(t.low), np.array(t.upp)))
        _outs42[d] = rows
    low, upp = np.atleast_2d(np.asarray(lows)), np.atleast_2d(np.asarray(upps))
    out = np.full(len(low), 10 * (6 - d), dtype=np.int64)
    for v, p, lo, up in _outs42[d]:
        out += v * np.all((low[:, p] >= lo) & (upp[:, p] <= up), axis=1)
    return out


def take(st, d, found, limit, rng):
    """Übernimmt höchstens `limit` neue Fälle [(low, upp, Endladung)]: die Hälfte
    mit der grössten Endladung, die andere Hälfte zufällig."""
    uniq = {}
    for lo, up, c in found:
        key = st.T.key(d, lo)
        if key not in st.T.seen and key not in uniq:
            uniq[key] = (lo, up, c)
    rows = sorted(uniq.values(), key=lambda r: -r[2])
    if len(rows) > limit:
        rest = rng.permutation(np.arange(limit // 2, len(rows)))[:limit - limit // 2]
        rows = rows[:limit // 2] + [rows[i] for i in rest]
    if rows:
        c0 = charge42(d, [r[0] for r in rows], [r[1] for r in rows])
        for (lo, up, _), c in zip(rows, c0):
            st.T.add(d, lo, up, int(c))
    return len(rows), len(uniq)


class State:
    def __init__(self, name):
        self.dir = WORK / name
        self.dir.mkdir(parents=True, exist_ok=True)
        self.T = L.EdgeTable()
        self.cols, self.keys, self.x = [], set(), np.zeros(0)
        self.blocks = []            # je Regel die Wirkung auf die Zeilen, nach Zeilenblöcken
        self.round = 0
        f = self.dir / "stand.pickle"
        if f.exists():
            s = pickle.load(open(f, "rb"))
            for r in s["rows"]:
                self.T.add(*r)
            for e in s["cols"]:
                self.add_col(e)
            self.round = s["round"]
        else:
            for d in (7, 8):
                for o in json.load(open(V20 / "s0" / f"offen{d}.json")):
                    self.T.add(d, o["low_plus"], o["upp"], o["charge"])
            for g in sorted(glob.glob(str(V20 / "k*_shared.jsonl"))):
                for line in open(g):
                    if line.strip():
                        self.add_col(L.norm(json.loads(line)))

    def add_col(self, e):
        if not L.valid(e) or L.mirror(e) in self.keys:
            return False
        self.keys.add(L.mirror(e))
        self.cols.append(e)
        return True

    def save(self):
        tmp = self.dir / "stand.tmp"
        pickle.dump(dict(rows=self.T.rows, cols=self.cols, round=self.round), open(tmp, "wb"))
        tmp.replace(self.dir / "stand.pickle")


def master(st, rng, unit, log, steps=60, eps=1e-3, margin=0.0, chunk=1500):
    """LP mit Spaltenerzeugung auf einer Arbeitsmenge von Fällen. Liefert
    (Verstösse, ganzzahlige Gewichte).

    Die Arbeitsmenge enthält die zuletzt bindenden Fälle. Nach jeder Lösung
    kommen die am stärksten verletzten übrigen Fälle dazu. Am Ende erfüllen
    die Gewichte die Ungleichungen aller Fälle."""
    T = st.T
    T.arrays()
    t0 = time.time()
    m = len(T.rows)
    # Wirkungen auf bekannte Fälle ändern sich nicht. Gerechnet werden nur neue Zeilen.
    cache = getattr(st, "cache", {})
    cols = []
    for e in st.cols:
        c = cache.get(e)
        if c is None:
            c = T.column(e)
        elif c.shape[0] < m:
            c = sp.vstack([c, T.column(e, c.shape[0])], format="csc")
        cache[e] = c
        cols.append(c)
    st.cache = cache
    work = np.zeros(m, dtype=bool)
    old = getattr(st, "work", np.zeros(0, dtype=bool))
    work[:len(old)] = old
    if not work.any():
        work[rng.choice(m, size=min(m, chunk), replace=False)] = True
    n_lp = 0
    for it in range(steps):
        A = sp.hstack(cols, format="csr")
        G = A + margin * abs(A) if margin else A
        cost = np.array([1.0 + 0.05 * len(e) for e in st.cols])
        idx = np.flatnonzero(work)
        v, x, yw = L.solve(A[idx], T.c0[idx], cost, eps=eps, margin=margin)
        n_lp += 1
        if v > 1e-6:
            y = np.zeros(m)
            y[idx] = yw
            n0 = len(st.cols)
            for zero in (False, True):
                for _, e in L.price(T, y, rng, seeds=40, greedy_zero=zero):
                    if st.add_col(e):
                        cache[e] = T.column(e)
                        cols.append(cache[e])
            if len(st.cols) == n0:
                break
            continue
        val = T.c0 + G @ x
        out = np.flatnonzero((val > 1e-7) & ~work)
        # Nicht bindende Fälle verlassen die Arbeitsmenge, damit das LP klein bleibt.
        if len(idx) > 6 * chunk:
            work[idx[val[idx] < -0.5]] = False
        if not len(out):
            break
        top = out[np.argsort(-val[out])]
        pick = np.concatenate([top[:chunk // 2], rng.permutation(top[chunk // 2:])[:chunk // 2]])
        work[pick] = True
    else:
        log("  LP: Schrittgrenze erreicht")
    st.work = work
    k = np.zeros(len(st.cols), dtype=int)
    k[:len(x)] = np.rint(x * unit).astype(int)
    st.value = (T.c0 * unit + A @ k[:A.shape[1]]) / unit
    log(f"  LP: {n_lp} Lösungen, {time.time() - t0:.0f} s, {m} Fälle, davon {int(work.sum())} im LP, "
        f"{len(st.cols)} Muster, Verstösse {v:.4f}, Regeln mit Gewicht {int((k > 0).sum())}, "
        f"Summe {x.sum():.1f}, nach Rundung verletzt {int((st.value > 1e-9).sum())}")
    # Muster ohne Gewicht verfallen nach 12 Runden. Die Spaltenerzeugung findet sie bei Bedarf wieder.
    st.idle = getattr(st, "idle", {})
    keep = []
    for j, e in enumerate(st.cols):
        st.idle[e] = 0 if k[j] > 0 else st.idle.get(e, 0) + 1
        if st.idle[e] <= 12:
            keep.append(j)
        else:
            st.keys.discard(L.mirror(e))
            cache.pop(e, None)
            st.idle.pop(e, None)
    st.cols = [st.cols[j] for j in keep]
    return v, k[keep]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--runden", type=int, default=20)
    ap.add_argument("--sek7", type=float, default=90)
    ap.add_argument("--sek", type=float, default=25)
    ap.add_argument("--k", type=int, default=60)
    ap.add_argument("--cap", type=int, default=4000)
    ap.add_argument("--grade", type=int, nargs="*", default=[7, 8, 9, 10, 11])
    a = ap.parse_args()
    st = State(a.name)
    logf = open(st.dir / "log.txt", "a")

    def log(s):
        print(s, flush=True)
        logf.write(s + "\n")
        logf.flush()

    rng = np.random.default_rng(st.round + 1)
    for _ in range(a.runden):
        st.round += 1
        t0 = time.time()
        log(f"Runde {st.round}")
        v, k = master(st, rng, a.k, log)
        rules = [(e, int(w)) for e, w in zip(st.cols, k) if w > 0]
        (st.dir / "regeln.json").write_text(json.dumps(dict(unit=a.k, rules=rules)))
        if v > 1e-6:
            log("  LP behält Verstösse")
            st.save()
            break
        closed = {}
        for d in a.grade:
            sec = a.sek7 if d == 7 else a.sek
            t1 = time.time()
            found, closed[d], done, wait, err = separate(d, rules, a.k, sec, a.cap, seed=st.round)
            new, _ = take(st, d, [(o["low_plus"], o["upp"], o["charge"]) for o in found
                                  if o["complete"] and not o["hit"]], a.cap, rng)
            log(f"  Grad {d}: {len(found)} Funde, {new} neu, grösste Endladung "
                f"{max((o['charge'] for o in found), default=0) / a.k:.2f}, geschlossen {closed[d]}, "
                f"{done} Aufgaben, {wait} wartend, {len(err)} Fehler, {time.time() - t1:.0f} s")
        st.save()
        log(f"  Runde {st.round}: {time.time() - t0:.0f} s")
        if all(closed.values()):
            log("ALLE GRADE GESCHLOSSEN")
            break


if __name__ == "__main__":
    main()
