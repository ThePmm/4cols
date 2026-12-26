"""V21: schnelle Suche nach Verstössen in der Nachbarschaft bekannter Fälle.

Die Suche geht von bekannten Cartwheels ohne reduzierbare Konfiguration aus.
Sie ändert den Grad einer Position, rechnet die Endladung mit den aktuellen
Gewichten und behält Nachbarn mit positiver Endladung, in denen das Orakel
keine reduzierbare Konfiguration findet. Jeder Fund ist eine neue Ungleichung
für das LP.

Die Suche ist nicht vollständig. Findet sie nichts, entscheidet der Prüfer
(v21_loop.separate).

Aufruf:
    python3 v21_lokal.py NAME [--runden 60] [--marge 0.15] [--starts 16000]
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import time

import numpy as np

import v21_lp as L
import v21_loop as M
from discharge import v17_base as B
from discharge import v17_core as C
from discharge import v19_search as S19

_ctx = {}


def _init(d, rules, unit, share):
    C.setup(d, rules=[], confs=[])
    M.load(d, rules, unit)
    o = S19.Oracle19(d, size_max=14, max_tests=40, kmax=M.KMAX, share=share)
    o.sync()
    _ctx.update(d=d, unit=unit, oracle=o)


def neighbours(d, low, upp):
    """Alle Fälle, die sich im Grad einer Position unterscheiden. Neue Fächer
    erhalten den Grad «9 oder mehr», entfallene Fächer werden frei."""
    for p in range(1, 5 * d + 1):
        if p > 2 * d and not (low[p] == upp[p] or low[p] == 9):
            continue
        cur = int(low[p])
        for g in (cur - 1, cur + 1):
            if not 5 <= g <= 9:
                continue
            l2, u2 = low.copy(), upp.copy()
            l2[p], u2[p] = g, (g if g < 9 else B.INF)
            if p <= d:
                for j in (2, 3, 4):
                    q = j * d + p
                    had = low[p] == upp[p] and low[p] >= j + 4
                    has = g < 9 and g >= j + 4
                    if has and not had:
                        l2[q], u2[q] = 9, B.INF
                    elif had and not has:
                        l2[q], u2[q] = 5, B.INF
            yield l2, u2


def _climb(args):
    """Steigt von einem Fall aus zu Nachbarn mit grösserer Endladung."""
    low, upp, keep, steps = args
    d, unit, oracle = _ctx["d"], _ctx["unit"], _ctx["oracle"]
    low, upp = np.array(low, dtype=np.int32), np.array(upp, dtype=np.int32)
    base = 10 * unit * (6 - d)
    f, _ = C.forced(low, upp)
    here = base + int(f.sum())
    out = []
    for _ in range(steps):
        cand = []
        for l2, u2 in neighbours(d, low, upp):
            f, _ = C.forced(l2, u2)
            c = base + int(f.sum())
            if c > 0:
                cand.append((c, len(cand), l2, u2))
        cand.sort(key=lambda t: (-t[0], t[1]))
        best = None
        got = 0
        for c, _, l2, u2 in cand:
            if C.reduce(l2, u2):
                continue
            hit, complete = oracle.exhaustive(l2, u2)
            if hit or not complete:
                continue
            out.append(([int(v) for v in l2], [int(v) for v in u2], c))
            if best is None:
                best = (c, l2, u2)
            got += 1
            if got >= keep:
                break
        if best is None or best[0] <= here:
            break
        here, low, upp = best
    return out


def local(st, d, rules, unit, k, starts, rng, keep=3, steps=4, workers=8):
    """Startet bei den Fällen mit der grössten Endladung unter den neuen
    Gewichten und bei zufälligen Fällen."""
    T = st.T
    idx = np.array([i for i, r in enumerate(T.rows) if r[0] == d])
    if not len(idx):
        return []
    near = idx[np.argsort(-st.value[idx])][:starts // 2]
    pick = np.unique(np.concatenate([near, rng.choice(idx, size=min(len(idx), starts // 2), replace=False)]))
    rng.shuffle(pick)
    jobs = [(T.rows[i][1], T.rows[i][2], keep, steps) for i in pick]
    found = []
    # Probe im Elternprozess: Ein Fehler beim Laden würde die Arbeitsprozesse endlos neu starten.
    M.load(d, rules, unit)
    with mp.Pool(workers, initializer=_init,
                 initargs=(d, rules, unit, str(M.WORK / f"discovered_{M.KMAX}.jsonl"))) as pool:
        for r in pool.imap_unordered(_climb, jobs, chunksize=16):
            found += r
    return found


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--runden", type=int, default=60)
    ap.add_argument("--marge", type=float, default=0.15)
    ap.add_argument("--starts", type=int, default=16000)
    ap.add_argument("--k", type=int, default=240)
    ap.add_argument("--neu", type=int, default=4000, help="übernommene Fälle je Grad und Runde")
    ap.add_argument("--grade", type=int, nargs="*", default=[7, 8, 9])
    ap.add_argument("--ruhe", type=int, default=30, help="Ende, wenn weniger neue Fälle gefunden werden")
    a = ap.parse_args()
    st = M.State(a.name)
    logf = open(st.dir / "log.txt", "a")

    def log(s):
        print(s, flush=True)
        logf.write(s + "\n")
        logf.flush()

    rng = np.random.default_rng(1000 + st.round)
    marge = a.marge
    for _ in range(a.runden):
        st.round += 1
        t0 = time.time()
        log(f"Runde {st.round} (lokal, Marge {marge})")
        while True:
            v, k = M.master(st, rng, a.k, log, margin=marge)
            if v < 1e-6 or marge == 0:
                break
            marge = round(marge - 0.05, 3) if marge > 0.05 else 0.0
            log(f"  LP mit dieser Marge nicht lösbar, neue Marge {marge}")
        if v > 1e-6:
            log("  LP behält Verstösse")
            st.save()
            break
        rules = [(e, int(w)) for e, w in zip(st.cols, k) if w > 0]
        (st.dir / "regeln.json").write_text(json.dumps(dict(unit=a.k, rules=rules)))
        total = 0
        for d in a.grade:
            t1 = time.time()
            found = local(st, d, rules, a.k, k, a.starts, rng)
            new, uniq = M.take(st, d, found, a.neu, rng)
            total += new
            log(f"  Grad {d}: {len(found)} Funde, {uniq} neu, {new} übernommen, grösste Endladung "
                f"{max((c for *_, c in found), default=0) / a.k:.2f}, {time.time() - t1:.0f} s")
        st.save()
        log(f"  Runde {st.round}: {total} neue Fälle, {time.time() - t0:.0f} s")
        if total < a.ruhe:
            break


if __name__ == "__main__":
    main()
