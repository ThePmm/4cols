"""V3: Antichain-Verfahren in Runden mit parallelen Expansionen.

Das Ergebnis ist dasselbe wie bei `v3_core.antichain_reach`. Die Reihenfolge,
in der Mengen expandiert und eingefügt werden, beeinflusst das Ergebnis nicht,
solange jedes Element der End-Antichain expandiert wurde (Begründung dort).

Ablauf einer Runde: Die noch nicht expandierten Elemente mit den wenigsten
Typen werden auf Arbeitsprozesse verteilt. Jeder Prozess berechnet die
Nachfolger und verwirft sofort alle, unter denen im Schnappschuss der Antichain
bereits ein Element liegt. Der Hauptprozess fügt die übrigen Kandidaten nach
Grösse sortiert ein und prüft sie nur noch gegen die in dieser Runde neu
hinzugekommenen Zeilen.

Aufruf: python3 v3_parallel.py K [Sekunden] [Prozesse] [elide]
Schreibt results/v3_anti<K>.json, mit «elide» results/v3_anti<K>_elided.json.
Mit «elide» werden die Mengen zum Ring K nicht gespeichert (siehe _successors).
`python3 v3_parallel.py check` vergleicht beide Varianten mit der sequenziellen
Suche und schreibt results/v3_parallel_check.json.
"""
from __future__ import annotations

import json
import multiprocessing as mp
import sys
import time

import numpy as np

from v3_core import (Antichain, C_batch, E_batch, all_images, antichain_reach, int_to_bool,
                     int_to_words, keys_of, n_words, pack, psi, successors)

RES = "../results"
_SNAP = {}      # k -> (Zeilen, lebendig, Besitzer), vor dem Fork gesetzt
_K = None
_ELIDE = False  # True: Mengen zum Ring K werden nicht gespeichert


def _hit(rows, alive, s):
    ns = ~s
    idx = np.flatnonzero(((rows[:, 0] & ns[0]) == 0) & alive)
    for w in range(1, rows.shape[1]):
        if len(idx) == 0:
            return False
        idx = idx[(rows[idx, w] & ns[w]) == 0]
    return len(idx) > 0


def _superset_owners(rows, alive, owner, s):
    """Elemente des Schnappschusses, von denen ein Diederbild s enthält."""
    idx = np.flatnonzero(((s[0] & ~rows[:, 0]) == 0) & alive)
    for w in range(1, rows.shape[1]):
        if len(idx) == 0:
            return ()
        idx = idx[(s[w] & ~rows[idx, w]) == 0]
    return tuple(set(owner[idx].tolist()))


def _successors(arr, k):
    """Nachfolger wie in v3_core.successors. Im Modus ohne oberste Ebene werden
    die Mengen zum Ring K nicht gespeichert: Für k = K - 1 treten an die Stelle
    von E_i die zusammengesetzten Schritte C_j nach E_i, die wieder beim Ring
    K - 1 landen. Mengen zum Ring K haben keine anderen Nachfolger, deshalb
    ändert das die Antichains für k < K nicht. Nichtminimale Mengen zum Ring K
    liefern nur Kandidaten, die von denen der minimalen dominiert werden."""
    if not _ELIDE or k < _K - 1:
        yield from successors(arr, k, _K)
        return
    yield from successors(arr, k, _K - 1)
    for i in range(k):
        e = E_batch(arr, k, i)
        for j in range(k + 1):
            yield k, 'EC', (i, j), None, C_batch(e, k + 1, j)


def _expand_chunk(items):
    out = []
    for (k, key) in items:
        arr = int_to_bool(key, k)[None, :]
        for k2, op, i, _, res in _successors(arr, k):
            if not res.any():
                out.append((k2, 0, 0, k, key, op, i, 0, ()))
                continue
            rows, alive, owner = _SNAP[k2]
            sup = ()
            if len(rows):
                s = pack(res)[0]
                if _hit(rows, alive, s):
                    continue
                sup = _superset_owners(rows, alive, owner, s)
            ints = keys_of(all_images(res, k2)[:, 0, :])
            g = min(range(len(ints)), key=lambda j: ints[j])
            out.append((k2, ints[g], int(res.sum()), k, key, op, i, g, sup))
    return out


def antichain_reach_parallel(K, workers=12, batch=3000, time_limit=None, verbose=False,
                             elide_top=False):
    """Antichains je k für Ringschranke K. Mit elide_top=True nur für k < K."""
    global _SNAP, _K, _ELIDE
    _K = K
    _ELIDE = elide_top
    t0 = time.time()
    ctx = mp.get_context("fork")
    chains = {k: Antichain(k) for k in range(3, K + (0 if elide_top else 1))}
    chains[3].add(1, pack(np.ones((1, 1), bool)))
    parent = {(3, 1): None}
    todo = {(3, 1): 1}       # nicht expandierte Elemente -> Anzahl Typen
    status = {"complete": True, "empty_reached": False, "pops": 0, "inserted": 1,
              "removed": 0, "rounds": 0, "workers": workers}
    while todo:
        status["rounds"] += 1
        items = sorted(todo, key=lambda st: (todo[st], st))[:batch]
        for st in items:
            del todo[st]
        status["pops"] += len(items)
        _SNAP = {k: (c.rows[:c.n_rows].copy(), c.alive[:c.n_rows].copy(),
                     c.owner[:c.n_rows].copy()) for k, c in chains.items()}
        n_snap = {k: c.n_rows for k, c in chains.items()}
        if len(items) < 4 * workers:
            results = [_expand_chunk(items)]
        else:
            chunks = [items[j::workers * 4] for j in range(workers * 4)]
            with ctx.Pool(workers) as pool:
                results = pool.map(_expand_chunk, chunks)
        cands = {}
        for res in results:
            for c in res:
                if c[2] == 0:
                    status["empty_reached"] = True
                    continue
                cands.setdefault((c[0], c[1]), c)
        for (k2, key2), c in sorted(cands.items(), key=lambda kv: (kv[1][2], kv[0])):
            ch = chains[k2]
            if key2 in ch.key_to_id:
                continue
            s = int_to_words(key2, n_words(k2))
            # Gegen den Schnappschuss ist der Kandidat schon geprüft. Es bleiben die
            # Zeilen, die in dieser Runde dazugekommen sind. Der Zeilenspeicher wird
            # in dieser Schleife nicht verdichtet (siehe unten), der Index gilt also.
            start = n_snap[k2]
            rows = ch.rows[start:ch.n_rows]
            if len(rows) and _hit(rows, ch.alive[start:ch.n_rows], s):
                continue
            # Echte Obermengen des Kandidaten können nur im Schnappschuss liegen:
            # Die Kandidaten werden nach wachsender Grösse eingefügt, was in dieser
            # Runde schon dazukam, hat also höchstens so viele Typen wie der Kandidat.
            # Die Obermengen im Schnappschuss hat der Arbeitsprozess bestimmt.
            gone = [e for e in c[8] if e in ch.elems]
            if gone:
                dead = np.isin(ch.owner[:ch.n_rows], gone)
                ch.alive[:ch.n_rows][dead] = False
                for e in gone:
                    old_key = ch.elems.pop(e)
                    del ch.key_to_id[old_key]
                    todo.pop((k2, old_key), None)
                status["removed"] += len(gone)
            im = np.unique(all_images(int_to_bool(key2, k2)[None, :], k2)[:, 0, :], axis=0)
            # Zeilen anhängen, ohne zu verdichten.
            need = ch.n_rows + len(im)
            if need > ch.rows.shape[0]:
                cap = max(2 * ch.rows.shape[0], need)
                for name in ("rows", "owner", "alive"):
                    old_arr = getattr(ch, name)
                    new_arr = np.zeros((cap,) + old_arr.shape[1:], old_arr.dtype)
                    new_arr[:len(old_arr)] = old_arr
                    setattr(ch, name, new_arr)
            e = ch.next_id
            ch.next_id += 1
            ch.rows[ch.n_rows:need] = im
            ch.owner[ch.n_rows:need] = e
            ch.alive[ch.n_rows:need] = True
            ch.n_rows = need
            ch.elems[e] = key2
            ch.key_to_id[key2] = e
            parent[(k2, key2)] = (c[3], c[4], c[5], c[6], c[7])
            status["inserted"] += 1
            todo[(k2, key2)] = c[2]
        if verbose:
            print(f"  Runde {status['rounds']}: {status['pops']} expandiert, "
                  f"{ {k: len(c.elems) for k, c in chains.items()} }, offen {len(todo)}, "
                  f"{time.time() - t0:.0f}s", flush=True)
        if time_limit and time.time() - t0 > time_limit:
            status["complete"] = False
            break
    status["seconds"] = time.time() - t0
    return chains, parent, status


def summarize(K, chains, st, limit):
    out = {"K": K, "time_limit": limit,
           "counts": {k: len(c.elems) for k, c in chains.items()}, **st}
    for k, c in chains.items():
        sz = [int(np.bitwise_count(int_to_words(x, n_words(k))).sum()) for x in c.keys()]
        ps_ = [psi(x, k) for x in c.keys()]
        out.setdefault("min_size", {})[k] = min(sz)
        out.setdefault("max_size", {})[k] = max(sz)
        out.setdefault("sets_of_min_size", {})[k] = sz.count(min(sz))
        out.setdefault("psi_min", {})[k] = min(ps_)
        out.setdefault("psi_bound", {})[k] = 3 * 2 ** k
        out.setdefault("sets_below_psi_bound", {})[k] = sum(p < 3 * 2 ** k for p in ps_)
    return out


def pairwise_min(chain, k, sample=None, seed=1):
    """Kleinster Schnitt zweier Elemente über alle Diederbilder. Mit `sample`
    wird nur eine Stichprobe der Elemente gegen alle Zeilen geprüft."""
    rows = chain.image_matrix()
    keys = chain.keys()
    if sample and len(keys) > sample:
        rng = np.random.default_rng(seed)
        keys = [keys[j] for j in rng.choice(len(keys), sample, replace=False)]
    mn, viol = None, 0
    for x in keys:
        pc = np.bitwise_count(rows & int_to_words(x, n_words(k))).sum(axis=1)
        m = int(pc.min())
        viol += int((pc == 0).sum())
        mn = m if mn is None else min(mn, m)
    return {"sets_checked": len(keys), "rows": int(len(rows)), "min_intersection": mn,
            "violations": viol}


def run_check():
    """Gegenprobe: parallele Suche und Modus ohne oberste Ebene gegen die
    sequenzielle Suche. Schreibt results/v3_parallel_check.json."""
    out = {}
    for K in (6, 7, 8, 9):
        seq, _, _ = antichain_reach(K)
        par, _, st = antichain_reach_parallel(K, workers=6, batch=1500)
        eli, _, st2 = antichain_reach_parallel(K, workers=6, batch=1500, elide_top=True)
        out[K] = {
            "parallel_equals_sequential": all(set(par[k].keys()) == set(seq[k].keys())
                                              for k in range(3, K + 1)),
            "elided_equals_sequential_below_K": all(set(eli[k].keys()) == set(seq[k].keys())
                                                    for k in range(3, K)),
            "counts": {k: len(c.elems) for k, c in seq.items()},
            "removed_parallel": st["removed"], "removed_elided": st2["removed"],
        }
        print(K, out[K], flush=True)
    json.dump(out, open(f"{RES}/v3_parallel_check.json", "w"), indent=1, default=int)


if __name__ == "__main__":
    if sys.argv[1] == "check":
        run_check()
        sys.exit(0)
    K = int(sys.argv[1])
    limit = float(sys.argv[2]) if len(sys.argv) > 2 else 560.0
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    elide = len(sys.argv) > 4 and sys.argv[4] == "elide"
    chains, parent, st = antichain_reach_parallel(K, workers=workers, time_limit=limit,
                                                  verbose=True, elide_top=elide)
    out = summarize(K, chains, st, limit)
    out["elide_top"] = elide
    if st["complete"]:
        # Gegenprobe und Stabilisierung: Vergleich mit dem sequenziellen Lauf für K - 1.
        prev, _, _ = antichain_reach(K - 1)
        out["compare_with_K_minus_1"] = {
            k: {"prev": len(prev[k].elems), "now": len(chains[k].elems),
                "kept": len(set(prev[k].keys()) & set(chains[k].keys())),
                "dropped": len(set(prev[k].keys()) - set(chains[k].keys())),
                "new": len(set(chains[k].keys()) - set(prev[k].keys()))}
            for k in range(3, K)}
        out["pairwise"] = {k: pairwise_min(chains[k], k, sample=400) for k in chains if k >= 4}
    name = f"v3_anti{K}_elided.json" if elide else f"v3_anti{K}.json"
    json.dump(out, open(f"{RES}/{name}", "w"), indent=1, default=int)
    print(out)
