"""Auswertung des Zensus aus v2_census.py.

Aufruf: python3 v2_analysis.py. Schreibt results/v2_analysis.json mit

- Anzahl und Anteil D-reduzierbarer Konfigurationen je (k, n),
- Trefferquoten der Faustregel k - n <= 4 und der Variante n > 3k/2 - 6,
- minimalen D-reduzierbaren Konfigurationen und Ausnahmen von der Monotonie,
- Einfluss von Kernknoten mit vier oder mehr Ringnachbarn,
- Status der Mitglieder der Mengen von Wernicke und Franklin.
"""
from __future__ import annotations

from collections import Counter
import json
import multiprocessing as mp

import numpy as np

from configs import (Completion, Core, canonical_config_key, core_from_ops, d_reducible,
                     edge_core, free_completion, ring_size)
from ringlib import n_types, ring_types
from v2_census import CENSUS, K_MAX, ROOT, WORKERS, make_core

OUT = ROOT / "results" / "v2_analysis.json"


# ---------------------------------------------------------------------------
# Teilkonfigurationen
# ---------------------------------------------------------------------------

def subcore(core, verts):
    """Teilkern auf der Knotenmenge verts oder None, wenn er nicht zulässig ist.

    Zulässig sind Knoten, Kanten und 2-zusammenhängende triangulierte Scheiben.
    Eine Menge von Dreiecken ist eine solche Scheibe, wenn ihre Randkanten einen
    einzigen einfachen Kreis bilden. Zusätzlich muss jede Kante zwischen Knoten
    aus verts in einem der Dreiecke liegen, sonst hätte der Teilkern ein Loch.
    Rückgabe: (Core, Liste der alten Knotennummern).
    """
    vs = sorted(verts)
    new = {v: j for j, v in enumerate(vs)}
    adj = {new[v]: {new[u] for u in core.adj[v] if u in new} for v in vs}
    if len(vs) == 1:
        return Core(1, [0], [], adj), vs
    if len(vs) == 2:
        return (Core(2, [0, 1], [], adj), vs) if adj[0] else None
    tris = [tuple(new[x] for x in t) for t in core.tris if all(x in new for x in t)]
    directed = {e for (x, y, z) in tris for e in ((x, y), (y, z), (z, x))}
    if len({frozenset(e) for e in directed}) != sum(len(a) for a in adj.values()) // 2:
        return None
    if len({v for e in directed for v in e}) != len(vs):
        return None
    border = [(u, v) for u, v in directed if (v, u) not in directed]
    nxt = dict(border)
    if not border or len(nxt) != len(border):
        return None
    start = min(nxt)
    walk, cur = [start], nxt[start]
    while cur != start:
        walk.append(cur)
        cur = nxt[cur]
    if len(walk) != len(border):
        return None
    return Core(len(vs), walk, tris, adj), vs


def subconfigs(core, gamma):
    """Alle echten Teilkonfigurationen als (Schlüssel, Ringgrösse, Knotenliste)."""
    for mask in range(1, (1 << core.n) - 1):
        res = subcore(core, [v for v in range(core.n) if mask >> v & 1])
        if res is None:
            continue
        sub, vs = res
        g = tuple(gamma[v] for v in vs)
        yield canonical_config_key(sub, g), ring_size(sub, g), vs


def key_of(rec):
    return canonical_config_key(make_core(rec["core"]), tuple(rec["gamma"]))


def sub_info(rec):
    return [(k, r, v) for k, r, v in subconfigs(make_core(rec["core"]), tuple(rec["gamma"]))]


# ---------------------------------------------------------------------------
# Ausnahmen von der Monotonie
# ---------------------------------------------------------------------------

def outside_extends(comp, removed, ring_col):
    """Lässt sich die Ringfärbung auf die Vervollständigung ohne `removed` fortsetzen?"""
    col = dict(zip(comp.ring, ring_col))
    todo = [v for v in range(comp.n_core) if v not in removed]

    def rec(j):
        if j == len(todo):
            return True
        v = todo[j]
        used = {col[u] for u in comp.adj[v] if u in col}
        for c in range(4):
            if c not in used:
                col[v] = c
                if rec(j + 1):
                    return True
                del col[v]
        return False

    return rec(0)


def exception_check(rec, verts):
    """Anzahl Restfärbungen, die sich ausserhalb der Teilkonfiguration fortsetzen lassen."""
    comp = free_completion(make_core(rec["core"]), tuple(rec["gamma"]))
    _, rest = d_reducible(comp)
    types = ring_types(comp.k)
    return sum(outside_extends(comp, set(verts), types[t]) for t in np.flatnonzero(rest))


def exception_job(job):
    rec, sets = job
    return [exception_check(rec, v) for v in sets]


# ---------------------------------------------------------------------------
# Kernknoten mit vier oder mehr Ringnachbarn
# ---------------------------------------------------------------------------

def leg_counts(rec):
    """Anzahl Ringnachbarn je Kernknoten."""
    core = make_core(rec["core"])
    return [g - core.deg(v) for v, g in enumerate(rec["gamma"])]


def without_four_legger(rec):
    """D-Reduzierbarkeit nach Entfernen eines Kernknotens v mit genau vier Ringnachbarn.

    Die vier Ringnachbarn liegen hintereinander auf dem Ring. Die beiden
    mittleren haben keine anderen Kernnachbarn. Sie werden gelöscht, und v rückt
    an ihre Stelle in den Ring. Das ist die freie Vervollständigung des Kerns
    ohne v, auch wenn dieser einen Schnittknoten hat. Der Ring wird um eins kürzer.
    """
    comp = free_completion(make_core(rec["core"]), tuple(rec["gamma"]))
    v = leg_counts(rec).index(4)
    k = comp.k
    legs = [j for j in range(k) if comp.ring[j] in comp.adj[v]]
    start = next(j for j in legs if (j - 1) % k not in legs)
    drop = {comp.ring[(start + 1) % k], comp.ring[(start + 2) % k]}
    assert all(comp.adj[x] & set(range(comp.n_core)) == {v} for x in drop)
    ring = [comp.ring[(start + 3 + j) % k] for j in range(k - 2)] + [v]
    core_left = [x for x in range(comp.n_core) if x != v]
    order = core_left + ring
    new = {x: j for j, x in enumerate(order)}
    adj = {new[x]: {new[u] for u in comp.adj[x] if u in new} for x in order}
    link = (new[comp.ring[start]], new[comp.ring[(start + 3) % k]])
    assert link[0] not in adj[link[1]] or k == 5
    small = Completion(len(core_left), len(order), [new[x] for x in ring], adj,
                       tuple(rec["gamma"][x] for x in core_left))
    return d_reducible(small)[0]


# ---------------------------------------------------------------------------
# Kerne mit Schnittknoten (Pfad a - m - b)
# ---------------------------------------------------------------------------

def completion_from_walk(n_core, walk, sectors, core_edges, gamma):
    """Freie Vervollständigung aus Randlauf und Anzahl Ringnachbarn je Ecke.

    Der Randlauf darf Knoten mehrfach enthalten. Damit sind auch Kerne mit
    Schnittknoten darstellbar, die configs.free_completion nicht unterstützt.
    sectors[j] ist die Anzahl Ringnachbarn an Ecke j, mindestens 1. Benachbarte
    Ecken teilen sich je einen Ringknoten.
    """
    L = len(walk)
    k = sum(s - 1 for s in sectors)
    ring = list(range(n_core, n_core + k))
    adj = {v: set() for v in range(n_core + k)}

    def link(a, b):
        adj[a].add(b)
        adj[b].add(a)

    for a, b in core_edges:
        link(a, b)
    at = 0
    for j in range(L):
        for s in range(sectors[j]):
            link(walk[j], ring[(at + s) % k])
        at += sectors[j] - 1
    for s in range(k):
        link(ring[s], ring[(s + 1) % k])
    assert all(len(adj[v]) == gamma[v] for v in range(n_core))
    return Completion(n_core, n_core + k, ring, adj, tuple(gamma), None)


def path_completion(ga, gm, gb):
    """Pfad a - m - b mit nicht benachbarten Enden und einem Ringnachbarn in einem Sektor."""
    return completion_from_walk(3, [0, 1, 2, 1], [ga - 1, 1, gb - 1, gm - 3],
                                [(0, 1), (1, 2)], (ga, gm, gb))


def status(name, comp, note):
    phi = comp.phi()
    ok, rest = d_reducible(comp, phi)
    return {"name": name, "modell": note, "k": comp.k, "n": comp.n_core,
            "phi_size": int(phi.sum()), "types": n_types(comp.k),
            "d_reducible": bool(ok), "rest_size": int(rest.sum())}


def classical_sets():
    tri = core_from_ops(())
    wern = [status(f"Kante {a}-{b}", free_completion(edge_core(), (a, b)), "Kante")
            for a, b in ((5, 5), (5, 6))]
    # Vergleich des eigenen Aufbaus mit der Bibliothek an Fällen, die beide abdecken.
    for a, b in ((5, 5), (5, 6), (6, 6)):
        own = completion_from_walk(2, [0, 1], [a - 1, b - 1], [(0, 1)], (a, b))
        lib = free_completion(edge_core(), (a, b))
        assert (own.k, own.phi().sum()) == (lib.k, lib.phi().sum())
    frank = []
    for a, b in ((5, 5), (5, 6), (6, 6)):
        frank.append(status(f"{a}-5-{b}", free_completion(tri, (5, a, b)),
                            "Nachbarn benachbart (Dreieck)"))
        frank.append(status(f"{a}-5-{b}", path_completion(a, 5, b),
                            "Nachbarn nicht benachbart (Pfad mit Schnittknoten)"))
    return wern, frank


# ---------------------------------------------------------------------------

def rule_table(recs, predict):
    t = Counter((bool(predict(r["k"], r["n"])), r["d_reducible"]) for r in recs)
    pos, neg = t[True, True] + t[True, False], t[False, True] + t[False, False]
    return {"vorhergesagt_reduzierbar": pos, "davon_reduzierbar": t[True, True],
            "vorhergesagt_nicht": neg, "davon_nicht_reduzierbar": t[False, False],
            "reduzierbar_total": t[True, True] + t[False, True],
            "trefferquote": round((t[True, True] + t[False, False]) / len(recs), 4)}


def main():
    recs = json.loads(CENSUS.read_text())
    with mp.Pool(WORKERS) as pool:
        keys = pool.map(key_of, recs, chunksize=32)
        subs = pool.map(sub_info, recs, chunksize=8)
    assert len(set(keys)) == len(recs)
    index = {key: j for j, key in enumerate(keys)}

    cells = Counter((r["k"], r["n"]) for r in recs)
    red = Counter((r["k"], r["n"]) for r in recs if r["d_reducible"])
    table = [{"k": k, "n": n, "anzahl": c, "d_reduzierbar": red[k, n],
              "anteil": round(red[k, n] / c, 4)} for (k, n), c in sorted(cells.items())]

    diff = {}
    for d in sorted({r["k"] - r["n"] for r in recs}):
        sel = [r["d_reducible"] for r in recs if r["k"] - r["n"] == d]
        diff[d] = {"anzahl": len(sel), "d_reduzierbar": sum(sel),
                   "anteil": round(sum(sel) / len(sel), 4)}

    minimal, contains, exceptions, outside = [], 0, [], 0
    sub_total = sub_out = 0
    for j, r in enumerate(recs):
        inside = [(index[k], v) for k, _, v in subs[j] if k in index]
        big = sum(rs > K_MAX for _, rs, _ in subs[j])
        assert big == len(subs[j]) - len(inside)
        sub_total += len(subs[j])
        sub_out += big
        hits = [(i, v) for i, v in inside if recs[i]["d_reducible"]]
        if hits:
            contains += 1
            if not r["d_reducible"]:
                exceptions.append((j, hits))
        elif r["d_reducible"]:
            minimal.append(j)
            outside += big > 0

    # Teilkonfigurationen mit Ring > 10 stehen nicht im Zensus. Für die minimalen
    # Kandidaten werden sie direkt berechnet.
    big = {}
    for j in minimal:
        for key, rs, v in subs[j]:
            if rs > K_MAX:
                big.setdefault(key, (rs, j, v))
    big_red = {}
    for key, (rs, j, v) in sorted(big.items(), key=lambda x: x[1][0]):
        sub, vs = subcore(make_core(recs[j]["core"]), v)
        big_red[key] = d_reducible(free_completion(sub, [recs[j]["gamma"][x] for x in vs]))[0]
    strict = [j for j in minimal if not any(big_red.get(key) for key, _, _ in subs[j])]

    max_legs = [max(leg_counts(r)) for r in recs]
    four = [j for j, m in enumerate(max_legs) if m == 4]
    with mp.Pool(WORKERS) as pool:
        ext = pool.map(exception_job, [(recs[j], [v for _, v in h]) for j, h in exceptions],
                       chunksize=4)
        reduced = pool.map(without_four_legger, [recs[j] for j in four], chunksize=8)
    exc = [{"index": j, "k": recs[j]["k"], "n": recs[j]["n"], "teil_indizes": [i for i, _ in h],
            "restfaerbungen_aussen_fortsetzbar_max": max(e)}
           for (j, h), e in zip(exceptions, ext)]
    four_table = Counter((recs[j]["d_reducible"], ok) for j, ok in zip(four, reduced))

    legs = Counter((m, r["d_reducible"]) for m, r in zip(max_legs, recs))
    low = Counter((r["k"] - r["n"] <= 4, r["d_reducible"]) for m, r in zip(max_legs, recs) if m < 4)
    in_exc = {j for j, _ in exceptions}
    open_legs = Counter(max_legs[j] for j, r in enumerate(recs)
                        if not r["d_reducible"] and j not in in_exc)
    wern, frank = classical_sets()

    out = {
        "konfigurationen": len(recs), "d_reduzierbar": sum(red.values()),
        "tabelle_k_n": table, "nach_k_minus_n": diff,
        "regel_k_minus_n_hoechstens_4": rule_table(recs, lambda k, n: k - n <= 4),
        "variante_unbelegt_n_groesser_3k2_minus_6": rule_table(recs, lambda k, n: 2 * n > 3 * k - 12),
        "variante_unbelegt_auf_der_linie": rule_table(
            [r for r in recs if 2 * r["n"] == 3 * r["k"] - 12], lambda k, n: True),
        "teilkonfigurationen": {"paare": sub_total, "davon_ring_groesser_10": sub_out},
        "minimal": {
            "anzahl_nur_zensus": len(minimal), "davon_mit_teil_ausserhalb_zensus": outside,
            "teile_mit_ring_ueber_10": len(big), "davon_d_reduzierbar": sum(big_red.values()),
            "anzahl": len(strict),
            "nach_n_k": [{"n": n, "k": k, "anzahl": c} for (n, k), c in sorted(
                Counter((recs[j]["n"], recs[j]["k"]) for j in strict).items())],
            "max_ringnachbarn": dict(sorted(Counter(max_legs[j] for j in strict).items())),
            "indizes": strict},
        "monotonie": {"mit_reduzierbarer_teilkonfiguration": contains,
                      "davon_nicht_reduzierbar": len(exc), "ausnahmen": exc},
        "ringnachbarn": {
            "nach_maximum": [{"max_ringnachbarn": m, "anzahl": legs[m, True] + legs[m, False],
                              "d_reduzierbar": legs[m, True]} for m in sorted(set(max_legs))],
            "reduzierbar_mit_mindestens_4": sum(c for (m, ok), c in legs.items() if ok and m >= 4),
            "hoechstens_3_und_k_minus_n_hoechstens_4": low[True, True] + low[True, False],
            "davon_reduzierbar": low[True, True],
            "maximum_4_status_K_und_K_ohne_v": {
                f"K {'ja' if a else 'nein'}, K-v {'ja' if b else 'nein'}": c
                for (a, b), c in sorted(four_table.items())},
            "nicht_reduzierbar_ohne_reduzierbaren_teil_nach_maximum": dict(sorted(open_legs.items()))},
        "wernicke": wern, "franklin": frank,
    }
    OUT.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    for key, val in out.items():
        if key == "monotonie":
            print(key, {a: b for a, b in val.items() if a != "ausnahmen"})
            print("  Ausnahmen nach (k, n):", Counter((e["k"], e["n"]) for e in exc))
            print("  aussen fortsetzbare Restfärbungen, Maximum:", max(
                e["restfaerbungen_aussen_fortsetzbar_max"] for e in exc))
        elif isinstance(val, list):
            print(key)
            for row in val:
                print("  ", row)
        else:
            print(key, val)


if __name__ == "__main__":
    main()
