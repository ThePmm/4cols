"""V8: Unabhängige Prüfung der Vermutung aus V7 mit den Schäl-Operatoren.

Für eine Fast-Triangulierung G mit Ring der Länge k sei
    mu(G) = 2^(k-3) * E[Anzahl der Farben, die auf dem Ring fehlen],
der Erwartungswert über alle 4-Färbungen von G. Die Vermutung lautet mu(G) >= 1.
Sie ist gleichwertig zu c(T) >= 2^(3-d) c(T - v) für jede Triangulierung T und
jeden Knoten v vom Grad d, weil die Zahl der fehlenden Ringfarben die Zahl der
Farben ist, die v erhalten kann.

Das Skript rechnet mit den Zählvektoren aus ringlib und nicht mit dem Zähler aus
V7. Drei Läufe: vollständige Aufzählung aller Zählvektoren bis zu einer
Schrittzahl, lange Zufallsfolgen, und eine gezielte Suche nach kleinem mu.
"""
from __future__ import annotations

import json
import math
import random
import time
from fractions import Fraction

import numpy as np

from ringlib import C_table, E_table, dihedral_perms, ring_types

K_MAX = 9


def weights(k):
    """(mult, miss): Anzahl konkreter Färbungen je Typ und Anzahl fehlender Farben."""
    mult, miss = [], []
    for t in ring_types(k):
        nc = max(t) + 1
        mult.append(math.factorial(4) // math.factorial(4 - nc))
        miss.append(4 - nc)
    return np.array(mult, dtype=object), np.array(miss, dtype=object)


W = {k: weights(k) for k in range(3, K_MAX + 1)}
WF = {k: (np.array(W[k][0], dtype=float), np.array(W[k][1], dtype=float)) for k in W}


def mu_exact(v, k):
    mult, miss = W[k]
    tot = int((mult * v).sum())
    m = int((mult * miss * v).sum())
    return Fraction(m * 2 ** (k - 3), tot)


def mu_float(v, k):
    mult, miss = WF[k]
    return float((mult * miss * v).sum() * 2 ** (k - 3) / (mult * v).sum())


def apply(v, k, op, i):
    if op == 'E':
        e = E_table(k, i)
        out = np.zeros(len(e), dtype=v.dtype)
        m = e >= 0
        out[m] = v[e[m]]
        return k + 1, out
    a, b = C_table(k, i)
    return k - 1, v[a] + v[b]


def canon_vec(v, k):
    """Kanonischer Schlüssel eines ganzzahligen Zählvektors bis auf Diedersymmetrie."""
    best = None
    for _, _, perm in dihedral_perms(k):
        img = [0] * len(v)
        for t, p in enumerate(perm):
            img[p] = v[t]
        key = tuple(img)
        if best is None or key < best:
            best = key
    return best


def exhaustive(max_ops, k_cap):
    """Alle verschiedenen Zählvektoren, die mit höchstens max_ops Schritten und
    Ring <= k_cap erreichbar sind."""
    start = np.ones(1, dtype=object)
    seen = {(3, canon_vec(start, 3))}
    frontier = [(3, start)]
    stats = {}
    below = []
    for depth in range(max_ops + 1):
        nxt = []
        for k, v in frontier:
            m = mu_exact(v, k)
            s = stats.setdefault(k, {"count": 0, "min": None, "equal": 0, "min_above": None})
            s["count"] += 1
            if s["min"] is None or m < s["min"]:
                s["min"] = m
            if m == 1:
                s["equal"] += 1
            elif m > 1 and (s["min_above"] is None or m < s["min_above"]):
                s["min_above"] = m
            if m < 1:
                below.append((k, [int(x) for x in v]))
            if depth == max_ops:
                continue
            ops = [('E', i) for i in range(k)] if k < k_cap else []
            if k >= 4:
                ops += [('C', i) for i in range(k)]
            for op, i in ops:
                k2, v2 = apply(v, k, op, i)
                key = (k2, canon_vec(v2, k2))
                if key not in seen:
                    seen.add(key)
                    nxt.append((k2, v2))
        frontier = nxt
        print(f"  Tiefe {depth}: {len(seen)} Zählvektoren", flush=True)
    return stats, below, len(seen)


def random_runs(n_runs, n_ops, k_cap, seed):
    rng = random.Random(seed)
    lo = float("inf")
    hist_c = {"down": 0, "up": 0, "same": 0}
    checked = 0
    for _ in range(n_runs):
        k, v = 3, np.ones(1, dtype=float)
        for _ in range(n_ops):
            if k >= k_cap or (k > 3 and rng.random() < 0.5):
                before = mu_float(v, k)
                k, v = apply(v, k, 'C', rng.randrange(k))
                after = mu_float(v, k)
                if after < before - 1e-12:
                    hist_c["down"] += 1
                elif after > before + 1e-12:
                    hist_c["up"] += 1
                else:
                    hist_c["same"] += 1
                lo = min(lo, after)
                checked += 1
            else:
                k, v = apply(v, k, 'E', rng.randrange(k))
            s = v.max()
            if s > 1e200:
                v = v / s
    return lo, hist_c, checked


def beam_search(k_cap, width, rounds, seed):
    """Sucht kleines mu > 1. Behält je Runde die Zustände mit kleinstem mu."""
    rng = random.Random(seed)
    beam = [(Fraction(1), 3, np.ones(1, dtype=object))]
    best_above = None
    lowest = Fraction(1)
    for _ in range(rounds):
        cand = {}
        for _, k, v in beam:
            ops = [('E', i) for i in range(k)] if k < k_cap else []
            if k >= 4:
                ops += [('C', i) for i in range(k)]
            for op, i in ops:
                k2, v2 = apply(v, k, op, i)
                g = math.gcd(*[int(x) for x in v2]) or 1
                v2 = v2 // g
                key = (k2, tuple(int(x) for x in v2))
                if key not in cand:
                    cand[key] = (mu_exact(v2, k2), k2, v2)
        vals = list(cand.values())
        for m, k2, v2 in vals:
            lowest = min(lowest, m)
            if m > 1 and (best_above is None or m < best_above[0]):
                best_above = (m, k2)
        rng.shuffle(vals)
        vals.sort(key=lambda x: (x[0] == 1, x[0]))     # mu = 1 ans Ende, sonst aufsteigend
        beam = vals[:width]
    return lowest, best_above


def main():
    t0 = time.time()
    out = {}
    print("Vollständige Aufzählung (Ring <= 8, höchstens 18 Schritte)")
    stats, below, n = exhaustive(18, 8)
    out["exhaustive"] = {
        "max_ops": 18, "k_cap": 8, "vectors": n, "violations": len(below),
        "per_ring": {str(k): {"count": s["count"], "min": str(s["min"]), "equal_1": s["equal"],
                              "smallest_above_1": str(s["min_above"])} for k, s in sorted(stats.items())},
    }
    for k, s in sorted(stats.items()):
        print(f"  Ring {k}: {s['count']:7d} Vektoren, min mu = {s['min']}, davon mu = 1: {s['equal']}, "
              f"kleinstes mu > 1: {s['min_above']}")
    print(f"  Verletzungen: {len(below)}   ({time.time() - t0:.0f} s)")

    print("Lange Zufallsfolgen (Ring <= 9, 300 Schritte)")
    lo, hist, checked = random_runs(3000, 300, 9, 5)
    out["random"] = {"runs": 3000, "ops": 300, "k_cap": 9, "c_steps": checked, "min_mu": lo,
                     "c_step_effect": hist}
    print(f"  {checked} C-Schritte geprüft, kleinstes mu = {lo:.6f}, Wirkung der C-Schritte: {hist}"
          f"   ({time.time() - t0:.0f} s)")

    print("Gezielte Suche (Strahlsuche, Ring <= 8)")
    lowest, best_above = beam_search(8, 400, 40, 3)
    out["beam"] = {"k_cap": 8, "width": 400, "rounds": 40, "lowest_mu": str(lowest),
                   "smallest_above_1": [str(best_above[0]), best_above[1]] if best_above else None}
    print(f"  kleinstes mu = {lowest}, kleinstes mu > 1: {best_above}   ({time.time() - t0:.0f} s)")
    json.dump(out, open("../results/v8_ratio.json", "w"), indent=1)


if __name__ == "__main__":
    main()
