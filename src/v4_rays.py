"""V4, Punkt 6: Facetten und Extremstrahlen des Kempe-Kegels (B) mit exakter Arithmetik.

pycddlib liess sich nicht installieren (cddlib und gmp fehlen auf dem System).
Das Skript enthält deshalb eine eigene Double-Description-Routine über ganze
Zahlen. Sie nutzt, dass das Kempe-System nach Wörtern zerfällt:

1. Zu jeder Laufzahl 2m gibt es einen lokalen Kegel K_m, erzeugt von den Spalten
   der 0/1-Matrix M_m (Zeilen: Färbungen eines Wortes, Spalten: Bahnen je
   Kettenstruktur). Seine Gleichungen und Facetten werden einmal berechnet.
2. Der Kegel (B) im Raum der Typen ist der Schnitt der Urbilder aller lokalen
   Kegel. Aus den Gleichungen entsteht ein Unterraum, aus den Facetten ein
   Ungleichungssystem. Double Description liefert die Extremstrahlen.

Aufruf: python3 v4_rays.py [k_max]   (Standard 6; für k = 7 ist die Routine zu langsam)
        python3 v4_rays.py probe 7 150   (Stand nach 150 Sekunden für Ring 7)
Ausgabe: results/v4_rays.json, results/v4_rays_k7_probe.json
"""
import itertools
import json
import sys
import time
from fractions import Fraction
from functools import lru_cache
from math import gcd

import numpy as np

from ringlib import blocks_of, canon, dihedral_perms, n_types, nc_with_kreweras, ring_types, type_index
from v4_cone import cone_max, in_nc_space, nc_basis

# ---------------------------------------------------------------------------
# Exakte lineare Algebra
# ---------------------------------------------------------------------------


def primitive(v):
    g = 0
    for x in v:
        g = gcd(g, x)
    return tuple(x // g for x in v) if g > 1 else tuple(v)


def to_int(vec):
    """Bruchvektor -> primitiver ganzzahliger Vektor gleicher Richtung."""
    den = 1
    for x in vec:
        den = den * x.denominator // gcd(den, x.denominator)
    return primitive([int(x * den) for x in vec])


def rref(rows, ncols):
    A = [[Fraction(x) for x in r] for r in rows]
    piv = []
    r = 0
    for c in range(ncols):
        pr = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        inv = 1 / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A[:r], piv


def nullspace(rows, ncols):
    """Ganzzahlige Basis von {x : rows x = 0}."""
    if not rows:
        return [tuple(int(i == j) for j in range(ncols)) for i in range(ncols)]
    R, piv = rref(rows, ncols)
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        v = [Fraction(0)] * ncols
        v[f] = Fraction(1)
        for i, p in enumerate(piv):
            v[p] = -R[i][f]
        basis.append(to_int(v))
    return basis


def rank(rows, ncols):
    return len(rref(rows, ncols)[1]) if rows else 0


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


# ---------------------------------------------------------------------------
# Double Description
# ---------------------------------------------------------------------------

def extreme_rays(ineqs, d, log=None):
    """Extremstrahlen des Kegels {y in Z^d : a.y >= 0 für alle a in ineqs}.

    Voraussetzung: Die Ungleichungen haben Rang d (der Kegel ist spitz).
    Rückgabe: Liste primitiver ganzzahliger Vektoren."""
    ineqs = list(dict.fromkeys(primitive(a) for a in ineqs if any(a)))
    # d linear unabhängige Ungleichungen als Startsimplex
    start = []
    cur = []
    for i, a in enumerate(ineqs):
        if rank(cur + [a], d) > len(cur):
            cur.append(a)
            start.append(i)
        if len(cur) == d:
            break
    assert len(cur) == d, "Kegel ist nicht spitz"
    # Strahl i erfüllt a_j . r_i = 0 für j != i und > 0 für j = i.
    rays = []
    for i in range(d):
        others = [cur[j] for j in range(d) if j != i]
        (v,) = nullspace(others, d)
        if dot(cur[i], v) < 0:
            v = tuple(-x for x in v)
        rays.append(v)
    order = start + [i for i in range(len(ineqs)) if i not in start]
    bit = {idx: 1 << n for n, idx in enumerate(order)}
    zsets = []
    for i in range(d):
        z = 0
        for j in range(d):
            if j != i:
                z |= bit[start[j]]
        zsets.append(z)
    for step, idx in enumerate(order[d:]):
        a = ineqs[idx]
        vals = [dot(a, r) for r in rays]
        pos = [i for i, v in enumerate(vals) if v > 0]
        neg = [i for i, v in enumerate(vals) if v < 0]
        zero = [i for i, v in enumerate(vals) if v == 0]
        if not neg:
            for i in zero:
                zsets[i] |= bit[idx]
            continue
        new_rays, new_z = [], []
        for p in pos:
            zp = zsets[p]
            for q in neg:
                zpq = zp & zsets[q]
                if zpq.bit_count() < d - 2:
                    continue
                adjacent = True
                for r in range(len(rays)):
                    if r != p and r != q and zpq & ~zsets[r] == 0:
                        adjacent = False
                        break
                if adjacent:
                    vp, vq = vals[p], -vals[q]
                    new_rays.append(primitive([vp * y + vq * x for x, y in zip(rays[p], rays[q])]))
                    new_z.append(zpq | bit[idx])
        keep = pos + zero
        rays = [rays[i] for i in keep] + new_rays
        zsets = [zsets[i] | (bit[idx] if vals[i] == 0 else 0) for i in keep] + new_z
        if log and (step % 20 == 0):
            log(f"      Ungleichung {step + d + 1}/{len(ineqs)}: {len(rays)} Strahlen")
    return rays


# ---------------------------------------------------------------------------
# Lokale Kegel K_m
# ---------------------------------------------------------------------------

@lru_cache(None)
def local_cone(m):
    """Gleichungen und Facetten des lokalen Kegels K_m.

    Koordinaten: die 4^(m-1) Bitmuster (0, 0, rest) in Produktreihenfolge.
    Erzeuger: je Kettenstruktur und Bahn der 0/1-Vektor der Bitmuster in der Bahn."""
    pats = [(0, 0) + rest for rest in itertools.product((0, 1), repeat=2 * m - 2)]
    cols = {}
    for si, (p, kr) in enumerate(nc_with_kreweras(m)):
        blocks = blocks_of(p, kr)
        for r, bits in enumerate(pats):
            bb = list(bits)
            for blk in blocks:
                if bb[blk[0]]:
                    for x in blk:
                        bb[x] ^= 1
            cols.setdefault((si, tuple(bb)), set()).add(r)
    N = len(pats)
    gens = [tuple(int(r in s) for r in range(N)) for s in cols.values()]
    eqs = nullspace(gens, N)                      # Funktionale, die auf allen Erzeugern verschwinden
    span = nullspace(eqs, N)                      # Basis der linearen Hülle der Erzeuger
    dspan = len(span)
    # Facetten: Extremstrahlen des Dualkegels, eingeschränkt auf die Hülle.
    # Ein Funktional a = sum c_i span_i ist zulässig, wenn a.g >= 0 für alle Erzeuger g.
    ineqs = [tuple(dot(s, g) for s in span) for g in gens]
    rays = extreme_rays(ineqs, dspan)
    facets = [primitive([sum(c * s[j] for c, s in zip(ray, span)) for j in range(N)]) for ray in rays]
    return {"patterns": pats, "generators": gens, "equalities": eqs, "facets": facets, "dim": dspan}


# ---------------------------------------------------------------------------
# Globaler Kegel
# ---------------------------------------------------------------------------

def global_system(k):
    """Gleichungen und Ungleichungen des Kegels (B) im Raum der Typen."""
    idx = type_index(k)
    T = n_types(k)
    eqs, ineqs = set(), set()
    for t in range(T):
        ineqs.add(tuple(int(i == t) for i in range(T)))
    for word in itertools.product((0, 1), repeat=k):
        if word[0] != 0 or len(set(word)) == 1:
            continue
        s = next(j for j in range(k) if word[j] != word[j - 1])
        runs = []
        cur = [s]
        for dd in range(1, k):
            j = (s + dd) % k
            if word[j] == word[cur[-1]]:
                cur.append(j)
            else:
                runs.append(cur)
                cur = [j]
        runs.append(cur)
        m = len(runs) // 2
        loc = local_cone(m)
        row_type = []
        for bits in loc["patterns"]:
            c = [None] * k
            for r, run in enumerate(runs):
                base = 2 * word[run[0]]
                for a, j in enumerate(run):
                    c[j] = base + ((bits[r] + a) & 1)
            row_type.append(idx[canon(c)])

        def lift(f):
            v = [0] * T
            for coef, t in zip(f, row_type):
                v[t] += coef
            return v

        for f in loc["equalities"]:
            v = lift(f)
            if any(v):
                v = primitive(v)
                eqs.add(max(v, tuple(-x for x in v)))
        for f in loc["facets"]:
            v = lift(f)
            if any(v):
                ineqs.add(primitive(v))
    return sorted(eqs), sorted(ineqs)


def cone_rays(k, log=print):
    T = n_types(k)
    eqs, ineqs = global_system(k)
    basis = nullspace(eqs, T)                    # Basis des Unterraums, in dem (B) liegt
    d = len(basis)
    in_nc = all(in_nc_space(k, b) for b in basis)
    reduced = []
    for a in ineqs:
        v = tuple(dot(a, b) for b in basis)
        if any(v):
            reduced.append(primitive(v))
    reduced = list(dict.fromkeys(reduced))
    log(f"   k = {k}: {len(eqs)} Gleichungen (Rang {T - d}), Unterraum der Dimension {d}, "
        f"{len(reduced)} verschiedene Ungleichungen")
    rays_y = extreme_rays(reduced, d, log=log)
    rays = [primitive([sum(y * b[j] for y, b in zip(ry, basis)) for j in range(T)]) for ry in rays_y]
    # Facetten: Ungleichungen, die auf mindestens d-1 linear unabhängigen Strahlen scharf sind.
    # Eine Facette heisst Koordinatenfacette, wenn sie auf dem Unterraum mit n_t >= 0 für
    # einen Typ t übereinstimmt.
    coord = {primitive([b[t] for b in basis]) for t in range(T) if any(b[t] for b in basis)}
    facets = []
    for a in reduced:
        tight = [ry for ry in rays_y if dot(a, ry) == 0]
        if len(tight) >= d - 1 and rank(tight, d) == d - 1:
            facets.append(a)
    n_coord = sum(1 for a in facets if a in coord)
    return {"k": k, "dim": d, "subspace_in_nc": in_nc, "equalities": len(eqs),
            "inequalities": len(reduced), "facets": len(facets), "facets_coordinate": n_coord,
            "rays": rays, "ineqs_T": ineqs, "basis": basis}


def orbits(k, rays):
    """Bahnen der Strahlen unter der Diedergruppe."""
    perms = [p for _, _, p in dihedral_perms(k)]
    seen = set()
    reps = []
    for r in rays:
        if r in seen:
            continue
        orb = set()
        for p in perms:
            img = [0] * len(r)
            for t, x in enumerate(r):
                img[p[t]] = x
            orb.add(tuple(img))
        seen |= orb
        reps.append((r, len(orb)))
    return reps


def verify(k, rays, rng, samples=40):
    """Gegenproben über das LP: Jeder Strahl ist zulässig in (B), und jede LP-Ecke ist ein Strahl."""
    T = n_types(k)
    ok_feasible = 0
    for r in rays:
        x = np.array(r, dtype=float)
        x /= x.sum()
        _, _, status = cone_max(k, False, fixed=x)
        ok_feasible += status == 0
    rayset = {r for r in rays}
    hit = 0
    for _ in range(samples):
        val, sol, status = cone_max(k, False, objective=rng.normal(size=T), method="highs-ds")
        if sol is None or sol.sum() < 0.5:
            hit += 1
            continue
        fr = [Fraction(float(v)).limit_denominator(100000) for v in sol]
        hit += to_int(fr) in rayset
    return int(ok_feasible), int(hit)


def probe(k, seconds):
    """Lässt die Strahlenberechnung für Ring k eine feste Zeit laufen und hält den Stand fest."""
    import signal

    state = {"last": None, "eqs": None}
    t0 = time.time()

    def log(msg):
        state["last"] = msg.strip()
        if state["eqs"] is None:
            state["eqs"] = msg.strip()
        print(msg, f"[{time.time() - t0:.0f}s]", flush=True)

    def handler(signum, frame):
        raise TimeoutError

    signal.signal(signal.SIGALRM, handler)
    signal.alarm(int(seconds))
    try:
        res = cone_rays(k, log=log)
        out = {"k": k, "finished": True, "rays": len(res["rays"]), "seconds": round(time.time() - t0, 1)}
    except TimeoutError:
        out = {"k": k, "finished": False, "time_limit": seconds, "system": state["eqs"],
               "last_progress": state["last"]}
    signal.alarm(0)
    with open(f"../results/v4_rays_k{k}_probe.json", "w") as f:
        json.dump(out, f, indent=1)
    print(out)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "probe":
        probe(int(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 150)
        sys.exit(0)
    k_max = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    rng = np.random.default_rng(20261224)
    out = {"local": {}, "cones": []}
    for m in (1, 2, 3):
        loc = local_cone(m)
        out["local"][str(m)] = {"coordinates": len(loc["patterns"]), "generators": len(loc["generators"]),
                                "dim": loc["dim"], "equalities": len(loc["equalities"]),
                                "facets": len(loc["facets"])}
        print(f"lokaler Kegel K_{m}: {len(loc['patterns'])} Koordinaten, {len(loc['generators'])} Erzeuger, "
              f"Dimension {loc['dim']}, {len(loc['equalities'])} Gleichungen, {len(loc['facets'])} Facetten")
    for k in range(4, k_max + 1):
        t0 = time.time()
        res = cone_rays(k)
        rays = res["rays"]
        types = ring_types(k)
        reps = orbits(k, rays)
        feas, hit = verify(k, rays, rng)
        supports = {tuple(i for i, x in enumerate(r) if x) for r in rays}
        minimal = [s for s in supports if not any(set(o) < set(s) for o in supports)]
        print(f"k = {k}: Dimension {res['dim']} (im NC-Raum: {res['subspace_in_nc']}), "
              f"{res['facets']} Facetten (davon {res['facets_coordinate']} der Form n_t >= 0), "
              f"{len(rays)} Extremstrahlen in {len(reps)} Diederbahnen, "
              f"{len(supports)} verschiedene Träger, davon {len(minimal)} inklusionsminimal. "
              f"LP-Gegenprobe: {feas}/{len(rays)} zulässig, {hit}/40 LP-Ecken sind Strahlen "
              f"({time.time() - t0:.0f}s)", flush=True)
        out["cones"].append({
            "k": k, "dim": res["dim"], "subspace_in_nc": res["subspace_in_nc"],
            "equalities": res["equalities"], "inequalities": res["inequalities"],
            "facets": res["facets"], "facets_coordinate": res["facets_coordinate"],
            "rays": len(rays), "orbits": len(reps),
            "distinct_supports": len(supports), "minimal_supports": len(minimal),
            "lp_feasible": feas, "lp_vertices_hit": hit,
            "orbit_representatives": [
                {"orbit_size": n, "support_size": sum(1 for x in r if x),
                 "values": {"".join(map(str, types[i])): x for i, x in enumerate(r) if x}}
                for r, n in reps],
            "ray_list": [list(r) for r in rays],
        })
    with open("../results/v4_rays.json", "w") as f:
        json.dump(out, f)
    print("geschrieben: results/v4_rays.json")
