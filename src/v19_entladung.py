"""V19: Entladung mit der Regelmenge R unabhängig an Triangulierungen nachrechnen.

Das Skript rechnet die Entladung auf zwei Wegen und vergleicht sie Eintrag für
Eintrag:

- Global: Jeder Eintrag der Regeldatei wird an jeder gerichteten Kante einer
  Triangulierung direkt geprüft. Die Knoten einer Regel sind über Dreiecke
  festgelegt (Tabellen U und V der Regeldatei).
- Lokal: Für jeden Knoten wird das Cartwheel gebildet. Das unveränderte
  Programm discharge.c bestimmt über v19_harness.c, welche Outlets dort
  erzwungen sind.

Stimmen beide Wege überein, dann rechnet discharge.c genau die Entladung, bei
der jeder passende Eintrag eine Einheit von der Quelle zur Senke verschiebt.
Das gilt dann auch an Kanten, an denen eine Regel und ihr Spiegelbild zugleich
passen (Regeln 187 und 271, Kohärenzbedingung (ii) des Manuskripts).

Triangulierungen: zufällige mit Minimalgrad 5 und gezielt gebaute, die das
Muster eines Eintrags an einer Kante enthalten. Gebaut wird für jeden Eintrag
von R und für die Muster, in denen eine Regel und ihr Spiegelbild zugleich
passen.

Das Skript benutzt keinen Code aus V17 oder V19 des Sub-Agenten.

Speicher: ein Prozess, unter 1 GB.

Aufruf:
    python3 v19_entladung.py [ZUFALL_JE_GROESSE] [VERSUCHE_JE_MUSTER]
"""
import json
import os
import random
import subprocess
import sys
import tempfile
import time
from collections import Counter, deque

import triangulations as TR
from v19_regelform import entries

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RULES = os.path.join(HERE, "discharge", "v19_regeln_ring15")
INF = 12

# Tabellen U und V aus ReadOutlets in discharge.c: Der Knoten mit Index z ist der dritte Knoten
# des Dreiecks über der gerichteten Kante (v_U[z], v_V[z]). Für «invert» sind U und V vertauscht.
U = [0, 0, 0, 1, 0, 3, 2, 1, 4, 3, 8, 3, 0, 0, 5, 6, 15, 0, 7, 14, 19, 2, 1, 1, 1, 3, 16, 20, 3]
V = [0, 0, 1, 0, 2, 0, 1, 3, 2, 5, 2, 9, 4, 12, 0, 1, 1, 13, 3, 0, 0, 6, 7, 22, 23, 17, 1, 0, 25]


def bounds(code):
    """Grenzen wie in DoOutlet: Zehner untere, Einer obere Grenze, 9 steht für 12 und mehr."""
    low, upp = int(code) // 10, int(code) % 10
    if upp == 9:
        upp = INF
    if low == 0:
        low = upp
    return low, upp


def load_rules(path):
    """Einträge der Regeldatei als (Nummer, gespiegelt, Quelle, Senke, [(Index, low, upp)])."""
    out = []
    last = None
    for e in entries(path):
        if e[1] == "invert":
            out.append((e[0], True) + last)
        else:
            cond = [(int(e[2][k]),) + bounds(e[2][k + 1]) for k in range(0, len(e[2]), 2)]
            last = (bounds(e[1][0]), bounds(e[1][1]), cond)
            out.append((e[0], False) + last)
    return out


def fits(g, low, upp):
    return low <= g and (g <= upp or upp == INF)


class Rot:
    """Triangulierung der Sphäre als Rotationssystem. nxt[v][a] ist der Nachbar nach a um v."""

    def __init__(self, nbrs):
        self.nbrs = nbrs
        self.nxt = {v: {a: l[(i + 1) % len(l)] for i, a in enumerate(l)} for v, l in nbrs.items()}
        self.deg = {v: len(l) for v, l in nbrs.items()}

    def check(self):
        """Jedes Tripel (v, a, nxt_v(a)) ist ein Dreieck, und die Euler-Formel gilt."""
        faces = 0
        for v, l in self.nbrs.items():
            assert len(set(l)) == len(l) and v not in l
            for a in l:
                b = self.nxt[v][a]
                assert self.nxt[a][b] == v and self.nxt[b][v] == a
                faces += 1
        n, e = len(self.nbrs), sum(self.deg.values()) // 2
        assert faces % 3 == 0 and n - e + faces // 3 == 2
        return True


def from_triangles(t):
    """Rotationssystem aus einer Triangulierung der eigenen Bibliothek."""
    tris = [tuple(x) for x in t.tris]
    by_edge = {}
    for i, tr in enumerate(tris):
        for a, b in ((tr[0], tr[1]), (tr[1], tr[2]), (tr[0], tr[2])):
            by_edge.setdefault((min(a, b), max(a, b)), []).append(i)
    orient = {0: tris[0]}
    todo = deque([0])
    while todo:
        i = todo.popleft()
        a, b, c = orient[i]
        for x, y in ((a, b), (b, c), (c, a)):
            for j in by_edge[(min(x, y), max(x, y))]:
                if j not in orient:
                    z = [w for w in tris[j] if w not in (x, y)][0]
                    # Das Nachbardreieck durchläuft die gemeinsame Kante in Gegenrichtung.
                    orient[j] = (y, x, z)
                    todo.append(j)
    nxt = {v: {} for v in range(t.n)}
    for a, b, c in orient.values():
        nxt[a][b] = c
        nxt[b][c] = a
        nxt[c][a] = b
    nbrs = {}
    for v in range(t.n):
        start = next(iter(nxt[v]))
        l = [start]
        while nxt[v][l[-1]] != start:
            l.append(nxt[v][l[-1]])
        nbrs[v] = l
    return Rot(nbrs)


def applies(rot, rule, s, t):
    """Prüft einen Eintrag an der gerichteten Kante (s, t) direkt in der Triangulierung."""
    _, inv, b0, b1, cond = rule
    if not fits(rot.deg[s], *b0) or not fits(rot.deg[t], *b1):
        return False
    X, Y = (V, U) if inv else (U, V)
    phi = {0: s, 1: t}
    for z, low, upp in cond:
        w = rot.nxt[phi[X[z]]][phi[Y[z]]]
        phi[z] = w
        if not fits(rot.deg[w], low, upp):
            return False
    return True


def chain_vertices(rot, rule, s, t, mirrored):
    """Knotenmenge des Musters an der Kante (s, t), ohne die Gradbedingungen zu prüfen."""
    X, Y = (V, U) if mirrored else (U, V)
    phi = {0: s, 1: t}
    for z, _, _ in rule[4]:
        phi[z] = rot.nxt[phi[X[z]]][phi[Y[z]]]
    return frozenset(phi.values())


def chain_boxes(rot, rule, s, t, mirrored):
    """Gradintervall je Knoten des Musters an der Kante (s, t)."""
    X, Y = (V, U) if mirrored else (U, V)
    phi = {0: s, 1: t}
    box = {s: rule[2], t: rule[3]}
    for z, low, upp in rule[4]:
        w = rot.nxt[phi[X[z]]][phi[Y[z]]]
        phi[z] = w
        a, b = box.get(w, (5, INF))
        box[w] = (max(a, low), min(b, upp))
    return box


def global_discharge(rot, rules):
    """Je gerichteter Kante die Nummern der passenden Einträge."""
    by_source = {}
    for r in rules:
        for g in range(5, 13):
            if fits(g, *r[2]):
                by_source.setdefault(g, []).append(r)
    out = {}
    for s in rot.nbrs:
        cand = by_source.get(min(rot.deg[s], INF), [])
        for t in rot.nbrs[s]:
            hit = [r[0] for r in cand if applies(rot, r, s, t)]
            if hit:
                out[(s, t)] = hit
    return out


def axle_of(rot, v):
    """Cartwheel von v in der Nummerierung des Programms. Liefert (Text für das Harness, Speichen)."""
    d = rot.deg[v]
    sp = [rot.nbrs[v][0]]
    while len(sp) < d:
        sp.append(rot.nxt[v][sp[-1]])
    pos = {}
    for i in range(1, d + 1):
        s = sp[i - 1]
        pos[i] = s
        # Um die Speiche i folgen auf die Nabe: Speiche i-1, Hut i-1, die Fächer, Hut i, Speiche i+1.
        around = [v]
        while len(around) < rot.deg[s]:
            around.append(rot.nxt[s][around[-1]])
        pos[d + i] = around[-2]
        if 6 <= rot.deg[s] <= 8:
            for j, w in enumerate(around[3:-2]):
                pos[(j + 2) * d + i] = w
    vals = []
    for p in range(1, 5 * d + 1):
        if p not in pos:
            vals += [5, INF]
        else:
            g = rot.deg[pos[p]]
            vals += [9, INF] if g >= 9 else [g, g]
    return f"{d} " + " ".join(map(str, vals)), sp


def compare(rot, rules, harness):
    """Vergleicht je Knoten und Speiche die erzwungenen Outlets mit der globalen Rechnung."""
    glob = global_discharge(rot, rules)
    hubs = [v for v in rot.nbrs if 5 <= rot.deg[v] <= 12 and all(rot.deg[u] >= 5 for u in rot.nbrs[v])]
    texts, spokes = [], []
    for v in hubs:
        txt, sp = axle_of(rot, v)
        texts.append(txt)
        spokes.append(sp)
    p = subprocess.run([harness, RULES], input="\n".join(texts) + "\n", capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    forced = {}
    undecided = 0
    for line in p.stdout.split("\n"):
        tok = line.split()
        if tok and tok[0] == "RES":
            forced[(int(tok[1]), int(tok[2]))] = sorted(int(x) for x in tok[3:])
        elif tok and tok[0] == "PERM":
            undecided += int(tok[2])
    mismatches = []
    charge_diff = 0
    for k, v in enumerate(hubs):
        total_prog, total_glob = 0, 0
        for x, u in enumerate(spokes[k], start=1):
            expect = sorted(glob.get((u, v), []) + [-n for n in glob.get((v, u), [])])
            got = forced[(k, x)]
            total_prog += sum(1 if n > 0 else -1 for n in got)
            total_glob += len(glob.get((u, v), [])) - len(glob.get((v, u), []))
            if expect != got:
                mismatches.append({"hub": v, "degree": rot.deg[v], "spoke": x, "global": expect, "program": got})
        charge_diff += total_prog != total_glob
    # Summe der Endladungen aus der globalen Rechnung, zur Kontrolle der Erhaltung.
    final = {v: 10 * (6 - rot.deg[v]) for v in rot.nbrs}
    for (s, t), hit in glob.items():
        final[s] -= len(hit)
        final[t] += len(hit)
    covered = {e: hit for e, hit in glob.items() if e[0] in hubs and e[1] in hubs}
    return {"hubs": len(hubs), "mismatches": mismatches, "undecided": undecided, "charge_diff": charge_diff,
            "sum": sum(final.values()), "applied": glob, "covered": covered}


class Fail(Exception):
    pass


def plant(chains, rng, layers=3, default=(5, 6, 6, 6, 7)):
    """Baut eine Triangulierung, in der an einer Kante (s, t) alle Ketten passen.

    Eine Kette ist (gespiegelt, Quelle, Senke, Bedingungen). Die Scheibe wächst, indem ein
    Randknoten nach dem anderen seinen Zielgrad erhält. Am Ende schliesst ein Knoten den Rand."""
    nbrs, closed, rng_of, layer = {}, set(), {}, {}

    def new_vertex(l):
        v = len(nbrs)
        nbrs[v] = []
        rng_of[v] = (5, INF)
        layer[v] = l
        return v

    def restrict(v, low, upp):
        a, b = rng_of[v]
        a, b = max(a, low), min(b, upp)
        if a > b:
            raise Fail("Grade unverträglich")
        rng_of[v] = (a, b)

    def nxt(u, a):
        l = nbrs[u]
        i = l.index(a)
        if i + 1 < len(l):
            return l[i + 1]
        return l[0] if u in closed else None

    def complete(v):
        l = nbrs[v]
        low, upp = rng_of[v]
        c = len(l)
        if c > upp and upp != INF:
            raise Fail("Grad zu gross")
        want = rng.choice(default)
        g = max(c, low, min(want, upp))
        if v in closed:
            return
        if not l:
            # Erster Knoten: Rad mit g Nachbarn.
            ws = [new_vertex(1) for _ in range(g)]
            for j, w in enumerate(ws):
                nbrs[w] = [ws[(j + 1) % g], v, ws[j - 1]]
            nbrs[v] = ws
            closed.add(v)
            return
        first, last = l[0], l[-1]
        ws = [new_vertex(layer[v] + 1) for _ in range(g - c)]
        if not ws:
            if first == last or first in nbrs[last]:
                raise Fail("Schliessen nicht möglich")
            nbrs[last].insert(0, first)
            nbrs[first].append(last)
        else:
            for j, w in enumerate(ws):
                before = ws[j + 1] if j + 1 < len(ws) else first
                after = ws[j - 1] if j > 0 else last
                nbrs[w] = [before, v, after]
            nbrs[last].insert(0, ws[0])
            nbrs[first].append(ws[-1])
        nbrs[v] = l + ws
        closed.add(v)

    phis = []
    for inv, b0, b1, cond in chains:
        phis.append({})
    s = new_vertex(0)
    for inv, b0, b1, cond in chains:
        restrict(s, *b0)
    complete(s)
    t = nbrs[s][0]
    for k, (inv, b0, b1, cond) in enumerate(chains):
        restrict(t, *b1)
        phis[k].update({0: s, 1: t})

    def resolve():
        """Legt die Knoten der Ketten fest, soweit die Dreiecke schon existieren."""
        progress = True
        while progress:
            progress = False
            for k, (inv, b0, b1, cond) in enumerate(chains):
                X, Y = (V, U) if inv else (U, V)
                for z, low, upp in cond:
                    if z in phis[k]:
                        continue
                    a, b = phis[k].get(X[z]), phis[k].get(Y[z])
                    if a is None or b is None:
                        continue
                    if b not in nbrs[a]:
                        raise Fail("Kette verlässt die Scheibe")
                    w = nxt(a, b)
                    if w is None:
                        continue
                    phis[k][z] = w
                    restrict(w, low, upp)
                    progress = True

    def pending():
        return any(z not in phis[k] for k, c in enumerate(chains) for z, _, _ in c[3])

    resolve()
    steps = 0
    while True:
        steps += 1
        if steps > 4000 or len(nbrs) > 1500:
            raise Fail("Scheibe wächst zu weit")
        boundary = [v for v in nbrs if v not in closed]
        for v in boundary:
            if rng_of[v][1] != INF and len(nbrs[v]) > rng_of[v][1]:
                raise Fail("Grad zu gross")
        # Knoten, die ihren Höchstgrad erreicht haben, müssen sofort geschlossen werden.
        forced = [v for v in boundary if len(nbrs[v]) == rng_of[v][1]]
        chain_vertices = {w for phi in phis for w in phi.values()}
        todo = [v for v in boundary if v in chain_vertices or layer[v] <= layers]
        if forced:
            complete(forced[0])
        elif pending() or todo:
            if not todo:
                todo = boundary
            # Zuerst die Knoten der Ketten, sonst in der Reihenfolge ihrer Entstehung.
            todo.sort(key=lambda v: (v not in chain_vertices, v))
            complete(todo[0])
        else:
            break
        resolve()
    boundary = [v for v in nbrs if v not in closed]
    if len(boundary) < 3:
        raise Fail("Rand zu kurz")
    cycle = [boundary[0]]
    while True:
        w = nbrs[cycle[-1]][-1]
        if w == cycle[0]:
            break
        if w in cycle or w in closed:
            raise Fail("Rand ist kein Kreis")
        cycle.append(w)
    if len(cycle) != len(boundary):
        raise Fail("Rand ist kein Kreis")
    apex = len(nbrs)
    for v in cycle:
        nbrs[v] = nbrs[v] + [apex]
    nbrs[apex] = cycle
    rot = Rot(nbrs)
    rot.check()
    return rot, s, t


def main():
    per_size = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    tries = int(sys.argv[2]) if len(sys.argv) > 2 else 60
    rules = load_rules(RULES)
    by_no = {r[0]: r for r in rules}
    rng = random.Random(20261224)
    t0 = time.time()
    work = tempfile.mkdtemp()
    harness = os.path.join(work, "harness")
    subprocess.run(["clang", "-std=gnu89", "-O2", "-w", "-o", harness,
                    os.path.join(HERE, "discharge", "v19_harness.c")], check=True)
    stats = {"triangulations": 0, "hubs": 0, "mismatches": 0, "undecided": 0, "charge_diff": 0, "sum_not_120": 0}
    applied, covered = Counter(), Counter()
    double = Counter()
    examples = []

    def run(rot, kind):
        res = compare(rot, rules, harness)
        stats["triangulations"] += 1
        stats["hubs"] += res["hubs"]
        stats["mismatches"] += len(res["mismatches"])
        stats["undecided"] += res["undecided"]
        stats["charge_diff"] += res["charge_diff"]
        stats["sum_not_120"] += res["sum"] != 120
        if res["mismatches"] and len(examples) < 5:
            examples.append({"kind": kind, "first": res["mismatches"][:3]})
        for e, hit in res["applied"].items():
            applied.update(hit)
        for e, hit in res["covered"].items():
            covered.update(hit)
            for a, b in ((187, 188), (271, 272)):
                if a in hit and b in hit:
                    double[a] += 1
        return res

    # Teil 1: zufällige Triangulierungen mit Minimalgrad 5.
    for n in (14, 20, 30, 45, 60, 90, 130, 200, 300):
        for _ in range(per_size):
            run(from_triangles(TR.random_min5(n, rng)), "zufall")
    random_stats = dict(stats)
    print("zufällig:", random_stats, f"{time.time() - t0:.0f} s", flush=True)

    # Teil 2: gebaute Triangulierungen, je Eintrag eine Kante, an der der Eintrag passt.
    planted = {"built": 0, "failed": []}
    targets = [(f"{r[0]}", [(r[1], r[2], r[3], r[4])], [r[0]]) for r in rules]
    # Muster, in denen eine Regel und ihr Spiegelbild an derselben Kante passen.
    for a in sorted({r[0] for r in rules if not r[1]}):
        if a + 1 in by_no and by_no[a + 1][1]:
            ra, rb = by_no[a], by_no[a + 1]
            targets.append((f"{a}+{a + 1}", [(ra[1], ra[2], ra[3], ra[4]), (rb[1], rb[2], rb[3], rb[4])], [a, a + 1]))
    both = {}
    for name, chains, want in targets:
        ok = False
        reason = Counter()
        for _ in range(tries):
            try:
                rot, s, t = plant(chains, rng)
            except Fail as f:
                reason[str(f)] += 1
                continue
            res = run(rot, f"gebaut {name}")
            hit = res["covered"].get((s, t), [])
            if all(w in hit for w in want):
                ok = True
                break
            reason["Kante nicht abgedeckt"] += 1
        if len(want) == 2:
            both[name] = ok
        elif ok:
            planted["built"] += 1
        else:
            planted["failed"].append({"entry": name, "reasons": dict(reason)})
    # Bedingung (ii) der Kohärenz betrifft nur Regeln, deren Graph spiegelsymmetrisch ist. Dann
    # belegen das Muster und sein Spiegelbild an einer Kante dieselben Knoten.
    symmetric_graph, realisations = Counter(), Counter()
    box_equal, box_overlap = Counter(), Counter()
    for r in rules:
        if r[1]:
            continue
        for _ in range(tries):
            if realisations[r[0]] >= 8:
                break
            try:
                rot, s, t = plant([(r[1], r[2], r[3], r[4])], rng)
            except Fail:
                continue
            realisations[r[0]] += 1
            if chain_vertices(rot, r, s, t, False) != chain_vertices(rot, r, s, t, True):
                continue
            symmetric_graph[r[0]] += 1
            a, b = chain_boxes(rot, r, s, t, False), chain_boxes(rot, r, s, t, True)
            box_equal[r[0]] += a == b
            # Ein Muster passt in beiden Orientierungen, wenn sich die Intervalle an jedem Knoten schneiden.
            box_overlap[r[0]] += all(max(a[w][0], b[w][0]) <= min(a[w][1], b[w][1]) for w in a)
    with_invert = {r[0] - 1 for r in rules if r[1]}
    new_numbers = [r[0] for r in rules if r[0] > 87]
    out = {"rules": os.path.relpath(RULES, ROOT), "entries": len(rules), "random": random_stats, "total": stats,
           "planted_single": planted,
           "both_orientations_realised": sorted(k for k, v in both.items() if v),
           "double_application_edges": {str(k): v for k, v in double.items()},
           "rules": len(realisations), "rules_realised": len([n for n in realisations if realisations[n] > 0]),
           "rules_with_mirror_symmetric_graph": sorted(n for n in symmetric_graph if symmetric_graph[n] > 0),
           "of_these_with_invert": sorted(n for n in symmetric_graph if symmetric_graph[n] > 0 and n in with_invert),
           "symmetric_graph_and_equal_bounds": sorted(n for n in box_equal if box_equal[n] > 0),
           "symmetric_graph_and_disjoint_bounds": sorted(n for n in symmetric_graph
                                                         if symmetric_graph[n] > 0 and box_overlap[n] == 0),
           "coherence_ii_violations": sorted(n for n in symmetric_graph
                                             if box_overlap[n] > box_equal[n]),
           "entries_applied_at_covered_edges": len([n for n in by_no if covered[n] > 0]),
           "new_entries_applied_at_covered_edges": len([n for n in new_numbers if covered[n] > 0]),
           "new_entries": len(new_numbers),
           "entries_never_covered": sorted(n for n in by_no if covered[n] == 0),
           "mismatch_examples": examples, "seconds": round(time.time() - t0, 1)}
    json.dump(out, open(os.path.join(ROOT, "results", "v19_entladung.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ("random",)}, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
