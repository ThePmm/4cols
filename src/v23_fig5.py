"""V23: Konfigurationen aus Fig. 5 von Robertson, Sanders, Seymour und Thomas.

Die sechs Konfigurationen heissen dort «block-count reducible» und liessen sich
mit keinem anderen Verfahren reduzieren. Das Skript prüft, ob eine von ihnen
kegel-(B)-reduzibel, aber nicht D-reduzierbar ist. Eine solche Konfiguration ist
ein echtes Gegenbeispiel zur Folgerung «Zertifikat, also D-reduzierbar».

Je Konfiguration:
1. Freie Vervollständigung aus der Zeichnung, auch mit Schnittknoten.
2. Grösste konsistente Restmenge mit `fastred`. Sie wird mit dem Ringsystem aus
   `beweis/zaehlen_lp.py` nachgeprüft.
3. LP auf den Bahnen innerhalb der Restmenge: Gibt es dort ein Kegel-Element?

Quelle: The Four-Colour Theorem, J. Combin. Theory Ser. B 70 (1997), Seite 24.
Aufrufe aus `src`:
    python3 v23_fig5.py               die sechs Konfigurationen aus Fig. 5
    python3 v23_fig5.py menge         kann eine echte Konfiguration die
                                      16-Typen-Menge aus V4 offen lassen?
    python3 v23_fig5.py liste 26000   nicht D-reduzierbare Konfigurationen der
                                      633er-Liste mit Restmenge bis 26000 Typen
Ausgabe: results/v23_fig5.json, results/v23_fig5.conf (Format wie U_2822) und
results/v23_fig5_liste.json. Höchstens 6 Prozesse. Laufzeiten: 30 s für Fig. 5,
4 Minuten für die Liste bis 26000 und 30 s bis 14000.
"""
import json
import math
import multiprocessing as mp
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent.parent
sys.path.append(str(ROOT / "beweis"))
import fastred  # noqa: E402
import zaehlen_lp as Z  # noqa: E402
from ringlib import ring_types  # noqa: E402

# Knoten: Name -> (x, y, Grad). Punkt 5, ohne Zeichen 6, Kreis 7, Quadrat 8,
# Dreieck 9 (Fig. 1 der Arbeit). Koordinaten nur für die Drehrichtung.
RAUTE = {"a": (-2, 0, 5), "b": (-1, 1, 5), "c": (-1, -1, 5)}
RAUTE_T = ["acb", "bcx"]
FIG5 = [
    ({**RAUTE, "x": (0, 0, 6), "u": (1, 1, 7), "w": (1, -1, 6), "v": (2, 0, 6), "t": (2, 2, 5)},
     RAUTE_T + ["xwu", "uwv", "uvt"]),
    ({"a": (-2, 0, 5), "b": (-1, 1, 6), "c": (-1, -1, 6), "x": (0, 0, 6),
      "d": (1, 1, 6), "e": (1, -1, 6), "f": (2, 0, 5)},
     RAUTE_T + ["xed", "def"]),
    ({"p": (0, 1, 5), "q": (2, 1, 7), "r": (4, 1, 5), "s": (1, 0, 6), "t": (3, 0, 7), "u": (5, 0, 5)},
     ["psq", "qst", "qtr", "rtu"]),
    ({**RAUTE, "x": (0, 0, 7), "t": (1, 1, 5), "m": (1, -.5, 7), "l": (0, -1.5, 6), "z": (1, -2.5, 5)},
     RAUTE_T + ["xmt", "xlm", "lzm"]),
    ({**RAUTE, "x": (0, 0, 8), "t": (0, 2, 5), "r": (1, 1, 6), "s": (1, -1, 6), "z": (0, -2, 5)},
     RAUTE_T + ["xrt", "xsr", "xzs"]),
    ({**RAUTE, "x": (0, 0, 9), "t": (0, 2, 5), "u": (1, 1.8, 5), "r": (1.5, 0, 6),
      "v": (1, -1.8, 5), "z": (0, -2, 5)},
     RAUTE_T + ["xut", "xru", "xvr", "xzv"]),
]


def completion(nodes, tris):
    """Freie Vervollständigung. Rückgabe: (Ringliste, Dreiecke).

    An jeder Ecke des Randlaufs liegen Ringnachbarn: Grad minus Kerngrad bei
    einem gewöhnlichen Randknoten, je einer in den zwei Lücken eines
    Schnittknotens. Benachbarte Ecken teilen sich den Ringknoten ihrer Kante."""
    pos = {v: complex(x, y) for v, (x, y, _) in nodes.items()}
    out = []
    for a, b, c in tris:
        area = ((pos[b] - pos[a]).conjugate() * (pos[c] - pos[a])).imag
        assert abs(area) > 1e-9
        out.append((a, b, c) if area > 0 else (a, c, b))
    arcs = {(t[i], t[(i + 1) % 3]) for t in out for i in range(3)}
    border = {e for e in arcs if e[::-1] not in arcs}
    nb = {v: {b for a, b in arcs if a == v} | {a for a, b in arcs if b == v} for v in nodes}
    start = min(border)
    walk, (u, v) = [], start
    while True:
        # Nächste Randkante: von v->u aus gegen den Uhrzeigersinn durch die Aussenfläche.
        ref = pos[u] - pos[v]
        w = min((w for w in nb[v] if (v, w) in border),
                key=lambda w: (np.angle((pos[w] - pos[v]) / ref) % (2 * math.pi)) or 2 * math.pi)
        walk.append(v)
        u, v = v, w
        if (u, v) == start:
            break
    assert len(walk) == len(border)
    extra = []
    for v in walk:
        free = nodes[v][2] - len(nb[v])
        if walk.count(v) == 1:
            extra.append(free)
        else:
            assert walk.count(v) == 2 and free == 2, v
            extra.append(1)
    assert min(extra) >= 1
    k = sum(e - 1 for e in extra)
    p = 0                               # Ringknoten der Kante vor der ersten Ecke
    for j, v in enumerate(walk):
        for _ in range(extra[j] - 1):
            out.append((v, p % k, (p + 1) % k))
            p += 1
        out.append((v, walk[(j + 1) % len(walk)], p % k))
    assert p == k
    for v in nodes:                     # Probe: jeder Kernknoten hat den Sollgrad
        assert len({x for t in out if v in t for x in t} - {v}) == nodes[v][2], v
    return list(range(k)), out


def patch(number, ring, tris):
    """Nachbarlisten wie im Listenformat: Ring 1..k, Umlauf je Knoten."""
    names = ring + sorted({x for t in tris for x in t if isinstance(x, str)})
    num = {v: i + 1 for i, v in enumerate(names)}
    k = len(ring)
    link = {v: {} for v in names}
    for t in tris:
        for i in range(3):
            v, a, b = t[i], t[(i + 1) % 3], t[(i + 2) % 3]
            link[v].setdefault(a, set()).add(b)
            link[v].setdefault(b, set()).add(a)
    adj = {}
    for v in names:
        first = (v + 1) % k if isinstance(v, int) else min(link[v], key=str)
        lst, prev, cur = [first], None, first
        while True:
            step = [w for w in link[v][cur] if w != prev]
            if not step or (step[0] == first and prev is not None):
                break
            prev, cur = cur, step[0]
            lst.append(cur)
        assert len(lst) == len(link[v]), v
        adj[num[v]] = tuple(num[w] for w in lst)
    return SimpleNamespace(number=number, ring=k, adj=adj, extensions=0)


def type_map(k, ring):
    """Typnummern von `ringlib.ring_types` nach den Nummern des Zählers."""
    return np.array([ring.ids[Z.trits([t[i] ^ t[(i + 1) % k] for i in range(k)])]
                     for t in ring_types(k)])


def pure_orbits(ring, inside):
    """Bahnen, die ganz in der Menge `inside` liegen, als Listen von Spalten."""
    out = []
    for block in ring.blocks:
        w = ring.width[block[0]]
        flat = np.array(ring.flat[block[0]]).reshape(-1, w)
        index = np.array(block[1])
        cols = np.array(ring.columns(block))
        out.extend(cols[flat[inside[index][flat].all(axis=1)]])
    return out


def cone_element(ring, inside, orbits):
    """Maximale Summe n eines Kegel-Elements mit Träger in `inside`, Summe <= 1."""
    types = np.flatnonzero(inside)
    if not len(orbits):
        return 0.0, None
    col = {int(t): len(orbits) + i for i, t in enumerate(types)}
    r, c, v, row = [], [], [], {}
    for j, orb in enumerate(orbits):
        for q in orb:
            r.append(row.setdefault(int(q), len(row))); c.append(j); v.append(1.0)
    for t in types:
        full = ring.k % 2 == 0 and t == 0   # konstanter Typ: voller Träger zählt doppelt
        for s in range(1 if full else 3):
            r.append(row.setdefault(3 * int(t) + s, len(row)))
            c.append(col[int(t)]); v.append(-2.0 if full else -1.0)
    m = len(orbits) + len(types)
    A = coo_matrix((v, (r, c)), shape=(len(row), m)).tocsr()
    obj = np.zeros(m); obj[len(orbits):] = -1
    res = linprog(obj, A_eq=A, b_eq=np.zeros(len(row)), A_ub=coo_matrix(-obj[None, :]).tocsr(),
                  b_ub=[1.0], bounds=(0, None), method="highs-ipm", options=dict(time_limit=300))
    if res.status != 0:
        return None, res.message
    return -res.fun, res.x


def check_fig5(i):
    nodes, tris = FIG5[i - 1]
    begin = time.monotonic()
    ringlist, disk = completion(nodes, tris)
    num = {v: j for j, v in enumerate(ringlist + sorted(nodes))}
    k = len(ringlist)
    r = fastred.check_disk(ringlist, [tuple(num[x] for x in t) for t in disk],
                           want_rest=True, want_phi=True)
    ring = Z.Ring(k)
    rest = np.zeros(ring.types, bool)
    rest[type_map(k, ring)[r["rest_mask"]]] = True
    P = patch(i, ringlist, disk)
    P.extensions = r["phi"]
    count, total = Z.counts(P, ring)        # prüft auch die Zahl der guten Typen
    assert not (rest & (np.array(count) > 0)).any()
    orbits = pure_orbits(ring, rest)
    covered = np.zeros(3 * ring.types, bool)
    for orb in orbits:
        covered[orb] = True
    need = [3 * t + s for t in np.flatnonzero(rest)
            for s in range(1 if (k % 2 == 0 and t == 0) else 3)]
    value, _ = cone_element(ring, rest, orbits)
    row = dict(nr=i, grade="-".join(str(nodes[v][2]) for v in sorted(nodes)), ring=k,
               typen=ring.types, fortsetzbar=r["phi"], faerbungen=total,
               rest=int(rest.sum()), d_reduzierbar=r["d_reducible"],
               rest_konsistent_nachgeprueft=bool(covered[need].all()),
               bahnen_im_rest=len(orbits), max_summe_kegel=value,
               sekunden=round(time.monotonic() - begin, 1))
    body = [f"{v} {len(nb)} " + " ".join(map(str, nb)) for v, nb in P.adj.items()]
    # Das vierte Kopffeld ist wie bei RSST die Grösse der Restmenge.
    return row, "\n".join([str(i), f"{len(P.adj)} {k} {r['phi']} {row['rest']}", "0", *body,
                           " ".join(["1024"] * len(P.adj))])


def fig5():
    with mp.get_context("fork").Pool(6) as pool:
        res = pool.map(check_fig5, range(1, len(FIG5) + 1), chunksize=1)
    for row, _ in res:
        print(row)
    (ROOT / "results" / "v23_fig5.conf").write_text("\n\n".join(c for _, c in res) + "\n")
    (ROOT / "results" / "v23_fig5.json").write_text(
        json.dumps([r for r, _ in res], ensure_ascii=False, indent=1) + "\n")


MENGE = """010121 010123 010212 010213 010231 012012 012021 012023
           012101 012102 012121 012123 012301 012302 012303 012323""".split()


def menge():
    """Grösster Träger eines echten Zählvektors, der auf der 16-Typen-Menge null ist.

    Der Zählvektor einer Konfiguration liegt selbst in (B). Lässt sie die Menge
    offen, liegt ihr Träger in diesem grössten Träger U. Enthält schon das
    Komplement von U ein Kegel-Element, so ist sie nicht kegel-(B)-reduzibel."""
    from v4_cone import lp_reducible, max_support
    names = ["".join(map(str, t)) for t in ring_types(6)]
    S = np.array([n in MENGE for n in names])
    U = max_support(6, False, S)
    U = np.asarray(U[0] if isinstance(U, tuple) else U)
    U = U if U.dtype == bool else (U > 1e-7 if U.shape == S.shape else np.isin(np.arange(len(S)), U))
    print(f"Menge: {S.sum()} Typen, Kegel-Element darin: {lp_reducible(6, False, ~S)[1]:.3f}")
    print(f"höchstens fortsetzbar: {U.sum()} der übrigen {(~S).sum()} Typen, "
          f"offen mindestens {(~U).sum()} von {len(S)}")
    print(f"Kegel-Element in den offenen Typen: {lp_reducible(6, False, U)[1]:.3f}")


_CACHE = {}


def check_listed(conf):
    name, ringlist, tris, _, rest = conf
    k = len(ringlist)
    if k not in _CACHE:
        ring = Z.Ring(k)
        _CACHE[k] = ring, type_map(k, ring)
    ring, tmap = _CACHE[k]
    r = fastred.check_disk(ringlist, tris, want_rest=True)
    assert r["rest"] == rest, name
    inside = np.zeros(ring.types, bool)
    inside[tmap[r["rest_mask"]]] = True
    value, _ = cone_element(ring, inside, pure_orbits(ring, inside))
    return dict(name=name, ring=k, rest=rest, max_summe_kegel=value)


def liste(limit):
    from fastred_test import DATA, read_conf
    confs = [c for c in read_conf(DATA / "rsst_633.conf") if c[4] > 0]
    todo = sorted((c for c in confs if c[4] <= limit), key=lambda c: (-c[4], len(c[1])))
    with mp.get_context("fork").Pool(6) as pool:
        res = pool.map(check_listed, todo, chunksize=1)
    value = [r["max_summe_kegel"] for r in res]
    out = dict(nicht_d_reduzierbar=len(confs), grenze_restmenge=limit, geprueft=len(res),
               mit_kegel_element=sum(v is not None and v > .999 for v in value),
               ohne_kegel_element=sum(v is not None and v < .001 for v in value),
               offen=sum(v is None for v in value))
    print(out)
    out["konfigurationen"] = res
    (ROOT / "results" / "v23_fig5_liste.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=1) + "\n")


if __name__ == "__main__":
    if sys.argv[1:2] == ["menge"]:
        menge()
    elif sys.argv[1:2] == ["liste"]:
        liste(int(sys.argv[2]))
    else:
        fig5()
