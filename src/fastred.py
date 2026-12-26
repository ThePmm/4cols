"""Python-Anbindung des schnellen Prüfers für D-Reduzierbarkeit.

Die Rechnung läuft in der C-Bibliothek libfastred (.dylib oder .so), geladen über
ctypes. Fehlt die Bibliothek oder ist sie älter als die Quelle, übersetzt der
erste Import sie mit `make`. Begriffe und Referenz: ringlib.py.

    fastred.check(ops)                 Schälfolge wie in ringlib.run_ops
    fastred.check_disk(ring, tris)     Ringliste und Dreiecksliste
    fastred.check_config(core, gamma)  freie Vervollständigung aus configs.py

Das Paketverzeichnis `fastred/` enthält kein `__init__.py`. Der Import
`import fastred` findet deshalb dieses Modul und nicht das Verzeichnis.
"""
from __future__ import annotations

import ctypes
import subprocess
import sys
import threading
from pathlib import Path

import numpy as np

_DIR = Path(__file__).resolve().parent / "fastred"
_LIB = _DIR / ("libfastred.dylib" if sys.platform == "darwin" else "libfastred.so")
_ERRORS = {-1: "ungültige Schälfolge oder Ringgrösse", -2: "zu wenig Speicher",
           -3: "interne Konsistenzprüfung fehlgeschlagen"}


class _Result(ctypes.Structure):
    _fields_ = [(n, ctypes.c_int64) for n in
                ("k", "types", "phi", "rest", "peak_ring", "peak_states", "words_processed")]
    _fields_ += [("seconds_phi", ctypes.c_double), ("seconds_kempe", ctypes.c_double)]


def _load():
    newest = max((_DIR / name).stat().st_mtime_ns for name in ("fastred.c", "Makefile"))
    if not _LIB.exists() or _LIB.stat().st_mtime_ns < newest:
        subprocess.run(["make", "-s", "-C", str(_DIR), _LIB.name], check=True)
    lib = ctypes.CDLL(str(_LIB))
    lib.fr_ntypes.restype = ctypes.c_int64
    lib.fr_check.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_int, ctypes.c_int,
                             ctypes.c_int, ctypes.POINTER(_Result), ctypes.c_void_p,
                             ctypes.c_void_p]
    lib.fr_closure.argtypes = [ctypes.c_int, ctypes.c_void_p]
    return lib


_lib = _load()
_lock = threading.Lock()
_ready = set()

K_MAX = _lib.fr_kmax()      # Grenze für Endring und Zwischenringe


def _raise(code):
    if code == -2:
        raise MemoryError(_ERRORS[code])
    raise (ValueError if code == -1 else RuntimeError)(_ERRORS[code])


def prepare(*ks):
    """Baut die Tabellen für die Ringgrössen ks.

    `check` ruft die Funktion bei Bedarf selbst auf. Ein Aufruf im Elternprozess
    vor dem fork spart den Aufbau in jedem Kindprozess und teilt den Speicher."""
    for k in ks:
        if k in _ready:
            continue
        with _lock:         # fr_prepare schreibt globale Tabellen
            code = _lib.fr_prepare(k)
        if code:
            _raise(code)
        _ready.add(k)


def n_types(k):
    """Anzahl der Ringtypen, ohne die Typen aufzuzählen."""
    n = _lib.fr_ntypes(k)
    if n < 0:
        raise ValueError(f"Ringgrösse {k} ausserhalb von 3..{K_MAX}")
    return n


def check(ops, want_rest=False, want_phi=False, _flip=1, _rot=0):
    """Prüft die Scheibe zu einer Schälfolge auf D-Reduzierbarkeit.

    Rückgabe: dict mit k, types, phi, d_reducible, rest, seconds (aufgeteilt in
    seconds_phi und seconds_kempe), peak_ring (längster Zwischenring) und
    peak_states (grösste Zustandsmenge). Der Aufbau der Tabellen zählt nicht zu
    seconds. Mit want_rest und want_phi kommen die Mengen als bool-Arrays
    rest_mask und phi_mask dazu, in der Reihenfolge von ringlib.ring_types."""
    ops = [(op, int(i)) for op, i in ops]
    k = 3
    for op, i in ops:
        if op not in ("E", "C") or not 0 <= i < k or (op == "C" and k < 4):
            raise ValueError(f"ungültiger Schritt {(op, i)} bei Ring {k}")
        k += 1 if op == "E" else -1
        if k > K_MAX:
            raise ValueError(f"Zwischenring länger als {K_MAX}")
    prepare(k)
    res = _Result()
    masks = [np.zeros(n_types(k), dtype=np.uint8) if w else None for w in (want_phi, want_rest)]
    code = _lib.fr_check("".join(op for op, _ in ops).encode(), bytes(i for _, i in ops),
                         len(ops), _flip, _rot, ctypes.byref(res),
                         *(None if m is None else m.ctypes.data for m in masks))
    if code:
        _raise(code)
    out = {"k": res.k, "types": res.types, "phi": res.phi, "d_reducible": res.rest == 0,
           "rest": res.rest, "seconds": res.seconds_phi + res.seconds_kempe,
           "seconds_phi": res.seconds_phi, "seconds_kempe": res.seconds_kempe,
           "peak_ring": res.peak_ring, "peak_states": res.peak_states,
           "words_processed": res.words_processed}
    for name, m in zip(("phi_mask", "rest_mask"), masks):
        if m is not None:
            out[name] = m.astype(bool)
    return out


def largest_consistent_subset(k, mask):
    """Schneller Ersatz für ringlib.largest_consistent_subset, gleiche Bedeutung."""
    mask = np.asarray(mask)
    if mask.shape != (n_types(k),):
        raise ValueError(f"mask braucht {n_types(k)} Einträge")
    buf = mask.astype(bool).astype(np.uint8)
    prepare(k)
    code = _lib.fr_closure(k, buf.ctypes.data)
    if code:
        _raise(code)
    return buf.astype(bool)


# ---------------------------------------------------------------------------
# Scheiben als explizite Graphen
# ---------------------------------------------------------------------------

def _peak_and_cost(ops):
    k = peak = 3
    cost = 0
    for op, _ in ops:
        k += 1 if op == "E" else -1
        peak = max(peak, k)
        cost += 3 ** k
    return peak, cost


def _beam_shelling(tris, width):
    """Schälfolge mit kleinem Aufwand durch Beam Search.

    Ein Zustand ist der bereits aufgebaute Teil der Scheibe mit seinem Rand.
    Jede Runde setzt ein Dreieck mit einem neuen Knoten an (E) und schliesst
    danach alle Ecken, deren Dreieck noch fehlt (C). C-Schritte verkleinern die
    Zustandsmenge und verbauen keinen späteren Schritt. Sie brauchen deshalb
    keine Verzweigung. Behalten werden pro Runde width Zustände mit kurzem Rand,
    bei gleicher Länge die billigsten. Die Kosten allein taugen nicht als
    Kriterium, weil sie Zustände bevorzugen, die C-Schritte aufschieben.
    Rückgabe: (ops, ring) oder None."""
    corner = {tuple(sorted(t)): 1 << i for i, t in enumerate(tris)}
    apex = {}
    for t in corner:
        for x in range(3):
            u, v = t[:x] + t[x + 1:]
            apex.setdefault((u, v), []).append((t[x], corner[t]))
    full = (1 << len(corner)) - 1
    beam = [(27, corner[t], list(t), set(t), None) for t in corner]
    best = None
    while beam:
        nxt = {}
        for cost, used, ring, inside, ops in beam:
            if used == full:
                if best is None or cost < best[0]:
                    best = (cost, ring, ops)
                continue
            for i, u in enumerate(ring):
                v = ring[(i + 1) % len(ring)]
                for w, bit in apex[(u, v) if u < v else (v, u)]:
                    if used & bit or w in inside:
                        continue
                    if len(ring) == K_MAX:
                        continue
                    r2, u2, o2 = ring[:i + 1] + [w] + ring[i + 1:], used | bit, (("E", i), ops)
                    c2 = cost + 3 ** len(r2)
                    todo = [u, v]
                    while todo and len(r2) > 3:
                        x = todo.pop()
                        if x not in r2:
                            continue
                        p = r2.index(x)
                        left, right = r2[p - 1], r2[(p + 1) % len(r2)]
                        b2 = corner.get(tuple(sorted((left, x, right))), 0)
                        if b2 and not u2 & b2:
                            del r2[p]
                            u2 |= b2
                            o2 = (("C", p), o2)
                            c2 += 3 ** len(r2)
                            todo += [left, right]
                    if u2 not in nxt or c2 < nxt[u2][0]:
                        nxt[u2] = (c2, u2, r2, inside | {w}, o2)
        beam = sorted(nxt.values(), key=lambda s: (len(s[2]), s[0]))[:width]
    if best is None:
        return None
    ops, link = [], best[2]
    while link:
        ops.append(link[0])
        link = link[1]
    return ops[::-1], best[1]


def shelling(ring, tris, width=12):
    """Schälfolge zu einer Scheibe. Rückgabe: (ops, Endring in Reihenfolge der ops).

    v6_disks.shelling_ops liefert die erste Folge. Ihr Zwischenring kann deutlich
    länger als der Endring werden, und jeder zusätzliche Ringknoten verdreifacht
    den Aufwand. Bei einem Zwischenring über max(12, k) sucht `_beam_shelling`
    deshalb eine zweite Folge, und die billigere wird verwendet."""
    import v6_disks

    tris = [tuple(t) for t in tris]
    saved = v6_disks.K_WORK_MAX
    v6_disks.K_WORK_MAX = K_MAX     # die Vorgabe 12 gilt für die Python-Tabellen
    try:
        found = [v6_disks.shelling_ops(ring, tris)]
    finally:
        v6_disks.K_WORK_MAX = saved
    if found[0] is None or _peak_and_cost(found[0][0])[0] > max(12, len(ring)):
        found.append(_beam_shelling(tris, width))
    found = [f for f in found if f is not None]
    if not found:
        raise ValueError(f"keine Schälfolge mit Zwischenring bis {K_MAX} gefunden")
    return min(found, key=lambda f: _peak_and_cost(f[0])[1])


def _validate_disk(ring, tris):
    """Prüft, dass tris eine Scheibe mit Rand ring triangulieren."""
    edges = {}
    for t in tris:
        if len(set(t)) != 3:
            raise ValueError(f"entartetes Dreieck {t}")
        for u, v in ((t[0], t[1]), (t[0], t[2]), (t[1], t[2])):
            e = (min(u, v), max(u, v))
            edges[e] = edges.get(e, 0) + 1
    k = len(ring)
    border = {(min(u, v), max(u, v)) for u, v in zip(ring, ring[1:] + ring[:1])}
    if k < 3 or len(set(ring)) != k:
        raise ValueError("der Ring ist kein einfacher Kreis")
    if {e for e, n in edges.items() if n == 1} != border or max(edges.values()) > 2:
        raise ValueError("der Rand der Dreiecke ist nicht der Ring")
    if len({v for t in tris for v in t}) - len(edges) + len(tris) != 1:
        raise ValueError("die Dreiecke bilden keine Scheibe")


def check_disk(ring, tris, want_rest=False, want_phi=False):
    """Prüft eine Scheibe, gegeben durch Ringliste und Dreiecke.

    Das Ergebnis entspricht `check` und enthält zusätzlich ops. Die Mengen
    phi_mask und rest_mask beziehen sich auf die Reihenfolge von `ring`."""
    ring, tris = list(ring), [tuple(t) for t in tris]
    _validate_disk(ring, tris)
    ops, order = shelling(ring, tris)
    k = len(ring)
    if sorted(order) != sorted(ring):
        raise RuntimeError("die Schälfolge endet nicht auf dem Ring")
    rot = order.index(ring[0])
    flip = 1 if order[(rot + 1) % k] == ring[1] else -1
    if [order[(flip * j + rot) % k] for j in range(k)] != ring:
        raise RuntimeError("die Schälfolge endet nicht auf dem Ring")
    out = check(ops, want_rest, want_phi, flip, rot)
    out["ops"] = ops
    return out


def completion_disk(comp):
    """Ringliste und Dreiecke zu einer configs.Completion.

    configs.free_completion speichert keine Dreiecke. Die Funktion leitet sie aus
    dem Randlauf des Kerns ab: An jeder Ecke des Randlaufs liegt ein Fächer über
    den Ringnachbarn, an jeder Randkante ein Dreieck mit dem gemeinsamen
    Ringknoten."""
    core, ring = comp.core, list(comp.ring)
    k = len(ring)
    if core.n == 1:
        return ring, [(0, ring[j], ring[(j + 1) % k]) for j in range(k)]
    walk = core.walk
    L = len(walk)
    extra = [comp.gamma[v] - core.deg(v) - 1 for v in walk]
    j0 = next(j for j in range(L) if extra[j] > 0)
    tris = [tuple(t) for t in core.tris]
    pos = -1                # Ringposition des gemeinsamen Knotens der Vorgängerkante
    for s in range(L):
        j = (j0 + s) % L
        w = walk[j]
        for _ in range(extra[j]):
            tris.append((w, ring[pos % k], ring[(pos + 1) % k]))
            pos += 1
        tris.append((w, walk[(j + 1) % L], ring[pos % k]))
    edges = {(min(u, v), max(u, v)) for a, b, c in tris for u, v in ((a, b), (a, c), (b, c))}
    if edges != set(comp.edges()):
        raise RuntimeError("die Dreiecke passen nicht zu den Kanten der Vervollständigung")
    return ring, tris


def check_config(core, gamma, **kw):
    """Prüft die freie Vervollständigung von (core, gamma), siehe configs.py."""
    from configs import free_completion

    comp = free_completion(core, gamma)
    if comp is None:
        raise ValueError("gamma ist für diesen Kern nicht zulässig")
    return check_disk(*completion_disk(comp), **kw)
