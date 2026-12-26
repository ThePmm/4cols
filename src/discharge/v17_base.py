"""Grunddaten für V17: Regeln, Outlets, Konfigurationen und Axles.

Begriffe und Nummerierung folgen dem Manuskript «Discharging cartwheels»
(arXiv 1401.6485) und dem Prüfprogramm `data/steinberger_discharge.c`:

- Position 0 ist die Nabe, 1..d sind die Speichen im Uhrzeigersinn,
  d+1..2d die Hüte (Hut d+i liegt an den Speichen i und i+1), und
  2d+i, 3d+i, 4d+i sind die Fächerknoten über der Speiche i.
- Ein Axle ist ein Paar (low, upp) von Listen der Länge 5d+1. Der Wert 12
  steht für «12 oder mehr».
- `tri[u][v] = w` heisst, dass u, v, w ein Dreieck im Uhrzeigersinn bilden.

Dieses Modul wird vom Suchprogramm und von den Tests benutzt. Das getrennte
Prüfskript `v17_check.py` benutzt es absichtlich nicht.
"""
from __future__ import annotations

from pathlib import Path

INF = 12
DATA = Path(__file__).resolve().parent / "data"
CONF_DIR = Path(__file__).resolve().parent.parent / "fastred" / "data"

# Tabellen aus ReadOutlets in steinberger_discharge.c: der Regelknoten v_i ist
# der dritte Knoten des Dreiecks über der gerichteten Kante (v_U[i], v_V[i]).
U = [0, 0, 0, 1, 0, 3, 2, 1, 4, 3, 8, 3, 0, 0, 5, 6, 15, 0, 7, 14, 19, 2, 1, 1, 1, 3, 16, 20, 3]
V = [0, 0, 1, 0, 2, 0, 1, 3, 2, 5, 2, 9, 4, 12, 0, 1, 1, 13, 3, 0, 0, 6, 7, 22, 23, 17, 1, 0, 25]


def decode_bounds(b):
    """Entschlüsselt die Kurzschreibweise der Regeldatei: «56» ist 5..6,
    «5» ist 5..5, die Ziffer 9 als obere Grenze bedeutet unbeschränkt."""
    lo, up = b // 10, b % 10
    if up == 9:
        up = INF
    if lo == 0:
        lo = up
    if not (5 <= lo <= 9 and lo <= up and up in (5, 6, 7, 8, INF)):
        raise ValueError(f"ungültige Gradangabe {b}")
    return lo, up


def read_rules(path):
    """Liest die Regeldatei. Liefert eine Liste von Einträgen
    (nummer, gespiegelt, [(index, low, upp), ...]). Die ersten beiden Tripel
    gehören zu Quelle (Index 0) und Senke (Index 1)."""
    rules = []
    last = None
    lines = Path(path).read_text().split("\n")
    i = 0
    while i < len(lines):
        line = lines[i]
        i += 1
        s = line.strip()
        if not s or s[0] in "#\\":
            continue
        tok = s.split()
        number = int(tok[0])
        if tok[1].startswith("i"):
            if last is None:
                raise ValueError("Verweis auf fehlende Regel")
            rules.append((number, True, last))
            continue
        ent = [(0,) + decode_bounds(int(tok[1])), (1,) + decode_bounds(int(tok[2]))]
        tok2 = lines[i].split()
        i += 1
        for j in range(0, len(tok2), 2):
            ent.append((int(tok2[j]),) + decode_bounds(int(tok2[j + 1])))
        last = ent
        rules.append((number, False, ent))
    return rules


def rot(p, x, d):
    """Position p nach Drehung um x Speichen (p ⊕ x im Manuskript)."""
    return p + x if x + (p - 1) % d < d else p + x - d


def base_tri(d):
    """Dreiecke des Cartwheel ohne Fächer: Nabe, Speichen und Hüte."""
    n = 5 * d + 1
    tri = [[-1] * n for _ in range(n)]
    for i in range(1, d + 1):
        h = d if i == 1 else i - 1
        a = d + h
        for u, v, w in ((0, h, i), (i, h, a)):
            tri[u][v] = w
            tri[v][w] = u
            tri[w][u] = v
    return tri


def add_fan(tri, d, i, k):
    """Trägt die Dreiecke über der Speiche i ein, wenn sie den Grad k hat."""
    a = 2 * d if i == 1 else d + i - 1
    b = d + i
    path = [a] + [j * d + i for j in range(2, k - 3)] + [b]
    for u, w in zip(path, path[1:]):
        tri[i][u] = w
        tri[u][w] = i
        tri[w][i] = u


def skeleton_tri(d, upp):
    """Dreiecke des Skeletts eines Axle. Eine Speiche mit oberer Grenze unter 9
    erhält ihre Fächer."""
    tri = base_tri(d)
    for i in range(1, d + 1):
        if upp[i] < 9:
            add_fan(tri, d, i, upp[i])
    return tri


class Outlet:
    __slots__ = ("number", "value", "pos", "low", "upp")

    def __init__(self, number, value, pos, low, upp):
        self.number, self.value = number, value
        self.pos, self.low, self.upp = pos, low, upp

    def __len__(self):
        return len(self.pos)


def make_outlet(d, number, mirrored, ent):
    """Erzeugt das Outlet einer Regel für die Nabe vom Grad d (DoOutlet).

    Bei positiver Nummer ist die Nabe die Senke und die Speiche 1 die Quelle,
    der Wert ist +1. Bei negativer Nummer ist die Nabe die Quelle, der Wert
    ist -1. Liefert None, wenn der Grad d nicht zur Regel passt."""
    X, Y = (V, U) if mirrored else (U, V)
    tri = base_tri(d)
    phi = {}
    if number > 0:
        phi[0], phi[1], value, hubidx = 1, 0, 1, 1
    else:
        phi[0], phi[1], value, hubidx = 0, 1, -1, 0
    pos, low, upp = [], [], []
    for j, (z, lo, up) in enumerate(ent):
        if j == hubidx:
            if lo > min(d, INF) or up < min(d, INF):
                return None
            continue
        if j >= 2:
            u, v = phi[X[z]], phi[Y[z]]
            p = tri[u][v]
            phi[z] = p
        else:
            p = 1
        if not 0 < p <= 5 * d:
            raise ValueError(f"Regel {number} benutzt einen Knoten ausserhalb des Cartwheel")
        pos.append(p)
        low.append(lo)
        upp.append(up)
        if p <= d and lo == up:
            add_fan(tri, d, p, lo)
    return Outlet(number, value, pos, low, upp)


def make_outlets(d, rules):
    """Alle Outlets für den Grad d in der Reihenfolge des Referenzprogramms."""
    outs = []
    for number, mirrored, ent in rules:
        for sgn in (1, -1):
            t = make_outlet(d, sgn * number, mirrored, ent)
            if t is not None:
                outs.append(t)
    return outs


def outlet_text(outs):
    """Text im Format der Datei `outlet.et` des Referenzprogramms."""
    parts = []
    for n, t in enumerate(outs):
        parts.append("%d  %d              %d\n" % (n, t.value, t.number))
        for p, lo, up in zip(t.pos, t.low, t.upp):
            parts.append("%2d  %2d  %2d\n" % (p, lo, up))
        parts.append("\n")
    return "".join(parts)


def read_confs(path):
    """Liest eine Konfigurationsdatei im Format von Robertson et al.

    Liefert je Konfiguration ein Tupel (name, n, r, adj). `adj[i]` ist die
    Nachbarliste des Knotens i (1..n) im Uhrzeigersinn, Knoten 1..r bilden den
    Ring der freien Vervollständigung."""
    confs = []
    lines = Path(path).read_text().split("\n")
    i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        name = lines[i].strip()
        n, r = (int(x) for x in lines[i + 1].split()[:2])
        i += 3                      # Name, Kopfzeile, Kontraktion
        adj = [None] * (n + 1)
        for k in range(1, n + 1):
            tok = [int(x) for x in lines[i].split()]
            i += 1
            if tok[0] != k or tok[1] != len(tok) - 2:
                raise ValueError(f"Konfiguration {name}: Knoten {k} fehlerhaft")
            adj[k] = tok[2:]
        got = 0
        while got < n:              # Koordinatenzeilen
            got += len(lines[i].split())
            i += 1
        confs.append((name, n, r, adj))
    return confs


def write_confs(path, confs):
    """Schreibt Konfigurationen im selben Format (Koordinaten 0, wie in
    U_2822.conf mit dem Platzhalter 1024)."""
    with open(path, "w") as f:
        for name, n, r, adj in confs:
            f.write(f"{name}\n{n} {r} 0 0\n0\n")
            for k in range(1, n + 1):
                f.write("%2d %2d   " % (k, len(adj[k])) + " ".join("%2d" % x for x in adj[k]) + "\n")
            for k in range(0, n, 8):
                f.write("".join("1024 " for _ in range(min(8, n - k))) + "\n")
            f.write("\n")


def trivial_axle(d):
    low = [5] * (5 * d + 1)
    upp = [INF] * (5 * d + 1)
    low[0] = upp[0] = d
    return low, upp


def fan_exists(d, low, upp, n):
    """Bedingung (C3): eine Fächerposition n = j*d + i gibt es nur, wenn die
    Speiche i einen genau bestimmten Grad von mindestens j + 4 hat."""
    if n <= 2 * d:
        return True
    j, i = (n - 1) // d, (n - 1) % d + 1
    return low[i] == upp[i] and low[i] >= j + 4


def apply_cond(low, upp, n, m):
    """Liefert (A ∧ c, A ∧ ¬c) für die Bedingung c = (n, m).

    m > 0 heisst Grad(n) >= m, m < 0 heisst Grad(n) <= -m."""
    lo1, up1, lo2, up2 = list(low), list(upp), list(low), list(upp)
    if m > 0:
        if not (low[n] < m <= upp[n]):
            raise ValueError("Bedingung nicht verträglich")
        lo1[n] = m
        up2[n] = m - 1
    else:
        if not (low[n] <= -m < upp[n]):
            raise ValueError("Bedingung nicht verträglich")
        up1[n] = -m
        lo2[n] = 1 - m
    return (lo1, up1), (lo2, up2)
