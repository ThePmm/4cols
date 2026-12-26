"""Regeln für V19: neue Regeln aus offenen Fällen ableiten und Regeldateien
im Format von L_42 schreiben.

Eine Regel verschiebt eine Einheit Ladung entlang einer Kante von der Quelle
v_0 zur Senke v_1. Die übrigen Knoten v_2 bis v_28 liegen relativ zu dieser
Kante fest: v_i ist der dritte Knoten des Dreiecks im Uhrzeigersinn über der
gerichteten Kante (v_U[i], v_V[i]) (Tabellen U und V aus v17_base). Ein
Eintrag (i, low, upp) verlangt für v_i einen Grad im Intervall.

Die neuen Regeln dieses Moduls haben die Nabe eines offenen Falls als Quelle
und eine Speiche als Senke. Die Bedingungen beschreiben die Umgebung der Nabe
so, wie sie im offenen Fall vorliegt.
"""
from __future__ import annotations

from pathlib import Path

from . import v17_base as B

INF = B.INF


def rule_map(d, low, upp, x, hub_is_source=True):
    """Ordnet den Indizes 0..28 einer Regel Positionen des Cartwheel zu. Die
    Kante der Regel verbindet die Nabe mit der Speiche x. Indizes ohne
    Position im Skelett fehlen im Ergebnis."""
    tri = B.base_tri(d)
    for i in range(1, d + 1):
        if low[i] == upp[i] and upp[i] < 9:
            B.add_fan(tri, d, i, upp[i])
    phi = {0: 0, 1: x} if hub_is_source else {0: x, 1: 0}
    for z in range(2, 29):
        u, v = phi.get(B.U[z]), phi.get(B.V[z])
        if u is None or v is None:
            continue
        p = tri[u][v]
        if p is not None and p >= 0:
            phi[z] = p
    return phi


def bounds(low, upp, p, d):
    """Gradbedingung einer Position im Stil der Regeln: genau für Grade bis
    8, sonst «9 oder mehr»."""
    if p == 0:
        return (d, d)
    if low[p] == upp[p] and upp[p] <= 8:
        return (int(low[p]), int(upp[p]))
    if low[p] >= 9:
        return (9, INF)
    return None


def candidate(d, low, upp, x, indices):
    """Regel mit der Nabe als Quelle und der Speiche x als Senke. `indices`
    nennt die Indizes, deren Grad die Regel festlegt. Liefert None, wenn ein
    Index im Skelett fehlt oder sein Grad nicht bestimmt ist."""
    phi = rule_map(d, low, upp, x, True)
    ent = [(0, d, d), (1,) + bounds(low, upp, x, d)]
    for z in indices:
        if z not in phi or B.U[z] not in phi or B.V[z] not in phi:
            return None
        b = bounds(low, upp, phi[z], d)
        if b is None:
            return None
        ent.append((z,) + b)
    return ent


def source_ring(d):
    """Indizes der Nachbarn der Quelle vom Grad d im Uhrzeigersinn, beginnend
    nach der Senke: v_2, v_4, v_12, v_13, ... und am Ende v_5, v_3."""
    left = [2, 4, 12, 13, 17]
    need = d - 1
    if need <= 2:
        return [2, 3][:need]
    k = min(len(left), need - 2)
    return left[:k] + [5, 3] if need - k == 2 else None


def encode(lo, up):
    if lo == up:
        return f"{lo}" if lo < 9 else "99"
    return f"{lo}{9 if up == INF else up}"


def rule_text(number, ent, comment, invert=True):
    head = f"#{comment}\n{number}\t{encode(*ent[0][1:])} {encode(*ent[1][1:])}\n"
    body = "".join(f"{z} {encode(lo, up)}\t" for z, lo, up in ent[2:]) + "\n"
    text = head + body + "\n"
    if invert:
        text += f"{number + 1} invert\n\n"
    return text


def outlet_key(o):
    return (o.value, tuple(sorted(zip(o.pos, o.low, o.upp))))


def is_symmetric(ent):
    """Prüft, ob die gespiegelte Regel dieselben Outlets erzeugt. Dann würde
    ein Eintrag «invert» die Regel verdoppeln."""
    for d in range(5, 13):
        a = B.make_outlet(d, -1, False, ent)
        b = B.make_outlet(d, -1, True, ent)
        if (a is None) != (b is None):
            return False
        if a is not None and outlet_key(a) != outlet_key(b):
            return False
    return True


def last_number(path):
    return max(r[0] for r in B.read_rules(path))


def write_rules(base, additions, out, removed=()):
    """Schreibt eine Regeldatei: die Datei `base` ohne die Blöcke mit den
    Nummern in `removed`, danach die neuen Regeln `additions` als Liste von
    (Einträge, Kommentar). Liefert die Nummern der neuen Regeln."""
    rows = Path(base).read_text().split("\n")
    keep = []
    i = 0
    skip = False
    while i < len(rows):
        s = rows[i].strip()
        if not s or s[0] in "#\\":
            keep.append(rows[i])
            i += 1
            continue
        tok = s.split()
        if tok[1].startswith("i"):
            if not skip:
                keep.append(rows[i])
            i += 1
            continue
        skip = int(tok[0]) in removed
        if not skip:
            keep.extend(rows[i:i + 2])
        i += 2
    text = "\n".join(keep).rstrip("\n") + "\n\n"
    number = last_number(base) + 1
    numbers = []
    for ent, comment in additions:
        inv = not is_symmetric(ent)
        text += rule_text(number, ent, comment, inv)
        numbers.append(number)
        number += 2 if inv else 1
    Path(out).write_text(text)
    return numbers


def describe(ent):
    """Beschreibt eine Regel in Worten (Grade der Nachbarn der Quelle)."""
    name = {0: "Quelle", 1: "Senke"}
    parts = []
    for z, lo, up in ent:
        deg = f"{lo}" if lo == up else (f"{lo}+" if up == INF else f"{lo}..{up}")
        parts.append(f"{name.get(z, 'v' + str(z))}={deg}")
    return ", ".join(parts)
