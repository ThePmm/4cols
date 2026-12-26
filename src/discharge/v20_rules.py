"""Regeln für V20: Verhältnis einer Regel zu ihrem Spiegelbild.

Das Modul stellt fest, ob eine Regel spiegelsymmetrisch ist, ob ihr Muster
mit dem eigenen Spiegelbild unverträglich ist oder ob beide zugleich an
derselben Kante greifen können. V20 lässt nur die ersten beiden Arten zu
(siehe Kohärenz (ii) im Manuskript «Discharging cartwheels»). Im dritten Fall
würden die Regel und ihr Spiegelbild zusammen zwei Einheiten verschieben.

Der Vergleich benutzt die Outlets für die Quelle als Nabe. Dort hat jeder
Knoten der Regel eine Position, und zwei Muster sind genau dann verträglich,
wenn sich die Intervalle an allen gemeinsamen Positionen schneiden.
"""
from __future__ import annotations

from . import v17_base as B
from . import v19_rules as R

SYM, SEP, BOTH = "symmetrisch", "getrennt", "vertraeglich"


def conds(t):
    return {int(p): (int(lo), int(up)) for p, lo, up in zip(t.pos, t.low, t.upp)}


def relation(ent):
    """Liefert SYM, SEP oder BOTH für die Regel `ent`."""
    if R.is_symmetric(ent):
        return SYM
    d = ent[0][1]
    a = conds(B.make_outlet(d, -1, False, ent))
    b = conds(B.make_outlet(d, -1, True, ent))
    for p in a:
        if p in b and max(a[p][0], b[p][0]) > min(a[p][1], b[p][1]):
            return SEP
    return BOTH


def coherent(ent):
    return relation(ent) != BOTH


def violates_ii(ent):
    """Bedingung (ii) des Manuskripts im Wortlaut: Ein Pass kann der Regel nur
    dann in beiden Orientierungen gehorchen, wenn der Graph der Regel ein
    Spiegelbild seiner selbst ist. Verletzt ist (ii), wenn die Knotenmenge
    spiegelsymmetrisch ist, die Intervalle verträglich sind und die Regel
    trotzdem nicht symmetrisch ist."""
    if relation(ent) != BOTH:
        return False
    d = ent[0][1]
    a = conds(B.make_outlet(d, -1, False, ent))
    b = conds(B.make_outlet(d, -1, True, ent))
    return set(a) == set(b)


def outlet_count(ent, d):
    """Zahl der Outlets, die die Regel samt Spiegelbild für den Grad d erzeugt."""
    n = 0
    for sgn in (1, -1):
        if B.make_outlet(d, sgn, False, ent) is not None:
            n += 1
    return n if R.is_symmetric(ent) else 2 * n


def write_rules(base, ents, out, label="V20 Regel"):
    """Schreibt die Basis und die neuen Regeln. Bricht ab, wenn eine Regel
    mit ihrem Spiegelbild verträglich und nicht symmetrisch ist."""
    for e in ents:
        if not coherent(e):
            raise ValueError("Regel ist mit ihrem Spiegelbild vertraeglich: " + R.describe(e))
    return R.write_rules(base, [(e, f"{label} {i + 1}") for i, e in enumerate(ents)], out)
