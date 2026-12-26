"""Rechenkern für V21: gewichtete Regeln und Platz für 8000 Outlets je Nabengrad.

Der Kern aus V17 rechnet mit der Ladungseinheit 1 und Outlets vom Wert +1 oder
-1. V21 vergibt gebrochene Gewichte. Dieses Modul übersetzt eine Kopie von
v17_core.c mit zwei Änderungen: MAXOUT ist grösser, und die Schwelle der
Hubcap-Suche ist mit der Einheit K multipliziert (Ladung 10 K (6 - d)). Ein
Gewicht k/K steht dann als ganzzahliger Wert k im Outlet.

`load` ersetzt nur die Outlets. Die geladenen Konfigurationen bleiben erhalten.
"""
import ctypes
import subprocess
from pathlib import Path

import numpy as np

from . import v17_base as B
from . import v17_core as C
from . import v20_core  # noqa: F401  (setzt die Signaturen, die hier übernommen werden)

MAXOUT = 8000
_DIR = Path(__file__).resolve().parent
_SRC = _DIR / "v21_core.c"
_LIB = _DIR / "libv21core.dylib"
_EDITS = [("#define MAXOUT 400", f"#define MAXOUT {MAXOUT}\nstatic int g_unit = 1;\n"
           "void v21_unit(int k) { g_unit = k; }"),
          ("lim = 20 * (g_deg - 6) + 1;", "lim = 20 * g_unit * (g_deg - 6) + 1;")]


def _build():
    text = (_DIR / "v17_core.c").read_text()
    for old, new in _EDITS:
        if text.count(old) != 1:
            raise RuntimeError(f"Stelle in v17_core.c nicht genau einmal gefunden: {old}")
        text = text.replace(old, new)
    if not _SRC.exists() or _SRC.read_text() != text:
        _SRC.write_text(text)
    if not _LIB.exists() or _LIB.stat().st_mtime < _SRC.stat().st_mtime:
        subprocess.run(["clang", "-O2", "-shared", "-fPIC", "-o", str(_LIB), str(_SRC)], check=True)


def _swap():
    old, new = C._lib, ctypes.CDLL(str(_LIB))
    for name, fn in list(vars(old).items()):
        if hasattr(fn, "argtypes") and not name.startswith("_"):
            g = getattr(new, name)
            if fn.argtypes is not None:
                g.argtypes = fn.argtypes
            g.restype = fn.restype
    new.v21_unit.argtypes = [ctypes.c_int]
    new.v21_unit.restype = None
    C._lib = new


def install(deg, outs, unit):
    """Lädt fertige Outlets mit ganzzahligen Werten für den Grad `deg`."""
    n, width = len(outs), C.MAXLINES
    pos, low, upp = (np.zeros((n, width), dtype=np.int32) for _ in range(3))
    for i, t in enumerate(outs):
        pos[i, :len(t)], low[i, :len(t)], upp[i, :len(t)] = t.pos, t.low, t.upp
    number = np.array([t.number for t in outs], dtype=np.int32)
    value = np.array([t.value for t in outs], dtype=np.int32)
    nl = np.array([len(t) for t in outs], dtype=np.int32)
    p = C._p
    if C._lib.v17_set_outlets(deg, n, p(number), p(value), p(nl), p(pos), p(low), p(upp)) != 0:
        raise ValueError("Outlets nicht ladbar")
    C._lib.v21_unit(int(unit))
    C.state.update(deg=deg, outs=outs)


def load(deg, weighted, unit):
    """Lädt gewichtete Regeln [(Einträge, k, symmetrisch)] für den Grad `deg`.
    Das Gewicht einer Regel ist k / unit."""
    outs = []
    for i, (ent, k, sym) in enumerate(weighted, start=1):
        for m in ((False,) if sym else (False, True)):
            for sgn in (1, -1):
                t = B.make_outlet(deg, sgn * i, m, ent)
                if t is not None:
                    t.value *= int(k)
                    outs.append(t)
    install(deg, outs, unit)
    return outs


if not getattr(C, "_v21", False):
    _build()
    _swap()
    C._v21 = True
