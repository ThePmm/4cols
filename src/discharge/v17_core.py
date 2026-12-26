"""Python-Anbindung des Rechenkerns `v17_core.c` über ctypes.

Der Kern hält Outlets und Konfigurationen in globalen Tabellen. Ein Prozess
arbeitet deshalb mit genau einem Grad und einer Liste. `setup` lädt beides.
Axles sind numpy-Felder vom Typ int32 und der Länge 5d+1.
"""
from __future__ import annotations

import ctypes
import subprocess
from pathlib import Path

import numpy as np

from . import v17_base as B

_DIR = Path(__file__).resolve().parent
_SRC = _DIR / "v17_core.c"
_LIB = _DIR / "libv17core.dylib"
MAXLINES = 25
VERTS = 40
CDEG = 13
BIG = 100000

_IP = ctypes.POINTER(ctypes.c_int)


def _build():
    if not _LIB.exists() or _LIB.stat().st_mtime < _SRC.stat().st_mtime:
        subprocess.run(["clang", "-O2", "-shared", "-fPIC", "-o", str(_LIB), str(_SRC)], check=True)


def _bind(lib):
    """Setzt die Signaturen. Gilt für jede Ausbaustufe des Kerns."""
    lib.v17_set_outlets.argtypes = [ctypes.c_int, ctypes.c_int] + [_IP] * 6
    lib.v17_set_confs.argtypes = [ctypes.c_int, _IP, _IP, _IP]
    lib.v17_add_conf.argtypes = [ctypes.c_int, ctypes.c_int, _IP]
    lib.v17_reduce.argtypes = [_IP, _IP]
    lib.v17_semi.argtypes = [_IP, _IP, _IP]
    lib.v17_forced.argtypes = [_IP, _IP, _IP, _IP]
    lib.v17_bound_ok.argtypes = [_IP, _IP, ctypes.c_int, ctypes.c_int, ctypes.c_int]
    lib.v17_min_bound.argtypes = [_IP, _IP] + [ctypes.c_int] * 4
    lib.v17_hubcap.argtypes = [_IP, _IP, ctypes.c_int, ctypes.c_int, ctypes.c_int, _IP, _IP, _IP]
    lib.v17_sym.argtypes = [_IP, _IP, ctypes.c_int, _IP, _IP, _IP]
    lib.v17_cuts.argtypes = [_IP, _IP, ctypes.POINTER(ctypes.c_double)]
    lib.v17_counters.argtypes = [ctypes.POINTER(ctypes.c_long)]
    lib.v17_set_budget.argtypes = [ctypes.c_long]
    lib.v17_get_used.argtypes = [ctypes.c_char_p]
    # Nur der Trace-Build (-DV17_TRACE) hat diese beiden Symbole.
    if hasattr(lib, "v17_trace_open"):
        lib.v17_trace_open.argtypes = [ctypes.c_char_p]
        lib.v17_trace_open.restype = ctypes.c_int
        lib.v17_trace_close.restype = ctypes.c_int
    return lib


_build()
_lib = _bind(ctypes.CDLL(str(_LIB)))


def build_trace(dest=None):
    """Übersetzt v17_core.c mit -DV17_TRACE.

    Das ist der einzige Unterschied zum normalen Build: ein Schalter beim
    Übersetzen, kein Eingriff in den Quelltext. Ergebnis ist
    `libv17core_trace.dylib` neben dem Kern."""
    dst = Path(dest) if dest else _DIR / "libv17core_trace.dylib"
    subprocess.run(["clang", "-O2", "-shared", "-fPIC", "-DV17_TRACE",
                    "-o", str(dst), str(_SRC)], check=True)
    return dst


def load(path=None):
    """Lädt eine Ausbaustufe des Kerns; ohne Pfad den Trace-Build.

    `setup`, `reduce` und die übrigen Funktionen benutzen danach diese
    Bibliothek. Der Trace-Build verhält sich in allen Prüfungen gleich und
    protokolliert zusätzlich die gefundenen Konfigurationen."""
    global _lib
    if path is None:
        path = build_trace()
    _lib = _bind(ctypes.CDLL(str(path)))
    return _lib

state = {"deg": 0, "outs": [], "confs": []}


def _p(a):
    return a.ctypes.data_as(_IP)


def setup(deg, rules=None, confs=None, rule_file=None, conf_file=None):
    """Lädt Outlets für den Grad `deg` und die Konfigurationsliste.

    `rules` und `confs` sind bereits gelesene Listen (v17_base). Ohne Angabe
    werden L_42 und U_2822 gelesen."""
    if rules is None:
        rules = B.read_rules(rule_file or B.DATA / "steinberger_L_42")
    if confs is None:
        confs = B.read_confs(conf_file or B.CONF_DIR / "steinberger_2822.conf")
    outs = B.make_outlets(deg, rules)
    n = len(outs)
    number = np.array([t.number for t in outs], dtype=np.int32)
    value = np.array([t.value for t in outs], dtype=np.int32)
    nl = np.array([len(t) for t in outs], dtype=np.int32)
    pos = np.zeros((n, MAXLINES), dtype=np.int32)
    low = np.zeros((n, MAXLINES), dtype=np.int32)
    upp = np.zeros((n, MAXLINES), dtype=np.int32)
    for i, t in enumerate(outs):
        pos[i, :len(t)] = t.pos
        low[i, :len(t)] = t.low
        upp[i, :len(t)] = t.upp
    if _lib.v17_set_outlets(deg, n, _p(number), _p(value), _p(nl), _p(pos), _p(low), _p(upp)) != 0:
        raise ValueError("Outlets nicht ladbar")
    nc = len(confs)
    nv = np.array([c[1] for c in confs], dtype=np.int32)
    rg = np.array([c[2] for c in confs], dtype=np.int32)
    adj = np.zeros((max(nc, 1), VERTS, CDEG), dtype=np.int32)
    for c, (_, nvert, _, lists) in enumerate(confs):
        for i in range(1, nvert + 1):
            adj[c, i, 0] = len(lists[i])
            adj[c, i, 1:1 + len(lists[i])] = lists[i]
    rc = _lib.v17_set_confs(nc, _p(nv), _p(rg), _p(adj))
    if rc != 0:
        raise ValueError(f"Konfigurationen nicht ladbar ({rc})")
    _lib.v17_cache(1)
    state.update(deg=deg, outs=outs, confs=list(confs))
    return outs


def add_conf(n, r, adj, name=None):
    """Hängt eine Konfiguration an die geladene Liste an. `adj[i]` ist die
    Nachbarliste des Knotens i (1..n) im Uhrzeigersinn. Liefert den Index."""
    a = np.zeros((VERTS, CDEG), dtype=np.int32)
    for i in range(1, n + 1):
        a[i, 0] = len(adj[i])
        a[i, 1:1 + len(adj[i])] = adj[i]
    h = _lib.v17_add_conf(n, r, _p(a))
    if h < 0:
        raise ValueError(f"Konfiguration nicht ladbar ({h})")
    state["confs"].append((name or str(h + 1), n, r, adj))
    return h


def axle(deg):
    low, upp = B.trivial_axle(deg)
    return np.array(low, dtype=np.int32), np.array(upp, dtype=np.int32)


def reduce(low, upp):
    return bool(_lib.v17_reduce(_p(low), _p(upp)))


def semi(low, upp):
    """Index der ersten Konfiguration, die gut liegend im Skelett erscheint,
    und ihr Bild. Liefert (-1, None), wenn keine erscheint."""
    img = np.full(VERTS + 1, -1, dtype=np.int32)
    h = _lib.v17_semi(_p(low), _p(upp), _p(img))
    return (h, img) if h >= 0 else (h, None)


def forced(low, upp):
    d = state["deg"]
    f = np.zeros(d, dtype=np.int32)
    a = np.zeros(d, dtype=np.int32)
    _lib.v17_forced(_p(low), _p(upp), _p(f), _p(a))
    return f, a


def bound_ok(low, upp, x, y, v):
    return _lib.v17_bound_ok(_p(low), _p(upp), x, y, v)


def min_bound(low, upp, x, y, vmin, vmax):
    return _lib.v17_min_bound(_p(low), _p(upp), x, y, vmin, vmax)


_mem = np.zeros(3 * 16, dtype=np.int32)
_nmem = np.zeros(1, dtype=np.int32)
_info = np.zeros(8, dtype=np.int32)


def hubcap(low, upp, maxdist=6, maxpairs=1000, slack=16):
    """Sucht ein Hubcap. Liefert (Glieder oder None, info)."""
    ok = _lib.v17_hubcap(_p(low), _p(upp), maxdist, maxpairs, slack, _p(_mem), _p(_nmem), _p(_info))
    info = tuple(int(x) for x in _info[:5])
    if not ok:
        return None, info
    n = int(_nmem[0])
    return [tuple(int(v) for v in _mem[3 * i:3 * i + 3]) for i in range(n)], info


def sym(low, upp, spos, slow, supp):
    """Erste Symmetrie (k, eps), unter der der Axle im Axle M liegt, sonst None."""
    r = _lib.v17_sym(_p(low), _p(upp), len(spos), _p(spos), _p(slow), _p(supp))
    return None if r < 0 else (r // 2, r % 2)


def cuts(low, upp):
    d = state["deg"]
    sc = np.zeros(4 * (5 * d + 1), dtype=np.float64)
    _lib.v17_cuts(_p(low), _p(upp), sc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
    return sc.reshape(5 * d + 1, 4)


COUNTER_NAMES = ("reduce", "semi", "checkbound", "isofail", "stackov", "elistov",
                 "cachehit", "minbound", "abort")


def counters():
    c = (ctypes.c_long * 16)()
    _lib.v17_counters(c)
    return dict(zip(COUNTER_NAMES, (int(x) for x in c[:len(COUNTER_NAMES)])))


def conf_off(c, off=True):
    _lib.v17_conf_off(c, int(off))
    _lib.v17_cache(1)


def outlet_off(i, off=True):
    _lib.v17_outlet_off(i, int(off))
    _lib.v17_cache(1)


def set_budget(n):
    _lib.v17_set_budget(n)


def track_used(on=True):
    _lib.v17_track_used(int(on))


def used_confs():
    buf = ctypes.create_string_buffer(max(len(state["confs"]), 1))
    n = _lib.v17_get_used(buf)
    return [i for i in range(n) if buf.raw[i]]


def clear_used():
    _lib.v17_clear_used()
