"""Rechenkern für V20 mit Platz für 4000 Outlets je Nabengrad.

Der Kern aus V19 fasst 1600 Outlets. Die Regelsuche in V20 hält zeitweise mehr
Regeln, als am Ende ausgewählt werden. Dieses Modul übersetzt eine weitere
Kopie von v17_core.c, in der nur die Konstante MAXOUT grösser ist, und lässt
v17_core mit dieser Bibliothek arbeiten. Es wird nach v19_core importiert und
übernimmt die Signaturen von dort.
"""
import ctypes
import subprocess
from pathlib import Path

from . import v17_core as C
from . import v19_core  # noqa: F401  (setzt die Signaturen, die hier übernommen werden)

MAXOUT = 4000
_DIR = Path(__file__).resolve().parent
_SRC17 = _DIR / "v17_core.c"
_SRC = _DIR / "v20_core.c"
_LIB = _DIR / "libv20core.dylib"


def _build():
    text = _SRC17.read_text()
    old = "#define MAXOUT 400"
    if text.count(old) != 1:
        raise RuntimeError("MAXOUT in v17_core.c nicht genau einmal gefunden")
    text = text.replace(old, f"#define MAXOUT {MAXOUT}")
    if not _SRC.exists() or _SRC.read_text() != text:
        _SRC.write_text(text)
    if not _LIB.exists() or _LIB.stat().st_mtime < _SRC.stat().st_mtime:
        subprocess.run(["clang", "-O2", "-shared", "-fPIC", "-o", str(_LIB), str(_SRC)], check=True)


def _swap():
    old = C._lib
    new = ctypes.CDLL(str(_LIB))
    for name, fn in list(vars(old).items()):
        if hasattr(fn, "argtypes") and not name.startswith("_"):
            g = getattr(new, name)
            if fn.argtypes is not None:
                g.argtypes = fn.argtypes
            g.restype = fn.restype
    C._lib = new


if not getattr(C, "_v20", False):
    _build()
    _swap()
    C._v20 = True
