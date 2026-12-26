"""Rechenkern für V19 mit grösserem Feld für Outlets.

Der Kern aus V17 fasst 400 Outlets je Nabengrad. Mit den neuen Regeln aus V19
reicht das nicht. Dieses Modul übersetzt eine Kopie von v17_core.c, in der nur
die Konstante MAXOUT grösser ist, und lässt v17_core mit dieser Bibliothek
arbeiten. Wer das Modul importiert, bevor er rechnet, benutzt in allen
V17-Modulen den grösseren Kern. Die Dateien aus V17 bleiben unverändert.

Prozesse, die multiprocessing im Modus spawn startet, importieren das
Hauptskript erneut. Steht der Import dieses Moduls dort am Anfang, gilt der
grössere Kern auch in den Kindprozessen.
"""
import ctypes
import subprocess
from pathlib import Path

from . import v17_core as C

MAXOUT = 1600
_DIR = Path(__file__).resolve().parent
_SRC17 = _DIR / "v17_core.c"
_SRC = _DIR / "v19_core.c"
_LIB = _DIR / "libv19core.dylib"


def _build():
    text = _SRC17.read_text()
    old = "#define MAXOUT 400"
    if old not in text:
        raise RuntimeError("MAXOUT in v17_core.c nicht gefunden")
    text = text.replace(old, f"#define MAXOUT {MAXOUT}")
    if not _SRC.exists() or _SRC.read_text() != text:
        _SRC.write_text(text)
    if not _LIB.exists() or _LIB.stat().st_mtime < _SRC.stat().st_mtime:
        subprocess.run(["clang", "-O2", "-shared", "-fPIC", "-o", str(_LIB), str(_SRC)], check=True)


def _swap():
    old = C._lib
    new = ctypes.CDLL(str(_LIB))
    # Die Signaturen stehen in v17_core an den Funktionsobjekten der alten
    # Bibliothek und werden auf die neue übertragen.
    for name, fn in list(vars(old).items()):
        if hasattr(fn, "argtypes") and not name.startswith("_"):
            g = getattr(new, name)
            if fn.argtypes is not None:
                g.argtypes = fn.argtypes
            g.restype = fn.restype
    C._lib = new


if not getattr(C, "_v19", False):
    _build()
    _swap()
    C._v19 = True
