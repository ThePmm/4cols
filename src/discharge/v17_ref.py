"""Aufruf des Referenzprogramms `data/steinberger_discharge.c`.

Die Quelle bleibt unverändert. Sie wird in ein Arbeitsverzeichnis unter
`results/v17_work/ref` kopiert und dort übersetzt. Das Programm schreibt bei
jedem Lauf die Datei `outlet.et` in das aktuelle Verzeichnis, deshalb läuft
jeder Aufruf in einem eigenen Unterverzeichnis.
"""
from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path

from . import v17_base as B

ROOT = Path(__file__).resolve().parent.parent.parent
WORK = ROOT / "results" / "v17_work" / "ref"
RULES = B.DATA / "steinberger_L_42"
CONFS = B.CONF_DIR / "steinberger_2822.conf"


def binary():
    """Übersetzt das Referenzprogramm bei Bedarf und liefert den Pfad."""
    WORK.mkdir(parents=True, exist_ok=True)
    src = WORK / "discharge.c"
    exe = WORK / "discharge"
    orig = B.DATA / "steinberger_discharge.c"
    if not src.exists() or src.read_bytes() != orig.read_bytes():
        shutil.copyfile(orig, src)
    if not exe.exists() or exe.stat().st_mtime < src.stat().st_mtime:
        subprocess.run(["clang", "-std=gnu89", "-O2", "-w", "-o", str(exe), str(src)], check=True)
    return exe


def run(script, confs=CONFS, rules=RULES, timeout=3600):
    """Lässt das Referenzprogramm ein Beweisskript prüfen.

    Liefert (bestätigt, Ausgabe, Outlet-Text). Die Dateien werden unter kurzen
    Namen in ein eigenes Verzeichnis verlinkt, weil das Programm Namen nur bis
    98 Zeichen annimmt."""
    exe = binary()
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        tmp = Path(tmp)
        for name, src in (("present", script), ("conf", confs), ("rules", rules)):
            (tmp / name).symlink_to(Path(src).resolve())
        r = subprocess.run([str(exe), "present", "conf", "rules", "0", "0"], cwd=tmp,
                           capture_output=True, text=True, timeout=timeout)
        out = r.stdout + r.stderr
        et = (tmp / "outlet.et").read_text() if (tmp / "outlet.et").exists() else ""
    ok = r.returncode == 0 and "present verified." in r.stdout
    return ok, out, et


def outlets(d, rules=RULES, confs=CONFS):
    """Outlet-Datei des Referenzprogramms für den Grad d. Dafür genügt ein
    Skript aus einer Zeile. Die Prüfung dieser Zeile scheitert, die Outlets
    sind dann schon geschrieben."""
    WORK.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", dir=WORK, suffix=".txt", delete=False) as f:
        f.write(f"Degree {d}\nL0 R\nQ.E.D.\n")
        name = f.name
    try:
        _, _, et = run(name, confs, rules)
    finally:
        Path(name).unlink()
    return et
