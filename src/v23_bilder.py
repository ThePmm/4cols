"""Kandidaten für das Beweiszertifikat aus dem Suchprogramm extrahieren.

Dieser Teil gehört nicht zur Prüfung. Der Kern von V17 wird mit dem Schalter
`-DV17_TRACE` übersetzt (siehe `discharge/v17_core.py`, `build_trace`) und
protokolliert die benutzten Abbildungen selbst. Es wird also kein Quelltext
umgeschrieben und keine fremde Bibliothek geladen, sondern eine dokumentierte
Ausbaustufe des eigenen Kerns. Das unabhängige Programm im Ordner `beweis`
prüft jede Abbildung nach.
"""
import argparse
import re
import tempfile
from pathlib import Path

import numpy as np
from discharge import v17_base as B, v17_core as C
from gradlisten import LIST, groups
from v17_check import walk

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / 'results/v19_work/s5/final'
SRC = ROOT / 'src/discharge'


def use_trace_core():
    """Baut den Kern mit -DV17_TRACE und lädt ihn als arbeitende Bibliothek."""
    lib = C.load(C.build_trace())
    for name in ("v17_trace_open", "v17_trace_close"):
        if not hasattr(lib, name):
            raise RuntimeError(f"{name} fehlt im Trace-Build")
    return lib


def extract(tmp):
    records = B.read_confs(LIST)
    confs = {int(record[0]): record for record in records}
    if len(confs) != len(records):
        raise ValueError('Doppelte Konfigurationsnummer')
    by_degree = groups(confs)
    out = set()
    for d in [12, 5, 6, 11, 10, 9, 8, 7]:
        names = by_degree[d]
        subset = [confs[i] for i in names]
        C.setup(d, rule_file=SRC / 'v19_regeln_ring15', confs=subset)
        path = tmp / 'log'
        if not C._lib.v17_trace_open(str(path).encode()):
            raise OSError('Logdatei')
        for line, what, raw, lo, up, syms, _ in walk(WORK / 'r2' / f'present{d}', d):
            a, b = np.array(lo, 'i'), np.array(up, 'i')
            if what == "R" and not C.reduce(a, b):
                raise ValueError((d, line))
            if what == "H":
                for p, q, v in re.findall(r"\((\d+),(\d+),(-?\d+)\)", raw):
                    if C.bound_ok(a, b, int(p), int(q), int(v)) != 1:
                        raise ValueError((d, line, p, q))
        if not C._lib.v17_trace_close():
            raise OSError('Logdatei schliessen')
        n0 = len(out)
        with path.open() as f:
            for row in f:
                degree, idx, *pos = row.split()
                if int(degree) != d:
                    raise ValueError('Falscher Grad in der Bildspur')
                shift = next(int(s.split(':')[0])-1 for s in pos if s != '0') % d

                def rotate(s):
                    p, *tail = s.split(':')
                    if p == '0':
                        return p
                    h, z = divmod(int(p)-1, d)
                    return ':'.join([str(1+h*d+(z-shift) % d)] + tail)
                out.add((d, names[int(idx)], *map(rotate, pos)))
        print(d, len(names), len(out)-n0, len(out), flush=True)
    return ''.join(' '.join(map(str, row)) + '\n' for row in sorted(out))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='nur mit bilder.txt vergleichen')
    args = parser.parse_args()
    use_trace_core()
    with tempfile.TemporaryDirectory() as td:
        content = extract(Path(td))
    dest = ROOT / 'beweis/bilder.txt'
    if args.check:
        if dest.read_text() != content:
            raise SystemExit('Die neu berechneten Bilder weichen ab.')
        print(f'Alle {len(content.splitlines())} Bilder stimmen überein.')
    else:
        dest.write_text(content)


