"""Baut ein reproduzierbares, von der Suche unabhängiges ZIP-Archiv."""
import argparse
import hashlib
import tempfile
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT/'beweis'
WORK = ROOT/'results/v19_work'
TREE = WORK/'s5/final/r2'
FILES = ['lokal.py', 'klein.py', 'gegenprobe.py', 'zaehlen.cpp', 'pruefen.py',
         'bilder.txt', 'parameter.tsv', 'preise7.txt', 'massen7.txt',
         'vorbereiten.py', 'regeln-v19.txt', 'sechser.tsv', 'tests.py',
         'README.md', 'LESEN.md']
TEXT = ['Beweis.md', 'index.html', 'Vierfarbenbeweis.pdf', 'prueflauf.json',
        'grafik/einstieg.svg', 'grafik/kerne.svg', 'grafik/paarung.svg', 'grafik/rad.svg']


def inputs():
    yield 'LICENSE', ROOT/'LICENSE'
    yield 'LICENSE-CONTENT.md', ROOT/'LICENSE-CONTENT.md'
    yield from ((name, SRC/name) for name in FILES)
    yield 'daten/U.conf', WORK/'s5_kopf.conf'
    for d in range(5,12):
        yield f'daten/present{d}', TREE/f'present{d}'


def archive(target, only=False):
    files = dict(inputs())
    if not only:
        files.update((name, SRC/name) for name in TEXT)
        files['third-party/DejaVu.txt'] = ROOT/'third-party/DejaVu.txt'
    # Erst nach dem Rücklesen ersetzen. Bei fehlenden Eingaben und abgebrochenen
    # Builds bleibt ein vorhandenes Paket erhalten.
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        output = Path(tmp)/'paket.zip'
        write_archive(output, files)
        output.replace(target)
    print(target, target.stat().st_size, 'Bytes,',len(files),'Dateien und Prüfsummen')
    return target


def write_archive(target, files):
    lines = []
    with ZipFile(target, 'w', compression=ZIP_DEFLATED) as z:
        def write(name, b):
            entry=ZipInfo('Vierfarbenbeweis/'+name, (2026,12,24,12,0,0))
            entry.create_system=3
            entry.external_attr=0o100644 << 16
            z.writestr(entry,b,compress_type=ZIP_DEFLATED,compresslevel=9)
        for name, path in sorted(files.items()):
            content = path.read_bytes()
            write(name,content)
            lines.append(f'{hashlib.sha256(content).hexdigest()}  {name}\n')
        write('SHA256SUMS',''.join(lines).encode())
    with ZipFile(target) as z:
        if z.testzip() is not None:
            raise ValueError('Fehler in der ZIP-Datei')
        for name,path in files.items():
            if z.read('Vierfarbenbeweis/'+name) != path.read_bytes():
                raise ValueError(name)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--nur-pruefer',action='store_true')
    p.add_argument('--ziel',type=Path)
    opts=p.parse_args()
    name=opts.ziel or (ROOT/'results/v23_work/pruefer.zip' if opts.nur_pruefer else ROOT/'Vierfarbenbeweis.zip')
    archive(name, opts.nur_pruefer)
