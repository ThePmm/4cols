"""V18: Reduzierbarkeit einer Konfigurationsliste mit dem veröffentlichten Programm reduce.c prüfen.

Das Programm stammt von Robertson, Sanders, Seymour und Thomas, in der Fassung
von Steinberger (arXiv 0905.0043, Zusatzdatei reduce.c). Diese Fassung bricht
bei Ring 16 auf heutigem macOS ab, weil vier Felder zu klein sind. Die Kopie
wird beim Übersetzen im Arbeitsverzeichnis erzeugt. Sie ändert nur Feldgrössen:

- VERTS 30 -> 32 und EDGES 70 -> 80 (die Liste U' hat bis 30 Knoten und 71 Kanten)
- weight[8] -> weight[10], choice[8] -> choice[10], interval[10] -> interval[12],
  newinterval[10] -> newinterval[12] (ein Matching am 16-Ring hat bis zu 8 Paare)
- Tabelle simatchnumber in printstatus um die Werte für Ring 15 und 16 ergänzt
  (nur für die Ausgabe)

Das Skript teilt die Liste in Blöcke, lässt das Programm auf jedem Block laufen
und liest aus der Ausgabe je Konfiguration die Zahl der fortsetzbaren Färbungen
und das Ergebnis.

Speicher: je Prozess unter 50 MB, höchstens 8 Prozesse.

Aufruf:
    python3 v18_reduce.py LISTE.conf NAME [PROZESSE]
"""
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import time
from multiprocessing.pool import ThreadPool
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = Path(HERE) / "discharge/data/steinberger_reduce.c"
PATCH_SHA = "8c5391c44311e60e1058366720b6ee8f8a2a09921e3c51d15df748751b6cea9d"


def patched_source(source=SRC):
    """Erzeugt die V18-Fassung ausschliesslich aus der lokalen Originaldatei."""
    code = source.read_bytes().replace(b"\r\n", b"\n")
    for old, new in [
        (b"#define VERTS   30", b"#define VERTS   32"),
        (b"#define EDGES   70", b"#define EDGES   80"),
        (b"weight[8]", b"weight[10]"),
        (b"choice[8]", b"choice[10]"),
        (b"interval[10]", b"interval[12]"),  # schliesst newinterval ein
        (b"1485003L};", b"1485003L, 5178161L, 18155816L};"),
    ]:
        code = code.replace(old, new)
    if hashlib.sha256(code).hexdigest() != PATCH_SHA:
        raise ValueError("Andere Fassung von reduce.c. Siehe discharge/data/QUELLEN.md.")
    return code


def build(workdir):
    exe = os.path.join(workdir, "reduce_patch")
    src = Path(workdir) / "v18_reduce_patch.c"
    src.write_bytes(patched_source())
    # Das Programm benutzt char als Bitmaske. Vor dem Schieben darf das
    # höchste Bit keinen negativen Wert erzeugen.
    subprocess.run(["clang", "-std=gnu89", "-O2", "-funsigned-char", "-w",
                    "-o", exe, str(src)], check=True)
    return exe


def blocks_of(path):
    txt = open(path).read()
    return [b.strip("\n") for b in re.split(r"\n\s*\n", txt.strip()) if b.strip()]


def run_chunk(args):
    exe, workdir, idx, chunk = args
    path = os.path.join(workdir, f"chunk_{idx}.conf")
    with open(path, "w") as f:
        f.write("\n\n".join(chunk) + "\n\n")
    t0 = time.time()
    p = subprocess.run([exe, path], capture_output=True, text=True)
    return idx, p.returncode, p.stdout, time.time() - t0


def parse(stdout):
    """Je Konfiguration: Ring, fortsetzbare Färbungen, D-reduzierbar."""
    out = []
    parts = re.split(r"This has ring-size ", stdout)[1:]
    for part in parts:
        ring = int(part.split(",")[0])
        ext = int(re.search(r"There are (\d+) colourings that extend", part).group(1))
        out.append({"ring": ring, "extend": ext, "d_reducible": "***  D-reducible  ***" in part})
    return out


def main():
    conf, name = sys.argv[1], sys.argv[2]
    procs = min(8, int(sys.argv[3])) if len(sys.argv) > 3 else 8
    blocks = blocks_of(conf)
    # Kopfzeile jeder Konfiguration: Knoten, Ring, fortsetzbare Färbungen, Restmenge.
    headers = [[int(x) for x in b.split("\n")[1].split()[:4]] for b in blocks]
    # Blöcke nach Ring verschränkt verteilen, damit die Prozesse ähnlich lange laufen.
    order = sorted(range(len(blocks)), key=lambda i: -headers[i][1])
    n_chunks = max(procs * 6, 1)
    chunks = [[] for _ in range(n_chunks)]
    index = [[] for _ in range(n_chunks)]
    for pos, i in enumerate(order):
        chunks[pos % n_chunks].append(blocks[i])
        index[pos % n_chunks].append(i)
    t0 = time.time()
    results = [None] * len(blocks)
    failures = []
    with tempfile.TemporaryDirectory() as workdir:
        exe = build(workdir)
        jobs = [(exe, workdir, c, chunks[c]) for c in range(n_chunks) if chunks[c]]
        with ThreadPool(procs) as pool:
            for idx, code, stdout, secs in pool.imap_unordered(run_chunk, jobs):
                res = parse(stdout)
                if code != 0 or len(res) != len(chunks[idx]):
                    failures.append({"chunk": idx, "exit": code, "parsed": len(res), "expected": len(chunks[idx])})
                for i, r in zip(index[idx], res):
                    results[i] = r
    done = [r for r in results if r is not None]
    red = sum(r["d_reducible"] for r in done)
    ring_ok = sum(r is not None and r["ring"] == h[1] for r, h in zip(results, headers))
    ext_known = [(r, h) for r, h in zip(results, headers) if r is not None and h[2] > 0]
    ext_ok = sum(r["extend"] == h[2] for r, h in ext_known)
    by_ring = {}
    for r in done:
        e = by_ring.setdefault(str(r["ring"]), {"count": 0, "d_reducible": 0})
        e["count"] += 1
        e["d_reducible"] += int(r["d_reducible"])
    out = {"list": os.path.basename(conf), "configurations": len(blocks), "processed": len(done),
           "d_reducible": red, "ring_matches_header": ring_ok,
           "header_extension_counts_given": len(ext_known), "header_extension_counts_equal": ext_ok,
           "by_ring": dict(sorted(by_ring.items(), key=lambda kv: int(kv[0]))), "failures": failures,
           "extend": [r["extend"] if r else None for r in results],
           "seconds": round(time.time() - t0, 1), "processes": procs}
    json.dump(out, open(os.path.join(HERE, "..", "results", f"v18_reduce_{name}.json"), "w"))
    print(f"{name}: {len(done)} von {len(blocks)} verarbeitet, {red} D-reduzierbar, "
          f"Kopfwerte gleich: {ext_ok} von {len(ext_known)}, Fehler: {len(failures)}, {out['seconds']} s")


if __name__ == "__main__":
    main()
