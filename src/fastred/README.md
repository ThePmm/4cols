# fastred: schneller Prüfer für D-Reduzierbarkeit

Die C-Bibliothek berechnet zu einer Scheibe die Menge Phi der fortsetzbaren
Ringtypen und die grösste Kempe-konsistente Teilmenge ihres Komplements. Die
Python-Anbindung liegt in `../fastred.py`. Verfahren, Gegenproben und
Laufzeiten stehen in `../../notes/fastred.md`.

## Dateien

| Datei | Inhalt |
|---|---|
| `fastred.c` | Bibliothek |
| `naive.c` | unabhängige, langsame Gegenprobe ohne gemeinsamen Code |
| `Makefile` | `make` baut `libfastred.dylib` (macOS) bzw. `libfastred.so` (Linux) und `naive` |
| `data/rsst_633.conf` | Konfigurationen von Robertson, Sanders, Seymour und Thomas, `anc/unavoidable.conf` aus arXiv:1401.6481 |
| `data/steinberger_2822.conf` | Konfigurationen von Steinberger, `anc/U_2822.conf` aus arXiv:0905.0043 |

`import fastred` übersetzt die Bibliothek selbst, wenn sie fehlt oder älter als
`fastred.c` oder das Makefile ist. Dazu werden Make und ein C11-Compiler
benötigt. Getestet wurde auf macOS mit Clang. Der Linux-Baupfad ist
vorbereitet, auf Linux noch nicht getestet.

Die beiden Listen in `data/` sind lokale Vergleichsdaten. Sie werden für
die Literaturtests separat bezogen. Die [Quellen](../discharge/data/QUELLEN.md)
und die genauen lokalen Dateinamen sind dokumentiert.

## Verwendung

```python
import fastred

fastred.check([("E", 0), ("E", 1), ("C", 2)])
fastred.check_disk(ring, tris)
fastred.check_config(core, gamma)
```

Vor einem `fork` sollte der Elternprozess `fastred.prepare(k1, k2, ...)`
aufrufen. Die Kindprozesse teilen dann die Tabellen und bauen sie nicht selbst.

## Tests

Aus dem Verzeichnis `src` lassen sich die folgenden Tests mit den
mitgelieferten Daten ausführen.

```sh
python3 fastred_test.py closure census franklin errors
python3 fastred_test.py v19
```

Der zweite Aufruf kontrolliert alle 6 929 Konfigurationen und schreibt
`results/fastred_v19.json`. Der Komplettaufruf ohne Argument startet auch
lange Messungen. Die Teile `literature` und `shelling` benötigen die beiden
externen Listen, `disks` und `fork` den lokalen Katalog aus V6.
