# fastred: schneller Prüfer für D-Reduzierbarkeit

## Zweck

`fastred` prüft, ob eine Scheibe D-reduzierbar ist. Eine Scheibe ist eine
Fast-Triangulierung mit einem Ring der Länge k. Das Werkzeug ersetzt
`ringlib.run_ops` und `ringlib.largest_consistent_subset` für Ringe, die für die
Python-Fassung zu gross sind. Die Rechnung läuft in C, die Anbindung in Python.

Die Scheibe mit Ring 12 aus V6 (Knoten vom Grad 6 mit sechs Nachbarn vom Grad 6)
braucht 0.8 ms. Der Lauf in V6 brauchte 38 s, allerdings mit einer anderen
Berechnung von Phi und inklusive Aufbau der Bahnen. Ring 16 braucht im Median
106 ms.

## Algorithmus

### Darstellung der Färbungen

Eine Ringfärbung besteht aus zwei Bitebenen a und b. Die Farbe ist a + 2b. Die
24 Farbpermutationen sind dann genau die affinen Abbildungen von F_2². Das
Kanonisieren nach erstem Auftreten braucht deshalb nur wenige Wortoperationen
und keine Schleife über den Ring.

### Phi

- Der E-Schritt gibt dem neuen Ringknoten jede zulässige Farbe. Dabei entstehen
  nur dann Duplikate, wenn der Ring zwei Farben nutzt. Diesen Fall behandelt der
  Code getrennt.
- Der C-Schritt behält die Zustände mit verschiedenen Farben an den Nachbarn der
  Ecke, entfernt die Ecke und kanonisiert neu. Eine Bitmenge entfernt
  Duplikate. Ihr Index ist die Folge der Farbdifferenzen, gelesen als Zahl zur
  Basis 3. Sie hat 3^(k−2) Plätze.

### Kempe-Hülle

Eine Färbung und eine Farbpaarung ergeben ein Klassenwort mit 2m Läufen und ein
Bit pro Lauf. Das Bit legt den ganzen Lauf fest, weil die beiden Farben einer
Klasse innerhalb eines Laufs abwechseln.

Ein Blocktausch kippt die Bits aller Läufe eines Blocks. Alle geraden oder alle
ungeraden Läufe zu kippen ist eine Farbpermutation. Die Bits der Läufe 0 und 1
sind deshalb auf 0 normiert. Pro Klassenwort bleiben 4^(m−1) Bitvektoren.

Die Farbpermutationen führen jede der drei Paarungen in die Paarung {01|23}
über. Es genügt deshalb eine Schleife über die Klassenwörter mit w[0] = 0. Jede
Kombination aus Typ und Paarung mit mindestens zwei Läufen kommt dort vor.

Die Bahnen einer Kettenstruktur sind die Nebenklassen eines Unterraums der
Dimension m−1. Die lebendigen Bahnen einer Struktur ergeben sich mit m−1
Schritten der Form g(x) := g(x) & g(x ⊕ v). Dabei läuft v über die Bitvektoren
der freien Blöcke. Jeder Schritt verarbeitet 64 Bitvektoren pro Maschinenwort.
Ein Typ überlebt, wenn er für jede Paarung in mindestens einer lebendigen Bahn
liegt.

Eine Queue enthält die Klassenwörter, deren Menge sich seit der letzten Rechnung
geändert hat. Fällt ein Typ weg, kommen seine höchstens drei Klassenwörter in
die Queue. Die Reihenfolge ändert das Ergebnis nicht, weil die Restmenge der
grösste Fixpunkt eines monotonen Operators ist.

### Schälfolge

`check_disk` ruft zuerst `v6_disks.shelling_ops` auf. Die Zwischenringe dieser
Funktion sind für grosse Ringe oft zu lang. Mit der Grenze 18 scheitert sie an
160 der 633 Konfigurationen von Robertson, Sanders, Seymour und Thomas und an
1460 der 2822 von Steinberger.

Liegt der Zwischenring über max(12, k), sucht deshalb ein Beam Search in
`fastred.py` eine zweite Folge. Verwendet wird die Folge mit dem kleineren
geschätzten Aufwand. Damit ist der Zwischenring in 3417 der 3455
Konfigurationen genau um 1 länger als der Endring. In den übrigen 38 Fällen
sind es 2 bis 4. Die Zahlen stammen aus dem Teil `shelling` der Tests.

## Schnittstelle

| Aufruf | Eingabe |
|---|---|
| `fastred.check(ops)` | Schälfolge wie in `ringlib.run_ops` |
| `fastred.check_disk(ring, tris)` | Ringliste und Dreiecksliste |
| `fastred.check_config(core, gamma)` | Kern und Sollgrade aus `configs.py` |
| `fastred.largest_consistent_subset(k, mask)` | beliebige Typmenge als bool-Array |
| `fastred.prepare(k1, k2, ...)` | Ringgrössen, deren Tabellen aufgebaut werden |

Die drei Prüffunktionen geben ein dict zurück:

- `k`, `types`, `phi`, `d_reducible` und `rest` sind die Ergebnisse. `phi` und
  `rest` sind Anzahlen.
- `seconds`, `seconds_phi` und `seconds_kempe` sind die Laufzeiten in C. Der
  Aufbau der Tabellen und die Suche nach der Schälfolge zählen nicht dazu.
- `peak_ring` ist der längste Zwischenring, `peak_states` die grösste
  Zustandsmenge.
- `words_processed` zählt die gerechneten Klassenwörter.
- `rest_mask` und `phi_mask` kommen mit `want_rest=True` und `want_phi=True`
  dazu. Sie sind bool-Arrays in der Reihenfolge von `ringlib.ring_types`.
- `ops` enthält bei `check_disk` und `check_config` die verwendete Schälfolge.

Bei `check_disk` beziehen sich die Mengen auf die Reihenfolge des übergebenen
Rings. Ungültige Eingaben lösen einen `ValueError` aus.

Die Bibliothek wird über ctypes geladen und beim ersten Import übersetzt, wenn
sie fehlt oder veraltet ist. Die Tabellen sind nach dem Aufbau unveränderlich.
Für `multiprocessing` mit fork sollte der Elternprozess `prepare` aufrufen. Die
Kindprozesse teilen dann den Speicher.

## Gegenproben

Alle Zahlen stammen aus `python3 fastred_test.py`. Es gab keine Abweichung.

| Teil | Referenz | Umfang | Verglichen |
|---|---|---|---|
| `types` | `ringlib.ring_types` bis k = 13, Lemma von Burnside bis k = 18 | 16 Ringgrössen | Typenzahl |
| `closure` | `ringlib.largest_consistent_subset` | 360 Zufallsmengen, Ring 4 bis 9 | Restmenge als Menge |
| `census` | `results/v2_census.json` | 3210 Konfigurationen, Ring 5 bis 10 | \|Phi\|, Reduzierbarkeit, Rest |
| `disks` | `results/v6_disks.json` | 14717 verschiedene Schälfolgen, Ring 5 bis 11 | \|Phi\|, Reduzierbarkeit, Rest |
| `franklin` | `results/v6_franklin.json` | Ring 12 | 22144 Typen, \|Phi\| = 2756, Rest 14061 |
| `literature` | Kopfzeilen der veröffentlichten Dateien | 633 + 2822 Konfigurationen, Ring 6 bis 16 | \|Phi\| und Rest |
| `shelling` | keine | 3455 Konfigurationen | Länge der Zwischenringe |
| `naive` | `src/fastred/naive.c` | 100 Zufallsscheiben, Ring 11 bis 16 | \|Phi\|, Rest, Hash der Restmenge |
| `fork` | `results/v6_disks.json` | 1604 Scheiben in 16 Prozessen | \|Phi\| und Rest |
| `errors` | keine | 8 ungültige Eingaben | `ValueError` |

Ergänzungen zu einzelnen Teilen:

- `census` vergleicht für die 430 Konfigurationen bis Ring 8 auch die Mengen
  selbst. `disks` vergleicht Phi für 200 Schälfolgen als Menge.
- `naive.c` überträgt die Definitionen aus `ringlib.py` direkt und teilt keinen
  Code mit `fastred.c`. Die 100 Scheiben verteilen sich auf Ring 11 bis 16 mit
  30, 30, 20, 10, 6 und 4 Stück. Bei Ring 15 und 16 ist keine davon
  D-reduzierbar.
- `fork` prüft beide Fälle: Tabellen vor dem fork gebaut und Tabellen in jedem
  Kindprozess gebaut.

### Typenzahlen

Das Lemma von Burnside gibt (3^k + 3·(−1)^k + 6·(1 + (−1)^k)) / 24 Typen. Der
letzte Summand zählt die Färbungen, die eine der sechs Transpositionen fest
lässt. Alle übrigen Permutationen ausser der Identität haben keine Fixpunkte.

| k | 12 | 13 | 14 | 15 | 16 | 17 | 18 |
|---|---|---|---|---|---|---|---|
| Typen | 22144 | 66430 | 199291 | 597871 | 1793614 | 5380840 | 16142521 |

### Kontrollfälle aus der Literatur

Beide Listen stammen aus den Zusatzdateien der arXiv-Einträge. Sie liegen
unverändert in `src/fastred/data/`. Die Kopfzeile jeder Konfiguration nennt
|Phi| und die Grösse der Restmenge.

- Robertson, Sanders, Seymour und Thomas (arXiv:1401.6481): 633
  Konfigurationen mit Ring 6 bis 14. 249 sind D-reduzierbar. Die übrigen haben
  eine nichtleere Restmenge, deren Grösse in allen Fällen übereinstimmt.
- Steinberger (arXiv:0905.0043): 2822 Konfigurationen mit Ring 6 bis 16. Alle
  sind D-reduzierbar, wie im Titel der Arbeit angegeben. 161 davon haben
  Ring 16.

## Laufzeiten

Gemessen mit `python3 fastred_test.py bench` auf einem Apple M5 Max, ein
Prozess. Auf dem Rechner liefen gleichzeitig andere Programme. Pro Ringgrösse
sind es 60 zufällige Scheiben aus Triangulierungen mit Minimalgrad 5. Die Zahl
der inneren Knoten liegt zwischen k − 6 und k. Alle Zeiten sind Millisekunden
pro Scheibe.

| k | Phi, Median | Hülle, Median | C gesamt, Median | C gesamt, Maximum | `check_disk`, Median | Tabellen, einmalig |
|---|---|---|---|---|---|---|
| 10 | 0.02 | 0.04 | 0.06 | 0.14 | 0.17 | unter 1 |
| 11 | 0.05 | 0.14 | 0.20 | 0.49 | 1.35 | unter 1 |
| 12 | 0.17 | 0.66 | 0.78 | 1.45 | 2.51 | 1 |
| 13 | 0.39 | 2.10 | 2.51 | 4.18 | 4.49 | 2 |
| 14 | 0.95 | 6.62 | 7.87 | 14.66 | 10.09 | 5 |
| 15 | 2.59 | 26.98 | 30.06 | 72.55 | 32.77 | 19 |
| 16 | 6.31 | 95.77 | 105.70 | 321.69 | 108.60 | 47 |

`check_disk` enthält zusätzlich die Prüfung der Eingabe und die Suche nach der
Schälfolge. Bis Ring 13 macht dieser Python-Anteil einen grossen Teil der Zeit
aus. Wer viele Varianten derselben Scheibe prüft, sollte die Schälfolge
wiederverwenden und `check` aufrufen.

Die D-reduzierbaren Konfigurationen von Steinberger brauchen im Median länger
als die Zufallsscheiben. Bei Ring 14 sind es im Median 12 ms und
höchstens 26 ms. Bei Ring 16 sind es im Median 175 ms und höchstens 325 ms.

## Grenzen

- Endring und Zwischenringe dürfen höchstens 18 lang sein (`fastred.K_MAX`).
- Für Ring 17 und 18 sind nur die Typenzahlen und der Aufbau der Tabellen
  geprüft. Die Ergebnisse von Phi und Hülle haben dort keine Referenz.
- Die Tabellen brauchen rund 24 Byte pro Typ. Das sind rund 43 MB für Ring 16
  und rund 390 MB für Ring 18.
- `check_disk` setzt einen einfachen Graphen voraus, in dem jedes Dreieck durch
  seine drei Knoten bestimmt ist. Scheiben mit Mehrfachkanten lassen sich nur
  als Schälfolge prüfen.
- Während der Suche nach der Schälfolge ändert `shelling` vorübergehend
  `v6_disks.K_WORK_MAX`. Der Aufruf aus mehreren Threads desselben Prozesses ist
  deshalb nicht vorgesehen. Mehrere Prozesse stören sich nicht.
- C-Reduzierbarkeit wird nicht geprüft. Eine Restmenge grösser als 0 bedeutet
  nur, dass die Scheibe nicht D-reduzierbar ist.
- Das Makefile setzt macOS mit `clang` voraus.

## Dateien

- `src/fastred.py`, `src/fastred_test.py`
- `src/fastred/fastred.c`, `src/fastred/naive.c`, `src/fastred/Makefile`,
  `src/fastred/README.md`
- `src/fastred/data/rsst_633.conf`, `src/fastred/data/steinberger_2822.conf`
- `results/fastred_*.json`
