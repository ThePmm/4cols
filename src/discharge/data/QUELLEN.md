# Externe Programme, Regeln und Konfigurationslisten

Dieser Ordner enthält im öffentlichen Quellstand nur diese Quellenangabe.
Die Originaldateien können lokal ergänzt werden. Die Git-Ausschlüsse und der
ZIP-Bau trennen sie von den Prüfdaten des Projekts.

## Für die vollständige Rechnung in V23

Benötigt wird **eine** Datei aus John Steinbergers
[An unavoidable set of D-reducible configurations, Version 3](https://arxiv.org/abs/0905.0043v3).
Unter „Ancillary files“ liegt [L_42](https://arxiv.org/src/0905.0043v3/anc/L_42)
mit den 42 Basisregeln. Im Projektverzeichnis genügt einer der folgenden Aufrufe.

```sh
python3 beweis/vorbereiten.py --download
python3 beweis/vorbereiten.py /pfad/zu/L_42
python3 beweis/vorbereiten.py /pfad/zum/arxiv-quellarchiv.tar.gz
```

Ohne Argument sucht das Programm hier nach `steinberger_L_42`. Im
Quellarchiv liest es nur `anc/L_42`. Die [Vorlage](../../../beweis/regeln-v19.txt)
enthält die 93 zusätzlichen Regeln aus V19 und eine Einfügemarke. Die lokal
erzeugte Datei `src/discharge/v19_regeln_ring15` enthält 87 orientierte Einträge
aus der Basis und 185 aus der Ergänzung. Einzeldatei und zusammengesetzte
Datei werden anhand von SHA-256 geprüft, jeweils mit LF als Zeilenende.

| Eingabe | SHA-256 |
|---|---|
| `L_42` | `a66cb6274385dcd3867365e1ec5db39ca0dbb0063e996f2d2c8595dd2b0293e2` |
| `v19_regeln_ring15` | `aebef6b91ad05c6215e385b770838e98c604a99297ad1285fedb001e464d52dc` |

## Für die zusätzliche Referenzprüfung von V19

Diese Programme sind für den [V23-Prüfer](../../../beweis/LESEN.md) entbehrlich.
Die beiden C-Dateien von Robertson, Sanders, Seymour und Thomas in der
Fassung von Steinberger liegen im selben arXiv-Paket. Für die Gegenprobe
hier unter den folgenden Namen ablegen.

| arXiv-Datei | Lokaler Name | SHA-256 der Originalfassung |
|---|---|---|
| [discharge.c](https://arxiv.org/src/0905.0043v3/anc/discharge.c) | `steinberger_discharge.c` | `2290f36b23517c4dd0541fa3ea8447ce8e571065221b4ef4ed8da2dca8fa5389` |
| [reduce.c](https://arxiv.org/src/0905.0043v3/anc/reduce.c) | `steinberger_reduce.c` | `ed05d07993cac7465d409873e993f9dc1e9fa3ba2de9ee2d7518905c1f8d33e9` |

Nach der Regelvorbereitung startet `python3 src/v19_nachpruefung.py --jobs 4`
die Gegenprobe. Sie benötigt Clang. Die acht Teillisten entstehen aus
[gradlisten.json](../../../results/v19_work/gradlisten.json) und
[s5_kopf.conf](../../../results/v19_work/s5_kopf.conf). Für `reduce.c`
erzeugt [v18_reduce.py](../../v18_reduce.py) eine temporäre Kopie mit
grösseren Feldern und einer längeren Ausgabetabelle. Sie wird mit
`-funsigned-char` übersetzt. Die Originale bleiben unverändert.

Die Kopfzeilen der beiden Programme enthalten einen Copyright-Vermerk
und eine Erlaubnis zur wissenschaftlichen Nutzung. Das Projekt verteilt
weder die Programme noch die lokal erzeugte Kopie oder die Basisregeln.

## Weitere historische Arbeitsdateien

- Aus demselben Steinberger-Paket stammen `steinberger_README`,
  `steinberger_p5_2822` bis `steinberger_p11_2822`, die Aufsatzquelle und
  `anc/U_2822.conf`. Letztere wird für den Literaturvergleich als
  `src/fastred/data/steinberger_2822.conf` abgelegt.
- Die zweite Vergleichsliste ist `anc/unavoidable.conf` aus
  [Reducibility in the Four-Color Theorem](https://arxiv.org/abs/1401.6481).
  Der lokale Dateiname lautet `src/fastred/data/rsst_633.conf`.
- `rsst_discharge.c`, `rsst_rules` und `rsst_present7` bis `rsst_present11`
  stammen aus der Programmsammlung von Robertson, Sanders, Seymour und Thomas
  zu [Discharging cartwheels](https://arxiv.org/abs/1401.6485). Das lokale
  Arbeitsverzeichnis `papers/` enthält Aufsatzquellen und Archive.

Die Herleitung und der Vergleich der eigenen Liste mit den älteren Listen
stehen in den [Notizen zu V19](../../../notes/v19.md).
