# Reproduktion und historische Experimente

Für den eigentlichen Beweislauf genügt die [Prüfanleitung](../beweis/LESEN.md).
Die Suche nach den Konfigurationen und die Programme der älteren Arbeiten
müssen dafür nicht laufen.

## Zusätzliche Werkzeuge

Die folgenden Befehle gelten im Projektverzeichnis. Getestet wurde auf
macOS mit Apple Silicon, Python 3.14.5, Apple Clang 21 und Make. Für die
Experimente und den Satz der Beweisschrift gibt es eine optionale Paketliste.

```sh
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -m pytest -q
```

Im Referenzlauf kamen NumPy 2.4.5, SciPy 1.18.0, NetworkX 3.6.1,
Matplotlib 3.11.0, PyMuPDF 1.28.0, markdown-it-py 4.2.0 und pytest 9.1.0
zum Einsatz. Das sind Vergleichsversionen. Für den Prüfer selbst werden
keine dieser Bibliotheken importiert. Ein Test für Grad 12 wird bei
fehlender Regeldatei als übersprungen ausgewiesen.

### Daten und Gegenproben

| Aufruf aus dem Projektverzeichnis | Was kontrolliert wird |
|---|---|
| `python3 src/fastred_test.py v19` | Erneute D-Reduzierbarkeitsprüfung aller 6 929 Kerne, mit Vergleich der Kopfwerte, ohne Fremddateien |
| `python3 src/v23_bilder.py --check` | Erzeugt 11 791 Bilder aus den Fallbäumen und vergleicht sie mit `bilder.txt`. Braucht die vorbereiteten Regeln und Clang |
| `python3 src/v19_nachpruefung.py --jobs 4` | Acht historische Fallbäume und 6 929 Kerne mit [separat bezogenen Programmen](../src/discharge/data/QUELLEN.md) |
| `python3 beweis/zaehlen_lp.py pruefen 7 preise7.txt` | Unabhängiger Aufbau der Bahnen für Kern 7. Relative Preisdateien werden im Ordner `beweis/` gesucht |
| `python3 src/v22_fuenfeck.py` | Fünfeckidentität für alle vier positiven Fälle aus V22 A |

Die [V19-Gegenprobe](../results/v19_gegenprobe.json) benutzt
`discharge.c` im Original und die V18-Feldgrössen für `reduce.c`.
Der [historische Lauf](../results/v19_nachpruefung.json) bleibt separat.
Die Suchergebnisse in [v23_work](../results/v23_work/README.md) erklären
die Parameterwahl. Der heutige Prüfer berechnet die Zertifikate selbst.

### Abbildungen, Text und Archiv

```sh
python3 src/v23_visualisierung.py --check
node src/test_visualisierung.cjs
python3 src/v21_v22_figuren.py
python3 src/v23_satz.py
python3 src/v23_paket.py
python3 src/v23_paket.py --nur-pruefer
```

- Die erste Zeile vergleicht den Katalog im Atlas mit Liste und Parametern.
  Ohne `--check` schreibt sie `visualisierung/daten.js` neu. Nur der zweite
  Befehl braucht Node.js. Er prüft die 31 Randtypen, alle Beispielfärbungen
  und die Einbettungen. Für das Betrachten genügt ein Browser.
- Die Grafiken zum Verlauf entstehen aus dem [V21-Protokoll](../results/v21_work/t1/log.txt)
  und [V22 B](../results/v22_staerker.json). Die vier Zeichnungen im
  Beweistext lassen sich mit `python3 src/v23_abbildungen.py` neu setzen.
- `v23_satz.py` setzt [Beweis.md](../beweis/Beweis.md) als HTML und PDF.
  `v23_paket.py` baut `Vierfarbenbeweis.zip` oder das kleine
  `results/v23_work/pruefer.zip`. Mit `--ziel` kann man einen anderen
  Ausgabepfad angeben. Beide Archive enthalten eine Prüfsummenliste,
  die MIT-Lizenz und die Hinweise zu CC BY 4.0. Im grossen Paket liegen
  zusätzlich die Schrifthinweise zum PDF. Die externe Basisregeldatei
  wird separat bezogen.

## Historische Aufrufe

Diese Übersicht dokumentiert die damalige Reihenfolge. Jeder Skriptname
steht für einen Aufruf mit `python3` aus dem Ordner `src/`. Die Rezepte
schreiben Ergebnisse in den Projektbaum. Bei Bedarf in einer Kopie arbeiten.

Einige Suchstufen bauen auf grossen lokalen Zwischenständen und
[externen Dateien](../src/discharge/data/QUELLEN.md) auf. Besonders V17 bis
V21 lassen sich deshalb aus dem veröffentlichten Umfang nicht an jeder
Stelle wiederaufnehmen. V21 ist im [Rundenprotokoll](v21.md) dokumentiert.

| Versuch | Thema | Aufrufe in dieser Reihenfolge |
|---|---|---|
| Grundlage | Gegenproben der Bibliothek | `python3 test_ringlib.py`, `python3 configs.py`, `python3 triangulations.py` |
| V1 | Kempes Fehlschluss | `v1_messung.py`, `v1_minimal.py`, `v1_test.py`, `v1_tabelle.py`, `v1_figuren.py` |
| V2 | Zensus kleiner Konfigurationen | `v2_census.py`, `v2_analysis.py`, `v2_checks.py`, `v2_figures.py` |
| V3 | Invariante und Antichain | `v3_run.py 7 9`, `v3_parallel.py 10 570 12 elide`, `v3_extra.py full8 420`, `v3_extra.py consistent6`, `v3_extra.py structure`, `v3_figures.py` |
| V4 | Zählkegel und LP | `v4_validate.py`, `v4_structure.py`, `v4_reducibility.py`, `v4_reducibility_k10.py`, `v4_pseudo.py`, `v4_gap.py`, `v4_rays.py`, `v4_ringthm.py`, `v4_figures.py` |
| V5 | LP-Discharging | `v5_run.py`, `v5_check_fans.py`, `v5_check_samples.py`, `v5_figures.py` |
| V6 | Separator und ganze Scheiben | `v6_disks.py`, `v6_report.py`, `v6_franklin.py` |
| V7 | Zählstatistik | `v7_check.py`, `v7_sample.py`, `v7_geodesic.py`, `v7_anneal.py`, `v7_bound.py`, `v7_kempe.py`, `v7_parity.py`, `v7_analyse.py`, `v7_plots.py` |
| V8 | Gegenprobe der Ungleichung | `v8_ratio.py` |
| V9 | Innerer Kegel | `v9_inner_cone.py 12 8 4,5,6`, `v9_inner_cone.py 16 8 4,5`, `v9_family.py` |
| V10 | Induktionstest | `v10_induktiv.py 7` |
| V11 | Schrittweise Fassung der Ungleichung | `v11_stufen.py 13`, `v11_figur.py` |
| Prüfer | D-Reduzierbarkeit bis Ring 18 in C | `fastred_test.py closure census franklin errors`, `fastred_test.py v19` |
| V12 | LP mit Paarmustern und Orakel | `v12_run.py --oracle fastred 6 7 8 9 10 11 12`, `v12_run.py --oracle fastred 13 14 15 16`, `v12_run.py --oracle fastred --published 9 10 11 12`, `v12_checks.py`, `v12_floor.py`, `v12_nachrechnung.py`, `v12_figures.py` |
| V13 | Flache Konfigurationen | `v13_flach.py`, `v13_figur.py` |
| V14 | Grosse Naben mit genauem Grad | `v14_run.py --variant own 9 10 11 12 14 16`, ebenso mit `own4`, `pub` und `nobig`, dann `v14_checks.py`, `v14_floor.py own 16`, `v14_floor.py pub 16`, `v14_bigonly.py`, `v14_figures.py` |
| V15 | Konsistenz über ganze Sterne | `v15_run.py a own`, `v15_run.py a pub`, `v15_run.py b own`, `v15_run.py b pub`, `v15_run_c.py own`, `v15_run_c.py pub`, `v15_checks.py`, `v15_floor.py`, `v15_nachrechnung.py`, `v15_figures.py`, `v15_uebersicht.py` |
| V16 | Untere Schranke für das Stern-Modell | `v16_grossnachbarn.py own 16`, `v16_grossnachbarn.py pub 16`, `v16_nachpruefung.py`, `v15_uebersicht.py` |
| V17 | Automatischer Prüfer für die Unvermeidbarkeit | `v17_m1.py`, `v17_prove.py 5 6 7 8 9 10 11 --tag m3`, `v17_m4.py runde1`, `v17_m4.py runde2`, `v17_m4.py pruefen fastred`, `v17_m4.py pruefen naive 0 14`, `v17_negativ.py`, `v17_gegenprobe.py`, `v17_figur.py` |
| V18 | Prüfung mit den veröffentlichten Programmen | `v18_kopfwerte.py ../results/v17_work/m4/U_prime.conf ../results/v18_work/U_prime_kopf.conf`, `v18_reduce.py ../results/v18_work/U_prime_kopf.conf uprime 8`, `v18_ring.py 15 runde1`, `v18_offen.py ../results/v18_ring15.json 7`, `v18_figur.py` |
| V19 | Eigene Regeln für Ring bis 15 | Schlussprüfung: `v19_final.py s5 runde2`, `v19_nachpruefung.py`, `v19_regelform.py`, `v19_entladung.py 25 80`, `v19_figur.py`, `v19_ringe.py`. Die Regelsuche selbst ist nicht deterministisch, die Aufrufe stehen in `notes/v19.md`. |
| V20 | Versuch mit Ring bis 14 | Nachprüfung der geschlossenen Grade: `v20_nachpruefung.py`. Die Aufrufe der Regelsuche stehen in `notes/v20.md`. |
| V21 | Regelgewichte für Ring bis 14 | [Protokoll und Programme](v21.md) |
| V22 | Zählungleichung als stärkere Induktionsvoraussetzung | `v22_staerker.py 7 7`, `v22_dualitaet.py 7 7`, `v22_nachrechnung.py`, `v22_einzelfall.py`, `v22_fuenfeck.py` |
| V23 | Zählung und Entladung | [Prüfanleitung](../beweis/LESEN.md) und die Gegenproben oben |
| Bericht | Titelbild und Erklärgrafik | `hero_map.py`, `v0_operatoren.py` |

## Speicherbedarf

V3, V4, V7, V12, V14 und V15 können lange rechnen und mehrere Prozesse
starten. Bei V15 führte ein historischer Lauf mit etwa 180 GB
Gesamtbedarf zu einem Neustart. Einzelne Fälle zuerst messen und parallel
laufende Suchprozesse an den verfügbaren Speicher anpassen.

`src/speicherwache.py` ist ein separates macOS-Hilfsprogramm. Es kann bei
Speicher- oder Plattenknappheit **alle erkannten Python-Prozesse mit
Arbeitsverzeichnis im Projekt beenden**. Es gehört zu keinem Prüfaufruf.
