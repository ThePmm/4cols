# V23 · Historische Aufträge und Ergebnisse

Diese Dateien dokumentieren die Suche nach Gewichten für die 6 929
Konfigurationen in [s5_kopf.conf](../v19_work/s5_kopf.conf).
Der [heutige Prüfer](../../beweis/LESEN.md) benutzt [parameter.tsv](../../beweis/parameter.tsv)
und berechnet die Zertifikate neu. Die alten Ergebnisdateien sind keine
Eingabe des Beweislaufs.

## Deckung der Suchläufe

[deckung.json](deckung.json) fasst den Stand vom 25. Dezember 2026 zusammen.
33 Auftragsdateien stehen 30 Ergebnisdateien gegenüber. Zu `look`, `rep`
und `stest` gibt es nur Aufträge. Die übrigen Stapel enthalten 7 530
Ergebniszeilen, darunter drei mit `debt = 0` für die Nummern 93, 281 und 5072.
Zu jeder dieser Nummern liegt auch eine erfolgreiche Zeile vor.

Für **alle 6 929 Nummern** gibt es mindestens eine Zeile mit positivem
`debt` und `gain <= (2^(ring-1) - 2) * debt`. Eine blosse Auswertung der
Zeilen kann weder die Preise noch die Bahnsummen verifizieren.

| Datei | Format |
|---|---|
| `*.in` | Eingabelisten der Suche |
| `*.jobs` | `id schritte dämpfung reps`, früher ohne `reps` |
| `*.res` | `id ring schritte dämpfung reps debt gain bahnen erwartet färbungen`, früher ohne `reps` |

7 528 Zeilen stammen aus der frühen Fassung mit neun Ergebnisfeldern.
Die beiden folgenden Nachträge haben das aktuelle Format mit zehn Feldern.

- **Nummer 7** hat Ringlänge 8. Die [expliziten Preise](../../beweis/preise7.txt)
  ergeben `debt = 2` und `gain = 252`. Die Schranke wird im Modell exakt erreicht.
  Siehe [p7.jobs](p7.jobs) und [p7.res](p7.res).
- **Nummer 797** hat Ringlänge 12. Der Auftrag `797 468 24 620` benötigt
  620 Durchgänge in der zweiten Phase. Das Ergebnis mit `debt = 40911` und
  `gain = 80304726` erfüllt die Schranke. Siehe [p797.jobs](p797.jobs)
  und [p797.res](p797.res).

## Nachrechnen aus dem Projektverzeichnis

```sh
python3 beweis/pruefen.py --nummer 7 797
python3 beweis/deckung.py --check
```

Der erste Aufruf berechnet die beiden Sonderfälle neu. Der zweite vergleicht
Aufträge, Ergebnisse, Listendaten und Zusammenfassung. Ohne `--check`
schreibt er `deckung.json` mit aktuellem Zeitstempel neu.

Für einen direkten Aufruf des C++-Programms eignen sich die beiden
Auftragsdateien mit vier Feldern.

```sh
c++ -O3 -ftrapv -std=c++17 beweis/zaehlen.cpp -o zaehlen
./zaehlen results/v19_work/s5_kopf.conf results/v23_work/p7.jobs beweis/preise7.txt
./zaehlen results/v19_work/s5_kopf.conf results/v23_work/p797.jobs beweis/preise7.txt
```

Bei den alten Aufträgen bedeutete die Schrittzahl 0 eine automatische Suche.
Wer sie wiederholt, muss die tatsächliche Schrittzahl aus der Ergebniszeile
einsetzen und als viertes Feld `0` ergänzen. Beispielsweise wird in
`tight15.0` aus `5071 0 90` der Auftrag `5071 292 90 0`. Bei Nummer 7
verwendet der heutige Zähler immer die expliziten Preise.

Der optionale Ausgabepfad nach der Preisdatei dient zum Export berechneter
Preise. Jeder Block beginnt dort mit `id typen`. Die Eingabedatei zu Nummer 7
enthält nur die Werte. Historische Generatoren, Diagnoseprotokolle und
kompilierte Zwischenstände sind nicht Teil der Auslieferung.
