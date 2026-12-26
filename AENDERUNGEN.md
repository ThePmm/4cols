# Änderungsnachweis

## 26. Dezember 2026 · GitHub Pages und Rollen bei der Entwicklung

- Der Auftraggeber bat zuerst **Claude Fable 5.2** (Anthropic), 4cols zu
  entwickeln. **Claude Opus 5.6** (Anthropic) und **OpenAI Codex** (auf
  Basis von GPT-6) führten die Arbeit fort. Die KI-Modelle erarbeiteten
  die mathematischen Argumente, programmierten die Prüfungen, führten die
  Rechnungen aus und verfassten die Texte. Die beiden READMEs, der Bericht,
  das Manuskript, beide Prüfanleitungen und der Atlas machen diese Rollen
  deutlich. Der Bericht dokumentiert auch zehn weitere KI-Agenten.
- Die [englische Startseite](index.html) zeigt dieselbe Konfiguration als
  Karte und als Graph. Die Seite bestimmt die Nachbarschaften aus den
  gemeinsamen Grenzen der zehn Flächen. Ein Farbwechsel an Region 5
  wechselt zwischen einer eindeutigen und einer unmöglichen Füllung.
  Ohne JavaScript bleiben die farbige Karte und alle Verweise sichtbar.
- Der Atlas ist auf [Englisch](visualisierung/en.html) und
  [Deutsch](visualisierung/index.html) verfügbar. Beide Fassungen nutzen
  dieselbe Programmlogik und denselben Katalog. Die bisherigen Adressen
  bleiben erhalten. Die Startseite, die Atlasfassungen, das Manuskript
  und der Bericht sind miteinander verlinkt.
- GitHub Pages kann die statischen Dateien direkt aus dem Projektverzeichnis
  ausliefern. Die leere Datei `.nojekyll` lässt den Jekyll-Schritt entfallen.
  Ein [Vorschaubild](site/preview.png) ergänzt die Angaben zum Teilen der
  Website. Zum lokalen Lesen genügt das Öffnen der Datei `index.html`.
- Die [Druckfassung](beweis/Vierfarbenbeweis.pdf) und die zwei
  eigenständigen Prüfpakete wurden neu gebaut. Im PDF änderte sich
  nur die erste Seite. Prüfroutinen und mathematische Daten blieben
  unverändert.

**Kontrolle.** Die [neuen Tests](src/test_seiten.py) vergleichen die Karte
mit den 21 Kanten der ersten Konfiguration, zählen die beiden Fälle direkt
nach und prüfen die lokalen Verweise und Sprachfassungen. Alle 28 Tests mit
pytest bestanden. Die Katalogprüfung und der Test aller 6 929 Zeichnungen
bestanden ebenfalls. Die interaktiven Elemente wurden mit simuliertem
Browser-DOM unter dem Pfad `/4cols/` geprüft. Ein vollständiger Layouttest in
Chromium und WebKit war in der Testumgebung nicht möglich.

## 26. Dezember 2026 · Englischer Titel, KI-Hinweise und Lizenzen

- **4cols – A Computational Exploration of the Four-Color Theorem** ist
  der Projekttitel. Die [englische README](README.md) ist der Einstieg im Repository.
  Die [deutsche Fassung](README.de.md) bleibt direkt erreichbar. Beide
  zeigen den Sechserring mit [englischer](figures/v23_farbwechsel.en.svg)
  bzw. [deutscher](figures/v23_farbwechsel.svg) Beschriftung.
- Die beiden READMEs geben Auskunft über den Einsatz von KI. Der
  [Bericht](bericht/index.html) nennt auch die zehn weiteren KI-Agenten.
  Die spätere Präzisierung der Rollen ist oben vermerkt.
- Der Hinweis auf den KI-Einsatz steht auch im [Atlas](visualisierung/index.html),
  im [Manuskript](beweis/Beweis.md) und in beiden Prüfanleitungen.
  Der deutsche Titel *Vier Farben durch lokale Zählung* bleibt der Titel
  der Ausarbeitung. Im [PDF](beweis/Vierfarbenbeweis.pdf) haben sich nur
  die erste Seite und die letzte Seite mit dem Lizenzhinweis geändert.
- Für den eigenen Code gilt die [MIT-Lizenz](LICENSE), für eigene Texte,
  Abbildungen, Forschungsdaten und Zertifikate [CC BY 4.0](LICENSE-CONTENT.md).
  Die Namensangabe lautet **4cols contributors**. Fremdmaterial behält
  seine jeweiligen Bedingungen. Die [Schrifthinweise](third-party/DejaVu.txt)
  betreffen die im PDF eingebetteten DejaVu-Schriften.
- Beide [Prüfpakete](src/v23_paket.py) enthalten die Lizenzen sowie
  [englische](beweis/README.md) und [deutsche](beweis/LESEN.md) Anleitungen.
  Das grosse Paket enthält zusätzlich die Schrifthinweise.
  Ein neuer [Pakettest](src/test_werkzeuge.py) prüft diese Zuordnung.

**Kontrolle dieser Überarbeitung.** Alle 26 Tests mit pytest bestanden.
Für beide frisch entpackten Prüfpakete stimmten die Prüfsummen.
Die Beispiele 1, 7 und 797, die Vorbereitung mit der lokalen Datei
`L_42`, die Kurzprüfung und alle zehn eigenständigen Tests liefen in beiden
Paketen erfolgreich. Katalog, Färbungen und Einbettungen aller 6 929
Konfigurationen wurden erneut geprüft. Die mathematischen Prüfroutinen
und die Belegdaten blieben unverändert. Die unten dokumentierten beiden
vollständigen Läufe stammen aus der vorherigen Überarbeitung.

## 26. Dezember 2026 · Vorbereitung für eine Veröffentlichung

Ausgangspunkt war ein lokaler Projektordner ohne Git-Historie.
Die Überarbeitung und die folgenden Kontrollen erfolgten mit OpenAI Codex.
Der bereinigte Quellstand umfasst 45 bearbeitete und 29 neue Dateien.
Keine vorhandene Datei wurde gelöscht.
Die Konfigurationsliste, die Fallbäume, die Preise und die mathematische
Rechnung des C++-Prüfers blieben unverändert.

### Inhaltliche Korrekturen

| Bereich | Änderung und Auswirkung |
|---|---|
| [V22 A](notes/v22.md) | Die Normierungszeile in [v22_dualitaet.py](src/v22_dualitaet.py) gewichtete nach dem ersten Zählvektor auch Hilfsvariablen. Jetzt gilt für die beiden Zählvektoren `mult · (a + b) = 1`. Die Hilfsvariablen haben Gewicht null. Das Programm prüft die Normierung nach dem Lösen. |
| [V22-Ergebnisse](results/v22_dualitaet.json) | Alle 432 Optimierungen wurden neu gerechnet. 394 Minima änderten sich um mehr als 10⁻⁷. **Keine Ausschlussentscheidung änderte sich.** Die drei Varianten ohne entartete Füllungen schliessen weiterhin dieselben 4 von 54 Konfigurationen aus. |
| [V22-Ausgaben](src/v22_staerker.py) | Beide Hauptskripte schreiben fertige Ergebnisse in einem Schritt. Andere Grenzen als 7 und 7 erhalten eigene Dateinamen. Fehler des LP-Lösers brechen den Lauf ab. |
| [V21](notes/v21.md) | Der Abgleich mit dem [Log](results/v21_work/t1/log.txt) belegt über 4 000 neue Funde bei Grad 7 in **35 von 46** abgeschlossenen Runden. Die frühere Zusammenfassung sprach von jeder Runde. Gefundene und übernommene Fälle sind getrennt. |
| [Beweistext](beweis/Beweis.md) | Präzisiert, welche Kantenmenge im Bahnenargument fest bleibt. Abschnitt 18 nennt die Regelvorbereitung und den vollständigen Aufruf. HTML und PDF wurden neu gesetzt. |

### Einstieg und Visualisierung

- Die [Projektübersicht](README.md) führt zu Beweis, Ergebnissen und
  Versuchsprotokollen. Die ausführliche Befehlstabelle steht jetzt in den
  [Reproduktionsnotizen](notes/reproduktion.md). Die [Fortsetzung](notes/fortsetzung.md)
  enthält die offenen mathematischen Fragen.
- Der [interaktive Atlas](visualisierung/index.html) zeigt den Wechsel an
  Ecke 5, zählt für jeden der 31 Randtypen die möglichen Füllungen und
  zeichnet alle 6 929 Konfigurationen. Farben sind zusätzlich mit Ziffern
  beschriftet. Die Seite lädt keine externen Ressourcen.
- [v23_visualisierung.py](src/v23_visualisierung.py) erzeugt den Katalog
  aus den Nachbarlisten und der Parametertabelle. Die Geometrie und die
  Beispielfärbung berechnet der Browser. Die [Vorschau](figures/v23_farbwechsel.svg)
  lässt sich auch ohne JavaScript lesen.
- Der [Bericht](bericht/index.html) hat einen Nachtrag zu V21–V23. Die
  [Regelsuche](figures/v21_verlauf.svg) und der [Schwellenvergleich](figures/v22_schranke.svg)
  entstehen mit [v21_v22_figuren.py](src/v21_v22_figuren.py). Der
  [Literaturüberblick](notes/literatur.md) berücksichtigt eine Folgearbeit
  zur linearen Laufzeit vom Oktober 2026.

### Prüfdaten, Programme und Pakete

- [vorbereiten.py](beweis/vorbereiten.py) setzt die separat bezogene
  Basisdatei `L_42` und die [93 Ergänzungen](beweis/regeln-v19.txt)
  zusammen und prüft beide SHA-256-Werte. [pruefen.py](beweis/pruefen.py)
  kann einzelne Nummern ohne Regeldatei zählen. Für die lokale Prüfung
  kontrolliert es die zusammengesetzte Datei.
- Ein [Index der acht Gradlisten](results/v19_work/gradlisten.json) und
  [gradlisten.py](src/gradlisten.py) ersetzen die Abhängigkeit von lokalen
  Zwischenständen. [v23_bilder.py](src/v23_bilder.py) unterstützt einen
  Vergleich mit `--check`, der die vorhandenen Bilder unangetastet lässt.
- [v18_reduce.py](src/v18_reduce.py) erzeugt die erweiterte Fassung von
  `reduce.c` temporär und übersetzt mit `-funsigned-char`. Anlass sind
  die zu kurze Ausgabetabelle und die Bitverschiebung im Original.
  Die Gegenproben für V19 und V20 benutzen diese Fassung. Für V19 bleiben
  [historischer Lauf](results/v19_nachpruefung.json) und
  [neuer Lauf](results/v19_gegenprobe.json) getrennt.
- [fastred](src/fastred/README.md) hat einen eigenen Test für die komplette
  V19-Liste. Makefile und Python-Anbindung unterscheiden macOS und Linux.
- [deckung.py](beweis/deckung.py) erkennt doppelte oder falsch zugeordnete
  Aufträge und vergleicht mit `--check` die gespeicherte Auswertung.
  Die [Formatbeschreibung](results/v23_work/README.md) unterscheidet alte
  Suchaufträge und aktuelle Zähleraufrufe.
- [v23_satz.py](src/v23_satz.py) erzeugt eine reproduzierbare Druckdatei.
  [v23_paket.py](src/v23_paket.py) legt die [Anleitung](beweis/LESEN.md)
  und Tests in beide ZIPs. Das grosse Paket enthält auch die vier
  Abbildungen und das [Prüfprotokoll](beweis/prueflauf.json).
  Vor dem Ersetzen wird das Archiv zurückgelesen und verglichen.
- `.gitignore` trennt lokale Programme, Fremdmaterial und temporäre
  Suchdaten vom vorgesehenen Quellstand. `.gitattributes` hält die
  Zeilenenden stabil. Der Bericht und elf V19/V20-Ergebnisdateien enthalten
  keine persönlichen Projektpfade mehr. Die schreibenden Skripte verwenden
  relative Pfade. [Quellen und Bezug](src/discharge/data/QUELLEN.md) sind dokumentiert.
- Die [Speicherwache](src/speicherwache.py) bestimmt den Projektordner
  dynamisch und prüft die Verzeichnisgrenzen vor dem Beenden von Prozessen.
  Ihre Tests ersetzen die Signale durch Testobjekte.
- [requirements.txt](requirements.txt), `pytest.ini` und die Tests
  für Datenformate, V22, Ringbibliothek und Hilfsprogramme ergänzen
  die bisherigen eigenständigen Testaufrufe.

### Kontrollen

| Prüfung | Befund |
|---|---|
| Zwei vollständige Beweisläufe mit vier Prozessen | 1 382,56 s und 1 402,59 s. Bis auf die Laufzeit identische Protokolle. Der zweite Lauf verwendete die für Git gefilterte Kopie und die aus dem arXiv-Archiv erzeugten Regeln. |
| [Protokoll des zweiten Laufs](beweis/prueflauf.json) | 6 929 Kerne gezählt, 6 821 lokal verwendet, 14 560 499 834 Bahnungleichungen mit nichtleerem Träger geprüft |
| Lokale Daten | Acht Teillisten und 11 791 Bilder bytegenau reproduziert |
| D-Reduzierbarkeit | [fastred](results/fastred_v19.json) und die V18-Fassung von `reduce.c` bestätigen alle 6 929 Kerne und Kopfwerte. Das originale `discharge.c` bestätigt alle acht Fallbäume. |
| Listenvergleich | 6 929 verschiedene Konfigurationen, davon 2 178 auch in Steinbergers Liste, bei Berücksichtigung von Drehung und Spiegelung |
| Historische Stapel | 7 530 Ergebniszeilen geprüft. Für alle Kerne liegt eine Zeile mit erfüllter Quotientenbedingung vor. |
| V22 | Die fünf Rechnungen sind wiederholbar. Beim Einzelfall unterscheiden sich nur die Zeitmessungen. |
| Tests | 25 Tests mit pytest bei vorbereiteten Regeln. Beide entpackten ZIPs bestanden Prüfsummenvergleich, Kurzlauf und ihre zehn eigenständigen Tests. |
| Visualisierung | 31 Randtypen, davon 15 ohne, 8 mit einer und 8 mit zwei Füllungen. Alle 6 929 Zeichnungen auf Kantenkreuzungen und korrekte Färbung geprüft. Bedienelemente in einer simulierten Browserumgebung getestet. |

Kontrolliert wurde unter macOS auf Apple Silicon. Ein Linux-Lauf, ein
vollständiger Browsertest und der direkte Download von arXiv waren in der
Testumgebung nicht möglich. Der lokale Import aus `L_42` sowie aus dem
gepackten und ungepackten Quellarchiv wurde geprüft.

Die Rechnungen ersetzen keine externe mathematische Begutachtung.
Die damals noch offene Lizenzfrage wurde in der oben beschriebenen
Überarbeitung geklärt. Das Git-Repository und die Veröffentlichung auf
GitHub folgten nach dieser ersten Prüfung.
