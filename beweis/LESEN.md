# Den Beweis nachrechnen

[English guide](README.md) · **Deutsch**

Ich habe zunächst **Claude Fable 5.2** (Anthropic) mit der Entwicklung von
4cols beauftragt. **Claude Opus 5.6** (Anthropic) und **OpenAI Codex**
(auf Basis von GPT-6) führten die Arbeit fort. Ich war der Auftraggeber.

Die KI-Modelle erarbeiteten die mathematischen Argumente, schrieben und
testeten die Programme, führten die Rechnungen aus und verfassten das Manuskript.
Eine unabhängige mathematische Begutachtung steht aus.

Im Projekt zuerst `cd beweis` ausführen. Im entpackten ZIP direkt in das Verzeichnis
`Vierfarbenbeweis` wechseln. Alle folgenden Befehle gelten für beide Fassungen.

Du brauchst **Python ab 3.10** und für die Zählung einen **C++17-Compiler**
(GCC oder Clang). Die Standardbibliothek genügt. Der Prüfer baut den Zähler
in einem temporären Ordner und verwendet standardmässig `c++`. Mit der
Umgebungsvariablen `CXX` lässt sich z. B. `clang++` wählen.

## Zwei kleine Rechnungen ohne Download

```sh
python3 klein.py
python3 pruefen.py --nummer 1 7 797
```

Der erste Befehl prüft die kleinen Trennkreise mit Python. Der zweite prüft
alle Zeichnungen und zählt die drei ausgewählten Kerne nach. Nummer 1 ist
der Sechserring aus der Einleitung. Nummer 7 benutzt feste Preise und
Nummer 797 eine zweite Rechenphase. Eine Auswahl prüft keine Entladungsregeln.

## Einmalig die Regeln vorbereiten

Für die lokale Fallunterscheidung wird John Steinbergers Datei `L_42`
gebraucht. Bei vorhandener, passender Regeldatei ist dieser Schritt erledigt.
Zum expliziten Abruf von arXiv dient

```sh
python3 vorbereiten.py --download
```

Alternativ unter „Ancillary files“ bei [arXiv:0905.0043v3](https://arxiv.org/abs/0905.0043v3)
die Datei [L_42](https://arxiv.org/src/0905.0043v3/anc/L_42) speichern
und den Pfad einsetzen. Das arXiv-Quellarchiv mit `anc/L_42` funktioniert ebenfalls.

```sh
python3 vorbereiten.py /pfad/zu/L_42
```

Das Skript kontrolliert die SHA-256-Prüfsumme der Basis, setzt die 93
Ergänzungen aus `regeln-v19.txt` dazu und prüft die fertige Datei.
Es überschreibt keine vorhandene Datei. Alle Rechnungen laufen danach offline.

## Installation, Tests und vollständige Rechnung

```sh
python3 pruefen.py --kurz
python3 tests.py
python3 pruefen.py --jobs 4 --protokoll mein-lauf.json
```

- `--kurz` prüft 15 Kerne und die lokalen Fälle für Grad 5 und ab Grad 12.
- `tests.py` prüft kleine Beispiele und die Ablehnung gezielt veränderter Daten.
- **Nur der letzte Befehl ist ein vollständiger Lauf.** Er umfasst alle
  6 929 Kerne, die Trennkreise, die sieben Fallbäume und den offenen Streifen
  für alle Grade ab 12. Zum Prüfen des lokalen Teils allein gibt es `--lokal`.

Ein erfolgreicher Gesamtlauf endet mit diesen Meldungen und der Laufzeit.

```text
Vollständige Prüfung bestanden.
Verwendete Kerne 6821
Bahnungleichungen ohne leeren Träger 14560499834
```

Die 108 weiteren Kerne sind ebenfalls gezählt. In der lokalen Fallprüfung
kommt man ohne sie aus. Im JSON steht bei einem Gesamtlauf `"complete": true`.
Der Vergleichslauf `prueflauf.json` im Projekt und im grossen Paket dient nur
der Kontrolle. Bei der Wiederholung darf die Laufzeit abweichen.

Für wenig Arbeitsspeicher mit `--jobs 1` beginnen. Zulässig sind 1 bis 8.
Mit vier Prozessen dauerte ein Vergleichslauf auf Apple Silicon etwa 23 Minuten.
Die meisten grossen Ringe kommen gegen Ende. Die Fortschrittsanzeige verläuft
deshalb ungleichmässig.

## Herkunft der Daten

Im ZIP liegen die Nachbarlisten und die Fallbäume in `daten/`. Im Projekt
liest der Prüfer dieselben Dateien aus `results/v19_work/`. Die erzeugte
Regeldatei heisst im ZIP `daten/regeln` und im Projekt
`src/discharge/v19_regeln_ring15`. Die mitgelieferten Bilder und Gewichte
sind Vorschläge, die der Prüfer einzeln kontrolliert.

Im ZIP lassen sich die ausgelieferten Dateien aus dem Verzeichnis
`Vierfarbenbeweis` mit `shasum -a 256 -c SHA256SUMS` oder
`sha256sum -c SHA256SUMS` vergleichen. Die externe Regeldatei wird separat
geprüft. Die mathematische Argumentation steht im grossen Paket in
`Beweis.md`, `index.html` und `Vierfarbenbeweis.pdf`.

## Lizenzen

In beiden ZIPs stehen die Lizenzdateien direkt neben dieser Anleitung.
Im Quellbaum liegen sie im Projektverzeichnis. Für den eigenen Code gilt
die MIT-Lizenz (`LICENSE`), für eigene Texte, Abbildungen, Forschungsdaten
und Zertifikate [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
(`LICENSE-CONTENT.md`). Die Namensangabe lautet **4cols contributors**.
Für die externe Regeldatei und anderes Fremdmaterial gelten eigene Bedingungen.
