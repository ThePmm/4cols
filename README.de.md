# 4cols – A Computational Exploration of the Four-Color Theorem

[English](README.md) · **Deutsch** · [Projektseite](https://thepmm.github.io/4cols/) · [Atlas öffnen](https://thepmm.github.io/4cols/visualisierung/)

Ein rechnergestützter Beweisansatz mit lokaler Zählung, Kempe-Klassen und
unabhängig nachprüfbaren Zertifikaten.

> **Zur Entstehung des Projekts**
>
> Ich habe zunächst **Claude Fable 5.2** (Anthropic) mit der Entwicklung von
> 4cols beauftragt. **Claude Opus 5.6** (Anthropic) und **OpenAI Codex**
> (auf Basis von GPT-6) führten die Arbeit fort. Ich war der Auftraggeber.
>
> Die KI-Modelle erarbeiteten die mathematischen Argumente, schrieben und
> testeten die Programme, führten die Rechnungen aus und verfassten das Manuskript.
> Der [Forschungsbericht](https://thepmm.github.io/4cols/bericht/) dokumentiert
> auch die Beiträge von zehn weiteren KI-Agenten.

Eine unabhängige fachliche Begutachtung und eine Formalisierung in einem
Beweisassistenten stehen aus. Das Projekt beansprucht keine wissenschaftliche
Priorität.

## Lässt sich die Färbung fortsetzen?

Was passiert, wenn man aus einer ebenen Triangulierung ein paar Knoten
entfernt, den Rest färbt und dann die Lücke wieder füllen will?

**4cols** untersucht diese Frage in 23 Versuchen. Die Ausarbeitung
*Vier Farben durch lokale Zählung* gibt eine untere Schranke für den
Anteil passender Färbungen an. Das Projekt dokumentiert auch die Wege,
die in eine Sackgasse führten.

[![Ein Farbwechsel an Ecke 5 löst die Blockade im Sechserring.](figures/v23_farbwechsel.svg)](https://thepmm.github.io/4cols/visualisierung/)

**[Interaktiver Atlas](https://thepmm.github.io/4cols/visualisierung/)** ·
[Beweis als PDF](beweis/Vierfarbenbeweis.pdf) ·
[Beweis als Markdown](beweis/Beweis.md) ·
[Prüfanleitung](beweis/LESEN.md) ·
[Änderungsnachweis](AENDERUNGEN.md)

Lies die sechs Randknoten im Uhrzeigersinn von links oben. Bei `010101`
hat jeder innere Knoten Nachbarn der Farben 0 und 1. Für das Dreieck
bleiben nur zwei Farben. Wechselt Ecke 5 von 0 auf 2, wird unten rechts
im Inneren die Farbe 0 frei.

Probiere die 31 Randtypen des Sechserrings aus oder wähle einen der 6 929
Kerne. Der Atlas funktioniert auch offline. Dazu das Projekt herunterladen
und `visualisierung/index.html` im Browser öffnen.

## Das Ergebnis

Entfernt man einen Listenkern an einer passenden Stelle der Triangulierung,
bleibt ein Graph mit einem Loch zurück. [Abschnitt 7](beweis/Beweis.md#7-vom-kern-zur-lücke)
legt die nötigen Kanten und Grade fest.
Zwei Farben dürfen auf einer zusammenhängenden Komponente dieser beiden
Farben vertauscht werden. Die durch solche Wechsel erreichbaren Färbungen
bilden eine **Kempe-Klasse**.

Für die Liste ergibt die Rechnung bei Ringlänge *k* in **jeder** solchen
Klasse einen Anteil von mindestens **1 / (2<sup>k−1</sup> − 1)**, der sich direkt
fortsetzen lässt. Jede Färbung des Rests zählt einmal, selbst wenn sie
mehrere Füllungen erlaubt. Davon getrennt zeigt eine lokale Fallunterscheidung,
warum ein kleinstes Gegenbeispiel einen der Kerne enthalten müsste.

| Was der [vollständige Prüflauf](beweis/prueflauf.json) kontrolliert | Ergebnis |
|---|---:|
| Geprüfte Konfigurationen mit Ringlängen von 6 bis 15 | 6 929 |
| Für die lokale Fallunterscheidung verwendete Kerne | 6 821 |
| Orientierte Einträge aus 42 Basisregeln und 93 Ergänzungen | 272 |
| Ganzzahlig geprüfte Bahnungleichungen mit nichtleerem Träger | 14 560 499 834 |

Die Methode baut auf Robertson, Sanders, Seymour und Thomas sowie
[Steinberger](https://arxiv.org/pdf/0905.0043#page=3) auf. Steinbergers
Liste hat 2 822 Konfigurationen und reicht bis Ring 16. Hier sinkt die
maximale Ringlänge auf 15, dafür steigen Listenlänge und Regelzahl.
Der [Listenvergleich](results/v19_s5_final.json) findet 2 178 gemeinsame
Konfigurationen.
Die D-Reduzierbarkeit der Liste wurde in [V19](notes/v19.md) separat geprüft.
Die stärkere Vermutung für einzelne Knoten aus [V22](notes/v22_nachtrag.md)
bleibt offen.

Für eine fachliche Gegenprüfung sind besonders die Abschnitte
2–3 (Farbwechsel und Häufigkeiten), 7–8 (mehrfach berührter Rand) und
16 (beliebig grosse Grade) interessant.

## Selbst nachrechnen

Im Projektverzeichnis mit Python ab 3.10 und C++17 (GCC oder Clang).
Die Beweisprüfung braucht keine zusätzlichen Python-Pakete.

```sh
python3 beweis/klein.py
python3 beweis/pruefen.py --nummer 1 7 797
```

Diese Beispiele laufen offline. Für die vollständige Rechnung einmalig
Steinbergers `L_42` aus [arXiv:0905.0043v3](https://arxiv.org/abs/0905.0043v3)
vorbereiten. Statt `--download` kann man den Pfad zur Datei oder zum
Quellarchiv angeben.

```sh
python3 beweis/vorbereiten.py --download
python3 beweis/pruefen.py --kurz
python3 beweis/tests.py
python3 beweis/pruefen.py --jobs 4 --protokoll mein-lauf.json
```

Nur der letzte Befehl führt die gesamte Rechnung aus. Ein Lauf mit vier
Prozessen dauerte auf Apple Silicon rund 23 Minuten. Mit `--jobs 1` sinkt
der Speicherbedarf. Bei Erfolg steht in `mein-lauf.json` der Eintrag
`"complete": true`. Details stehen in der [Prüfanleitung](beweis/LESEN.md).

## Das Forschungsprotokoll

- [Bericht mit Abbildungen](https://thepmm.github.io/4cols/bericht/) zu V1 bis V20 mit einem Nachtrag zu V21 bis V23, lokal als `bericht/index.html` lesbar.
- [V21 und die Regelsuche](notes/v21.md), [offene Fragen](notes/fortsetzung.md), [V22 und Dualitätslemma](notes/v22.md), [V23 und Zählzertifikate](notes/v23.md).
- [Befehle, Abhängigkeiten und Gegenproben](notes/reproduktion.md), [Prüfer fastred](src/fastred/README.md), [Literatur](notes/literatur.md).
- [Herkunft der externen Daten](src/discharge/data/QUELLEN.md) und [historische Suchläufe](results/v23_work/README.md).

## Lizenzen

Der eigene Programmcode steht unter der [MIT-Lizenz](LICENSE).
Für die eigenen Texte, Abbildungen, Forschungsdaten und Zertifikate gilt
[CC BY 4.0](LICENSE-CONTENT.md). Als Namensangabe dient **4cols contributors**.
Für [Material Dritter](src/discharge/data/QUELLEN.md) gelten die Bedingungen
der jeweiligen Quellen. Die externen Referenzprogramme, Vergleichslisten und
Basisregeln werden separat bezogen.
