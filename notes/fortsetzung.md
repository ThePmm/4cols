# Stand und Fortsetzung

Aktualisiert am 26. Dezember 2026. Das Projekt untersucht, wie weit man
mit einer anderen Liste und Zählargumenten beim Vierfarbensatz kommt.
Den Einstieg bieten der [Bericht](../bericht/index.html), die
[interaktive Zeichnung](../visualisierung/index.html) und der
[Beweistext](../beweis/Beweis.md).

## Ergebnis

- Ein Beweis mit einer neuen Idee wurde nicht gefunden.
- V22: Das Dualitätslemma aus Teil A ist bewiesen und gegengeprüft, siehe
  `notes/v22.md`. Es schliesst im gerechneten Bereich 4 von 54 Konfigurationen
  aus, davon eine, die nicht D-reduzierbar ist (5-5-5-5-5-5-7, Ring 7). Einen
  Beweis von S liefert V22 nicht.
- V19 liefert einen rechnergestützten Beweis in der Bauart von Robertson,
  Sanders, Seymour, Thomas und Steinberger. Die Rechnung verwendet
  - die 42 Regeln von Steinberger und 93 neue Regeln,
  - 6929 D-reduzierbare Konfigurationen mit Ring bis 15 (Steinberger: 2822
    Konfigurationen mit Ring bis 16),
  - acht maschinell erzeugte Skripte für die Nabengrade 5 bis 12.
- Die historische Prüfung von V19 mit den Originalprogrammen ist dokumentiert.
  Die [aktuelle Gegenprobe](v19.md) verwendet für `reduce.c` die erweiterten
  Felder aus V18. Eine eigene Rechnung an 515 Triangulierungen bestätigt
  die Entladung und die Kohärenz der Regeln.
- V23 prüft die Fallbäume und behandelt Naben ab Grad 12 über den offenen
  Streifen in Abschnitt 16. Die [Zählprüfung](../beweis/prueflauf.json)
  umfasst alle 6 929 Kerne. Eine externe Begutachtung steht aus.
- Ob eine Menge mit Ring bis 14 existiert, ist offen. Steinberger lässt diese
  Frage ausdrücklich offen. V20 und V21 haben sie nicht entschieden.

## Übersicht der Versuche

| Nr. | Idee | Ergebnis |
| --- | --- | --- |
| V1 | Kempes Verfahren von 1879 ausführen | Der Doppeltausch scheitert in rund 10 % der Fälle. Kleinste Instanz mit 9 Knoten. |
| V2 | Alle kleinen Konfigurationen auf Reduzierbarkeit prüfen | 2115 von 3210 sind D-reduzierbar. |
| V3 | Induktive Invariante über Ringfärbungen suchen | 46 minimale Mengen stehen für 33133 erreichbare. |
| V4 | Färbungen zählen und per LP reduzieren | Literaturwerte bestätigt. Keine zusätzliche Konfiguration wird reduzierbar. |
| V5 | Discharging-Regeln per LP erzeugen | Das LP beweist die Sätze von Wernicke und Franklin. |
| V6 | Discharging durch den Separator-Satz ersetzen | 98 % der dicken Scheiben sind als Ganzes reduzierbar. |
| V7 | Anzahl der Färbungen messen | Der fortsetzbare Anteil fällt nie unter 2^(3−d). |
| V8 | Den Befund aus V7 unabhängig prüfen und einordnen | 128257 Zählvektoren ohne Verletzung. Grad 5 ist eine bekannte Vermutung. |
| V9 | Den Kegel der echten Zählvektoren von innen annähern | Echte Graphen nähern sich einem Pseudo-Gegenbeispiel beliebig gut an. |
| V10 | Die Ungleichung als Induktionsvoraussetzung testen | Der Schritt von Ring 5 auf 4 gelingt, ab Ring 6 nicht. |
| V11 | Die Ungleichung Kante für Kante beweisen | Der erste Schritt hält die Schranke 1/2, die weiteren nicht. |
| V12 | LP mit Paarmustern und Reduzierbarkeits-Orakel koppeln | Das Optimum fällt von 5/13 auf 1/6. |
| V13 | Reduzierbarkeit bis Ring 18 rechnen | Zwei benachbarte Knoten vom Grad 6 in flacher Umgebung sind D-reduzierbar. |
| V14 | Naben vom Grad 8 bis 11 mit genauem Grad führen | Das Optimum fällt auf rund 0,151, mit veröffentlichten Listen auf 1/9. |
| V15 | Konsistenz über ganze Sterne verlangen | Das Optimum fällt auf 2/19, mit veröffentlichten Listen auf 10/99. |
| V16 | Prüfen, ob das Stern-Modell die Null erreichen kann | Lösungen mit Nachbarn vom Grad 8 überstehen das Stern-Orakel mit dem Wert 1/41. |
| V17 | Unvermeidbarkeit nach Robertson et al. automatisch beweisen | Der Prüfer schliesst alle Nabengrade und findet eine eigene Liste aus 6044 D-reduzierbaren Konfigurationen. |
| V18 | Die eigene Liste mit den veröffentlichten Programmen prüfen | Beide Programme bestätigen Liste und Fallunterscheidung. |
| V19 | Eigene Regeln für eine Menge mit Ring bis 15 suchen | Mit 93 zusätzlichen Regeln schliessen alle Nabengrade. Die Liste hat 6929 D-reduzierbare Konfigurationen mit Ring bis 15. |
| V20 | Dieselbe Suche für Ring bis 14 | Alle Nabengrade ausser 7 schliessen mit 279 zusätzlichen Regeln. |
| V21 | Regelgewichte für Ring bis 14 gemeinsam per LP bestimmen | In 35 von 46 abgeschlossenen Runden gab es bei Grad 7 über 4000 neue Funde. Keine Konvergenz erkennbar. |
| V22 | Zählungleichung als stärkere Induktionsvoraussetzung | Teil A als Dualitätslemma bewiesen und gegengeprüft; es schliesst 4 von 54 Konfigurationen aus. Die Zusatzbedingungen heben q nur wenig, ein Knoten vom Grad 5 mit grossen Nachbarn lässt sich lokal nicht ausschliessen. |
| V23 | V19 mit unabhängigem Code nachprüfen | Entladung für alle acht Grade geschlossen (Exit 0); Zähl-Zertifikate für alle 6929 Konfigurationen mit positivem Fehlbetrag und mit der vom eingefrorenen Prüfer verlangten Quotientenbedingung. Bilder-Extraktion reproduzierbar. |

## V21 und die Grenze bei Ring 14

Die [Notiz zu V21](v21.md) dokumentiert die gemeinsam bestimmten
Regelgewichte, den Verlauf aller 46 abgeschlossenen Runden und die
Unterscheidung zwischen gefundenen und übernommenen Fällen.

## V22: Zählungleichung als stärkere Induktionsvoraussetzung

Statt der Färbbarkeit betrachtet V22 eine stärkere Aussage S. Für jeden
Knoten v vom Grad d ≤ 5 einer Triangulierung T gilt
2^(d−3) · c(T) ≥ c(T − v). Für d = 5 ist das die Vermutung 3Y ≥ X von Dvořák
und Lidický. Aus S folgt der Vierfarbensatz. In einem kleinsten Gegenbeispiel
zu S gilt S für alle kleineren Triangulierungen. Das liefert lineare
Zusatzbedingungen an den Zählvektor des Rests. V22 misst, wie viel diese
Bedingungen bringen.

Der Beweis von Teil A ist abgeschlossen. Satz und Beweis stehen in
`notes/v22.md`. Kurz: für den Zählvektor w = 2^(d−3)a − b des Paars (Rest mit v,
Rest ohne v) gilt in T die strikte Ungleichung w · (mult ⊙ N_K) < 0, für jede
kleinere Füllung dagegen ≥ 0. Liegt mult ⊙ N_K in der nichtnegativen Hülle der
mult ⊙ N_K* modulo dem Raum der ebenen Zählvektoren, so ist das ein Widerspruch.
Der Beweis braucht keine Annahme über a und b ausser deren Zugehörigkeit zum
NC-Raum.

- **Teil A.** Eine Konfiguration K liegt weit vom Knoten, an dem S verletzt
  ist. Nach LP-Dualität ist K ausgeschlossen, wenn ihr Zählvektor auf dem Raum
  der ebenen Zählvektoren eine nichtnegative Kombination von Zählvektoren
  kleinerer Füllungen ist.
- **Teil B.** Der Knoten v liegt in K. Das LP berechnet über den Kempe-Kegel
  aus V4 das kleinste mögliche q = c(T)/c(T − v), einmal ohne und einmal mit
  den Zusatzbedingungen. Ab q ≥ 1/4 ist K ausgeschlossen.

Gerechnet sind die Konfigurationen des Zensus aus V2 mit Ring 5 bis 7 und
höchstens 7 inneren Knoten. Die kleineren Füllungen haben für Ring 5, 6 und 7
höchstens 4, 3 und 2 innere Knoten.

Teil A, mit den echten Füllungen des Lemmas und zusätzlich mit den entarteten
Vektoren aus `contracted` (dort fallen Ringknoten zusammen; im Beweis nicht
gedeckt):

| Ring | Konfigurationen | darstellbar | darstellbar, entartet | D-reduzierbar |
| ---: | ---: | ---: | ---: | ---: |
| 5 | 3 | 2 | 2 | 2 |
| 6 | 14 | 1 | 4 | 11 |
| 7 | 37 | 1 | 1 | 32 |

Die drei Unterschiede bei Ring 6 beruhen allein auf den entarteten Vektoren; die
betroffenen Konfigurationen sind D-reduzierbar. Die einzige gültig
ausgeschlossene Konfiguration, die nicht D-reduzierbar ist, hat Ring 7 und die
Grade 5-5-5-5-5-5-7. Beide Prüfer (`configs.d_reducible` und `fastred`) geben
für sie übereinstimmend «nicht D-reduzierbar» mit Rest 35 von 91 Typen
(`results/v22_einzelfall.json`).

Teil B:

| Ring | Konfigurationen mit Knoten vom Grad 5 | ausgeschlossen ohne Bedingungen | ausgeschlossen mit Bedingungen | Knoten mit höherem q |
| ---: | ---: | ---: | ---: | ---: |
| 5 | 3 | 2 | 2 | 1 von 14 |
| 6 | 12 | 7 | 7 | 1 von 68 |
| 7 | 33 | 6 | 6 | 74 von 174 |

Die grösste Zunahme von q ist 0 auf 0,062 (Ring 7, Grade 5-5-5-6).

Befunde:

- Die Zusatzbedingungen heben q bei Ring 7 an 74 von 174 Knoten. Keine
  weitere Konfiguration erreicht dadurch q ≥ 1/4.
- Ein Knoten vom Grad 5 mit fünf grossen Nachbarn ergibt als Konfiguration nur
  den Knoten selbst mit Ring 5. Kleinere Füllungen haben dann keinen inneren
  Knoten. Es gibt keine Zusatzbedingung, und q = 0. Ein Beweis von S kann
  deshalb nicht nur lokal um den verletzten Knoten arbeiten. Er bräuchte
  zusätzlich eine unvermeidbare Menge von Konfigurationen, die nach Teil A
  fern vom verletzten Knoten ausgeschlossen sind.
- Für die reine Färbbarkeit bringen viele kleinere Füllungen zugleich nichts
  gegenüber einer einzelnen. Die Bedingungen «Rest mal Füllung > 0» bleiben
  unter Summen erhalten, deshalb genügt es, jede einzeln zu prüfen. Ein
  Zusammenwirken entsteht erst durch quantitative Bedingungen wie S.

Grenzen:

- Die Füllungen sind auf wenige innere Knoten begrenzt. Mehr Füllungen können
  in Teil A weitere Konfigurationen darstellbar machen.
- Die Dualitätsaussage in Teil A ist bewiesen, aber nur als hinreichende
  Bedingung. Die Umkehrung bräuchte ein trennendes Funktional, das durch ein
  echtes Paar (a, b) realisiert ist; der Kegel der echten Restvektoren ist
  unbekannt. Die Bedingung a ≤ b ist erledigt: sie wird nicht gebraucht und ist
  für echte Reste falsch (Rad auf vier Ringknoten, a = (2,1,1,0) gegen
  b = (1,1,1,1)); gültig ist nur a ≤ 4b.
- Teil A und B sind mit eigenem Code ohne zweite Implementierung gerechnet. Die
  Aufzählung der Scheiben stimmt für kleine Fälle mit Handrechnung überein,
  etwa 21 Scheiben für Ring 5 mit einem inneren Knoten. Teil A hat inzwischen
  eine zweite Rechnung über beide Zählvektoren (`v22_dualitaet.py`) und eine
  Nachrechnung der Linearisierung an 8701 Triangulierungen
  (`v22_nachrechnung.py`); für die D-Reduzierbarkeit stehen zwei Prüfer zur
  Verfügung.
- Ring 8 ist nicht gerechnet.

Dateien: `src/v22_staerker.py`, `src/v22_dualitaet.py`, `src/v22_nachrechnung.py`,
`src/v22_einzelfall.py`, `src/v22_fuenfeck.py`, `notes/v22.md` und die JSON-Dateien
`results/v22_*.json`. Aufruf aus `src`: `python3 v22_staerker.py 7 7`
(70 s, 0,35 GB), `python3 v22_dualitaet.py 7 7` (55 s),
`python3 v22_nachrechnung.py` (8 s), `python3 v22_einzelfall.py` (1 s).

## Offene Arbeiten

### V22 weiterführen

Der [Nachtrag zu V22](v22_nachtrag.md) ordnet den Grad-5-Fall ein.
Die Dualitätsaussage aus Teil A ist bewiesen und gegengeprüft,
die Einzelprüfung von 5-5-5-5-5-5-7 ist erledigt (`notes/v22.md`). Offen sind:

1. Mehr Füllungen und Ring 8 rechnen. Laufzeit und Speicher vorher an einem
   Einzelfall messen.
2. Prüfen, wie viele Konfigurationen aus der Liste von V19 nach Teil A
   ausgeschlossen wären. Für Ring bis 15 ist das LP über alle Färbungstypen zu
   gross. Nötig wäre eine Variante über Mengen von Färbungen.
3. Den Zusammenhang mit den Vermutungen 8 und 9 von Dvořák und Lidický
   aus dem [Nachtrag zu V22](v22_nachtrag.md) weiter untersuchen.
4. S für Grad 6 mit dem Faktor 1/8 als weitere Bedingung testen.
5. Die Umkehrung der Dualitätsaussage angehen, mindestens für die Fälle mit
   «nicht darstellbar». Dazu wäre ein Kegel echter Restvektoren nötig, den V4
   nicht hat.

### Ring bis 14 (V20, V21)

1. Eine kleine feste Klasse einfacher Regeln per LP prüfen. Dort entscheidet
   sich schneller, ob passende Gewichte existieren oder die Klasse nicht
   genügt.
2. Die Rundung der Gewichte lösen, etwa mit einem ganzzahligen Programm auf
   den bindenden Fällen.
3. `discharge.c` fasst 500 Outlets je Grad. Eine Lösung braucht weniger Regeln
   oder eine Kopie des Programms mit grösserem Feld.

### V19 absichern

V23 hat hier den ersten Teil geliefert: `beweis/lokal.py` prüft die Entladung
für alle acht Grade mit unabhängigem Code, `beweis/zaehlen.cpp` prüft je
Konfiguration ein ganzzahliges Zertifikat im Kempe-System. Der zugehörige Satz
steht in `notes/v23.md`: das Zertifikat schliesst jedes von null verschiedene
Kegel-Element mit Träger in den nicht fortsetzbaren Typen aus, also die
Kegel-(B)-Reduzierbarkeit aus V4. Die mengenbasierte D-Reduzierbarkeit kann
daraus nicht gefolgert werden, weil eine Kempe-konsistente Typenmenge kein
Kegel-Element enthalten muss. Für den Vierfarbenbeweis genügt die
Kegel-Reduzierbarkeit, und die D-Reduzierbarkeit der Liste ist in V19 mit
`fastred` und `reduce.c` belegt. Damit sind alle 6929 Konfigurationen
zertifiziert (die früheren Lücken waren ein Abbruch der Stapel). Alle erfüllen
auch die Quotientenbedingung des eingefrorenen Prüfers. Einzelheiten
und Zahlen in `notes/v23.md`, der Stand als `results/v23_work/deckung.json`.
Offen bleibt:

1. `naive.c` für alle 4054 Konfigurationen mit Ring 14 und 15 laufen lassen.
2. Liste und Regeln verkleinern.
3. Das geometrische Argument für den offenen Streifen und die Brücke zwischen
   Zählung und Einbettung von Fachleuten prüfen lassen.

## Wiedereinstieg

Die [Reproduktionsnotizen](reproduktion.md) unterscheiden die Beweisprüfung
von der historischen Suche. Der frühere V21-Lauf setzt einen lokalen
Zwischenstand voraus. Die 46 abgeschlossenen Runden sind über das
[Rundenprotokoll](../results/v21_work/t1/log.txt) nachvollziehbar.
