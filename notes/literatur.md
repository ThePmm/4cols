# Stand der Forschung (Web-Recherche vom 23. und 24. Dezember 2026)

Zwei Sub-Agenten haben die Literatur per Websuche geprüft. Zu jeder Angabe
steht, wie sie belegt ist:

- **[P]** Die Stelle wurde in der Quelle gelesen.
- **[A]** Nur Abstract, Repository-Seite oder Suchausschnitt.
- **[2]** Sekundärquelle.

«Nicht gefunden» heisst, dass diese Suche nichts ergab. Es heisst nicht, dass
es die Sache nicht gibt.

## Ergänzung vom 26. Dezember 2026

Im [Folgeartikel vom 29. Oktober 2026](https://arxiv.org/abs/2610.39753)
beschreiben Inoue, Kawarabayashi, Miyashita, Mohar, Thomassen und Thorup
einen Algorithmus mit linearer Laufzeit. [A] Die Verbesserung von O(n log n)
auf O(n) betrifft die Umsetzung der Kempe-Änderungen. Die Tabelle unten
ordnet die Märzarbeit mit ihrer damaligen Laufzeitschranke ein.

## Bestehende Beweise

| Beweis | Umfang | Beleg |
|---|---|---|
| Appel und Haken (1976) | 487 Regeln, Ring bis 14. Die Angaben zur Grösse der Menge schwanken zwischen 1476 und 1482. | [P] über [Steinberger](https://ar5iv.labs.arxiv.org/html/0905.0043) und [Cohen und Miller](https://mat.univie.ac.at/~slc/opapers/sc16cohmill1.pdf) |
| Robertson, Sanders, Seymour, Thomas (1997) | 633 Konfigurationen, 32 Regeln, Ring bis 14 | [P] [Artikel](https://www.lix.polytechnique.fr/~werner/PI-4C/robertson.pdf) |
| Gonthier und Werner (2005, Artikel 2008) | Formalisierung in Coq | [A] [Notices AMS](https://www.ams.org/notices/200811/tx081101382p.pdf) |
| Steinberger (2010) | 2822 D-reduzierbare Konfigurationen, 42 Regeln, Ring bis 16 | [P] [arXiv 0905.0043](https://ar5iv.labs.arxiv.org/html/0905.0043) |
| Inoue, Kawarabayashi, Miyashita, Mohar, Thomassen, Thorup (März 2026) | 8202 D-reduzierbare Konfigurationen, Ring bis 18, Färbung in O(n log n). Computergestützt, nicht formal verifiziert. | [P] [arXiv 2603.24880](https://arxiv.org/abs/2603.24880), Presse: [Quanta](https://www.quantamagazine.org/the-four-color-theorem-gets-a-rare-new-proof-20260910/) |

Weitere Punkte:

- Zwei Portierungen von Gonthiers Beweis nach Lean 4 (September 2026). Beide
  Repositories geben Vollständigkeit an. Keines wurde nachgebaut. [A]
  [corun1024/4ct](https://github.com/corun1024/4ct),
  [FourColorTheorem-Lean4](https://github.com/RBarish-UTokyo/FourColorTheorem-Lean4)
- Ein glaubwürdiger, von einer KI gefundener neuer Beweis wurde nicht gefunden.
- Elementare Beweisansprüche ohne sichtbare Anerkennung existieren, zum Beispiel
  [arXiv 2602.16996](https://arxiv.org/abs/2602.16996). [P, nur Einleitung]

## Ansätze ohne Computer

- Kronheimer und Mrowka vermuten dim J♯(K) = Anzahl der Tait-Färbungen für
  ebene Netze. Zusammen mit ihrem Nichtverschwindungssatz würde das den
  Vierfarbensatz ergeben. [P] über [Boozer](https://arxiv.org/abs/2304.07659)
- Für das Dodekaeder (60 Tait-Färbungen) gilt 58 ≤ dim J♭ ≤ 60 und
  60 ≤ dim J♯ ≤ 68. Die Zahl 58 betrifft J♭ und widerlegt die Vermutung nicht.
  [P] [arXiv 1908.07133](https://arxiv.org/abs/1908.07133)
- Eine SU(3)-Variante ist bewiesen, die SO(3)-Aussage gilt weiter als Vermutung.
  [P] [arXiv 2505.02755](https://arxiv.org/abs/2505.02755)
- Stand Dezember 2026: kein anerkannter Beweis der Vermutung gefunden.

## Zählbasierte Reduzierbarkeit

- **Cohen und Miller (1987).** Unbekannte sind die Fortsetzungszahlen und die
  Kempe-Blockzahlen. Die Arbeit zeigt, dass Blockzahl-Konsistenz strikt stärker
  ist als Kempe-Konsistenz, mit einem Beispiel am 7-Ring. [P]
  [Artikel](https://mat.univie.ac.at/~slc/opapers/sc16cohmill1.pdf)
- **Robertson, Sanders, Seymour, Thomas.** Mit Blockzahl-Reduzierbarkeit
  genügten 591 Konfigurationen. Das Verfahren war ihnen zu langsam. [P]
- **Dvořák und Lidický (2022).** Kegel der Zählvektoren. Der Blockzahl-Kegel
  hat 12 Strahlen für 5-Ringe und 208 für 6-Ringe. Vermutung für 5-Ringe: Jeder
  Zählvektor liegt in einem Kegel mit 11 Strahlen. Gleichwertig dazu ist die
  Ungleichung 3 Σ n(ψᵃ) ≥ Σ n(ψᵇ), also «mindestens ein Viertel der Färbungen
  hat einen dreifarbigen Ring». Geprüft für Triangulierungen bis 18 Knoten. [P]
  [arXiv 1907.04066](https://arxiv.org/abs/1907.04066)
- **Allgemeiner Grad.** Die Aussage P(T, 4) / P(T − v, 4) ≥ 2^(3−d) wurde
  nicht gefunden. Birkhoff und Lewis (1946) waren nicht zugänglich.
- **Albertson und Wilf (1973).** Vermutung: mindestens 3 · 2^k zulässige
  Randfärbungen für einen k-Kreis. [A]
  [Trans. AMS 181](https://www.ams.org/journals/tran/1973-181-00/S0002-9947-1973-0319794-7)
- **6-Ringe.** A. Bernhart (1947) vervollständigte Birkhoffs Arbeit. Die Liste
  der zulässigen Innenteile liess sich nicht prüfen. [2]
- Eine Antichain-Berechnung minimaler Fortsetzungsmengen wurde nicht gefunden.

## Discharging

- LP-erzeugte Regeln für verwandte Färbungsprobleme: Bousquet, de Meyer,
  Deschamps, Pierron (2022). [A] [arXiv 2204.05791](https://arxiv.org/abs/2204.05791)
- LP-Discharging für den Vierfarbensatz selbst: nicht gefunden.

## Faustregeln zur Reduzierbarkeit

- Belegt ist nur die Fassung, die Cohen und Miller Haken zuschreiben:
  Konfigurationen, deren Ring die Kerngrösse um mehr als vier übersteigt, sind
  zu meiden (k − n ≤ 4). [P]
- Heeschs drei Hindernisse: ein Kernknoten mit vier Ringnachbarn, ein
  Schnittknoten mit drei Ringnachbarn, ein hängendes 5-5-Paar. [P]
- Franklin (1922): Ein Knoten vom Grad 6 mit sechs Nachbarn vom Grad 6 ist
  C-reduzierbar, aber nicht D-reduzierbar. [P] über arXiv 2603.24880

## Separatoren

- Miller (1986): einfacher Kreis der Länge höchstens √(8n). [2]
  [Eintrag](https://portal.mardi4nfdi.de/wiki/Item:Q1085169)
- Djidjev und Venkatesan (1997): rund 1.97 √n mit Balance 2/3. [A]
- Separator und Reduzierbarkeit als Beweisstrategie: nicht gefunden.

## Anzahl der 4-Färbungen

- Fowler: Jede intern 6-zusammenhängende Triangulierung hat mindestens zwei
  nicht äquivalente 4-Färbungen. Eine wachsende untere Schranke wurde nicht
  gefunden. [P] [Dissertation](https://thomas.math.gatech.edu/FC/fowlerphd.pdf)
- Die Familie aus V7 (zwei Ikosaeder, verbunden durch einen Turm aus
  Tetraedern) hat der Recherche-Agent unabhängig nachgerechnet: 2400 Färbungen
  für n = 23 bis 29, also c = 100.

## Gleichwertige Formulierungen

Tait (3-Kantenfärbung kubischer Graphen), Heawood (±1 modulo 3), Kauffman
(Vektorprodukt), Eliahou und Kryuchkov (Flips mit Vorzeichen), Bowlin und Brin
(Thompsons Gruppe F), Matiyasevich (Polynome, Wahrscheinlichkeiten), Kauffman
und Saleur (Temperley-Lieb), Hadwiger für k = 5. Nicht gleichwertig sind Tuttes
goldene Identität und die Vermutung von Birkhoff und Lewis. Quellen dazu stehen
im Rohbericht des Agenten und wurden überwiegend nur als Abstract gelesen.
