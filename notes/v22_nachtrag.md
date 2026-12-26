# V22 nachgeprüft

## Was folgt aus der stärkeren Vermutung?

Die Färbungszahl c zählt mit benannten Farben. Für einfache sphärische Triangulierungen ab vier Knoten lautet S

    2^(d−3) c(T) ≥ c(T−v)       für jeden Knoten v vom Grad d ≤ 5.

Die Implikation zum Vierfarbensatz geht so. Wenn S allgemein gilt, wähle ein kleinstes **Gegenbeispiel zur Vierfärbbarkeit**, trianguliere es und wähle darin einen Knoten vom Grad höchstens fünf. Die rechte Seite ist durch Minimalität positiv. Das ist unmöglich. Ein kleinstes Gegenbeispiel **zu S** könnte dagegen sehr wohl färbbar sein. Die beiden Minimalitätsargumente in der ursprünglichen Beschreibung sind zu unterscheiden.

Bei Grad fünf benutzt der Nachbarkreis in jeder Färbung des Rests drei oder vier Farben. Im ersten Fall ist die Fortsetzung auf v eindeutig, im zweiten unmöglich. Nennt man die beiden Häufigkeiten Y und X, so ist S an v gleichbedeutend mit X ≤ 3Y.

Die Dualisierung des Lochs an v liefert ein ebenes Netz mit einem ausgezeichneten Knoten vom Grad fünf und lauter weiteren Knoten vom Grad drei. Die fünf Randdifferenzen in der Vierergruppe sind bis auf zyklische Verschiebung und Farbpermutation von einer der beiden Formen 11231 und 12131. Durch Aufsummieren ab 0 erhält man beim ersten Wort drei, beim zweiten vier Knotenfarben. Auf beiden Seiten der Ungleichung sind die Faktoren durch die Farbbenennung gleich. Damit fällt die benötigte Grad-5-Aussage unter [Dvořák und Lidický, *Coloring count cones of planar graphs*, Vermutungen 8 und 9](https://arxiv.org/pdf/1907.04066). Dort ist der Kegel mit fünf Anschlüssen der Gegenstand der Vermutung. V22 A setzt eine Induktion über die Grösse der Füllung an. Eine allgemeine Lösung der Vermutung ergibt sich daraus bislang nicht.

## Vier Fälle, eine Identität

Der Zensus von V2 ist hier ab null nummeriert. Die vier positiven Fälle aus V22 A ohne Kontraktionen haben die Nummern 117, 354, 356 und 362. Alle vier enthalten dieselbe Scheibe D. Sie besteht aus einem äusseren Fünfeck x, einem inneren Fünfeck y und einer Mitte z. Die Ecke yᵢ ist mit xᵢ und xᵢ₊₁ verbunden. Die Mitte ist mit allen yᵢ verbunden. Indizes werden modulo fünf gelesen.

**Behauptung.** Jede feste eigentliche Färbung von x hat genau zwei Fortsetzungen auf D.

Bis auf Umbenennung und Drehung gibt es zwei Randformen.

- Für x = 01012 wählen y₀, y₁ und y₂ abwechselnd aus {2,3}. An den beiden letzten Plätzen sind {0,3} und {1,3} erlaubt. Der Beginn 323 erzwingt 01 und damit alle vier Farben auf y. Beim Beginn 232 sind genau die Enden 03 und 31 mit einer Farbe für die Mitte verträglich.
- Für x = 01023 haben y₀ und y₁ die Farben 2 und 3 in irgendeiner Reihenfolge. An den drei übrigen Plätzen sind {1,3}, {0,1} und {1,2} erlaubt. Die Mitte kann nur 0 oder 1 sein. Bei 0 folgt y₃ = 1, bei 1 folgt y₃ = 0. In beiden Fällen folgen y₂ = 3 und y₄ = 2, also y₀ = 3 und y₁ = 2.

Schreibe N für die Zahl der Fortsetzungen einer **festen** Randfärbung. Für die Fächertriangulierung Fᵢ ohne inneren Knoten ist diese Zahl genau dann eins, wenn die Farbe an xᵢ auf dem Rand nur einmal vorkommt. Das ist an einer bzw. drei Stellen der Fall. Für das Rad W mit einer Mitte ist die Zahl eins bzw. null. Punktweise gilt also

    3 N_D = 2 (N_F₀ + N_F₁ + N_F₂ + N_F₃ + N_F₄) + 4 N_W.       (⋆)

Das ist die gesuchte nichtnegative Kombination kleinerer Füllungen. Sie gilt vor jeder Projektion und bleibt beim Ankleben derselben äusseren Zeichnung erhalten, weil man für jede äussere Färbung dieselbe Gleichung addiert.

In Nummer 117 ist D bereits die ganze Scheibe. In den drei anderen Fällen hat der Ring die Länge k = 5, 6 oder 7. Die Ecke x₄ ist neu, die übrigen vier Ecken von x bilden den letzten Viererabschnitt des Rings. Der neue Knoten ist aussen an den Randbogen (k−1,0,…,k−4) angeschlossen. Benutzt der Bogen r Farben, besitzt die Scheibe deshalb 2(4−r) Fortsetzungen. Dies erklärt insbesondere den in V22 hervorgehobenen Fall 362.

| Zensus | k | 0 Fortsetzungen | 2 Fortsetzungen | 4 Fortsetzungen |
|---:|---:|---:|---:|---:|
| 117 | 5 | 0 | 10 | 0 |
| 354 | 5 | 0 | 7 | 3 |
| 356 | 6 | 7 | 20 | 4 |
| 362 | 7 | 41 | 47 | 3 |

Bei 362 trennt x sechs innere Knoten von mindestens drei äusseren Knoten. Ein minimales Gegenbeispiel zum Vierfarbensatz lässt so einen Fünferkreis schon aus dem in V23 bewiesenen Trennkreislemma nicht zu. In einem hypothetischen Minimalbeispiel zu S benötigt man ein eigenes Argument wie (⋆).

Der Befehl `python3 src/v22_fuenfeck.py` vergleicht die Kantenmengen mit dem Zensus, prüft (⋆) auf jedem Typ für jede der vier Scheiben durch direkte Aufzählung und schreibt `results/v22_fuenfeck.json`. Die LP-Werte identifizieren hier lediglich die vier zu vergleichenden Fälle.

## Ergänzungen zur Dualität

**Echte Randvektoren.** Sei H ein beliebiger in die Scheibe eingebetteter Graph mit Ring. Für jede feste eigentliche Ringfärbung t entwickle das Produkt der Faktoren 1−[Farbe(u)=Farbe(v)] über alle Kanten uv, und summiere über die inneren Farbzuweisungen. Ein Term gehört zu einer Teilmenge A der Kanten. In jeder Komponente von (V,A) wird dieselbe Farbe verlangt. Jede Komponente ohne Randknoten liefert den Faktor 4. Die Komponenten mit Randknoten verlangen genau die Gleichheiten einer nichtkreuzenden Partition π des Rings. Zwei disjunkte zusammenhängende Teilgraphen können alternierende Randpunkte nicht verbinden. Daher ist N_H eine ganzzahlige Linearkombination der Vektoren e_π aus V22. Das gilt bei jeder Ringlänge und auch nach dem Löschen eines inneren Knotens. Insbesondere ist keine Triangulierung der dabei entstehenden zusätzlichen Fläche nötig.

**Gemeinsame Sehnen.** Verklebt man zwei einfache triangulierte Scheiben mit einfachem Ring, kann eine gemeinsame Sehne uv als Doppelrand eines Zweiecks auftreten. Die ursprüngliche Begründung, das Ergebnis sei automatisch eine einfache Triangulierung, benötigt hier eine Ergänzung. Die beiden Kopien von uv trennen zwei Seiten. Auf jeder Seite identifiziert man die Kopien zur einzelnen Kante uv. Das ergibt zwei sphärische Triangulierungen mit weniger Knoten, noch mögliche andere Doppelkanten behandelt man ebenso. Beide Seiten enthalten ausser u,v jeweils mindestens einen Knoten, denn die Sehne hat nicht benachbarte Enden auf dem Ring. Die Doppelkanten verbinden ausschliesslich Ringknoten. Ein ausgezeichneter Knoten w strikt ausserhalb des gemeinsamen Rings liegt also auf genau einer Seite, und sein Grad bleibt dort gleich. Für die entstehenden Graphen G₁, G₂, mit w in G₁, gilt

    12 c(G)   = c(G₁)   c(G₂),
    12 c(G−w) = c(G₁−w) c(G₂).

Dies folgt durch die zwölf gleichwertigen Farbpaarungen an der Kante uv. Folglich überträgt sich S an w von den kleineren Graphen. Dasselbe Argument gilt für einen ausgezeichneten Knoten strikt im Innern der Ersatzfüllung. Es setzt keine Färbbarkeit von G₂ voraus. Identifikationen von Randknoten sind damit weiterhin nicht gerechtfertigt.

**Warum die Variante a ≤ b dasselbe Vorzeichen liefert.** Sei C ein konvexer Kegel nichtnegativer Vektoren und κ > 1. Es gilt

    {κa−b : a,b ∈ C, a ≤ b} = C−C = span C.

Für w = u−v mit u,v ∈ C wähle a = u/(κ−1), b = a+v. Das beweist die schwierige Inklusion. Die übrigen folgen unmittelbar aus der Kegelstruktur. Bei den LPs mit d = 4 und 5 ist κ > 1. Die weiteren Ungleichungen in Teil A hängen nur von w ab, und die positive Normierung lässt sich im Fall eines negativen Wertes nachträglich skalieren. Deshalb müssen die drei untersuchten Varianten für den Vorzeichentest übereinstimmen. Die Zahlenwerte des normierten Minimums dürfen sich unterscheiden. Diese Aussage über die Relaxation macht a ≤ b nicht zu einer Eigenschaft echter Restpaare.

Im Raum span C ist der Test auf nichtnegative Kombinationen der projizierten Funktionale kleinerer Füllungen genau der duale Test auf Abwesenheit einer trennenden Richtung w. Dafür genügt die Trennung eines endlich erzeugten Kegels. Für das Verwenden des grösseren NC-Raums anstelle von span C genügt für die hinreichende Richtung die oben bewiesene Inklusion der echten Randvektoren. Für ein echtes Paar aus demselben Graphen bleibt die Umkehrung offen.

## Abgrenzung zu V23

[Der Beweis V23](../beweis/Beweis.md) braucht die Vermutung S an keiner Stelle. Er belegt eine untere Schranke für das direkte Fortsetzen auf ganze Kerne in einer unvermeidbaren Liste. Dabei wird eine Klasse des Rests durch die erlaubten Kempe-Wechsel bestimmt. Die Ungleichung in V22 betrifft demgegenüber jeden einzelnen Knoten des angegebenen Grads.
