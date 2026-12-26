# Vier Farben durch lokale Zählung

**Ein rechnergestützter Beweis des Vierfarbensatzes**  
Projekt 4cols · Versuch 23 · Dezember 2026

Ich beauftragte zunächst **Claude Fable 5.2** (Anthropic) mit der Entwicklung von 4cols. **Claude Opus 5.6** und **OpenAI Codex** (GPT-6) führten die Arbeit fort. Die Modelle erarbeiteten die Argumentation, schrieben die Programme, führten die Rechnungen aus und verfassten den Text.

> **Vierfarbensatz.** Jeder endliche, schleifenlose planare Graph besitzt eine Knotenfärbung mit höchstens vier Farben, in der die Enden jeder Kante verschiedene Farben haben.

Wir entfernen eine kleine Gruppe von Knoten. Eine Färbung des Rests lässt sich manchmal direkt auf die Lücke fortsetzen. Manchmal muss man zuerst zwei Farben auf einer zusammenhängenden Komponente tauschen. Entscheidend ist, wie viele Färbungen des Rests bereits passen.

![Derselbe Sechserring vor und nach einem Farbwechsel und mit ausgefülltem Kern.](grafik/einstieg.svg)

*Eine Färbung mit der Randfolge 010101 blockiert den gezeigten Kern. Nach einem Wechsel an einer Ecke ist die Randfolge 010121. Jetzt lässt sich der Kern ausfüllen. Die Zahlen sind Farben. Lies den Ring von links oben im Uhrzeigersinn. Abschnitt 1 rechnet das Beispiel aus.*

### Was die Rechnung beweist

Für die 6929 Kerne der beigefügten Liste gilt eine gemeinsame Schranke. Hat der Rand der Lücke die Länge k, so lässt sich in **jeder Kempe-Klasse** des Rests mindestens der folgende Anteil ohne Änderung der vorhandenen Farben fortsetzen.

> **Anteil ≥ 1 / (2<sup>k−1</sup> − 1), 6 ≤ k ≤ 15.**

Eine zweite Rechnung zeigt, dass jede für ein kleinstes Gegenbeispiel noch in Betracht kommende Triangulierung einen dieser Kerne enthält. Aus beiden Aussagen zusammen folgt der Satz.

Der Text enthält die geometrischen und kombinatorischen Beweise. Die grossen endlichen Fallunterscheidungen gehören als nachprüfbare Rechnungen dazu. Zum Nachrechnen braucht man Python, C++17 und eine externe Regeldatei (Abschnitt 18). Die Prüfung setzt den Vierfarbensatz an keiner Stelle voraus.

## 1. Was genau wird gezählt?

Eine **Kempe-Änderung** vertauscht zwei Farben auf einer Zusammenhangskomponente des von diesen Farben aufgespannten Teilgraphen. Einzelne Knoten sind zulässig. Das Ergebnis ist eine eigentliche Färbung. Färbungen, die durch endlich viele solche Schritte ineinander übergehen, bilden eine **Kempe-Klasse**.

Wir zählen mit den vier benannten Farben 0, 1, 2, 3. Sei K eine Menge zu entfernender Knoten in einer sphärischen Triangulierung T und H = T − K. Zu einer Menge A von Färbungen von H bezeichne E(A) die Zahl ihrer Mitglieder, die sich unverändert auf T fortsetzen lassen. Mehrere Fortsetzungen desselben Mitglieds zählen dabei **einmal**. Die Zahl aller Färbungen bezeichnen wir mit c.

### Das Beispiel aus der Abbildung

Der erste Eintrag der Liste hat einen Rand 1,…,6 und vier innere Knoten 7,…,10. Diese bilden zwei Dreiecke mit gemeinsamer Kante 7–9. Ihre Nachbarn auf dem Rand stehen in der Tabelle.

| Innerer Knoten | Randnachbarn | Farbe bei Rand 010121 |
|---:|:---|---:|
| 7 | 1, 2 | 2 |
| 8 | 2, 3, 4 | 3 |
| 9 | 4, 5 | 0 |
| 10 | 5, 6, 1 | 3 |

Bei Rand 010101 blieben für alle vier inneren Knoten nur die Farben 2 und 3. Das ist bereits auf einem Dreieck unmöglich.

Ergänzen wir aussen eine Kante xy, wobei x an 1, 2, 3, 6 und y an 3, 4, 5, 6 grenzt. So entsteht die Ikosaederzeichnung. Bei x = 2 und y = 3 ist der Randknoten 5 in der Komponente der Farben 0 und 2 allein. Sein Wechsel von 0 nach 2 bewirkt genau den Übergang im Bild.

Eine direkte Aufzählung ergibt 312 Färbungen von H. Davon lassen sich 192 direkt fortsetzen. Die vollständige Zeichnung T hat 240 Färbungen. Der Unterschied zwischen 192 und 240 erklärt, weshalb die spätere Rechnung pro Randtyp nur die Frage nach mindestens einer Fortsetzung stellt.

### Die beiden Aufgaben

Wir werden aus der Struktur von T eine geeignete Lücke erzwingen und für jede erlaubte Lücke eine positive untere Schranke für E(A) beweisen. Für den Widerspruch genügt A gleich der Menge aller Färbungen von H. Die stärkere Aussage für jede Klasse folgt aus derselben Rechnung.

## 2. Farbwechsel am Rand einer Fläche

Sei H ein zusammenhängender ebener Graph auf der Sphäre. Alle Flächen ausser der ausgezeichneten Fläche f seien Dreiecke. Wir lesen den Rand von f als geschlossenen Gang der Länge k. Ein Knoten darf mehrfach erscheinen. Bei einer Brücke zählen beide Ufer.

### Von Knotenfarben zu Kantendifferenzen

Identifiziere die vier Farben mit den Paaren von Nullen und Einsen, in der Reihenfolge 00, 01, 10, 11. Addiert wird koordinatenweise modulo zwei. An die Kante uv schreiben wir die Summe der beiden Knotenfarben. Diese **Differenz** ist 1, 2 oder 3. Ihre Summe um den Rand ist null. Umgekehrt bestimmt das Differenzenwort zusammen mit einer Anfangsfarbe die ganze Randfolge.

Auf jedem Dreieck kommen alle drei Differenzen vor. Jede Permutation der drei Nichtnullwerte respektiert die Addition, denn die Summe zweier verschiedener Nichtnullwerte ist der dritte. Zusammen mit den vier Translationen ergeben sich alle 24 Permutationen der Knotenfarben. Ein **Typ** ist ein Randwort bis auf diese Farbbenennung. Die Positionen am Rand bleiben beschriftet.

### Das Bahnenlemma

Fixiere eine Differenz p aus {1, 2, 3}. Markiere an der Fläche f alle Kantenauftritte, deren Differenz von p verschieden ist. In jedem Dreieck verbinden wir die Mittelpunkte seiner beiden so ausgewählten Kanten. Auf der Seite von f enden die Linien an getrennten Randplätzen. Verbindet eine Brückenkante zwei solche Plätze direkt, so ist das ebenfalls ein Weg.

Die Linien sind Kreise und paarweise disjunkte Wege. Die Wege paaren die markierten Randplätze ohne Kreuzung. Für jedes Paar lassen sich an beiden Enden gleichzeitig die zwei von p verschiedenen Differenzen vertauschen. Alle diese Schalter dürfen unabhängig betätigt werden, durch Kempe-Änderungen in H.

**Beweis.** Schliesse einen der Wege durch einen Bogen in f zu einer einfachen geschlossenen Kurve. In der üblichen Dualzeichnung schneidet diese Kurve genau die zu dem Weg gehörenden Kanten, jede einmal. Für eine Brücke schneidet sie nur diese Kante. Addiere p zu den Knotenfarben auf einer Seite. Genau die geschnittenen Differenzen wechseln. Keine von ihnen war p, also bleibt die Färbung eigentlich.

Die Translation um p vertauscht zwei disjunkte Farbpaare. Keine Zusammenhangskomponente zu einem dieser Farbpaare überschreitet den Schnitt, denn jede ihrer Kanten hätte Differenz p. Die Translation ist daher eine Folge einzelner Kempe-Änderungen. Sie erhält die Menge der Kanten mit Differenz p und damit die ganze Wegzerlegung. Weitere Wege bleiben unabhängig schaltbar.

## 3. Warum die Häufigkeiten zusammenpassen

Fixiere für jede Kurve die zu übersetzende Seite, etwa diejenige ohne einen festen Bezugsknoten. Für dieselbe Menge von Kanten mit Differenz p sind die Kurven und die gewählten Knotenmengen fest. Die Operationen kommutieren und sind involutiv. Verschiedene Schalterstellungen unterscheiden sich an mindestens einem Paar von Randplätzen. Bei m Wegen zerfällt daher jede unter Kempe-Änderungen abgeschlossene Menge von Färbungen in Bahnen mit genau 2<sup>m</sup> Färbungen, wenn man zuerst nach dieser Kantenmenge aufteilt.

![Zwei nichtkreuzende Paarungen von vier markierten Randplätzen mit den zugehörigen Differenzen.](grafik/paarung.svg)

*Bei vier markierten Plätzen gibt es zwei Paarungen. Im Bild sind die übrigen Plätze grau. Die Linien zeigen mögliche Verbindungen im triangulierten Teil. Der Wechsel eines Paares betrifft seine beiden Enden.*

Das Lemma hat zwei Folgen. Erstens enthält die Menge der auftretenden Typen mit jedem Typ und für jedes p mindestens eine volle Bahn zu einer nichtkreuzenden Paarung. Zweitens erscheinen die konkreten Wörter innerhalb jeder solchen Bahn gleich oft. Dabei ist die Menge der Kanten mit Differenz p im ganzen Rest fest, nicht nur am Rand. Die erste Folge genügt für kleine Trennkreise. Die zweite liefert die Zählschranke.

### Ein kleinstes Gegenbeispiel

Nehmen wir jetzt an, es gebe einen nicht vierfärbbaren planaren Graphen. Mehrfachkanten ändern die Färbungen nicht. Wähle einen einfachen solchen Graphen mit möglichst wenigen Knoten und ergänze ihn auf denselben Knoten kantenmaximal planar. Ein kantenmaximaler einfacher planarer Graph mit mindestens drei Knoten ist eine sphärische Triangulierung. Wir nennen sie T. Alle kleineren planaren Graphen sind vierfärbbar.

Ein Knoten vom Grad höchstens drei lässt sich nach dem Löschen wieder einfärben. Bei Grad vier seien die Nachbarn a, b, c, d zyklisch angeordnet. Falls sie vier verschiedene Farben haben, können nicht zugleich ein Zweifarbenweg von a nach c in ihren beiden Farben und ein solcher von b nach d in den anderen beiden Farben vorliegen. Die disjunkten Wege müssten einander kreuzen. Bei einem fehlenden Weg macht ein Wechsel in der Komponente eines Endpunkts dessen Farbe frei. Also hat T Mindestgrad fünf.

Ein Dreieck mit Knoten auf beiden Seiten ist unmöglich. Die beiden kleineren Seiten lassen sich nach einer Umbenennung der drei Randfarben zusammenfügen.

## 4. Trennkreise der Längen vier und fünf

Wir zeigen, dass kein Viererkreis auf beiden Seiten mindestens einen Knoten und kein Fünferkreis auf beiden Seiten mindestens zwei Knoten haben kann. Betrachte jeweils eine der beiden geschlossenen Seiten. Ihre erreichbaren Randtypen bilden eine Menge M, die die erste Folgerung des Bahnenlemmas erfüllt.

Für jede Randecke kann man auf der anderen Seite alle Diagonalen von dieser Ecke aus einzeichnen. Der so entstandene kleinere planare Graph ist färbbar. Doppelt auftretende Kanten sind unschädlich. Also gibt es in M für jede Ecke einen Typ, in dem ihre Farbe einmalig ist. Beim Fünferkreis kann man auf der anderen Seite auch eine einzige, mit allen Ecken verbundene Mitte einfügen. Somit enthält M mindestens einen Typ mit drei Farben.

**Vier Ecken.** Die Typen sind 0101, 0102, 0121 und 0123. Fehlt 0123, erzwingen die Diagonalen sowohl 0102 als auch 0121. Ist 0123 vorhanden, so wähle p = 2. Das Differenzenwort ist 1313. Jede der beiden nichtkreuzenden Paarungen liefert durch einen Wechsel 0102 oder 0121 bis auf Umbenennung. Zwei solche Mengen M schneiden sich daher.

**Fünf Ecken.** Rechne die Indizes modulo fünf. Bezeichne mit Aᵢ den dreifarbigen Typ mit einmaliger Farbe an i. Bᵢ sei der vierfarbige Typ mit gleicher Farbe an i−1 und i+1. Das sind alle zehn Typen. Für jedes Vorzeichen h = ±1 gilt

> Aᵢ in M erzwingt A<sub>i+h</sub> oder B<sub>i+2h</sub> in M.  
> Bᵢ in M erzwingt B<sub>i+2h</sub> oder A<sub>i−2h</sub> in M.

Dafür genügt i = 0. Die Folgen 01212 und 01231 haben die Typen A₀ und B₀. Ihre Differenzen sind 13332 und 13121. Wählt man jeweils einen der beiden nur einmal auftretenden Buchstaben als p, bleiben vier markierte Plätze. An ihnen liefert das Schalten des ersten Paars der beiden möglichen Paarungen genau die angegebenen Alternativen.

Wir klassifizieren im nächsten Abschnitt die benötigten Teilmengen. Dieselbe Aussage wird von der Datei `klein.py` durch vollständiges Aufzählen gegengeprüft.

## 5. Drei Formen genügen beim Fünfeck

Sei I die nichtleere Menge der Indizes i mit Aᵢ in M. Wir zeigen, dass M eine der folgenden Mengen enthält. Die beiden unteren Zeilen stehen für je fünf zyklische Verschiebungen.

| Familie | Erforderliche A-Typen | Erforderliche B-Typen |
|:---|:---|:---|
| F | alle fünf | keine |
| Pᵢ | Aᵢ | Bᵢ, B<sub>i−2</sub>, B<sub>i+2</sub> |
| Qᵢ | A<sub>i−1</sub>, Aᵢ, A<sub>i+1</sub> | B<sub>i−2</sub>, B<sub>i+2</sub> |

Falls I alle Indizes enthält, haben wir F. Hat I ein isoliertes Element i, so erzwingt Aᵢ beide B-Typen an i±2. Der Typ an i+2 erzwingt nun Bᵢ, denn A<sub>i−1</sub> fehlt. Das gibt Pᵢ.

Sonst ist I ein einziger zusammenhängender Abschnitt mit zwei, drei oder vier Elementen. Zwei getrennte Abschnitte mit jeweils mindestens zwei Elementen bräuchten zusammen mit den Lücken mindestens sechs Plätze.

- **Zwei Elemente.** Sei I = {0,1}. Die Wechsel erzwingen B₃. In einem Typ von M muss die Farbe an Ecke 2 einmalig sein. Dazu braucht es hier B₀, B₂ oder B₄. Bei B₀ folgt B₂, bei B₂ folgt B₀, jeweils wegen eines fehlenden A-Typs. Das ergibt P₀. Bei B₄ folgt B₁ und damit P₁.
- **Drei Elemente.** Sei I = {4,0,1}. Die beiden äusseren A-Typen erzwingen B₂ und B₃. Das ergibt Q₀.
- **Vier Elemente.** Sei I = {1,2,3,4}. Die beiden äusseren A-Typen erzwingen B₄ und B₁. Die Farbe an Ecke 0 muss einmalig vorkommen können. Dafür braucht es B₀, B₂ oder B₃. Das ergibt der Reihe nach Q₂, P₄ oder P₁.

Zwei P-Mengen schneiden sich in einem B-Typ, zwei Q-Mengen in einem A-Typ. Pᵢ und Qⱼ haben Aᵢ gemeinsam, wenn i gleich j oder benachbart ist. Sonst haben sie Bᵢ gemeinsam. F schneidet alle Mengen.

Die beiden Seiten des Kreises besitzen folglich einen gemeinsamen Typ. Nach einer Farbpermutation lassen sich ihre Färbungen zusammenfügen. Damit sind die in Abschnitt 4 genannten Trennkreise ausgeschlossen.

Die vollständige Gegenprobe findet für vier bzw. fünf Ecken 9 bzw. 153 nichtleere, unter den Paarungsbedingungen konsistente Typmengen. Die Einfülltests lassen 7 bzw. 142 übrig. Alle 28 bzw. 10 153 ungeordneten Paare einschliesslich der gleichen Mengen schneiden sich.

## 6. Die Umgebung einer Nabe

Wir betrachten jetzt eine beliebige einfache sphärische Triangulierung T mit Mindestgrad fünf und den in den Abschnitten 3 bis 5 bewiesenen Trennkreisbedingungen. Eine solche Triangulierung nennen wir hier **intern sechszusammenhängend**.

Sei v eine Nabe vom Grad d. Ihre Nachbarn sᵢ, die Speichenknoten, bilden in zyklischer Reihenfolge einen sehnenlosen Kreis. Eine Sehne ergäbe mit v ein trennendes Dreieck. Zu jeder Kante sᵢs<sub>i+1</sub> gibt es auf der von v abgewandten Seite einen dritten Dreiecksknoten hᵢ, den **Hut**.

![Eine Nabe, ihre Speichen, die Hüte und weitere Knoten in den Fächern.](grafik/rad.svg)

*Der Aussenweg an sᵢ führt von h<sub>i−1</sub> nach hᵢ. Dazwischen liegen genau deg(sᵢ)−5 weitere Knoten, die Fächerknoten.*

### Weshalb alle eingezeichneten Plätze verschieden sind

Ein äusserer Knoten kann nicht zwei nicht benachbarte Speichenknoten berühren. Sonst bilden diese mit ihm und v einen Viererkreis, auf dessen beiden Seiten weitere Speichenknoten liegen. Zwei aufeinanderfolgende Speichenknoten haben ausser v nur ihren Hut als gemeinsamen Nachbarn, da jedes Dreieck ein Flächendreieck ist. Die Nachbarfolge an einem Speichenknoten enthält keine Wiederholung. Das beweist die Behauptung und liefert den äusseren Kreis der Zeichnung.

### Weshalb keine unbekannten Kanten hinzukommen

Die eingezeichneten Dreiecke füllen die Scheibe bis zum äusseren Kreis. Eine zusätzliche Kante xy müsste eine Sehne dieses Kreises auf dessen Aussenseite sein. Teilen x und y einen Speichenknoten als Nachbarn, erzwingt das Flächendreieck schon ihre Nachbarschaft auf dem Kreis. Andernfalls wähle je einen benachbarten Speichenknoten a von x und b von y. Bei benachbarten a und b wäre xaby ein sehnenloser Viererkreis. Er trennt, da jede leere Seite zur Triangulierung eine Diagonale bräuchte.

Bei nicht benachbarten a und b trennt der Fünferkreis vaxyb. Auf jeder Seite liegt ein Speichenknoten zwischen a und b. Auf jeder Seite liegt auch ein weiterer äusserer Knoten auf dem entsprechenden Kreisbogen zwischen x und y, da xy eine Sehne ist. Das widerspricht Abschnitt 5. Damit ist die gesamte Zeichnung induziert.

## 7. Vom Kern zur Lücke

Eine Listenkonfiguration besteht aus einer triangulierten Scheibe mit einem einfachen, sehnenlosen k-Ring und den inneren Knoten K. Diese bilden den **Kern**. Für jeden inneren Knoten ist sein Grad in der Scheibe vorgeschrieben. Die ganze Scheibe mit Ring heisst **freie Vervollständigung** des Kerns. Die Nummern 1 bis k bezeichnen die Ringknoten.

![Die Kerne 1 und 7 mit den freien Vervollständigungen. In Nummer 7 trennt Knoten 10 den Kern.](grafik/kerne.svg)

*Links hat der Kern zwei Dreiecke mit gemeinsamer Kante. Rechts zerfällt der Kern beim Entfernen von Knoten 10 in zwei Teile. Die Zahlen sind jetzt Knotennummern.*

Der Prüfer kontrolliert für jede Scheibe die zyklischen Nachbarlisten, den Ringumlauf, alle orientierten Dreiecke und die Gleichung |E| = 3|V|−3−k. Die Gegenkanten und die zyklischen Drehungen jedes Dreiecks müssen vorhanden sein. Mit der einen Ringfläche bilden die Listen somit eine zusammenhängende orientierte Flächenzeichnung der Euler-Charakteristik zwei. Nach Entfernen der Ringfläche ist sie eine Scheibe.

Der Kern ist zusammenhängend, jede Kernkante liegt in einem Kerndreieck. An jedem Kernknoten bilden die Ringnachbarn in der Rotation höchstens einen Abschnitt. Die einzige erlaubte Ausnahme ist ein Schnittknoten mit zwei Komponenten nach seinem Entfernen. Dort gibt es genau zwei Abschnitte mit je einem Ringnachbarn. Das prüft das Programm an jedem Knoten. Von den 6929 Kernen haben 6017 keinen und 912 genau einen Schnittknoten.

### Vorkommen in T

Ein Vorkommen ist ein injektives Bild des Kerns in der Zeichnung aus Abschnitt 6. Der Prüfer vergleicht sämtliche Kanten und Nichtkanten zwischen Bildknoten, die vorgeschriebenen Grade und die Dreiecke im gleichen Umlaufsinn, gegebenenfalls nach einer gemeinsamen Spiegelung.

Damit steht auch die Reihenfolge der inneren Nachbarn und der Lücken dazwischen fest. Jede im Kern durch ein Dreieck vorgeschriebene Folge zweier Nachbarn ist in T unmittelbar aufeinanderfolgend. Bei einem Abschnitt von äusseren Nachbarn bestimmt die Gradgleichheit seine Länge. Bei zwei Abschnitten können die Enden aus verschiedenen Komponenten nicht unmittelbar folgen, sonst gäbe es zwischen diesen Komponenten eine Dreieckskante. Es bleiben genau zwei Plätze, also einer je Abschnitt.


## 8. Der Rand darf sich selbst berühren

Beim Einsetzen eines Kerns in T sind die **Kernknoten** verschieden. Für die Ringknoten der freien Vervollständigung ist eine solche Forderung unzulässig. Wir begründen hier, weshalb der Randgang der tatsächlichen Lücke trotzdem genügt.

### Die Abbildung der Ringplätze

Die äusseren Nachbarn jedes Kernknotens lassen sich nach Abschnitt 7 in der vorgeschriebenen Reihenfolge ablesen. Ein Ringknoten kann an mehrere Kernknoten angrenzen. Seine inneren Nachbarn bilden in der Scheibe eine zusammenhängende Folge, weil der Ring keine Sehnen hat. Zu zwei aufeinanderfolgenden inneren Nachbarn ist er der dritte Knoten auf der vorgeschriebenen Seite ihrer gemeinsamen Kante. Diese Dreiecksspitze ist in T eindeutig. Somit ergeben alle Ablesungen desselben Ringknotens denselben Bildknoten.

Dadurch entsteht eine Abbildung der freien Vervollständigung in T. Sie ist auf dem Kern injektiv. Kein Ringknoten fällt auf den Kern, da das Kernbild induziert ist und alle inneren Nachbarn bereits erfasst sind. Verschiedene Ringknoten dürfen auf denselben äusseren Knoten fallen. Aufeinanderfolgende Ringknoten bleiben verschieden, denn sie bilden mit einem Kernknoten ein Flächendreieck.

### Die Fläche nach dem Löschen

In H = T − K ist das Bild des Rings ein geschlossener Gang. Er enthält jeden äusseren Nachbarn des Kerns. Jede Komponente von H muss wegen des Zusammenhangs von T einen solchen Nachbarn enthalten. Also ist H zusammenhängend.

Alle Dreiecke, die einen Kernknoten treffen, vereinigen sich nach dem Löschen zu einer Fläche, weil der Kern zusammenhängend ist. Die übrigen Dreiecke bleiben Flächen. Ein Randauftritt an der neuen Fläche kommt genau von einem Dreieck mit einem Kernknoten und zwei äusseren Nachbarn. Die oben beschriebene Reihenfolge verknüpft diese Auftritte genau wie im freien Ring. Eine Kante mit zwei solchen Seiten tritt zweimal auf. Der Randgang hat also Länge k.

### Wann passt eine Färbung?

Eine Färbung von H liefert durch Zurücklesen eine Färbung des freien Rings. Sie lässt sich genau dann auf T erweitern, wenn diese Ringfärbung auf die freie Vervollständigung erweiterbar ist. In der einen Richtung liest man die Farben ab. In der anderen übernimmt man die gefundenen Farben auf den Kern. Jede Kante mit mindestens einem Kernende ist berücksichtigt. Zusammengefallene Randplätze tragen schon vor der Erweiterung dieselbe Farbe.

## 9. Das Zähllemma

Für einen Randtyp t und eine gewählte Differenz p heisse S die Menge der Randpositionen mit Differenz ungleich p. Sie hat gerade Grösse 2m. Denn bei einem geschlossenen Wort haben die drei Buchstabenanzahlen dieselbe Parität. Wir verwenden für die drei Auswahlen von p je ein ganzzahliges **Gewicht**. Es hängt nur vom Typ und der Menge S ab. Eine beliebige Farbbenennung lässt diese Zuordnung unverändert.

Ist das Wort nicht konstant, sind die drei Mengen S verschieden. Beim konstanten Wort sind zwei Mengen voll und eine ist leer. Die vollen erhalten dasselbe Gewicht, werden in der Summe über p aber zweimal gezählt. Für die leere Menge muss das Gewicht nichtnegativ sein.

### Drei nachprüfbare Bedingungen

Ein Typ ist **gut**, wenn er auf die freie Vervollständigung fortsetzbar ist. Schreibe y(t,S) für ein Gewicht und g(t) für die Summe seiner drei Gewichte, mit Vielfachheit. Gesucht sind ganze Zahlen a > 0, b ≥ 0 mit folgenden Eigenschaften.

1. Für jede Wahl von S und jede nichtkreuzende Paarung von S ist die Summe der zugehörigen Gewichte auf **jeder Bahn** der Paarwechsel nichtnegativ.
2. Für jeden nicht guten Typ t gilt g(t) ≤ −a.
3. Für jeden guten Typ t gilt g(t) ≤ b.

**Lemma.** Für jede unter Kempe-Änderungen abgeschlossene Menge A von Färbungen des Rests H gilt

> (a + b) E(A) ≥ a |A|.

**Beweis.** Bei festem p zerlegen wir A wie in Abschnitt 3 in Bahnen. Bedingung 1 gibt in jeder Bahn eine nichtnegative Summe. Für m = 0 gilt dies durch das Gewicht der leeren Menge. Summiere über die drei tatsächlichen Werte von p. Jede Färbung α trägt jetzt genau g(t(α)) bei. Wegen Abschnitt 8 und der Bedingungen 2 und 3 folgt

> 0 ≤ ∑<sub>α in A</sub> g(t(α)) ≤ b E(A) − a (|A| − E(A)).

Umstellen beweist die Behauptung. Es ist keine Gleichverteilung zwischen unterschiedlichen Bahnen nötig. Insbesondere braucht man nicht anzunehmen, dass alle Färbungen des Rests durch Kempe-Änderungen auseinander hervorgehen.

## 10. Die vollständige Liste der Bahnen

Der Zähler erzeugt alle Differenzenwörter mit Summe null. Die Buchstaben werden bei ihrem ersten Auftreten der Reihe nach 1, 2, 3 genannt. Die k Positionen werden weder gedreht noch gespiegelt. Für jedes einzelne S mit 2m > 0 Plätzen nennen wir p nun 3 und den ersten von 3 verschiedenen Buchstaben 1. Diese Normierung bestimmt die beiden anderen Buchstabenbezeichnungen.

Von den 2m Stellen in S sind die mittleren 2m−2 frei mit 1 und 2 besetzbar. Die letzte Stelle ist erzwungen, weil die Anzahl der Zweien gleich k modulo zwei ist. Ausserhalb von S steht 3. Diese Beschreibung erfasst für jeden nicht konstanten Typ jede der drei Wahlen von p genau einmal. Beim konstanten Wort werden die beiden gleichen Gewichte wie in Abschnitt 9 behandelt.

### Eine Paarung, mehrere Bahnen

Der erste markierte Platz wird mit einem Platz gerader laufender Nummer gepaart. Auf den beiden dadurch begrenzten geraden Teilintervallen setzt man die Konstruktion rekursiv fort. Das gibt genau die nichtkreuzenden Paarungen. Ihre Anzahl ist die Catalan-Zahl C<sub>m</sub> = binom(2m,m)/(m+1).

Das Umschalten aller Paare zugleich benennt die beiden aktiven Farben um. Man kann also das Paar des ersten markierten Platzes festhalten. Die übrigen m−1 Schalter erzeugen je Bahn 2<sup>m−1</sup> verschiedene normierte Wörter. Jedes davon steht in der unnormierten Bahn zweimal. Für das Vorzeichen der Summe spielt dieser Faktor zwei keine Rolle. Bei festem S und fester Paarung gibt es 2<sup>2m−2</sup> Wörter, also 2<sup>m−1</sup> Bahnen.

Für die Zahl der zu prüfenden Bahnsummen ohne den leeren Träger ergibt sich

> N(k) = ∑<sub>1 ≤ m ≤ k/2</sub> binom(k,2m) C<sub>m</sub> 2<sup>m−1</sup>.

Der Prüfer kontrolliert die Paarungen zusätzlich über alle ausgeglichenen Klammerwörter. Innerhalb einer Bahn muss die Parität der Anzahl der Zweien in jedem Paar fest sein. Diese Paritäten bestimmen zusammen mit der Normierung genau eine Bahn. Ausserdem wird für jeden Typ nochmals aus dem Wort rekonstruiert, in welchen Blöcken und an welcher Stelle er vorkommen muss.

Für die guten Typen durchsucht das Programm alle eigentlichen Knotenfärbungen der Scheibe. Ein festes Dreieck erhält die Farben 0, 1, 2. Jede vollständige Färbung ist durch genau eine Farbpermutation auf diese Form bringbar. Beim Erreichen eines Blattes wird der tatsächlich gelesene Randtyp markiert.

## 11. Der quantitative Nachweis

**Rechenlemma I.** Zu jedem Listeneintrag mit Ringlänge k gibt es Gewichte aus Abschnitt 9 mit

> b ≤ (2<sup>k−1</sup> − 2) a.

Der Beleg besteht aus den Zeichnungen, den Erzeugungsparametern der ganzzahligen Gewichte und ihrer vollständigen Kontrolle. Die Spalten für Typen und Bahnen geben den Umfang **pro Kern** an. Die letzte Spalte gibt das Maximum der aufgerundeten Werte (a+b)/a der geprüften Gewichte an. Kleinere Werte liefern stärkere Schranken.

| k | Kerne | Typen | Bahnen | Höchster Nenner | 2<sup>k−1</sup> − 1 |
|---:|---:|---:|---:|---:|---:|
| 6 | 1 | 31 | 95 | 18 | 31 |
| 7 | 1 | 91 | 301 | 26 | 63 |
| 8 | 5 | 274 | 980 | 127 | 127 |
| 9 | 15 | 820 | 3 228 | 255 | 255 |
| 10 | 62 | 2 461 | 10 797 | 509 | 511 |
| 11 | 216 | 7 381 | 36 487 | 1 010 | 1 023 |
| 12 | 717 | 22 144 | 124 542 | 2 045 | 2 047 |
| 13 | 1 598 | 66 430 | 428 506 | 4 078 | 4 095 |
| 14 | 2 318 | 199 291 | 1 485 003 | 8 178 | 8 191 |
| 15 | 1 996 | 597 871 | 5 178 161 | 16 315 | 16 383 |

### Wie sich das Ergebnis prüfen lässt

Pro Kern konstruiert die Funktion **verify** in zaehlen.cpp aus den fertigen Gewichten die tatsächlichen Schranken. Sie bestimmt a als Minimum von −g über die nicht guten Typen und b als Maximum von 0 und den g der guten Typen. Sie prüft jede einzelne Bahnsumme. Dann prüft der Aufrufer die Ungleichung des Rechenlemmas als ganzzahligen Vergleich. Die Erzeugung der Gewichte steht in Abschnitt 17, die Prüfanleitung in Abschnitt 18.

Insgesamt werden 1 779 100 112 Paare aus Listeneintrag und Typ betrachtet. Davon sind 181 541 757 gut. Die Endkontrolle umfasst 14 560 499 834 Bahnsummen mit nichtleerem Träger. Hinzu kommt bei jedem der 3103 geraden Ringe die Prüfung des konstanten Typs einschliesslich des leeren Trägers. Die Einträge in der Parametertabelle werden mit den neu berechneten Zahlen verglichen.

Zusammen mit dem Zähllemma ergibt sich für jede abgeschlossene Färbungsmenge A

> (2<sup>k−1</sup> − 1) E(A) ≥ |A|.

## 12. Wo die Schranke erreicht wird

In Konfiguration 7 ist k = 8. Die 274 Typen zerfallen in 111 gute und 163 übrige. Die Datei preise7.txt enthält drei ganze Gewichte je Typ. Ihre Kontrolle ergibt a = 2 und b = 252. Also ist E(A) ≥ |A|/127.

### Ein exaktes Gegenstück im Modell

Man kann den Informationsgehalt der Bahnen allein beschreiben. Gib jedem Typ t eine Masse w(t) ≥ 0. Zu jeder nichtleeren Menge S von markierten Plätzen fordern wir, dass sich die zugehörigen Massen als nichtnegative Summe von Bahnen darstellen lassen. Eine Bahn mit Faktor r liefert an jedem ihrer normierten Wörter die Masse r.

Beim konstanten Typ zählt die volle Menge zweimal, die leere einmal. Das folgt bereits durch Aufsummieren über die drei Werte von p. Jedes nicht konstante Wort gehört einmal zu jedem seiner drei verschiedenen Träger. Die echten Typzahlen einer abgeschlossenen Menge von Färbungen erfüllen diese Bedingungen nach den Abschnitten 2 und 3.

Die Rechnung aus Abschnitt 9 gilt unverändert für solche Massen. Man multipliziert die Bahnsummen mit den nichtnegativen Faktoren und summiert sie. Für Konfiguration 7 gibt es Massen mit

> ∑ w(t) = 127,  ∑<sub>t gut</sub> w(t) = 1.

Die Datei massen7.txt listet dazu 112 gewichtete Bahnen auf. Jede Zeile enthält zuerst den positiven Faktor und danach die Nummern der Gewichte in einer Bahn. Diese Nummern beginnen bei null und folgen der zeilenweisen Ordnung von preise7.txt. Die erste Zeile der Gewichte ist der konstante Typ. Seine zwei gleichen vollen Einträge werden in Spalte 0 zusammengefasst. Spalte 2 gehört zum leeren Träger.

**Gegenprobe.** Das Programm gegenprobe.py beginnt mit Knotenfärbungen des Kreises. Es bildet alle Bahnen durch direktes Schalten und berechnet die Fortsetzungen jeder Randfärbung gesondert. Jede Zeile der Massendatei muss eine seiner Bahnen sein. Nach dem Addieren müssen für jeden nicht konstanten Typ die drei Spaltensummen gleich sein. Beim konstanten Typ muss die volle Summe das Doppelte der leeren betragen. Die gemeinsamen Werte ergeben genau die beiden Summen oben.

Damit ist 1/127 für diesen Kern mit den Bahnenbedingungen allein bestmöglich. Eine Realisierung der Massen durch einen tatsächlichen ebenen Restgraphen wird nicht behauptet.

## 13. Wie ein Kern erzwungen wird

**Rechenlemma II.** Jede intern sechszusammenhängende sphärische Triangulierung enthält mindestens ein Vorkommen aus Abschnitt 7.

Zur Vorbereitung erhält jeder Knoten v die ganzzahlige Anfangsladung 10(6−deg(v)). Aus der Eulerschen Formel und 3|F| = 2|E| folgt |E| = 3|V|−6. Deshalb gilt

> ∑<sub>v</sub> 10(6−deg(v)) = 60|V| − 20|E| = 120.

Wir orientieren die Sphäre ein für alle Mal. An jeder gerichteten Kante werden die 272 Einträge der Regeldatei ausgewertet. Jeder passende Eintrag verschiebt **genau eine Einheit** von der Quelle zum Ziel. Auch wenn zwei Einträge dieselbe Bedingung haben, werden beide ausgeführt. Damit bleibt die Summe genau 120. Es gibt also eine Nabe mit positiver Endladung.

### Was ein Regeleintrag bedeutet

Die Plätze 0 und 1 der Regel sind Quelle und Ziel. Für jeden weiteren genannten Platz z liefern die beiden festen Tabellen U und V im Prüfer zwei bereits bestimmte Plätze. Der neue Platz ist der dritte Knoten des in der gewählten Orientierung an dieser Kante liegenden Flächendreiecks. Ein Spiegeleintrag vertauscht die beiden Argumente bei jedem solchen Schritt. Jeder genannte Platz hat ein vorgeschriebenes Gradintervall. Alle Tests müssen erfüllt sein.

Die Gradwerte werden für diese Tests bei 9 abgeschnitten. Die Kategorie 9 umfasst damit jeden Grad ab 9. Die ersten beiden Einträge geben beispielsweise für eine Kante von Grad 5 zu Grad mindestens 6 zusammen zwei Einheiten. Bei der Anfangsladung bleibt stets der wirkliche Grad massgebend.

### Konsistenz an beiden Enden

An jeder Nabe testen wir eingehende und ausgehende Einträge getrennt. Die einzige Wahl besteht darin, in welcher Richtung die betreffende Kante behandelt wird. Die Funktion **place** rekonstruiert jede Folge orientierter Dreiecke in der Zeichnung aus Abschnitt 6. Ein Fächerplatz darf erst auftreten, wenn der tragende Speichenknoten bereits den passenden Grad zwischen 5 und 8 hat. Der Prüfer fordert Eindeutigkeit und verschiedene Plätze.

Beide Enden lesen dieselbe gerichtete Kante mit derselben Orientierung und denselben Dreiecken. Dadurch ist ein positiver Eintrag an einem Ende genau der negative am anderen. Das Programm prüft auch, dass zu jedem Test der gespiegelte Test vorhanden ist oder dieselben Bedingungen liefert. Das erlaubt im nächsten Schritt Spiegelungen der Nabenzeichnung.

## 14. Die endliche Fallprüfung für Grad 5 bis 11

Ein **Gradbereich** ordnet jedem möglichen Platz der Zeichnung eine nichtleere Teilmenge von {5,6,7,8,9} zu. Er beschreibt alle Kombinationen dieser Werte. Formale Werte für nicht vorhandene Fächerplätze dürfen frei ergänzt werden. Eine tatsächliche Bedingung an einen solchen Platz enthält immer auch den passenden Speichengrad.

Die Datei bilder.txt enthält 11 791 Vorschläge für Kernbilder bis auf Drehung. Jede Zeile nennt den Nabengrad, die Kernnummer und der Reihe nach die Bildplätze der Kernknoten. Fächerplätze tragen zusätzlich den festen Speichengrad. Das Programm prüft jede Abbildung nach Abschnitt 7. Bei zwei benachbarten Hüten im Bild muss auch der dazwischenliegende Speichengrad feststehen, da von ihm ihre direkte Nachbarschaft abhängt.

### Vier Schritte in den Fallbäumen

- **C** teilt einen Gradbereich an einer Schwelle vollständig und disjunkt. Der Prüfer führt alle noch offenen Zweige selbst auf einem Stapel. Ein Schritt wird nur am erwarteten, offenen Zweig akzeptiert.
- **R** belegt für jede Belegung des Bereichs ein Kernbild. Wähle an jedem Platz den grössten erlaubten Wert. Ein dazu passendes Bild fordert an bestimmten Plätzen genaue Werte. Jede Belegung, die dieses Bild verfehlt, muss an mindestens einem davon niedriger liegen. Für jeden solchen Platz entfernt man dort den Höchstwert und prüft den kleineren Bereich rekursiv. Im direkten Fall ist keine Verkleinerung mehr möglich. Jede Rekursion reduziert die Anzahl erlaubter Einzelwerte.
- **S** dreht oder spiegelt den Bereich. Schon seine Bedingungen an Speichen und Hüten müssen mit jedem noch offenen Bereich einschliesslich seiner selbst unvereinbar sein. Da die offenen und erledigten Bereiche den Ausgangsbereich zerlegen, liegt das Bild vollständig im bereits erledigten Teil. Ladung und Vorkommen bleiben unter dieser Symmetrie erhalten. Ein zirkulärer Verweis scheitert am Test auf die offenen Bereiche.
- **H** beweist obere Schranken für den Nettogewinn an einzelnen Speichen oder Speichenpaaren. Das Verfahren steht in Abschnitt 15.

Der Anfangsbereich lässt alle Werte zu. Der Prüfer akzeptiert das Ende nur mit leerem Stapel. Es genügt stets, die Behauptung für tatsächlich realisierbare Zeichnungen zu beweisen. Zusätzliche, formal mögliche Belegungen machen die Prüfung höchstens strenger.

## 15. Schranken für die Endladung

Sei tᵢ die Summe der eingehenden abzüglich der ausgehenden Einträge an der Speiche i. Ein Tripel (i,i,q) fordert tᵢ ≤ q. Bei i ≠ j fordert (i,j,q) die Ungleichung tᵢ+tⱼ ≤ q. Die Forderungen gelten jeweils unter der Annahme, dass kein Listenkern vorkommt.

### Kontrolle einer einzelnen Schranke

Ein Eintrag ist im aktuellen Gradbereich **möglich**, wenn jede seiner Forderungen noch einen erlaubten Wert trifft. Er ist **erzwungen**, wenn jede Forderung alle dort erlaubten Werte enthält. Berücksichtige für die betreffende Speiche oder das Paar alle erzwungenen Eingänge und Ausgänge mit Vorzeichen. Addiert man sämtliche noch möglichen Eingänge, erhält man eine obere Schranke. Die noch ungewissen Ausgänge dürfen weggelassen werden.

Genügt diese Obergrenze, ist der Zweig erledigt. Andernfalls darf man ihn durch einen Kernnachweis wie bei R erledigen. Im übrigen Fall unterscheidet man für einen noch offenen Eingang, ob er eintritt. Bei Eintritt schneidet man den Gradbereich mit seinen Bedingungen. Bei Nichteintritt merkt man den Test als abgelehnt und zählt ihn nicht mehr. Wird er im weiteren Verlauf erzwungen, ist dieser Zweig unmöglich. Damit ist die Fallunterscheidung erschöpfend.

### Summieren der Schranken

Jede Einzelschranke zählt doppelt. Ein Paar, dessen zwei Speichen sonst nicht vorkommen, zählt ebenfalls doppelt. Die übrigen Paare zählen einfach. Der Prüfer verlangt, dass so jede Speiche genau zweimal erfasst wird. Sei Q die entsprechend gewichtete Summe der rechten Seiten. Dann muss gelten

> 2 · Endladung ≤ 20(6−d) + Q ≤ 1.

Die Endladung ist ganzzahlig, also höchstens null. Die sieben Fallbäume haben folgende tatsächlich geprüfte Umfänge.

| Grad d | C | R | S | H | Einzeln geprüfte Schranken |
|---:|---:|---:|---:|---:|---:|
| 5 | 32 | 4 | 14 | 15 | 64 |
| 6 | 247 | 23 | 42 | 183 | 838 |
| 7 | 6 342 | 565 | 334 | 5 444 | 31 300 |
| 8 | 4 190 | 326 | 358 | 3 507 | 22 144 |
| 9 | 1 259 | 79 | 205 | 976 | 6 815 |
| 10 | 426 | 3 | 108 | 316 | 2 594 |
| 11 | 91 | 0 | 21 | 71 | 711 |

## 16. Beliebig grosse Grade und der Schluss

Bei d ≥ 12 betrachten wir nur die Kante zur Speiche s₀. Der Prüfer baut direkt einen **offenen** Streifen mit Speichen s<sub>−4</sub> bis s₄. Er schliesst die Enden nicht. Alle verwendeten Tests und alle erforderlichen Bildplätze haben Indizes zwischen −2 und 2. Die Zahl 12 dient in diesem Teil der Datei nur zur Codierung der Plätze. In jeder echten Nabenzeichnung mit d ≥ 12 sind die betrachteten Plätze gleich angeordnet. Es gibt keine zusätzliche Nachbarschaft über das Ende des Streifens und alle diese Nabengrade haben dieselbe Regelkategorie.

### Sechs Eingänge erzwingen einen Kern

Es gibt 84 mögliche eingehende Einträge und keinen ausgehenden. Für jede Auswahl von sechs verschiedenen Einträgen schneidet der Prüfer alle Gradintervalle. Ein leerer Schnitt bleibt auch nach weiteren Einschränkungen leer. Die Anzahl der nichtleeren Schnitte, nach Auswahlen gezählt, ist

| Anzahl Einträge | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| Verträgliche Auswahlen | 1 | 84 | 265 | 480 | 498 | 294 | 93 |

Die 93 Sechsergruppen ergeben 61 verschiedene Bereiche. In jedem greift die Bildprüfung aus Abschnitt 14. Es genügen die Kerne 1, 2, 3, 7, 11, 19, 23, 33 und 70. Die Datei sechser.tsv gibt alle 93 Belege an. 87 gelten sofort, sechs teilen einen Grad nochmals auf.

Beispielsweise erzwingen die Einträge 1 bis 6 den Grad fünf für s₀, s<sub>−1</sub> und die Hüte h<sub>−1</sub>, h₀. Diese vier Knoten bilden in der angegebenen Reihenfolge Kern 1. Die Kante s₀h<sub>−1</sub> trägt die beiden Dreiecke. Die beiden Hüte sind benachbart, weil der Fächer an s₀ keinen zusätzlichen Knoten hat.

Ohne Listenkern hat jede Speiche also höchstens fünf Eingänge. Damit beträgt die Endladung höchstens 10(6−d)+5d = 60−5d ≤ 0. Zusammen mit Abschnitt 15 widerspräche dies der Gesamtladung 120. Das beweist Rechenlemma II.

### Widerspruch

Im kleinsten Gegenbeispiel T wählen wir den erzwungenen Kern K. Der kleinere planare Graph H = T − K besitzt eine Färbung. Ihre Kempe-Klasse A ist nichtleer. Nach Rechenlemma I gilt E(A) ≥ |A|/(2<sup>k−1</sup>−1) > 0. Mindestens eine Färbung des Rests passt also auf den Kern. Abschnitt 8 macht daraus eine Vierfärbung von T. Das ist der Widerspruch. **Damit ist der Vierfarbensatz bewiesen.**

## 17. Wie die Gewichte erzeugt werden

Die vollständigen Gewichtstabellen für alle grossen Ringe würden viel Speicherplatz beanspruchen. Die Datei parameter.tsv enthält deshalb kurze deterministische Erzeugungsvorschriften. Für jede Nummer werden die Gewichte im Arbeitsspeicher erzeugt und sofort geprüft. Die Gültigkeit des Beweises erfordert keine Aussage über die Konvergenz der Suche.

### Erste Phase

Beginne für jeden nicht guten Typ mit den drei Gewichten −16 384. Beim konstanten nicht guten Typ lauten sie −24 576, −24 576 und 0. Gute Typen beginnen bei null. Behandle zunächst nur Bahnen ohne guten Typ.

In einem Durchgang wird für jeden Typ die letzte Änderung der ersten beiden Gewichte nochmals hinzugefügt. Bei Dämpfungsparameter d > 0 wird jede Änderung u vorher um den auf null zu gerundeten Quotienten u/d vermindert. Die dritte Stelle gleicht die Änderung der Summe aus. Vor dem ersten Durchgang ist die letzte Änderung null.

Gehe dann die Bahnen nach Trägern geordnet durch. Bei negativer Summe −D einer Bahn der Breite w sei r die aufgerundete Zahl D/(2w). Erhöhe die betreffende Stelle jedes beteiligten Typs um 2r und senke die beiden übrigen Stellen um je r. Der konstante Typ bleibt in diesem Schritt fest. Der nächste Durchgang beginnt, nachdem alle Träger behandelt wurden.

Nach n Durchgängen addiere zu jeder Stelle der nicht guten Typen den kleinsten gemeinsamen nichtnegativen ganzzahligen Zuschlag, der alle reinen Bahnsummen nichtnegativ macht. Bei einer noch negativen gemischten Bahn teile den Fehlbetrag zu gleichen Teilen auf ihre guten Stellen auf und runde nach oben. Jede gute Stelle erhält das Maximum der an sie gestellten Forderungen. Beim konstanten Typ bleiben die beiden vollen Gewichte gleich.

### Zwei besondere Einträge

Für Nummer 797 folgt eine zweite Phase. Die guten Typen erhalten zunächst die gemeinsame Summe 6·⌊17(2<sup>k−1</sup>−2)a/120⌋. Zu kleine Summen werden aufgefüllt, zu grosse proportional verkleinert. Dann werden 620 Durchgänge über alle Bahnen durchgeführt und ein gemeinsamer Zuschlag berechnet. Der genaue Ganzzahlablauf steht in der Funktion **balance**.

Für Nummer 7 stehen die drei Gewichte je Typ direkt in preise7.txt. Sie wurden mit ganzzahliger Optimierung gefunden. Die Kontrolle liest die Zahlen und rechnet alle Ungleichungen aus. Sie braucht keinen Optimierer.

Für sämtliche Fälle begrenzt die Endkontrolle den Betrag jeder Stelle auf strikt unter 2<sup>47</sup>. Bahnen haben höchstens 64 Stellen. Auch das Produkt aus der Schranke für a und dem grössten Faktor 16 382 bleibt unter 2<sup>63</sup>. Im Suchteil ist zusätzlich die Überlaufprüfung des Compilers aktiviert.

## 18. Anleitung zum Nachprüfen

Die Rechnung braucht Python ab 3.10 mit der Standardbibliothek und einen C++17-Compiler (GCC oder Clang). Im Projekt arbeitet man im Ordner beweis, im entpackten ZIP im Ordner Vierfarbenbeweis. Einmalig ist [Steinbergers Datei L_42](https://arxiv.org/abs/0905.0043v3) nötig. Der erste Befehl holt sie von arXiv und prüft die Prüfsummen. Statt --download kann man den Pfad zur lokalen Datei angeben.

```sh
python3 vorbereiten.py --download
python3 pruefen.py --kurz
python3 tests.py
python3 pruefen.py --jobs 4 --protokoll mein-lauf.json
```

Nur der letzte Aufruf prüft hier den gesamten Beweis. Die Anzahl paralleler Rechenprozesse kann von 1 bis 8 gewählt werden. Ohne Angabe verwendet das Programm höchstens vier. Der vollständige Lauf meldet ausdrücklich «Vollständige Prüfung bestanden». Das mitgelieferte Ergebnisprotokoll prueflauf.json ist keine Eingabe der Rechnung.

| Datei oder Gruppe im ZIP | Aufgabe |
|:---|:---|
| daten/U.conf | 6929 Scheiben mit zyklischen Nachbarlisten |
| daten/regeln | von vorbereiten.py aus L_42 und regeln-v19.txt erzeugt, 272 Einträge |
| daten/present5 bis present11 | Aufteilungen und Schranken der sieben Fallbäume |
| bilder.txt | platzierte Kerne als einzeln zu prüfende Vorschläge |
| lokal.py | Zeichnungen, Regeltests, Bildprüfung, Fallbäume und offene Streifen |
| klein.py | kleine Trennkreise und Gegenprobe zu den drei Familien |
| parameter.tsv | Suchparameter und zu vergleichende Resultate |
| zaehlen.cpp | Typen, Bahnen, Fortsetzungen, Gewichte und Prüfung |
| gegenprobe.py | unabhängige Nachzählung bei den Nummern 1 bis 7 |
| preise7.txt und massen7.txt | die beiden Seiten der Schranke 1/127 |
| sechser.tsv | alle 93 Zeugen für grosse Grade |
| tests.py | Gegenproben, einschliesslich absichtlicher Fehler |

### Was ein erfolgreicher Lauf feststellt

Alle Zeichnungen und alle Zählschranken werden kontrolliert. Die Prüfung der Fallbäume wählt tatsächlich 6821 verschiedene Listeneinträge. Diese Auswahl genügt bereits für die Unvermeidbarkeit. Die 108 nicht benötigten Nummern stehen im Protokoll. Eine minimale Liste wird nicht beansprucht.

Die Prüfung ist ein ausführbarer mathematischer Beleg. Die Korrektheit der Programme, ihre Übereinstimmung mit den beschreibenden Lemmata und die normalen Annahmen über die Ausführung gehören zur Vertrauensgrundlage. Es liegt keine Formalisierung in einem Beweisassistenten vor.

## 19. Einordnung und Quellen

### Was in dieser Fassung zusammenkommt

Die Beweisarchitektur mit kleinstem Gegenbeispiel, Umverteilung von Ladung und lokaler Reduktion hat eine lange Geschichte. Auch die Idee, Häufigkeiten in Farbwechselbahnen zu zählen, ist älter. Hier wird für die gesamte Liste eine gemeinsame explizite Schranke pro Ringlänge und Kempe-Klasse nachgewiesen. Sie genügt, um die Reduktion allein durch ganzzahlige Summen zu begründen. Die Unvermeidbarkeitsprüfung verwendet eigene Gradbereiche, einzeln nachgeprüfte Bildzeugen und für grosse Grade direkt einen offenen Streifen.

Die Scheiben, die Fallbäume und die erweiterte Regelmenge stammen aus Versuch 19 des Projekts. Die Regeldatei enthält die 42 Regeln von Steinberger und 93 Ergänzungen aus der Projektsuche. Die Aufteilung in orientierte Einträge ergibt 87 und 185 Einträge. Der jetzige Beweislauf verwendet die Ergebnisse der Suche als Eingabedaten. Er muss weder die Suchprogramme noch die früheren Reduzierbarkeitsprogramme ausführen.

### Abgrenzung zur weitergehenden Vermutung

Versuch 22 untersuchte die Aussage 2<sup>d−3</sup> c(T) ≥ c(T−v) für jeden Knoten v vom Grad d ≤ 5. Der Grad-5-Fall hängt mit Vermutung 9 der unten genannten Arbeit von Dvořák und Lidický zusammen. Abschnitt 11 behandelt das gleichzeitige Wiedereinsetzen eines ausgewählten Kerns aus vier bis vierzehn Knoten. Daraus folgt die für den Vierfarbensatz erforderliche Positivität. Die allgemeine Einzelknotenvermutung bleibt hier offen.

### Literatur

- N. Robertson, D. P. Sanders, P. Seymour und R. Thomas, [The four-colour theorem](https://www.lix.polytechnique.fr/~werner/PI-4C/robertson.pdf). Hintergrund zu Konfigurationen, freien Vervollständigungen und Reduktion.
- Dieselben Autoren, [Discharging cartwheels](https://arxiv.org/pdf/1401.6485). Geometrie der Naben und Format der Fallunterscheidungen, insbesondere Abschnitte 2 bis 6.
- J. Steinberger, [An unavoidable set of D-reducible configurations](https://arxiv.org/pdf/0905.0043). Insbesondere die Abschnitte 2 bis 4 und die ersten 42 Regeln.
- D. I. A. Cohen und V. S. Miller, [On the Four Color Problem](https://www.mat.univie.ac.at/~slc/opapers/sc16cohmill1.pdf), Abschnitt V. Hintergrund zur Konsistenz von Blockzahlen.
- Z. Dvořák und B. Lidický, [Coloring count cones of planar graphs](https://arxiv.org/pdf/1907.04066). Zählkegel und Vermutungen 8 und 9.

Diese Ausarbeitung dokumentiert eine rechnergestützte Beweisvariante. Sie beansprucht keine wissenschaftliche Priorität und ist bislang nicht extern begutachtet.

© 2026 4cols contributors · Text und Abbildungen unter [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Für den eigenen Programmcode gilt die MIT-Lizenz.
