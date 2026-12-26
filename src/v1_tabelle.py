"""Druckt die Tabellen und abgeleiteten Zahlen aus notes/v1.md."""
import json
from collections import Counter

P = json.load(open("../results/v1_messung.json"))["points"]


def pct(x, d=1):
    return f"{100 * x:.{d}f}"


print("| Familie | n | Farbwahl | Läufe | Läufe mit Fehlschlag (95 %) | Doppeltausche | "
      "davon gescheitert (95 %) |\n|---|---|---|---|---|---|---|")
for p in P.values():
    a, b = p["fail_ci"], p["double_fail_ci"]
    print(f"| {p['family']} | {p['n']} | {p['policy']} | {p['runs']} | {pct(p['fail_rate'])} % "
          f"({pct(a[0])} bis {pct(a[1])}) | {p['totals']['double']} | "
          f"{pct(p['double_fail_rate'])} % ({pct(b[0])} bis {pct(b[1])}) |")

print("\n| Familie | n | Doppeltausche pro Lauf | umgekehrte Reihenfolge | beide Reihenfolgen | "
      "gleichzeitige Lesart | Läufe mit Konflikt, gleichzeitig |\n|---|---|---|---|---|---|---|")
for p in P.values():
    t = p["totals"]
    if p["policy"] == "zufall":
        D = t["double"]
        print(f"| {p['family']} | {p['n']} | {D / p['runs']:.2f} | {pct(t['double_fail_rev'] / D)} % | "
              f"{pct(t['double_fail_both'] / D)} % | {pct(p['sim_fail_rate'])} % | "
              f"{pct(p['sim_fail_runs'] / p['runs'])} % |")

late = {k: sum(c for s, c in p["size_double"].items() if int(s) > 0.8 * p["n"]) / p["totals"]["double"]
        for k, p in P.items()}
print("\nAnteil der Doppeltausche bei mehr als 80 % eingesetzten Knoten:",
      pct(min(late.values())), "bis", pct(max(late.values())))
cert = Counter()
tot = Counter()
for p in P.values():
    tot.update(p["totals"])
    if p["policy"] == "zufall":
        cert.update(p["failing_instances_certified"])
print("Färbungszertifikate für Instanzen mit Fehlschlag:", dict(cert), sum(cert.values()))
print("Summen über alle Punkte:", dict(tot))
