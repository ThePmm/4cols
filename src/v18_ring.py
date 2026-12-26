"""V18: Unvermeidbare Menge D-reduzierbarer Konfigurationen mit kleinerer Ringschranke.

Die Liste von Steinberger und die Liste U' aus V17 enthalten Konfigurationen mit
Ring 16. Dieses Skript wiederholt den Lauf aus V17 (Meilenstein M4) mit einem
Orakel, das nur Ringe bis KMAX zulässt. Schliessen alle Grade, dann gibt es zu
den Regeln von Steinberger eine unvermeidbare Menge D-reduzierbarer
Konfigurationen mit Ring bis KMAX.

Das Skript benutzt v17_m4 unverändert und lenkt nur dessen Pfade und die
Ringschranke um. Die Funde aus V17 mit Ring bis KMAX dienen als Startbestand,
damit schon geprüfte Scheiben nicht neu getestet werden.

Speicher: wie V17, 8 Prozesse mit je rund 0,3 GB.

Aufruf:
    python3 v18_ring.py KMAX runde1 [Grade]
    python3 v18_ring.py KMAX runde2 [Grade]
    python3 v18_ring.py KMAX pruefen fastred
"""
import json
import sys

import v17_m4 as M

KMAX = int(sys.argv[1])
TAG = f"ring{KMAX}"
SOURCE = M.ROOT / "results" / "v17_work" / "m4" / "discovered.jsonl"

M.WORK = M.ROOT / "results" / "v18_work" / TAG
M.SHARE = M.WORK / "discovered.jsonl"
M.OUT = M.ROOT / "results" / f"v18_{TAG}.json"
M.UPRIME = M.ROOT / "results" / f"v18_{TAG}_uprime.json"
M.RECHECK = M.WORK / "recheck.jsonl"
M.ORACLE = dict(M.ORACLE, kmax=KMAX)


def seed():
    """Startbestand: alle in V17 geprüften Scheiben mit Ring bis KMAX."""
    M.WORK.mkdir(parents=True, exist_ok=True)
    if M.SHARE.exists():
        return
    kept = 0
    with open(SOURCE) as src, open(M.SHARE, "w") as dst:
        for line in src:
            if not line.strip():
                continue
            # Der Schlüssel listet je Knoten [innen?, Grad, Nachbarn...]. Nicht reduzierbare
            # Einträge tragen keine Konfiguration, die Ringgrösse steht deshalb nur im Schlüssel.
            key = json.loads(line)[0]
            if sum(1 for e in key if e[0] == 0) <= KMAX:
                dst.write(line)
                kept += 1
    print(f"Startbestand: {kept} geprüfte Scheiben mit Ring bis {KMAX}", flush=True)


def main():
    cmd = sys.argv[2]
    degs = [int(a) for a in sys.argv[3:] if a.isdigit()] or [5, 6, 7, 8, 9, 10, 11]
    if cmd == "runde1":
        seed()
        M.runde1(degs)
    elif cmd == "runde2":
        M.runde2(degs)
    elif cmd == "pruefen":
        M.pruefen(sys.argv[3])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
