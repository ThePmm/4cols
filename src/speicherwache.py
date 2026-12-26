"""Speicherwache für die Rechenläufe dieses Projekts.

Summiert alle paar Sekunden den residenten Speicher der Python-Prozesse, deren
Arbeitsverzeichnis im Projektordner liegt, und beendet sie, sobald die Summe
die Grenze überschreitet oder der freie Systemspeicher zu knapp wird.

Anlass: Am 24.12.2026 belegten sechs Worker von v15_checks.py zusammen rund
180 GB bei 128 GB RAM. Der Rechner startete darauf neu.

Aufruf:
    python3 speicherwache.py [GRENZE_GB] [STUNDEN]

Die Wache beendet nur Prozesse aus dem Projektordner. Andere Prozesse bleiben
unberührt. Jede Aktion steht in results/speicherwache.log.
"""
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
LOG = os.path.join(PROJECT, "results", "speicherwache.log")
MIN_FREE_PERCENT = 12      # darunter gilt der Systemspeicher als knapp
MIN_DISK_GB = 30           # darunter gilt die Platte als knapp
INTERVAL = 3               # Sekunden zwischen zwei Messungen


def log(msg):
    with open(LOG, "a") as f:
        f.write(time.strftime("%Y-%m-%d %H:%M:%S ") + msg + "\n")


def python_processes():
    """Liste (pid, rss in GB, Kommando) aller Python-Prozesse ausser dieser Wache."""
    out = subprocess.run(["ps", "-axo", "pid=,rss=,command="], capture_output=True, text=True).stdout
    rows = []
    for line in out.splitlines():
        parts = line.split(None, 2)
        if len(parts) < 3:
            continue
        pid, rss, cmd = int(parts[0]), int(parts[1]), parts[2]
        if pid == os.getpid() or "ython" not in cmd.split(" ")[0]:
            continue
        rows.append((pid, rss / 1048576, cmd))
    return rows


def cwd_of(pid):
    out = subprocess.run(["lsof", "-a", "-d", "cwd", "-p", str(pid), "-Fn"],
                         capture_output=True, text=True).stdout
    for line in out.splitlines():
        if line.startswith("n"):
            return line[1:]
    return ""


def in_project(cwd):
    return bool(cwd) and Path(cwd).is_absolute() and Path(cwd).resolve().is_relative_to(PROJECT)


def project_processes():
    """PIDs können neu vergeben werden und Prozesse ihr Verzeichnis wechseln."""
    return [row for row in python_processes() if in_project(cwd_of(row[0]))]


def free_percent():
    out = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout
    for line in out.splitlines():
        if "free percentage" in line:
            return int(line.rsplit(":", 1)[1].strip().rstrip("%"))
    return 100


def disk_free_gb():
    st = os.statvfs(PROJECT)
    return st.f_bavail * st.f_frsize / 2**30


def stop(rows, reason):
    log(f"ABBRUCH: {reason}")
    for pid, gb, cmd in sorted(rows, key=lambda r: -r[1]):
        if not in_project(cwd_of(pid)):
            continue
        log(f"  beende {pid} ({gb:.1f} GB): {cmd[:120]}")
        try:
            os.kill(pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
    time.sleep(5)
    remaining = {(pid, cmd) for pid, _, cmd in project_processes()}
    for pid, _, cmd in rows:
        if (pid, cmd) not in remaining:
            continue
        try:
            os.kill(pid, signal.SIGKILL)
        except ProcessLookupError:
            pass


def main():
    limit = float(sys.argv[1]) if len(sys.argv) > 1 else 40.0
    hours = float(sys.argv[2]) if len(sys.argv) > 2 else 8.0
    if not (limit > 0 and hours > 0):
        raise SystemExit("Grenze und Laufzeit müssen positiv sein.")
    log(f"Start: Grenze {limit} GB, Laufzeit {hours} h")
    end = time.time() + hours * 3600
    peak = 0.0
    tick = 0
    while time.time() < end:
        rows = project_processes()
        total = sum(gb for _, gb, _ in rows)
        if total > peak + 2:
            peak = total
            log(f"neuer Spitzenwert {total:.1f} GB in {len(rows)} Prozessen")
        if total > limit:
            stop(rows, f"Projektprozesse belegen {total:.1f} GB (Grenze {limit} GB)")
            peak = 0.0
        elif rows and tick % 5 == 0:
            # Systemweite Grössen seltener prüfen, sie ändern sich langsamer.
            fp = free_percent()
            df = disk_free_gb()
            if fp < MIN_FREE_PERCENT and total > 4:
                stop(rows, f"freier Systemspeicher {fp} %, Projektprozesse {total:.1f} GB")
            elif df < MIN_DISK_GB:
                stop(rows, f"freier Plattenplatz {df:.0f} GB")
        tick += 1
        time.sleep(INTERVAL)
    log("Ende der Laufzeit")


if __name__ == "__main__":
    main()
