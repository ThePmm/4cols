"""V19: Schlusslauf für eine Regeldatei mit Ringschranke KMAX.

Das Skript benutzt den Ablauf aus v17_m4 (Runde 2 und Einzelprüfung) mit einer
anderen Regeldatei und einer anderen Liste:

- Regeln: results/v19_work/<NAME>/rules
- Liste: alle D-reduzierbaren Konfigurationen aus
  results/v19_work/discovered_<KMAX>.jsonl ohne die gesperrten

Runde 2 sucht für jeden Grad die Fallunterscheidung ohne Orakel, schreibt die
Skripte und lässt sie vom Referenzprogramm und vom Prüfskript prüfen. Der
Grad 12 läuft mit: Sein Skript besteht aus einem Hubcap mit einem Glied je
Speiche.

Aufruf:
    python3 v19_final.py NAME runde2 [Grade]
    python3 v19_final.py NAME pruefen fastred
    python3 v19_final.py NAME pruefen naive VON BIS [N]
    python3 v19_final.py NAME vergleich
    python3 v19_final.py NAME fenster
    python3 v19_final.py NAME negativ NUMMER ...

Mit --patch prüft eine Kopie des Referenzprogramms mit MAXOUTLETS 2000 statt
500 und CONFS 20000 statt 4000. Sie ist nur nötig, wenn ein Grad mehr als 500
Outlets hat oder mehr als 4000 Konfigurationen benutzt.
"""
import json
import sys

from discharge import v19_core  # noqa: F401  (grösserer Rechenkern, vor allen Rechnungen)
from discharge import v17_base as B
from discharge import v17_core as C
from discharge import v17_ref
import v17_m4 as M
import v19_loop as L

NAME = sys.argv[1] if len(sys.argv) > 1 else "x"
KMAX = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--kmax=")), 15))
RULES = L.WORK / NAME / "rules"

M.WORK = L.WORK / NAME / "final"
M.SHARE = L.WORK / f"discovered_{KMAX}.jsonl"
M.OUT = L.ROOT / "results" / f"v19_{NAME}_final.json"
M.UPRIME = L.ROOT / "results" / f"v19_{NAME}_uprime.json"
M.RECHECK = M.WORK / "recheck.jsonl"
v17_ref.RULES = RULES

_setup = C.setup


def _setup19(deg, rules=None, confs=None, rule_file=None, conf_file=None):
    # v17_m4 lädt den Kern an einer Stelle ohne Regeldatei. Dort gilt sonst L_42.
    if rules is None and rule_file is None:
        rule_file = RULES
    return _setup(deg, rules, confs, rule_file, conf_file)


C.setup = _setup19
_discovered = M.discovered


def _discovered19():
    """Wie in v17_m4, aber ohne die Konfigurationen, die v19_search gesperrt
    hat (Bild besteht CheckIso nicht)."""
    banned = set()
    path = L.WORK / f"discovered_{KMAX}.jsonl.gesperrt"
    if path.exists():
        banned = {line.strip() for line in path.read_text().split("\n") if line.strip()}
    seen = {}
    for line in M.SHARE.read_text().split("\n"):
        if line.strip():
            key, red, conf = json.loads(line)
            seen.setdefault(json.dumps(key), (red, conf))
    good = [c for k, (red, c) in seen.items() if red and k not in banned]
    return good, len(seen)


M.discovered = _discovered19


def _patched_binary():
    """Kopie des Referenzprogramms mit grösseren Feldern. Das veröffentlichte
    Programm liest höchstens 500 Outlets je Grad und 4000 Konfigurationen.
    Die Kopie ändert nur die Konstanten MAXOUTLETS und CONFS."""
    import subprocess
    work = L.WORK / "ref"
    work.mkdir(parents=True, exist_ok=True)
    src, exe = work / "discharge_patch.c", work / "discharge_patch"
    text = (B.DATA / "steinberger_discharge.c").read_text()
    old = "#define MAXOUTLETS 500"
    if old not in text:
        raise RuntimeError("MAXOUTLETS nicht gefunden")
    text = text.replace(old, "#define MAXOUTLETS 2000")
    import re
    text, n = re.subn(r"#define CONFS\s+4000", "#define CONFS      20000", text)
    if n != 1:
        raise RuntimeError("CONFS nicht gefunden")
    if not src.exists() or src.read_text() != text:
        src.write_text(text)
    if not exe.exists() or exe.stat().st_mtime < src.stat().st_mtime:
        subprocess.run(["clang", "-std=gnu89", "-O2", "-w", "-o", str(exe), str(src)], check=True)
    return exe


if "--patch" in sys.argv:
    v17_ref.binary = _patched_binary


def window():
    """Prüft für Grad 12 die Voraussetzungen des Fensterarguments mit der
    neuen Regeldatei (Übertragung der Schranke auf Grade über 12, siehe
    v17_grad12.py). Die Outlets und die Rechnung von CheckBound für die
    Speiche 1 dürfen nur Positionen im Fenster der Speichen 11, 12, 1, 2, 3
    berühren. Die Rechnung läuft mit den Klassen des Prüfskripts und der
    Liste U_prime.conf."""
    import v17_check as K
    import v17_grad12 as G12
    outs = B.make_outlets(12, B.read_rules(RULES))
    ok = all(G12.in_window(p) for t in outs for p in t.pos)
    out = dict(outlets=len(outs), outlet_positions_in_window=ok)

    touched, images = set(), set()
    orig = K.find_config

    def spy(d, lo, up, confs):
        touched.update(p for p in range(1, 5 * d + 1) if (lo[p], up[p]) != (5, K.INF))
        found = orig(d, lo, up, confs)
        if found is not None:
            images.update(found[1].values())
        return found

    K.find_config = spy
    try:
        rules = K.load_rules(str(RULES))
        confs = K.load_confs(str(M.WORK / "U_prime.conf"))
        red = K.Reducer(12, confs)
        bounds = K.Bounds(12, rules, red)
        low, upp = B.trivial_axle(12)
        out["check_bound_spoke1"] = bool(bounds.check([int(x) for x in low], [int(x) for x in upp], 1, 1, 5))
    finally:
        K.find_config = orig
    out["skeleton_tests_spoke1"] = red.tests
    out["touched_positions"] = sorted(touched)
    out["image_positions"] = sorted(images)
    out["touched_in_window"] = all(G12.in_window(p) for p in touched)
    out["images_in_window"] = all(G12.in_window(p) for p in images)
    out["hub_in_image"] = 0 in images
    out["passed"] = bool(ok and out["check_bound_spoke1"] and out["touched_in_window"]
                         and out["images_in_window"] and not out["hub_in_image"])
    res = M.load_result()
    res["fenster"] = out
    M.save_result(res)
    print(out)


def negativ(numbers):
    """Negativprobe: Je Probe fehlt eine der neuen Regeln (samt gespiegelter
    Fassung). Die Suche für den Grad 7 läuft mit der Liste L1 ohne Orakel.
    Erwartet wird ein offener Fall mit positiver Endladung. Die Funktionen des
    Prüfskripts prüfen ihn unabhängig von der Suche."""
    import v17_negativ as N
    import v17_prove as P
    l1 = M.WORK / "L1.conf"
    res = M.load_result()
    out = res.setdefault("negativ", {})
    for num in numbers:
        work = M.WORK / "neg" / f"regel_{num}"
        work.mkdir(parents=True, exist_ok=True)
        rules = work / "rules"
        N.rules_without({num}, rules)
        r = P.prove_degree(7, work, str(rules), str(l1), workers=8, check=True,
                           log=lambda s: print(f"[ohne Regel {num}] {s}", flush=True))
        entry = dict(closed=r["closed"])
        if r["closed"]:
            entry["reference"] = r.get("reference", {}).get("verified")
            entry["check"] = r.get("check", {}).get("confirmed")
        else:
            rep = r["open"][0]
            entry["open"] = {k: rep[k] for k in ("reason", "axle", "forced_charge", "upper_bound")}
            entry["verify"] = N.verify_open(7, rep, str(rules), str(l1))
        out[str(num)] = entry
        M.save_result(res)
        print(num, entry, flush=True)


def main():
    cmd = sys.argv[2]
    args = [a for a in sys.argv[3:] if not a.startswith("--")]
    if cmd == "runde2":
        M.WORK.mkdir(parents=True, exist_ok=True)
        M.runde2([int(a) for a in args] or [5, 6, 7, 8, 9, 10, 11, 12])
    elif cmd == "pruefen":
        if args[0] == "fastred":
            M.pruefen("fastred")
        else:
            nums = [int(a) for a in args[1:]]
            M.pruefen("naive", nums[0], nums[1], nums[2] if len(nums) > 2 else None)
    elif cmd == "vergleich":
        M.vergleich()
    elif cmd == "fenster":
        window()
    elif cmd == "negativ":
        negativ([int(a) for a in args])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
