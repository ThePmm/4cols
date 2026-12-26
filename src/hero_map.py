"""Titelbild des Berichts: eine zufällige Landkarte mit exakter 4-Färbung.

Die Länder sind Voronoi-Zellen zufälliger Punkte in einem Rechteck. Gespiegelte
Punkte an den vier Rändern sorgen dafür, dass alle Zellen beschränkt sind und
am Rechteck enden. Die Färbung stammt aus einem exakten Backtracking.
"""
import random

import numpy as np
from scipy.spatial import Voronoi

from plotstyle import MAPCOL

W, H, N, SEED = 1200, 300, 150, 4


def main():
    rng = np.random.default_rng(SEED)
    pts = []
    # Punkte mit Mindestabstand, damit keine sehr kleinen Länder entstehen.
    while len(pts) < N:
        p = rng.uniform((0, 0), (W, H))
        if all(np.hypot(*(p - q)) > 26 for q in pts):
            pts.append(p)
    pts = np.array(pts)
    mirrored = [pts]
    for axis, lim in ((0, 0), (0, W), (1, 0), (1, H)):
        m = pts.copy()
        m[:, axis] = 2 * lim - m[:, axis]
        mirrored.append(m)
    vor = Voronoi(np.vstack(mirrored))
    adj = {i: set() for i in range(N)}
    for a, b in vor.ridge_points:
        if a < N and b < N:
            adj[int(a)].add(int(b))
            adj[int(b)].add(int(a))
    col = {}

    def rec():
        if len(col) == N:
            return True
        v = max((u for u in range(N) if u not in col),
                key=lambda u: (len({col[w] for w in adj[u] if w in col}), len(adj[u])))
        used = {col[w] for w in adj[v] if w in col}
        order = [c for c in range(4) if c not in used]
        random.Random(v).shuffle(order)
        for c in order:
            col[v] = c
            if rec():
                return True
            del col[v]
        return False

    assert rec()
    assert all(col[u] != col[v] for u in adj for v in adj[u])
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" '
             f'preserveAspectRatio="xMidYMid slice" role="img" '
             f'aria-label="Zufällige Landkarte mit {N} Ländern, gefärbt mit vier Farben">']
    for i in range(N):
        region = vor.regions[vor.point_region[i]]
        poly = " ".join(f"{vor.vertices[j][0]:.1f},{vor.vertices[j][1]:.1f}" for j in region)
        parts.append(f'<polygon points="{poly}" fill="{MAPCOL[col[i]]}" stroke="#ffffff" '
                     f'stroke-width="2.5" stroke-linejoin="round"/>')
    parts.append("</svg>")
    open("../figures/hero_karte.svg", "w").write("\n".join(parts))
    counts = [list(col.values()).count(c) for c in range(4)]
    print(f"{N} Länder, {sum(len(a) for a in adj.values()) // 2} Grenzen, Farben je {counts}")


if __name__ == "__main__":
    main()
