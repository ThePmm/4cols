"""Erklärbild für den Bericht: die beiden Schäl-Operatoren E und C."""
import matplotlib.pyplot as plt
import numpy as np

import plotstyle as ps

ps.setup()


def pt(angle_deg, r=1.0):
    a = np.radians(angle_deg)
    return np.array([r * np.cos(a), r * np.sin(a)])


P = {i: pt(90 + 72 * i) for i in range(5)}      # Ringknoten p0..p4
P["c"] = np.array([0.0, 0.0])                    # innerer Knoten
P["w"] = np.array([-1.8, 1.0])                  # neuer Ringknoten über der Kante (p0, p1)

BASE_EDGES = [(i, (i + 1) % 5) for i in range(5)] + [("c", i) for i in range(5)]


def panel(ax, edges, ring, new_tri=None, new_edges=(), title="", note=""):
    if new_tri:
        xy = np.array([P[v] for v in new_tri])
        ax.fill(xy[:, 0], xy[:, 1], color=ps.SEQ[0], zorder=0, lw=0)
    ring_edges = {frozenset((ring[j], ring[(j + 1) % len(ring)])) for j in range(len(ring))}
    for u, v in edges:
        on_ring = frozenset((u, v)) in ring_edges
        is_new = frozenset((u, v)) in {frozenset(e) for e in new_edges}
        ax.plot([P[u][0], P[v][0]], [P[u][1], P[v][1]],
                color=ps.SERIES[0] if is_new else (ps.TEXT if on_ring else ps.EDGE),
                lw=2.6 if (on_ring or is_new) else 1.2, zorder=1, solid_capstyle="round")
    for v in {x for e in edges for x in e}:
        inner = v not in ring
        ax.scatter(*P[v], s=150 if not inner else 110, c="#ffffff" if not inner else ps.EDGE,
                   edgecolors=ps.TEXT if not inner else ps.EDGE, linewidths=1.8, zorder=3)
    ax.set_xlim(-2.1, 1.3)
    ax.set_ylim(-1.15, 1.75)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, fontsize=10.5, loc="left", pad=6)
    ax.text(-2.1, -1.32, note, fontsize=8.8, color=ps.TEXT2, va="top", linespacing=1.35)


fig, axes = plt.subplots(1, 3, figsize=(10.4, 4.0))
fig.subplots_adjust(wspace=0.08, bottom=0.2, top=0.9, left=0.02, right=0.98)
panel(axes[0], BASE_EDGES, [0, 1, 2, 3, 4], title="Fast-Triangulierung",
      note="Ring aus 5 Knoten (dunkel),\nein innerer Knoten (grau).")
e_edges = BASE_EDGES + [(0, "w"), ("w", 1)]
panel(axes[1], e_edges, [0, "w", 1, 2, 3, 4], new_tri=(0, "w", 1), new_edges=[(0, "w"), ("w", 1)],
      title="E-Schritt", note="Ein Dreieck mit neuem Ringknoten\nwird angesetzt. Ring: 6 Knoten.")
c_edges = e_edges + [("w", 2)]
panel(axes[2], c_edges, [0, "w", 2, 3, 4], new_tri=("w", 1, 2), new_edges=[("w", 2)],
      title="C-Schritt", note="Eine Ecke wird geschlossen. Ihr Knoten\nwird innerer Knoten. Ring: 5 Knoten.")
ps.save(fig, "../figures/v0_operatoren")
print("ok")
