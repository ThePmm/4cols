"""Gemeinsamer Stil für alle Abbildungen des Projekts.

Die Farbwerte stammen aus der validierten Referenzpalette. Die vier Knotenfarben
sind mit dem Validator auf alle Paare geprüft (hellster Wert: Gelb, deshalb
tragen gefärbte Knoten zusätzlich die Farbnummer als Beschriftung).
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

SURFACE = "#ffffff"
TEXT = "#191919"
TEXT2 = "#666666"
GRID = "#e6e6e6"
EDGE = "#b0b0b0"

# Kategoriale Slots in fester Reihenfolge. Nie zyklisch weiterverwenden.
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]

# Die vier Farben einer Graphfärbung (alle Paare validiert).
MAPCOL = ["#257de0", "#f2a600", "#00b894", "#ec4647"]

# Sequenzielle Rampe (ein Farbton, hell nach dunkel).
SEQ = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]

# Statusfarben, nur für Zustände (nie als Serie).
STATUS = {"good": "#0aac23", "warning": "#fbb315", "serious": "#f18a59", "critical": "#dc3c3d"}


def setup():
    plt.rcParams.update({
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 10,
        "text.color": TEXT,
        "axes.labelcolor": TEXT2,
        "axes.edgecolor": GRID,
        "axes.linewidth": 1.0,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 1.0,
        "grid.linestyle": "-",
        "xtick.color": TEXT2,
        "ytick.color": TEXT2,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "lines.linewidth": 2.0,
        "lines.markersize": 7,
        "lines.markeredgecolor": SURFACE,
        "lines.markeredgewidth": 1.5,
        "legend.frameon": False,
        "svg.fonttype": "none",
    })


def save(fig, path_without_ext):
    """Speichert als SVG und PNG."""
    fig.savefig(f"{path_without_ext}.svg", bbox_inches="tight")
    fig.savefig(f"{path_without_ext}.png", bbox_inches="tight", dpi=180)
    plt.close(fig)


def draw_graph(ax, pos, edges, colors=None, labels=None, ring=None, node_size=260,
               highlight_edges=None, edge_color=EDGE, show_numbers=True):
    """Zeichnet einen ebenen Graphen. colors: dict Knoten -> Farbindex 0..3 oder None."""
    for u, v in edges:
        ax.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]], color=edge_color,
                linewidth=1.0, zorder=1, solid_capstyle="round")
    if ring:
        k = len(ring)
        for j in range(k):
            u, v = ring[j], ring[(j + 1) % k]
            ax.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]], color=TEXT2,
                    linewidth=1.8, zorder=2, solid_capstyle="round")
    if highlight_edges:
        for (u, v), c in highlight_edges.items():
            ax.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]], color=c,
                    linewidth=3.2, zorder=3, solid_capstyle="round")
    for v in range(len(pos)):
        ci = None if colors is None else colors.get(v)
        fc = "#f4f4f4" if ci is None else MAPCOL[ci]
        ax.scatter([pos[v][0]], [pos[v][1]], s=node_size, c=fc, edgecolors=SURFACE,
                   linewidths=2.0, zorder=4)
        txt = None
        if labels is not None and v in labels:
            txt = str(labels[v])
        elif ci is not None and show_numbers:
            txt = str(ci + 1)
        if txt is not None:
            ax.text(pos[v][0], pos[v][1], txt, ha="center", va="center", fontsize=7.5,
                    color=TEXT if ci in (None, 1, 2) else "#ffffff", zorder=5)
    ax.set_aspect("equal")
    ax.axis("off")
