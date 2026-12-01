"""Shared plotting setup for the example scripts.

Every figure is made twice, once per site theme. Set FIG_THEME=dark for the dark variant,
which is written next to the light one with a "-dark" suffix. The README and the project page
pick the variant that matches the reader's light or dark mode.
"""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
os.makedirs(OUT, exist_ok=True)

THEME = os.environ.get("FIG_THEME", "light")
if THEME not in ("light", "dark"):
    raise SystemExit("FIG_THEME must be 'light' or 'dark'")
SUFFIX = "" if THEME == "light" else "-dark"

PALETTES = {
    "light": dict(
        bg="#f4f1e8", fg="#1a1f1c", dim="#6c6f66", grid="#d8d4c6",
        cycle=["#1f5fbf", "#c2410c", "#0f7b45", "#7c3aed", "#a16207", "#be185d"],
    ),
    "dark": dict(
        bg="#0b0e11", fg="#e4e6e0", dim="#8a8f88", grid="#262b30",
        cycle=["#7aa7ff", "#fb923c", "#4ade80", "#c4b5fd", "#facc15", "#f472b6"],
    ),
}
P = PALETTES[THEME]
BG, FG, DIM = P["bg"], P["fg"], P["dim"]

plt.rcParams.update(
    {
        "figure.dpi": 110,
        "figure.facecolor": BG,
        "axes.facecolor": BG,
        "savefig.facecolor": BG,
        "savefig.edgecolor": BG,
        "axes.edgecolor": DIM,
        "axes.labelcolor": FG,
        "axes.titlecolor": FG,
        "axes.prop_cycle": matplotlib.cycler(color=P["cycle"]),
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": FG,
        "xtick.color": DIM,
        "ytick.color": DIM,
        "grid.color": P["grid"],
        "legend.facecolor": BG,
        "legend.edgecolor": P["grid"],
        "legend.labelcolor": FG,
        "font.size": 10,
    }
)


def out(name):
    """Path in figures/ for `name`, with the theme suffix before the extension."""
    stem, ext = os.path.splitext(name)
    return os.path.join(OUT, stem + SUFFIX + ext)


def save(fig, name, **kwargs):
    path = out(name)
    fig.savefig(path, bbox_inches="tight", **kwargs)
    plt.close(fig)
    print("wrote", os.path.normpath(path))
