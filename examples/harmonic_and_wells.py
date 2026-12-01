"""Eigenstates of a harmonic oscillator and a double well, plus a coherent state."""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter

from tdse import (
    Grid1D,
    CrankNicolson1D,
    eigenstates_1d,
    gaussian_packet_1d,
    harmonic,
    double_well,
)

OUT = os.path.join(os.path.dirname(__file__), "..", "figures")
os.makedirs(OUT, exist_ok=True)

# 1. Spectra
fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
for ax, (name, grid, V, ylim) in zip(
    axes,
    [
        ("Harmonic oscillator", Grid1D(24.0, 2400), None, 7),
        ("Double well", Grid1D(24.0, 2400), None, 7),
    ],
):
    V = harmonic(grid.x) if name.startswith("Harm") else double_well(grid.x, a=2.0, b=1.0)
    E, psi = eigenstates_1d(grid, V, n_states=6)
    ax.plot(grid.x, V, "k")
    for n in range(6):
        ax.axhline(E[n], color="gray", lw=0.5)
        ax.plot(grid.x, E[n] + 0.8 * psi[:, n] / np.abs(psi[:, n]).max() * 0.4)
    ax.set_xlim(-6, 6)
    ax.set_ylim(0, ylim)
    ax.set_title(f"{name}: " + ", ".join(f"{e:.3f}" for e in E[:4]) + " ...")
    ax.set_xlabel("x")
    ax.set_ylabel("E")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "eigenstates.png"), dpi=140)
plt.close(fig)

# 2. Displaced Gaussian in a harmonic trap (coherent state): <x>(t) = x0 cos t
g = Grid1D(L=40.0, n=2000)
V = harmonic(g.x)
psi = gaussian_packet_1d(g.x, 4.0, np.sqrt(0.5), 0.0)
solver = CrankNicolson1D(g, V, dt=0.005)
frames = []
for _ in range(120):
    frames.append(np.abs(psi) ** 2)
    psi = solver.evolve(psi, 20)

fig, ax = plt.subplots(figsize=(7, 3.5))
(line,) = ax.plot(g.x, frames[0])
ax.plot(g.x, V / 40, "k", lw=0.8)
ax.set_xlim(-8, 8)
ax.set_ylim(0, 0.8)
ax.set_xlabel("x")
ax.set_ylabel(r"$|\psi|^2$")
ax.set_title("Coherent state in a harmonic trap")


def update(i):
    line.set_ydata(frames[i])
    return (line,)


FuncAnimation(fig, update, frames=len(frames), interval=40).save(
    os.path.join(OUT, "coherent_state.gif"), writer=PillowWriter(fps=25)
)
plt.close(fig)
print("Saved eigenstates.png and coherent_state.gif")
