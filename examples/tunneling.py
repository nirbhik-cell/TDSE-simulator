"""Wavepacket hitting a rectangular barrier: animation plus T(E) comparison."""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter

from tdse import Grid1D, CrankNicolson1D, gaussian_packet_1d, square_barrier

OUT = os.path.join(os.path.dirname(__file__), "..", "figures")
os.makedirs(OUT, exist_ok=True)

V0, a, k0 = 2.0, 1.0, 1.4
g = Grid1D(L=200.0, n=4000)
V = square_barrier(g.x, V0, a, center=0.5 * g.dx)  # edges mid-cell
psi = gaussian_packet_1d(g.x, -30.0, 4.0, k0)
dt, steps_per_frame, n_frames = 0.02, 40, 90
solver = CrankNicolson1D(g, V, dt)

frames = []
for _ in range(n_frames):
    frames.append(np.abs(psi) ** 2)
    psi = solver.evolve(psi, steps_per_frame)

fig, ax = plt.subplots(figsize=(8, 3.5))
(line,) = ax.plot(g.x, frames[0], color="C0")
ax.fill_between(g.x, 0, V / V0 * 0.12, color="gray", alpha=0.5, label="barrier (scaled)")
ax.set_xlim(-60, 60)
ax.set_ylim(0, 0.14)
ax.set_xlabel("x")
ax.set_ylabel(r"$|\psi|^2$")
ax.set_title("Quantum tunneling through a barrier")
ax.legend(loc="upper right")
title = ax.text(0.02, 0.9, "", transform=ax.transAxes)


def update(i):
    line.set_ydata(frames[i])
    title.set_text(f"t = {i * steps_per_frame * dt:.1f}")
    return line, title


FuncAnimation(fig, update, frames=n_frames, interval=50).save(
    os.path.join(OUT, "tunneling.gif"), writer=PillowWriter(fps=20)
)
plt.close(fig)

# Transmission coefficient vs analytic formula
final = frames[-1]
T_num = np.sum(final[g.x > a]) * g.dx
E = 0.5 * k0**2
kappa = np.sqrt(2 * (V0 - E))
T_exact = 1.0 / (1.0 + V0**2 * np.sinh(kappa * a) ** 2 / (4 * E * (V0 - E)))
print(f"Transmission: numeric = {T_num:.4f}, analytic(k0) = {T_exact:.4f}")
