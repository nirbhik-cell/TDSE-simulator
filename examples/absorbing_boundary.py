"""Scattering without wraparound: a complex absorbing potential (CAP) vs a periodic box."""

import matplotlib.pyplot as plt
import numpy as np

from _common import save, DIM
from tdse import Grid1D, SplitStep1D, gaussian_packet_1d, square_barrier, absorbing_boundary, norm_1d

g = Grid1D(L=160.0, n=3200)
V0, a, k0, sigma = 2.0, 1.0, 1.4, 4.0
V_real = square_barrier(g.x, V0, a, center=0.5 * g.dx)
V_cap = V_real + absorbing_boundary(g.x, width=20.0, strength=2.0)
psi0 = gaussian_packet_1d(g.x, -30.0, sigma, k0)
dt = 0.02

times = [0, 20, 40, 60, 80]
fig, axes = plt.subplots(len(times), 2, figsize=(10, 8), sharex=True, sharey=True)
for col, (V, title) in enumerate([(V_real, "periodic box"), (V_cap, "with absorbing boundary")]):
    solver = SplitStep1D(g, V, dt)
    psi, t_now = psi0.copy(), 0.0
    for row, t in enumerate(times):
        psi = solver.evolve(psi, int(round((t - t_now) / dt)))
        t_now = t
        ax = axes[row, col]
        ax.plot(g.x, np.abs(psi) ** 2, lw=1.2)
        ax.fill_between(g.x, 0, 0.1 * V_real / V0, color=DIM, alpha=0.5)
        if col == 1:
            ax.axvspan(-80, -60, color="tab:red", alpha=0.12)
            ax.axvspan(60, 80, color="tab:red", alpha=0.12)
        ax.set_ylim(0, 0.12)
        ax.text(0.02, 0.78, f"t = {t}   norm = {norm_1d(psi, g.dx):.3f}", transform=ax.transAxes, fontsize=8)
        if row == 0:
            ax.set_title(title)
for ax in axes[-1]:
    ax.set_xlabel("x")
fig.suptitle("The packet that leaves the box wraps around (left) or is absorbed (right)", y=0.995)
save(fig, "absorbing_boundary.png")
