"""A harmonic oscillator driven by F cos(Omega t): resonance, and agreement with Ehrenfest."""

import matplotlib.pyplot as plt
import numpy as np

from _common import save, FG
from tdse import Grid1D, DrivenSplitStep1D, gaussian_packet_1d, driven_harmonic, expect_x

g = Grid1D(L=60.0, n=1200)
F, dt, T = 0.1, 0.005, 40.0
steps = int(round(T / dt))
fig, axes = plt.subplots(1, 2, figsize=(10, 3.6))

for ax, Om, label in [(axes[0], 0.6, r"off resonance, $\Omega = 0.6$"), (axes[1], 1.0, r"on resonance, $\Omega = 1$")]:
    psi = gaussian_packet_1d(g.x, 0.0, np.sqrt(0.5), 0.0)
    solver = DrivenSplitStep1D(g, lambda x, t: driven_harmonic(x, t, force=F, drive_freq=Om), dt)
    ts, xs = [], []
    for i in range(0, steps, 20):
        ts.append(solver.t)
        xs.append(expect_x(psi, g))
        psi = solver.evolve(psi, 20)
    ts = np.array(ts)
    exact = F / (1 - Om**2) * (np.cos(Om * ts) - np.cos(ts)) if Om != 1.0 else 0.5 * F * ts * np.sin(ts)
    ax.plot(ts, xs, lw=2, label="numerical")
    ax.plot(ts, exact, "--", color=FG, lw=1, label="exact (Ehrenfest)")
    ax.set_title(label)
    ax.set_xlabel("t")
    ax.set_ylabel(r"$\langle x\rangle$")
    ax.legend(loc="lower left")
save(fig, "driven_oscillator.png")
