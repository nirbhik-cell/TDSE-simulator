"""Convergence study: spatial order of the eigensolver, temporal order of both TDSE solvers,
and imaginary-time relaxation to the eigenstates."""

import matplotlib.pyplot as plt
import numpy as np

from _common import save, FG
from tdse import (Grid1D, CrankNicolson1D, SplitStep1D, eigenstates_1d, imaginary_time_states_1d,
                  gaussian_packet_1d, harmonic)

fig, axes = plt.subplots(1, 3, figsize=(14, 3.8))

# 1. spatial: eigenvalue error vs dx
ax = axes[0]
dxs, errs = [], []
for n in (150, 300, 600, 1200, 2400):
    g = Grid1D(L=24.0, n=n)
    E, _ = eigenstates_1d(g, harmonic(g.x), n_states=4)
    dxs.append(g.dx)
    errs.append(np.max(np.abs(E - (np.arange(4) + 0.5))))
dxs, errs = np.array(dxs), np.array(errs)
ax.loglog(dxs, errs, "o-", label="max eigenvalue error")
ax.loglog(dxs, errs[0] * (dxs / dxs[0]) ** 2, "--", color=FG, lw=1, label=r"$\propto \Delta x^2$")
ax.set_xlabel(r"$\Delta x$")
ax.set_ylabel("error")
ax.set_title("Eigensolver: spatial order")
ax.legend()

# 2. temporal: self-convergence of the two TDSE solvers
ax = axes[1]
g = Grid1D(L=30.0, n=600)
V = harmonic(g.x) + 0.3 * np.exp(-((g.x - 1) ** 2))
psi0 = gaussian_packet_1d(g.x, 2.0, 1.0, 0.5)
T = 2.0
ns = np.array([40, 80, 160, 320, 640])
for cls, name in [(SplitStep1D, "split-step"), (CrankNicolson1D, "Crank-Nicolson")]:

    def run(dt):
        return cls(g, V, dt).evolve(psi0.copy(), int(round(T / dt)))

    ref = run(T / 10240)
    e = [np.linalg.norm(run(T / n) - ref) * np.sqrt(g.dx) for n in ns]
    ax.loglog(T / ns, e, "o-", label=name)
dts = T / ns
ax.loglog(dts, 0.5 * e[0] * (dts / dts[0]) ** 2, "--", color=FG, lw=1, label=r"$\propto \Delta t^2$")
ax.set_xticks(dts, [f"{d:g}" for d in dts])
ax.minorticks_off()
ax.set_xlabel(r"$\Delta t$")
ax.set_ylabel(r"$\|\psi - \psi_{ref}\|$")
ax.set_title("TDSE solvers: temporal order")
ax.legend()

# 3. imaginary-time relaxation
ax = axes[2]
g = Grid1D(L=24.0, n=480)
step_counts = np.array([50, 100, 200, 400, 800, 1600, 3200])
for dtau in (0.05, 0.01):
    Es = []
    for n_steps in step_counts:
        E, _ = imaginary_time_states_1d(g, harmonic(g.x), n_states=1, dtau=dtau, n_steps=n_steps, tol=0)
        Es.append(abs(E[0] - 0.5))
    ax.loglog(step_counts * dtau, Es, "o-", label=rf"$\Delta\tau$ = {dtau}")
ax.set_xlabel(r"imaginary time $\tau$")
ax.set_ylabel(r"$|E - 1/2|$")
ax.set_title("Imaginary time: ground-state relaxation")
ax.legend()

fig.tight_layout()
save(fig, "convergence.png")
