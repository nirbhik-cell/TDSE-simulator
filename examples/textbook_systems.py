"""Gallery of textbook systems with exact results, and the quantum carpet of the infinite well."""

import matplotlib.pyplot as plt
import numpy as np

from _common import save, FG, DIM
from tdse import (Grid1D, CrankNicolson1D, eigenstates_1d, gaussian_packet_1d, free, finite_well,
                  delta_well, morse, linear_potential)
from tdse import analytic as an


def panel(ax, x, V, E, psi, exact, title, xlim, ylim, scale):
    ax.plot(x, V, color=FG, lw=1.2)
    for j, e in enumerate(E):
        ax.axhline(e, color="C%d" % (j % 10), lw=0.6, alpha=0.5)
        ax.plot(x, e + scale * psi[:, j], color="C%d" % (j % 10), lw=1.2)
    for e in exact:
        ax.plot([xlim[1]], [e], marker="<", color="crimson", ms=5, clip_on=False)
    ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_title(title, fontsize=10)
    ax.set_xlabel("x"); ax.set_ylabel("E")


fig, axes = plt.subplots(2, 3, figsize=(14, 8))

# infinite well
g = Grid1D(L=10.0, n=1000)
left, right, W = an.well_edges(g)
E, psi = eigenstates_1d(g, free(g.x), 5)

ax = axes[0, 0]
panel(ax, g.x, np.zeros(g.n), E, psi, an.infinite_well_energy(np.arange(1, 6), W),
      r"Infinite well: $E_n = n^2\pi^2/2W^2$", (left - 0.3, right + 0.3), (0, 1.5), 0.25)
ax.axvline(left, color=FG, lw=2); ax.axvline(right, color=FG, lw=2)

# finite well
g = Grid1D(L=40.0, n=2000); a, V0 = 4.0, 5.0
exact = an.finite_well_levels(V0, a)
E, psi = eigenstates_1d(g, finite_well(g.x, V0, a, center=0.5 * g.dx), len(exact))
panel(axes[0, 1], g.x, finite_well(g.x, V0, a, center=0.5 * g.dx), E, psi, exact,
      r"Finite well: roots of $k\,\tan(ka/2)=\kappa$", (-6, 6), (0, 6), 1.2)

# delta well
g = Grid1D(L=40.0, n=4000)
E, psi = eigenstates_1d(g, delta_well(g, 1.0), 1)
ax = axes[0, 2]
ax.plot(g.x, E[0] + 0.8 * np.abs(psi[:, 0]), color="C0")
ax.axhline(E[0], color="C0", lw=0.6); ax.plot([6], [an.delta_well_energy(1.0)], "<", color="crimson", clip_on=False)
ax.set_xlim(-6, 6); ax.set_ylim(-0.7, 0.3); ax.set_title(r"Delta well: $E=-g^2/2$", fontsize=10)
ax.set_xlabel("x"); ax.set_ylabel("E")

# Morse
g = Grid1D(L=40.0, n=4000)
exact = an.morse_levels(10.0, 0.5)
E, psi = eigenstates_1d(g, morse(g.x, 10.0, 0.5), 6)
panel(axes[1, 0], g.x, morse(g.x, 10.0, 0.5), E, psi, exact[:6], "Morse potential (diatomic bond)", (-4, 16), (0, 11), 1.5)

# bouncing ball
g = Grid1D(L=40.0, n=4000)
left, _, _ = an.well_edges(g)
Vl = linear_potential(g.x, 1.0, left)
E, psi = eigenstates_1d(g, Vl, 5)
panel(axes[1, 1], g.x, Vl, E, psi, an.bouncing_ball_levels(1.0, 5), "Bouncing ball: Airy zeros", (left, left + 12), (0, 8), 1.2)

# quantum carpet
g = Grid1D(L=8.0, n=800)
_, _, W = an.well_edges(g)
T = an.revival_time(W)
dt, n_frames = 0.01, 400
steps = int(round(T / dt / n_frames))
solver = CrankNicolson1D(g, free(g.x), dt)
psi = gaussian_packet_1d(g.x, -1.0, 0.35, 0.0).astype(complex)
carpet = []
for _ in range(n_frames):
    carpet.append(np.abs(psi) ** 2)
    psi = solver.evolve(psi, steps)
ax = axes[1, 2]
ax.imshow(np.array(carpet).T, origin="lower", aspect="auto", cmap="magma",
          extent=[0, n_frames * steps * dt / T, g.x[0], g.x[-1]], vmax=np.percentile(carpet, 99.5))
ax.set_xlabel("t / T_rev"); ax.set_ylabel("x"); ax.set_title("Quantum carpet: infinite well, one revival", fontsize=10)

fig.suptitle("Numerical levels and wavefunctions; red triangles mark the exact energies", y=0.995)
fig.tight_layout()
save(fig, "textbook_systems.png")
