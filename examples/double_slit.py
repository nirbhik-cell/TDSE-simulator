"""2D double slit with the split-step Fourier method."""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter

from tdse import Grid2D, SplitStep2D, gaussian_packet_2d, double_slit_wall, norm_2d

OUT = os.path.join(os.path.dirname(__file__), "..", "figures")
os.makedirs(OUT, exist_ok=True)

g = Grid2D(Lx=40.0, Ly=40.0, nx=512, ny=512)
X, Y = g.mesh
V = double_slit_wall(X, Y, V0=300.0, wall_x=0.0, thickness=0.6, slit_width=0.8, slit_sep=3.0)

# Absorbing-free periodic box: stop before the packet wraps around.
psi = gaussian_packet_2d(X, Y, x0=-10.0, y0=0.0, sigma=1.5, kx0=4.0, ky0=0.0)
dt, steps_per_frame, n_frames = 0.002, 25, 125
solver = SplitStep2D(g, V, dt)

frames = []
for _ in range(n_frames):
    frames.append(np.abs(psi) ** 2)
    psi = solver.evolve(psi, steps_per_frame)
print("norm after run:", norm_2d(psi, g.dx, g.dy))

vmax = max(f.max() for f in frames[10:]) * 0.5
fig, ax = plt.subplots(figsize=(5.5, 5))
im = ax.imshow(
    frames[0].T,
    origin="lower",
    extent=[g.x[0], g.x[-1], g.y[0], g.y[-1]],
    vmax=vmax,
    cmap="magma",
)
ax.contour(X, Y, V, levels=[1.0], colors="cyan", linewidths=0.6)
ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_title("Double slit")


def update(i):
    im.set_data(frames[i].T)
    return (im,)


FuncAnimation(fig, update, frames=n_frames, interval=50).save(
    os.path.join(OUT, "double_slit.gif"), writer=PillowWriter(fps=15)
)
plt.close(fig)

# Interference pattern on a "screen" at x = 12
fig, ax = plt.subplots(figsize=(6, 3.5))
ix = np.argmin(np.abs(g.x - 12.0))
ax.plot(g.y, np.abs(psi[ix, :]) ** 2)
ax.set_xlim(-15, 15)
ax.set_xlabel("y")
ax.set_ylabel(r"$|\psi|^2$ at x = 12")
ax.set_title("Interference fringes on the screen")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "double_slit_screen.png"), dpi=140)
plt.close(fig)
print("Saved double_slit.gif and double_slit_screen.png")
