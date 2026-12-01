"""Transmission spectrum T(E) of a barrier from a single wavepacket.

A packet with a broad momentum distribution hits the barrier once. After the collision the
transmitted part, x > barrier, has momentum density T(k) |phi0(k)|^2, so dividing by the
incident density gives T(k) for every k the packet contains. Above the barrier top T has
resonances (T = 1 when q a = n pi, with q = sqrt(2 (E - V0))).
"""

import matplotlib.pyplot as plt
import numpy as np

from _common import save, FG, DIM
from tdse import Grid1D, CrankNicolson1D, gaussian_packet_1d, square_barrier
from tdse import analytic as an

V0, a = 2.0, 3.0
g = Grid1D(L=800.0, n=16000)
V = square_barrier(g.x, V0, a, center=0.5 * g.dx)
psi0 = gaussian_packet_1d(g.x, -40.0, 2.0, 2.2)

psi = CrankNicolson1D(g, V, dt=0.02).evolve(psi0.copy(), int(round(90 / 0.02)))
transmitted = np.where(g.x > a / 2 + 2, psi, 0)

k = np.fft.fftshift(g.k)
inc = np.abs(np.fft.fftshift(np.fft.fft(psi0))) ** 2
out = np.abs(np.fft.fftshift(np.fft.fft(transmitted))) ** 2
ok = (k > 0.4) & (k < 4.0) & (inc > 2e-3 * inc.max())
E = 0.5 * k[ok] ** 2
T_num = out[ok] / inc[ok]

kk = np.linspace(0.4, 4.0, 1500)
fig, ax = plt.subplots(figsize=(8, 3.8))
ax.plot(0.5 * kk**2, an.barrier_transmission(kk, V0, a), color=FG, lw=1, label=r"exact $T(E)$")
ax.plot(E, T_num, ".", ms=2.5, color="C1", label=r"one wavepacket, $|\phi_T|^2/|\phi_0|^2$")
ax.axvline(V0, color=DIM, ls=":", lw=1)
ax.text(V0 + 0.05, 0.05, r"$E = V_0$", color=DIM)
ax.set_xlabel(r"E  (units of $\hbar^2/mL_0^2$)")
ax.set_ylabel("T")
ax.set_title(f"Square barrier, $V_0 = {V0:g}$, $a = {a:g}$: tunneling below, resonances above")
ax.set_ylim(0, 1.05)
ax.legend(loc="lower right")
save(fig, "transmission_spectrum.png")
print("max |T_num - T_exact| =", np.max(np.abs(T_num - an.barrier_transmission(k[ok], V0, a))))
