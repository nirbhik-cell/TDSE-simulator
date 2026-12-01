r"""Solvers for i dpsi/dt = H psi with H = -(1/2) laplacian + V (hbar = m = 1).

CrankNicolson1D   (1 + i dt H/2) psi' = (1 - i dt H/2) psi, hard walls (psi = 0 outside the grid).
SplitStep1D/2D    Strang splitting e^{-iV dt/2} F^-1 e^{-i k^2 dt/2} F e^{-iV dt/2}, periodic box.
DrivenSplitStep1D the same for a potential V(x, t).
imaginary_time_states_1d   lowest eigenstates by evolving in t -> -i tau.

Complex V is allowed everywhere; a negative imaginary part absorbs probability.
"""

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu


class CrankNicolson1D:
    def __init__(self, grid, V, dt):
        self.grid = grid
        self.dt = dt
        n, dx = grid.n, grid.dx

        # H = -(1/2) d^2/dx^2 + V, three-point stencil, psi = 0 outside the box.
        main = 1.0 / dx**2 + V
        off = -0.5 / dx**2 * np.ones(n - 1)
        H = sp.diags([off, main, off], offsets=[-1, 0, 1], format="csc")

        I = sp.identity(n, format="csc", dtype=complex)
        A = (I + 0.5j * dt * H).tocsc()
        self._B = (I - 0.5j * dt * H).tocsr()
        self._lu = splu(A)

    def step(self, psi):
        return self._lu.solve(self._B @ psi)

    def evolve(self, psi, n_steps):
        for _ in range(n_steps):
            psi = self.step(psi)
        return psi


class SplitStep1D:
    def __init__(self, grid, V, dt):
        self.grid = grid
        self.dt = dt
        self._half_V = np.exp(-0.5j * V * dt)
        self._kinetic = np.exp(-0.5j * grid.k**2 * dt)

    def step(self, psi):
        psi = self._half_V * psi
        psi = np.fft.ifft(self._kinetic * np.fft.fft(psi))
        return self._half_V * psi

    def evolve(self, psi, n_steps):
        for _ in range(n_steps):
            psi = self.step(psi)
        return psi


class SplitStep2D:
    def __init__(self, grid, V, dt):
        self.grid = grid
        self.dt = dt
        self._half_V = np.exp(-0.5j * V * dt)
        self._kinetic = np.exp(-0.5j * grid.k2 * dt)

    def step(self, psi):
        psi = self._half_V * psi
        psi = np.fft.ifft2(self._kinetic * np.fft.fft2(psi))
        return self._half_V * psi

    def evolve(self, psi, n_steps):
        for _ in range(n_steps):
            psi = self.step(psi)
        return psi


class DrivenSplitStep1D:
    """Split-step for a time-dependent potential V(x, t).

    `V_func(x, t)` is evaluated at the midpoint of each step, which keeps the
    scheme second-order in dt.
    """

    def __init__(self, grid, V_func, dt):
        self.grid = grid
        self.dt = dt
        self.V_func = V_func
        self.t = 0.0
        self._kinetic = np.exp(-0.5j * grid.k**2 * dt)

    def step(self, psi):
        V = self.V_func(self.grid.x, self.t + 0.5 * self.dt)
        half_V = np.exp(-0.5j * V * self.dt)
        psi = half_V * psi
        psi = np.fft.ifft(self._kinetic * np.fft.fft(psi))
        psi = half_V * psi
        self.t += self.dt
        return psi

    def evolve(self, psi, n_steps):
        for _ in range(n_steps):
            psi = self.step(psi)
        return psi


def imaginary_time_states_1d(grid, V, n_states=1, dtau=0.01, n_steps=4000, tol=1e-12):
    """Lowest eigenstates by imaginary-time evolution (t -> -i tau).

    e^{-H tau} damps each component by e^{-E tau}, so the lowest energy survives.
    Excited states are found by projecting out the states already found after every
    step. Strang splitting makes the energies off by O(dtau^2), and the box is periodic.

    Returns (E, psi) with psi[:, j] normalized, like eigenstates_1d.
    """
    half_V = np.exp(-0.5 * V * dtau)
    kinetic = np.exp(-0.5 * grid.k**2 * dtau)
    dx = grid.dx
    found, energies = [], []

    for j in range(n_states):
        psi = grid.x**j * np.exp(-(grid.x**2) / 8) + 0j  # start with the right parity
        E_old = np.inf
        for it in range(n_steps):
            psi = half_V * psi
            psi = np.fft.ifft(kinetic * np.fft.fft(psi))
            psi = half_V * psi
            for phi in found:
                psi = psi - phi * (np.sum(np.conj(phi) * psi) * dx)
            psi = psi / np.sqrt(np.sum(np.abs(psi) ** 2) * dx)
            if it % 50 == 0:
                phi_k = np.fft.fft(psi)
                E = (0.5 * np.sum(grid.k**2 * np.abs(phi_k) ** 2) / grid.n + np.sum(V * np.abs(psi) ** 2)) * dx
                E = float(np.real(E))
                if abs(E - E_old) < tol:
                    break
                E_old = E
        found.append(psi)
        energies.append(E)
    return np.array(energies), np.array(found).T
