r"""Time evolution of  i d(psi)/dt = H psi,  H = -(1/2) nabla^2 + V   (hbar = m = 1).

Three solvers:

* CrankNicolson1D : implicit, second-order in dt and dx, unitary, hard-wall
  (psi = 0) boundaries. Solves
      (1 + i dt H / 2) psi^{n+1} = (1 - i dt H / 2) psi^n
  with a pre-factorized sparse matrix.

* SplitStep1D / SplitStep2D : Strang splitting
      psi -> e^{-i V dt/2} F^{-1} e^{-i k^2 dt/2} F e^{-i V dt/2} psi
  Periodic boundaries, second-order in dt, spectrally accurate in space.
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


def imaginary_time_states_1d(grid, V, n_states=1, dtau=0.01, n_steps=4000, tol=1e-12, guess=None):
    """Lowest eigenstates by imaginary-time evolution (t -> -i tau).

    Propagating with e^{-H tau} damps every component by e^{-E tau}, so the lowest
    energy survives. Excited states are found by re-orthogonalizing against the
    states already found after every step. Uses Strang splitting, so the energies
    carry an O(dtau^2) error and the box is periodic.

    Returns (E, psi) with psi[:, j] normalized, like eigenstates_1d.
    """
    half_V = np.exp(-0.5 * V * dtau)
    kinetic = np.exp(-0.5 * grid.k**2 * dtau)
    dx = grid.dx
    rng = np.random.default_rng(0)
    found, energies = [], []

    for j in range(n_states):
        if guess is not None and j == 0:
            psi = np.asarray(guess, dtype=complex).copy()
        else:
            psi = np.exp(-(grid.x**2) / 8) * (1 + 0.1 * rng.standard_normal(grid.n)) + 0j
            psi = psi * (grid.x ** (j % 2))  # parity hint speeds up convergence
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
