"""Stationary states: solve H psi = E psi on a grid with psi = 0 at the edges."""

import numpy as np
from scipy.linalg import eigh_tridiagonal


def eigenstates_1d(grid, V, n_states=6):
    """Lowest n_states eigenpairs of H = -(1/2) d^2/dx^2 + V.

    Returns (E, psi) with psi[:, j] normalized so that sum |psi|^2 dx = 1.
    """
    dx = grid.dx
    main = 1.0 / dx**2 + V
    off = -0.5 / dx**2 * np.ones(grid.n - 1)
    E, vecs = eigh_tridiagonal(main, off, select="i", select_range=(0, n_states - 1))
    vecs = vecs / np.sqrt(dx)
    return E, vecs
