"""Expectation values and distributions for 1D and 2D wavefunctions."""

import numpy as np


def expect_x(psi, grid):
    """<x> for a 1D state."""
    return float(np.sum(np.abs(psi) ** 2 * grid.x) * grid.dx)


def expect_p(psi, grid):
    """<p> = <k> for a 1D state, computed spectrally."""
    phi = np.fft.fft(psi)
    w = np.abs(phi) ** 2
    return float(np.sum(w * grid.k) / np.sum(w))


def momentum_distribution(psi, grid):
    """Return (k, |phi(k)|^2) sorted by k, with |phi|^2 normalized to integrate to 1."""
    phi = np.fft.fftshift(np.fft.fft(psi))
    k = np.fft.fftshift(grid.k)
    w = np.abs(phi) ** 2
    w = w / (np.sum(w) * (k[1] - k[0]))
    return k, w


def energy_1d(psi, grid, V):
    """<H> = <T> + <V> for a normalized 1D state (kinetic term evaluated spectrally).

    V may be complex (absorbing boundaries); only its real part contributes.
    """
    phi = np.fft.fft(psi)
    n = psi.size
    kinetic = 0.5 * np.sum(grid.k**2 * np.abs(phi) ** 2) / n  # Parseval: sum|psi|^2 = sum|phi|^2 / n
    potential = np.sum(np.real(V) * np.abs(psi) ** 2)
    return float((kinetic + potential) * grid.dx)


def energy_2d(psi, grid, V):
    """<H> for a 2D state on a periodic grid."""
    phi = np.fft.fft2(psi)
    n = psi.size
    kinetic = 0.5 * np.sum(grid.k2 * np.abs(phi) ** 2) / n
    potential = np.sum(np.real(V) * np.abs(psi) ** 2)
    return float((kinetic + potential) * grid.dx * grid.dy)


def probability_in_region(psi, grid, mask):
    """Probability that the particle is where `mask` is True (1D or 2D)."""
    d = grid.dx if not hasattr(grid, "dy") else grid.dx * grid.dy
    return float(np.sum(np.abs(psi[mask]) ** 2) * d)


def von_neumann_entropy_2d_partition(psi, grid):
    """Entanglement entropy between the x and y coordinates of a 2D state.

    Treat psi(x, y) as a bipartite state; the Schmidt coefficients are its
    singular values. Returns S = -sum p ln p with p = s^2 / sum s^2.
    A product state (e.g. a single Gaussian) gives 0.
    """
    s = np.linalg.svd(psi, compute_uv=False)
    p = s**2 / np.sum(s**2)
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log(p)))
