"""Initial states, norms and position statistics."""

import numpy as np


def gaussian_packet_1d(x, x0, sigma, k0):
    r"""Normalized Gaussian wavepacket.

    psi(x) = (2 pi sigma^2)^(-1/4) exp(-(x-x0)^2 / (4 sigma^2)) exp(i k0 x)

    sigma is the standard deviation of |psi|^2.
    """
    amp = (2 * np.pi * sigma**2) ** (-0.25)
    return amp * np.exp(-((x - x0) ** 2) / (4 * sigma**2)) * np.exp(1j * k0 * x)


def gaussian_packet_2d(X, Y, x0, y0, sigma, kx0, ky0):
    """Normalized isotropic 2D Gaussian wavepacket."""
    amp = (2 * np.pi * sigma**2) ** (-0.5)
    env = np.exp(-((X - x0) ** 2 + (Y - y0) ** 2) / (4 * sigma**2))
    return amp * env * np.exp(1j * (kx0 * X + ky0 * Y))


def norm_1d(psi, dx):
    """Integral of |psi|^2 (should stay 1)."""
    return float(np.sum(np.abs(psi) ** 2) * dx)


def norm_2d(psi, dx, dy):
    return float(np.sum(np.abs(psi) ** 2) * dx * dy)


def mean_and_std_1d(psi, x, dx):
    """Position expectation value and standard deviation."""
    p = np.abs(psi) ** 2 * dx
    mean = np.sum(p * x)
    var = np.sum(p * (x - mean) ** 2)
    return float(mean), float(np.sqrt(var))
