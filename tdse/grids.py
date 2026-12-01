"""Uniform spatial grids."""

from dataclasses import dataclass, field

import numpy as np


@dataclass
class Grid1D:
    """Uniform 1D grid on [-L/2, L/2) with n points."""

    L: float
    n: int
    x: np.ndarray = field(init=False)
    dx: float = field(init=False)

    def __post_init__(self):
        self.dx = self.L / self.n
        self.x = -self.L / 2 + self.dx * np.arange(self.n)

    @property
    def k(self):
        """Angular wavenumbers matching numpy's FFT ordering."""
        return 2 * np.pi * np.fft.fftfreq(self.n, d=self.dx)


@dataclass
class Grid2D:
    """Uniform 2D grid on [-Lx/2, Lx/2) x [-Ly/2, Ly/2)."""

    Lx: float
    Ly: float
    nx: int
    ny: int
    x: np.ndarray = field(init=False)
    y: np.ndarray = field(init=False)
    dx: float = field(init=False)
    dy: float = field(init=False)

    def __post_init__(self):
        self.dx = self.Lx / self.nx
        self.dy = self.Ly / self.ny
        self.x = -self.Lx / 2 + self.dx * np.arange(self.nx)
        self.y = -self.Ly / 2 + self.dy * np.arange(self.ny)

    @property
    def mesh(self):
        """Return X, Y arrays with shape (nx, ny)."""
        return np.meshgrid(self.x, self.y, indexing="ij")

    @property
    def k2(self):
        """k_x^2 + k_y^2 with shape (nx, ny), FFT ordering."""
        kx = 2 * np.pi * np.fft.fftfreq(self.nx, d=self.dx)
        ky = 2 * np.pi * np.fft.fftfreq(self.ny, d=self.dy)
        KX, KY = np.meshgrid(kx, ky, indexing="ij")
        return KX**2 + KY**2
