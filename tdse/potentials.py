"""Potential energy functions V(x) and V(x, y). Each function returns an array."""

import numpy as np


def free(x):
    return np.zeros_like(x, dtype=float)


def harmonic(x, omega=1.0):
    """V = (1/2) omega^2 x^2  (m = 1)."""
    return 0.5 * omega**2 * x**2


def square_barrier(x, V0, width, center=0.0):
    """Rectangular barrier of height V0 and given width."""
    return np.where(np.abs(x - center) < width / 2, V0, 0.0)


def double_well(x, a=2.0, b=1.0):
    """Quartic double well V = b (x^2 - a^2)^2 / a^2, with minima at x = +-a."""
    return b * (x**2 - a**2) ** 2 / a**2


def double_slit_wall(X, Y, V0=200.0, wall_x=0.0, thickness=0.6, slit_width=0.8, slit_sep=3.0):
    """Thin wall at x = wall_x with two slits centered at y = +-slit_sep/2.

    Returns an array of shape X.shape. A large finite V0 approximates a hard wall.
    """
    in_wall = np.abs(X - wall_x) < thickness / 2
    in_slit1 = np.abs(Y - slit_sep / 2) < slit_width / 2
    in_slit2 = np.abs(Y + slit_sep / 2) < slit_width / 2
    return np.where(in_wall & ~(in_slit1 | in_slit2), V0, 0.0)


def absorbing_boundary(x, width, strength=1.0):
    """Complex absorbing potential  -i W(x)  for the edges of a 1D box.

    W rises quadratically from 0 over the outer `width` on each side, so a
    wavepacket that reaches the edge decays instead of wrapping around (split-step)
    or reflecting (Crank-Nicolson). Add the result to the real potential.
    The evolution is no longer unitary: the lost norm is the probability absorbed.
    """
    x = np.asarray(x, dtype=float)
    half = 0.5 * (x.max() - x.min())
    depth = np.clip((np.abs(x) - (half - width)) / width, 0.0, None)
    return -1j * strength * depth**2


def absorbing_boundary_2d(X, Y, width, strength=1.0):
    """2D version: absorbing frame of the given width around the whole box."""
    return absorbing_boundary(X[:, 0], width, strength)[:, None] + absorbing_boundary(
        Y[0, :], width, strength
    )[None, :]


def driven_harmonic(x, t, omega=1.0, force=0.1, drive_freq=0.5):
    """Harmonic trap plus an oscillating uniform force: V = w^2 x^2 / 2 - F x cos(Omega t)."""
    return 0.5 * omega**2 * x**2 - force * x * np.cos(drive_freq * t)


def finite_well(x, V0, width, center=0.0):
    """Finite square well: 0 inside |x - center| < width / 2, V0 outside."""
    return np.where(np.abs(x - center) < width / 2, 0.0, V0)


def step_potential(x, V0, x0=0.0):
    """Potential step: 0 for x < x0, V0 for x >= x0."""
    return np.where(x >= x0, V0, 0.0)


def delta_well(grid, strength, x0=0.0):
    """Attractive delta potential V = -g delta(x - x0), on the grid point nearest x0.

    The delta is represented by a single value -g / dx, so its integral is -g.
    """
    V = np.zeros(grid.n)
    V[np.argmin(np.abs(grid.x - x0))] = -strength / grid.dx
    return V


def morse(x, D, a, x0=0.0):
    """Morse potential D (1 - exp(-a (x - x0)))^2, a model of a diatomic bond."""
    return D * (1 - np.exp(-a * (x - x0))) ** 2


def linear_potential(x, force, x_floor):
    """V = F (x - x_floor): a uniform force measured from a floor at x_floor.

    Put a hard wall at x_floor (the left edge of the grid) for the bouncing ball.
    """
    return force * (x - x_floor)
