"""Exact (analytic) results for textbook systems, used both as references in tests
and as ready-made initial states. Units: hbar = m = 1."""

import numpy as np
from scipy.optimize import brentq
from scipy.special import ai_zeros


def well_edges(grid):
    """Walls of the infinite well that the hard-wall solvers implement.

    The solvers set psi = 0 one grid step beyond the first and last points, so the
    walls sit at x[0] - dx and x[-1] + dx and the well width is (n + 1) dx.
    Returns (x_left, x_right, width).
    """
    left = grid.x[0] - grid.dx
    right = grid.x[-1] + grid.dx
    return left, right, right - left


def infinite_well_energy(n, width):
    """E_n = n^2 pi^2 / (2 W^2), n = 1, 2, ..."""
    return (np.asarray(n, dtype=float) * np.pi) ** 2 / (2 * width**2)


def infinite_well_states(grid, n_states=6):
    """Exact eigenstates sqrt(2/W) sin(n pi (x - x_left) / W) of the grid's hard-wall box.

    Returns (E, psi) with psi[:, j] the state with n = j + 1, normalized on the grid.
    """
    left, _, W = well_edges(grid)
    n = np.arange(1, n_states + 1)
    psi = np.sqrt(2 / W) * np.sin(np.outer(grid.x - left, n) * np.pi / W)
    return infinite_well_energy(n, W), psi


def infinite_well_discrete_energy(n, grid):
    """Exact eigenvalues of the three-point-stencil Hamiltonian in the hard-wall box.

    The Dirichlet matrix has eigenvectors sin(m pi j / (N + 1)) and eigenvalues
    (1 - cos(m pi / (N + 1))) / dx^2, which tends to m^2 pi^2 / (2 W^2) as dx -> 0.
    """
    n = np.asarray(n, dtype=float)
    return (1 - np.cos(n * np.pi / (grid.n + 1))) / grid.dx**2


def revival_time(width):
    """Full quantum revival time of the infinite well, T = 4 W^2 / pi.

    Every E_n = n^2 pi^2 / (2 W^2), so at T all phases e^{-i E_n T} = e^{-2 pi i n^2} = 1.
    """
    return 4 * width**2 / np.pi


def finite_well_levels(V0, width):
    """Bound-state energies of a well V = 0 for |x| < a/2 and V0 outside.

    With k = sqrt(2E) and kappa = sqrt(2 (V0 - E)) the matching conditions give
        even states:  k tan(k a / 2) = kappa
        odd  states: -k cot(k a / 2) = kappa
    Returns the sorted energies.
    """
    a = width

    def even(E):
        k, kap = np.sqrt(2 * E), np.sqrt(2 * (V0 - E))
        return k * np.sin(k * a / 2) - kap * np.cos(k * a / 2)

    def odd(E):
        k, kap = np.sqrt(2 * E), np.sqrt(2 * (V0 - E))
        return k * np.cos(k * a / 2) + kap * np.sin(k * a / 2)

    # A state exists in each window where k a / 2 passes through a multiple of pi / 2.
    kmax = np.sqrt(2 * V0)
    n_max = int(np.floor(kmax * a / np.pi)) + 1
    levels = []
    for j in range(n_max + 1):
        lo = 0.5 * (j * np.pi / a) ** 2 * 1.0  # k a / 2 = j pi / 2  ->  k = j pi / a
        hi = min(0.5 * ((j + 1) * np.pi / a) ** 2, V0 * (1 - 1e-12))
        if lo >= V0:
            break
        f = even if j % 2 == 0 else odd
        lo = max(lo, 1e-12)
        if f(lo) * f(hi) < 0:
            levels.append(brentq(f, lo, hi, xtol=1e-14))
    return np.array(sorted(levels))


def delta_well_energy(strength):
    """Single bound state of V = -g delta(x): E = -g^2 / 2."""
    return -0.5 * strength**2


def morse_levels(D, a, n_max=None):
    """Exact bound levels of V = D (1 - e^{-a (x - x0)})^2:
        E_n = w0 (n + 1/2) - w0^2 (n + 1/2)^2 / (4 D),   w0 = a sqrt(2 D).
    Only n below the dissociation limit are returned.
    """
    w0 = a * np.sqrt(2 * D)
    n_bound = int(np.ceil(2 * D / w0 - 0.5))  # bound while n + 1/2 < 2 D / w0
    n = np.arange(n_bound if n_max is None else min(n_max, n_bound))
    return w0 * (n + 0.5) - w0**2 * (n + 0.5) ** 2 / (4 * D)


def bouncing_ball_levels(force, n_states=6):
    """Levels of V = F x (x > 0) above a hard floor: E_n = |a_n| (F^2 / 2)^(1/3),
    where a_n are the zeros of the Airy function Ai.
    """
    zeros = -ai_zeros(n_states)[0]
    return zeros * (force**2 / 2) ** (1 / 3)


def step_reflection(k, V0):
    """Reflection probability of a plane wave with E = k^2 / 2 > V0 at a potential step V0.

    R = ((k - q) / (k + q))^2 with q = sqrt(k^2 - 2 V0).
    """
    q = np.sqrt(k**2 - 2 * V0)
    return ((k - q) / (k + q)) ** 2
