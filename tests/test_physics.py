"""Physics validation tests: each compares a solver against an exact result."""

import numpy as np
import pytest

from qsim import (
    Grid1D,
    CrankNicolson1D,
    SplitStep1D,
    gaussian_packet_1d,
    norm_1d,
    harmonic,
    free,
    square_barrier,
    eigenstates_1d,
)
from qsim.states import mean_and_std_1d


def test_crank_nicolson_conserves_norm():
    g = Grid1D(L=80.0, n=2000)
    psi = gaussian_packet_1d(g.x, -10.0, 1.0, 2.0)
    solver = CrankNicolson1D(g, square_barrier(g.x, 3.0, 1.0), dt=0.01)
    psi = solver.evolve(psi, 1500)
    assert norm_1d(psi, g.dx) == pytest.approx(1.0, abs=1e-10)


def test_free_packet_spreading_matches_analytic():
    # sigma(t) = sigma0 * sqrt(1 + (t / (2 sigma0^2))^2)   for hbar = m = 1
    sigma0, t_total, dt = 1.0, 6.0, 0.005
    g = Grid1D(L=120.0, n=2400)
    psi = gaussian_packet_1d(g.x, 0.0, sigma0, 0.0)
    solver = CrankNicolson1D(g, free(g.x), dt=dt)
    psi = solver.evolve(psi, int(round(t_total / dt)))
    _, sigma_num = mean_and_std_1d(psi, g.x, g.dx)
    sigma_exact = sigma0 * np.sqrt(1 + (t_total / (2 * sigma0**2)) ** 2)
    assert sigma_num == pytest.approx(sigma_exact, rel=1e-3)


def test_free_packet_moves_with_group_velocity():
    # <x>(t) = x0 + k0 t   for hbar = m = 1
    g = Grid1D(L=120.0, n=2400)
    psi = gaussian_packet_1d(g.x, -20.0, 1.5, 3.0)
    solver = SplitStep1D(g, free(g.x), dt=0.005)
    t = 5.0
    psi = solver.evolve(psi, int(round(t / 0.005)))
    mean, _ = mean_and_std_1d(psi, g.x, g.dx)
    assert mean == pytest.approx(-20.0 + 3.0 * t, abs=1e-3)


def test_harmonic_oscillator_spectrum():
    g = Grid1D(L=24.0, n=2400)
    E, _ = eigenstates_1d(g, harmonic(g.x, omega=1.0), n_states=6)
    assert E == pytest.approx(np.arange(6) + 0.5, abs=5e-4)


def test_spectrum_converges_second_order_in_dx():
    # Three-point stencil => error ~ dx^2: halving dx cuts the error by ~4.
    errs = []
    for n in (600, 1200, 2400):
        g = Grid1D(L=24.0, n=n)
        E, _ = eigenstates_1d(g, harmonic(g.x), n_states=4)
        errs.append(np.max(np.abs(E - (np.arange(4) + 0.5))))
    assert errs[0] / errs[1] == pytest.approx(4.0, rel=0.1)
    assert errs[1] / errs[2] == pytest.approx(4.0, rel=0.1)


def test_harmonic_ground_state_is_stationary():
    g = Grid1D(L=24.0, n=2400)
    V = harmonic(g.x)
    _, vecs = eigenstates_1d(g, V, n_states=1)
    psi0 = vecs[:, 0].astype(complex)
    solver = CrankNicolson1D(g, V, dt=0.005)
    psi = solver.evolve(psi0.copy(), 800)
    # Only a global phase may change.
    overlap = np.abs(np.sum(np.conj(psi0) * psi) * g.dx)
    assert overlap == pytest.approx(1.0, abs=1e-6)


def test_coherent_state_oscillates_classically():
    # Packet displaced by x0 in a unit harmonic trap: <x>(t) = x0 cos(t).
    g = Grid1D(L=40.0, n=2000)
    V = harmonic(g.x)
    psi = gaussian_packet_1d(g.x, 3.0, np.sqrt(0.5), 0.0)  # ground-state width
    solver = CrankNicolson1D(g, V, dt=0.002)
    t = 2.0
    psi = solver.evolve(psi, int(round(t / 0.002)))
    mean, _ = mean_and_std_1d(psi, g.x, g.dx)
    assert mean == pytest.approx(3.0 * np.cos(t), abs=2e-3)


def _barrier_transmission(k, V0, a):
    E = 0.5 * k**2
    kappa = np.sqrt(2 * (V0 - E))
    return 1.0 / (1.0 + V0**2 * np.sinh(kappa * a) ** 2 / (4 * E * (V0 - E)))


def test_tunneling_matches_analytic_transmission():
    V0, a, k0, sigma = 2.0, 1.0, 1.4, 8.0  # E = k0^2/2 = 0.98 < V0

    # Analytic T averaged over the packet's momentum distribution
    # |phi(k)|^2 ~ exp(-2 sigma^2 (k - k0)^2).
    k = np.linspace(k0 - 3 / sigma, k0 + 3 / sigma, 4001)
    w = np.exp(-2 * sigma**2 * (k - k0) ** 2)
    w /= np.trapezoid(w, k)
    T_exact = np.trapezoid(w * _barrier_transmission(k, V0, a), k)

    g = Grid1D(L=400.0, n=8000)
    psi = gaussian_packet_1d(g.x, -60.0, sigma, k0)
    # Put the barrier edges mid-cell so its effective width is exactly a.
    V = square_barrier(g.x, V0, a, center=0.5 * g.dx)
    assert np.sum(V > 0) * g.dx == pytest.approx(a)
    solver = CrankNicolson1D(g, V, dt=0.02)
    psi = solver.evolve(psi, int(round(110.0 / 0.02)))

    T_num = np.sum(np.abs(psi[g.x > a]) ** 2) * g.dx
    assert T_num == pytest.approx(T_exact, rel=0.01)


def test_splitstep_and_crank_nicolson_agree():
    g = Grid1D(L=100.0, n=2000)
    V = square_barrier(g.x, 2.0, 1.0)
    psi0 = gaussian_packet_1d(g.x, -20.0, 2.0, 1.5)
    cn = CrankNicolson1D(g, V, dt=0.005).evolve(psi0.copy(), 2000)
    ss = SplitStep1D(g, V, dt=0.005).evolve(psi0.copy(), 2000)
    # Barrier edges are discontinuous, so allow a modest density difference.
    diff = np.sum(np.abs(np.abs(cn) ** 2 - np.abs(ss) ** 2)) * g.dx
    assert diff < 0.02
