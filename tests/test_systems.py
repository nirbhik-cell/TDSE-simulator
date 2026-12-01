"""Textbook systems: each numerical result is compared with its exact solution."""

import numpy as np
import pytest

from tdse import (
    Grid1D,
    CrankNicolson1D,
    eigenstates_1d,
    gaussian_packet_1d,
    free,
    finite_well,
    step_potential,
    square_barrier,
    delta_well,
    morse,
    linear_potential,
    norm_1d,
)
from tdse import analytic as an


def test_infinite_well_discrete_spectrum_is_exact():
    # The Dirichlet tridiagonal matrix has the closed-form eigenvalues (1 - cos(m pi/(N+1)))/dx^2.
    g = Grid1D(L=10.0, n=500)
    E, _ = eigenstates_1d(g, free(g.x), n_states=6)
    assert E == pytest.approx(an.infinite_well_discrete_energy(np.arange(1, 7), g), rel=1e-12)


def test_infinite_well_energies_approach_continuum_result():
    # E_n = n^2 pi^2 / (2 W^2) with W = (n_points + 1) dx; error O(dx^2).
    g = Grid1D(L=10.0, n=2000)
    _, _, W = an.well_edges(g)
    E, _ = eigenstates_1d(g, free(g.x), n_states=5)
    assert E == pytest.approx(an.infinite_well_energy(np.arange(1, 6), W), rel=1e-5)


def test_infinite_well_eigenfunctions_are_sines():
    g = Grid1D(L=10.0, n=500)
    _, num = eigenstates_1d(g, free(g.x), n_states=4)
    _, exact = an.infinite_well_states(g, n_states=4)
    for j in range(4):
        assert abs(np.sum(num[:, j] * exact[:, j]) * g.dx) == pytest.approx(1.0, abs=1e-9)


def test_infinite_well_quantum_revival():
    # With E_n = n^2 pi^2/(2 W^2) every phase e^{-i E_n T} equals 1 at T = 4 W^2 / pi,
    # so any state returns exactly to itself.
    g = Grid1D(L=8.0, n=800)
    _, _, W = an.well_edges(g)
    T = an.revival_time(W)
    dt = 0.005
    psi0 = gaussian_packet_1d(g.x, -1.0, 0.5, 0.0)
    psi = CrankNicolson1D(g, free(g.x), dt).evolve(psi0.copy(), int(round(T / dt)))
    overlap = abs(np.sum(np.conj(psi0) * psi) * g.dx) ** 2
    assert overlap == pytest.approx(1.0, abs=0.01)


def test_finite_well_levels_match_transcendental_equation():
    g = Grid1D(L=40.0, n=2000)
    a, V0 = 4.0, 5.0
    exact = an.finite_well_levels(V0, a)
    V = finite_well(g.x, V0, a, center=0.5 * g.dx)  # edges mid-cell
    E, _ = eigenstates_1d(g, V, n_states=len(exact))
    assert len(exact) == 5
    assert E == pytest.approx(exact, abs=1e-3)


def test_delta_well_bound_state():
    g = Grid1D(L=40.0, n=4000)
    E, _ = eigenstates_1d(g, delta_well(g, 1.0), n_states=1)
    assert E[0] == pytest.approx(an.delta_well_energy(1.0), abs=1e-3)


def test_morse_levels():
    g = Grid1D(L=40.0, n=4000)
    exact = an.morse_levels(10.0, 0.5)
    E, _ = eigenstates_1d(g, morse(g.x, 10.0, 0.5), n_states=6)
    assert len(exact) == 9
    assert E == pytest.approx(exact[:6], abs=5e-4)


def test_bouncing_ball_levels_are_airy_zeros():
    g = Grid1D(L=40.0, n=4000)
    left, _, _ = an.well_edges(g)
    E, _ = eigenstates_1d(g, linear_potential(g.x, 1.0, left), n_states=5)
    assert E == pytest.approx(an.bouncing_ball_levels(1.0, 5), abs=1e-3)


def test_step_potential_reflection():
    V0, k0, sigma = 1.0, 2.0, 12.0  # E = 2 > V0, so only partial reflection
    k = np.linspace(k0 - 5 / sigma, k0 + 5 / sigma, 4001)
    w = np.exp(-2 * sigma**2 * (k - k0) ** 2)
    w /= np.trapezoid(w, k)
    R_exact = np.trapezoid(w * an.step_reflection(k, V0), k)

    g = Grid1D(L=400.0, n=8000)
    psi = gaussian_packet_1d(g.x, -60.0, sigma, k0)
    V = step_potential(g.x, V0, x0=-0.5 * g.dx)
    psi = CrankNicolson1D(g, V, dt=0.02).evolve(psi, int(round(70.0 / 0.02)))
    R_num = np.sum(np.abs(psi[g.x < 0]) ** 2) * g.dx
    assert norm_1d(psi, g.dx) == pytest.approx(1.0, abs=1e-10)
    assert R_num == pytest.approx(R_exact, rel=0.03)


def test_transmission_spectrum_from_one_wavepacket():
    # A broad packet hits a barrier once. The transmitted part has momentum density
    # T(k) |phi0(k)|^2, so T(k) = |phi_T|^2 / |phi_0|^2 for every k in the packet,
    # including the resonances above the barrier top.
    V0, a = 2.0, 3.0
    g = Grid1D(L=800.0, n=16000)
    V = square_barrier(g.x, V0, a, center=0.5 * g.dx)
    psi0 = gaussian_packet_1d(g.x, -40.0, 2.0, 2.2)
    psi = CrankNicolson1D(g, V, dt=0.02).evolve(psi0.copy(), int(round(90 / 0.02)))
    transmitted = np.where(g.x > a / 2 + 2, psi, 0)

    inc = np.abs(np.fft.fft(psi0)) ** 2
    out = np.abs(np.fft.fft(transmitted)) ** 2
    k = g.k
    ok = (k > 0.4) & (k < 4.0) & (inc > 2e-3 * inc.max())
    assert ok.sum() > 100
    assert out[ok] / inc[ok] == pytest.approx(an.barrier_transmission(k[ok], V0, a), abs=0.015)
