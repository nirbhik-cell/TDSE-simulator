"""Validation of absorbing boundaries, imaginary time, driving and temporal order."""

import numpy as np
import pytest

from tdse import (
    Grid1D,
    Grid2D,
    CrankNicolson1D,
    SplitStep1D,
    SplitStep2D,
    DrivenSplitStep1D,
    gaussian_packet_1d,
    gaussian_packet_2d,
    free,
    harmonic,
    absorbing_boundary,
    absorbing_boundary_2d,
    double_well,
    driven_harmonic,
    eigenstates_1d,
    imaginary_time_states_1d,
    norm_1d,
    norm_2d,
    energy_1d,
    expect_x,
    expect_p,
    von_neumann_entropy_2d_partition,
)


def test_absorbing_boundary_removes_outgoing_packet():
    g = Grid1D(L=100.0, n=2000)
    V = free(g.x) + absorbing_boundary(g.x, width=10.0, strength=2.0)
    psi = gaussian_packet_1d(g.x, 0.0, 2.0, 3.0)
    psi = SplitStep1D(g, V, dt=0.01).evolve(psi, 3000)  # t = 30: packet has gone ~90 units
    assert norm_1d(psi, g.dx) < 1e-3


def test_without_absorber_packet_wraps_around():
    # Control for the test above: on the periodic grid the norm stays 1.
    g = Grid1D(L=100.0, n=2000)
    psi = gaussian_packet_1d(g.x, 0.0, 2.0, 3.0)
    psi = SplitStep1D(g, free(g.x), dt=0.01).evolve(psi, 3000)
    assert norm_1d(psi, g.dx) == pytest.approx(1.0, abs=1e-10)


def test_absorbing_boundary_works_in_crank_nicolson():
    g = Grid1D(L=100.0, n=2000)
    V = free(g.x) + absorbing_boundary(g.x, width=10.0, strength=2.0)
    psi = gaussian_packet_1d(g.x, 0.0, 2.0, 3.0)
    psi = CrankNicolson1D(g, V, dt=0.01).evolve(psi, 3000)
    assert norm_1d(psi, g.dx) < 1e-3


def test_absorbing_boundary_2d():
    g = Grid2D(Lx=60.0, Ly=60.0, nx=256, ny=256)
    X, Y = g.mesh
    V = absorbing_boundary_2d(X, Y, width=10.0, strength=2.0)
    psi = gaussian_packet_2d(X, Y, 0.0, 0.0, 1.5, 3.0, 0.0)
    psi = SplitStep2D(g, V, dt=0.01).evolve(psi, 1500)  # t = 15, travels 45 > 30
    assert norm_2d(psi, g.dx, g.dy) < 1e-3


def test_imaginary_time_matches_eigensolver():
    g = Grid1D(L=24.0, n=480)
    V = harmonic(g.x)
    E, psi = imaginary_time_states_1d(g, V, n_states=3, dtau=0.01, n_steps=6000)
    E_ref, vecs = eigenstates_1d(g, V, n_states=3)
    assert E == pytest.approx(E_ref, abs=2e-3)
    for j in range(3):
        overlap = abs(np.sum(np.conj(psi[:, j]) * vecs[:, j]) * g.dx)
        assert overlap == pytest.approx(1.0, abs=1e-3)


@pytest.mark.parametrize("n_steps", [1, 50, 75])
def test_imaginary_time_energy_belongs_to_returned_state(n_steps):
    # Stopping at the step limit, between convergence checks, must not return an old energy.
    g = Grid1D(L=24.0, n=480)
    V = harmonic(g.x)
    E, psi = imaginary_time_states_1d(g, V, n_states=1, dtau=0.05, n_steps=n_steps, tol=0)
    assert E[0] == pytest.approx(energy_1d(psi[:, 0], g, V), rel=1e-12)


def test_imaginary_time_energy_error_is_fourth_order():
    # States are off by O(dtau^2); the energy is stationary at an eigenstate, so it is off by O(dtau^4).
    g = Grid1D(L=24.0, n=480)
    V = harmonic(g.x)
    errs = []
    for dtau in (0.2, 0.1, 0.05):
        E, _ = imaginary_time_states_1d(g, V, n_states=3, dtau=dtau, n_steps=int(round(60 / dtau)), tol=0)
        errs.append(np.abs(E - (np.arange(3) + 0.5)))
    assert errs[0] / errs[1] == pytest.approx(16.0, rel=0.1)
    assert errs[1] / errs[2] == pytest.approx(16.0, rel=0.1)


def test_imaginary_time_double_well_has_tunnel_split_doublet():
    g = Grid1D(L=16.0, n=640)
    V = double_well(g.x, a=2.0, b=2.0)
    E, _ = imaginary_time_states_1d(g, V, n_states=3, dtau=0.005, n_steps=20000)
    gap01, gap12 = E[1] - E[0], E[2] - E[1]
    assert 0 < gap01 < 0.1 * gap12


def test_driven_oscillator_follows_ehrenfest():
    # <x>'' = -<x> + F cos(Omega t) is exact for a harmonic trap.
    # Starting at rest at the origin: <x>(t) = F/(1-Omega^2) (cos(Omega t) - cos t).
    F, Om, t_total, dt = 0.2, 0.6, 12.0, 0.005
    g = Grid1D(L=40.0, n=800)
    psi = gaussian_packet_1d(g.x, 0.0, np.sqrt(0.5), 0.0)
    solver = DrivenSplitStep1D(
        g, lambda x, t: driven_harmonic(x, t, force=F, drive_freq=Om), dt
    )
    psi = solver.evolve(psi, int(round(t_total / dt)))
    exact = F / (1 - Om**2) * (np.cos(Om * t_total) - np.cos(t_total))
    assert expect_x(psi, g) == pytest.approx(exact, abs=2e-3)


def test_split_step_energy_conserved_in_static_potential():
    g = Grid1D(L=40.0, n=800)
    V = harmonic(g.x)
    psi = gaussian_packet_1d(g.x, 2.0, 1.0, 0.5)
    E0 = energy_1d(psi, g, V)
    psi = SplitStep1D(g, V, dt=0.005).evolve(psi, 2000)
    assert energy_1d(psi, g, V) == pytest.approx(E0, rel=1e-4)


def test_momentum_expectation_and_ehrenfest_in_free_space():
    g = Grid1D(L=80.0, n=1600)
    psi = gaussian_packet_1d(g.x, 0.0, 2.0, 1.7)
    psi = SplitStep1D(g, free(g.x), dt=0.01).evolve(psi, 500)
    assert expect_p(psi, g) == pytest.approx(1.7, abs=1e-6)


@pytest.mark.parametrize("solver_cls", [SplitStep1D, CrankNicolson1D])
def test_second_order_in_time(solver_cls):
    # Self-convergence: halving dt should cut the error by ~4.
    g = Grid1D(L=30.0, n=600)
    V = harmonic(g.x) + 0.3 * np.exp(-((g.x - 1) ** 2))  # not exactly solvable
    psi0 = gaussian_packet_1d(g.x, 2.0, 1.0, 0.5)
    T = 2.0

    def run(dt):
        return solver_cls(g, V, dt).evolve(psi0.copy(), int(round(T / dt)))

    ref = run(T / 5120)
    errs = [np.linalg.norm(run(T / n) - ref) for n in (80, 160, 320)]
    assert errs[0] / errs[1] == pytest.approx(4.0, rel=0.15)
    assert errs[1] / errs[2] == pytest.approx(4.0, rel=0.15)


def test_product_state_has_zero_entanglement():
    g = Grid2D(Lx=20.0, Ly=20.0, nx=128, ny=128)
    X, Y = g.mesh
    psi = gaussian_packet_2d(X, Y, 0.0, 0.0, 1.0, 1.0, 0.0)
    assert von_neumann_entropy_2d_partition(psi, g) == pytest.approx(0.0, abs=1e-10)
