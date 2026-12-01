"""qsim: small, tested solvers for the time-dependent Schrodinger equation.

Units: hbar = m = 1 throughout.
"""

from . import analytic
from .grids import Grid1D, Grid2D
from .states import gaussian_packet_1d, gaussian_packet_2d, norm_1d, norm_2d
from .potentials import (
    free,
    harmonic,
    square_barrier,
    double_well,
    double_slit_wall,
    absorbing_boundary,
    absorbing_boundary_2d,
    driven_harmonic,
    finite_well,
    step_potential,
    delta_well,
    morse,
    linear_potential,
)
from .solvers import (
    CrankNicolson1D,
    SplitStep1D,
    SplitStep2D,
    DrivenSplitStep1D,
    imaginary_time_states_1d,
)
from .observables import (
    expect_x,
    expect_p,
    energy_1d,
    energy_2d,
    momentum_distribution,
    probability_in_region,
    von_neumann_entropy_2d_partition,
)
from .eigen import eigenstates_1d

__all__ = [
    "analytic",
    "Grid1D",
    "Grid2D",
    "gaussian_packet_1d",
    "gaussian_packet_2d",
    "norm_1d",
    "norm_2d",
    "free",
    "harmonic",
    "square_barrier",
    "double_well",
    "double_slit_wall",
    "absorbing_boundary",
    "absorbing_boundary_2d",
    "driven_harmonic",
    "finite_well",
    "step_potential",
    "delta_well",
    "morse",
    "linear_potential",
    "CrankNicolson1D",
    "SplitStep1D",
    "SplitStep2D",
    "DrivenSplitStep1D",
    "imaginary_time_states_1d",
    "expect_x",
    "expect_p",
    "energy_1d",
    "energy_2d",
    "momentum_distribution",
    "probability_in_region",
    "von_neumann_entropy_2d_partition",
    "eigenstates_1d",
]
