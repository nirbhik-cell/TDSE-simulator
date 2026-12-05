# TDSE-simulator

[![tests](https://github.com/nirbhik-cell/TDSE-simulator/actions/workflows/ci.yml/badge.svg)](https://github.com/nirbhik-cell/TDSE-simulator/actions)

**Quantum mechanics of a single particle, integrated in time and checked against the exact answer.**

$$i\,\frac{\partial\psi}{\partial t}=\hat H\psi,\qquad \hat H=-\tfrac12\nabla^2+V(\mathbf r,t),\qquad \hbar=m=1.$$

| Tunneling through a barrier | Double slit (2D) |
|---|---|
| <picture><source media="(prefers-color-scheme: dark)" srcset="figures/tunneling-dark.gif"><img src="figures/tunneling.gif" alt="Wavepacket tunneling through a barrier"></picture> | <picture><source media="(prefers-color-scheme: dark)" srcset="figures/double_slit-dark.gif"><img src="figures/double_slit.gif" alt="Wavepacket passing through two slits"></picture> |

This repository solves the time-dependent Schrödinger equation on a grid and uses it to reproduce the standard results of a first quantum mechanics course: tunneling, interference, quantized levels, coherent states, resonance and revivals. Each one is compared with its analytic solution. Derivations are in [docs/theory.md](docs/theory.md), and the same text is on the [project page](https://nirbhik-cell.github.io/TDSE-simulator/).

## The physical picture

### Wavefunction and probability

The state of the particle is a complex function $\psi(\mathbf r,t)$. Its modulus squared is the probability density, so $\int|\psi|^2d\mathbf r=1$ at all times. The phase carries the dynamics: a plane wave $e^{i(kx-\omega t)}$ has momentum $k$ and energy $\omega=k^2/2$.

### Momentum space and packets

The Fourier transform $\phi(k)$ gives the momentum distribution $|\phi(k)|^2$. A Gaussian packet of position width $\sigma$ has momentum width $\sigma_k=1/2\sigma$, the smallest product $\sigma\sigma_k=\tfrac12$ that the uncertainty principle allows. Its centre moves at the group velocity $v=k_0$.

### Dispersion

Because $\omega=k^2/2$ is not linear in $k$, the components of a packet travel at different speeds and a free packet spreads:
$$\sigma(t)=\sigma_0\sqrt{1+(t/2\sigma_0^2)^2}.$$
The time scale is $2\sigma_0^2$. Any broadening of a packet in the simulations below comes from this.

### Unitarity

The exact evolution is $\psi(t+\Delta t)=e^{-i\hat H\Delta t}\psi(t)$. For Hermitian $\hat H$ this operator is unitary: it rotates $\psi$ without changing its length, which is the conservation of probability. A numerical step should have the same property. The time steps used here are unitary to rounding error, and a test checks that the norm stays 1 to $10^{-10}$.

### Stationary states

If $\hat H\phi_n=E_n\phi_n$ then $\psi=\phi_ne^{-iE_nt}$ only acquires a phase, and $|\psi|^2$ does not change. Confinement makes the allowed $E_n$ discrete. A general state is a sum $\sum_nc_n\phi_ne^{-iE_nt}$, and the interference between the terms is the whole time dependence.

## Tunneling, and what happens above the barrier

A Gaussian packet with $E=k_0^2/2=0.98$ hits a barrier of height $V_0=2$ and width $a=1$. Classically the particle lacks the energy to pass. Inside the barrier the wavefunction does not oscillate but decays, $\psi\sim e^{-\kappa x}$ with $\kappa=\sqrt{2(V_0-E)}$, and if the barrier is thin some amplitude is left on the far side. Matching $\psi$ and $\psi'$ at both edges gives
$$T=\Big[1+\frac{V_0^2\sinh^2\kappa a}{4E(V_0-E)}\Big]^{-1}\;\approx\;\frac{16E(V_0-E)}{V_0^2}\,e^{-2\kappa a}\quad(\kappa a\gg1).$$
The exponential makes $T$ very sensitive to the width: a 5% error in $a$ changes $T$ by about 15%. This matters for the grid too, because a barrier edge that lands on a grid point changes the effective width (see the note under "Run it").

The simulated transmitted probability is 0.209, against $T(k_0)=0.2055$ from the formula. The 2% difference is expected. The packet contains momenta spread over $\sigma_k=1/2\sigma$ and $T(k)$ rises steeply with $k$, so the prediction to compare with is $T$ averaged over $|\phi(k)|^2$. With that average the simulation agrees to within 1%.

A packet with a broad momentum distribution gives the whole transmission spectrum in one run. Scattering is linear, so each plane-wave component is transmitted independently and the transmitted part of the packet has momentum density $T(k)|\phi_0(k)|^2$. Dividing by the incident density gives $T(E)$. Below $V_0$ the transmission falls off exponentially. Above $V_0$ the particle has enough energy to pass, but the potential steps still reflect part of the wave, so $T<1$ and it oscillates, reaching 1 whenever $qa=n\pi$ with $q=\sqrt{2(E-V_0)}$. At those energies the waves reflected from the two edges cancel, as in a Fabry–Pérot cavity or an anti-reflection coating.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/transmission_spectrum-dark.png"><img src="figures/transmission_spectrum.png" alt="Transmission spectrum of a square barrier from one wavepacket, against the exact curve"></picture>

The points come from one packet and the line is the exact $T(E)$. They differ by less than 0.007.

## Interference

A packet with $k_0=4$ has de Broglie wavelength $\lambda=2\pi/k_0=1.57$. It meets a wall with two slits of width 0.8, separated by $d=3$. Each slit acts as a source, and the density has a maximum where the two waves arrive in phase, $d\sin\theta_m=m\lambda$. The width of a single slit adds an envelope with zeros at $a\sin\theta=m\lambda$. A single particle does not show the fringes, which live in $|\psi|^2$ and build up over many arrivals. They arise because the amplitudes from the two slits add, not the probabilities.

On the screen at $x=12$ the first side maximum is at $y=\pm6.8$. The small-angle (Fraunhofer) formula $\lambda L/d$ gives 6.3 and the exact angle gives 7.4. Neither formula should be exact here. The Fresnel number $d^2/\lambda L\approx0.5$ puts the screen in the near field, the packet is only about as wide as the slit spacing, and it is finite in time. The simulation falls between the two. The wall is finite ($V_0=300$), but tunneling through it is about $10^{-13}$, so it acts as a hard wall.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/double_slit_screen-dark.png"><img src="figures/double_slit_screen.png" alt="Probability density along the screen at x = 12"></picture>

The density along the screen at $x=12$ once the packet has arrived.

## Quantization

Confining a wave forces standing-wave solutions. In an infinite well of width $W$ the wavefunction vanishes at the walls, so $\psi_n=\sqrt{2/W}\sin(n\pi x/W)$ and $E_n=n^2\pi^2/2W^2$. The energy grows as $n^2$ and falls as the well widens, and state $n$ has $n-1$ nodes. A grid with hard walls is itself an infinite well. The finite-difference Hamiltonian has the exact spectrum $E_m=(1-\cos\frac{m\pi}{N+1})/\Delta x^2$, so a test can check the solver against it to $10^{-12}$.

When the walls are finite the wavefunction leaks into the forbidden region and the levels drop, as if the well were slightly wider. The bound states of a finite well solve $k\tan(ka/2)=\kappa$ (even) and $-k\cot(ka/2)=\kappa$ (odd). For $V_0=5$, $a=4$ there are five. The number of bound states grows with $\sqrt{V_0}\,a$, and in one dimension there is always at least one.

The other systems have exact answers too. A delta well $V=-g\delta(x)$ has a single bound state, $E=-g^2/2$, with a cusp at the origin. The Morse oscillator, a model of a diatomic bond, is harmonic near its minimum but has levels $E_n=\omega_0(n+\frac12)-\omega_0^2(n+\frac12)^2/4D$ that crowd together toward the dissociation energy $D$, so only finitely many are bound. A particle bouncing on a floor under a uniform force has levels at the zeros of the Airy function, $E_n=|a_n|(F^2/2)^{1/3}$, and such states have been seen for ultracold neutrons above a mirror. In a double well the lowest two states are the symmetric and antisymmetric combinations of one state in each well. Their splitting is the tunnel splitting, and it shrinks exponentially as the barrier between the wells grows.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/textbook_systems-dark.png"><img src="figures/textbook_systems.png" alt="Levels and wavefunctions of five systems, and the infinite-well quantum carpet"></picture>

Numerical levels and wavefunctions, with the exact energies marked in red.

### Revivals

The bottom right panel is the infinite-well quantum carpet, $|\psi(x,t)|^2$ over one revival time. The energies $E_n\propto n^2$ are all multiples of one number, so the phases $e^{-iE_nt}$ come back into step together at $T_{rev}=4W^2/\pi$ and the packet reassembles exactly. Between revivals, interference among the terms draws the pattern of the carpet. The revival is a hard test of the time evolution: an error in the phase of the high-$n$ components destroys it.

## Coherent states and resonance

Ehrenfest's theorem gives $\frac{d}{dt}\langle x\rangle=\langle p\rangle$ and $\frac{d}{dt}\langle p\rangle=-\langle V'(x)\rangle$. In a harmonic trap $V'$ is linear, so $\langle V'\rangle=V'(\langle x\rangle)$ and the mean position follows the classical equation of motion for any state. A displaced ground state, the coherent state, has the ground-state width, so the spreading from dispersion is cancelled at every instant by the confinement. The Gaussian oscillates as $x_0\cos t$ without changing shape. It is the closest a quantum state comes to a classical particle.

Driving the trap with a force $F\cos\Omega t$ gives, by the same theorem, $\ddot{\langle x\rangle}+\langle x\rangle=F\cos\Omega t$ with solution
$$\langle x\rangle=\frac{F}{1-\Omega^2}(\cos\Omega t-\cos t).$$
As $\Omega\to1$ this tends to $\tfrac12Ft\sin t$. At resonance the amplitude grows linearly in time, so the energy taken from the drive grows as $t^2$. The solver reproduces both cases.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/coherent_state-dark.gif"><img src="figures/coherent_state.gif" alt="A coherent state oscillating in a harmonic trap"></picture>

A coherent state in a harmonic trap: the Gaussian slides back and forth without changing width.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/driven_oscillator-dark.png"><img src="figures/driven_oscillator.png" alt="Driven oscillator off and on resonance, against the exact solution"></picture>

## Scattering and absorption

A periodic box is awkward for scattering, because what leaves one side comes back in at the other. The fix is a complex potential $V\to V-iW(x)$ with $W\ge0$. The Hamiltonian is then not Hermitian and
$$\frac{d}{dt}\int|\psi|^2\,d\mathbf r=-2\int W|\psi|^2\,d\mathbf r\le0,$$
so probability can only be removed, and only where $W\neq0$. Nuclear physics uses the same device in the optical model, where absorption stands for flux lost to channels that are not modeled. A quadratic ramp at the box edges absorbs an outgoing wave of wavenumber $k$ down to about $\exp(-2\eta w/3k)$, where $\eta$ is the strength and $w$ the width of the ramp. The ramp has to vary slowly compared with the wavelength, or it reflects like any abrupt change of medium. Without it the packet wraps around the box and interferes with itself.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/absorbing_boundary-dark.png"><img src="figures/absorbing_boundary.png" alt="A packet leaving a periodic box with and without an absorbing boundary"></picture>

## How the numerics work

| Method | Idea | Boundaries | Order | Cost per step |
|---|---|---|---|---|
| Crank–Nicolson | $(1+\tfrac{i\Delta t}{2}\hat H)\psi'=(1-\tfrac{i\Delta t}{2}\hat H)\psi$, a unitary approximation to the exponential | hard walls | 2 in $\Delta t$ and $\Delta x$ | $O(N)$, one tridiagonal factorization reused |
| Split-step Fourier | alternate $e^{-iV\Delta t/2}$ in position space and $e^{-ik^2\Delta t/2}$ in momentum space | periodic | 2 in $\Delta t$, spectral in $x$ | $O(N\log N)$ |
| Imaginary time | $e^{-\hat H\tau}$ damps each state by $e^{-E_n\tau}$ and keeps the lowest | periodic | $\Delta\tau^4$ in $E$, $\Delta\tau^2$ in $\psi$ | $O(N\log N)$ |
| Tridiagonal eigensolver | diagonalize the finite-difference $\hat H$ | hard walls | 2 in $\Delta x$ | $O(N)$ per level |

Crank–Nicolson uses the Cayley form of the exponential, which is exactly unitary for Hermitian $\hat H$, so probability is conserved for any time step and the scheme is stable without conditions. Its phase error per step is $(E\Delta t)^3/12$. That grows as $E^3$, so the high-energy components limit the accuracy.

In split-step the potential and the kinetic energy do not commute, so $e^{-i(T+V)\Delta t}\neq e^{-iT\Delta t}e^{-iV\Delta t}$. Half a potential step, a full kinetic step and another half potential step cancel the leading commutator and leave an error of order $\Delta t^2$. This is the leapfrog idea from classical mechanics: the potential gives a phase kick in position space and the kinetic energy a drift in momentum space. Every factor is a pure phase, so the step is unitary too.

Writing $t\to-i\tau$ turns the phases $e^{-iE_nt}$ into decays $e^{-E_n\tau}$. Any starting state relaxes onto the ground state, like cooling to zero temperature, and excited states follow by projecting out the ones already found. The result is the same set of levels as the eigensolver gives, reached independently, so each method checks the other. It also extends to 2D and to nonlinear problems.

## What is checked

35 tests, about 15 s. Each compares the code with an analytic result or a convergence rate.

| Physics | Exact result | Tolerance |
|---|---|---|
| Unitarity | $\int\lvert\psi\rvert^2dx=1$ (Crank–Nicolson with a barrier) | $10^{-10}$ |
| Energy conservation | $\langle H\rangle$ constant under split-step in a static potential | $10^{-4}$ relative |
| Free spreading | $\sigma(t)=\sigma_0\sqrt{1+(t/2\sigma_0^2)^2}$ | 0.1% |
| Free motion | $\langle x\rangle=x_0+k_0t$, $\langle p\rangle=k_0$ | $10^{-3}$, $10^{-6}$ |
| Harmonic spectrum | $E_n=n+\tfrac12$ for $n=0\ldots5$; error falls $4\times$ when $\Delta x$ halves | $5\times10^{-4}$ |
| Stationary state | the ground state only picks up a phase | overlap $1-10^{-6}$ |
| Coherent state | $\langle x\rangle=x_0\cos t$ | $2\times10^{-3}$ |
| Driven oscillator | $\frac{F}{1-\Omega^2}(\cos\Omega t-\cos t)$ | $2\times10^{-3}$ |
| Tunneling | analytic $T(k)$ averaged over the packet's momentum distribution | 1% |
| Transmission spectrum | $T(E)$ from one broad packet, including the resonances | 0.015 |
| Potential step | reflection $\big(\frac{k-q}{k+q}\big)^2$ averaged over the packet; norm conserved | 3% |
| Infinite well | exact discrete spectrum; sine eigenfunctions; full revival at $4W^2/\pi$ | $10^{-12}$; $10^{-9}$; 1% |
| Finite well | the five roots of $k\tan(ka/2)=\kappa$ and $-k\cot(ka/2)=\kappa$ | $10^{-3}$ |
| Delta well | $E=-g^2/2$ | $10^{-3}$ |
| Morse | $\omega_0(n+\frac12)-\omega_0^2(n+\frac12)^2/4D$, lowest six levels | $5\times10^{-4}$ |
| Bouncing ball | $\lvert a_n\rvert(F^2/2)^{1/3}$, zeros of Ai | $10^{-3}$ |
| Imaginary time | lowest three harmonic levels and states agree with the eigensolver; the double-well doublet is split far below the next gap | $2\times10^{-3}$ |
| Imaginary-time order | energy error falls $16\times$ when $\Delta\tau$ halves, lowest three harmonic levels | 10% |
| Absorption | norm left after the packet exits; the same run without the absorber keeps norm 1 | $10^{-3}$ (1D split-step and Crank–Nicolson, 2D split-step) |
| Cross-check | Crank–Nicolson and split-step agree on a barrier problem | 0.02 in density |
| Time order | error falls $4\times$ when $\Delta t$ halves, for both evolvers | 15% |
| Entanglement | the Schmidt entropy of a product state is 0 | $10^{-10}$ |

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/convergence-dark.png"><img src="figures/convergence.png" alt="Convergence of the eigensolver, both evolvers and imaginary-time relaxation"></picture>

From left to right: eigenvalue error against $\Delta x$, evolver error against $\Delta t$ for both methods, and imaginary-time relaxation to the ground state. The reference for each line is derived in [docs/theory.md](docs/theory.md), and the tests are in [tests/](tests/).

## Scales and units

Everything is in $\hbar=m=1$. For a length unit $L_0$ the energy unit is $\hbar^2/mL_0^2$ and the time unit is $mL_0^2/\hbar$. For an electron and $L_0=1$ nm these are 0.0762 eV and 8.64 fs, so the tunneling animation above, which runs for 72 time units, covers 0.62 ps. A harmonic trap with $\omega=1$ has level spacing equal to one energy unit.

Two conditions decide whether a run can be trusted. The grid has to resolve the shortest wavelength present, $k_{max}\Delta x\lesssim\pi$, and in practice well below that for the finite-difference solvers, whose dispersion error goes as $k^4\Delta x^2$. The time step has to resolve the fastest phase, $\Delta t\,E_{max}\ll1$. For these schemes the time step is limited by accuracy, not by stability.

## Limitations

- Crank–Nicolson has hard walls and the split-step solvers are periodic, so long scattering runs need a large box or the absorber. The absorber is a fixed quadratic ramp, so check how much norm is left.
- Split-step loses its spectral accuracy at discontinuities such as the edges of a barrier, where the Fourier representation rings.
- The code handles one particle, with no interactions, no spin and no magnetic field.
- The double-slit screen is in the near field, so the Fraunhofer fringe spacing is only right to about 10%.

## Run it

```bash
git clone https://github.com/nirbhik-cell/TDSE-simulator
cd TDSE-simulator
pip install -e ".[dev]"
pytest
```

This needs Python 3.10 or newer. A minimal run, the tunneling example from above:

```python
from tdse import Grid1D, CrankNicolson1D
from tdse import gaussian_packet_1d, square_barrier, norm_1d

g = Grid1D(L=200.0, n=4000)                                   # box [-100, 100)
V = square_barrier(g.x, V0=2.0, width=1.0, center=0.5 * g.dx)
psi = gaussian_packet_1d(g.x, x0=-30.0, sigma=4.0, k0=1.4)    # E = 0.98 < V0

psi = CrankNicolson1D(g, V, dt=0.02).evolve(psi, n_steps=3000)
print(norm_1d(psi, g.dx))                                     # 1.0
```

Put the barrier edges halfway between grid points, as above. On grid points the strict inequality drops two points, the effective width is 0.95 instead of 1.0, and since $T\sim e^{-2\kappa a}$ that alone moved the result by about 15% before it was fixed.

The scripts in `examples/` write the figures to `figures/`, once for each of the light and dark themes (`FIG_THEME=dark` selects the dark one).

| Script | Figure | Time |
|---|---|---|
| `tunneling.py` | the tunneling animation | 8 s |
| `harmonic_and_wells.py` | the eigenstates figure and the coherent-state animation | 9 s |
| `double_slit.py` | the double-slit animation and the screen profile | about 90 s |
| `transmission_spectrum.py` | $T(E)$ from one packet | 5 s |
| `textbook_systems.py` | the five systems and the quantum carpet | 2 s |
| `absorbing_boundary.py` | periodic box against absorber | 2 s |
| `driven_oscillator.py` | resonance against the exact solution | 2 s |
| `convergence.py` | the three convergence plots | 3 s |

The package provides grids (`Grid1D`, `Grid2D`), Gaussian packets, the potentials (harmonic, barrier, finite well, step, delta, Morse, linear, double well, double slit, driven, absorbing), the evolvers (`CrankNicolson1D`, `SplitStep1D`, `SplitStep2D`, `DrivenSplitStep1D`), the eigenstate routines (`eigenstates_1d`, `imaginary_time_states_1d`), observables such as $\langle x\rangle$, $\langle p\rangle$, $\langle H\rangle$ and the momentum distribution, and `tdse.analytic` with every exact result used in the tests.

```
tdse/         grids, states, potentials, solvers, eigen, observables, analytic
tests/        physics tests
examples/     scripts that make the figures
docs/         theory.md, and the script that builds the project page
figures/      generated GIFs and plots
```

## Where this can go

None of this is implemented. Each item is a physical question the existing code is close to answering, with a rough idea of how it would be done.

| Direction | Physics | Rough approach |
|---|---|---|
| Two-dimensional eigenstates | Quantum dots, a particle in a ring or a stadium billiard. The stadium is the standard example of quantum chaos, with scarred eigenstates | Imaginary time in 2D with `fft2`, projecting out lower states as in 1D. Check against the 2D box and oscillator |
| Gross–Pitaevskii equation | A Bose–Einstein condensate, $i\partial_t\psi=[-\tfrac12\nabla^2+V+g\lvert\psi\rvert^2]\psi$, with solitons, vortices and the Thomas–Fermi limit | The nonlinear step $e^{-ig\lvert\psi\rvert^2\Delta t}$ is diagonal in position space, so it slots into split-step unchanged. Check against the bright soliton, which keeps its shape |
| Fourth-order splitting | Longer steps at the same accuracy, with error $O(\Delta t^4)$ | Compose three Strang steps with Yoshida's coefficients and reuse the order tests |
| Periodic lattices | Kronig–Penney bands and gaps. A constant force then gives Bloch oscillations at frequency $Fa$ | `DrivenSplitStep1D` already handles $V(x)-Fx$. Compare band edges with the transfer-matrix result |
| Disorder | Anderson localization: in 1D every state localizes for any disorder, and the localization length shrinks as the disorder grows | Random $V(x)$ over many realizations, then measure the exponential tail or the spreading of a packet |
| Two-level systems and spin | Rabi oscillations, Landau–Zener transitions, the Bloch sphere | A two-component $\psi$ with a matrix potential. Closed-form Rabi and Landau–Zener results to test against |
| Magnetic field | Landau levels $E=(n+\tfrac12)\omega_c$ and the Aharonov–Bohm effect for a ring | The term $(\hat p-A)^2$ is not diagonal in $k$ for a general gauge, so this needs a different splitting or Peierls phases on a lattice |
| Two interacting particles | $\psi(x_1,x_2)$ on a 2D grid: exchange symmetry for bosons and fermions, and entanglement growth from an interaction. `von_neumann_entropy_2d_partition` already measures the entanglement | The two-body wavefunction is a 2D array, so `SplitStep2D` evolves it. Check against a known two-body bound state |
| Open systems | Decoherence and dissipation beyond a complex potential | Lindblad dynamics for the density matrix, which costs far more than evolving $\psi$ |
| A circuit-level simulator | Gates, Grover's algorithm and the quantum Fourier transform. The QFT is the same transform as the $\mathcal F$ in split-step | A separate state-vector module, outside the TDSE solvers |

## License

MIT, see [LICENSE](LICENSE).
