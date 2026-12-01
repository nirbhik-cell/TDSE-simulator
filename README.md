# TDSE-simulator

[![tests](https://github.com/nirbhik-cell/TDSE-simulator/actions/workflows/ci.yml/badge.svg)](https://github.com/nirbhik-cell/TDSE-simulator/actions)

**Quantum mechanics of a single particle, integrated in time and checked against the exact answer.**

$$i\,\frac{\partial\psi}{\partial t}=\hat H\psi,\qquad \hat H=-\tfrac12\nabla^2+V(\mathbf r,t),\qquad \hbar=m=1.$$

| Tunneling through a barrier | Double slit (2D) |
|---|---|
| ![tunneling](figures/tunneling.gif) | ![double slit](figures/double_slit.gif) |

This repository solves the time-dependent Schrödinger equation (TDSE) on a grid and uses it to reproduce the standard results of an introductory quantum mechanics course: tunneling, interference, quantized levels, coherent states, resonance and revivals. Every one of them is compared with its analytic solution, so the plots are evidence and not just pictures. The derivations are in [docs/theory.md](docs/theory.md), and the same text is on the [project page](https://nirbhik-cell.github.io/TDSE-simulator/).

## The physical picture

**The wavefunction.** The state of the particle is a complex function $\psi(\mathbf r,t)$. Its modulus squared $|\psi|^2$ is the probability density, so the norm $\int|\psi|^2d\mathbf r=1$ must stay 1 for all time. The phase of $\psi$ carries the dynamics: a plane wave $e^{i(kx-\omega t)}$ has momentum $k$ and energy $\omega=k^2/2$.

**Momentum space.** The Fourier transform $\phi(k)$ gives the momentum distribution $|\phi(k)|^2$. A Gaussian packet of position width $\sigma$ has momentum width $\sigma_k=1/2\sigma$, so $\sigma\sigma_k=\tfrac12$, the minimum the uncertainty principle allows. The packet moves at the group velocity $v=k_0$.

**Dispersion.** Different $k$ travel at different speeds ($\omega=k^2/2$ is not linear in $k$), so a free packet spreads: $\sigma(t)=\sigma_0\sqrt{1+(t/2\sigma_0^2)^2}$. The characteristic time is $2\sigma_0^2$. Whenever a packet in these simulations broadens, this is the reason.

**Unitarity.** The exact evolution is $\psi(t+\Delta t)=e^{-i\hat H\Delta t}\psi(t)$. Because $\hat H$ is Hermitian this operator is unitary: it rotates $\psi$ in Hilbert space without changing its length. A numerical scheme should do the same. The ones used here are unitary to rounding error, and the test suite checks that the norm stays 1 to $10^{-10}$.

**Stationary states.** If $\hat H\phi_n=E_n\phi_n$, then $\psi=\phi_ne^{-iE_nt}$ only gets a phase and $|\psi|^2$ never changes. Confinement forces the allowed $E_n$ to be discrete, and a general state is a superposition $\sum c_n\phi_ne^{-iE_nt}$ whose interference between the terms is all the time dependence there is.

## Tunneling, and what happens above the barrier

A Gaussian packet with $E=k_0^2/2=0.98$ hits a barrier of height $V_0=2$ and width $a=1$. Classically the particle has less energy than the top of the barrier and cannot pass. In the wave picture, inside the barrier the solution is not oscillating but decaying, $\psi\sim e^{-\kappa x}$ with $\kappa=\sqrt{2(V_0-E)}$, and if the barrier is thin enough a nonzero amplitude is left on the far side. Matching $\psi$ and $\psi'$ at both edges gives
$$T=\Big[1+\frac{V_0^2\sinh^2\kappa a}{4E(V_0-E)}\Big]^{-1}\;\approx\;\frac{16E(V_0-E)}{V_0^2}\,e^{-2\kappa a}\quad(\kappa a\gg1).$$
The factor $e^{-2\kappa a}$ makes the result extremely sensitive to the width: a 5% error in $a$ is about a 15% error in $T$. That is a numerical lesson as well as a physical one (see "Run it" for how the barrier edges have to be placed on the grid).

The simulated transmitted probability is 0.209, against $T(k_0)=0.2055$ from the formula. The 2% difference is physics and not error. A packet is a superposition of plane waves with spread $\sigma_k=1/2\sigma$, $T(k)$ rises steeply with $k$, and so the right prediction is $T$ averaged over $|\phi(k)|^2$. With that average the simulation agrees to within 1%.

A packet that is broad in momentum gives the whole transmission spectrum in a single run. Scattering is linear, so each plane-wave component is transmitted independently, and the transmitted part of the packet has momentum density $T(k)|\phi_0(k)|^2$. Dividing by the incident density gives $T(E)$. Below $V_0$ the transmission falls off exponentially. Above $V_0$ the particle is classically free to pass, but $T$ is still less than 1 because the potential steps reflect part of the wave, and $T$ oscillates. It reaches 1 whenever $qa=n\pi$, with $q=\sqrt{2(E-V_0)}$ the wavenumber inside, because then the two reflected waves cancel. This is the same mechanism as a Fabry–Pérot cavity or a thin film that is anti-reflective at certain wavelengths.

![transmission spectrum](figures/transmission_spectrum.png)

The points come from one packet, the line is the exact $T(E)$, and they differ by less than 0.007.

## Interference

A packet with $k_0=4$ has de Broglie wavelength $\lambda=2\pi/k_0=1.57$. It meets a wall with two slits of width $0.8$ separated by $d=3$. Each slit acts as a source of circular waves, and where the two arrive in phase the probability density has a maximum: $d\sin\theta_m=m\lambda$. The single-slit width $a$ puts an envelope on top, with zeros at $a\sin\theta=m\lambda$. The fringes are in $|\psi|^2$, so a single particle does not show them. They appear as the distribution of many arrivals, and it is the amplitude, not the probability, that adds.

On the screen at $x=12$ the first side maximum is at $y=\pm6.8$. The small-angle (Fraunhofer) formula $\lambda L/d$ gives 6.3 and the exact angle gives 7.4. Neither is expected to be exact: the Fresnel number $d^2/\lambda L\approx0.5$ means the screen is in the near field, where the far-field pattern has not yet formed, and the packet itself is only about as wide as the slit spacing and is finite in time. The simulation falls between the two. The wall is finite, $V_0=300$, but tunneling through it is about $10^{-13}$, so it behaves as a hard wall.

## Quantization

Confining a wave forces standing-wave solutions. In the infinite well of width $W$ the wavefunction has to vanish at the walls, so $\psi_n=\sqrt{2/W}\sin(n\pi x/W)$ and $E_n=n^2\pi^2/2W^2$: the energy grows as $n^2$ and shrinks as the box widens, and the $n$th state has $n-1$ nodes. With hard walls the solver is an infinite well. The finite-difference Hamiltonian has the exact spectrum $E_m=(1-\cos\frac{m\pi}{N+1})/\Delta x^2$, so a test can confirm the machinery to $10^{-12}$ before any physics is asked of it.

When the walls are finite the wavefunction leaks into the forbidden region and the levels move down, as if the box were a little wider. In a finite well the bound states solve $k\tan(ka/2)=\kappa$ (even) and $-k\cot(ka/2)=\kappa$ (odd), and for $V_0=5$, $a=4$ there are exactly five. The number of bound states grows with $\sqrt{V_0}\,a$, and in one dimension there is always at least one.

Other systems in the repository, each with an exact answer:

- **Delta well**, $V=-g\delta(x)$: one bound state, $E=-g^2/2$, with the cusp in the wavefunction that the delta function demands.
- **Morse oscillator**, a model for a diatomic bond. Near the bottom it is harmonic, but the levels $E_n=\omega_0(n+\frac12)-\omega_0^2(n+\frac12)^2/4D$ crowd together towards the dissociation energy $D$, and only finitely many are bound.
- **Bouncing ball**, a uniform force above a hard floor. The levels are at the zeros of the Airy function, $E_n=|a_n|(F^2/2)^{1/3}$. Quantum states of this kind have been observed for ultracold neutrons above a mirror.
- **Double well**: the lowest two states are the symmetric and antisymmetric combinations of a state in each well, and their splitting is the tunnel splitting. It shrinks exponentially with the barrier between the wells, and the code reproduces that doublet.

![textbook systems](figures/textbook_systems.png)

Numerical levels and wavefunctions, with the exact energies marked in red.

**Revivals.** The panel at the bottom right is the infinite-well quantum carpet, $|\psi(x,t)|^2$ over one revival time. The energies are $E_n=n^2\cdot\pi^2/2W^2$, all multiples of the same number, so the phases $e^{-iE_nt}$ come back into step together at $T_{rev}=4W^2/\pi$, and the packet reconstructs exactly. In between, the interference of the terms draws the carpet pattern. The test uses this as a hard check of the time evolution, because any error in the phase of a high-$n$ component destroys the revival.

## Coherent states and resonance

Ehrenfest's theorem says $\frac{d}{dt}\langle x\rangle=\langle p\rangle$ and $\frac{d}{dt}\langle p\rangle=-\langle V'(x)\rangle$. For a harmonic trap $V'$ is linear, so $\langle V'\rangle=V'(\langle x\rangle)$ and the mean position obeys the classical equation of motion exactly, for any state. A displaced ground state, the coherent state, is special in a second way: its width is exactly the ground-state width, so the spreading from dispersion is cancelled at every instant by the confinement, and the Gaussian oscillates as $x_0\cos t$ without changing shape. It is the most classical state that quantum mechanics allows.

Drive the trap with a force $F\cos\Omega t$ and the same theorem gives a driven classical oscillator, $\ddot{\langle x\rangle}+\langle x\rangle=F\cos\Omega t$, with solution
$$\langle x\rangle=\frac{F}{1-\Omega^2}(\cos\Omega t-\cos t).$$
When $\Omega\to1$ this diverges and the limit is $\tfrac12Ft\sin t$: at resonance the amplitude grows linearly in time, so the energy taken from the drive grows as $t^2$. The solver reproduces both cases.

![driven oscillator](figures/driven_oscillator.png)

## Scattering and absorption

A periodic box is awkward for scattering, since what leaves one side comes back in at the other. The fix is a complex potential $V\to V-iW(x)$ with $W\ge0$. The Hamiltonian is then not Hermitian, and
$$\frac{d}{dt}\int|\psi|^2\,d\mathbf r=-2\int W|\psi|^2\,d\mathbf r\le0,$$
so probability can only be removed, and only where $W\neq0$. This is the same device as the optical model in nuclear physics, where absorption represents flux lost to channels that are not modeled. A quadratic ramp at the box edges absorbs an outgoing wave of wavenumber $k$ down to about $\exp(-2\eta w/3k)$, with $\eta$ the ramp strength and $w$ its width. The ramp has to be smooth on the scale of the wavelength, otherwise it reflects like any abrupt change in the medium. Without the absorber the packet wraps around the box and interferes with itself.

![absorbing boundary](figures/absorbing_boundary.png)

## How the numerics work

| Method | Idea | Boundaries | Order | Cost per step |
|---|---|---|---|---|
| Crank–Nicolson | $(1+\tfrac{i\Delta t}{2}\hat H)\psi'=(1-\tfrac{i\Delta t}{2}\hat H)\psi$, a unitary approximation to the exponential | hard walls | 2 in $\Delta t$ and $\Delta x$ | $O(N)$ (one tridiagonal factorization, reused) |
| Split-step Fourier | alternate $e^{-iV\Delta t/2}$ in position space and $e^{-ik^2\Delta t/2}$ in momentum space | periodic | 2 in $\Delta t$, spectral in $x$ | $O(N\log N)$ |
| Imaginary time | $e^{-\hat H\tau}$ damps every state by $e^{-E_n\tau}$ and keeps the lowest | periodic | $\Delta\tau^2$ in $E$ | $O(N\log N)$ |
| Tridiagonal eigensolver | diagonalize the finite-difference $\hat H$ | hard walls | 2 in $\Delta x$ | $O(N)$ per level |

**Crank–Nicolson.** The Cayley form of the exponential is exactly unitary for Hermitian $\hat H$, so probability is conserved for any time step, and the scheme is stable without conditions. Its phase error per step is $(E\Delta t)^3/12$, which grows as $E^3$ and is why high-energy components limit the accuracy.

**Split-step.** The potential and the kinetic energy do not commute, so $e^{-i(T+V)\Delta t}\neq e^{-iT\Delta t}e^{-iV\Delta t}$. Applying half a potential step, a full kinetic step and half a potential step cancels the leading commutator, and the error is $O(\Delta t^2)$. It is the same idea as the leapfrog integrator in classical mechanics, with the potential giving a phase kick in position space and the kinetic energy a drift in momentum space. Its phases are pure phases, so it is unitary too.

**Imaginary time.** Writing $t\to-i\tau$ turns the phases $e^{-iE_nt}$ into decays $e^{-E_n\tau}$, so any initial state relaxes onto the ground state, like cooling to zero temperature. Excited states are found by projecting out the ones already found. It gives the same levels as the eigensolver by an independent route, which makes each a check on the other, and it extends to 2D and to nonlinear problems.

## What is checked

31 tests, about 15 s. Each compares the code with an analytic result or with a convergence rate.

| Physics | Exact result | Tolerance |
|---|---|---|
| Unitarity | $\int\lvert\psi\rvert^2dx=1$ (Crank–Nicolson with a barrier) | $10^{-10}$ |
| Energy conservation | $\langle H\rangle$ constant under split-step in a static potential | $10^{-4}$ relative |
| Free spreading | $\sigma(t)=\sigma_0\sqrt{1+(t/2\sigma_0^2)^2}$ | 0.1% |
| Free motion | $\langle x\rangle=x_0+k_0t$, $\langle p\rangle=k_0$ | $10^{-3}$, $10^{-6}$ |
| Harmonic spectrum | $E_n=n+\tfrac12$, $n=0\ldots5$; error falls $4\times$ when $\Delta x$ halves | $5\times10^{-4}$ |
| Stationary state | the ground state only picks up a phase | overlap $1-10^{-6}$ |
| Coherent state | $\langle x\rangle=x_0\cos t$ | $2\times10^{-3}$ |
| Driven oscillator | $\frac{F}{1-\Omega^2}(\cos\Omega t-\cos t)$ | $2\times10^{-3}$ |
| Tunneling | analytic $T(k)$ averaged over the packet's momentum distribution | 1% |
| Transmission spectrum | $T(E)$ from one broad packet, including the resonances | 0.015 |
| Potential step | reflection $\big(\frac{k-q}{k+q}\big)^2$, averaged over the packet; norm conserved | 3% |
| Infinite well | exact discrete spectrum; sine eigenfunctions; full revival at $4W^2/\pi$ | $10^{-12}$; $10^{-9}$; 1% |
| Finite well | the five roots of $k\tan(ka/2)=\kappa$ and $-k\cot(ka/2)=\kappa$ | $10^{-3}$ |
| Delta well | $E=-g^2/2$ | $10^{-3}$ |
| Morse | $\omega_0(n+\frac12)-\omega_0^2(n+\frac12)^2/4D$, lowest six levels | $5\times10^{-4}$ |
| Bouncing ball | $\lvert a_n\rvert(F^2/2)^{1/3}$, zeros of Ai | $10^{-3}$ |
| Imaginary time | lowest three harmonic levels and states agree with the eigensolver; the double-well doublet is split far below the next gap | $2\times10^{-3}$ |
| Absorption | norm left after the packet exits; the same run without the absorber keeps norm 1 | $10^{-3}$ (1D split-step, 2D), $10^{-2}$ (Crank–Nicolson) |
| Cross-check | Crank–Nicolson and split-step agree on a barrier problem | 0.02 in density |
| Time order | error falls $4\times$ when $\Delta t$ halves, for both evolvers | 15% |
| Entanglement | the Schmidt entropy of a product state is 0 | $10^{-10}$ |

![convergence](figures/convergence.png)

Left to right: eigenvalue error against $\Delta x$, evolver error against $\Delta t$ for both methods, and imaginary-time relaxation to the ground state. The reference for each line is derived in [docs/theory.md](docs/theory.md), and the tests are in [tests/](tests/).

## Scales and units

Everything is in $\hbar=m=1$. For a length unit $L_0$ the energy unit is $\hbar^2/mL_0^2$ and the time unit is $mL_0^2/\hbar$. For an electron and $L_0=1$ nm that is 0.0762 eV and 8.64 fs, so the tunneling run above (a packet crossing 60 length units) lasts about 25 units, or 0.2 ps. A harmonic trap of frequency $\omega=1$ has level spacing equal to one energy unit.

Two conditions decide whether a run is trustworthy. The grid must resolve the shortest wavelength present, $k_{max}\Delta x\lesssim\pi$ (and in practice well below that for the finite-difference solvers, which carry a dispersion error $\propto k^4\Delta x^2$). The time step must resolve the fastest phase, $\Delta t\,E_{max}\ll1$. Stability does not limit the time step for these schemes. Accuracy does.

## Limitations

- Crank–Nicolson has hard walls and the split-step solvers are periodic, so long scattering runs need a large box or the absorber. The absorber is a fixed quadratic ramp, so always check the norm that is left.
- Split-step loses its spectral accuracy at discontinuities such as the edges of a barrier, where the Fourier representation rings.
- One particle: no interactions, no spin, no magnetic field.
- The double slit screen is in the near field, so the Fraunhofer fringe spacing is only right to about 10%.

## Run it

```bash
git clone https://github.com/nirbhik-cell/TDSE-simulator
cd TDSE-simulator
pip install -e ".[dev]"
pytest
```

Needs Python 3.10 or newer. A minimal run, the tunneling example from above:

```python
from tdse import Grid1D, CrankNicolson1D
from tdse import gaussian_packet_1d, square_barrier, norm_1d

g = Grid1D(L=200.0, n=4000)                                   # box [-100, 100)
V = square_barrier(g.x, V0=2.0, width=1.0, center=0.5 * g.dx)
psi = gaussian_packet_1d(g.x, x0=-30.0, sigma=4.0, k0=1.4)    # E = 0.98 < V0

psi = CrankNicolson1D(g, V, dt=0.02).evolve(psi, n_steps=3000)
print(norm_1d(psi, g.dx))                                     # 1.0
```

Put the barrier edges halfway between grid points, as here. On grid points the strict inequality drops two points, the effective width is $0.95$ instead of $1.0$, and since $T\sim e^{-2\kappa a}$ that alone moved the answer by about 15% before it was fixed.

The scripts in `examples/` write the figures to `figures/`:

| Script | Figure | Time |
|---|---|---|
| `tunneling.py` | the tunneling animation | 8 s |
| `harmonic_and_wells.py` | the eigenstates figure and the coherent-state animation | 9 s |
| `double_slit.py` | the double-slit animation and the screen profile | a couple of minutes |
| `transmission_spectrum.py` | $T(E)$ from one packet | 5 s |
| `textbook_systems.py` | the five systems and the quantum carpet | 2 s |
| `absorbing_boundary.py` | periodic box against absorber | 2 s |
| `driven_oscillator.py` | resonance against the exact solution | 2 s |
| `convergence.py` | the three convergence plots | 3 s |

The main objects are `Grid1D`/`Grid2D`, the packets `gaussian_packet_1d/2d`, the potentials (`harmonic`, `square_barrier`, `finite_well`, `step_potential`, `delta_well`, `morse`, `linear_potential`, `double_well`, `double_slit_wall`, `driven_harmonic`, `absorbing_boundary`), the evolvers `CrankNicolson1D`, `SplitStep1D`, `SplitStep2D`, `DrivenSplitStep1D`, the eigenstate routines `eigenstates_1d` and `imaginary_time_states_1d`, the observables (`expect_x`, `expect_p`, `energy_1d`, `momentum_distribution`, `von_neumann_entropy_2d_partition`, and others), and `tdse.analytic` with every exact result used in the tests.

```
tdse/         grids, states, potentials, solvers, eigen, observables, analytic
tests/        physics tests
examples/     scripts that make the figures
docs/         theory.md, and the script that builds the project page
figures/      generated GIFs and plots
```

## Where this can go

These are not implemented. Each is a physical question the existing code is close to answering, with a rough idea of how, and of the effort.

| Direction | Physics | Rough approach | Effort |
|---|---|---|---|
| Two-dimensional eigenstates | Quantum dots, particles in a ring or stadium billiard; the stadium is the standard example of quantum chaos, with scarred eigenstates | Imaginary time in 2D with `fft2`, projecting out lower states as in 1D. Check against the 2D box and oscillator | small |
| Gross–Pitaevskii equation | A Bose–Einstein condensate: $i\partial_t\psi=[-\tfrac12\nabla^2+V+g\lvert\psi\rvert^2]\psi$. Solitons, vortices, the Thomas–Fermi limit | The nonlinear step $e^{-ig\lvert\psi\rvert^2\Delta t}$ is diagonal in position space, so it slots into split-step unchanged. Check against the bright soliton, which keeps its shape | small to medium |
| Fourth-order splitting | Longer steps at the same accuracy, error $O(\Delta t^4)$ | Compose three Strang steps with Yoshida's coefficients and reuse the order tests | small |
| Periodic lattices | Kronig–Penney bands and gaps. A constant force then gives Bloch oscillations at frequency $Fa$ | `DrivenSplitStep1D` already handles $V(x)-Fx$. Compare band edges with the transfer-matrix result | small to medium |
| Disorder | Anderson localization: in 1D every state localizes for any disorder, and the localization length shrinks as disorder grows | Random $V(x)$, many realizations, measure the exponential tail or the spreading of a packet | medium |
| Two-level systems and spin | Rabi oscillations, Landau–Zener transitions, the Bloch sphere | A 2-component $\psi$ with a matrix potential; closed-form Rabi and Landau–Zener formulas to test against | small |
| Magnetic field | Landau levels $E=(n+\tfrac12)\omega_c$ and the Aharonov–Bohm effect for a ring | Needs $(\hat p-A)^2$, which is not diagonal in $k$ for a general gauge, so a different splitting or a Peierls-phase lattice | medium |
| Two interacting particles | $\psi(x_1,x_2)$ on a 2D grid: exchange symmetry for bosons and fermions, entanglement growth from an interaction. `von_neumann_entropy_2d_partition` already measures it | The two-body wavefunction is a 2D array, so `SplitStep2D` evolves it. Check against a known two-body bound state | medium |
| Open systems | Decoherence and dissipation beyond a complex potential | Lindblad dynamics for the density matrix, which is much more expensive than for $\psi$ | large |
| A circuit-level simulator | Gates, Grover's algorithm and the quantum Fourier transform. The QFT is the same transform as the split-step $\mathcal F$ | A separate state-vector module, outside the TDSE solvers | medium |

## License

MIT, see [LICENSE](LICENSE).
