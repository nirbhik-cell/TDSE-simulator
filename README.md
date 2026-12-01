# TDSE-simulator

[![tests](https://github.com/nirbhik-cell/TDSE-simulator/actions/workflows/ci.yml/badge.svg)](https://github.com/nirbhik-cell/TDSE-simulator/actions)

**Quantum mechanics of a single particle, integrated in time and checked against the exact answer.**

$$i\,\frac{\partial\psi}{\partial t}=\hat H\psi,\qquad \hat H=-\tfrac12\nabla^2+V(\mathbf r,t),\qquad \hbar=m=1.$$

| Tunneling through a barrier | Double slit (2D) |
|---|---|
| ![tunneling](figures/tunneling.gif) | ![double slit](figures/double_slit.gif) |

The exact evolution is $\psi(t+\Delta t)=e^{-i\hat H\Delta t}\psi(t)$. The code approximates that unitary operator three ways (Crank–Nicolson, split-step Fourier, imaginary time) and every result below is compared with an analytic solution. The derivations are in [docs/theory.md](docs/theory.md), and the same text is on the [project page](https://nirbhik-cell.github.io/TDSE-simulator/).

## Tunneling, and what happens above the barrier

A Gaussian packet with $E=k_0^2/2=0.98$ hits a barrier of height $V_0=2$ and width $a=1$. Classically nothing gets through. The transmitted probability is 0.209, against $T(k_0)=0.2055$ from the textbook formula
$$T=\Big[1+\frac{V_0^2\sinh^2\kappa a}{4E(V_0-E)}\Big]^{-1},\qquad \kappa=\sqrt{2(V_0-E)}.$$
The 2% difference is real physics. $T$ varies quickly with $k$ and the packet has a momentum spread $\sigma_k=1/2\sigma$, so the right prediction is $T$ averaged over $|\phi(k)|^2$. With that average the simulation agrees to within 1%.

A packet that is broad in momentum gives the whole spectrum in one run. The transmitted part has momentum density $T(k)|\phi_0(k)|^2$, so $|\phi_T|^2/|\phi_0|^2$ is $T(E)$. Below $V_0$ the transmission falls exponentially. Above it $T$ oscillates and reaches 1 when $qa=n\pi$, with $q=\sqrt{2(E-V_0)}$.

![transmission spectrum](figures/transmission_spectrum.png)

The points come from one packet, the line is the exact $T(E)$, and they differ by less than 0.007.

## Interference

A packet with $k_0=4$ ($\lambda=2\pi/k_0=1.57$) goes through two slits separated by $d=3$. The maxima obey $d\sin\theta_m=m\lambda$, so the first one sits at $\sin\theta_1=0.52$. On the screen at $x=12$ the first side maximum is at $y=\pm6.8$. The small-angle formula $\lambda L/d$ gives 6.3 and the exact angle gives 7.4. The screen is in the near field (Fresnel number $d^2/\lambda L\approx0.5$), so neither formula should be exact, and the simulation falls between them. The wall is finite, $V_0=300$, but tunneling through it is about $10^{-13}$.

## Quantization

With hard walls the solver is an infinite well, $E_n=n^2\pi^2/2W^2$. The finite-difference Hamiltonian has the exact spectrum $E_m=(1-\cos\frac{m\pi}{N+1})/\Delta x^2$, which lets a test confirm the machinery to $10^{-12}$ before any physics is asked of it. Beyond that there are the finite well, whose bound states solve $k\tan(ka/2)=\kappa$ and $-k\cot(ka/2)=\kappa$; the delta well with its single bound state $E=-g^2/2$; the Morse oscillator, a harmonic ladder bent down by the anharmonic term $-\omega_0^2(n+\frac12)^2/4D$; the bouncing ball, with levels at the zeros of the Airy function; and the double well, whose lowest two levels form the tunnel-split doublet.

![textbook systems](figures/textbook_systems.png)

Numerical levels and wavefunctions, with the exact energies marked in red. The panel at the bottom right is the infinite-well quantum carpet: $|\psi(x,t)|^2$ over one revival time $T_{rev}=4W^2/\pi$. After $T_{rev}$ every phase $e^{-iE_nT_{rev}}$ equals 1 and the packet is back where it started.

## Coherent states and resonance

By Ehrenfest's theorem $\ddot{\langle x\rangle}=-\langle V'\rangle$, which is linear for a harmonic trap, so $\langle x\rangle$ follows the classical orbit for any state. A displaced ground state stays a Gaussian of constant width and oscillates as $x_0\cos t$. Driven with $F\cos\Omega t$, $\langle x\rangle=\frac{F}{1-\Omega^2}(\cos\Omega t-\cos t)$, and at resonance this becomes $\tfrac12Ft\sin t$, growing linearly.

![driven oscillator](figures/driven_oscillator.png)

## Scattering and absorption

Adding $-iW(x)$ to the potential gives $\frac{d}{dt}\int|\psi|^2=-2\int W|\psi|^2$, so probability can only leave. A quadratic ramp at the box edges absorbs an outgoing wave of wavenumber $k$ down to $\exp(-2\eta w/3k)$, where $\eta$ is the ramp's strength and $w$ its width. Without it the packet wraps around the periodic box and interferes with itself.

![absorbing boundary](figures/absorbing_boundary.png)

## What is checked

31 tests, about 15 s. Each compares the code with an analytic result or with a convergence rate.

| Physics | Exact result |
|---|---|
| Unitarity | $\int\lvert\psi\rvert^2dx=1$ to $10^{-10}$; $\langle H\rangle$ constant under split-step |
| Free particle | $\sigma(t)=\sigma_0\sqrt{1+(t/2\sigma_0^2)^2}$, $\langle x\rangle=x_0+k_0t$, $\langle p\rangle=k_0$ |
| Harmonic oscillator | $E_n=n+\tfrac12$; ground state stationary; coherent state $x_0\cos t$; driven response |
| Tunneling and scattering | $T(k)$ averaged over the packet; $T(E)$ from one broad packet; step reflection $\big(\frac{k-q}{k+q}\big)^2$ |
| Wells | infinite (spectrum, sines, revival), finite, delta, Morse, bouncing ball |
| Absorption | norm left after the packet exits below $10^{-3}$, and norm 1 without the absorber |
| Eigenstates two ways | the tridiagonal eigensolver and imaginary-time relaxation agree on the lowest three harmonic levels |
| Convergence | error falls $4\times$ when $\Delta x$ or $\Delta t$ halves, for both evolvers |

![convergence](figures/convergence.png)

The tolerances are in [tests/](tests/), and the reference for each line is derived in [docs/theory.md](docs/theory.md).

## Scales and units

Everything is in $\hbar=m=1$. For a length unit $L_0$ the energy unit is $\hbar^2/mL_0^2$ and the time unit is $mL_0^2/\hbar$. For an electron and $L_0=1$ nm that is 0.0762 eV and 8.64 fs. A packet is resolved if $k_{max}\Delta x\lesssim\pi$, and a step is accurate if $\Delta t\,E_{max}\ll1$.

## Limitations

- Crank–Nicolson has hard walls and the split-step solvers are periodic, so long scattering runs need a large box or the absorber. The absorber is a fixed quadratic ramp, so check the norm that is left.
- Split-step loses its spectral accuracy at discontinuities such as the edges of a barrier.
- One particle: no interactions, no spin.

## Run it

```bash
git clone https://github.com/nirbhik-cell/TDSE-simulator
cd TDSE-simulator
pip install -e ".[dev]"
pytest
```

Needs Python 3.10 or newer. The scripts in `examples/` write the figures to `figures/`. A minimal run, the tunneling example above:

```python
from tdse import Grid1D, CrankNicolson1D
from tdse import gaussian_packet_1d, square_barrier, norm_1d

g = Grid1D(L=200.0, n=4000)                                   # box [-100, 100)
V = square_barrier(g.x, V0=2.0, width=1.0, center=0.5 * g.dx)
psi = gaussian_packet_1d(g.x, x0=-30.0, sigma=4.0, k0=1.4)    # E = 0.98 < V0

psi = CrankNicolson1D(g, V, dt=0.02).evolve(psi, n_steps=3000)
print(norm_1d(psi, g.dx))                                     # 1.0
```

Put the barrier edges halfway between grid points, as here. On grid points the effective width is off by a cell, and since $T\sim e^{-2\kappa a}$ that alone moved the answer by about 15% before it was fixed.

```
tdse/         grids, states, potentials, solvers, eigen, observables, analytic
tests/        physics tests
examples/     scripts that make the figures
docs/         theory.md, and the script that builds the project page
figures/      generated GIFs and plots
```

## Next

Two-dimensional eigenstates, fourth-order splitting, and a Gross–Pitaevskii solver (the same split-step code with $V\to V+g\lvert\psi\rvert^2$).

## License

MIT, see [LICENSE](LICENSE).
