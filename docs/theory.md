# Theory and validation notes

Derivations behind the solvers in this repository, and where each test's reference answer comes from. Units are $\hbar = m = 1$ throughout. Numbers marked "numerical check" were computed while writing these notes.

## 1. Problem statement and units

We solve

$$i\,\frac{\partial \psi(\mathbf r,t)}{\partial t} = \hat H\,\psi(\mathbf r,t), \qquad \hat H = \hat T + \hat V = -\tfrac12\nabla^2 + V(\mathbf r,t),$$

in units $\hbar = m = 1$. The wavefunction is normalized, $\int|\psi|^2\,d\mathbf r = 1$, and $|\psi|^2$ is the probability density.

**Restoring SI units.** Pick a length scale $L_0$. Then the energy unit is $E_0=\hbar^2/(mL_0^2)$ and the time unit is $t_0=\hbar/E_0 = mL_0^2/\hbar$. For an electron with $L_0 = 1\,\text{nm}$, $E_0 = 0.0762\,\text{eV}$ and $t_0 = 8.64\,\text{fs}$. A harmonic trap with $\omega=1$ in these units has $\hbar\omega_{SI}=E_0$.

**Dimensionless parameters.** For a packet of width $\sigma$ and mean momentum $k_0$ the relevant numbers are the kinetic energy $E=k_0^2/2$, the momentum spread $\sigma_k = 1/(2\sigma)$, and the spreading time $t_s = 2\sigma^2$ (see [§4.1](#41-free-gaussian-spreading)).

## 2. The exact equation

These facts are what the numerical methods must reproduce. Each is proved here and tested later.

### 2.1 Probability is conserved

**Claim.** If $\hat H$ is Hermitian, $\|\psi(t)\|^2=\langle\psi|\psi\rangle$ is independent of $t$.

**Proof.** From $i\partial_t\psi = \hat H\psi$ we get $\partial_t\psi = -i\hat H\psi$ and $\partial_t\psi^\dagger = i\psi^\dagger\hat H^\dagger = i\psi^\dagger\hat H$. Then
$$\frac{d}{dt}\langle\psi|\psi\rangle = \langle\partial_t\psi|\psi\rangle + \langle\psi|\partial_t\psi\rangle = i\langle\psi|\hat H|\psi\rangle - i\langle\psi|\hat H|\psi\rangle = 0. \qquad\blacksquare$$

Equivalently, the propagator $U=e^{-i\hat H\Delta t}$ is unitary, $U^\dagger U = e^{i\hat H\Delta t}e^{-i\hat H\Delta t} = 1$. The integrators below keep that property: their one-step maps are unitary, except when an absorbing potential is added on purpose.

### 2.2 The spectral solution

For a time-independent $\hat H$ with orthonormal eigenstates $\hat H\phi_n = E_n\phi_n$,
$$\psi(t)=\sum_n c_n\,e^{-iE_nt}\phi_n,\qquad c_n=\langle\phi_n|\psi(0)\rangle.$$
Two consequences are used below. A single eigenstate only acquires a global phase, so $|\psi|^2$ is stationary. And the substitution $t\to-i\tau$ turns each phase $e^{-iE_nt}$ into a decay $e^{-E_n\tau}$ (imaginary time, [§3.5](#35-imaginary-time-evolution)).

### 2.3 Ehrenfest's theorem

For any observable $\hat A$ without explicit time dependence, $\frac{d}{dt}\langle\hat A\rangle = i\langle[\hat H,\hat A]\rangle$. With $[\hat p^2/2,\hat x] = -i\hat p$ and $[V,\hat p]=i\,V'(\hat x)$,
$$\frac{d\langle x\rangle}{dt}=\langle p\rangle,\qquad \frac{d\langle p\rangle}{dt} = -\langle V'(x)\rangle.$$
For $V$ at most quadratic in $x$, $V'$ is linear, so $\langle V'(x)\rangle = V'(\langle x\rangle)$ and the expectation values obey the **classical** equation of motion exactly. So for a harmonic oscillator $\langle x\rangle(t)$ is known for every state, whatever its shape, which makes it a convenient test.

### 2.4 Continuity equation and complex potentials

Writing $\rho=|\psi|^2$ and $\mathbf j=\operatorname{Im}(\psi^*\nabla\psi)$, a real $V$ gives $\partial_t\rho+\nabla\cdot\mathbf j=0$. If $V\to V-iW$ with $W(\mathbf r)\ge0$, the same calculation as §2.1 with $\hat H^\dagger = \hat H + 2iW$ gives
$$\frac{d}{dt}\int|\psi|^2\,d\mathbf r = -2\int W|\psi|^2\,d\mathbf r\;\le 0.$$
Probability can only be removed, at a rate set by the value of $W$ where the wave is. This is the basis of absorbing boundaries ([§3.6](#36-absorbing-boundaries)).

## 3. Numerical methods

### 3.1 Discretization

The grid has $N$ points $x_j=-L/2+j\,\Delta x$, $\Delta x=L/N$. The Laplacian is approximated by the three-point stencil
$$(\partial_x^2\psi)_j\approx\frac{\psi_{j+1}-2\psi_j+\psi_{j-1}}{\Delta x^2},$$
with $\psi=0$ beyond the ends (hard walls). The Hamiltonian is then the real symmetric tridiagonal matrix
$$H_{jj}=\frac{1}{\Delta x^2}+V_j,\qquad H_{j,j\pm1}=-\frac{1}{2\Delta x^2}.$$
A real symmetric matrix is Hermitian, so everything in §2.1 applies to the discrete system.

**Truncation error.** Taylor expanding, $\frac{\psi_{j+1}-2\psi_j+\psi_{j-1}}{\Delta x^2}=\psi''+\frac{\Delta x^2}{12}\psi''''+O(\Delta x^4)$. The stencil is second order.

**Discrete dispersion relation.** On a plane wave $e^{ikx_j}$ the stencil gives $-\tfrac12\partial_x^2\to\omega_h(k)=\dfrac{1-\cos k\Delta x}{\Delta x^2}$, compared with the exact $k^2/2$:
$$\omega_h(k)=\frac{k^2}{2}-\frac{\Delta x^2k^4}{24}+O(\Delta x^4k^6).$$
The discrete kinetic energy is too small, increasingly so at large $k$, and the maximum is $\omega_h(\pi/\Delta x)=2/\Delta x^2$ instead of $\pi^2/(2\Delta x^2)$. This causes the discretization error of the eigenvalues in [§3.2](#32-eigenvalue-error-is-second-order-in-dx) and the late convergence of Crank–Nicolson in [§6](#6-debugging-notes).

### 3.2 Eigenvalue error is second order in dx

The same matrix gives the stationary states, $H\phi=E\phi$, solved by `scipy.linalg.eigh_tridiagonal`. To first order in $\Delta x^2$ the only change from the exact operator is the symbol $k^2/2\to\omega_h(k)$, i.e. $\hat T_h = \hat T-\frac{\Delta x^2}{24}\hat p^4+\dots$ Treating $-\frac{\Delta x^2}{24}\hat p^4$ as a perturbation (first-order perturbation theory, valid because the eigenfunctions are smooth on the scale of $\Delta x$):
$$\boxed{E_n^{(h)}-E_n=-\frac{\Delta x^2}{24}\langle\phi_n|\hat p^4|\phi_n\rangle+O(\Delta x^4).}$$
For the harmonic oscillator, $\langle p^4\rangle_n=\tfrac34(2n^2+2n+1)$, so
$$E_n^{(h)}-E_n=-\frac{\Delta x^2}{32}\,(2n^2+2n+1).$$
The error is negative (the discrete spectrum lies below the exact one), grows with $n$, and falls by exactly 4 when $\Delta x$ halves. A fixed absolute tolerance on the spectrum therefore fails ([§6](#6-debugging-notes)).

*Numerical check.* For $n=0,\dots,5$, the ratio of computed error to this prediction is $1.0001$ to $1.0006$ at $\Delta x=0.04$ and $1.0000$ to $1.0001$ at $\Delta x=0.02$.

### 3.3 Crank–Nicolson

Approximate $e^{-i\hat H\Delta t}$ by its $[1/1]$ Padé (Cayley) form:
$$\Big(1+\tfrac{i\Delta t}{2}H\Big)\psi^{n+1}=\Big(1-\tfrac{i\Delta t}{2}H\Big)\psi^{n},\qquad \psi^{n+1}=U_{CN}\psi^{n},\quad U_{CN}=\frac{1-iM}{1+iM},\ M=\tfrac{\Delta t}{2}H.$$

**Unitarity (proof).** $M$ is Hermitian, so $1+iM$ has eigenvalues $1+i\mu$ with $\mu$ real and is invertible. All factors are functions of $M$ and commute. Since $(1-iM)^\dagger=1+iM$,
$$U_{CN}^\dagger U_{CN}=(1-iM)^{-1}(1+iM)\,(1-iM)(1+iM)^{-1}=1.\qquad\blacksquare$$
So $\sum_j|\psi_j|^2\Delta x$ is conserved to rounding error for any $\Delta t$, which makes the scheme **unconditionally stable**.

**Phase error and order (proof).** On an eigenvector of $H$ with eigenvalue $E$ the exact step multiplies by $e^{-iE\Delta t}$. Crank–Nicolson multiplies by $\frac{1-iE\Delta t/2}{1+iE\Delta t/2}=e^{-i\theta}$, $\theta = 2\arctan(E\Delta t/2)$. Expanding $2\arctan x = 2x-\tfrac23x^3+\dots$ with $x=E\Delta t/2$:
$$E\Delta t-\theta=\frac{(E\Delta t)^3}{12}+O\big((E\Delta t)^5\big).$$
The error per step is $O(\Delta t^3)$, so over $t/\Delta t$ steps the accumulated phase error is $\tfrac{t}{12}E^3\Delta t^2$: **second order in $\Delta t$**, and it grows as $E^3$. Components at high energy (including the $k\sim\pi/\Delta x$ modes the grid carries even when the packet does not) are the ones with the largest phase error. By the Lax equivalence theorem (consistency plus stability implies convergence) the full scheme converges as $O(\Delta t^2+\Delta x^2)$.

*Numerical check.* $E\Delta t-\theta$ against $(E\Delta t)^3/12$ at $\Delta t=0.05$: $E=0.1$: $1.0417\times10^{-8}$ vs $1.0417\times10^{-8}$; $E=1$: $1.0413\times10^{-5}$ vs $1.0417\times10^{-5}$; $E=5$: $1.290\times10^{-3}$ vs $1.302\times10^{-3}$.

**Cost.** The left matrix is tridiagonal, so one sparse LU factorization is computed at construction and reused. Each step is one sparse matrix-vector product and one pair of triangular solves, $O(N)$.

### 3.4 Split-step Fourier

Write $H=T+V$. In general $e^{-i(T+V)\Delta t}\ne e^{-iT\Delta t}e^{-iV\Delta t}$ because $[T,V]\ne0$. The symmetric (Strang) composition
$$S(\Delta t)=e^{-iV\Delta t/2}\;e^{-iT\Delta t}\;e^{-iV\Delta t/2}$$
is second-order accurate.

**Order (proof).** The symmetric Baker–Campbell–Hausdorff formula, with $X=-iV\Delta t$ and $Y=-iT\Delta t$, gives
$$e^{X/2}e^{Y}e^{X/2}=\exp\!\Big(X+Y-\tfrac1{24}[X,[X,Y]]-\tfrac1{12}[Y,[X,Y]]+O(\Delta t^5)\Big).$$
There is no $O(\Delta t^2)$ term $\tfrac12[X,Y]$, because the symmetric ordering cancels it. The leading error is a nested commutator of three factors of $\Delta t$, so the local error is $O(\Delta t^3)$ and the global error over $t/\Delta t$ steps is $O(\Delta t^2)$. $\blacksquare$

*Numerical check.* For random Hermitian $V$ and $T$ ($4\times4$), $\|S-e^{-i(V+T)\Delta t}\|/\Delta t^3$ is $1.214,\,1.218,\,1.219$ at $\Delta t=0.1,\,0.05,\,0.025$, i.e. constant (third order locally). Adding the two commutator terms above to the exponent reduces the residual from $1.2\times10^{-3}$ to $5.9\times10^{-6}$, then $1.8\times10^{-7}$, then $5.7\times10^{-9}$ (a factor of 32 per halving, fifth order), as the formula predicts.

**Unitarity.** $e^{-iV\Delta t/2}$ is a diagonal matrix of phases, and $e^{-iT\Delta t}=\mathcal F^{-1}e^{-ik^2\Delta t/2}\mathcal F$ is unitary because the discrete Fourier transform is (up to normalization). A product of unitaries is unitary, so the norm is conserved to rounding error for any $\Delta t$.

**The kinetic factor is exact.** In momentum space $\hat T=-\tfrac12\partial_x^2$ is the multiplication $k^2/2$ with no stencil error. For a $\psi$ that is band-limited (no content beyond $k_{max}=\pi/\Delta x$) the kinetic step is exact, and the only spatial error comes from $V$ producing components that do not fit on the grid (aliasing). For smooth $\psi$ and $V$ the spatial error therefore decays faster than any power of $\Delta x$ (*spectral accuracy*). For a discontinuous $V$ it does not: the Fourier representation of a step shows Gibbs oscillations and the convergence is only first order near the edge.

**Conserved energy (known result).** The Strang map is the exact flow of a nearby Hamiltonian $\tilde H=H+\Delta t^2(\dots)$, so $\langle H\rangle$ oscillates by $O(\Delta t^2)$ with no secular drift. The energy-conservation test relies on this.

**Cost.** $O(N\log N)$ per step in 1D. In 2D the kinetic factor is $e^{-i(k_x^2+k_y^2)\Delta t/2}$, a product of 1D factors, applied with `fft2` in $O(N_xN_y\log(N_xN_y))$.

**Boundary condition.** The DFT assumes periodicity, so anything that leaves one edge comes back in at the other.

### 3.5 Imaginary-time evolution

From §2.2, replacing $t$ by $-i\tau$ gives $\psi(\tau)=\sum_nc_ne^{-E_n\tau}\phi_n$. After renormalizing, the weight of state $n$ relative to the ground state is $(c_n/c_0)e^{-(E_n-E_0)\tau}$, which vanishes as $\tau\to\infty$ if $c_0\ne0$. The energy estimate, a quadratic form in $\psi$, converges as
$$E(\tau)-E_0=O\big(e^{-2(E_1-E_0)\tau}\big)$$
(or with the gap to the lowest state present in the start vector, when parity or symmetry removes $\phi_1$).

`imaginary_time_states_1d` applies the Strang scheme of §3.4 with $e^{-V\Delta\tau/2}\,\mathcal F^{-1}e^{-k^2\Delta\tau/2}\mathcal F\,e^{-V\Delta\tau/2}$ (now a real contraction), renormalizing each step. The fixed point is an eigenstate of the nearby Hamiltonian $\tilde H$ from §3.4, so the converged states are off by $O(\Delta\tau^2)$. The energy is evaluated with $H$ itself, not $\tilde H$, and it is stationary at an eigenstate of $H$, so the state error enters it squared: the systematic error in $E$ is $O(\Delta\tau^4)$. The convergence figure shows both the exponential relaxation and this residual plateau, which falls by $5^4=625$ from $\Delta\tau=0.05$ to $0.01$. Excited states are found by projecting out the states already found (Gram–Schmidt) after every step; the error then comes from the accuracy of those lower states as well.

### 3.6 Absorbing boundaries

Add $-iW(x)$ to $V$. With $W(x)=\eta\,\xi(x)^2$, where $\xi$ rises linearly from 0 to 1 across the outer width $w$ on each side, the wave amplitude decays along a path as $\exp(-\int W\,dx/v)$ with $v=k$ the group velocity (WKB). One traversal therefore leaves a probability
$$P\approx\exp\!\Big(-\frac{2}{k}\int W\,dx\Big)=\exp\!\Big(-\frac{2\eta w}{3k}\Big).$$
Two requirements compete:

- To absorb, $\eta w/(3k)$ must be large, around 3.5 or more for $P\lesssim10^{-3}$. The slowest momentum present sets $k$.
- To avoid reflection, the ramp must be smooth on the scale of the local wavelength, $|dW/dx|\ll k^3$. Otherwise it acts like a barrier. A wide, gentle ramp satisfies both conditions. A narrow, strong one fails the second.

*Numerical check.* For the 1D test with $k_0=3$, $\eta=2$, $w=10$ the contiguous absorbing region across the periodic seam is $2w=20$ wide, giving $P\approx\exp(-2\cdot13.3/3)=1.4\times10^{-4}$; the measured remaining norm was $1.7\times10^{-4}$. With $\eta=0.5$ the same formula gives $P\approx0.11$ over the same span, which matches the roughly 10% of the norm left behind by a weak absorber ([§6](#6-debugging-notes)).

For the contraction property with complex $V$ under split-step: $|e^{-i(V-iW)\Delta t/2}|=e^{-W\Delta t/2}\le1$, so no step can increase the norm.

### 3.7 Time-dependent potentials

For $V(x,t)$ the map for one step is no longer an exponential of a fixed matrix. `DrivenSplitStep1D` evaluates $V$ at the midpoint $t_n+\Delta t/2$ and applies the Strang step of §3.4. Midpoint evaluation is the second-order choice: freezing $V$ at $t_n$ would introduce an $O(\Delta t)$ error in the phase. The step remains exactly unitary for real $V$, since it is still a product of phases and an FFT.

### 3.8 Summary of properties

| Method | Boundary | Dim | Unitary | Time order | Space order | Cost per step | Stability |
|---|---|---|---|---|---|---|---|
| Crank–Nicolson | hard wall | 1D | yes, exactly | 2 | 2 | $O(N)$ | unconditional |
| Split-step | periodic | 1D, 2D | yes, exactly | 2 | spectral (smooth $V$) | $O(N\log N)$ | unconditional |
| Driven split-step | periodic | 1D | yes, exactly | 2 | spectral (smooth $V$) | $O(N\log N)$ | unconditional |
| Eigensolver | hard wall | 1D | n/a | n/a | 2 | $O(N)$ per level | n/a |
| Imaginary time | periodic | 1D | contraction | n/a | spectral | $O(N\log N)$ | unconditional |

"Unconditional stability" means no limit on the step size for stability; accuracy still requires $\Delta t\,E_{max}\ll1$ for the energies that carry weight.

## 4. Analytic benchmarks

Each reference value used by the tests is derived below.

### 4.1 Free Gaussian spreading

Take $\psi(x,0)\propto e^{-x^2/4\sigma^2}$ (so $\sigma$ is the standard deviation of $|\psi|^2$). Its Fourier transform is $\phi(k)\propto e^{-\sigma^2k^2}$. Free evolution multiplies each $k$ by $e^{-ik^2t/2}$:
$$\phi(k,t)\propto e^{-(\sigma^2+it/2)k^2}\;\Rightarrow\;\psi(x,t)\propto\exp\!\Big[-\frac{x^2}{4(\sigma^2+it/2)}\Big]=\exp\!\Big[-\frac{x^2}{4\sigma^2+2it}\Big].$$
The probability density is
$$|\psi|^2\propto\exp\!\Big[-2x^2\,\mathrm{Re}\frac{1}{4\sigma^2+2it}\Big]=\exp\!\Big[-\frac{2\sigma^2x^2}{4\sigma^4+t^2}\Big]=\exp\!\Big[-\frac{x^2}{2\sigma_t^2}\Big],$$
so
$$\boxed{\sigma(t)=\sigma_0\sqrt{1+\Big(\frac{t}{2\sigma_0^2}\Big)^2}.}$$
With a carrier $e^{ik_0x}$ the whole packet moves rigidly at $v=k_0$, so $\langle x\rangle=x_0+k_0t$ (Ehrenfest, §2.3, with $V=0$).

### 4.2 Harmonic oscillator

For $V=\tfrac12\omega^2x^2$, $E_n=\omega(n+\tfrac12)$ with Gaussian eigenfunctions multiplied by Hermite polynomials, and the ground state has $\sigma_0^2=1/(2\omega)$. A displaced ground state, $\psi(x,0)\propto e^{-(x-x_0)^2/4\sigma_0^2}$ with $\omega=1$ and $\sigma_0^2=1/2$, is a **coherent state**. By Ehrenfest (§2.3), $\ddot{\langle x\rangle}=-\omega^2\langle x\rangle$, so $\langle x\rangle=x_0\cos\omega t$. Because the width equals the ground-state width, it does not spread: the spreading of §4.1 is exactly balanced by the confining force.

### 4.3 Driven oscillator

With $V=\tfrac12x^2-Fx\cos\Omega t$, Ehrenfest gives $\ddot{\langle x\rangle}+\langle x\rangle=F\cos\Omega t$, exact for any state. For $\langle x\rangle(0)=\langle p\rangle(0)=0$ and $\Omega\ne1$ the solution is the particular response plus the free oscillation that cancels the initial conditions,
$$\langle x\rangle(t)=\frac{F}{1-\Omega^2}\big(\cos\Omega t-\cos t\big).$$
At resonance, $\Omega\to1$, l'Hôpital in $\Omega$ gives $\langle x\rangle(t)=\tfrac12Ft\sin t$, an amplitude growing linearly in time.

### 4.4 Rectangular barrier transmission

For a barrier of height $V_0$ and width $a$ ($0<x<a$) and an incident plane wave of energy $E<V_0$, write $k=\sqrt{2E}$ and $\kappa=\sqrt{2(V_0-E)}$. The solution is $e^{ikx}+re^{-ikx}$ for $x<0$, $Ae^{\kappa x}+Be^{-\kappa x}$ inside, and $te^{ikx}$ for $x>a$. Continuity of $\psi$ and $\psi'$ at both edges gives four linear equations. Eliminating $r,A,B$ yields
$$t=\frac{e^{-ika}}{\cosh\kappa a+i\,\dfrac{\kappa^2-k^2}{2k\kappa}\sinh\kappa a}.$$
Using $\cosh^2=1+\sinh^2$,
$$T=|t|^2=\frac{1}{1+\sinh^2\!\kappa a\Big[1+\dfrac{(\kappa^2-k^2)^2}{4k^2\kappa^2}\Big]}=\frac{1}{1+\dfrac{(\kappa^2+k^2)^2}{4k^2\kappa^2}\sinh^2\kappa a}.$$
Now $\kappa^2+k^2=2V_0$ and $k^2\kappa^2=4E(V_0-E)$, so
$$\boxed{T(E)=\frac{1}{1+\dfrac{V_0^2\sinh^2\kappa a}{4E(V_0-E)}}.}$$
For $\kappa a\gg1$, $T\approx\frac{16E(V_0-E)}{V_0^2}e^{-2\kappa a}$. The factor $e^{-2\kappa a}$ makes $T$ very sensitive to the width $a$: a $5\%$ error in $a$ is a $\sim15\%$ error in $T$ for the demo parameters ($V_0=2$, $E=0.98$, $a=1$, $\kappa=1.43$).

**Wavepackets.** A packet is a superposition $\psi=\int\phi(k)\psi_k\,dk$ of scattering states, and the evolution is linear. If the packet is narrow compared with the distance over which reflected and transmitted parts overlap, the transmitted probability after the collision is the average of $T$ over the packet's momentum distribution:
$$T_{\text{packet}}=\int|\phi(k)|^2\,T(k)\,dk,\qquad|\phi(k)|^2\propto e^{-2\sigma^2(k-k_0)^2}.$$
This differs from $T(k_0)$ because $T$ is not linear in $k$ across the packet. For the demo parameters the numerical transmission is $0.2089$ and $T(k_0)=0.2055$.

**Above the barrier.** For $E>V_0$ the decay constant becomes imaginary, $\kappa\to iq$ with $q=\sqrt{2(E-V_0)}$, and $\sinh^2\kappa a\to-\sin^2qa$ while $V_0-E$ changes sign, so
$$T(E)=\Big[1+\frac{V_0^2\sin^2qa}{4E(E-V_0)}\Big]^{-1}.$$
Classically $T=1$ here. Quantum mechanically $T<1$ because of reflection at each edge, and the two reflected waves cancel exactly when $qa=n\pi$: the barrier is then a half-wave plate for the particle. At $E=V_0$ the limit is $T=1/(1+V_0a^2/2)$. `tdse.analytic.barrier_transmission` implements both branches.

**The spectrum from one packet.** If the reflected and transmitted parts have separated after the collision, the transmitted part alone has momentum density $T(k)|\phi_0(k)|^2$, because each plane-wave component is scattered independently (linearity). Cutting the wavefunction at a point beyond the barrier, taking its Fourier transform and dividing by the incident $|\phi_0(k)|^2$ therefore gives $T(k)$ for every $k$ where $\phi_0$ is not negligible. One broad packet ($\sigma=2$, $k_0=2.2$) covers $E\approx0.4$ to $8$. The difference from the exact curve is below $0.007$ over the range used, which includes the first two resonance maxima. The requirement is that slow components have left the barrier region before the cut, so the run time must exceed (distance)/$k_{min}$.

### 4.5 Double slit

A plane wave $e^{ik_0x}$ of wavelength $\lambda=2\pi/k_0$ through two slits of separation $d$ gives intensity maxima where the path difference is a whole number of wavelengths, $d\sin\theta_m=m\lambda$, modulated by the single-slit envelope with zeros at $a\sin\theta=m\lambda$. On a screen at distance $L$, for small angles, the fringe spacing is $\Delta y=\lambda L/d$.

For the demo ($k_0=4$, so $\lambda=1.571$; $d=3$; $a=0.8$; $L=12$) the angle of the first maximum is $\sin\theta_1=\lambda/d=0.524$, so $\theta_1=31.6^\circ$:

| Prediction | Position of the first maximum on the screen |
|---|---|
| Fraunhofer, small angle, $\lambda L/d$ | $y=6.28$ |
| Exact geometry, $L\tan\theta_1$ | $y=7.4$ |
| Simulation at $t=6.25$ | $y=\pm6.8$ (the central maximum is at $y=0$) |

The simulated value lies between the two analytic ones. Neither formula is exact here, because the screen is not in the far field: the Fresnel number $d^2/(\lambda L)\approx0.48$ is not small, the angle is large, and the packet (width $\sigma=1.5$, comparable with $d$) is finite in time. The qualitative structure (central maximum, symmetric side lobes, spacing set by $\lambda/d$) matches, and the position is within about $10\%$.

**Wall leakage.** The wall is finite, $V_0=300$, with thickness $0.6$ and the packet energy is $E=8$. The tunneling probability through it is $\sim e^{-2\kappa a}$ with $\kappa=\sqrt{2(300-8)}=24.2$, so $e^{-29}\approx2.5\times10^{-13}$: negligible. The finite wall does not affect the accuracy here.

### 4.6 Textbook systems

`tdse.analytic` holds the exact solution of each system below. The tests compare the numerics to it, and it can also be used to build initial states.

**Infinite well.** The hard-wall solvers already implement this system: $\psi=0$ one grid step beyond the first and last points, so the walls are at $x_0-\Delta x$ and $x_{N-1}+\Delta x$ and the width is $W=(N+1)\Delta x$. Inside, $-\tfrac12\psi''=E\psi$ with $\psi(0)=\psi(W)=0$ gives
$$\psi_n(x)=\sqrt{\tfrac2W}\sin\frac{n\pi x}{W},\qquad E_n=\frac{n^2\pi^2}{2W^2},\quad n=1,2,\dots$$
The discrete problem can be solved exactly. Apply the stencil to $\psi_j=\sin(m\pi j/(N+1))$ and use $\sin(\theta(j+1))+\sin(\theta(j-1))=2\cos\theta\,\sin(\theta j)$:
$$E_m^{(h)}=\frac{1-\cos\theta_m}{\Delta x^2},\qquad\theta_m=\frac{m\pi}{N+1}.$$
Since $\theta_m=m\pi\Delta x/W$, expanding the cosine gives $E_m^{(h)}=E_m\big(1-\theta_m^2/12+\dots\big)$: the relative error is $(m\pi\Delta x/W)^2/12$, the same $O(\Delta x^2)$ law as §3.2. The test checks the first identity to $10^{-12}$ and the second to $10^{-5}$.

**Quantum revival.** Every energy is an integer multiple of $\pi^2/(2W^2)$, so the phases $e^{-iE_nt}$ all equal 1 together at
$$T_{rev}=\frac{4W^2}{\pi}:\qquad E_nT_{rev}=2\pi n^2\ \Rightarrow\ \psi(T_{rev})=\psi(0).$$
Any initial state returns to itself exactly, with no global phase. This makes it a direct test of a time evolver: a phase error that grows with $n^2$ (the dispersion error of §3.1) destroys the revival. The density $|\psi(x,t)|^2$ plotted over one revival period is the "quantum carpet".

**Finite well.** For $V=0$ inside $|x|<a/2$ and $V_0$ outside, with $k=\sqrt{2E}$ and $\kappa=\sqrt{2(V_0-E)}$, even states are $\cos kx$ inside and $e^{-\kappa|x|}$ outside. Matching $\psi'/\psi$ at $x=a/2$ gives $-k\tan(ka/2)=-\kappa$. Odd states ($\sin kx$) give $-k\cot(ka/2)=\kappa$:
$$\text{even: }k\tan\tfrac{ka}2=\kappa,\qquad\text{odd: }-k\cot\tfrac{ka}2=\kappa.$$
These are solved by root finding, one root in each interval $k\in[j\pi/a,(j+1)\pi/a]$ below $\sqrt{2V_0}$. The number of bound states is $\lceil\sqrt{2V_0}\,a/\pi\rceil$, and there is always at least one in 1D. For $V_0=5$, $a=4$ there are five. As with the barrier, the well edges are placed halfway between grid points so that the width is exactly $a$.

**Delta well.** For $V=-g\,\delta(x)$, integrating $-\tfrac12\psi''-g\delta\,\psi=E\psi$ across $x=0$ gives the jump $\psi'(0^+)-\psi'(0^-)=-2g\,\psi(0)$. The decaying solution $e^{-\kappa|x|}$ has jump $-2\kappa\psi(0)$, so $\kappa=g$ and
$$E=-\tfrac12g^2,$$
the only bound state. On the grid the delta is the single value $-g/\Delta x$, which has integral $-g$.

**Morse oscillator.** For $V=D\big(1-e^{-a(x-x_0)}\big)^2$ the Schrödinger equation is solvable (Morse, 1929). With $\omega_0=a\sqrt{2D}$,
$$E_n=\omega_0\big(n+\tfrac12\big)-\frac{\omega_0^2}{4D}\big(n+\tfrac12\big)^2,\qquad n+\tfrac12<\frac{2D}{\omega_0}.$$
Near the bottom it looks like a harmonic oscillator with frequency $\omega_0$, and the quadratic term is the anharmonicity: levels crowd together towards the dissociation limit $E=D$. For $D=10$, $a=0.5$ there are nine bound states. The highest ones are the most extended, so they are the first to feel the finite box. The test uses the lowest six.

**Bouncing ball.** For $V=Fx$ with a hard floor at $x=0$, $-\tfrac12\psi''+Fx\psi=E\psi$ is Airy's equation. The solution that decays for large $x$ is
$$\psi(x)\propto\mathrm{Ai}\big((2F)^{1/3}(x-E/F)\big).$$
The floor requires $\psi(0)=0$, so $-(2F)^{1/3}E/F$ must be a zero $a_n<0$ of $\mathrm{Ai}$:
$$E_n=|a_n|\Big(\frac{F^2}{2}\Big)^{1/3}.$$

**Potential step.** For a step of height $V_0<E$, let $k=\sqrt{2E}$ and $q=\sqrt{2(E-V_0)}$. Continuity of $\psi$ and $\psi'$ at the step with an incident, reflected and transmitted wave gives $1+r=t$ and $k(1-r)=qt$, so $r=(k-q)/(k+q)$ and
$$R=\Big(\frac{k-q}{k+q}\Big)^2.$$
Classically nothing reflects when $E>V_0$. As in §4.4, the wavepacket test compares with $R$ averaged over $|\phi(k)|^2$.

## 5. Choosing parameters

| You need | Use |
|---|---|
| Hard walls (the infinite well), potentials with sharp edges, exact probability conservation | `CrankNicolson1D` |
| 2D, or high spatial accuracy for a smooth potential | `SplitStep1D` / `SplitStep2D` |
| A potential that changes in time | `DrivenSplitStep1D` |
| Scattering without wraparound or reflection | add `absorbing_boundary` |
| Energy levels and shapes | `eigenstates_1d`, with `imaginary_time_states_1d` as a cross-check |

Parameter rules, each with the section it comes from:

- Resolve the momentum: $k_{max}\Delta x\lesssim\pi$ for the largest $k$ with weight. For a packet at $k_0$ with spread $\sigma_k$, take $k_{max}\approx k_0+5\sigma_k$. The finite-difference solvers need more margin than this because of the dispersion error in §3.1.
- Resolve the time: accuracy requires $\Delta t\,E_{max}\ll1$ with $E_{max}\approx\tfrac12k_{max}^2+V_{max}$ (§3.3, §3.4). Stability does not limit $\Delta t$. For Crank–Nicolson on a fine grid the asymptotic $\Delta t^2$ regime starts only once $\Delta t\,E_{grid}\lesssim1$, where $E_{grid}=2/\Delta x^2$ is the top of the discrete spectrum.
- Size the box so the packet does not reach an edge during the run, unless an absorber is present. In a periodic box, an absorber at both ends forms one contiguous layer of width $2w$ across the seam.
- Size the absorber so that $\eta w/(3k_{min})\gtrsim3.5$, and keep the ramp smooth on the scale of the wavelength (§3.6).
- Put a barrier edge halfway between grid points (§6).

## 6. Debugging notes

Two tests failed on the first run.

**The tolerance on the spectrum was wrong, not the solver.** The error in $E_n$ is $O(\Delta x^2)$ for a three-point stencil, with the explicit form of §3.2: for $n=3$ it is $0.78\,\Delta x^2$ at $\omega=1$, so a fixed absolute tolerance cannot hold across levels or grids. The correct statement is the $4\times$ scaling per halving, which is now tested.

**Tunneling was 13% off, for two reasons.**

1. The barrier edges sat exactly on grid points, so the strict inequality in `square_barrier` dropped two points and the effective width was $0.95$ instead of $1.0$. From §4.4, $T\sim e^{-2\kappa a}$, so a width error of $5\%$ is about a $15\%$ error in $T$. The fix is to centre the barrier on a cell boundary (`center=0.5*dx`), so the width is exactly $a$ (asserted in the test).
2. A finite packet has momentum spread $\sigma_k=1/(2\sigma)$ and $T(k)$ varies fast with $k$, so the comparison to make is $T$ averaged over $|\phi(k)|^2$ (§4.4), not $T(k_0)$.

Two more came up while adding the extensions:

- A weak absorber can look as if it works. With `strength=0.5` and width 10, about 10% of the norm remained after the packet should have left. §3.6 explains why: the absorption is $\exp(-2\eta w/3k)$, and with $\eta=0.5$ this is far from small. The tests use `strength=2`.
- Crank–Nicolson reaches second order late. For a halved $\Delta t$ the error ratio was $3.1$ for $\Delta t=0.1\to0.05$, $3.8$ for $0.05\to0.025$ and $4.0$ from $\Delta t=0.0125$ down. The phase error grows like $E^3$ (§3.3) and the grid carries modes up to $E\approx2/\Delta x^2$. The order test uses the finer steps.

## 7. References

1. J. Crank and P. Nicolson, "A practical method for numerical evaluation of solutions of partial differential equations of the heat-conduction type", *Proc. Camb. Phil. Soc.* **43**, 50 (1947).
2. M. D. Feit, J. A. Fleck Jr. and A. Steiger, "Solution of the Schrödinger equation by a spectral method", *J. Comput. Phys.* **47**, 412 (1982).
3. G. Strang, "On the construction and comparison of difference schemes", *SIAM J. Numer. Anal.* **5**, 506 (1968).
4. E. Hairer, C. Lubich and G. Wanner, *Geometric Numerical Integration*, Springer (2006). Chapter IX covers splitting methods, BCH and modified equations.
5. C. Leforestier et al., "A comparison of different propagation schemes for the time dependent Schrödinger equation", *J. Comput. Phys.* **94**, 59 (1991).
6. J. G. Muga, J. P. Palao, B. Navarro and I. L. Egusquiza, "Complex absorbing potentials", *Phys. Rep.* **395**, 357 (2004).
7. D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press (2018). Barrier transmission, harmonic oscillator, coherent states.
8. R. D. Richtmyer and K. W. Morton, *Difference Methods for Initial-Value Problems*, 2nd ed., Wiley (1967). Lax equivalence theorem.
