"""
production.py -- numpy-FFT implementations of the two reference tools.

The submitted project deliberately uses ``fftlib.py`` (a radix-2 FFT written
from scratch) for every number in the report.  That is the right choice for a
course project -- nothing is hidden behind a library call -- but it is the
wrong choice for an ensemble: ``fftlib.fft`` is about ten times slower than
numpy's FFT, and an ensemble multiplies every cost by the number of
realisations.

This module provides the *same two tools* on numpy's FFT:

    spectral_np   -- Fourier collocation for u_t + u u_x = nu u_xx
    cole_hopf_np  -- Cole-Hopf reference, chunked over x to bound memory

Both are checked against their from-scratch counterparts in
``tests/test_production.py``, so anything quoted from an ensemble run still
rests on code that has been verified against the hand-written version.  The
rule we keep is: **from-scratch code defines correctness, numpy defines speed.**

Author: Aryan Bandyopadhyay (2411014) -- PHY341/745 DIY project.
"""

import numpy as np

TWO_PI = 2.0 * np.pi


# ----------------------------------------------------------------------
# Cole-Hopf reference
# ----------------------------------------------------------------------
def cole_hopf_np(u0_grid, t, nu, n_quad=8192, chunk=256, length=TWO_PI):
    """Exact solution of u_t + u u_x = nu u_xx on a periodic domain.

    Same construction as ``exact.cole_hopf`` --

        phi(x,t) = int K(x-y,t) phi0(y) dy,   phi0 = exp(-U0(y) / 2nu),

    with U0 the running integral of u0 -- but the quadrature is done in chunks
    of rows so that the (n_x, n_quad) kernel never has to exist all at once,
    and the initial data is carried onto the quadrature grid spectrally.

    Because phi0 spans hundreds of orders of magnitude it is rescaled by its
    maximum; the rescaling cancels in u = -2 nu (ln phi)_x.

    Returns the exact u on the original n = len(u0_grid) grid.
    """
    n = len(u0_grid)
    y = np.linspace(0.0, length, n_quad, endpoint=False)
    dy = y[1] - y[0]
    x = np.arange(n) * length / n

    # --- u0 onto the quadrature grid: zero-pad in Fourier space ---
    # u0 is band-limited (it is a sum of a few cosines), so this interpolation
    # is exact rather than O(dx^2) like np.interp would be.
    half = n // 2
    uh = np.fft.rfft(u0_grid)
    uh_fine = np.zeros(n_quad // 2 + 1, dtype=complex)
    uh_fine[:half + 1] = uh
    u0_fine = np.fft.irfft(uh_fine, n_quad) * (n_quad / n)

    # --- U0(y) = integral_0^y u0: exact for band-limited data ---
    kk = np.fft.fftfreq(n_quad, d=1.0 / n_quad)
    uhat = np.fft.fft(u0_fine)
    U0hat = np.zeros_like(uhat)
    nz = kk != 0
    U0hat[nz] = uhat[nz] / (1j * kk[nz])
    U0 = np.real(np.fft.ifft(U0hat))
    U0 -= U0.mean()

    phi0 = np.exp(-(U0 - U0.min()) / (2.0 * nu))
    phi0 /= phi0.max()

    # --- heat kernel convolution, row-chunked, all periodic images ---
    # The kernel has width sigma = sqrt(2 nu t).  When sigma is comparable to
    # the period (which happens when the *effective* viscosity being probed is
    # large -- upwind at N=2048 turns out to be equivalent to roughly 100 nu)
    # the images cannot be dropped, so they are summed explicitly.
    sigma = np.sqrt(2.0 * nu * t)
    n_img = max(int(np.ceil(4.0 * sigma / length)), 1)

    pref = 1.0 / np.sqrt(4.0 * np.pi * nu * t)
    phi = np.empty(n)
    phix = np.empty(n)
    for a in range(0, n, chunk):
        b = min(a + chunk, n)
        acc_p = np.zeros(b - a)
        acc_x = np.zeros(b - a)
        for m in range(-n_img, n_img + 1):
            d = x[a:b, None] - y[None, :] + m * length
            g = pref * np.exp(-d * d / (4.0 * nu * t))
            acc_p += g @ phi0 * dy
            acc_x += (-d / (2.0 * nu * t) * g) @ phi0 * dy
        phi[a:b] = acc_p
        phix[a:b] = acc_x

    return -2.0 * nu * phix / phi


def cole_hopf_stable(u0_grid, t, nu, n_quad=8192, chunk=128, length=TWO_PI):
    """Cole-Hopf reference, written so that small nu does not underflow.

    ``cole_hopf_np`` forms phi0 = exp(-U0/2nu) explicitly.  The range of U0 is
    of order one, so phi0 spans exp(-1/2nu) and for nu < ~1e-3 it flushes to
    zero in float64 -- the reference silently dies exactly where the physics
    gets interesting.

    The fix is to never form phi0.  Differentiating

        phi(x,t) = int K(x-y,t) phi0(y) dy,     phi0 = exp(-U0(y)/2nu),

    and using dK/dx = -(x-y)/(2 nu t) K gives directly

        u(x,t) = (1/t) * < x - y >_w ,

    a *normalised* weighted average of the displacement, with weights

        w(x,y)  ~  exp[ -(x-y)^2/(4 nu t) - (U0(y) - U0(x))/(2 nu) ] .

    Normalising removes the arbitrary scale entirely, and subtracting the
    per-row maximum before exponentiation keeps every factor in [0,1], so the
    routine stays accurate however small nu becomes.

    Everything is evaluated on the refined grid and sampled back onto the
    output grid, so no interpolation error enters.
    """
    n = len(u0_grid)
    y = np.linspace(0.0, length, n_quad, endpoint=False)

    half = n // 2
    uh = np.fft.rfft(u0_grid)
    uh_fine = np.zeros(n_quad // 2 + 1, dtype=complex)
    uh_fine[:half + 1] = uh
    u0_fine = np.fft.irfft(uh_fine, n_quad) * (n_quad / n)

    kk = np.fft.fftfreq(n_quad, d=1.0 / n_quad)
    uhat = np.fft.fft(u0_fine)
    U0hat = np.zeros_like(uhat)
    nz = kk != 0
    U0hat[nz] = uhat[nz] / (1j * kk[nz])
    U0 = np.real(np.fft.ifft(U0hat))
    U0 -= U0.mean()

    out_fine = np.empty(n_quad)
    for a in range(0, n_quad, chunk):
        b = min(a + chunk, n_quad)
        d = y[a:b, None] - y[None, :]
        d -= length * np.round(d / length)
        with np.errstate(over="ignore", under="ignore"):
            logw = -d * d / (4.0 * nu * t) - (U0[None, :] - U0[a:b, None]) / (2.0 * nu)
        logw -= logw.max(axis=1, keepdims=True)
        w = np.exp(logw)
        out_fine[a:b] = np.sum(w * d, axis=1) / (t * np.sum(w, axis=1))

    stride = n_quad // n
    return out_fine[::stride].copy()


# ----------------------------------------------------------------------
# Fourier collocation solver
# ----------------------------------------------------------------------
def spectral_np(u0, nu, t_end, n=None, cfl=0.25, length=TWO_PI,
                dealias_fraction=2.0 / 3.0):
    """u_t + u u_x = nu u_xx by Fourier collocation.

    This is a line-for-line port of ``solvers.spectral(time_method="strang")``
    with ``fftlib.fft``/``ifft`` replaced by ``np.fft.fft``/``ifft``; the
    algorithm is deliberately *unchanged*, including the Strang splitting of
    the diffusion (exact, half step each side) and the RK4 step for the
    advection.  Only the transform is faster.  The test suite asserts that the
    two agree to round-off, which is what makes it legitimate to quote
    ensemble numbers computed here while the report describes the
    from-scratch code.

    fftlib's convention is  uhat = (1/n) sum_j u_j exp(-i k x_j), so
    ``np.fft.fft(u) / n`` and ``np.fft.ifft(uh) * n`` are used throughout.
    """
    u0 = np.asarray(u0, dtype=float)
    n = len(u0) if n is None else n
    dx = length / n
    k = np.fft.fftfreq(n, d=1.0 / n) * (TWO_PI / length)
    k_int = np.fft.fftfreq(n, d=1.0 / n).astype(np.int64)
    mask = np.abs(k_int) <= dealias_fraction * (n // 2)

    def f_(u):
        return np.fft.fft(u) / n

    def i_(uh):
        return np.fft.ifft(uh) * n

    def rhs(uh):
        u = np.real(i_(uh * mask))
        return -1j * k * f_(0.5 * u * u)

    u = u0.copy()
    t = 0.0
    while t < t_end - 1e-12:
        umax = max(np.max(np.abs(u)), 1e-12)
        dt = min(cfl * dx / umax, t_end - t)

        uh = f_(u)
        E = np.exp(-nu * k * k * dt * 0.5)
        uh = uh * E
        k1 = rhs(uh)
        k2 = rhs(uh + 0.5 * dt * k1)
        k3 = rhs(uh + 0.5 * dt * k2)
        k4 = rhs(uh + dt * k3)
        uh = (uh + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)) * E

        u = np.real(i_(uh))
        t += dt

    return u


# ----------------------------------------------------------------------
# diagnostics that live here because they need the same conventions
# ----------------------------------------------------------------------
def spectrum_np(u):
    """One-sided energy spectrum E(k), sum_k E(k) = <u^2>.

    Identical normalisation to ``diagnostics.energy_spectrum``.
    """
    n = np.asarray(u).size
    uh = np.fft.rfft(u) / n
    E = np.abs(uh) ** 2
    E[1:-1] *= 2.0
    return E


def match_viscosity(u_num, u0_grid, t, nu_phys, length=TWO_PI,
                    lo=1.0, hi=25.0, n_scan=9, n_refine=4):
    """Effective viscosity of a numerical run, by matching to Cole-Hopf.

    The numerical field ``u_num`` is the exact solution of *some* Burgers
    equation.  We find the viscosity that makes the exact solution agree with
    it, by scan-then-golden-section on ||u_num - u_exact(nu_eff)||_2.

    A scheme that is "just a bit too diffusive" is, by this definition,
    exactly a fluid with a slightly larger viscosity.  Whether that statement
    is true -- i.e. whether one number captures the whole scheme -- is the
    question E6 asks.

    Returns (nu_eff, residual_relative).
    """
    scale = np.sqrt(np.mean(u_num ** 2))

    def misfit(nu_eff):
        ue = cole_hopf_np(u0_grid, t, nu_eff)
        return np.sqrt(np.mean((u_num - ue) ** 2)) / scale

    grid = np.geomspace(lo * nu_phys, hi * nu_phys, n_scan)
    vals = [misfit(v) for v in grid]
    i = int(np.argmin(vals))

    a = grid[max(i - 1, 0)]
    b = grid[min(i + 1, len(grid) - 1)]
    gr = (np.sqrt(5.0) - 1.0) / 2.0
    c = b - gr * (b - a)
    d = a + gr * (b - a)
    fc, fd = misfit(c), misfit(d)
    for _ in range(n_refine * 4):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = misfit(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = misfit(d)

    nu_eff = 0.5 * (a + b)
    return float(nu_eff), float(misfit(nu_eff))


# ----------------------------------------------------------------------
# initial conditions for ensembles
# ----------------------------------------------------------------------
def band_ic(n, seed, n_modes=32, slope=0.0, rms=1.0, length=TWO_PI):
    """Band-limited random initial condition with a tunable spectral slope.

        u0(x) = sum_{k=1}^{n_modes} a_k cos(k x + phi_k),   a_k = k^{-slope}

    ``common.random_ic`` fixes slope = 1, i.e. a_k = 1/k, so the k = 1 mode
    dominates and the developed flow contains only a handful of shocks.  A
    flat input spectrum (slope = 0) puts comparable energy in every mode and
    produces a genuine shock train, which is what an inertial range needs.
    Both are used in E6 so that the difference can be measured rather than
    argued about.
    """
    rng = np.random.default_rng(seed)
    x = np.arange(n) * length / n
    u = np.zeros(n)
    for k in range(1, n_modes + 1):
        u += rng.normal() / k ** slope * np.cos(k * x + rng.uniform(0.0, TWO_PI))
    u -= u.mean()
    return x, u * rms / np.sqrt(np.mean(u * u))


def local_maxima(u):
    """Index count of local maxima of a periodic signal (a shock counter).

    In developed Burgers flow each local maximum is followed by one descending
    shock, so this is the shock density up to the accuracy of the count.  On an
    exact solution the count is unambiguous; on a numerical one it also counts
    grid-scale ripples, which is itself worth reporting.
    """
    up = np.roll(u, -1) - u
    dn = np.roll(u, 1) - u
    return int(np.count_nonzero((up < 0) & (dn < 0)))
