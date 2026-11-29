"""
E6 -- Burgulence statistics against the exact oracle.

E4 measured the scaling exponents zeta_p of the velocity structure functions
and compared them with the prediction zeta_p = min(p, 1).  It found
zeta_3 = 0.943 +- 0.003 against a predicted 1.  The statistical error is tiny
there while the window-to-window spread is ten times larger, so the dominant
uncertainty is not the size of the ensemble.  This experiment asks what it
actually is.

The instrument is the one thing this project has that a DNS study does not: an
exact solution good to 1e-12, which can be pushed through *exactly the same
estimator* as the numerical field.  Any bias that survives is a property of the
measurement, not of the solver.

Three questions, deliberately separated.

  (A)  Window.  The structure functions of a shock train have an inertial range
       only between the shock thickness delta and the mean shock spacing.  E4
       fitted over a fixed 30-120 grid points and never asked whether that
       window lies inside those two limits.  Here the window is chosen from
       the measured delta and spacing, and the fixed window is shown on the
       same axes so the difference is visible rather than argued about.

  (B)  Physics.  At fixed box size, how does the measured zeta_p depend on the
       scale separation lambda = spacing/delta that the viscosity allows?
       Computed from the exact solution, so no solver error enters at all.

  (C)  Scheme.  How far does a discretisation move zeta_p, and is that move
       explained by one number -- the effective viscosity nu_eff at which the
       exact solution best reproduces the scheme's profiles?  If so, every
       scheme collapses onto the curve measured in (B).

Run:  python experiments/e6_oracle_statistics.py
"""

import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))

import style
from common import FIGDIR, RESDIR, save_json, save_csv, Tee
from production import (
    band_ic, cole_hopf_np, cole_hopf_stable, match_viscosity, spectral_np,
    spectrum_np,
)
from solvers import lax_wendroff, upwind

style.apply()
import matplotlib.pyplot as plt

TWO_PI = 2.0 * np.pi

# ---------------------------------------------------------------- settings
N = 2048
T = 2.0
NU_REF = 0.002
M = 24                                  # realisations, same count as E4
ORDERS = (1, 2, 3, 4)
R_MIN, R_MAX = 2, 512                   # separations, in grid points
E4_WINDOW = (30, 120)                   # the fixed window E4 used
N_BOOT = 200

def ic_e4(m):
    """E4's own ensemble, drawn from the same generator and the same seeds.

    Using E4's seeds rather than a fresh sample matters: the comparison in this
    experiment is a paired one -- the same 24 flows, once solved exactly and
    once numerically -- so the difference is the solver's, with no ensemble
    noise mixed in.
    """
    from common import random_ic
    return random_ic(N, seed=1000 + 7 * m, n_modes=8, rms=1.0)[1]


def ic_broad(m):
    """Flat input spectrum: comparable energy in every mode.

    ``ic_e4`` puts a_k = 1/k, so the k = 1 mode dominates and the developed
    flow contains only two or three shocks.  A flat spectrum produces a shock
    train, which is what a genuine inertial range needs.
    """
    return band_ic(N, seed=4000 + 131 * m, n_modes=32, slope=0.0)[1]


IC_FAMILIES = {"e4": ic_e4, "broad": ic_broad}
NU_SWEEP = {"e4": (0.008, 0.004, 0.002, 0.001), "broad": (0.002,)}
DX = TWO_PI / N


# ---------------------------------------------------------------- estimators
def per_realisation_S(field, orders=ORDERS):
    r_idx = np.arange(R_MIN, R_MAX + 1)
    S = {p: np.empty(len(r_idx)) for p in orders}
    for i, m in enumerate(r_idx):
        du = np.abs(np.roll(field, -int(m)) - field)
        for p in orders:
            S[p][i] = np.mean(du ** p)
    return S


def mean_S(list_of_S, orders=ORDERS):
    return {p: np.mean([s[p] for s in list_of_S], axis=0) for p in orders}


def shock_geometry(field, nu):
    """(shock count, thickness in grid points, spacing in grid points).

    Thickness is the exact amplitude-to-maximum-slope width of a tanh shock,
    delta = 4 nu / U_rms; on a finite-nu solution this is the scale below which
    the profile is smooth and the k^-2 law does not apply.  Above the mean
    spacing the flow is no longer a set of independent shocks.  The inertial
    range is the interval between them, and on this box it is short.
    """
    n_sh = max(int(np.count_nonzero(
        (np.roll(field, -1) - field < 0) & (np.roll(field, 1) - field < 0))), 1)
    U = np.sqrt(np.mean(field ** 2))
    delta = 4.0 * nu / max(U, 1e-12)
    spacing = (N * DX) / n_sh
    return n_sh, delta / DX, spacing / DX


def window_from_geometry(delta_dx, spacing_dx, lo=5.0, hi=0.3):
    """Inertial window in grid points: lo*delta .. hi*spacing.

    Returns None when the two limits cross, i.e. when the box contains so few
    shocks, or the viscosity is so large, that there is no scale between the
    shock thickness and the shock spacing.  Reporting that honestly is the
    whole point: the previous version of this experiment quietly fell back to
    E4's fixed window, which is how a window that sits *inside* the shock
    profile ends up being quoted as an inertial range.
    """
    a = max(int(round(lo * delta_dx)), R_MIN + 1)
    b = min(int(round(hi * spacing_dx)), N // 8)
    if b <= a + 3:
        return None
    return (a, b)


def fit_zeta(r, S, window, orders=ORDERS):
    """Least-squares slope of log S_p against log r over [window]."""
    i0 = int(np.searchsorted(r, window[0]))
    i1 = int(np.searchsorted(r, window[1]))
    i0, i1 = max(i0, 1), min(i1, len(r))
    out = {}
    for p in orders:
        x = np.log(r[i0:i1])
        y = np.log(S[p][i0:i1])
        good = np.isfinite(y) & (S[p][i0:i1] > 0)
        out[p] = float(np.polyfit(x[good], y[good], 1)[0])
    return out


def bootstrap_zeta(list_of_S, r, window, n_boot=N_BOOT, seed=0):
    """Error on zeta_p from resampling realisations.

    Realisations, not grid points: the points inside one realisation are
    strongly correlated by the shocks themselves, so resampling them would
    understate the error badly.
    """
    rng = np.random.default_rng(seed)
    m = len(list_of_S)
    acc = {p: [] for p in ORDERS}
    for _ in range(n_boot):
        idx = rng.integers(0, m, m)
        S = mean_S([list_of_S[i] for i in idx])
        z = fit_zeta(r, S, window)
        for p in ORDERS:
            acc[p].append(z[p])
    return {p: float(np.std(acc[p], ddof=1)) for p in ORDERS}


def window_spread(list_of_S, r, delta_dx, spacing_dx, n_boot=60):
    """Spread of zeta_p over alternative *legitimate* windows.

    Each window still sits between the shock and the spacing, so this is the
    irreducible systematic of choosing where the inertial range is.
    """
    S_all = [mean_S(list_of_S[i:i + 1]) for i in range(len(list_of_S))]
    rng = np.random.default_rng(1)
    vals = {p: [] for p in ORDERS}
    for _ in range(n_boot):
        lo = rng.uniform(3.0, 8.0)
        hi = rng.uniform(0.3, 0.6)
        w = window_from_geometry(delta_dx, spacing_dx, lo, hi)
        S = S_all[int(rng.integers(0, len(S_all)))]
        z = fit_zeta(r, S, w)
        for p in ORDERS:
            vals[p].append(z[p])
    return {p: float(np.std(vals[p])) for p in ORDERS}


def plateau_amplitude(field, window):
    """Median of E(k) k^2 over the wavenumbers conjugate to the window."""
    E = spectrum_np(field)
    k = np.arange(E.size)
    lo = max(int(np.ceil(N / window[1])), 2)
    hi = min(int(np.floor(N / window[0])), E.size - 1)
    if hi <= lo:
        return np.nan
    return float(np.median((E * k * k)[lo:hi + 1]))


# ---------------------------------------------------------------- main
def read_e4_csv():
    """The exponents E4 actually reported, read back from its own results.

    Keeping this on the figure rather than retyping the numbers is the point:
    the comparison is against the submitted measurement, not a recollection
    of it.
    """
    path = os.path.join(RESDIR, "e4_zeta.csv")
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as f:
        header = f.readline().strip().split(",")
        for line in f:
            v = line.strip().split(",")
            if len(v) != len(header):
                continue
            rec = dict(zip(header, map(float, v)))
            out[rec["p"]] = rec
    return out


def main():
    tee = Tee(os.path.join(RESDIR, "e6_oracle_statistics.txt"))
    sys.stdout = tee
    t_start = time.time()

    print("=" * 78)
    print("E6  Burgulence statistics against the exact oracle")
    print(f"    N={N}, T={T}, M={M} realisations per configuration")
    print("=" * 78)

    # separations are carried in grid-point units throughout, so a window
    # expressed in dx (from delta and the spacing) indexes r directly
    r = np.arange(R_MIN, R_MAX + 1, dtype=float)
    kw = ic_e4

    # ==================================================================
    # (A)  the exact solution pushed through the estimator E4 used
    # ==================================================================
    print("\n(A) exact solution through E4's estimator (window 30-120 dx)")
    print("    the exact field has no solver error, so anything left over")
    print("    is a property of the measurement\n")
    print("  family  nu      N_sh  delta  spacing   Lambda   zeta_1 zeta_2 "
          "zeta_3 zeta_4   geometry window")
    exact_cfg = {}
    rows = []
    exact_fields = {}
    for fam, ici in IC_FAMILIES.items():
        for nu in NU_SWEEP[fam]:
            S_list, geo = [], []
            for m in range(M):
                u0 = ici(m)
                ue = cole_hopf_stable(u0, T, nu)
                if nu == NU_REF:
                    exact_fields.setdefault(m, ue)
                S_list.append(per_realisation_S(ue))
                geo.append(shock_geometry(ue, nu))
            S = mean_S(S_list)
            n_sh = float(np.mean([g[0] for g in geo]))
            delta_dx = float(np.mean([g[1] for g in geo]))
            spac_dx = float(np.mean([g[2] for g in geo]))
            w = window_from_geometry(delta_dx, spac_dx)

            z = fit_zeta(r, S, E4_WINDOW)
            boot = bootstrap_zeta(S_list, r, E4_WINDOW)
            z_geo = fit_zeta(r, S, w) if w else None
            inside_shock = delta_dx > E4_WINDOW[0]

            print(f"  {fam:6s} {nu:6.4f} {n_sh:5.1f} {delta_dx:6.1f} {spac_dx:8.1f}"
                  f" {spac_dx/delta_dx:8.1f}   "
                  + "  ".join(f"{z[p]:.3f}" for p in ORDERS)
                  + ("   none (%s)" % ("inside shock" if inside_shock
                                       else "too few shocks")
                     if w is None else f"   {w[0]}-{w[1]}"))

            exact_cfg[(fam, nu)] = dict(
                z=z, z_geo=z_geo, boot=boot, S=S, n_sh=n_sh, delta=delta_dx,
                spacing=spac_dx, window=w, lam=spac_dx / delta_dx,
                inside_shock=bool(inside_shock))
            for p in ORDERS:
                rows.append((fam, nu, p, z[p], boot[p],
                             np.nan if z_geo is None else z_geo[p],
                             spac_dx / delta_dx, delta_dx, spac_dx,
                             float(w is not None)))

    # ---- the headline comparison: E4's numbers vs the exact solution
    e4 = read_e4_csv()
    c = exact_cfg[("e4", NU_REF)]
    print("\n  E4 (spectral, M=24) vs the exact solution, same window, same ICs:")
    print("     p    E4 measured      exact          difference")
    for p in ORDERS:
        if p in e4:
            print(f"  {p:4.1f}   {e4[p]['zeta']:.3f} +- {e4[p]['stat_err']:.3f}"
                  f"    {c['z'][p]:.3f} +- {c['boot'][p]:.3f}"
                  f"    {e4[p]['zeta'] - c['z'][p]:+.3f}")

    # ==================================================================
    # (B)  schemes, all on the SAME window so that the comparison is fair
    # ==================================================================
    print("\n(B) discretisations at nu = %.4f, identical window (E4's)" % NU_REF)
    print("\n  case          rel L2     nu_eff/nu   zeta_3  zeta_4   d(zeta_3)")
    cases = [
        ("exact", None),
        ("spectral", ("spectral", N)),
        ("upwind", ("upwind", N)),
        ("upwind N/2", ("upwind", N // 2)),
        ("upwind N/4", ("upwind", N // 4)),
        ("Lax-Wendroff", ("lw", N)),
    ]

    def run_case(spec, u0):
        if spec is None:
            return cole_hopf_np(u0, T, NU_REF)
        if spec[0] == "spectral":
            return spectral_np(u0, NU_REF, T, spec[1], cfl=0.25)
        if spec[0] == "upwind":
            return upwind(u0, NU_REF, T, n=spec[1], cfl=0.4)["u_final"]
        return lax_wendroff(u0, NU_REF, T, n=spec[1], cfl=0.4)["u_final"]

    scheme = {}
    z_exact_fixed = exact_cfg[("e4", NU_REF)]["z"]
    for name, spec in cases:
        S_list, errs = [], []
        for m in range(M):
            u0 = kw(m)
            ue = exact_fields[m]
            un = run_case(spec, u0)
            errs.append(np.sqrt(np.mean((un - ue) ** 2)) / np.sqrt(np.mean(ue ** 2)))
            S_list.append(per_realisation_S(un))

        nu_eff = NU_REF
        if spec is not None:
            nu_eff = float(np.mean([
                match_viscosity(run_case(spec, kw(m)), kw(m), T, NU_REF,
                                lo=1.0, hi=400.0)[0]
                for m in range(4)]))

        S = mean_S(S_list)
        z = fit_zeta(r, S, E4_WINDOW)
        boot = bootstrap_zeta(S_list, r, E4_WINDOW)
        print(f"  {name:13s} {np.mean(errs):8.2e}  {nu_eff / NU_REF:9.2f}   "
              f"{z[3]:6.3f}  {z[4]:6.3f}   {z[3] - z_exact_fixed[3]:+.3f}")
        scheme[name] = dict(rel_err=float(np.mean(errs)), nu_eff=nu_eff,
                            z=z, boot=boot, S=S)

    # ==================================================================
    # figures
    # ==================================================================
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.5))

    # (a) window scan: is there a plateau at all?
    ax = axes[0]
    # keep the lower cut well below R_MAX: as r_min approaches the largest
    # separation the window collapses to a couple of points and the slope
    # stops meaning anything
    r_cap = R_MAX // 3
    rlos = np.arange(4, r_cap, 4)
    for nu, col in ((0.008, style.COL["orange"]), (0.004, style.COL["red"]),
                    (0.002, style.COL["blue"]), (0.001, style.COL["green"])):
        cc = exact_cfg[("e4", nu)]
        zz = [fit_zeta(r, cc["S"], (int(a), R_MAX))[3] for a in rlos]
        ax.plot(rlos / cc["delta"], zz, "-", lw=1.1, color=col,
                label=rf"$\nu={nu}$")
        ax.axvline(E4_WINDOW[0] / cc["delta"], color=col, lw=0.6, ls=":")
    ax.axhline(1.0, color=style.COL["grey"], lw=0.8, ls="--")
    ax.set_xscale("log")
    ax.set_xlabel(r"lower cut $r_{\min}/\delta$")
    ax.set_ylabel(r"$\zeta_3$")
    ax.set_ylim(0.80, 1.15)
    ax.set_title("(a)  exact: window dependence", loc="left", fontsize=9)
    ax.legend(fontsize=6.0, loc="lower left", title="dotted: E4 cut",
              title_fontsize=5.6)

    # (b) E4's measurement against the exact solution, same estimator
    ax = axes[1]
    ps = np.array(sorted(ORDERS), dtype=float)
    ax.plot(np.linspace(0, 4.2, 100), np.minimum(np.linspace(0, 4.2, 100), 1.0),
            "-", lw=0.9, color=style.COL["grey"], label=r"$\min(p,1)$")
    if e4:
        ax.errorbar([p - 0.045 for p in ps if p in e4],
                    [e4[p]["zeta"] for p in ps if p in e4],
                    yerr=[e4[p]["stat_err"] for p in ps if p in e4],
                    fmt="s", ms=3.4, capsize=2, color=style.COL["red"],
                    label="E4 numerics (M=24)")
    ax.errorbar([p + 0.045 for p in ORDERS], [c["z"][p] for p in ORDERS],
                yerr=[c["boot"][p] for p in ORDERS], fmt="o", ms=3.6,
                capsize=2, color=style.COL["blue"],
                label="exact, same estimator")
    ax.set_xlabel(r"order $p$")
    ax.set_ylabel(r"$\zeta_p$")
    ax.set_xlim(0, 4.3)
    ax.set_ylim(0.7, 1.35)
    ax.set_title("(b)  is the gap physics?", loc="left", fontsize=9)
    ax.legend(fontsize=6.2, loc="upper left")

    # (c) scheme error against effective viscosity
    ax = axes[2]
    cols = dict(zip([n for n, _ in cases][1:], style.CYCLE))
    for name, s in scheme.items():
        if name == "exact":
            continue
        ax.semilogx(s["nu_eff"] / NU_REF, s["rel_err"], "o", ms=4.0,
                    color=cols[name], label=name)
    ax.set_xlabel(r"$\nu_{\rm eff}/\nu$")
    ax.set_ylabel(r"relative $L_2$ error")
    ax.set_yscale("log")
    ax.set_title("(c)  one number per scheme", loc="left", fontsize=9)
    ax.legend(fontsize=6.0, loc="upper left", handlelength=1.0)

    fig.tight_layout(w_pad=1.2)
    style.finish(fig, os.path.join(FIGDIR, "fig07_oracle_statistics"))
    print("\nwrote figures/fig07_oracle_statistics.{pdf,png}")

    # ================================================================== save
    save_csv("e6_zeta_exact.csv",
             ["ic_family", "nu", "p", "zeta_e4_window", "boot_err",
              "zeta_geometry_window", "lambda", "delta_dx", "spacing_dx",
              "window_exists"], rows)
    save_csv("e6_window_scan.csv",
             ["ic_family", "nu", "r_min_dx", "zeta_3", "zeta_4"],
             [(fam, nu, float(a),
               fit_zeta(r, exact_cfg[(fam, nu)]["S"], (int(a), R_MAX))[3],
               fit_zeta(r, exact_cfg[(fam, nu)]["S"], (int(a), R_MAX))[4])
              for fam in IC_FAMILIES for nu in NU_SWEEP[fam] for a in rlos])
    save_csv("e6_schemes.csv",
             ["case", "p", "zeta", "boot_err", "rel_l2_err", "nu_eff"],
             [(n, p, d["z"][p], d["boot"][p], d["rel_err"], d["nu_eff"])
              for n, d in scheme.items() for p in ORDERS])
    save_json("e6_oracle_statistics.json", {
        "N": N, "T": T, "M": M, "orders": list(ORDERS),
        "e4_window": list(E4_WINDOW), "n_boot": N_BOOT,
        "exact": {f"{f}|{nu}": {k: v for k, v in d.items() if k != "S"}
                  for (f, nu), d in exact_cfg.items()},
        "schemes": {n: {k: v for k, v in d.items() if k != "S"}
                    for n, d in scheme.items()},
        "e4_reported": e4,
        "runtime_s": round(time.time() - t_start, 1),
    })

    print(f"\ndone in {time.time() - t_start:.0f} s")
    tee.close()
    sys.stdout = sys.__stdout__


if __name__ == "__main__":
    main()
