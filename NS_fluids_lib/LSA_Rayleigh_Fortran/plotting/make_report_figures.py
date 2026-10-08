#!/usr/bin/env python3
"""Generate the figures reported in ``analysis_report.typ``.

The script reads the plain-text amplitude records written by the Fortran tool ``bin/dump_amplitude`` together with the archived record from the earlier solver build, so it requires neither yt nor a live plotfile tree. All typographic settings come from ``pub_style``; every figure is written as PNG, PDF and SVG at 600 dpi.

Run from ``amrex_implicit_interfaces/NS_fluids_lib/LSA_Rayleigh_Fortran``:

    python3 plotting/make_report_figures.py --datadir runs/records \\
        --archive validation_data/validation_kr0_0.7.json --outdir figures

The amplitude records default to the names scripts/run_all.sh writes for the cases in full_analysis.txt: runs/records/<label>.dat, with the proportionality study at eps = 5e-3, 1e-2, 2e-2 and 4e-2 supplied by eps005, eps010, res08 and eps040 (the 2e-2 case is the reference calculation res08 and is not repeated). Records from elsewhere are named with --record EPS=FILE, repeated, and --replication names the record compared against the archive. To redraw from the archived records shipped in validation_data:

    python3 plotting/make_report_figures.py --datadir validation_data \\
        --record 0.01=amp_eps0.01.dat --record 0.02=amp_eps0.02.dat \\
        --record 0.04=amp_eps0.04.dat --replication amp_eps0.02.dat

The physical parameters (--kr0, --r0, --sigma, --rho, --mu) default to the reference configuration r0 = sigma = rho = 1, mu = 0.02, kr0 = 0.7, and the fit window is the shared one, transient.choose_window, with --frac and --t-fit to override it.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import dispersion
import transient
from pub_style import apply_style, savefig_all, cm_both, cm_x, cm_y

#: Width of a reference or guide line, matched to the axis frame so that a guide never competes with a data curve. Data curves take lines.linewidth from pub_style, which is 1.0, and therefore carry no explicit width anywhere in this file.
GUIDE_LW = 0.8


# Defaults for the configuration used throughout: r0 = sigma = rho = 1 and mu = 0.02, giving an Ohnesorge number of 0.02. Each is a command-line option; the module-level values below are reassigned from the options in main() so that every figure function sees the configuration actually requested.
KR0 = 0.7
R0 = 1.0
SIGMA = 1.0
RHO = 1.0
MU = 0.02
SIGMA_INVISCID = float("nan")
SIGMA_VISCOUS = float("nan")

#: Proportionality records, eps -> file name under --datadir, as scripts/run_all.sh names them from the labels in full_analysis.txt. The eps = 2e-2 point is the reference case res08, which the case file does not repeat as eps020.
DEFAULT_RECORDS = {0.005: "eps005.dat", 0.01: "eps010.dat",
                   0.02: "res08.dat", 0.04: "eps040.dat"}

#: The record compared against the archived calculation of the earlier solver build: the reference configuration at eps = 2e-2.
DEFAULT_REPLICATION = "res08.dat"


def _set_configuration(kr0, r0, sigma, rho, mu):
    """Install the physical parameters and the predicted rates they imply.

    dispersion takes the dimensional wavenumber, so kr0 is divided by r0 before it is passed; with the default r0 = 1 this changes nothing, and with any other r0 it avoids applying r0 twice.
    """
    global KR0, R0, SIGMA, RHO, MU, SIGMA_INVISCID, SIGMA_VISCOUS
    KR0, R0, SIGMA, RHO, MU = kr0, r0, sigma, rho, mu
    SIGMA_INVISCID = float(dispersion.growth_rate(kr0 / r0, r0, sigma, rho))
    SIGMA_VISCOUS = float(dispersion.growth_rate_viscous(kr0 / r0, r0, sigma,
                                                         rho, mu))


_set_configuration(KR0, R0, SIGMA, RHO, MU)


def _load_record(path):
    """Read time and amplitude from a dump_amplitude record, with a clear error.

    Rows whose amplitude is the -1 missing-value sentinel, or not finite, are dropped here so that no figure interpolates through them.
    """
    d = np.loadtxt(path, comments="#", ndmin=2)
    if d.shape[1] < 2:
        raise ValueError(f"{path}: expected at least 2 columns (time, "
                         f"amplitude), found {d.shape[1]}")
    t, a = d[:, 0], d[:, 1]
    ok = np.isfinite(t) & np.isfinite(a) & (a > 0.0)
    return t[ok], a[ok]


def _parse_record(text):
    """Parse one --record option of the form EPS=FILE."""
    eps, sep, name = text.partition("=")
    if not sep or not name:
        raise argparse.ArgumentTypeError(
            f"--record expects EPS=FILE, for example 0.01=eps010.dat; got "
            f"'{text}'")
    try:
        return float(eps), name
    except ValueError:
        raise argparse.ArgumentTypeError(
            f"--record: '{eps}' is not a number") from None


def fit(t, a, t_min, t_max=None):
    """Least-squares slope of log a(t) with the coefficient of determination."""
    mask = (t >= t_min) & (a > 0)
    if t_max is not None:
        mask &= t <= t_max
    slope, intercept = np.polyfit(t[mask], np.log(a[mask]), 1)
    resid = np.log(a[mask]) - (slope * t[mask] + intercept)
    ss_tot = np.sum((np.log(a[mask]) - np.log(a[mask]).mean()) ** 2)
    return float(slope), 1.0 - float(np.sum(resid**2)) / float(ss_tot)


def figure_validation(t, a, outdir, keep=transient.DEFAULT_KEEP, t_fit=None):
    """Amplitude and local growth rate from the long reference calculation.

    The fit window is transient.choose_window, the rule fit_records.py and plot_results.py use, so that the rate printed under this figure is the rate those scripts report for the same record. It was once a hard-coded t > 4.5, which agreed with nothing else. An explicit t_fit replaces the lower bound only.
    """
    t_fit, t_hi, _nonlinear, note = transient.choose_window(
        t, a, r0=R0, keep=keep, t_min=t_fit)
    if note:
        print(f"warning (fig1): {note}")
    slope, r2 = fit(t, a, t_fit, t_hi)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.0))

    ax1.semilogy(t, a, "o", ms=3.0, mfc="none", color="k", label="measured")
    mask = (t >= t_fit) & (t <= t_hi)
    tw = t[mask]
    anchor = a[mask][0]
    ax1.semilogy(tw, anchor * np.exp(slope * (tw - tw[0])), "-",
                 label=rf"fit, $\sigma={slope:.4f}$")
    ax1.semilogy(tw, anchor * np.exp(SIGMA_VISCOUS * (tw - tw[0])), "--",
                 label=rf"viscous, $\sigma={SIGMA_VISCOUS:.4f}$")
    ax1.semilogy(tw, anchor * np.exp(SIGMA_INVISCID * (tw - tw[0])), ":",
                 label=rf"inviscid, $\sigma={SIGMA_INVISCID:.4f}$")
    ax1.axvspan(t.min(), t_fit, color="0.88", zorder=0, lw=0)
    ax1.set_xlabel("$t$")
    ax1.set_ylabel("$a(t)$")
    ax1.set_xlim(t.min(), t.max())
    # Logarithmic ordinate: the Computer Modern tick formatter is applied to the abscissa only, since it would replace the powers of ten.
    cm_x(ax1)
    ax1.legend(loc="lower right", fontsize=8)

    # The shared sliding-window estimate, the same one transient.assess judges for settling.
    centres, rates = transient.local_growth_rate(t, a, 0.8)
    ax2.plot(centres, rates, "o-", ms=4.0, label=r"local $\sigma(t)$")
    ax2.axhline(SIGMA_VISCOUS, ls="--", color="0.35",
                label="viscous estimate")
    ax2.axhline(SIGMA_INVISCID, ls=":", color="0.55",
                label="inviscid")
    ax2.set_xlabel("$t$")
    ax2.set_ylabel(r"$\mathrm{d}(\ln a)/\mathrm{d}t$")
    ax2.set_xlim(float(centres.min()), float(centres.max()))
    ax2.set_ylim(0.0, SIGMA_INVISCID * 1.12)
    cm_both(ax2)
    ax2.legend(loc="lower right", fontsize=8)

    fig.tight_layout()
    savefig_all(fig, "fig1_validation", outdir=outdir)
    plt.close(fig)
    return slope, r2


def figure_replication(t_new, a_new, t_old, a_old, outdir):
    """Comparison of the two solver builds on the same configuration."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.0))

    ax1.semilogy(t_old, a_old, "-", color="0.6",
                 label="cbcee7c, locally corrected")
    ax1.semilogy(t_new, a_new, "o", ms=3.6, mfc="none", color="k",
                 label="0b8df42, corrected upstream")
    ax1.set_xlabel("$t$")
    ax1.set_ylabel("$a(t)$")
    ax1.set_xlim(0.0, t_new.max())
    cm_x(ax1)
    ax1.legend(loc="lower right", fontsize=8)

    # Relative difference at the times sampled by the newer calculation.
    a_interp = np.interp(t_new, t_old, a_old)
    rel = 100.0 * np.abs(a_new - a_interp) / a_interp
    finite = rel[1:]
    positive = finite[finite > 0.0]

    # Drawn as a distribution rather than as a time series. Plotted against time and joined by a line, a quantity that is pure round-off appears to oscillate, and the appearance is an artefact of two things: the excursions are differences between adjacent representable doubles, not a physical signal, and the samples that happen to agree exactly fall to zero, which a logarithmic axis can only render by clipping them at its floor. A reader is then invited to interpret a sawtooth that means nothing. What the panel is actually evidence for is that every difference lies far below the measurement, and a histogram says that without implying a time dependence.
    if positive.size:
        edges = np.logspace(np.log10(positive.min()),
                            np.log10(positive.max()), 18)
        ax2.hist(positive, bins=edges, color="0.6", edgecolor="k")
        ax2.set_xscale("log")
        ax2.axvline(float(positive.max()), ls="--", lw=GUIDE_LW, color="k")
        ax2.annotate(f"largest {positive.max():.2g} per cent",
                     xy=(float(positive.max()), 0.0),
                     xytext=(0.97, 0.90), textcoords="axes fraction",
                     ha="right", fontsize=8,
                     arrowprops=dict(arrowstyle="->", lw=0.8))
    n_exact = int(finite.size - positive.size)
    ax2.set_xlabel("relative difference (per cent)")
    ax2.set_ylabel("number of snapshots")
    ax2.set_title(f"{finite.size} snapshots, of which {n_exact} agree exactly",
                  fontsize=9)
    # The abscissa is logarithmic and takes no tick formatter; the ordinate is a linear count and takes one.
    cm_y(ax2)

    fig.tight_layout()
    savefig_all(fig, "fig2_replication", outdir=outdir)
    plt.close(fig)
    return float(rel[1:].max())


def figure_proportionality(records, outdir):
    """Collapse of the scaled amplitude and dependence of sigma on epsilon."""
    eps_values = sorted(records)
    t_common = min(records[e][0].max() for e in eps_values)
    grid = np.linspace(0.3, t_common, 60)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.0))

    for e in eps_values:
        t, a = records[e]
        ax1.plot(grid, np.interp(grid, t, a) / e,
                 label=rf"$\varepsilon={e:g}$")
    ax1.set_xlabel("$t$")
    ax1.set_ylabel(r"$a(t)/\varepsilon$")
    ax1.set_xlim(grid.min(), grid.max())
    cm_both(ax1)
    ax1.legend(loc="upper left", fontsize=8)

    scaled = np.vstack([np.interp(grid, records[e][0], records[e][1]) / e
                        for e in eps_values])
    reference = scaled.mean(axis=0)
    for e, row in zip(eps_values, scaled):
        ax2.plot(grid, 100.0 * (row - reference) / reference,
                 label=rf"$\varepsilon={e:g}$")
    ax2.axhline(0.0, ls=":", lw=GUIDE_LW, color="0.5")
    ax2.set_xlabel("$t$")
    ax2.set_ylabel("departure from the mean (per cent)")
    ax2.set_xlim(grid.min(), grid.max())
    cm_both(ax2)
    ax2.legend(loc="upper left", fontsize=8)

    fig.tight_layout()
    savefig_all(fig, "fig3_proportionality", outdir=outdir)
    plt.close(fig)

    spread = np.abs(scaled - reference) / reference
    return float(spread.max()), float(spread.mean())


def figure_dispersion(sigma_measured, outdir):
    """Measured point against the analytic dispersion relation."""
    x = np.linspace(1e-3, 1.0, 400)
    # The abscissa is kr0, so it is divided by r0 to give the wavenumber dispersion expects, and the curves are in the same units as the measured rate for whatever configuration was requested.
    inviscid = np.array([float(dispersion.growth_rate(k / R0, R0, SIGMA, RHO))
                         for k in x])
    viscous = np.array([float(dispersion.growth_rate_viscous(
        k / R0, R0, SIGMA, RHO, MU)) for k in x])

    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    ax.plot(x, inviscid, "-", label="inviscid, Rayleigh (1878)")
    oh = float(dispersion.ohnesorge(MU, RHO, SIGMA, R0))
    ax.plot(x, viscous, "--", label=f"viscous estimate, Oh = {oh:g}")
    ax.plot([KR0], [sigma_measured], "o", ms=7, mfc="none", mew=1.8,
            color="k", label="measured, NS-MFP")
    k_peak, s_peak = dispersion.most_unstable_wavenumber(R0, SIGMA, RHO)
    k_peak *= R0
    ax.axvline(k_peak, ls=":", lw=GUIDE_LW, color="0.5")
    ax.annotate(rf"$kr_0={k_peak:.3f}$", xy=(k_peak, 0.02),
                xytext=(k_peak - 0.30, 0.045), fontsize=9,
                arrowprops=dict(arrowstyle="->", lw=0.8))
    ax.set_xlabel("$k r_0$")
    ax.set_ylabel(r"$\sigma$")
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, SIGMA_INVISCID * 1.12)
    cm_both(ax)
    ax.legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    savefig_all(fig, "fig4_dispersion", outdir=outdir)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--datadir", default="runs/records")
    parser.add_argument("--archive",
                        default="validation_data/validation_kr0_0.7.json")
    parser.add_argument("--outdir", default="figures")
    parser.add_argument("--record", action="append", type=_parse_record,
                        default=None, metavar="EPS=FILE",
                        help="proportionality record under --datadir, "
                             "repeatable; default "
                             + ", ".join(f"{e:g}={n}" for e, n in
                                         DEFAULT_RECORDS.items()))
    parser.add_argument("--replication", default=DEFAULT_REPLICATION,
                        help="record under --datadir compared against the "
                             "archive (default %(default)s)")
    parser.add_argument("--kr0", type=float, default=0.7)
    parser.add_argument("--r0", type=float, default=1.0)
    parser.add_argument("--sigma", type=float, default=1.0,
                        help="surface tension coefficient")
    parser.add_argument("--rho", type=float, default=1.0)
    parser.add_argument("--mu", type=float, default=0.02)
    parser.add_argument("--frac", type=float, default=transient.DEFAULT_KEEP,
                        help="fraction of the linear part discarded as "
                             "transient (default %(default)s, shared with "
                             "fit_records.py)")
    parser.add_argument("--t-fit", type=float, default=None, dest="t_fit",
                        help="explicit start of the fig1 fit window")
    args = parser.parse_args(argv)

    _set_configuration(args.kr0, args.r0, args.sigma, args.rho, args.mu)
    apply_style()
    os.makedirs(args.outdir, exist_ok=True)

    with open(args.archive) as handle:
        archive = json.load(handle)
    t_old = np.asarray(archive["times"])
    a_old = np.asarray(archive["amplitude"])

    slope, r2 = figure_validation(t_old, a_old, args.outdir, keep=args.frac,
                                  t_fit=args.t_fit)
    print(f"fig1  sigma = {slope:.4f}, r^2 = {r2:.6f}")

    replication = os.path.join(args.datadir, args.replication)
    if os.path.isfile(replication):
        t_new, a_new = _load_record(replication)
        worst = figure_replication(t_new, a_new, t_old, a_old, args.outdir)
        print(f"fig2  worst relative difference = {worst:.4f} per cent")
    else:
        print(f"warning: fig2 skipped, replication record {replication} not "
              "found; name one with --replication")

    # A missing record is reported and skipped rather than fatal, since the shorter proportionality cases are often run later than the reference case; the figure still needs two amplitudes to say anything.
    wanted = dict(args.record) if args.record else dict(DEFAULT_RECORDS)
    records, missing = {}, []
    for eps, name in sorted(wanted.items()):
        path = os.path.join(args.datadir, name)
        if not os.path.isfile(path):
            missing.append(f"eps={eps:g}: {path}")
            continue
        records[eps] = _load_record(path)
    if missing:
        print("warning: proportionality records not found:\n  "
              + "\n  ".join(missing))
    if len(records) >= 2:
        smax, smean = figure_proportionality(records, args.outdir)
        print(f"fig3  scaled spread: max {100*smax:.3f}, "
              f"mean {100*smean:.3f} per cent")
    else:
        print("warning: fig3 skipped, fewer than two proportionality records")

    figure_dispersion(slope, args.outdir)
    print("fig4  dispersion relation with the measured point")
    print(f"figures written to {args.outdir}/")


if __name__ == "__main__":
    main()
