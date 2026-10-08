"""Measured dispersion relation, drawn from the amplitude records of a sweep.

The figure distributed with the archive, `fig4_dispersion`, shows a single measured point at the reference wavenumber against the analytic curves, because a single point was all that existed when it was written. This draws the whole measured curve from whatever records a sweep has produced, so that the comparison against theory is made across the band rather than at one wavenumber.

Two panels are produced. The upper shows the growth rate against the inviscid and viscous predictions. The lower shows the departure from the viscous prediction as a percentage, which is where the character of the error becomes legible: a discretisation error appears as a roughly constant offset across the band, whereas a mistake in the deck or in the fit window appears as scatter or as a trend that changes sign.

Cases are selected by label: the sweep writes `disp<NNN>` for the dispersion cases, and the reference case `res08` supplies the point at 0.7 (see --cases). Cases outside the dispersion sweep, such as the amplitude and resolution studies, are ignored. The wavenumber of each selected case is read from the `kr0` column of runs/summary.tsv, which scripts/run_all.sh writes from the same case file that set up the run, so it cannot disagree with what the solver was given. Only if a case is missing from the summary is the wavenumber decoded from its label, and a warning is printed when that happens. Records that cannot be read are listed in a warning rather than dropped silently.

The fit window is the one shared by every script, transient.choose_window: bounded above by the end of the linear range and below by discarding the fraction --frac of the linear part.

Usage, from the working directory:

    python3 plotting/plot_dispersion_sweep.py
    python3 plotting/plot_dispersion_sweep.py --frac 0.6 --outdir figures
    python3 plotting/plot_dispersion_sweep.py --summary runs/summary.tsv
"""

import argparse
import csv
import glob
import re
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import dispersion
import transient  # noqa: E402
import pub_style  # noqa: E402

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

#: Width of a reference or guide line, matched to the axis frame so that a guide never competes with a data curve. Data curves take lines.linewidth from pub_style, which is 1.0, and therefore carry no explicit width anywhere in this file.
GUIDE_LW = 0.8



#: Labels of the cases that belong on the dispersion curve, matching full_analysis.txt: the disp<NNN> sweep and the reference case res08. Other cases at the reference wavenumber (the amplitude, resolution and domain studies) are deliberately excluded, since they would stack several points at kr0 = 0.7 that test something else.
DEFAULT_CASES = r"^(disp\d+|res08)$"


def read_summary(path):
    """Map label to kr0 from the summary that scripts/run_all.sh writes.

    The summary is tab-separated with the header label, kr0, eps, cells, rmax, status, steps, t_final, record. A case that was attempted more than once appears more than once; the last row whose status is ok wins, and failing that the last row of any status, since kr0 is the same either way. A missing file returns an empty mapping, and the caller then falls back to the labels with a warning.
    """
    kr0 = {}
    if not os.path.isfile(path):
        return kr0
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or "label" not in reader.fieldnames \
                or "kr0" not in reader.fieldnames:
            print(f"warning: {path} has no label/kr0 header; ignoring it",
                  file=sys.stderr)
            return kr0
        ok = {}
        for row in reader:
            try:
                value = float(row["kr0"])
            except (TypeError, ValueError):
                continue
            kr0[row["label"]] = value
            if row.get("status") == "ok":
                ok[row["label"]] = value
    kr0.update(ok)
    return kr0


def kr0_from_label(label):
    """Decode the wavenumber from a record label; the fallback, not the source.

    Used only for a case missing from runs/summary.tsv. The label convention is disp<NNN> for NNN/100, with res08 at the reference value.
    """
    if label.startswith("disp"):
        digits = "".join(c for c in label[4:] if c.isdigit())
        if digits:
            return int(digits) / 100.0
    if label == "res08":
        return 0.7
    return None


def fit(t, a, t_min):
    """Log-linear fit of a(t) over t >= t_min, returning the rate and r squared."""
    m = (t >= t_min) & (a > 0.0) & np.isfinite(a)
    if m.sum() < 3:
        return float("nan"), float("nan")
    x, y = t[m], np.log(a[m])
    slope, intercept = np.polyfit(x, y, 1)
    resid = y - (slope * x + intercept)
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - float(np.sum(resid ** 2)) / ss_tot if ss_tot > 0 else float("nan")
    return float(slope), r2


def collect(records, frac, t_min_explicit, summary=None, cases=DEFAULT_CASES,
            bound=transient.LINEAR_BOUND):
    """Fit every dispersion record, returning wavenumbers, rates and residuals.

    Every record that is selected but cannot contribute a point is reported on stderr with the reason, because a dispersion curve silently missing a wavenumber looks complete and is not.
    """
    summary = summary or {}
    pattern = re.compile(cases)
    out = []
    unreadable, from_label, no_window = [], [], []
    for path in records:
        label = os.path.basename(path)[:-4]
        if not pattern.match(label):
            continue
        if label in summary:
            kr0 = summary[label]
        else:
            kr0 = kr0_from_label(label)
            if kr0 is None:
                unreadable.append(f"{path} (not in the summary and no "
                                  "wavenumber in its label)")
                continue
            from_label.append(f"{label} -> {kr0:g}")
        try:
            d = np.loadtxt(path, comments="#", ndmin=2)
        except (OSError, ValueError) as exc:
            unreadable.append(f"{path} ({exc})")
            continue
        if d.shape[1] < 2 or d.shape[0] < 3:
            unreadable.append(f"{path} ({d.shape[0]} rows, {d.shape[1]} "
                              "columns; need at least 3 rows of t, a)")
            continue
        t, a = d[:, 0], d[:, 1]
        # Above kr0 = 1 the mode oscillates rather than growing, so a fitted rate there is not a growth rate and must not be drawn on this curve. Such cases are reported separately by plotting/fit_records.py.
        if dispersion.growth_rate_squared(kr0, 1.0, 1.0, 1.0) < 0.0:
            continue
        t_min, t_hi, _nonlinear, note = transient.choose_window(
            t, a, bound=bound, keep=frac, t_min=t_min_explicit)
        if note:
            no_window.append(f"{label}: {note}")
        inside = t <= t_hi
        sigma, r2 = fit(t[inside], a[inside], t_min)
        if math.isfinite(sigma):
            out.append((kr0, sigma, r2, label))
        else:
            unreadable.append(f"{path} (no finite fit in {t_min:.2f} <= t <= "
                              f"{t_hi:.2f})")
    if from_label:
        print("warning: not found in the summary, wavenumber decoded from the "
              "label instead: " + ", ".join(from_label), file=sys.stderr)
    if no_window:
        print("warning: fit window fallback taken for:\n  "
              + "\n  ".join(no_window), file=sys.stderr)
    if unreadable:
        print(f"warning: {len(unreadable)} record(s) skipped:\n  "
              + "\n  ".join(unreadable), file=sys.stderr)
    out.sort()
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description="measured dispersion relation")
    ap.add_argument("records", nargs="*",
                    help="record files; defaults to runs/records/*.dat")
    ap.add_argument("--frac", type=float, default=transient.DEFAULT_KEEP,
                    help="fraction of the linear part of each record "
                         "discarded as transient (default %(default)s, shared "
                         "with fit_records.py)")
    ap.add_argument("--linear-bound", type=float,
                    default=transient.LINEAR_BOUND, dest="linear_bound",
                    help="amplitude, as a fraction of r0, beyond which the "
                         "record is treated as nonlinear and excluded")
    ap.add_argument("--summary", default="runs/summary.tsv",
                    help="summary written by scripts/run_all.sh, from which "
                         "each case's kr0 is read")
    ap.add_argument("--cases", default=DEFAULT_CASES,
                    help="regular expression selecting the record labels "
                         "that belong on the dispersion curve")
    ap.add_argument("--t-min", type=float, default=None,
                    help="explicit start of the fit window, overriding --frac")
    ap.add_argument("--mu", type=float, default=2.0e-2,
                    help="dynamic viscosity of the liquid, for the viscous curve")
    ap.add_argument("--outdir", default="figures")
    args = ap.parse_args(argv)

    files = args.records or sorted(glob.glob("runs/records/*.dat"))
    summary = read_summary(args.summary)
    if not summary:
        print(f"warning: no usable summary at {args.summary}; wavenumbers "
              "will be decoded from the record labels", file=sys.stderr)
    pts = collect(files, args.frac, args.t_min, summary=summary,
                  cases=args.cases, bound=args.linear_bound)
    if not pts:
        print("no dispersion records found; expected runs/records/disp*.dat",
              file=sys.stderr)
        return 1

    k = np.array([p[0] for p in pts])
    s = np.array([p[1] for p in pts])

    x = np.linspace(1e-3, 1.2, 600)
    inviscid = np.array([float(dispersion.growth_rate(v, 1.0, 1.0, 1.0))
                         for v in x])
    viscous = np.array([float(dispersion.growth_rate_viscous(
        v, 1.0, 1.0, 1.0, args.mu)) for v in x])
    vis_at = np.array([float(dispersion.growth_rate_viscous(
        v, 1.0, 1.0, 1.0, args.mu)) for v in k])

    pub_style.apply_style()
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6.0, 6.4), sharex=True,
                                   gridspec_kw={"height_ratios": [2.1, 1.0]})

    ax1.plot(x, inviscid, "-", label="inviscid, Rayleigh (1878)")
    ax1.plot(x, viscous, "--",
             label=rf"viscous estimate, $\mathrm{{Oh}} = {args.mu:g}$")
    ax1.plot(k, s, "o", ms=6, mfc="none", mew=1.6, color="k",
             label="measured, NS-MFP")
    k_peak, _ = dispersion.most_unstable_wavenumber(1.0, 1.0, 1.0)
    ax1.axvline(k_peak, ls=":", lw=GUIDE_LW, color="0.5")
    ax1.axhline(0.0, lw=GUIDE_LW, color="0.7")
    # The band above kr0 = 1 is stable: the mode oscillates and does not grow. Marking it keeps the reader from expecting measured points there.
    x_hi = max(1.2, float(k.max()) * 1.1)
    ax1.axvspan(1.0, x_hi, color="0.92", zorder=0)
    ax1.annotate("stable, oscillatory", xy=(1.02, 0.30), fontsize=8,
                 rotation=90, va="center", color="0.35")
    ax1.set_ylabel(r"$\sigma$")
    ax1.legend(loc="upper left", fontsize=8)

    # Departure from the viscous prediction, which is the appropriate comparison at finite Ohnesorge number. A flat offset indicates discretisation error; scatter indicates something else.
    good = vis_at > 1e-12
    dev = np.full_like(s, np.nan)
    dev[good] = (s[good] - vis_at[good]) / vis_at[good] * 100.0
    ax2.plot(k[good], dev[good], "s", ms=5, mfc="none", mew=1.4, color="k")
    ax2.axhline(0.0, lw=GUIDE_LW, color="0.4")
    if np.isfinite(dev).sum() >= 2:
        mean_dev = float(np.nanmean(dev[k <= 0.7]))
        ax2.axhline(mean_dev, ls="--", lw=GUIDE_LW, color="0.6")
        ax2.annotate(rf"mean ${mean_dev:.2f}\,\%$ for $kr_0 \leq 0.7$",
                     xy=(0.04, 0.08), xycoords="axes fraction", fontsize=8)
    ax2.set_xlabel("$k r_0$")
    # Spelled out rather than written as \% outside math mode: cmr10 renders the backslash as a stray opening quote, which is what the earlier label printed.
    ax2.set_ylabel("departure from viscous (per cent)")
    # The style sets zero margins, so a point at the extreme of the data would sit on the frame and be half hidden; the range is padded and always includes zero, the reference the panel is read against.
    finite_dev = dev[np.isfinite(dev)]
    if finite_dev.size:
        lo_dev = min(0.0, float(finite_dev.min()))
        hi_dev = max(0.0, float(finite_dev.max()))
        pad = 0.15 * max(hi_dev - lo_dev, 1.0)
        ax2.set_ylim(lo_dev - pad, hi_dev + pad)
    ax2.set_xlim(0.0, max(1.2, float(k.max()) * 1.1))

    for ax in (ax1, ax2):
        pub_style.cm_both(ax)

    fig.tight_layout()
    os.makedirs(args.outdir, exist_ok=True)
    pub_style.savefig_all(fig, "fig5_dispersion_measured", outdir=args.outdir)
    plt.close(fig)

    print(f"{'k r0':>6}{'measured':>11}{'viscous':>11}{'departure':>12}{'r^2':>9}")
    for (kk, ss, rr, _), vv in zip(pts, vis_at):
        d = (ss - vv) / vv * 100.0 if vv > 1e-12 else float("nan")
        print(f"{kk:>6.2f}{ss:>11.6f}{vv:>11.6f}{d:>11.2f}%{rr:>9.5f}")
    print(f"\nwrote {args.outdir}/fig5_dispersion_measured.[png|pdf|svg]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
