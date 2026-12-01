#! /usr/bin/env python3
"""Fit range dependence of the mu- --> e- RMC shape models: each model of analysis/combine/build_model.py RMC_SHAPES
is fit over a series of momentum ranges, to test the fits for a range-dependent bias and to compare the models.

    python make_rmc_fit_range_scan.py [-s 79] [--models "endpoint exp_poly2"] [--lows 92:100:1] [--highs 110]
                                      [--rmc-flat | --no-rmc-flat] [--tails "101 102 103"] [--example-lows "92 98"]

The models are those of build_model.py's RMC_SHAPES, built by the same code the model uses (default: all of them):
  endpoint   N (kmax - p)^alpha, kmax floating from RMC_KMAX (the model's default, RMC_SHAPE)
  endpoint1  (kmax - p)^alpha (1 + c1 t): the e+ channel's 0n RMC shape
  exp_poly2  exp(c1 t + c2 t^2): the e+ channel's 1n RMC shape; a free-width Gaussian fall-off
  exp_poly3  exp(c1 t + c2 t^2 + c3 t^3)
with t the momentum mapped to [-1, 1] over the fit range. exp_poly (orders 2-3) and endpoint (order 0) are the
families the e+ channel's data-driven envelopes accept for its RMC-dominated spectrum. To test another functional
form, add it to RMC_SHAPES in build_model.py; it is then available here (--models).

Each fit is the one build_model.py makes for the e- RMC: on the set's channel (100-110 MeV/c), with the fit range
extended below it, to the external RMC histogram of the shape set (default: the selection set). The fit range runs from
each low edge (--lows) to each high edge (--highs), on the 0.2 MeV/c bin grid of the channel. Ranges with fewer than
--min-entries effective MC entries are skipped. Each fit uses build_model.py's starting points (mu2ecombine FIT_STARTS:
the model's starting values, then random restarts), so it reproduces the model's fit. --nstarts 1 is 3-10 times faster
but can stop in a worse minimum (endpoint, 92-110 MeV/c, flat sample: kmax 101.48 vs 101.62).

The models have different parameters, so they are compared on what the analysis uses:
  - the fit quality: chi2/ndf over the fit range with MC errors, with adjacent bins merged (from the top) until each
    has CHI2_MIN_ENTRIES effective MC entries. Without merging (chi2_mc in the JSON) a bin holding a single
    tiny-weight event dominates it: near the flat sample's edge one event of weight ~1e-6 against a prediction of
    ~1e-4 adds ~1e4.
  - the shape the model predicts in the channel: the fraction of the channel yield above each --tails momentum,
    against the MC's own fraction (the band). The signal region sees only this tail.
The points of one model share most of their MC events, so they are strongly correlated: a drift well beyond the change
in error between neighbouring ranges points to a shape mismatch. The parameter plots show the fit over the default
range of build_model.py (RMC_SHAPE_MIN to the channel's upper edge) as a band.

The sample is the flat photon sample (0n + 1n, --rmc-flat) or the 0n external RMC sample (--no-rmc-flat).

Outputs, with <tag> = rmc_fit_range_scan_<set>[_shape<S>]_<flat|0n>, in figures/fit_range_scan/ (pdf and png):
  <tag>_<model>   the model's fitted parameters against the low edge of the fit range
  <tag>_models    the models compared: chi2/ndf and the channel tail fractions against the low edge
  <tag>_fit<lo>   each example fit range (--example-lows, up to the last --highs edge): the MC with every model, and
                  the pulls of the chi2's merged bins
  <tag>_mcstats   the MC statistics of the fit histogram: effective MC entries per 0.2 MeV/c bin, (sum w)^2 / sum w^2,
                  and the relative MC error per bin, with the effective entries above each low edge
and the fit results in outputs/<tag>.json.
"""

import argparse
import json

import numpy as np

from rmc_tools import BLACK, BLUE, GRAY, GREEN, ORANGE, PINK, STUDY_DIR, combine_module, save, setup_style

PHOTON_KMAX_0N = 101.87   # MeV: 0n RMC photon endpoint on aluminum (RMC review, TRIUMF 1992 phase-space fit)
COLORS = (BLUE, ORANGE, GREEN, PINK, BLACK)
MARKERS = ("o", "s", "^", "D", "v")
FIG_SUBDIR = "fit_range_scan"   # figures/fit_range_scan/


def parse_values(text):
    """Values from "lo:hi:step" (inclusive) or a space/comma separated list."""
    if ":" in text:
        lo, hi, step = (float(x) for x in text.split(":"))
        return [round(x, 6) for x in np.arange(lo, hi + step / 2, step)]
    return [float(x) for x in text.replace(",", " ").split()]


def bin_grid(lo, hi, width=0.2):
    return np.round(np.arange(lo, hi + width / 2, width), 6)


def fit_ok(r):
    """A converged fit away from its limits, whose error refit converged too (the errors come from it)."""
    return r["status"] == 0 and r["refit_status"] == 0 and not r["at_limit"]


def mc_tails(mc, hist, edges, tails):
    """{momentum: (fraction of the channel yield above it, error)} of the MC histogram."""
    out = {}
    for x in tails:
        _, above, var_above = mc.hist.arrays(mc.rebin_to(hist, bin_grid(x, edges[-1])))
        _, below, var_below = mc.hist.arrays(mc.rebin_to(hist, bin_grid(edges[0], x)))
        a, b, va, vb = above.sum(), below.sum(), var_above.sum(), var_below.sum()
        total = a + b
        out[x] = (a / total, np.sqrt(b * b * va + a * a * vb) / total ** 2) if total > 0. else (0., 0.)
    return out


CHI2_MIN_ENTRIES = 5.   # effective MC entries of each (merged) bin of the chi2


def merged_chi2(values, variances, prediction, min_entries=CHI2_MIN_ENTRIES):
    """chi2 of a prediction against weighted MC, with sparse bins merged: going down from the top of the range,
    adjacent bins are merged until each has min_entries effective MC entries, (sum w)^2 / sum w^2 (a remainder at the
    bottom joins the last merged bin). A bin holding a single tiny-weight event, e.g. near the flat sample's edge, has
    an MC error equal to that weight and would otherwise dominate a chi2 with MC errors; the empty bins above the
    spectrum's edge join the last filled ones, so a prediction there still counts. Returns (chi2, number of merged
    bins, [(first bin, last bin, pull)])."""
    groups, start, sw, sw2 = [], len(values), 0., 0.
    for i in range(len(values) - 1, -1, -1):
        sw, sw2 = sw + values[i], sw2 + variances[i]
        if sw2 > 0. and sw * sw / sw2 >= min_entries:
            groups.append((i, start))
            start, sw, sw2 = i, 0., 0.
    if start > 0:
        if groups:
            groups[-1] = (0, groups[-1][1])
        else:
            groups.append((0, start))
    out, chi2 = [], 0.
    for i, j in reversed(groups):
        v, var, p = values[i:j].sum(), variances[i:j].sum(), prediction[i:j].sum()
        pull = (v - p) / np.sqrt(var) if var > 0. else 0.
        chi2 += pull * pull
        out.append((i, j - 1, pull))
    return chi2, len(out), out


def fit_range(bm, mc, hist, edges, region, model, lo, hi, name, tails, nstarts=None):
    """Fit the RMC shape model to hist in lo-hi as build_model.py does. Returns (result dict, Fit, observable).
    Each fit gets its own observable: on a shared one, every range change of a fit (the extended fit range, the bin
    integrals) invalidates the caches of all the PDFs built before it."""
    from mu2ecombine.pdfs import bin_fractions
    builder, params = bm.RMC_SHAPES[model]
    obs = mc.observable(f"obs_{name}", edges=edges, title="Momentum (MeV/c)")
    function = builder(obs, name, region, lo)
    if isinstance(function, tuple):
        fname, order, settings = (*function, None) if len(function) == 2 else function
        fit = mc.Fit(fname, hist, order=order, params=settings, fit_range=(lo, hi), binned=True, nstarts=nstarts)
    else:
        fit = mc.Fit(function, hist, fit_range=(lo, hi), binned=True, nstarts=nstarts)
    fit.build(obs, name, edges)
    info = dict(fit.info)
    # one more fit from the best start, for the parameter errors of that minimum (the multi-start fit keeps the best
    # values, but the errors of the last start)
    _, status = fit.refit(hist, edges, obs)
    # goodness of fit over the fit range, with sparse bins merged (see merged_chi2); the prediction is normalized to
    # the MC in the range, as the fit
    from mu2ecombine.shapes import observable_range
    grid = bin_grid(lo, hi)
    _, values, variances = mc.hist.arrays(mc.rebin_to(hist, grid))
    with observable_range(obs, grid):
        frac = bin_fractions(fit.pdf, obs, grid)
    chi2, nbins, _ = merged_chi2(values, variances, frac / max(frac.sum(), 1e-300) * values.sum())
    out = {"model": model, "lo": lo, "hi": hi, "status": info["fit_status"], "refit_status": status,
           "chi2": chi2, "ndf": nbins - len(fit.floating) - 1, "chi2_mc": info["chi2"], "ndf_mc": info["ndf"],
           "params": {}, "errors": {}, "at_limit": [p.replace(f"{name}_", "") for p in info["at_limit"]]}
    for par, _ in params:
        p = fit.param(par, name)
        out["params"][par], out["errors"][par] = p.getVal(), p.getError()
    # the shape in the channel: the fraction of the channel yield above each tail momentum (the PDF truncated to the
    # channel, as in the model)
    out["tails"] = {str(x): float(bin_fractions(fit.pdf, obs, [edges[0], x, edges[-1]])[1]) for x in tails}
    return out, fit, obs


def print_fit(r):
    flag = "" if fit_ok(r) else (f"  <-- status {r['status']}, error refit status {r['refit_status']}, at limit: "
                                 f"{', '.join(r['at_limit']) or '-'}")
    pars = "  ".join(f"{k} = {v:.3f} +- {r['errors'][k]:.3f}" for k, v in r["params"].items())
    tails = " ".join(f"{float(x):g}:{f:.3g}" for x, f in r["tails"].items())
    print(f"  {r['model']:9s} {r['lo']:6.1f}-{r['hi']:6.1f}: {pars}  chi2/ndf = {r['chi2']:.1f}/{r['ndf']}  "
          f"tail fractions {tails}{flag}", flush=True)


#------------------------------------------------------------------------------------------------------
# Plots
#------------------------------------------------------------------------------------------------------

def errorbar_points(ax, rows, key, err, color, marker, label, offset=0.):
    good = [r for r in rows if fit_ok(r)]
    bad = [r for r in rows if not fit_ok(r)]
    x = lambda rs: [r["lo"] + offset for r in rs]
    ax.errorbar(x(good), [key(r) for r in good], yerr=None if err is None else [err(r) for r in good], fmt=marker,
                ms=4, color=color, label=label)
    if bad:
        ax.errorbar(x(bad), [key(r) for r in bad], yerr=None if err is None else [err(r) for r in bad], fmt=marker,
                    ms=4, mfc="white", color=color, label=f"{label}: not converged or at a limit")


def plot_parameters(plt, bm, model, results, reference, highs, ref_range, tag, title):
    """The model's fitted parameters against the low edge, with the default-range fit as a band."""
    params = bm.RMC_SHAPES[model][1]
    fig, axes = plt.subplots(len(params), 1, sharex=True, figsize=(6.4, 2.4 + 2. * len(params)),
                             gridspec_kw={"hspace": 0.06}, squeeze=False)
    axes = axes[:, 0]
    for ax, (par, label) in zip(axes, params):
        if reference is not None:
            ref, err = reference["params"][par], reference["errors"][par]
            ax.axhspan(ref - err, ref + err, color=GRAY, alpha=0.3, lw=0,
                       label=f"Default range {ref_range[0]:g}-{ref_range[1]:g} MeV/$c$")
            ax.axhline(ref, color=GRAY, lw=1)
        for i, hi in enumerate(highs):
            rows = [r for r in results if r["hi"] == hi]
            errorbar_points(ax, rows, lambda r: r["params"][par], lambda r: r["errors"][par], COLORS[i % len(COLORS)],
                            "o", f"Fit up to {hi:g} MeV/$c$")
        ax.set_ylabel(f"Fitted {label}")
        if par == "e0":
            ax.axhline(PHOTON_KMAX_0N, color=BLACK, ls=":", lw=1)
            ax.text(ax.get_xlim()[0], PHOTON_KMAX_0N, r" 0n photon $k_{\rm max}$", va="bottom", fontsize=10)
    axes[0].legend(loc="best", fontsize=9)
    axes[-1].set_xlabel(r"Low edge of the fit range (MeV/$c$)")
    axes[0].set_title(f"{title}: {model}", fontsize=12, loc="right")
    save(fig, f"{tag}_{model}", label_axes=[axes[0]], subdir=FIG_SUBDIR)
    plt.close(fig)


TAIL_FLOOR = 1e-9   # tail fractions below it are drawn at it (open downward triangles)


def plot_models(plt, by_model, mc_tail, tails, high, edges, tag, title):
    """The models compared against the low edge (fits up to `high`): chi2/ndf, and the fraction of the channel yield
    above each tail momentum with the MC's fraction as a band. Fractions below TAIL_FLOOR are drawn at it."""
    fig, axes = plt.subplots(1 + len(tails), 1, sharex=True, figsize=(6.4, 2.6 + 2. * len(tails)),
                             gridspec_kw={"hspace": 0.06})
    n = len(by_model)
    for i, (model, results) in enumerate(by_model.items()):
        rows = [r for r in results if r["hi"] == high]
        offset = 0.08 * (i - 0.5 * (n - 1))
        errorbar_points(axes[0], rows, lambda r: r["chi2"] / max(r["ndf"], 1), None, COLORS[i % len(COLORS)],
                        MARKERS[i % len(MARKERS)], model, offset)
        for ax, x in zip(axes[1:], tails):
            above = [r for r in rows if r["tails"][str(x)] >= TAIL_FLOOR]
            floor = [r for r in rows if r["tails"][str(x)] < TAIL_FLOOR]
            errorbar_points(ax, above, lambda r: r["tails"][str(x)], None, COLORS[i % len(COLORS)],
                            MARKERS[i % len(MARKERS)], model, offset)
            if floor:
                ax.plot([r["lo"] + offset for r in floor], [TAIL_FLOOR] * len(floor), "v", ms=5, mfc="white",
                        color=COLORS[i % len(COLORS)])
    axes[0].axhline(1., color=GRAY, lw=1)
    axes[0].set_yscale("log")
    axes[0].set_ylabel(r"$\chi^2$/ndf")
    for k, (ax, x) in enumerate(zip(axes[1:], tails)):
        f, err = mc_tail[x]
        if f + err > 0.:
            ax.axhspan(max(f - err, TAIL_FLOOR), f + err, color=GRAY, alpha=0.3, lw=0, label="MC (channel fraction)")
        if f > 0.:
            ax.axhline(f, color=GRAY, lw=1)
        ax.set_yscale("log")
        ax.set_ylim(TAIL_FLOOR / 3., 2.)
        ax.set_ylabel(f"Fraction above {x:g}")
        if k == 0:
            ax.legend(loc="lower right", fontsize=8)
    axes[0].legend(loc="best", fontsize=8, ncol=2)
    axes[-1].set_xlabel(r"Low edge of the fit range (MeV/$c$)")
    axes[-1].text(0.01, 0.03, f"open triangles: < {TAIL_FLOOR:g}", transform=axes[-1].transAxes, fontsize=8)
    axes[0].set_title(title, fontsize=11, loc="right")
    save(fig, f"{tag}_models", label_axes=[axes[0]], subdir=FIG_SUBDIR)
    plt.close(fig)


def plot_example(plt, mc, hist, fits, edges, lo, tag, title):
    """The MC histogram with every model's fit over one fit range (normalized to the MC in the range, as the fit), and
    the pulls of the chi2's merged bins (see merged_chi2), with their momentum ranges."""
    from mu2ecombine.pdfs import bin_fractions
    from mu2ecombine.shapes import observable_range
    grid = bin_grid(lo - 1., edges[-1])
    _, values, variances = mc.hist.arrays(mc.rebin_to(hist, grid))
    errors = np.sqrt(variances)
    centers = 0.5 * (grid[1:] + grid[:-1])
    width = grid[1] - grid[0]
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(6.4, 6.4), gridspec_kw={"hspace": 0.06,
                                                                                 "height_ratios": (3, 1.3)})
    shown = values > 0.
    axes[0].errorbar(centers[shown], values[shown], yerr=errors[shown], fmt="o", ms=3, color=BLACK, label="MC")
    for i, (r, fit, obs) in enumerate(fits):
        color = COLORS[i % len(COLORS)]
        in_range = (centers > r["lo"]) & (centers < r["hi"])
        fine = bin_grid(grid[0], grid[-1], width / 10.)
        with observable_range(obs, grid):   # the PDF as fit, over the plotted range
            frac = bin_fractions(fit.pdf, obs, grid)
            fine_frac = bin_fractions(fit.pdf, obs, fine)
        total = values[in_range].sum() / max(frac[in_range].sum(), 1e-300)
        curve = fine_frac * total * 10.   # events per plotted bin
        fine_centers = 0.5 * (fine[1:] + fine[:-1])
        keep = (fine_centers > r["lo"]) & (curve > 0.)
        label = f"{r['model']}: $\\chi^2$/ndf = {r['chi2']:.1f}/{r['ndf']}"
        axes[0].plot(fine_centers[keep], curve[keep], color=color, lw=2, label=label)
        # the pulls of the chi2's merged bins, with their momentum ranges
        idx = np.flatnonzero(in_range)
        _, _, merged = merged_chi2(values[idx], variances[idx], frac[idx] * total)
        x_lo = np.array([grid[idx[a]] for a, _, _ in merged])
        x_hi = np.array([grid[idx[b] + 1] for _, b, _ in merged])
        x = 0.5 * (x_lo + x_hi) + 0.04 * (i - 0.5 * (len(fits) - 1))
        axes[1].errorbar(x, [pl for _, _, pl in merged], xerr=[x - x_lo, x_hi - x], fmt=MARKERS[i % len(MARKERS)],
                         ms=3, color=color, elinewidth=0.8)
    axes[0].set_yscale("log")
    axes[0].set_ylim(max(values[shown].min() * 0.3, 1e-6 * values.max()), values.max() * 5.)
    axes[0].set_ylabel(r"Events / 0.2 MeV/$c$")
    axes[0].legend(loc="lower left", fontsize=9)
    axes[1].axhline(0., color=GRAY, lw=1)
    axes[1].set_ylim(-5., 5.)
    axes[1].set_ylabel(r"$\frac{N_{\rm MC} - N_{\rm fit}}{\sigma_{\rm MC}}$ (merged)")
    axes[1].set_xlabel(r"Momentum (MeV/$c$)")
    for ax in axes:
        ax.axvline(edges[0], color=GRAY, ls="--", lw=1)
    axes[0].set_title(f"{title}: fit {lo:g}-{fits[0][0]['hi']:g} MeV/$c$", fontsize=12, loc="right")
    save(fig, f"{tag}_fit{lo:g}", label_axes=[axes[0]], subdir=FIG_SUBDIR)
    plt.close(fig)


def plot_mc_stats(plt, mc, hist, lows, edges, tag, title):
    """Effective MC entries and relative MC error per bin of the fit histogram."""
    _, all_values, _ = mc.hist.arrays(mc.rebin_to(hist, bin_grid(edges[0], edges[-1])))
    filled = bin_grid(edges[0], edges[-1])[1:][all_values > 0.]
    grid = bin_grid(min(lows) - 0.4, max(filled.max() + 0.4, edges[0] + 1.) if len(filled) else edges[-1])
    _, values, variances = mc.hist.arrays(mc.rebin_to(hist, grid))
    neff = np.where(variances > 0., values ** 2 / np.where(variances > 0., variances, 1.), 0.)
    rel = np.where(values > 0., np.sqrt(variances) / np.where(values > 0., values, 1.), np.nan)
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(6.4, 6.4), gridspec_kw={"hspace": 0.06})
    axes[0].stairs(np.where(neff > 0., neff, np.nan), grid, color=BLUE, lw=1.5)
    axes[0].set_yscale("log")
    axes[0].set_ylabel("Effective MC entries / bin")
    axes[1].stairs(rel, grid, color=ORANGE, lw=1.5)
    axes[1].set_yscale("log")
    axes[1].set_ylabel("Relative MC error")
    axes[1].set_xlabel(r"Momentum (MeV/$c$)")
    centers = 0.5 * (grid[1:] + grid[:-1])
    lines = [f"Effective entries, p > {lo:g}: "
             f"{(values[centers > lo].sum() ** 2 / max(variances[centers > lo].sum(), 1e-300)):.0f}"
             for lo in sorted(set(lows) | {edges[0]})]
    axes[0].text(0.03, 0.04, "\n".join(lines), transform=axes[0].transAxes, ha="left", va="bottom", fontsize=9)
    axes[0].set_ylim(top=axes[0].get_ylim()[1] * 3.)
    for ax in axes:
        ax.axvline(edges[0], color=GRAY, ls="--", lw=1)
    axes[0].set_title(title, fontsize=12, loc="right")
    save(fig, f"{tag}_mcstats", label_axes=[axes[0]], subdir=FIG_SUBDIR)
    plt.close(fig)


#------------------------------------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-s", "--set", type=int, default=79, help="selection set (default: %(default)s)")
    parser.add_argument("--shape-set", type=int, default=None,
                        help="set whose RMC histogram is fit (default: the selection set)")
    parser.add_argument("--models", default=None,
                        help="RMC shape models of build_model.py RMC_SHAPES (default: all of them)")
    parser.add_argument("--lows", default="92:100:1", help="low edges of the fit range, lo:hi:step or a list "
                                                          "(default: %(default)s)")
    parser.add_argument("--highs", default="110", help="high edges of the fit range (default: %(default)s)")
    parser.add_argument("--tails", default="101 102 103",
                        help="momenta above which the channel fractions are compared (default: %(default)s)")
    parser.add_argument("--example-lows", default="92 98",
                        help="low edges of the example fits drawn over the MC, up to the last --highs edge "
                             "(default: %(default)s)")
    parser.add_argument("--rmc-flat", action=argparse.BooleanOptionalAction, default=None,
                        help="the flat RMC photon sample (default: CONVANA_RMC_FLAT)")
    parser.add_argument("--min-entries", type=float, default=20.,
                        help="skip fit ranges with fewer effective MC entries, (sum w)^2 / sum w^2 "
                             "(default: %(default)g)")
    parser.add_argument("--nstarts", type=int, default=None,
                        help="starting points per fit (default: mu2ecombine's FIT_STARTS, as build_model.py; 1 is "
                             "3-10 times faster but can stop in a worse minimum)")
    parser.add_argument("--2bb", dest="two_bb", action="store_true", help="the 2BB-weighted inputs (m2)")
    parser.add_argument("--hist-path", default=None, help="histogram directory (default: CONVANA_HIST_PATH, or the "
                                                          "analysis histogram directory)")
    args = parser.parse_args()

    bm = combine_module("build_model")   # loads ROOT and mu2ecombine, as the model does
    samples_mod = combine_module("samples")
    mc = bm.mc
    models = list(bm.RMC_SHAPES) if args.models is None else args.models.replace(",", " ").split()
    unknown = [m for m in models if m not in bm.RMC_SHAPES]
    if unknown:
        raise SystemExit(f"make_rmc_fit_range_scan.py: unknown model(s) {', '.join(unknown)} "
                         f"(build_model.py RMC_SHAPES: {', '.join(bm.RMC_SHAPES)})")
    flat = samples_mod.use_rmc_flat(args.rmc_flat)
    exposure = samples_mod.Exposure("run1a", two_bb=args.two_bb)
    samples = samples_mod.make_samples(exposure, args.hist_path, rmc_flat=flat)

    region = bm.Region("mumem", args.set)
    edges = bm.channel_edges(region)
    shape_set = args.set if args.shape_set is None else args.shape_set
    hist = samples["rmc_ext"].hist(f"trk_{shape_set}/obs")
    sample_name = "flat photon sample" if flat else "0n sample"
    print(f"RMC ({sample_name}, {samples['rmc_ext'].name}): set {shape_set}, channel {edges[0]:g}-{edges[-1]:g} "
          f"MeV/c, models {', '.join(models)}")

    lows, highs, tails = parse_values(args.lows), parse_values(args.highs), parse_values(args.tails)
    # the extension must be populated: histograms made before a set's momentum cut was lowered (e.g. set 79 before
    # Mu2eEvtAna 0a8e961) have no entries below the channel, and every low edge would fit the same events
    below = mc.hist.integral(mc.rebin_to(hist, bin_grid(min(lows), edges[0])))
    if min(lows) < edges[0] and below <= 0.:
        raise SystemExit(f"make_rmc_fit_range_scan.py: the set {shape_set} RMC histogram has no entries in "
                         f"{min(lows):g}-{edges[0]:g} MeV/c: remake it (or use --shape-set)")
    ranges = []
    for hi in highs:
        for lo in lows:
            if lo >= hi:
                continue
            # too few MC events: the fit is unconstrained, and RooFit can take minutes on it
            _, values, variances = mc.hist.arrays(mc.rebin_to(hist, bin_grid(lo, hi)))
            neff = values.sum() ** 2 / variances.sum() if variances.sum() > 0. else 0.
            if neff < args.min_entries:
                print(f"  {lo:6.1f}-{hi:6.1f}: skipped, {neff:.1f} effective MC entries (< --min-entries "
                      f"{args.min_entries:g})", flush=True)
                continue
            ranges.append((lo, hi))

    keep = []
    by_model, references, examples = {}, {}, {lo: [] for lo in parse_values(args.example_lows)}
    ref_range = (bm.RMC_SHAPE_MIN["mumem"], region.xmax)
    for model in models:
        by_model[model] = []
        for lo, hi in ranges:
            result, fit, obs = fit_range(bm, mc, hist, edges, region, model, lo, hi, f"{model}_{len(keep)}", tails,
                                         args.nstarts)
            keep.append((fit, obs))
            by_model[model].append(result)
            print_fit(result)
            if lo in examples and hi == highs[-1]:
                examples[lo].append((result, fit, obs))
        references[model], fit, obs = fit_range(bm, mc, hist, edges, region, model, *ref_range,
                                                 f"{model}_reference", tails, args.nstarts)
        keep.append((fit, obs))
        print("  default range:", end="")
        print_fit(references[model])
    # example ranges that are not in the scan
    for lo, fits in examples.items():
        if not fits:
            for model in models:
                result, fit, obs = fit_range(bm, mc, hist, edges, region, model, lo, highs[-1],
                                             f"{model}_example_{len(keep)}", tails, args.nstarts)
                keep.append((fit, obs))
                fits.append((result, fit, obs))
    mc_tail = mc_tails(mc, hist, edges, tails)
    print("  MC tail fractions: " + " ".join(f"{x:g}:{f:.3g}+-{e:.2g}" for x, (f, e) in mc_tail.items()))

    tag = f"rmc_fit_range_scan_{args.set}" + ("" if shape_set == args.set else f"_shape{shape_set}") + \
        ("_flat" if flat else "_0n")
    out_dir = STUDY_DIR / "outputs"
    out_dir.mkdir(exist_ok=True)
    with open(out_dir / f"{tag}.json", "w") as f:
        json.dump({"set": args.set, "shape_set": shape_set, "sample": samples["rmc_ext"].name, "flat": flat,
                   "default_range": list(ref_range), "mc_tails": {str(x): v for x, v in mc_tail.items()},
                   "models": {m: {"reference": references[m], "fits": by_model[m]} for m in models}}, f, indent=1)
    print(f">>> Wrote {out_dir / tag}.json")

    plt = setup_style()
    title = f"Set {args.set}" + ("" if shape_set == args.set else f" (shape from set {shape_set})") + \
        f", {sample_name}"
    for model in models:
        plot_parameters(plt, bm, model, by_model[model], references[model], highs, ref_range, tag, title)
    plot_models(plt, by_model, mc_tail, tails, highs[-1], edges, tag, title)
    for lo, fits in examples.items():
        plot_example(plt, mc, hist, fits, edges, lo, tag, title)
    plot_mc_stats(plt, mc, hist, lows, edges, tag, title)


if __name__ == "__main__":
    main()
