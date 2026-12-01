#! /usr/bin/env python3
"""Shape and normalization of the external RMC from the flat photon sample against the physical RMC samples.

    python make_rmc_sample_comparison.py [-s 79] [--range 94 110] [--bin-width 0.4] [--split 96 100]

The flat photon sample (samples.RMC_FLAT) is weighted event by event to the Plestid 0n + 1n phase-space spectrum
(Mu2eEvtAna ConvAna::SetEventWeight). The physical samples are the separate 0n and 1n external RMC samples, summed. Both
are normalized to the Run 1A exposure as in the analysis (analysis/combine/samples.py), so the comparison tests the
shape and the normalization (E_max - E_min, N(gen), and the RMC rate) of the flat sample.

For each sub-range between the --split edges, the script prints the yields, their ratio, and two chi2 values over the
bins:
- absolute: the yields as normalized
- shape: each sample normalized to unit area in the sub-range

In the chi2, a bin where a sample has no MC events gets the weight of one of its events as its error, so that an empty
bin of a sparse weighted sample is not treated as an exact zero. The one-event weight is (sum w^2) / (sum w) over the
range. Bins where both samples are empty are skipped. The yield errors are the histograms' own.

The 1n photons end at 95.45 MeV, so the 1n sample only contributes at the low momenta. A 1n histogram with no entries
below the channel (e.g. set 79 in histograms made before its cut was lowered to p > 94) gives an incomplete physical
prediction there. The script warns about it and shades the momenta below --one-n-max.

Outputs: figures/sample_comparison/rmc_sample_comparison_<set>.{pdf,png} (both yields, and their ratio) and
outputs/rmc_sample_comparison_<set>.json.
"""

import argparse
import json

import numpy as np

from rmc_tools import BLACK, BLUE, GRAY, STUDY_DIR, combine_module, save, setup_style


def arrays(mc, hist, grid):
    _, values, variances = mc.hist.arrays(mc.rebin_to(hist, grid))
    return values, variances


def with_empty_errors(values, variances):
    """Variances with the one-event weight squared in the empty bins."""
    total = values.sum()
    one_event = variances.sum() / total if total > 0. else 0.
    return np.where(values > 0., variances, one_event ** 2), one_event


def compare(centers, flat, flat_var, phys, phys_var, lo, hi):
    """Yields, ratio, and the absolute and shape chi2 of the bins in lo-hi. The variances are (variance of the
    histogram, variance with the empty-bin errors): the yield errors use the first, the chi2 the second."""
    (flat_var, flat_var_chi2), (phys_var, phys_var_chi2) = flat_var, phys_var
    m = (centers > lo) & (centers < hi)
    f, p = flat[m].sum(), phys[m].sum()
    df, dp = np.sqrt(flat_var[m].sum()), np.sqrt(phys_var[m].sum())
    flat_var, phys_var = flat_var_chi2, phys_var_chi2
    use = m & ((flat > 0.) | (phys > 0.))
    out = {"lo": lo, "hi": hi, "flat": f, "flat_err": df, "physical": p, "physical_err": dp, "nbins": int(use.sum())}
    if f <= 0. or p <= 0.:
        return out
    out["ratio"] = f / p
    out["ratio_err"] = f / p * np.hypot(df / f, dp / p)
    out["chi2_abs"] = float(np.sum((flat[use] - phys[use]) ** 2 / (flat_var[use] + phys_var[use])))
    a, b = flat / f, phys / p
    out["chi2_shape"] = float(np.sum((a[use] - b[use]) ** 2 / (flat_var[use] / f ** 2 + phys_var[use] / p ** 2)))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-s", "--set", type=int, default=79, help="selection set (default: %(default)s)")
    parser.add_argument("--range", type=float, nargs=2, default=(94., 110.), metavar=("LO", "HI"),
                        help="momentum range (default: %(default)s)")
    parser.add_argument("--bin-width", type=float, default=0.4, help="bin width, a multiple of 0.1 MeV/c "
                                                                     "(default: %(default)s)")
    parser.add_argument("--split", type=float, nargs="*", default=(96., 100.),
                        help="edges splitting the range into the compared sub-ranges (default: %(default)s)")
    parser.add_argument("--one-n-max", type=float, default=96.,
                        help="momentum below which the 1n sample contributes (default: %(default)s)")
    parser.add_argument("--2bb", dest="two_bb", action="store_true", help="the 2BB-weighted inputs (m2)")
    parser.add_argument("--hist-path", default=None, help="histogram directory (default: CONVANA_HIST_PATH, or the "
                                                          "analysis histogram directory)")
    args = parser.parse_args()

    bm = combine_module("build_model")   # mu2ecombine, found as the analysis finds it
    sm = combine_module("samples")
    mc = bm.mc
    exposure = sm.Exposure("run1a", two_bb=args.two_bb)
    path = f"trk_{args.set}/obs"
    flat_sample = sm.make_samples(exposure, args.hist_path, rmc_flat=True)["rmc_ext"]
    physical = sm.make_samples(exposure, args.hist_path, rmc_flat=False)
    lo, hi = args.range
    grid = np.round(np.arange(lo, hi + args.bin_width / 2, args.bin_width), 6)
    centers = 0.5 * (grid[1:] + grid[:-1])

    flat, flat_var = arrays(mc, flat_sample.hist(path), grid)
    v0, var0 = arrays(mc, physical["rmc_ext_0n"].hist(path), grid)
    v1, var1 = arrays(mc, physical["rmc_ext_1n"].hist(path), grid)
    phys, phys_var = v0 + v1, var0 + var1
    flat_var_e, flat_one = with_empty_errors(flat, flat_var)
    phys_var_e, phys_one = with_empty_errors(phys, phys_var)
    print(f"Set {args.set}, {lo:g}-{hi:g} MeV/c, Run 1A{' 2BB' if args.two_bb else ''}: flat {flat_sample.name}, "
          f"physical {physical['rmc_ext_0n'].name} + {physical['rmc_ext_1n'].name}")
    print(f"  one-event weights: flat {flat_one:.3g}, physical {phys_one:.3g}")

    low = centers < args.one_n_max
    one_n_missing = bool(v0[low].sum() > 0. and v1[low].sum() <= 0.)
    if one_n_missing:
        print(f"  WARNING: the 1n sample has no entries below {args.one_n_max:g} MeV/c while the 0n sample has: the "
              "physical prediction there is 0n only (remake the 1n histograms)")

    edges = sorted({lo, hi, *[x for x in args.split if lo < x < hi]})
    results = []
    for a, b in zip(edges[:-1], edges[1:]):
        r = compare(centers, flat, (flat_var, flat_var_e), phys, (phys_var, phys_var_e), a, b)
        results.append(r)
        if "ratio" not in r:
            print(f"  {a:g}-{b:g}: flat {r['flat']:.4g}, physical {r['physical']:.4g} (no ratio)")
            continue
        note = " (physical: 0n only)" if one_n_missing and a < args.one_n_max else ""
        print(f"  {a:g}-{b:g}: flat {r['flat']:.4g} +- {r['flat_err']:.2g}, physical {r['physical']:.4g} +- "
              f"{r['physical_err']:.2g}, ratio {r['ratio']:.3f} +- {r['ratio_err']:.3f}; chi2 absolute "
              f"{r['chi2_abs']:.1f}/{r['nbins']}, shape {r['chi2_shape']:.1f}/{r['nbins'] - 1}{note}")

    tag = f"rmc_sample_comparison_{args.set}"
    out_dir = STUDY_DIR / "outputs"
    out_dir.mkdir(exist_ok=True)
    with open(out_dir / f"{tag}.json", "w") as f:
        json.dump({"set": args.set, "flat": flat_sample.name, "physical": [physical["rmc_ext_0n"].name,
                   physical["rmc_ext_1n"].name], "one_event_weight": {"flat": flat_one, "physical": phys_one},
                   "one_n_missing_below": args.one_n_max if one_n_missing else None, "ranges": results}, f,
                  indent=1)
    print(f">>> Wrote {out_dir / tag}.json")

    plt = setup_style()
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(6.4, 6.4), gridspec_kw={"hspace": 0.06,
                                                                                 "height_ratios": (3, 1.3)})
    half = args.bin_width / 2
    for values, variances, color, marker, label in (
            (phys, phys_var, BLACK, "o", "Physical RMC (0n + 1n samples)"),
            (flat, flat_var, BLUE, "s", "Flat photon sample, weighted")):
        shown = values > 0.
        axes[0].errorbar(centers[shown], values[shown], np.sqrt(variances[shown]), xerr=half, fmt=marker, ms=3,
                         color=color, label=label)
    axes[0].set_yscale("log")
    axes[0].set_ylabel(f"Events / {args.bin_width:g} MeV/$c$ (Run 1A)")
    axes[0].legend(fontsize=10)
    both = (flat > 0.) & (phys > 0.)
    ratio = flat[both] / phys[both]
    ratio_err = ratio * np.sqrt(flat_var[both] / flat[both] ** 2 + phys_var[both] / phys[both] ** 2)
    axes[1].errorbar(centers[both], ratio, ratio_err, xerr=half, fmt="o", ms=3, color=BLUE)
    axes[1].axhline(1., color=GRAY, lw=1)
    axes[1].set_ylim(0., 2.)
    axes[1].set_ylabel("Flat / physical")
    axes[1].set_xlabel(r"Momentum (MeV/$c$)")
    channel = bm.channel_edges(bm.Region("mumem", args.set))
    for ax in axes:
        ax.axvline(channel[0], color=GRAY, ls="--", lw=1)
        if one_n_missing:
            ax.axvspan(lo, args.one_n_max, color=GRAY, alpha=0.2, lw=0)
    if one_n_missing:
        axes[0].text(lo + 0.1, axes[0].get_ylim()[0] * 3., "physical: 0n only", fontsize=9)
    axes[0].set_title(f"Set {args.set}, external RMC", fontsize=12, loc="right")
    save(fig, tag, label_axes=[axes[0]], subdir="sample_comparison")


if __name__ == "__main__":
    main()
