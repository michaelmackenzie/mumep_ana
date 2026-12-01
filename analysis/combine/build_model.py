#! /usr/bin/env python3
"""Build the mu- --> e- / mu- --> e+ Combine model of a list of selection sets with mu2ecombine.

    python3 build_model.py -p mumep -s "40" [-c "1000 4000"] [-t <tag>] [options]

Writes models/<process>_<sets>[_cr<offset>...][_<tag>]/ (or --output): the shape model (combined.txt, a card per
channel, shapes/, model.json, commands.sh, figures/) and the cut-and-count model in cc/ (counting cards without shapes:
the shape uncertainties become rate uncertainties in the window, and the signal efficiency is the window's). Run
Combine on the cards directly, e.g. with the commands in commands.sh. Every channel of the shape model is written as a
RooWorkspace on its observable obs_<set>, so any model of the same channels (templates, functions, envelope) can
generate the data another fits.

--only PROCESS builds and fits only that process (to develop or debug its shape), draws it to <output>/debug/, and
exits without writing a model.

--range LO HI restricts the signal-region channels to a momentum range, keeping the full-range shapes of the MC
processes bin by bin (an envelope is fit to the data in the range); see sensitivity_vs_fit_range.py.

Channels: set_<S> for each selection set S, and cr<O>_<S> for each control region offset O (set S + O). The offsets
are the region flags of Mu2eEvtAna's ConvAna: 1000 inverted CRV veto, 2000 inverted time cut, 4000 charge-inverted.
They combine, e.g. 3000. A charge-inverted region has no signal, gets DIO only for e- tracks, and models both RMC
sources. Process and nuisance names are shared by all channels, so the control regions constrain them.

Process shapes (the default PDF type 'auto', see --functions and the FIT_* environment overrides below):
  signal      the MC histogram (--functions: a double-sided Crystal Ball fit, up to 107 / 97 MeV/c)
  dio         the MC histogram, with the tail above 102 MeV/c replaced by the generated spectrum convolved with
              the momentum response (set 10)
  cosmic      Chebychev (2 coefficients) fit to the set plus its CRV-tagged version (set + 1000); rate from the set
  pbar, rpc   Chebychev fits (pbar, rpc_ext: 1 coefficient; rpc_int: 2)
  rmc         mu- --> e+: exp(quadratic), i.e. a broad Gaussian (1n), and a Gaussian + linear polynomial (0n); mu- --> e-:
              RMC_SHAPES[RMC_SHAPE] (FIT_RMC_SHAPE): N (kmax - p)^alpha (endpoint, default), or endpoint1,
              exp_poly2, exp_poly3, fit from RMC_SHAPE_MIN
  A non-RMC background filling less than 75% of the bins is modeled as uniform.

--rmc-flat (or CONVANA_RMC_FLAT=1) models the external RMC with the flat photon sample, weighted to the 0 + 1 knockout
phase-space spectrum (samples.RMC_FLAT): one rmc_ext process in place of rmc_ext_0n and rmc_ext_1n. The sample has no
photon spectrum variations, so RMCPower and RMCEndpoint then only apply to the internal 0n RMC.

RMC with a charge-inverted control region (offset 4000): the control region measures the RMC, so its rate floats
(rmcNorm, a free scale of every RMC process in every channel, in place of rmcN and lumi), and its photon spectrum power
(RMCPower, shape only) has a flat prior. intN keeps the internal/external ratio. Without one, the RMC rate has the
rmcN prior and no power uncertainty (--rmc-power sets the power treatment explicitly). Fitted shapes are used as binned
  templates; with --functions they enter the workspace as the fitted PDFs.

Environment (defaults of the options, as used by the macro-based workflow):
  CONVANA_HIST_PATH  histogram directory          CONVANA_HIST_PDFS=0  --functions
  CONVANA_USE_ENV=1  --envelope                   CONVANA_USE_2BB=1    --2bb
  FIT_PDF_TYPE[_<COMP>]      auto, analytic (auto without the uniform fallback), hist, uniform, polyN, cb
  FIT_TAIL_MODEL[_DIO]       convolution (default) or none
  FIT_SHAPE_SETS[_<COMP>]    comma-separated sets whose summed histograms give the shape (the rate stays the set's)
  FIT_CONTROL_SETS[_COSMIC]  sets added to the cosmic shape fit (default: set + 1000)
  FIT_RMC_SHAPE              the mu- --> e- RMC shape model of RMC_SHAPES: endpoint (default, RMC_SHAPE), endpoint1,
                             exp_poly2, exp_poly3
  FIT_SHAPE_RANGE[_<COMP>]   "LO,HI": momentum range of a fitted shape in the signal, CRV- and time-inverted channels
                             (default: the channel range; for the mu- --> e- RMC, 92 MeV/c to the channel's upper
                             edge, see RMC_SHAPE_MIN; "none" for the channel range). It may extend beyond the channel, in whole bins: the
                             function is fit over LO-HI, then truncated to the channel (normalized there), and the
                             rate stays the channel's; e.g. FIT_SHAPE_RANGE_RMC_EXT="97,110" for mumem. Not for
                             templates or Chebychev shapes (cosmic, pbar, rpc), which map the range onto [-1, 1].
                             The shape sets must populate the wider range: most signal-region sets cut on the
                             channel momentum (set 20: p > 100), so take the shape from a set without that cut, e.g.
                             FIT_SHAPE_SETS_RMC_EXT=10 (set 20 without its 100-110 window) for set 20
  FIT_CI_SHAPE_RANGE[_<COMP>] the same for the charge-inverted channels
  <COMP>: SIGNAL DIO COSMIC RPC_EXT RPC_INT PBAR RMC_EXT RMC_INT, and RMC_EXT_0N ... RMC_INT_1N for mu- --> e+
"""

import argparse
import copy
import glob
import json
import os
import re
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def import_mu2ecombine():
    """mu2ecombine from PYTHONPATH, $MU2ECOMBINE_DIR, or a Mu2eEvtAna clone next to this repository."""
    try:
        import mu2ecombine
        return mu2ecombine
    except ImportError:
        pass
    candidates = [os.environ.get("MU2ECOMBINE_DIR", ""),
                  os.path.normpath(os.path.join(HERE, "..", "..", "..", "Mu2eEvtAna", "combine"))]
    for path in candidates:
        if path and os.path.isdir(os.path.join(path, "mu2ecombine")):
            sys.path.insert(0, path)
            import mu2ecombine
            return mu2ecombine
    sys.exit("build_model.py: mu2ecombine not found. Add <Mu2eEvtAna>/combine to PYTHONPATH or set MU2ECOMBINE_DIR")


mc = import_mu2ecombine()
import ROOT  # noqa: E402  (after mu2ecombine, which may extend sys.path)

from samples import REDUCED_TRACKER, RMC_FLAT, TARGETS, Exposure, make_samples, rate_uncertainties, use_rmc_flat  # noqa: E402

ROOT.gROOT.SetBatch(True)

#----------------------------------------------------------------------------------------------------------------------
# Regions

CRV_INVERTED, TIME_INVERTED, CHARGE_INVERTED = 1000, 2000, 4000
BIN_WIDTH = 0.2
FIT_RANGE = {"mumem": (100., 110.), "mumep": (87., 97.)}
FIT_RANGE_CHARGE_INVERTED = {"mumem": (95., 105.), "mumep": (87., 97.)}
BLIND = {"mumem": (102., 105.5), "mumep": (90., 93.)}   # excluded from the envelope fits
SIGNAL_FIT_MAX = {"mumem": 107., "mumep": 97.}
# mu- --> e- RMC shape: by default fit from 92 MeV/c to the channel's upper edge, where the falling spectrum is well
# populated, then truncated to the channel (100-110), instead of fitting the few filled bins above 100 MeV/c. It applies
# to the signal, CRV- and time-inverted channels (charge-inverted channels select e+ tracks and keep their range).
# FIT_SHAPE_RANGE[_RMC_EXT] overrides it ("none": the channel range)
RMC_KMAX = (102., 100., 120.)  # mu- --> e- RMC power law endpoint (MeV/c): (start, lo, hi)
# 92, not lower: below ~91 MeV/c the flat photon sample's set-79 yield is dominated by a few pileup DIO tracks carrying
# the flat photon's spectrum weight (studies/eminus_rmc README)
RMC_SHAPE_MIN = {"mumem": 98.}
# Sets that cut at the channel's lower momentum edge take a default (RMC) shape range from their base selection without
# that cut, with the same region offset: set 20 is set 10 with 100 < p < 110 (Mu2eEvtAna ConvAna). Others (e.g. 75)
# populate 97-100 themselves
UNCUT_SHAPE_SETS = {20: 10}
DIO_TAIL_START = 102.
SPARSE_FRACTION = 0.75
COSMIC_CR_RATIO = {True: 754., False: 471.}  # CRV-tagged / vetoed cosmic yield, e- / e+ tracks
# RMC samples with the Mu2eEvtAna photon spectrum variations, the 0 neutron knockout samples:
#   RMCPower     x(1-x)^n with n = 2 +- 0.5
#   RMCEndpoint  the endpoint kmax = 101.866 MeV lowered by 0.5 MeV (down); up is the nominal, as the endpoint cannot
#                move higher, so theta <= 0 is its physical range
# Both are shape-only uncertainties: their up/down templates keep each process's nominal yield in every channel, so
# they are separate from the RMC rate
RMC_POWER_SAMPLES = {"mumem": ("rmc_ext", "rmc_int"), "mumep": ("rmc_ext_0n", "rmc_int_0n")}


class Region:
    def __init__(self, process, selection):
        self.selection = selection
        self.base = selection % 1000
        flags = selection // 1000
        self.crv_inverted = bool(flags & (CRV_INVERTED // 1000))
        self.time_inverted = bool(flags & (TIME_INVERTED // 1000))
        self.charge_inverted = bool(flags & (CHARGE_INVERTED // 1000))
        self.negative_tracks = (process == "mumem") != self.charge_inverted
        self.has_signal = not self.charge_inverted
        ranges = FIT_RANGE_CHARGE_INVERTED if self.charge_inverted else FIT_RANGE
        self.xmin, self.xmax = ranges[process]

    @property
    def is_control(self):
        return self.crv_inverted or self.time_inverted or self.charge_inverted


TITLES = {"signal": {"mumem": "#mu^{-}#rightarrowe^{-}", "mumep": "#mu^{-}#rightarrowe^{+}"}, "dio": "DIO",
          "cosmic": "Cosmic ray", "pbar": "Antiproton", "rpc_ext": "RPC (external)", "rpc_int": "RPC (internal)",
          "rmc_ext": "RMC (external)", "rmc_int": "RMC (internal)", "rmc_ext_0n": "RMC (0n-ext)",
          "rmc_ext_1n": "RMC (1n-ext)", "rmc_int_0n": "RMC (0n-int)", "rmc_int_1n": "RMC (1n-int)",
          "env": "Background envelope"}


def title(process, component):
    t = TITLES.get(component, component)
    return t[process] if isinstance(t, dict) else t


def color(component):
    """The figure color of a component, as in the stack plots (analysis/datasets.C set_style); None for the
    figure palette."""
    colors = {"signal": ROOT.kBlue, "dio": ROOT.kMagenta - 10, "cosmic": ROOT.kAzure - 4, "pbar": ROOT.kMagenta - 3,
              "rpc_ext": ROOT.kGreen - 6, "rpc_int": ROOT.kGreen - 9, "rmc_ext": ROOT.kRed - 7,
              "rmc_ext_0n": ROOT.kRed - 7, "rmc_ext_1n": ROOT.kRed - 5, "rmc_int": ROOT.kRed - 9,
              "rmc_int_0n": ROOT.kRed - 9, "rmc_int_1n": ROOT.kRed - 8}
    return colors.get(component)


def background_components(process, region, rmc_flat=False):
    """Background processes of a region; the backgrounds follow the charge of the selected tracks. rmc_flat: the
    external RMC is one process (rmc_ext), from the flat photon sample."""
    comps = ["dio"] if region.negative_tracks else []
    comps += ["cosmic", "rpc_ext", "rpc_int", "pbar"]
    if process == "mumep":
        comps += (["rmc_ext"] if rmc_flat else ["rmc_ext_0n", "rmc_ext_1n"]) + ["rmc_int_0n", "rmc_int_1n"]
    else:
        comps += ["rmc_ext"] + (["rmc_int"] if region.charge_inverted else [])
    return comps


#----------------------------------------------------------------------------------------------------------------------
# Configuration from the environment

def env_flag(name, default):
    value = os.environ.get(name)
    if value is None:
        return default
    if value.lower() in ("1", "true", "yes"):
        return True
    if value.lower() in ("0", "false", "no"):
        return False
    print(f"build_model.py: unrecognized value {name}={value}, using {default}")
    return default


def env_setting(prefix, component, default=""):
    """FIT_<prefix>_<COMPONENT>, else FIT_<prefix>, else the default."""
    return (os.environ.get(f"FIT_{prefix}_{component.upper()}") or os.environ.get(f"FIT_{prefix}") or default).strip()


def env_sets(prefix, component):
    value = env_setting(prefix, component)
    return [int(s) for s in value.replace(",", " ").split()] if value else []


#----------------------------------------------------------------------------------------------------------------------
# Shapes

KEEP = []  # RooFit objects built here must outlive the model


def filled_fraction(h, edges):
    _, values, _ = mc.hist.arrays(mc.rebin_to(h, edges))
    return np.count_nonzero(values > 0.) / len(values)


#----------------------------------------------------------------------------------------------------------------------
# mu- --> e- RMC shape models. Each builder returns a RooAbsPdf on obs, with its parameters named <name>_<parameter>,
# or a predefined mu2ecombine function (name, order[, {parameter: setting}]). fit_lo is the low edge of the shape fit.
# The model uses RMC_SHAPE (FIT_RMC_SHAPE overrides it); studies/eminus_rmc/make_rmc_fit_range_scan.py compares them.
# To test another form, add a builder and an RMC_SHAPES entry.

def rmc_shape_endpoint(obs, name, region, fit_lo):
    """N (kmax - p)^alpha with the endpoint kmax (e0) floating: the reconstructed spectrum ends inside the range
    (~101.6 MeV/c), below mu2ecombine's default e0 range (above the top of the fit range)."""
    return ("endpoint", 0, {"e0": RMC_KMAX})


def predefined_shape(function, order, params=None):
    """A builder of a predefined mu2ecombine function (pdfs.make_pdf), built on the observable widened to the fit range
    by mu2ecombine.Fit, so its parameters are relative to the fit range."""
    return lambda obs, name, region, fit_lo: (function, order, params)


# exp(polynomial) coefficients: the spectrum falls ~7 decades between 92 and 102 MeV/c, beyond mu2ecombine's default
# +-20 once the curvature is negative; start from a steep, concave fall
EXP_POLY_PARAMS = {"c1": (-10., -100., 100.), "c2": (-5., -100., 100.), "c3": (0., -100., 100.)}
KMAX_LABEL, ALPHA_LABEL = r"$k_{\rm max}$ (MeV/$c$)", r"$\alpha$"

# name: (builder, ((fitted parameter, label), ...)); the labels are matplotlib math text. The candidates follow the
# e+ channel: its 0n RMC uses endpoint (order 1) and its 1n RMC exp_poly (order 2), and its data-driven envelopes
# accept exp_poly (orders 2-3) and endpoint (order 0) for the RMC-dominated spectrum.
RMC_SHAPES = {
    "endpoint":  (rmc_shape_endpoint, (("e0", KMAX_LABEL), ("a", ALPHA_LABEL))),
    "endpoint1": (predefined_shape("endpoint", 1, {"e0": RMC_KMAX}),
                  (("e0", KMAX_LABEL), ("a", ALPHA_LABEL), ("c1", r"$c_1$"))),
    "exp_poly2": (predefined_shape("exp_poly", 2, {k: EXP_POLY_PARAMS[k] for k in ("c1", "c2")}),
                  (("c1", r"$c_1$"), ("c2", r"$c_2$"))),
    "exp_poly3": (predefined_shape("exp_poly", 3, EXP_POLY_PARAMS),
                  (("c1", r"$c_1$"), ("c2", r"$c_2$"), ("c3", r"$c_3$"))),
}
RMC_SHAPE = "endpoint"


def rmc_shape_name():
    """The mu- --> e- RMC shape model: FIT_RMC_SHAPE, else RMC_SHAPE."""
    name = (os.environ.get("FIT_RMC_SHAPE") or RMC_SHAPE).strip()
    if name not in RMC_SHAPES:
        sys.exit(f"build_model.py: unknown RMC shape '{name}' (FIT_RMC_SHAPE; available: {', '.join(RMC_SHAPES)})")
    return name


def analytic_pdf(process, component, region, obs, name, fit_lo=None):
    """The analytic shape of a background: a RooAbsPdf on obs, or (predefined mu2ecombine function, order[, params]).
    fit_lo: the low edge of the shape fit (default: the channel's)."""
    if component == "cosmic":
        return ("chebychev", 2)
    if component in ("pbar", "rpc_ext"):
        return ("chebychev", 1)
    if component == "rpc_int":
        return ("chebychev", 2)
    if component.startswith("rmc"):
        if process == "mumep":
            if component.endswith("_1n"):
                # a broad Gaussian peaking below the range, as exp(quadratic): the fit lands far in the tail, where
                # Gaussian bin integrals (erf differences) lose all precision
                return ("exp_poly", 2)
            # 0n (and rmc_ext of the flat sample, 0n + 1n): the spectrum falling to its endpoint, (e0 - p)^a (1 + c1 t). It fits as well as the earlier broad
            # Gaussian plus linear term (4 parameters, whose width sat at its lower bound and whose fits landed in
            # different minima for nearly identical selections), with stable parameters away from their limits
            return ("endpoint", 1)

        builder, _ = RMC_SHAPES[rmc_shape_name()]
        return builder(obs, name, region, region.xmin if fit_lo is None else fit_lo)
    return None


def shape_fit_range(process, region, component):
    """((lo, hi) or None for the channel range, explicit) of a component's shape fit in a region: FIT_SHAPE_RANGE[_<COMP>]
    (FIT_CI_SHAPE_RANGE[_<COMP>] for charge-inverted channels) if set (explicit), else the default: RMC_SHAPE_MIN to the
    channel's upper edge for the mu- --> e- RMC outside the charge-inverted channels, and the channel range otherwise."""
    prefix = "CI_SHAPE_RANGE" if region.charge_inverted else "SHAPE_RANGE"
    value = env_setting(prefix, component)
    if not value:
        if process in RMC_SHAPE_MIN and component.startswith("rmc") and not region.charge_inverted \
           and RMC_SHAPE_MIN[process] < region.xmin:
            return (RMC_SHAPE_MIN[process], region.xmax), False
        return None, False
    if value.lower() == "none":
        return None, True
    try:
        lo, hi = (float(x) for x in value.replace(",", " ").split())
    except ValueError:
        sys.exit(f"build_model.py: FIT_{prefix}[_{component.upper()}]='{value}' is not 'LO,HI'")
    if lo >= hi:
        sys.exit(f"build_model.py: FIT_{prefix}[_{component.upper()}]: empty range {lo:g}-{hi:g}")
    return (lo, hi), True


def shape_edges(edges, shape_range):
    """The channel bin edges extended by bins of BIN_WIDTH to cover a shape fit range reaching beyond the channel."""
    if shape_range is None:
        return edges
    lo, hi = min(shape_range[0], edges[0]), max(shape_range[1], edges[-1])
    out = np.round(np.arange(lo, hi + BIN_WIDTH / 2, BIN_WIDTH), 6)
    if not all(np.isclose(out, x).any() for x in edges) or not np.isclose(out[-1], hi):
        sys.exit(f"build_model.py: shape range {shape_range[0]:g}-{shape_range[1]:g} is not aligned with the "
                 f"{BIN_WIDTH:g} MeV/c bins of the channel {edges[0]:g}-{edges[-1]:g}")
    return out


SHAPE_RANGES = {}  # {(channel, component): (lo, hi, explicit)}: the fitted shapes with a shape fit range
SHAPE_FALLBACKS = {}  # {(channel, component): (lo, hi, reason)}: default shape ranges that could not be used


def plot_shape_range(args, channel, component, hist, shape_range, edges, reason):
    """<output>/figures/<channel>_<component>_shape_range[_log].png: the MC shape histogram over a default shape range
    that could not be used, with the channel edges dashed and the reason, so the fallback shows in the figures."""
    figdir = os.path.join(args.output, "figures")
    os.makedirs(figdir, exist_ok=True)
    keep = []
    for logy in (False, True):
        c = ROOT.TCanvas(f"c_{channel}_{component}_range{int(logy)}", "", 900, 700)
        h = mc.hist.copy(hist)
        h.SetDirectory(0)
        h.SetTitle(f"{title(args.process, component)} ({channel}): default shape range {shape_range[0]:g}-"
                   f"{shape_range[1]:g} MeV/c NOT used;Momentum (MeV/c);Events / {BIN_WIDTH:g} MeV/c")
        h.SetMarkerStyle(20)
        h.SetLineColor(ROOT.kBlack)
        ymax = max(h.GetMaximum(), 1e-9)
        h.SetMaximum(ymax * (30. if logy else 1.4))
        h.SetMinimum(ymax * 1e-4 if logy else 0.)
        h.Draw("E")
        for x in (edges[0], edges[-1]):
            if hist.GetXaxis().GetXmin() < x < hist.GetXaxis().GetXmax():
                line = ROOT.TLine(float(x), h.GetMinimum(), float(x), h.GetMaximum())
                line.SetLineStyle(2)
                line.SetLineWidth(2)
                line.Draw()
                keep.append(line)
        text = ROOT.TLatex()
        text.SetNDC()
        text.SetTextSize(0.028)
        text.SetTextColor(ROOT.kRed + 1)
        for i, line in enumerate([reason[k:k + 95] for k in range(0, len(reason), 95)][:4]):
            text.DrawLatex(0.13, 0.85 - 0.035 * i, line)
        text.DrawLatex(0.13, 0.85 - 0.035 * 4, f"The shape is fit in the channel range {edges[0]:g}-{edges[-1]:g} only")
        c.SetLogy(logy)
        c.SaveAs(os.path.join(figdir, f"{channel}_{component}_shape_range{'_log' if logy else ''}.png"))
        c.Close()
        keep.append(h)


def fit_shape(function, fit_hists, rate, binned, fit_range=None):
    """A Fit of a RooAbsPdf, or of a predefined function given as (name, order[, {parameter: setting}]), with a setting
    a fixed value or (start, lo, hi) (mu2ecombine.pdfs)."""
    if isinstance(function, tuple):
        name, order, params = (*function, None) if len(function) == 2 else function
        return mc.Fit(name, fit_hists, rate=rate, order=order, params=params, binned=binned, fit_range=fit_range)
    return mc.Fit(function, fit_hists, rate=rate, binned=binned, fit_range=fit_range)


def component_shape(args, samples, region, component, edges, obs, channel):
    """(shape, rate histogram) of one process in one channel, or None if it has no expected events. A fitted shape
    uses the component's shape fit range (shape_fit_range), by default the channel range."""
    shape_range, explicit = shape_fit_range(args.process, region, component)
    state = {"range": shape_range}   # None if a default range falls back to the channel range
    result = _component_shape(args, samples, region, component, edges, obs, channel, shape_range, explicit, state)
    shape_range = state["range"]
    if "fallback" in state and result is not None:
        lo, hi, reason, wide = state["fallback"]
        SHAPE_FALLBACKS[(channel, component)] = (lo, hi, reason)
        if args.plots:
            plot_shape_range(args, channel, component, wide, (lo, hi), edges, reason)
    if result is not None and shape_range is not None and "variation_sets" in state:
        result[0].variation_sets = state["variation_sets"]
    if shape_range is not None and result is not None:
        label = f"{channel}/{component}"
        if isinstance(result[0], mc.Fit):
            SHAPE_RANGES[(channel, component)] = (*shape_range, explicit)
            print(f"  {label}: shape fit in {shape_range[0]:g}-{shape_range[1]:g} MeV/c"
                  f"{'' if explicit else ' (default)'}, truncated to the channel {region.xmin:g}-{region.xmax:g}")
        else:
            print(f"  {label}: WARNING: shape range {shape_range[0]:g}-{shape_range[1]:g} ignored: the shape is a "
                  "template, not a fit")
    return result


def _component_shape(args, samples, region, component, edges, obs, channel, shape_range, explicit, state):
    process, sel = args.process, region.selection
    key = args.process if component == "signal" else component
    hist = lambda s, var="obs": samples[key].hist(f"trk_{s}/{var}")
    in_channel = lambda s: mc.rebin_to(hist(s), edges)
    wide_edges = shape_edges(edges, shape_range)
    in_shape = lambda s: mc.rebin_to(hist(s), wide_edges)
    h = in_channel(sel)
    rate_hist = h
    label = f"{channel}/{component}"

    # shape_hists: the shape histograms in the channel (templates); fit_hists: the same over the shape fit range (fits)
    shape_sets = env_sets("SHAPE_SETS", component)
    if not shape_sets and len(wide_edges) != len(edges) and wide_edges[0] < edges[0] \
       and region.base in UNCUT_SHAPE_SETS:
        # the set cuts at the channel's lower edge: the shape over the wider range from its base selection
        shape_sets = [UNCUT_SHAPE_SETS[region.base] + (sel - region.base)]
        print(f"  {label}: shape from set {shape_sets[0]} (set {sel} without its momentum window)")
    shape_hists = [in_channel(s) for s in shape_sets] if shape_sets else [h]
    fit_hists = [in_shape(s) for s in (shape_sets or [sel])]
    if component == "cosmic":
        control_sets = env_sets("CONTROL_SETS", component)
        if not control_sets and not region.crv_inverted:
            control_sets = [sel + CRV_INVERTED]
        shape_hists = shape_hists + [in_channel(s) for s in control_sets]
        fit_hists = fit_hists + [in_shape(s) for s in control_sets]
    if len(wide_edges) != len(edges):
        # the shape sets must populate the range beyond the channel: a set with a momentum cut at the channel edge
        # (e.g. set 20, p > 100) leaves it empty, and the fit there is meaningless
        outside = sum(mc.hist.integral(x) for x in fit_hists) - sum(mc.hist.integral(mc.rebin_to(x, edges))
                                                                    for x in fit_hists)
        if outside <= 0. and not explicit:
            reason = (f"the shape sets {shape_sets or [sel]} have no MC entries in {wide_edges[0]:g}-{edges[0]:g} "
                      f"(made before the set's momentum cut was lowered, or a set cut at the channel edge: remake the "
                      f"histograms or set FIT_SHAPE_SETS_{component.upper()})")
            print(f"  {label}: WARNING: default shape range {shape_range[0]:g}-{shape_range[1]:g} not used: {reason}; "
                  "the shape is fit in the channel range only")
            state["range"] = None
            state["fallback"] = (*shape_range, reason, mc.total(fit_hists))
            return _component_shape(args, samples, region, component, edges, obs, channel, None, True, state)
        if outside <= 0.:
            sys.exit(f"build_model.py: {label}: the shape sets {shape_sets or [sel]} have no entries in the shape "
                     f"range {shape_range[0]:g}-{shape_range[1]:g} beyond the channel {edges[0]:g}-{edges[-1]:g}: "
                     "take the shape from sets without the channel's momentum cut (FIT_SHAPE_SETS_<COMP>)")
        # a fitted shape is refit to its spectrum variations over the shape range: they come from the shape sets
        variation_sets = shape_sets or [sel]
        missing = []
        for name, _ in spectrum_variations(args, component):
            for s in variation_sets:
                try:
                    up, down = rmc_spectrum_variation(samples[key], name, s)
                except Exception:
                    missing.append(f"{name} (set {s}: no histograms)")
                    continue
                if any(mc.hist.integral(mc.rebin_to(x, wide_edges)) <= mc.hist.integral(mc.rebin_to(x, edges))
                       for x in (up, down)):
                    missing.append(f"{name} (set {s}: empty beyond the channel)")
        if missing:
            message = (f"the spectrum variations {', '.join(missing)} don't cover the shape range "
                       f"{shape_range[0]:g}-{shape_range[1]:g}")
            if explicit:
                sys.exit(f"build_model.py: {label}: {message}: use shape sets with them (FIT_SHAPE_SETS_"
                         f"{component.upper()}), or --rmc-power/--rmc-endpoint off")
            print(f"  {label}: WARNING: default shape range not used: {message}; the shape is fit in the channel "
                  "range only")
            state["range"] = None
            state["fallback"] = (*shape_range, message, mc.total(fit_hists))
            return _component_shape(args, samples, region, component, edges, obs, channel, None, True, state)
        state["variation_sets"] = variation_sets

    rate = mc.hist.integral(h)
    if component == "cosmic" and rate <= 0.:
        # no simulated cosmic rays pass the veto: the rate from the CRV-tagged region
        rate = sum(mc.hist.integral(x) for x in shape_hists[1:]) / COSMIC_CR_RATIO[
            region.negative_tracks]
        print(f"  {label}: no events in the set, rate {rate:.4g} from the CRV-tagged region")
    if rate <= 0.:
        print(f"  {label}: no expected events in {region.xmin:g}-{region.xmax:g}, not modeled")
        return None

    pdf_type = env_setting("PDF_TYPE", component, "auto").lower()
    binned = not args.functions

    if component == "signal":
        if not args.functions and pdf_type in ("auto", "analytic"):
            return mc.Template(h, shape=shape_hists), rate_hist
        if pdf_type in ("auto", "analytic", "cb"):
            return mc.Fit("dscb", fit_hists, rate=h, binned=binned,
                          fit_range=shape_range or (region.xmin, min(region.xmax, SIGNAL_FIT_MAX[process]))), \
                rate_hist
    if component == "dio":
        if env_setting("TAIL_MODEL", component, "convolution").lower() == "convolution" and \
           region.xmax > DIO_TAIL_START:
            reference = mc.convolved(hist(10, "MC_GenE"), hist(10, "dP"), edges)
            h = mc.replace_tail(h, DIO_TAIL_START, reference, rel_error=0.2)
            shape_hists = [h] if not shape_sets else shape_hists
            if shape_range is not None and pdf_type not in ("auto", "analytic"):
                sys.exit(f"build_model.py: {label}: a shape range needs FIT_TAIL_MODEL_DIO=none (the tail "
                         "replacement covers the channel only)")
            fit_hists = shape_hists
            rate_hist = h
        if pdf_type in ("auto", "analytic"):
            return mc.Template(h, shape=shape_hists), rate_hist

    rate_arg = h if component != "cosmic" or mc.hist.integral(h) > 0. else rate
    if pdf_type == "hist":
        if not isinstance(rate_arg, float):
            return mc.Template(h, shape=shape_hists), rate_hist
        return mc.Fit("uniform", fit_hists, rate=rate_arg, binned=binned, fit_range=shape_range), rate_hist
    if pdf_type == "uniform":
        return mc.Fit("uniform", fit_hists, rate=rate_arg, binned=binned, fit_range=shape_range), rate_hist
    if pdf_type.startswith("poly"):
        order = int(pdf_type[4:] or 1) + 1
        return mc.Fit("chebychev", fit_hists, rate=rate_arg, order=order, binned=binned, fit_range=shape_range), \
            rate_hist
    if pdf_type == "cb":
        return mc.Fit("dscb", fit_hists, rate=rate_arg, binned=binned, fit_range=shape_range), rate_hist
    if pdf_type not in ("auto", "analytic"):
        sys.exit(f"build_model.py: unknown PDF type '{pdf_type}' for {component}")

    if pdf_type == "auto" and not component.startswith("rmc") and filled_fraction(h, edges) < SPARSE_FRACTION:
        print(f"  {label}: only {filled_fraction(h, edges):.0%} of the bins are filled, using a uniform shape")
        return mc.Fit("uniform", fit_hists, rate=rate_arg, binned=binned, fit_range=shape_range), rate_hist
    function = analytic_pdf(process, component, region, obs, f"{channel}_{component}_shape",
                            fit_lo=shape_range[0] if shape_range else None)
    if function is None:
        return mc.Template(h, shape=shape_hists), rate_hist
    return fit_shape(function, fit_hists, rate_arg, binned, fit_range=shape_range), rate_hist


#----------------------------------------------------------------------------------------------------------------------
# Data

def data_hists(args, samples, regions):
    """{channel: TH1} for the --data / --data-model choice; channels missing from the dict use the Asimov data."""
    out = {}
    if args.data_model:
        info = json.load(open(os.path.join(args.data_model, "model.json")))
        for ch, region in regions.items():
            if ch not in info["channels"]:
                sys.exit(f"build_model.py: channel {ch} is not in the model {args.data_model}")
            out[ch] = model_data(args.data_model, ch, info["channels"][ch])
        return out
    if args.data in ("asimov",) or args.data.startswith("toy"):
        return out
    if args.data in ("mds3c", "mds3d"):
        for ch, region in regions.items():
            out[ch] = samples[f"data_{args.data}"].hist(f"trk_{region.selection}/obs")
        return out
    if ":" not in args.data:
        sys.exit(f"build_model.py: unknown --data '{args.data}' (asimov, toy[:seed], mds3c, mds3d, or "
                 "<file>:<histogram path>, where {set} is replaced by the channel's set)")
    path, name = args.data.split(":", 1)
    f = ROOT.TFile.Open(path)
    for ch, region in regions.items():
        h = f.Get(name.format(set=region.selection)) if f else None
        if not h:
            sys.exit(f"build_model.py: no histogram {name.format(set=region.selection)} in {path}")
        out[ch] = mc.hist.copy(h)
    return out


def model_data(model_dir, channel, info):
    """The data (data_obs) of a channel of a model written by mu2ecombine, as a TH1D."""
    path = os.path.join(model_dir, "shapes", f"{channel}.root")
    f = ROOT.TFile.Open(path)
    edges = np.array(info["observable"]["edges"])
    if info["mode"] == "binned":
        return mc.hist.copy(f.Get("data_obs"))
    data = f.Get("w").data(f"{channel}_data_obs")
    values = np.array([(data.get(i), data.weight())[1] for i in range(data.numEntries())])
    return mc.hist.make(edges, values, values, "data_obs")


#----------------------------------------------------------------------------------------------------------------------
# Model

def channel_name(region):
    offset = region.selection - region.base
    return f"set_{region.base}" if offset == 0 else f"cr{offset}_{region.base}"


def new_model(args, name):
    # workspaces on the channel observables even for template channels, so that every model of a channel (templates,
    # functions, envelope) can generate data for the others
    model = mc.Model(name, poi_range=tuple(args.poi_range), workspace=True)
    model.mc_stats(enabled=args.mc_stat)
    model.figure_label = getattr(args, "figure_label", None)
    return model


def figure_label(exposure):
    """The stack figure header, as the legacy Mu2e_lumi (analysis/tools/utilities.C): the Mu2e label, and the beam
    power, running time, and muon stops of the exposure."""
    duty_cycle = mc.mu2e_physics.duty_cycle_2bb if exposure.two_bb else mc.mu2e_physics.duty_cycle_1bb
    running = exposure.livetime / duty_cycle
    power = 8. * 1.602176634e-10 * exposure.npot / running / 1000.   # 8 GeV protons, kW
    days = running / 86400.
    period = f"{days / 365.:.0f} years" if days > 365. else f"{days:.0f} days"
    exponent = int(np.floor(np.log10(exposure.nmuons)))
    stops = f"{exposure.nmuons / 10 ** exponent:.1f} x 10^{{{exponent}}} muon stops"
    return "#bf{Mu2e} #it{Simulation}", f"{power:.3g} kW beam; {period} running; {stops}"


def spectrum_variations(args, component):
    """The RMC photon spectrum variations (RMCPower, RMCEndpoint) applied to a component's shape, with their
    treatments."""
    if component not in RMC_POWER_SAMPLES[args.process] or (args.rmc_flat and component == "rmc_ext"):
        return []
    return [(name, treatment) for name, treatment in (("RMCPower", args.rmc_power), ("RMCEndpoint", args.rmc_endpoint))
            if treatment != "off"]


def rmc_spectrum_variation(sample, name, selection):
    """(up, down) histograms of an RMC photon spectrum variation (RMCPower, RMCEndpoint) of a 0n RMC sample. Files made
    before Mu2eEvtAna fixed the RMCEndpoint type hold a copy of RMCPower in its place: those are refused."""
    up, down = sample.variation(name, selection)
    if name == "RMCEndpoint":
        p_up, p_down = sample.variation("RMCPower", selection)
        same = lambda a, b: all(a.GetBinContent(i) == b.GetBinContent(i) for i in range(a.GetNbinsX() + 2))
        if same(up, p_up) and same(down, p_down) and up.Integral() > 0:
            sys.exit(f"build_model.py: {sample.name}: the RMCEndpoint histograms of set {selection} are copies of "
                     "RMCPower: the file was made before the Mu2eEvtAna RMCEndpoint fix, remake it")
    return up, down


def check_rmc_flat_weights(sample, selection):
    """Refuse flat RMC photon events left without their spectrum weight in a set: weight 1, ~10^3 times the weighted
    events (the spectrum density is below 0.1 per MeV). Mu2eEvtAna finds the generated photon in the primary branch,
    or, in histograms made before it read that branch (2026-11-30), only through the tracks' MC ancestry."""
    h = sample.hist(f"evt_{selection}/event_weight_log")
    n = h.Integral(h.FindBin(-1.), h.GetNbinsX() + 1) / sample.weight if h.GetEntries() > 0 else 0.
    if n > 0.:
        sys.exit(f"build_model.py: {sample.name}: {n:.0f} events of set {selection} have no RMC spectrum weight "
                 "(weight > 0.1): remake it with Mu2eEvtAna reading the primary branch")


def common_terms(args, model, channels, processes):
    """Rate uncertainties, the mcstat group, and frozen yield scale factors (set them with --setParameters, e.g.
    yieldScale=2 or scale_dio=0.5)."""
    rate_uncertainties(model, rmc_floating=args.rmc_floating)
    for ch in channels:
        for p in processes:
            model.group("mcstat", f"mcstat_{ch}_{p}")
    model.rate_param("yieldScale", "*", range=(0., 100.))
    for p in sorted(processes):
        model.rate_param(f"scale_{p}", p, range=(0., 100.))


def channel_edges(region):
    return np.round(np.arange(region.xmin, region.xmax + BIN_WIDTH / 2, BIN_WIDTH), 6)


def define_model(args, samples, regions, data=None, envelope=True):
    """The mu2ecombine Model, and the rate histogram of each process, {channel: {process: TH1}}."""
    model = new_model(args, args.name)
    data = data or {}
    inputs = {}
    processes = set()
    for ch, region in regions.items():
        edges = channel_edges(region)
        obs = mc.observable(f"obs_{region.selection}", edges=edges, title="Momentum (MeV/c)")
        KEEP.append(obs)
        use_envelope = envelope and args.envelope and not region.is_control
        channel = model.channel(ch, obs, data=data.get(ch), blind=BLIND[args.process] if region.has_signal else None)
        print(f"Channel {ch}: set {region.selection}, {region.xmin:g}-{region.xmax:g} MeV/c")
        inputs[ch] = {}
        components = (["signal"] if region.has_signal else []) + background_components(args.process, region,
                                                                                         args.rmc_flat)
        for comp in components:
            result = component_shape(args, samples, region, comp, edges, obs, ch)
            if result is None:
                continue
            shape, inputs[ch][comp] = result
            if args.rmc_flat and comp == "rmc_ext":
                check_rmc_flat_weights(samples[comp], region.selection)
            if spectrum_variations(args, comp):
                variations = {}
                # a fitted shape is refit to the variations over its fit range, taken from its shape sets when the
                # range extends beyond the channel (shape only: their normalization doesn't matter)
                var_edges = shape.fit_edges(edges) if isinstance(shape, mc.Fit) else edges
                var_sets = getattr(shape, "variation_sets", [region.selection])
                for name, _ in spectrum_variations(args, comp):
                    pairs = [rmc_spectrum_variation(samples[comp], name, s) for s in var_sets]
                    up = mc.total([mc.rebin_to(u, var_edges) for u, _ in pairs])
                    down = mc.total([mc.rebin_to(d, var_edges) for _, d in pairs])
                    variations[name] = (up, down, "shape_only")
                if variations:
                    shape.variations = mc.shapes.as_variations(variations)
            channel.add(comp, shape, signal=comp == "signal", title=title(args.process, comp), color=color(comp))
            processes.add(comp)
        if use_envelope:
            # the envelope absorbs every MC background; it is only used where the signal is fit
            channel.add("env", mc.Envelope(absorbs="*"), title=title(args.process, "env"))
            processes.add("env")
    common_terms(args, model, regions, processes)
    if args.rmc_power == "free":
        model.unconstrained("RMCPower")
    if args.rmc_endpoint == "free":
        model.unconstrained("RMCEndpoint")
    return model, inputs


def narrowed_regions(args, regions):
    """The regions with the signal-region channels restricted to --range, moved to the nearest bin edges."""
    out = {}
    for ch, region in regions.items():
        narrow = copy.copy(region)
        if not region.is_control:
            edges = channel_edges(region)
            lo, hi = (float(edges[np.argmin(np.abs(edges - x))]) for x in args.range)
            if hi - lo < BIN_WIDTH - 1e-6:
                sys.exit(f"build_model.py: the range {args.range[0]:g}-{args.range[1]:g} is empty in channel {ch}")
            narrow.xmin, narrow.xmax = lo, hi
        out[ch] = narrow
    return out


def narrowed_model(args, full, inputs, regions):
    """The model on the narrowed regions, with the full-range model's shapes: each process is the full-range model's
    expectation in the bins inside the range, so only the range changes. The MC uncertainty of each bin is the
    relative uncertainty of the process's input histogram in that bin. An envelope is fit to the data in the range."""
    model = new_model(args, args.name)
    processes = set()
    narrow_inputs = {}
    for ch, r in full.items():
        region = regions[ch]
        edges = r.channel.edges
        lo = int(np.argmin(np.abs(edges - region.xmin)))
        hi = int(np.argmin(np.abs(edges - region.xmax)))
        sub = edges[lo:hi + 1]
        obs = mc.observable(f"obs_{region.selection}", edges=sub, title="Momentum (MeV/c)")
        KEEP.append(obs)
        data = None
        if r.data_source == "data":
            _, values, variances = mc.hist.arrays(r.data)
            data = mc.hist.make(sub, values[lo:hi], variances[lo:hi], "data_obs")
        channel = model.channel(ch, obs, data=data, blind=r.channel.blind)
        print(f"Channel {ch}: set {region.selection}, {region.xmin:g}-{region.xmax:g} MeV/c (full-range shapes)")
        narrow_inputs[ch] = {}
        for p in r.processes:
            values = r.expected[p][lo:hi]
            rel2 = np.zeros_like(values)
            if p in inputs[ch]:
                _, in_values, in_variances = mc.hist.arrays(inputs[ch][p])
                ok = in_values[lo:hi] > 0.
                rel2[ok] = in_variances[lo:hi][ok] / in_values[lo:hi][ok] ** 2
            h = mc.hist.make(sub, values, values ** 2 * rel2, p)
            if h.Integral() <= 0.:
                print(f"  {ch}/{p}: no expected events in {region.xmin:g}-{region.xmax:g}, not modeled")
                continue
            channel.add(p, h, signal=r.channel.processes[p].signal, title=r.channel.processes[p].title,
                        color=r.channel.processes[p].color)
            narrow_inputs[ch][p] = h
            processes.add(p)
        if args.envelope and not region.is_control:
            channel.add("env", mc.Envelope(absorbs="*"), title=title(args.process, "env"))
            processes.add("env")
    common_terms(args, model, full, processes)
    return model, narrow_inputs


def toy_data(args, samples, regions):
    """Background-only pseudo-data: the expected backgrounds (MC models, no envelope) Poisson-fluctuated per bin."""
    seed = int(args.data.split(":", 1)[1]) if ":" in args.data else 123456
    rng = np.random.default_rng(seed)
    model, _ = define_model(args, samples, regions, envelope=False)
    out = {}
    for ch, r in model.build().items():
        bkg = sum(r.expected[p] for p in r.expected if not r.channel.processes[p].signal)
        out[ch] = mc.hist.make(r.channel.edges, rng.poisson(bkg).astype(float), None, "data_obs")
        print(f"  {ch}: toy data (seed {seed}), {out[ch].Integral():.0f} events for {bkg.sum():.1f} expected")
    return out


def window(signal, background, optimize):
    """The bin range [lo, hi) maximizing S / sqrt(S + B), or the full range."""
    n = len(background)
    if not optimize:
        return 0, n
    best, best_value = (0, n), -1.
    s_cum = np.concatenate([[0.], np.cumsum(signal)])
    b_cum = np.concatenate([[0.], np.cumsum(background)])
    for lo in range(n):
        s = s_cum[lo + 1:] - s_cum[lo]
        b = b_cum[lo + 1:] - b_cum[lo]
        ok = (s > 0.) & (b > 0.)
        if not ok.any():
            continue
        value = np.where(ok, s / np.sqrt(np.where(ok, s + b, 1.)), -1.)
        i = int(np.argmax(value))
        if value[i] > best_value:
            best_value, best = value[i], (lo, lo + i + 1)
    return best


def window_kappas(r, p, lo, hi):
    """{nuisance: (k_up, k_down)}: the shape uncertainties of process p of a built channel as rate factors of the
    window [lo, hi), from the yields of its up/down templates (or of its fitted PDF at theta = +-1) in the window."""
    nominal = float(r.expected[p][lo:hi].sum())
    names = dict.fromkeys(e[0] for e in r.effects if e[2] == p and e[1] in ("shape", "ws") and e[0] not in r.free_params)
    if nominal <= 0. or not names:
        return {}
    if p in r.pdfs:
        from mu2ecombine.pdfs import bin_fractions
        pdf, norm, obs, edges = r.pdfs[p], r.norms.get(p), r.channel.obs, r.channel.edges
        thetas = {v.GetName(): v for v in pdf.getVariables()}
        if norm is not None:
            thetas.update({v.GetName(): v for v in norm.getVariables()})
    out = {}
    for name in names:
        if p in r.pdfs:
            theta = thetas[name]
            yields = []
            for value in (1., -1.):
                theta.setVal(value)
                k = norm.getVal() if norm is not None else 1.
                yields.append(float(bin_fractions(pdf, obs, edges)[lo:hi].sum()) * r.card_rates[p] * k)
            theta.setVal(0.)
        else:
            yields = [float(mc.hist.arrays(r.templates[f"{p}_{name}{d}"])[1][lo:hi].sum()) for d in ("Up", "Down")]
        kappas = [y / nominal for y in yields]
        if all(abs(k - 1.) < 1e-4 for k in kappas):
            continue
        if min(kappas) <= 0.:
            print(f"  {r.channel.name}/{p}: WARNING: a {name} variation has no events in the window; its rate factor "
                  "is set to 0.001")
            kappas = [max(k, 1e-3) for k in kappas]
        out[name] = tuple(kappas)
    return out


def counting_model(args, results, inputs, regions):
    """Cut-and-count model: one bin per channel, the momentum window maximizing S / sqrt(S + B) in a signal region
    and the full range in a control region, with the shape model's expected yields in it. The shape uncertainties
    become log-normal rate uncertainties: their up/down yield ratios in the window (constrained, unit-Gaussian, even
    where the shape model gives them a flat prior; a log-normal cannot be unconstrained)."""
    model = new_model(args, f"{args.name}_cc")
    windows = {}
    processes = set()
    for ch, r in results.items():
        region = regions[ch]
        procs = r.processes
        signal = sum((r.expected[p] for p in procs if r.channel.processes[p].signal), np.zeros(len(r.channel.edges) - 1))
        bkg = sum((r.expected[p] for p in procs if not r.channel.processes[p].signal), np.zeros_like(signal))
        lo, hi = window(signal, bkg, region.has_signal and not region.is_control)
        edges = r.channel.edges
        xlo, xhi = float(edges[lo]), float(edges[hi])
        windows[ch] = (xlo, xhi)
        obs = mc.observable(f"obs_{region.selection}_cc", edges=[xlo, xhi], title="Momentum (MeV/c)")
        KEEP.append(obs)
        data = None
        if r.data_source == "data":
            _, values, _ = mc.hist.arrays(r.data)
            data = mc.hist.make([xlo, xhi], [values[lo:hi].sum()], None, "data_obs")
        channel = model.channel(ch, obs, data=data)
        for p in procs:
            yield_ = float(r.expected[p][lo:hi].sum())
            rel = 0.
            if p in inputs[ch]:
                _, values, variances = mc.hist.arrays(inputs[ch][p])
                total = values[lo:hi].sum()
                rel = np.sqrt(variances[lo:hi].sum()) / total if total > 0. else 0.
            channel.add(p, mc.hist.make([xlo, xhi], [yield_], [(rel * yield_) ** 2], p),
                        signal=r.channel.processes[p].signal, title=r.channel.processes[p].title,
                        color=r.channel.processes[p].color)
            processes.add(p)
            for name, (k_up, k_down) in window_kappas(r, p, lo, hi).items():
                model.lnN(name, (k_up, k_down), processes=p, channels=ch)
                print(f"    {p}: {name} -> lnN {k_down:.4f}/{k_up:.4f}")
        print(f"  {ch}: counting window {xlo:.2f}-{xhi:.2f} MeV/c, N(signal) = {signal[lo:hi].sum():.4f}, "
              f"N(background) = {bkg[lo:hi].sum():.4f}")
    common_terms(args, model, results, processes)
    return model, windows


def write(model, outdir, plots, results=None, shapes=True):
    """Write the model, reusing already built results (Model.write builds the model itself otherwise)."""
    if results is not None:
        model.build = lambda: results
    return model.write(outdir, plots=plots, shapes=shapes)


def efficiency_lines(results, n_signal):
    return [f"# Signal efficiency ({ch}): {r.card_rates['signal'] / n_signal:.3e}" for ch, r in results.items()
            if "signal" in r.processes]


def finish_cards(outdir, header):
    """Header comments (read by sensitivity_vs_livetime.py) and frozen yield scale factors in every card."""
    for card in glob.glob(os.path.join(outdir, "*.txt")):
        text = open(card).read()
        # only the yield scale factors are frozen; a fitted rate (rmcNorm) floats
        params = re.findall(r"^(yieldScale|scale_\S+) rateParam ", text, flags=re.M)
        freeze = [f"nuisance edit freeze {p}" for p in dict.fromkeys(params)]
        with open(card, "w") as f:
            f.write("\n".join(header) + "\n" + text.rstrip("\n") + "\n" + "\n".join(freeze) + "\n")


def make_parser():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-p", "--process", default="mumem", choices=("mumem", "mumep"))
    parser.add_argument("-s", "--selections", default="20", help="selection sets, quoted (default: %(default)s)")
    parser.add_argument("-c", "--control-regions", default="",
                        help="control region offsets added to each selection set, quoted, e.g. \"1000 4000\"")
    parser.add_argument("-t", "--tag", default="", help="output name tag")
    parser.add_argument("-o", "--output", default=None,
                        help="output directory (default: models/<process>_<sets>[_cr<offset>...][_<tag>])")
    parser.add_argument("--exposure", default=None, choices=Exposure.NAMES,
                        help="exposure (default: run1a, or the data ensemble of --data mds3c/mds3d)")
    parser.add_argument("--2bb", dest="two_bb", action="store_true", default=env_flag("CONVANA_USE_2BB", False),
                        help="2BB exposure, with the inputs re-weighted to 2BB (ConvAna.*.m2.root)")
    parser.add_argument("--target", default=None, choices=TARGETS,
                        help="stopping-target design (mumem, Run 1A 1BB): its OnSpill (unmixed) signal and DIO samples "
                             "and its stops per POT; nominal is the nominal target's OnSpill reference (see samples.py)")
    parser.add_argument("--reference", type=float, default=None,
                        help="branching fraction the signal is normalized to, the unit of r "
                             "(default: 1e-15, 1e-13 for the MDS ensembles)")
    parser.add_argument("--functions", action="store_true", default=not env_flag("CONVANA_HIST_PDFS", True),
                        help="fitted PDFs in the workspace instead of binned templates")
    parser.add_argument("--envelope", action="store_true", default=env_flag("CONVANA_USE_ENV", False),
                        help="a data-driven envelope (discrete profiling) absorbs the backgrounds of the signal "
                             "regions")
    parser.add_argument("--data", default="asimov",
                        help="asimov (default), toy[:seed] (Poisson-fluctuated backgrounds), mds3c, mds3d, or "
                             "<file>:<histogram>, with {set} replaced by each channel's set")
    parser.add_argument("--data-model", default=None,
                        help="use the data of another model directory, e.g. the Asimov data of a template model "
                             "for an envelope model")
    parser.add_argument("--mc-stat", action="store_true", help="MC statistical uncertainties of the yields")
    parser.add_argument("--poi-range", type=float, nargs=2, default=(-50., 50.), metavar=("LO", "HI"))
    parser.add_argument("--rmc-endpoint", default="off", choices=("off", "constrained", "free"),
                        help="the RMC photon spectrum endpoint uncertainty (Mu2eEvtAna RMCEndpoint, kmax lowered by 0.5 "
                             "MeV at theta = -1, shape only, one-sided: theta <= 0) on the 0n RMC processes: none "
                             "(default), a unit-Gaussian (constrained) or a flat (free) prior")
    parser.add_argument("--charge-inverted-range", type=float, nargs=2, default=None, metavar=("LO", "HI"),
                        help="momentum range of the charge-inverted control regions (default: 95-105 MeV/c for "
                             "mumem, 87-97 for mumep)")
    parser.add_argument("--rmc-power", default="auto", choices=("auto", "off", "constrained", "free"),
                        help="the RMC photon spectrum power uncertainty (Mu2eEvtAna RMCPower, n = 2 +- 0.5, shape "
                             "only) on the 0n RMC processes of every channel: none, a unit-Gaussian (constrained) or "
                             "a flat (free) prior; auto (default): free with a charge-inverted control region, which "
                             "measures it, and off otherwise")
    parser.add_argument("--rmc-flat", action=argparse.BooleanOptionalAction, default=None,
                        help="model the external RMC with the weighted flat photon sample: one rmc_ext process "
                             "(0n + 1n) in place of rmc_ext_0n and rmc_ext_1n, without RMCPower/RMCEndpoint "
                             "variations (default: CONVANA_RMC_FLAT)")
    parser.add_argument("--range", type=float, nargs=2, default=None, metavar=("LO", "HI"),
                        help="restrict the signal-region channels to this momentum range (moved to the nearest bin "
                             "edges), keeping the full-range shapes of the MC processes")
    parser.add_argument("--hist-path", default=None, help="histogram directory (default: CONVANA_HIST_PATH, or the "
                                                          "analysis histogram directory)")
    parser.add_argument("--plots", action="store_true", help="expected stacks and fit figures in <output>/figures")
    parser.add_argument("--no-cc", action="store_true", help="skip the cut-and-count model")
    parser.add_argument("--only", default=None, metavar="PROCESS",
                        help="develop/debug one process: build and fit only it (e.g. signal, cosmic, rmc_ext_0n, env), "
                             "print the result, draw it to <output>/debug/, and exit without writing a model")
    parser.add_argument("--channel", default=None, help="with --only: the channel (default: every channel with the "
                                                       "process)")
    return parser


def parse_args(argv=None):
    """The options, with the model name (args.name) and output directory (args.output) filled in."""
    parser = make_parser()
    args = parser.parse_args(argv)

    selections = [int(s) for s in args.selections.split()]
    offsets = [int(o) for o in args.control_regions.split()]
    for o in offsets:
        if o % 1000 or not 1 <= o // 1000 <= 7:
            parser.error(f"control region offset {o} is not a sum of the flags 1000, 2000, and 4000")
    if args.target and args.process != "mumem":
        parser.error("--target: the stopping-target samples are mu- --> e- (mumem) samples")
    name = "_".join([args.process] + [str(s) for s in selections] + [f"cr{o}" for o in offsets]
                    + ([args.tag] if args.tag else []))
    args.name = name
    args.output = args.output or os.path.join("models", name)
    args.selection_list, args.offsets = selections, offsets
    # a charge-inverted (RMC) control region measures the RMC: its rate (rmcNorm) and spectrum power float
    args.rmc_floating = any((x // 1000) & (CHARGE_INVERTED // 1000) for x in offsets + selections)
    if args.rmc_power == "auto":
        args.rmc_power = "free" if args.rmc_floating else "off"
    args.rmc_flat = use_rmc_flat(args.rmc_flat)
    if args.rmc_flat and (args.rmc_power != "off" or args.rmc_endpoint != "off"):
        print("build_model.py: WARNING: the flat RMC photon sample has no RMCPower/RMCEndpoint variations: they apply "
              "only to the internal 0n RMC, and the external RMC spectrum shape is fixed")
    return args


def run(args):
    """Build and write the shape and cut-and-count models of the parsed options. Returns the output directory."""
    outdir = args.output
    exposure_name = args.exposure or (args.data if args.data in ("mds3c", "mds3d") else "run1a")
    exposure = Exposure(exposure_name, args.two_bb, args.target)
    if args.reference:
        exposure.reference = args.reference
    if args.data in ("mds3c", "mds3d") and exposure_name != args.data:
        print(f"build_model.py: WARNING: the {args.data} data with the {exposure_name} exposure")
    samples = make_samples(exposure, args.hist_path, rmc_flat=args.rmc_flat)
    print(exposure, f"signal reference {exposure.reference:.1e}")
    args.figure_label = figure_label(exposure)

    regions = {}
    for s in args.selection_list:
        for sel in [s] + [s + o for o in args.offsets]:
            region = Region(args.process, sel)
            if args.charge_inverted_range and region.charge_inverted:
                region.xmin, region.xmax = args.charge_inverted_range
            regions[channel_name(region)] = region

    data = toy_data(args, samples, regions) if args.data.startswith("toy") else data_hists(args, samples, regions)
    if args.only:
        model, _ = define_model(args, samples, regions, data)
        channels = [args.channel] if args.channel else [ch for ch, c in model.channels.items()
                                                         if args.only in c.processes]
        if not channels:
            sys.exit(f"build_model.py: no channel has the process '{args.only}'")
        for ch in channels:
            model.fit_process(ch, args.only, figdir=os.path.join(outdir, "debug"))
        return outdir
    if args.range:
        full, full_inputs = define_model(args, samples, regions, data, envelope=False)
        regions = narrowed_regions(args, regions)
        model, inputs = narrowed_model(args, full.build(), full_inputs, regions)
    else:
        model, inputs = define_model(args, samples, regions, data)
    results = model.build()
    write(model, outdir, args.plots, results)

    n_signal = exposure.nmuons * mc.mu2e_physics.muon_capture_fraction_al * exposure.reference
    header = ["# Combine model written by analysis/combine/build_model.py",
              f"# R_mue used for signal: {exposure.reference:.3e}",
              f"# N(POT): {exposure.npot:.3e}",
              f"# Livetime: {exposure.livetime:.3e}",
              f"# N(muons): {exposure.nmuons:.3e}"]
    for (ch, comp), (lo, hi, explicit) in sorted(SHAPE_RANGES.items()):
        header.append(f"# Shape fit range ({ch}/{comp}): {lo:g} - {hi:g} MeV/c{'' if explicit else ' (default)'}")
    for (ch, comp), (lo, hi, reason) in sorted(SHAPE_FALLBACKS.items()):
        header.append(f"# Shape fit range ({ch}/{comp}): default {lo:g} - {hi:g} MeV/c NOT used, fit in the channel "
                      f"range: {reason}")
    if args.rmc_flat:
        dataset, ngen, _, (emin, emax) = RMC_FLAT[REDUCED_TRACKER]
        header.append(f"# External RMC: flat photon sample {dataset} ({emin:g}-{emax:g} MeV, N(gen) = {ngen:.3g}), "
                      "Plestid 0n + 1n weights")
    if exposure.target:
        header.append(f"# Stopping target: {exposure.target} ({exposure.nmuons_per_pot:.4e} stops/POT, OnSpill "
                      f"signal and DIO: {samples['mumem'].name}, {samples['dio'].name})")
    finish_cards(outdir, header + efficiency_lines(results, n_signal))

    if not args.no_cc:
        print("Cut-and-count model:")
        cc_model, windows = counting_model(args, results, inputs, regions)
        cc_results = cc_model.build()
        cc_dir = os.path.join(outdir, "cc")
        shutil.rmtree(os.path.join(cc_dir, "shapes"), ignore_errors=True)   # from cards written with shapes
        write(cc_model, cc_dir, False, cc_results, shapes=False)
        # the signal efficiency in the counting window
        finish_cards(cc_dir, header + efficiency_lines(cc_results, n_signal)
                     + [f"# Window ({ch}): {lo:.2f} - {hi:.2f} MeV/c" for ch, (lo, hi) in windows.items()])
    print(f"Model written to {outdir}: combined.txt" + ("" if args.no_cc else ", cc/combined.txt (cut-and-count)"))
    for (ch, comp), (lo, hi, reason) in sorted(SHAPE_FALLBACKS.items()):
        print(f"WARNING: {ch}/{comp}: the default shape range {lo:g}-{hi:g} MeV/c was NOT used (fit in the channel "
              f"range): {reason}" + (f" (figures/{ch}_{comp}_shape_range.png)" if args.plots else ""))
    return outdir


if __name__ == "__main__":
    run(parse_args())
