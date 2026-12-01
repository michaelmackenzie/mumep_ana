# RMC plots for the mu- -> e- sensitivity paper

These are the plots of the radiative muon capture (RMC) background for the mu- -> e- search. They cover the measured
RMC photon spectrum and the e+ control region that constrains the RMC rate and spectrum shape in the e- signal region.

## Environment

The Combine setup from the top-level README is needed. The constraint plots evaluate the post-fit model with the
Combine library:
```bash
source /cvmfs/mu2e.opensciencegrid.org/setupmu2e-art.sh
pyenv rootana 2.5.0
source /path/to/combine/HiggsAnalysis/CombinedLimit/env_standalone_mu2e.sh
export PYTHONPATH=/path/to/Mu2eEvtAna/combine:$PYTHONPATH   # mu2ecombine, as for analysis/combine
cd mumep_ana/studies/eminus_rmc
```

## RMC photon spectrum: `make_rmc_spectrum_plot.py`

```bash
python make_rmc_spectrum_plot.py
```

This plot shows the RMC photon spectrum on aluminum. It uses the phase-space forward-convolution fit to the TRIUMF
1992 Al data in the RMC review paper (RMC-Review, `analysis_triumf.tex`, Table `tab:triumf_plestid_results`). The
spectrum is the sum of two phase-space shapes, x(1 - x)^n with x = k / kmax:

| Final state | kmax [MeV] | n | Fraction of the spectrum above 57 MeV [%] |
|---|---|---|---|
| No nucleon emission (27Mg) | 101.87 | 2 | 9.9 +- 1.9 (stat) +4.4 -3.4 (syst) |
| One neutron emitted (26Mg) | 95.45 | 3.5 | 90.1 +- 1.9 (stat) +3.4 -4.4 (syst) |

The spectrum is normalized with the RMC branching fraction above 57 MeV, relative to muon capture, measured by TRIUMF:
(1.40 +- 0.11) x 1e-5. It is drawn above 57 MeV as dN_gamma/dk, the number of RMC photons per muon capture per MeV.

The band is the 68% range from sampling two inputs:
- the no-emission fraction, with stat and syst added in quadrature and a half-Gaussian of each width on each side
  (+4.8 / -3.9 %)
- the branching fraction, as a Gaussian

The inputs are stored in the script (`FRACTION_0N`, `BR_RMC`).

Outputs: `figures/rmc_photon_spectrum.{pdf,png}` (linear scale, 57-104 MeV) and
`figures/rmc_photon_spectrum_log.{pdf,png}` (logarithmic scale, 80-104 MeV).

## RMC shape models and their fit range dependence: `make_rmc_fit_range_scan.py`

```bash
python make_rmc_fit_range_scan.py -s 79 --rmc-flat      # flat photon sample (0n + 1n)
python make_rmc_fit_range_scan.py -s 79 --no-rmc-flat   # 0n external RMC sample
#   [--models "endpoint endpoint1"] [--lows 92:100:1] [--highs 110] [--tails "101 102 103"]
#   [--example-lows "92 98"] [--min-entries 20] [--shape-set S] [--nstarts N]
```

This script compares the e- signal-region RMC shape models of `analysis/combine/build_model.py` (`RMC_SHAPES`) and
tests each for a bias that depends on the fit range. The model fits the shape with the momentum range extended below
the 100-110 MeV/c channel and truncates it to the channel. The script repeats that fit to the external RMC histogram
from each low edge (`--lows`) to each high edge (`--highs`), for every model. The models are built by the same code
the model uses:

| Model | Shape | Origin |
|---|---|---|
| `endpoint` | N (kmax - p)^alpha, kmax floating from `RMC_KMAX` | the model's default (`RMC_SHAPE`) |
| `endpoint1` | (kmax - p)^alpha (1 + c1 t) | the e+ channel's 0n RMC shape |
| `exp_poly2` | exp(c1 t + c2 t^2) | the e+ channel's 1n RMC shape; a free-width Gaussian fall-off |
| `exp_poly3` | exp(c1 t + c2 t^2 + c3 t^3) | an e+ envelope family |

Here t is the momentum mapped to [-1, 1] over the fit range. The e+ channel's data-driven envelopes accept exp_poly
(orders 2-3) and endpoint (order 0) for its RMC-dominated spectrum. To test another functional form, add a builder and
an `RMC_SHAPES` entry in `build_model.py`. The model then uses `FIT_RMC_SHAPE=<name>`, and this script includes it.

The models have different parameters, so they are compared on what the analysis uses:
- **Fit quality:** chi2/ndf over the fit range with MC errors, after merging sparse bins. Going down from the top of
  the range, adjacent bins are merged until each has 5 effective MC entries (`CHI2_MIN_ENTRIES`). The empty bins above
  the spectrum's edge join the last filled ones, so a prediction there still counts.
  - Without merging, a bin holding a single tiny-weight event dominates the chi2, because its MC error is that
    weight. For the flat sample's endpoint fit to 98-110 MeV/c, the 102.1 MeV/c bin holds one event of weight
    1.1e-6 against a prediction of 1.3e-4. It contributes 13321 of the unmerged chi2 of 13348/18; the merged chi2 is
    20.8/14.
  - The unmerged chi2 (mu2ecombine's `fit_chi2`, also in `build_model.py`'s fit info) is kept in the JSON as
    `chi2_mc`.
- **The shape in the channel:** the fraction of the 100-110 MeV/c yield above each `--tails` momentum, against the
  MC's own fraction. The signal region sees only this tail.

How to read the plots:
- **Bands:** in the parameter plots, the fit over the default range of `build_model.py` (`RMC_SHAPE_MIN` to
  110 MeV/c). In the tail panels, the MC fraction.
- **Open markers:** fits that did not converge, ended with a parameter at a limit, or whose error refit (the source of
  the errors) did not converge.
- **Open triangles** in the tail panels: fractions below 1e-9.
- **Error bars:** the MC statistical error of each fit. The fits share most of their events, so neighbouring points
  are strongly correlated. A steady drift larger than the change in error is a sign of a shape mismatch.

Each fit uses the starting points of `build_model.py` (mu2ecombine `FIT_STARTS`: the model's starting values, then
random restarts), so it reproduces the model's fit. `--nstarts 1` is 3-10 times faster, for quick looks, but it can
stop in a worse minimum: the endpoint fit to 92-110 MeV/c of the flat sample gives kmax 101.48 with one start and
101.62 with four. Ranges with fewer than `--min-entries` effective MC entries are skipped: with so few events
the fit is unconstrained, and RooFit can take minutes on it (e.g. 100-110 MeV/c of the 0n sample, 10 entries). The
low edges must lie on the 0.2 MeV/c bin grid of the channel. The selection set's histogram must have entries below
100 MeV/c (set 79: histograms made after its cut was lowered, `ConvAna.cc` commit 0a8e961); otherwise use
`--shape-set`.

Outputs, with `<tag>` = `rmc_fit_range_scan_<set>[_shape<S>]_<flat|0n>`, in `figures/fit_range_scan/` (pdf and png):
- `<tag>_<model>`: the model's fitted parameters against the low edge.
- `<tag>_models`: the models compared: chi2/ndf and the channel tail fractions against the low edge.
- `<tag>_fit<lo>`: every model fit from `<lo>` (`--example-lows`) over the MC, with the pulls of the chi2's merged
  bins (horizontal bars: the merged momentum ranges).
- `<tag>_mcstats`: the effective MC entries per 0.2 MeV/c bin, (sum w)^2 / sum w^2, with their totals above each low
  edge, and the relative MC error per bin.

The fit results are in `outputs/<tag>.json`.

Shape model comparison, set 79 (2026-11-30; fits up to 110 MeV/c; flat sample made before the ConvAna
primary-association requirement; 4 starting points per fit, as in the model; chi2 with sparse bins merged):

| Model (flat sample) | chi2/ndf, 92-110 | Fraction > 101 | Fraction > 102 | Fraction > 103 |
|---|---|---|---|---|
| MC | | 0.051 +- 0.015 | (1.1 +- 1.1) x 1e-6 | 0 |
| `endpoint` | 79.3/44 | 0.031 | ~1e-23 | ~1e-23 |
| `endpoint1` | 53.1/43 | 0.052 | 1.4e-6 | ~1e-32 |
| `exp_poly2` | 3912/44 | 0.31 | 0.087 | 0.022 |
| `exp_poly3` | 426/43 | 0.19 | 0.025 | 0.0024 |

With the 0n sample, the 92-110 chi2/ndf values are 51.9/39 (`endpoint`), 49.4/38 (`endpoint1`), 140.4/39 (`exp_poly2`)
and 50.1/38 (`exp_poly3`).

- **`endpoint1` describes the spectrum best.** It follows the MC through the fall-off to its last events at
  102.2 MeV/c. With low edges of 92-95 MeV/c its fraction above 101 is 0.044-0.052 (MC: 0.051 +- 0.015), and its
  fraction above 102 is near the MC's. Its parameters are strongly correlated and poorly determined individually
  (92-110: kmax 102.1 +- 3.1, alpha 3.5 +- 3.6), but the shape is stable, and the same with one or four starting
  points. Its chi2/ndf is the lowest of the models for every low edge from 92 to 97 MeV/c. From 96 MeV/c up, its
  fraction above 101 rises to 0.055-0.075 and its fraction above 102 to ~1e-4-1e-3, as the narrower ranges constrain
  the edge less.
- **`endpoint` cuts off slightly early**, at kmax = 101.62 for 92-110. It underestimates the fraction above
  101 MeV/c (0.031, -1.3 sigma) and has no yield above ~101.6. Its fraction above 101 rises toward the MC's as the
  low edge rises (0.031-0.048 for 93-97).
- **exp(polynomial) shapes have no edge.** `exp_poly3` fits the bulk of the 0n sample (chi2/ndf 50.1/38 for
  92-110), but their smooth fall-off puts 2.5-9% of the channel yield above 102 MeV/c, where the MC has ~1e-6. Four starting
  points find the same minima. They would overestimate the RMC in the signal region by orders of magnitude.
- **The 0n sample cannot measure the tail:** its 10 MC events in the channel all lie below 101 MeV/c. Its fits rank
  the models in the same way in the bulk.

The earlier results below are for the `endpoint` model alone.

Set 79 results (2026-11-30, histograms with the p > 94 set-79 cut; fits up to 110 MeV/c):

| Low edge (MeV/c) | 0n: kmax (MeV/c) | 0n: alpha | flat: kmax (MeV/c) | flat: alpha |
|---|---|---|---|---|
| 94 (default) | 101.50 +- 0.29 | 2.78 +- 0.20 | 101.68 +- 0.17 | 2.74 +- 0.15 |
| 96 | 101.23 +- 0.30 | 2.46 +- 0.30 | 101.72 +- 0.15 | 2.81 +- 0.20 |
| 98 | 101.03 +- 0.37 | 2.09 +- 0.59 | 102.41 +- 0.76 | 4.06 +- 1.24 |

- **The two samples agree** in the default range: the flat-sample weights reproduce the 0n shape.
- **Effective MC entries:** the 0n sample has more below the channel (3681 vs 2236 for p > 94). The flat sample has
  ten times more in it (106 vs 10 for p > 100).
- **The fitted parameters drift with the low edge in opposite directions** in the two samples, each within about
  1-2 sigma of the uncorrelated part of the error. This looks like MC fluctuations, not a common bias of the fit
  range.
- **Fit quality in 94-110:** chi2/ndf is 30/30 (0n) and 55/38 (flat).
- **The flat MC extends to about 102.2 MeV/c**, above the 94-110 fitted kmax (101.68). The function is zero there, so
  the pulls at 101-102 MeV/c are the largest of the flat fit.

Set 79 with low edges from 90 MeV/c (2026-11-30, `--lows 90:100:1`; flat and 0n histograms remade with set 79
populated down to 90 MeV/c, 1n not yet):

| Low edge (MeV/c) | 0n: kmax (MeV/c) | 0n: alpha | 0n: chi2/ndf | flat: kmax (MeV/c) | flat: alpha | flat: chi2/ndf |
|---|---|---|---|---|---|---|
| 90 | 100.85 +- 0.10 | 2.18 +- 0.05 | 81.6/50 | 104.1 +- 9.7 | 4.3 +- 4.6 | 1.1e9/58 |
| 91 | 101.00 +- 0.13 | 2.30 +- 0.07 | 61.9/45 | 101.63 +- 0.10 | 2.63 +- 0.08 | 77.8/53 |
| 92 | 101.14 +- 0.16 | 2.43 +- 0.09 | 52.5/40 | 101.48 +- 0.11 | 2.53 +- 0.09 | 66.7/48 |
| 94 (default) | 101.50 +- 0.29 | 2.78 +- 0.20 | 29.7/30 | 101.68 +- 0.17 | 2.74 +- 0.15 | 55.3/38 |

- **0n sample: the fit depends on the range.** Going from 94 down to 90 MeV/c, kmax falls by 0.65 MeV/c and alpha by
  0.60. That is 2.4 and 3.0 sigma of the uncorrelated part of the error, and chi2/ndf rises to 81.6/50 at 90. A
  single (kmax - p)^alpha does not describe the 0n spectrum over 90-110 MeV/c, so the extrapolation into the signal
  channel depends on the lower edge.
- **Flat sample:** 91-93 is close to the default range. This sample also contains the 1n spectrum, so it is not the
  same physics as the 0n scan below about 96 MeV/c.
- **The flat 90-110 fit fails.** Four starting points give the same result, so it is not a minimizer problem.
  - The 90-91 MeV/c bins hold a few events with about 40 times the typical weight: 1e-2 against 2.5e-4 per event.
    The effective entries for p > 90 (474) are fewer than for p > 91 (3102).
  - These are pileup DIO tracks (`MC_simProc` 166, `mu2eMuonDecayAtRest`). They carry 17% of the set-79 flat
    weight on about 15 effective entries; photon conversions carry 83% on about 4500.
  - The event weight is the spectrum density at the generated photon's energy (the primary branch). A track that
    is not from the photon still carries that weight, up to ~0.04/MeV for a low-energy photon. A real conversion
    electron at p has E_gamma >= p, so its weight is at most ~6e-4 at 91 MeV/c.
  - The DIO spectrum falls steeply with momentum, so these tracks gather at the lowest momenta. That is the fall-off
    in the flat sample's effective entries below ~91 MeV/c.
  - `build_model.py` therefore fits the RMC shape from 92 MeV/c (`RMC_SHAPE_MIN`).
  - ConvAna now requires candidate tracks of primary samples to come from the event primary (2026-11-30), which
    removes these tracks once the histograms are remade.
  - Superseded (2026-11-30): an earlier version of this note read `MC_GenE` as the photon energy. It is the
    generated energy of the track's main MC particle (the electron).

## Flat photon sample against the physical RMC samples: `make_rmc_sample_comparison.py`

```bash
python make_rmc_sample_comparison.py -s 79 [--range 94 110] [--bin-width 0.4] [--split 96 100]
```

This script compares two predictions of the external RMC momentum spectrum in a selection set:
- **Flat photon sample:** weighted to the Plestid 0n + 1n spectrum.
- **Physical samples:** the separate 0n and 1n samples, summed.

Both are normalized to the Run 1A exposure as in the analysis (`analysis/combine/samples.py`). The comparison
therefore tests the flat sample's shape and its normalization: (E_max - E_min), N(gen) and the RMC rate.

For each sub-range between the `--split` edges, the script prints:
- the yields and their ratio
- an absolute and a shape chi2 (each sample normalized to unit area in the sub-range)

In the chi2, a bin where one sample has no events gets that sample's one-event weight as its error, not zero. This
matters for the sparse physical sample in the signal channel.

The 1n photons end at 95.45 MeV. If the 1n histogram is empty below the channel while the 0n one is not (set 79 before
the 1n histograms are remade), the script warns and shades those momenta: the physical prediction there is 0n only.

Outputs: `figures/sample_comparison/rmc_sample_comparison_<set>.{pdf,png}` (both yields and their ratio) and
`outputs/rmc_sample_comparison_<set>.json`.

Set 79 (2026-11-30; 0n histograms remade, 1n not yet):

| Range (MeV/c) | Flat / physical | Absolute chi2/ndf | Shape chi2/ndf |
|---|---|---|---|
| 94-96 (physical: 0n only) | 0.970 +- 0.034 | 4.9/5 | 4.2/4 |
| 96-100 | 1.041 +- 0.042 | 5.2/10 | 3.9/9 |
| 100-110 | 1.06 +- 0.35 | 3.3/6 | 3.1/5 |

The flat sample agrees with the physical samples in shape and normalization. In the signal channel, the physical
sample has only 10 MC events. The flat sample extends smoothly to 102.2 MeV/c, with about ten times the effective
entries there.

## e+ control region constraint: `make_rmc_constraint_plots.py`

```bash
python make_rmc_constraint_plots.py [--study-dir ../../analysis/combine/rmc_studies/mumem_75]
```

This script reads the outputs of `analysis/combine/rmc_constraint_study.py` and `rmc_sr_prescription.py`. It runs no
fits. Make those outputs first (see `analysis/combine/README.md`):
```bash
cd ../../analysis/combine
./rmc_constraint_study.py -s 75 --cr-range 94 105   # Combine fits on the background-only Asimov data set
./rmc_sr_prescription.py -s 75                      # signal-region prescription from the control region
```

The e- signal region (set 75, 100-110 MeV/c) sees RMC only from photons within ~2 MeV of the endpoint. The e+
control region (set 4075, 94-105 MeV/c) is dominated by RMC and measures three quantities:
- the RMC rate (`rmcNorm`, free)
- the spectrum power n (`RMCPower`: n = 2 +- 0.5 at theta = +-1, shape only)
- a lowered endpoint (`RMCEndpoint`: kmax - 0.5 MeV at theta = -1, shape only, one-sided)

All results are for the Run 1A exposure with the reduced tracker samples (`r0102`, `REDUCED_TRACKER` in
`analysis/combine/samples.py`; updated 2026-11-25). The nominal tracker results of 2026-10-18 are kept in
`figures_nominal_tracker/` and `analysis/combine/rmc_studies/mumem_75_nominal_tracker/`. The plots use control region fits only. The signal region is fit
separately: the control region result is extrapolated to it as an RMC rate and shape uncertainty
(`rmc_sr_prediction`).

Outputs in `figures/` (pdf and png):
- `rmc_spectrum_variations`: the extrapolation lever arm, i.e. the shapes of the RMC momentum distribution in the control region (e+) and the signal
  region (e-) for n = 1.5 and 2.5 and for kmax - 0.5 MeV, relative to the nominal.
- `rmc_cr_fit`: the control region Asimov data with the post-fit model (RMC rate and spectrum free) and its 68% band,
  from sampling the fit covariance. The control region has 152 RMC events (239 with the nominal
  tracker), and their yield is known to about +-8% (+-6%).
- `rmc_cr_likelihood`: -2 Delta ln L profiles in the control region.
  - Spectrum power n, with the RMC rate free and fixed.
  - RMC rate, with the spectrum free and with n fixed.
  - Their 68%/95% CL contours.

  The curves with the other parameter free or fixed are nearly identical, so the rate and the shape are nearly
  uncorrelated.
- `rmc_cr_endpoint`: the endpoint shift in the control region. It is constrained when n is fixed (> -0.60 MeV at 68%
  CL, > -0.97 MeV at 95% CL one-sided). It is degenerate with n when both are free (the 2D contours).
- `rmc_sr_prediction`: the signal-region RMC predicted from the control region, without a simultaneous fit.
  - The yield / nominal, sampled from the control region likelihood with the endpoint fixed or lowered by up to
    0.5 MeV (the `rmc_sr_prescription.py` procedure, repeated with its seed). The script prints the quantiles next
    to `prescription.json` as a check. The dotted lines mark the recommended log-normal range (0.35-1.81).
  - The signal-region spectrum for the lowered endpoint, from the same samples. It uses the model's RMCPower and
    RMCEndpoint templates, morphed as Combine does. Its 68% band is split into the rate part (the yield factor) and
    the shape part.
  - The shape part is compared with the power-law shape of the recommendation (RMCPower alone, width 1.15). The two
    widths are similar (event-weighted rms 1.5% vs 1.1%). However, the lowered endpoint makes the e- shape harder
    in the signal region, so the CR shape band is offset from nominal: +3% to +28% at 102.0-102.2 MeV/c, vs -9% to
    +7% for the power law. The power law centered on nominal therefore does not cover it. The rate uncertainty dominates the yield in every bin.
- `rmc_sr_recommendation`: the signal-region external RMC with the final recommendation, as the signal-region fit
  will use it.
  - Rate: the asymmetric lnN (0.35/1.81).
  - Shape: the RMCPower variation, shape only, with a Gaussian prior of width 1.15 on theta (n = 2 +- 0.57).
  - Both are sampled with Combine's interpolations: vertical template morphing for the shape, and the asymmetric lnN
    interpolation for the rate.
  - The plot shows the nominal with the combined 68% band and the power-law shape up/down (theta = +-1.15). The ratio panel separates
    the rate-only and shape-only bands. The rate dominates; the shape adds about +-5-10% at the highest momenta.

The control region is Asimov data, so the plots show the expected constraint, not a measurement.
