# Charge symmetry of the set 79 selection

ConvAna set 79 ("e-: Test ID set", the 2026-10-08 cut set) is applied to both charges, with e+ in set 4079. This
study checks whether its acceptance is the same for e- and e+. It uses the flat-spectrum e- and e+ samples with the
reduced tracker and checks the total efficiency, the efficiency vs momentum, and each cut's N-1 efficiency.

## Summary and takeaways

Last update: 2026-11-29 (MDC2025be_best_v2_0 FlateMinusMix1BB / FlatePlusMix1BB, `fele0b1s5r0102` / `fpos0b1s5r0102`)

- **The total set 79 acceptance is charge symmetric:** e+/e- = **1.0026 ± 0.0030**. The efficiency per generated
  event is 0.02971 ± 0.00006 (e-) and 0.02979 ± 0.00006 (e+). This doesn't reproduce the ratio of 0.985 another
  user reported, which is ~6 sigma below it.
- **The ratio is flat in momentum.** It is within 1 sigma of 1 in every 1 MeV/c bin of reconstructed momentum in
  the 100-110 MeV/c window, and in true momentum from 103 to 111 MeV/c. Near the selection's low edge in true
  momentum (100-103 MeV/c), e+ are 1.5-2.5% more efficient, the region where the trigger asymmetry is largest
  (`figures/set79_ratio_vs_pgen`, `figures/set79_ratio_vs_preco`).
- **Two cuts are not charge symmetric** (|z| > 2.97 is a global p < 0.05 for 17 cuts):
  - Trigger (APR or CPR): e+ are more efficient, N-1 eff 0.98006 vs 0.97633 (z = +8.6). The excess is present in
    every reconstructed-momentum bin and largest at 100-102 MeV/c. Before the offline cuts the difference is larger:
    18.4% of generated e+ vs 17.7% of e- trigger with a candidate.
  - `nactive >= 17`: e+ are less efficient, 0.99217 vs 0.99370 (z = -6.1), at all momenta. A possible cause is that
    the two charges curl in opposite directions through the asymmetric dead-straw pattern.
  - `trkqual > 0.145` (z = -3.2) and the 100-110 MeV/c window (z = -3.2) are also lower for e+. The momentum-window
    difference is a resolution/energy-loss migration effect, not an ID one.
  - These effects mostly cancel in the total. Everything else (PID, tan dip, d0, timing, CRV veto, ST/OPA/TSDA,
    upstream veto) agrees within 2.2 sigma. `multi_trk` is borderline (z = +3.0).
- **Normalization facts for these samples:**
  - Both were generated flat in 70-120 MeV/c, not the 70-110 in the current `Production/JobConfig/primary/Flate*.fcl`.
  - N(gen) = 7.5e6 each.
  - Both use the same Al mu- target stops, despite the "mu+ stops" comment in `FlatePlus.fcl`.
  - The digi filter passes 0.39 ± 0.08% more e+ (2271105 vs 2262208 reconstructed events). Per reconstructed event,
    the set 79 ratio is 0.9987 ± 0.0028.
- **Next step:** split the trigger asymmetry by path (APR vs CPR). `Set79Study` keeps only the combined trigger bit.

### N-1 efficiencies

N-1 eff = N(all cuts) / N(all cuts but this one), counted per event with candidates of the sample's charge.
z = (eff e+ - eff e-) / sigma. Full printout: `outputs/set79_results.txt`.

| Cut removed | N-1 eff e- | N-1 eff e+ | e+/e- | z |
|---|---|---|---|---|
| **trigger** | 0.97633 ± 0.00032 | 0.98006 ± 0.00029 | 1.0038 ± 0.0004 | **+8.61** |
| upstream_veto | 0.99946 ± 0.00005 | 0.99953 ± 0.00005 | 1.0001 ± 0.0001 | +1.09 |
| multi_trk | 0.98933 ± 0.00022 | 0.99022 ± 0.00021 | 1.0009 ± 0.0003 | +2.95 |
| st_boundary | 0.99999 ± 0.00001 | 1.00000 ± 0.00000 | 1.0000 ± 0.0000 | +1.73 |
| st_inter | 0.97478 ± 0.00033 | 0.97473 ± 0.00033 | 0.9999 ± 0.0005 | -0.12 |
| opa_inter | 0.99927 ± 0.00006 | 0.99908 ± 0.00006 | 0.9998 ± 0.0001 | -2.16 |
| tsda_inter | 0.99234 ± 0.00018 | 0.99249 ± 0.00018 | 1.0001 ± 0.0003 | +0.57 |
| **trkqual > 0.145** | 0.92537 ± 0.00054 | 0.92290 ± 0.00054 | 0.9973 ± 0.0008 | **-3.24** |
| ecluster > 0 | 1.00000 | 1.00000 | 1.0000 | 0.00 |
| pid > 0.574 | 0.98548 ± 0.00025 | 0.98545 ± 0.00025 | 1.0000 ± 0.0004 | -0.06 |
| t0err < 0.81 | 0.99990 ± 0.00002 | 0.99983 ± 0.00003 | 0.9999 ± 0.0000 | -1.80 |
| tandip | 0.92963 ± 0.00052 | 0.92958 ± 0.00052 | 0.9999 ± 0.0008 | -0.07 |
| d0 | 0.97452 ± 0.00033 | 0.97438 ± 0.00033 | 0.9999 ± 0.0005 | -0.31 |
| **nactive >= 17** | 0.99370 ± 0.00017 | 0.99217 ± 0.00019 | 0.9985 ± 0.0003 | **-6.12** |
| **p 100-110** | 0.37480 ± 0.00063 | 0.37194 ± 0.00062 | 0.9924 ± 0.0024 | **-3.23** |
| t0 540-1650 | 0.84864 ± 0.00070 | 0.84901 ± 0.00070 | 1.0004 ± 0.0012 | +0.37 |
| crv_veto | 0.99866 ± 0.00008 | 0.99866 ± 0.00008 | 1.0000 ± 0.0001 | -0.05 |

## How to run

From a fresh shell. The job outputs go to scratch; only the slimmed trees are kept in `outputs/`.

```bash
mumep_ana/studies/charge_symmetry/launch.sh /exp/mu2e/data/users/$USER/charge_symmetry   # 18 cores, ~10 min
# then, under muse setup in the work area:
python3 mumep_ana/studies/charge_symmetry/slim.py /exp/mu2e/data/users/$USER/charge_symmetry
python3 mumep_ana/studies/charge_symmetry/analyze.py      # tables -> stdout
python3 mumep_ana/studies/charge_symmetry/plot_ratio.py   # figures/
```

- `Set79Study.C` is a ConvAna subclass. It stores one tree entry per downstream e+- candidate, with a bit for each
  failed set 79 cut. The cuts are copied from `ConvAna::ProcessEvent` (`base_test_id` + the set 79 block) and must
  be kept in sync with it. Every cut runs on the candidate, and the event passes if any candidate of the sample's
  charge passes.
- `run_thread.C` JIT-compiles it through cling and runs it with `RunAnalyzer`. An ACLiC library doesn't work here:
  it links every library loaded in the session, and several of them don't resolve under muse when it is reloaded.
- `analyze.py` computes the event-level efficiencies, the cut flow, the N-1 efficiencies and z scores, and the
  momentum dependence. `plot_ratio.py` makes the ratio figures.
- Efficiencies are per generated event (7.5e6 each), unweighted. The per-bin denominator in true momentum assumes the
  flat 70-120 MeV/c spectrum.

## Work log

### 2026-11-29

- Ran `Set79Study` over the full samples, 9 processes per sample. N(seen) equals the mcs event counts
  (2262208 / 2271105).
- No e- candidate fills the e+ set, and 14 e+ events fill the e- set.
- Results and figures as in the summary.
