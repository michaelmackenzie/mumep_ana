#!/usr/bin/env python3
"""Set 79 efficiencies for the flat e-/e+ reduced-tracker samples from the Set79Study trees.

Event level: an event passes if any candidate of the sample's charge passes all cuts (as set 79 / 4079 is filled);
N-1 for cut i: any candidate of that charge passes all cuts but i. Efficiencies are per generated event
(N(gen) = 7.5e6 for both samples, from the mcs .gen tables), unweighted.
"""
import glob
import math
import os
import sys

import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)

CUTS = ["trigger", "upstream_veto", "multi_trk", "st_boundary", "st_inter", "opa_inter", "tsda_inter", "trkqual",
        "ecluster>0", "pid", "t0err", "tandip", "d0", "nactive", "p_100_110", "t0_540_1650", "crv_veto"]
NGEN = {"fele0b1s5r0102": 7.5e6, "fpos0b1s5r0102": 7.5e6}
NNTUPLE = {"fele0b1s5r0102": 2262208, "fpos0b1s5r0102": 2271105}  # mcs events from the .gen tables
CHARGE = {"fele0b1s5r0102": -1, "fpos0b1s5r0102": +1}
LABEL = {"fele0b1s5r0102": "e-", "fpos0b1s5r0102": "e+"}
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "outputs")  # slim (slim.py) or raw job outputs


def find_tree(f, name):
    obj = f.Get(name)
    if obj:
        return name
    for path in ("Ana/Hist/" + name, "Ana/data/" + name, "Ana/" + name):
        if f.Get(path):
            return path
    raise RuntimeError(f"no tree {name} in {f.GetName()}")


def load(tag):
    files = sorted(glob.glob(f"{OUT}/*{tag}*.root"))
    if not files:
        raise RuntimeError(f"no outputs for {tag}")
    f0 = ROOT.TFile.Open(files[0])
    tpath, npath = find_tree(f0, "set79"), find_tree(f0, "Norm")
    f0.Close()
    ch, nch = ROOT.TChain(tpath), ROOT.TChain(npath)
    for i, fn in enumerate(files):
        ch.Add(fn)
        nch.Add(fn)
    nseen = sum(int(e.nseen) for e in nch)
    cols = ["run", "subrun", "event", "ientry", "charge", "fail", "p", "t0", "pgen", "tgen", "mcpdg"]
    d = ROOT.RDataFrame(ch).AsNumpy(cols)
    d["fail"] = d["fail"].astype(np.int64)
    # thread index from the file each entry came from: ientry restarts per process, so key on (run, subrun, event)
    return d, nseen, len(files)


def event_level(d, q):
    """Per-event pass / N-1 flags for candidates of charge q. Returns dict of arrays keyed per event."""
    sel = d["charge"] == q
    key = (d["run"][sel].astype(np.int64) << 40) | (d["subrun"][sel].astype(np.int64) << 20) | d["event"][sel].astype(np.int64)
    fail = d["fail"][sel].astype(np.int64)
    pgen, p = d["pgen"][sel], d["p"][sel]
    uk, inv = np.unique(key, return_inverse=True)
    nev = len(uk)
    out = {"nevt": nev}
    passall = np.zeros(nev, bool)
    np.logical_or.at(passall, inv, fail == 0)
    out["all"] = passall
    for i, c in enumerate(CUTS):
        m = np.zeros(nev, bool)
        np.logical_or.at(m, inv, (fail & ~(1 << i)) == 0)
        out[c] = m
    # event-level true momentum (same for all candidates of the event), reco p of the passing candidate
    ep = np.full(nev, -1.0)
    ep[inv] = pgen
    out["pgen"] = ep
    pr = np.full(nev, -1.0)
    ok = fail == 0
    pr[inv[ok]] = p[ok]
    out["preco"] = pr
    # sequential cut flow: events with a candidate passing cuts 0..i
    flow = []
    for i in range(len(CUTS)):
        mask = (1 << (i + 1)) - 1
        m = np.zeros(nev, bool)
        np.logical_or.at(m, inv, (fail & mask) == 0)
        flow.append(int(m.sum()))
    out["flow"] = flow
    out["nkey"] = nev
    return out


def binom(k, n):
    e = k / n
    return e, math.sqrt(max(e * (1 - e), 0.) / n)


def ratio_err(a, sa, b, sb):
    r = a / b
    return r, r * math.sqrt((sa / a) ** 2 + (sb / b) ** 2)


def main():
    res = {}
    for tag in NGEN:
        d, nseen, nfiles = load(tag)
        ev = event_level(d, CHARGE[tag])
        wrong = event_level(d, -CHARGE[tag])
        res[tag] = dict(d=d, ev=ev, wrong=wrong, nseen=nseen)
        print(f"{tag}: {nfiles} outputs, N(seen) = {nseen} (mcs N = {NNTUPLE[tag]}), candidates = {len(d['fail'])}, "
              f"events with a q={CHARGE[tag]:+d} candidate = {ev['nevt']}")
        pg = d["pgen"][d["pgen"] > 0]
        print(f"   pgen range of candidates: {pg.min():.3f} - {pg.max():.3f} MeV/c")

    em, ep = res["fele0b1s5r0102"], res["fpos0b1s5r0102"]
    print("\n=== Overall set 79 efficiency (events passing / N(gen) = 7.5e6) ===")
    eff = {}
    for tag, r in res.items():
        k = int(r["ev"]["all"].sum())
        e, s = binom(k, NGEN[tag])
        eff[tag] = (k, e, s)
        kw = int(r["wrong"]["all"].sum())
        print(f"  {LABEL[tag]}: N(pass) = {k:7d}  eff = {e:.5f} +- {s:.5f}   (wrong-sign set fills: {kw})")
    rr, sr = ratio_err(eff["fpos0b1s5r0102"][1], eff["fpos0b1s5r0102"][2], eff["fele0b1s5r0102"][1], eff["fele0b1s5r0102"][2])
    print(f"  ratio e+/e- = {rr:.4f} +- {sr:.4f}  ({(rr-1)/sr:+.1f} sigma from 1)")
    # also per mcs event (removes the digi-filter difference)
    rf, sf = ratio_err(*[binom(eff[t][0], NNTUPLE[t])[i] for t in ("fpos0b1s5r0102",) for i in (0, 1)],
                       *[binom(eff[t][0], NNTUPLE[t])[i] for t in ("fele0b1s5r0102",) for i in (0, 1)])
    print(f"  ratio e+/e- per reconstructed (filtered) event = {rf:.4f} +- {sf:.4f}")
    ff, sff = ratio_err(*binom(NNTUPLE["fpos0b1s5r0102"], 7.5e6), *binom(NNTUPLE["fele0b1s5r0102"], 7.5e6))
    print(f"  digi-filter ratio e+/e- = {ff:.5f} +- {sff:.5f}")

    # Restricted true-momentum ranges (flat generation: same range in both samples)
    print("\n=== Efficiency ratio e+/e- in true-momentum ranges (numerator ratio; equal flat generation) ===")
    for lo, hi in [(100, 110), (102, 106), (103, 105.1), (95, 120)]:
        n = {t: int(((r["ev"]["pgen"] > lo) & (r["ev"]["pgen"] < hi) & r["ev"]["all"]).sum()) for t, r in res.items()}
        a, b = n["fpos0b1s5r0102"], n["fele0b1s5r0102"]
        rr2 = a / b
        s2 = rr2 * math.sqrt(1 / a + 1 / b)
        print(f"  pgen {lo:5.1f}-{hi:5.1f}: N(e-) = {b:6d}, N(e+) = {a:6d}, ratio = {rr2:.4f} +- {s2:.4f}  ({(rr2-1)/s2:+.1f} sigma)")

    # Cut flows
    print("\n=== Sequential cut flow (events with a candidate passing cuts up to this one), fraction of N(gen) ===")
    print(f"  {'cut':16s} {'e-':>9s} {'e+':>9s} {'eff(e-)':>9s} {'eff(e+)':>9s} {'step e-':>8s} {'step e+':>8s} {'step ratio':>16s}")
    prev = {t: None for t in res}
    for i, c in enumerate(CUTS):
        row = []
        for t in ("fele0b1s5r0102", "fpos0b1s5r0102"):
            row.append(res[t]["ev"]["flow"][i])
        se = [row[j] / prev[t] if prev[t] else float("nan") for j, t in enumerate(("fele0b1s5r0102", "fpos0b1s5r0102"))]
        if prev["fele0b1s5r0102"]:
            ee, sse = binom(row[0], prev["fele0b1s5r0102"])
            pe, spe = binom(row[1], prev["fpos0b1s5r0102"])
            sr_txt = f"{pe/ee:.4f}+-{pe/ee*math.hypot(spe/pe, sse/ee):.4f}"
        else:
            sr_txt = ""
        print(f"  {c:16s} {row[0]:9d} {row[1]:9d} {row[0]/7.5e6:9.5f} {row[1]/7.5e6:9.5f} {se[0]:8.4f} {se[1]:8.4f} {sr_txt:>16s}")
        prev = {"fele0b1s5r0102": row[0], "fpos0b1s5r0102": row[1]}

    # N-1
    print("\n=== N-1 efficiencies: eff_i = N(all) / N(all but cut i), per event ===")
    print(f"  {'cut':16s} {'N-1 e-':>9s} {'N-1 e+':>9s} {'eff e-':>16s} {'eff e+':>16s} {'ratio e+/e-':>16s} {'z':>6s}  {'p(two-sided)':>12s}")
    nm1 = []
    for c in CUTS:
        vals = []
        for t in ("fele0b1s5r0102", "fpos0b1s5r0102"):
            n = int(res[t]["ev"][c].sum())
            k = int(res[t]["ev"]["all"].sum())
            vals.append((k, n) + binom(k, n))
        (_, n1, e1, s1), (_, n2, e2, s2) = vals
        diff, sd = e2 - e1, math.hypot(s1, s2)
        z = diff / sd if sd > 0 else 0.
        p2 = math.erfc(abs(z) / math.sqrt(2))
        nm1.append((c, z, p2))
        print(f"  {c:16s} {n1:9d} {n2:9d} {e1:9.5f}+-{s1:.5f} {e2:9.5f}+-{s2:.5f} {e2/e1:9.4f}+-{(e2/e1)*math.hypot(s1/e1, s2/e2):.4f} {z:+6.2f}  {p2:12.2e}")
    ncut = len(CUTS)
    print(f"  (Bonferroni for {ncut} cuts: |z| > {abs(ROOT.Math.normal_quantile(0.05/ncut/2, 1)):.2f} for global p < 0.05)")

    # Momentum dependence
    edges = np.arange(70., 122.5, 2.5)
    print("\n=== Efficiency vs true momentum (pgen), events passing per bin / expected generated per bin ===")
    lo_gen = min(res[t]["d"]["pgen"][res[t]["d"]["pgen"] > 0].min() for t in res)
    hi_gen = max(res[t]["d"]["pgen"].max() for t in res)
    print(f"  observed pgen span {lo_gen:.2f}-{hi_gen:.2f}; per-bin generated count assumes a flat spectrum over the generator range")
    hist = {}
    for t in res:
        ev = res[t]["ev"]
        hist[t] = np.histogram(ev["pgen"][ev["all"]], bins=edges)[0]
    ngen_bin = 7.5e6 * 2.5 / (120. - 70.)  # flat 70-120 MeV/c generation (observed pgen span)
    print(f"  {'bin':>13s} {'N e-':>7s} {'N e+':>7s} {'eff e-':>8s} {'eff e+':>8s} {'ratio e+/e-':>16s}")
    for i in range(len(edges) - 1):
        a, b = hist["fpos0b1s5r0102"][i], hist["fele0b1s5r0102"][i]
        if a + b == 0:
            continue
        r = a / b if b else float("nan")
        s = r * math.sqrt(1 / a + 1 / b) if a and b else float("nan")
        print(f"  {edges[i]:5.1f}-{edges[i+1]:5.1f} {b:7d} {a:7d} {b/ngen_bin:8.5f} {a/ngen_bin:8.5f} {r:9.4f}+-{s:.4f}")

    # Momentum dependence of N-1 for each cut: ratio vs reco p in the signal window (only for cuts other than p)
    print("\n=== N-1 efficiency vs reco momentum (cut i removed; p in 100-110 required unless i = p) ===")
    pbins = [100, 102, 104, 106, 108, 110]
    for c in CUTS:
        line = f"  {c:16s}"
        for j in range(len(pbins) - 1):
            effs = []
            for t in ("fele0b1s5r0102", "fpos0b1s5r0102"):
                d = res[t]["d"]
                q = d["charge"] == CHARGE[t]
                pr = d["p"]
                inb = q & (pr > pbins[j]) & (pr < pbins[j + 1])
                ic = CUTS.index(c)
                den = inb & ((d["fail"] & ~(1 << ic)) == 0)
                num = den & (d["fail"] == 0)
                n, k = int(den.sum()), int(num.sum())
                effs.append(binom(k, n) if n else (float("nan"), float("nan")))
            (e1, s1), (e2, s2) = effs
            z = (e2 - e1) / math.hypot(s1, s2) if s1 + s2 > 0 else 0.
            line += f" | {e1:.4f} {e2:.4f} z={z:+5.1f}"
        print(line)
    print("  (columns: reco p bins " + ", ".join(f"{pbins[j]}-{pbins[j+1]}" for j in range(len(pbins) - 1)) +
          "; per-candidate, values are eff(e-) eff(e+))")


if __name__ == "__main__":
    main()
