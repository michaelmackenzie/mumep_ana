#!/usr/bin/env python3
"""Set 79 efficiency and e+/e- ratio vs true and reco momentum for the flat reduced-tracker samples."""
import math
import os
import sys

import numpy as np
import ROOT

import analyze as A

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetOptTitle(0)
ROOT.gStyle.SetEndErrorSize(0)

C_EM = ROOT.TColor.GetColor("#257de0")   # e-: categorical slot 1
C_EP = ROOT.TColor.GetColor("#f47230")   # e+: categorical slot 2
C_TXT2 = ROOT.TColor.GetColor("#666666")
C_BAND = ROOT.TColor.GetColor("#d9d9d9")
C_REF = ROOT.TColor.GetColor("#191919")

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(A.HERE, "outputs")
FIG = os.path.join(A.HERE, "figures")
A.OUT = OUT
TAGS = ("fele0b1s5r0102", "fpos0b1s5r0102")
NGEN, PMIN, PMAX = 7.5e6, 70., 120.  # flat generation range (observed pgen span)
R_ALL, S_ALL = None, None


def graph(x, y, ex, ey, color, marker):
    g = ROOT.TGraphErrors(len(x), np.array(x, float), np.array(y, float), np.array(ex, float), np.array(ey, float))
    g.SetMarkerColor(color)
    g.SetLineColor(color)
    g.SetLineWidth(2)
    g.SetMarkerStyle(marker)
    g.SetMarkerSize(1.1)
    return g


def make_plot(edges, counts, denoms, xtitle, name, r_all, s_all, extra_text):
    """counts/denoms: dict tag -> arrays per bin (denoms None -> per-bin flat generated count)."""
    xc = 0.5 * (edges[1:] + edges[:-1])
    xe = 0.5 * (edges[1:] - edges[:-1])
    effs, errs = {}, {}
    for t in TAGS:
        n = denoms[t]
        k = counts[t].astype(float)
        e = np.divide(k, n, out=np.zeros_like(k), where=n > 0)
        effs[t] = e
        errs[t] = np.sqrt(np.clip(e * (1 - e), 0, None) / np.where(n > 0, n, 1))
    ok = (counts[TAGS[0]] >= 200) & (counts[TAGS[1]] >= 200)
    r = np.where(ok, effs[TAGS[1]] / np.where(effs[TAGS[0]] > 0, effs[TAGS[0]], 1), 0)
    sr = np.where(ok, r * np.sqrt((errs[TAGS[0]] / np.where(effs[TAGS[0]] > 0, effs[TAGS[0]], 1)) ** 2 +
                                  (errs[TAGS[1]] / np.where(effs[TAGS[1]] > 0, effs[TAGS[1]], 1)) ** 2), 0)

    c = ROOT.TCanvas("c_" + name, name, 800, 800)
    top = ROOT.TPad("top", "", 0, 0.36, 1, 1)
    bot = ROOT.TPad("bot", "", 0, 0, 1, 0.36)
    for p in (top, bot):
        p.SetLeftMargin(0.13)
        p.SetRightMargin(0.04)
        p.SetTicks(1, 1)
        p.Draw()
    top.SetBottomMargin(0.02)
    top.SetTopMargin(0.07)
    bot.SetTopMargin(0.03)
    bot.SetBottomMargin(0.30)
    bot.SetGridy()

    top.cd()
    ymax = 1.75 * max(effs[t][ok].max() for t in TAGS)
    fr = top.DrawFrame(edges[0], 0., edges[-1], ymax)
    fr.GetYaxis().SetTitle("Set 79 efficiency")
    fr.GetYaxis().SetTitleSize(0.055)
    fr.GetYaxis().SetTitleOffset(1.1)
    fr.GetYaxis().SetLabelSize(0.048)
    fr.GetXaxis().SetLabelSize(0)
    keep = []
    for t, col, mk, lab in ((TAGS[0], C_EM, 20, "e^{-} (fele0b1s5r0102)"), (TAGS[1], C_EP, 21, "e^{+} (fpos0b1s5r0102)")):
        g = graph(xc[ok], effs[t][ok], xe[ok], errs[t][ok], col, mk)
        g.SetTitle(lab)
        g.Draw("P")
        keep.append(g)
    band = ROOT.TBox(edges[0], r_all - s_all, edges[-1], r_all + s_all)
    band.SetFillColor(C_BAND)
    leg = ROOT.TLegend(0.16, 0.64, 0.55, 0.88)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextSize(0.045)
    for g in keep:
        leg.AddEntry(g, g.GetTitle(), "PE")
    leg.AddEntry(band, f"Ratio, all p: {r_all:.4f} #pm {s_all:.4f}", "F")
    leg.Draw()
    tx = ROOT.TLatex()
    tx.SetNDC()
    tx.SetTextSize(0.036)
    tx.SetTextColor(C_TXT2)
    tx.DrawLatex(0.13, 0.945, "Mu2e simulation, MDC2025be_best_v2_0 reduced tracker, Mix1BB")
    for i, line in enumerate(extra_text):
        tx.DrawLatex(0.58, 0.84 - 0.055 * i, line)

    bot.cd()
    lo = 0.95 if (r - sr)[ok].min() > 0.96 else 0.85
    hi = 1.05 if (r + sr)[ok].max() < 1.04 else 1.15
    fb = bot.DrawFrame(edges[0], lo, edges[-1], hi)
    fb.GetXaxis().SetTitle(xtitle)
    fb.GetYaxis().SetTitle("e^{+} / e^{-}")
    for ax, ts, ls in ((fb.GetXaxis(), 0.11, 0.095), (fb.GetYaxis(), 0.10, 0.085)):
        ax.SetTitleSize(ts)
        ax.SetLabelSize(ls)
    fb.GetYaxis().SetTitleOffset(0.58)
    fb.GetXaxis().SetTitleOffset(1.1)
    fb.GetYaxis().SetNdivisions(505)
    band.Draw()
    l1 = ROOT.TLine(edges[0], r_all, edges[-1], r_all)
    l1.SetLineColor(C_TXT2)
    l1.SetLineWidth(2)
    l1.Draw()
    gr = graph(xc[ok], r[ok], xe[ok], sr[ok], C_REF, 20)
    gr.Draw("P")
    bot.RedrawAxis()
    os.makedirs(FIG, exist_ok=True)
    c.SaveAs(os.path.join(FIG, f"{name}.png"))
    c.SaveAs(os.path.join(FIG, f"{name}.pdf"))
    return xc[ok], r[ok], sr[ok]


def main():
    res = {}
    for t in TAGS:
        d, _, _ = A.load(t)
        res[t] = (d, A.event_level(d, A.CHARGE[t]))
    k = {t: int(res[t][1]["all"].sum()) for t in TAGS}
    e = {t: A.binom(k[t], NGEN) for t in TAGS}
    r_all, s_all = A.ratio_err(e[TAGS[1]][0], e[TAGS[1]][1], e[TAGS[0]][0], e[TAGS[0]][1])

    # vs true momentum: denominator = flat generated count per bin
    edges = np.arange(99., 121., 1.)
    counts = {t: np.histogram(res[t][1]["pgen"][res[t][1]["all"]], bins=edges)[0] for t in TAGS}
    den = {t: np.full(len(edges) - 1, NGEN * (edges[1] - edges[0]) / (PMAX - PMIN)) for t in TAGS}
    out = make_plot(edges, counts, den, "True momentum p_{gen} [MeV/c]", "set79_ratio_vs_pgen", r_all, s_all,
                    ["Efficiency per generated e^{+} or e^{-}", "(flat 70-120 MeV/c, 7.5#times10^{6} each)"])
    print("true p: bin centre, ratio, err")
    for x, rr, ss in zip(*out):
        print(f"  {x:6.1f} {rr:.4f} {ss:.4f}")

    # vs reco momentum (100-110 window): same normalization, so the ratio is a ratio of selected counts
    edges = np.arange(100., 110.5, 1.)
    counts = {t: np.histogram(res[t][1]["preco"][res[t][1]["all"]], bins=edges)[0] for t in TAGS}
    den = {t: np.full(len(edges) - 1, NGEN * (edges[1] - edges[0]) / (PMAX - PMIN)) for t in TAGS}
    out = make_plot(edges, counts, den, "Reconstructed momentum p_{front} [MeV/c]", "set79_ratio_vs_preco", r_all, s_all,
                    ["Selected events / generated e^{+} or e^{-}", "(N_{gen} per 1 MeV/c of the flat spectrum)"])
    print("reco p: bin centre, ratio, err")
    for x, rr, ss in zip(*out):
        print(f"  {x:6.1f} {rr:.4f} {ss:.4f}")


if __name__ == "__main__":
    main()
