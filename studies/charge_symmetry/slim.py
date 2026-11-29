#!/usr/bin/env python3
"""Merge the per-process Set79Study outputs into outputs/Set79Study.<tag>.root, keeping only the set79 and Norm trees
(the raw outputs also hold the empty ConvAna histograms, ~30 MB per process). Usage: slim.py <launch.sh output dir>"""
import glob
import os
import sys

import ROOT

HERE = os.path.dirname(os.path.abspath(__file__))
TAGS = ("fele0b1s5r0102", "fpos0b1s5r0102")


def main(indir):
    os.makedirs(os.path.join(HERE, "outputs"), exist_ok=True)
    for tag in TAGS:
        files = sorted(glob.glob(f"{indir}/ConvAna.set79.{tag}.t*.root"))
        if not files:
            raise RuntimeError(f"no outputs for {tag} in {indir}")
        t, n = ROOT.TChain("Ana/Hist/set79"), ROOT.TChain("Ana/data/Norm")
        for f in files:
            t.Add(f)
            n.Add(f)
        out = os.path.join(HERE, "outputs", f"Set79Study.{tag}.root")
        fo = ROOT.TFile(out, "RECREATE")
        t.CloneTree(-1, "fast").Write("set79")
        n.CloneTree(-1, "fast").Write("Norm")
        fo.Close()
        print(f"{tag}: {len(files)} files -> {out}")


if __name__ == "__main__":
    main(sys.argv[1])
