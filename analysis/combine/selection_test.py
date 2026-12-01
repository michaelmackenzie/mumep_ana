#! /usr/bin/env python3
"""Estimate the sensitivity of a test selection: re-fill the dataset histograms with the selection, build a
histogram-template model, and for mu- --> e+ (mumep) also an envelope model, fit to the Asimov data of the template model.

    ./selection_test.py "trk_t0 > 540" t0_540 [-p mumep] [-s "45"] [-c "1000"]

1. make_selection_hists.C writes the histograms to test_hists/<tag>/ (the selection uses the selection tree branch
   names; "1" for no extra cut).
2. build_model.py builds the template model <tag>_hists and, for mumep only, the envelope model <tag>_env (fitted
   signal shape), whose data is the template model's Asimov data set (--data-model), in models/.
3. Combine: the template model's own Asimov limit; for mumep also the limit of the envelope model on that data (its
   observed limit), the sensitivity estimate there. mu- --> e- (mumem) has no envelope model.

Options: --crv-from-tree (sets without a CRV veto or CRV-tagged copy, e.g. 81: veto from the --crv-tag cut, by default
on trk_crv_raw_dt, and the inverted veto fills S+1000, which only gives build_model.py the cosmic shape; trees with
trk_crv_prior_dt reproduce the ConvAna veto exactly with --crv-tag "trk_crv_prior_dt > 0. && trk_crv_prior_dt < 150."),
--target NAME (mu- --> e- signal and DIO of a stopping-target design, also re-filled), --categories "CUT1; CUT2" (split each set S into the channels S + 100,
S + 200, ... of one model, e.g. "trk_cos > 0.68; trk_cos <= 0.68"), --no-limits, --work-dir DIR (test_hists/ and models/ go
there), --datasets (default: only the datasets of the model's components are re-filled), --no-plots (the models are
built with build_model.py --plots by default), --cc (also the cut-and-count model and its Asimov limit).
Example, a target design with set 81 (no CRV in the tree selection), models only:

    ./selection_test.py "trk_cluster > 0. && trk_opa == 0 && trk_ntsda == 0 && <cuts>" tgt85 -p mumem -s "81" \\
        --crv-from-tree --target nominal --no-limits --work-dir <scratch>

Outputs: test_hists/<tag>/ holds the histograms, logs/, the Combine outputs in combine/, and summary.txt.
"""

import argparse
import ast
import glob
import os
import re
import shlex
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
# Base selection sets defined in Mu2eEvtAna's ConvAna (hist_sets): --categories does not write to these
CONVANA_SETS = {0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12, 13, 14, 15, 16, 20, 21, 22, 23, 24, 25, 30, 31, 34, 35, 40, 41, 42,
                43, 45, 46, 47, 50, 60, 62, 65, 66, 73, 74, 75, 77, 78, 79, 80, 81, 85, 86, 87, 88, 89}


def read_samples():
    """TARGETS and TARGET_HIST_PATH of samples.py (read without importing it: that needs mu2ecombine and ROOT; the
    values are literals and arithmetic)."""
    with open(os.path.join(HERE, "samples.py")) as f:
        nodes = [n for n in ast.parse(f.read()).body if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name)
                 and n.targets[0].id in ("TARGETS", "TARGET_HIST_PATH")]
    values = {n.targets[0].id: eval(compile(ast.Expression(n.value), "samples.py", "eval"), {"__builtins__": {}})
              for n in nodes}
    return values["TARGETS"], values["TARGET_HIST_PATH"]


def model_datasets(process, offsets, rmc_flat, target=False):
    """Dataset keys (samples.dataset_info) of the components the model uses, following build_model.py: the signal and
    background_components of each region (signal region and control-region offsets). A charge-inverted region (offset
    4000, combined with 1000/2000) selects the other charge; mu- --> e- models the internal RMC only there. With a
    target, the mu- --> e- signal and DIO come from the target samples (re-filled separately)."""
    charge_inverted = any(int(o) >= 4000 for o in offsets)
    keys = [process, "cosmic", "rpc_ext", "rpc_int", "pbar"]
    if process == "mumem" or charge_inverted:  # a region with e- tracks
        keys.append("dio")
    if process == "mumep":
        keys += (["rmc_ext"] if rmc_flat else ["rmc_ext_0n", "rmc_ext_1n"]) + ["rmc_int_0n", "rmc_int_1n"]
    else:
        keys += ["rmc_ext"] + (["rmc_int"] if charge_inverted else [])
    if target:
        keys = [k for k in keys if k not in ("mumem", "dio")]
    return keys


# the ROOT macros run with the samples.py dataset list
RUN_MACRO = f"{shlex.quote(sys.executable)} {shlex.quote(os.path.join(HERE, '..', 'run_macro.py'))}"


def run(command, log, cwd=HERE):
    """Run a command (a string, through the shell), logging it and its output; exit on failure."""
    print(command)
    with open(log, "w") as f:
        f.write(command + "\n\n")
        f.flush()
        status = subprocess.run(command, shell=True, cwd=cwd, stdout=f, stderr=subprocess.STDOUT).returncode
    if status != 0:
        sys.exit(f"selection_test.py: command failed, see {log}")
    return open(log).read()


def limit(text, label):
    values = re.findall(rf"{re.escape(label)}:\s*r\s*<\s*([-\d.eE+]+)", text)
    return values[-1] if values else "n/a"


def main():
    TARGETS, TARGET_HIST_PATH = read_samples()
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("selection", help="cut on top of the set selection, e.g. \"trk_t0 > 540\" (\"1\": none)")
    parser.add_argument("tag", help="test name")
    parser.add_argument("-p", "--process", default="mumep", choices=("mumem", "mumep"))
    parser.add_argument("-s", "--selections", default="45", help="selection sets, quoted (default: %(default)s)")
    parser.add_argument("-c", "--control-regions", default="", help="control region offsets, quoted; their sets "
                                                                       "are re-filled with the same selection")
    parser.add_argument("--cl", default="0.9", help="confidence level (default: %(default)s)")
    parser.add_argument("--rmax", default=None, help="upper bound of r (default: 1000 for mumep, 100 otherwise)")
    parser.add_argument("--cc", action="store_true", help="also build the cut-and-count model of the template model "
                        "(<hists model>/cc/) and report its Asimov limit")
    parser.add_argument("--plots", action=argparse.BooleanOptionalAction, default=True,
                        help="build_model.py --plots: expected stacks and fit figures in each model's figures/ "
                             "(default: %(default)s; --no-plots to skip)")
    parser.add_argument("--model-args", default="", help="additional build_model.py arguments for both models")
    parser.add_argument("--fit-args", default="", help="additional Combine arguments for the limits")
    parser.add_argument("--crv-from-tree", action="store_true", help="apply the CRV veto (--crv-tag) to each "
                        "set and fill S+1000 with the inverted veto (for sets without a CRV veto or tagged copy)")
    parser.add_argument("--crv-tag", default="trk_crv_raw_dt > 0. && trk_crv_raw_dt < 150.",
                        help="--crv-from-tree: the CRV-tagged condition (default: %(default)s, the closest cluster only; "
                        "\"trk_crv_prior_dt > 0. && trk_crv_prior_dt < 150.\" is the ConvAna veto, any cluster)")
    parser.add_argument("--target", default=None, choices=sorted(TARGETS), help="stopping-target design (mumem): re-fill "
                        "its signal and DIO histograms too (from CONVANA_TARGET_HIST_PATH or the default) and use them")
    parser.add_argument("--no-limits", action="store_true", help="build the histograms and models, skip Combine")
    parser.add_argument("--work-dir", default=HERE, help="base directory of test_hists/ and models/ (default: here)")
    parser.add_argument("--datasets", default="", help="dataset keys to re-fill, quoted (default: the components of "
                        "the model, from --process, --control-regions, --target, and --rmc-flat in --model-args or "
                        "CONVANA_RMC_FLAT)")
    parser.add_argument("--categories", default="", help="';'-separated category cuts: each selection set S is split "
                        "into the channels S + 100, S + 200, ... with the cuts, e.g. \"trk_cos > 0.68; trk_cos <= 0.68\"")
    parser.add_argument("--skip-hists", action="store_true", help="use the existing test_hists/<tag>/ histograms")
    parser.add_argument("--skip-models", action="store_true", help="use the existing models")
    args = parser.parse_args()
    if args.target and args.process != "mumem":
        parser.error("--target: the stopping-target samples are mu- --> e- (mumem) samples")
    if args.target:
        args.tag = f"{args.tag}_{args.target}"
    work = os.path.abspath(args.work_dir)
    # the flat RMC photon sample replaces rmc_ext_0n/1n: also tell the macro, which maps rmc_ext to that sample
    model_args = shlex.split(args.model_args)
    flags = [a for a in model_args if a in ("--rmc-flat", "--no-rmc-flat")]  # the last one wins, as in argparse
    rmc_flat = (flags[-1] == "--rmc-flat" if flags
                else os.environ.get("CONVANA_RMC_FLAT", "").lower() in ("1", "true", "yes"))
    run_macro = RUN_MACRO + (" --rmc-flat" if rmc_flat else " --no-rmc-flat")
    rmax = args.rmax or ("1000" if args.process == "mumep" else "100")
    use_env = args.process == "mumep"  # the data-driven envelope background is for mu- --> e+ only

    outdir = os.path.join(work, "test_hists", args.tag)
    logdir, combdir = os.path.join(outdir, "logs"), os.path.join(outdir, "combine")
    os.makedirs(logdir, exist_ok=True)
    os.makedirs(combdir, exist_ok=True)
    selections = args.selections.split()
    offsets = args.control_regions.split()
    datasets = args.datasets or " ".join(model_datasets(args.process, offsets, rmc_flat, bool(args.target)))
    categories = [c.strip() for c in args.categories.split(";") if c.strip()]
    # The model sets: the selection sets, or with categories set S + 100 i for category i (from 1) of set S
    model_selections = selections
    if categories:
        model_selections = [str(int(s) + 100 * (i + 1)) for s in selections for i in range(len(categories))]
        for m in model_selections:
            if int(m) >= 1000 or int(m) in CONVANA_SETS:
                parser.error(f"--categories: category set {m} is not a free set below 1000")
    # (input set, output set, category cut) of each re-filled set, control-region sets included
    fills = []
    for s in selections:
        for i, cat in enumerate(categories or [None]):
            out = int(s) + (100 * (i + 1) if categories else 0)
            fills += [(int(s) + int(o), out + int(o), cat) for o in ["0"] + offsets]
    sets = [str(out) for _, out, _ in fills]
    print(f">>> Selection test {args.tag}: \"{args.selection}\" on sets {' '.join(sets)}")
    for s in selections if categories else []:
        for i, cat in enumerate(categories):
            print(f"    category {i + 1}: set {s} --> set {int(s) + 100 * (i + 1)}: {cat}")

    # 1) Dataset histograms with the test selection
    if not args.skip_hists:
        cut = args.selection.replace('"', '\\"')
        both = lambda *cuts: " && ".join(f"({c})" for c in cuts if c)
        tokens, set_cuts = [], []
        for src, out, cat in fills:
            tokens.append(str(out) if src == out else f"{src}>{out}")
            if args.crv_from_tree:
                # the CRV veto from the tree (--crv-tag): S gets the veto, S+1000 the inverted veto
                tagged = f"({args.crv_tag})"
                tokens.append(f"{src}>{out + 1000}")
                set_cuts += [f"{out}:{both(cat, '!' + tagged)}", f"{out + 1000}:{both(cat, tagged)}"]
            elif cat:
                set_cuts.append(f"{out}:{both(cat)}")
        set_cuts = ";".join(set_cuts).replace('"', '\\"')
        tail = f', "{set_cuts}"' if set_cuts else ""
        macro = f'make_selection_hists.C("{" ".join(tokens)}", "{cut}", "{outdir}"'
        print(f">>> Re-filling the datasets: {datasets}")
        macro += f', "{datasets}", true{tail})'
        text = run(f"{run_macro} {shlex.quote(macro)}", os.path.join(logdir, "make_selection_hists.log"))
        print("\n".join(line for line in text.splitlines() if "selected" in line))
        if args.target:
            # the target's signal and DIO come from the target histogram directory, written to the same directory
            tdir = os.path.join(os.environ.get("CONVANA_TARGET_HIST_PATH") or TARGET_HIST_PATH, "")
            names = " ".join([TARGETS[args.target][0][0], TARGETS[args.target][1][0]])
            # copy_all: the other sets of these files (e.g. set 10 for the DIO tail) are needed by the model
            macro = f'make_selection_hists.C("{" ".join(tokens)}", "{cut}", "{outdir}", "{names}", true, "{set_cuts}")'
            text = run(f"CONVANA_HIST_PATH={shlex.quote(tdir)} {run_macro} {shlex.quote(macro)}",
                       os.path.join(logdir, "make_selection_hists_target.log"))
            print("\n".join(line for line in text.splitlines() if "selected" in line))

    # 2) Template and envelope models
    name = "_".join([args.process] + model_selections + [f"cr{o}" for o in offsets])
    hists_dir = os.path.join(work, "models", f"{name}_{args.tag}_hists")
    env_dir = os.path.join(work, "models", f"{name}_{args.tag}_env")
    common = (f"{shlex.quote(sys.executable)} build_model.py -p {args.process} "
              f"-s {shlex.quote(' '.join(model_selections))} "
              f"--hist-path {shlex.quote(outdir)} --exposure run1a")
    if args.plots:
        common += " --plots"
    if args.target:
        common = f"CONVANA_TARGET_HIST_PATH={shlex.quote(outdir)} {common} --target {args.target}"
    if offsets:
        common += f" -c {shlex.quote(args.control_regions)}"
    if args.model_args:
        common += f" {args.model_args}"
    if not args.skip_models:
        # the environment would switch the model types: the options below set them
        for var in ("CONVANA_HIST_PDFS", "CONVANA_USE_ENV"):
            os.environ.pop(var, None)
        names = f"{args.tag}_hists" + (f" and {args.tag}_env" if use_env else "")
        print(f">>> Building the model(s) {names} (logs in {logdir})")
        no_cc = "" if args.cc else " --no-cc"
        run(f"{common}{no_cc} -t {args.tag}_hists -o {shlex.quote(hists_dir)}", os.path.join(logdir, "model_hists.log"))
        if use_env:
            run(f"{common} --no-cc -t {args.tag}_env -o {shlex.quote(env_dir)} --envelope --functions "
                f"--data-model {shlex.quote(hists_dir)}",
                os.path.join(logdir, "model_env.log"))
    cc_dir = os.path.join(hists_dir, "cc")
    model_dirs = ([("hists", hists_dir)] + ([("env", env_dir)] if use_env else [])
                  + ([("cc", cc_dir)] if args.cc else []))
    for _, d in model_dirs:
        if not os.path.isfile(os.path.join(d, "combined.txt")):
            sys.exit(f"selection_test.py: model {d} not found")

    # 3) Limits
    if args.no_limits:
        lines = [f"tag            : {args.tag}", f"selection      : {args.selection}", f"sets           : {' '.join(sets)}",
                 *[f"category {m:6s}: {c}" for m, c in zip(model_selections, categories * len(selections))],
                 f"hists model    : {hists_dir}", *([f"env model      : {env_dir}"] if use_env else []),
                 *([f"cc model       : {cc_dir}"] if args.cc else []), "limits         : skipped (--no-limits)"]
        with open(os.path.join(outdir, "summary.txt"), "w") as f:
            f.write("\n".join(lines) + "\n")
        print("\n".join(lines))
        return
    options = (f"--rMin 0. --rMax {rmax} --cl {args.cl} --cminDefaultMinimizerStrategy=1 --cminApproxPreFitTolerance 0.1"
               " --cminPreScan --cminPreFit 1 --rAbsAcc 0.001 --rRelAcc 0.001 --cminRunAllDiscreteCombinations"
               " --X-rtd REMOVE_CONSTANT_ZERO_POINT=1 --X-rtd MINIMIZER_freezeDisassociatedParams"
               " --X-rtd MINIMIZER_multiMin_hideConstants")
    if args.fit_args:
        options += f" {args.fit_args}"
    results = {}
    extras = {"hists": " -t -1 --noFitAsimov", "env": "", "cc": " -t -1 --noFitAsimov"}
    for kind, d in model_dirs:
        extra = extras[kind]
        with open(os.path.join(d, "commands.sh")) as f:
            t2w = next(line.strip() for line in f if line.startswith("text2workspace.py"))
        run(t2w, os.path.join(logdir, f"t2w_{kind}.log"), cwd=d)
        label = f"{args.tag}_{kind}"
        what = {"env": "the envelope model on the template-model Asimov data",
                "hists": "the template model on its own Asimov data",
                "cc": "the cut-and-count model on its own Asimov data"}[kind]
        print(f">>> Limit of {what}")
        results[kind] = run(f"combine -M AsymptoticLimits model.root {options}{extra} -n .{label}",
                            os.path.join(logdir, f"limit_{kind}.log"), cwd=d)
        for path in glob.glob(os.path.join(d, f"higgsCombine.{label}.AsymptoticLimits.*.root")):
            shutil.move(path, os.path.join(combdir, os.path.basename(path)))

    # 4) Summary
    lines = [f"tag            : {args.tag}",
             f"selection      : {args.selection}",
             f"sets           : {' '.join(sets)}",
             *[f"category {m:6s}: {c}" for m, c in zip(model_selections, categories * len(selections))],
             f"hists model    : {hists_dir}",
             *([f"env model      : {env_dir}"] if use_env else []),
             *([f"cc model       : {cc_dir}"] if args.cc else []),
             f"{args.cl} CL limits on r:"]
    if use_env:
        env = results["env"]
        lines += [f"  envelope fit to the MC-template Asimov : {limit(env, 'Observed Limit')}",
                  f"    expected 16% / 50% / 84%             : {limit(env, 'Expected 16.0%')} / "
                  f"{limit(env, 'Expected 50.0%')} / {limit(env, 'Expected 84.0%')}"]
    lines.append(f"  histogram model on its own Asimov      : {limit(results['hists'], 'Observed Limit')}")
    if args.cc:
        lines.append(f"  cut-and-count model on its own Asimov  : {limit(results['cc'], 'Observed Limit')}")
    with open(os.path.join(outdir, "summary.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f">>> Summary written to {os.path.join(outdir, 'summary.txt')}")


if __name__ == "__main__":
    main()
