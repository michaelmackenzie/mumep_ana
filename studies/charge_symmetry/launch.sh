#!/bin/bash
# Run Set79Study over the flat e-/e+ reduced-tracker samples: NT single-threaded processes per sample.
# Usage (fresh shell, no other environment set up):
#   studies/charge_symmetry/launch.sh <scratch output dir> [NT=9]
# Then: slim.py <scratch output dir> writes outputs/Set79Study.<tag>.root.
# The processes read over xrootd, so a valid token is needed (getToken). 2 x NT cores are used.
set -e
OUTDIR=${1:?usage: launch.sh <scratch output dir> [processes per sample]}
NT=${2:-9}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
WORK=$(cd "$HERE/../../.." && pwd)   # muse work area holding Mu2eEvtAna and mumep_ana
FL=$WORK/Mu2eEvtAna/file_lists

cd "$WORK"
source /cvmfs/mu2e.opensciencegrid.org/setupmu2e-art.sh >/dev/null 2>&1
muse setup >/dev/null 2>&1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

mkdir -p "$OUTDIR"/lists "$OUTDIR"/logs
cd "$OUTDIR"
declare -A DS=([fele0b1s5r0102]=nts.mu2e.FlateMinusMix1BB.MDC2025be_best_v2_0.root.files
               [fpos0b1s5r0102]=nts.mu2e.FlatePlusMix1BB.MDC2025be_best_v2_0.root.files)
pids=()
for tag in "${!DS[@]}"; do
  split -n l/$NT -d -a 2 "$FL/${DS[$tag]}" lists/${tag}_
  for f in lists/${tag}_*; do
    i=${f##*_}
    root.exe -q -b -l "$HERE/run_thread.C(\"$f\", \"set79.${tag}.t${i}\")" > logs/${tag}_${i}.log 2>&1 &
    pids+=($!)
  done
done
fail=0
for p in "${pids[@]}"; do wait $p || fail=$((fail+1)); done
echo "DONE failures=$fail (outputs: $OUTDIR/ConvAna.set79.*.root)"
