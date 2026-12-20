#!/usr/bin/env bash
# Checks of the radialTorsionalRing reference solution (README.md, FINDINGS_17DEC.md).
#   bash REPRODUCE.sh full    all calculations, then the analysis (about 2 h on one core). This is the only mode that
#                             runs from the repository: it writes the .npz histories, and the analysis writes *.rerun.log
#   bash REPRODUCE.sh quick   analysis only (about 8 min); needs the .npz histories of the private evidence archive
# Requires Python 3 with numpy, scipy and mpmath (versions used: ENVIRONMENT.txt), and an x86_64 platform, where
# np.longdouble is x87 80-bit extended precision. One thread per job.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mode=${1:-}
case "$mode" in full|quick) ;; *) echo "usage: bash REPRODUCE.sh full|quick" >&2; exit 2;; esac
cd "$(dirname "$0")"
if [ "$mode" = quick ]; then
  for f in c1/fixed_combined_f64_mp0_n8.npz c2/cf_td.npz c2/ref_E2e+07.npz c2/ref_E2e+08.npz; do
    [ -f "$f" ] || { echo "quick needs the .npz histories of the evidence archive ($f is missing); run 'full'" >&2; exit 1; }
  done
fi
# The scripts import rt_reference.py from this directory; use the tutorial's copy (git-ignored here).
[ -f rt_reference.py ] || cp ../scripts/rt_reference.py .
py() { python3 -I "$@"; }

if [ "$mode" = full ]; then
  cd c1
  # adaptive Radau exactly as make_reference.py (Ns=20, Nf=32), atol as in rt.solve ("orig") or tightened with rtol
  for m in torsion radial combined; do
    py run_radau.py $m 1e-11 orig
    for r in 1e-12 1e-13; do py run_radau.py $m $r orig; done
    for r in 1e-11 1e-12 1e-13; do py run_radau.py $m $r tight; done
    # fixed-step Radau IIA: float64 with rt_reference matrices (mp 0), float64 and x87 with 40-digit matrices (mp 1)
    for n in 1 2 4 8; do py run_fixed.py $m f64 0 $n; done
    for n in 2 4 8; do py run_fixed.py $m f64 1 $n; py run_fixed.py $m ld 1 $n; done
  done
  # spatial refinement Ns = 48, 64 (Nf = 32)
  for Ns in 48 64; do
    py run_radau.py combined 1e-11 orig $Ns 32
    for n in 4 8 16; do py run_fixed.py combined f64 1 $n $Ns 32; done
    for n in 8 16; do py run_fixed.py combined ld 1 $n $Ns 32; done
    py run_radau.py torsion 1e-11 orig $Ns 32
    py run_fixed.py torsion f64 1 4 $Ns 32
    py run_fixed.py torsion ld 1 8 $Ns 32
  done
  cd ../c2
  py run_ref.py 2e7      # reference with Ns=16, Nf=32, rtol 1e-10, theta0=1e-3, 70 s
  py run_ref.py 2e8      # 6-14 min
  py compare_td.py       # closed form vs time-domain eigenmode solver, writes cf_td.npz
  cd ..
fi

suffix=.rerun   # never overwrite the stored logs
(cd c1 && py test_rtgen.py      > test_rtgen"$suffix".log 2>&1)
(cd c1 && py compare.py         > compare_main"$suffix".log 2>&1)
(cd c1 && py compare_ns.py      > compare_ns"$suffix".log 2>&1)
(cd c2 && py refine_cf.py       > refine_cf"$suffix".log 2>&1)
(cd c2 && py cf_vs_td_M.py      > cf_vs_td_M"$suffix".log 2>&1)
(cd c2 && py residuals.py       > residuals"$suffix".log 2>&1)
(cd c2 && py td_with_omegaB.py 2e7 > td_omegaB_2e7"$suffix".log 2>&1)
echo "done; compare the logs with FINDINGS_17DEC.md"
