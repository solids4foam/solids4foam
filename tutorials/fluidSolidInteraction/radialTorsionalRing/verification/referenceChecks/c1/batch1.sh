export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for mem in torsion radial combined; do
 for r in 1e-12 1e-13; do timeout 2700 python3 -I run_radau.py $mem $r orig; done
 for r in 1e-11 1e-12 1e-13; do timeout 2700 python3 -I run_radau.py $mem $r tight; done
 for n in 1 2 4 8; do timeout 2700 python3 -I run_fixed.py $mem f64 0 $n; done
 for n in 2 4 8; do timeout 2700 python3 -I run_fixed.py $mem f64 1 $n; timeout 2700 python3 -I run_fixed.py $mem ld 1 $n; done
done
