export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for Ns in 48 64; do
  timeout 2700 python3 -I run_radau.py combined 1e-11 orig $Ns 32
  timeout 2700 python3 -I run_fixed.py combined f64 1 4 $Ns 32
  timeout 2700 python3 -I run_fixed.py combined f64 1 8 $Ns 32
done
for Ns in 48 64; do timeout 2700 python3 -I run_radau.py torsion 1e-11 orig $Ns 32; timeout 2700 python3 -I run_fixed.py torsion f64 1 4 $Ns 32; done
