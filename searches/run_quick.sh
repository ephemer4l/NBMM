#!/usr/bin/env bash
# The searches behind Remark 2 that take minutes rather than hours: every modulus for N = 2, for odd p and for
# p = 2, the dependence check for m = 27, the two controls with a witness, and the independent brute force for
# N = 2. run_paper.sh runs all of them, including N = 3, which takes many hours.
# Needs PySAT (pip install python-sat) and a C compiler.
set -euo pipefail
cd "$(dirname "$0")"
# N = 2, every odd p and p = 2: every m with phi(m) < 8 (all UNSAT)
python3 -I coeff_readout.py 2 1 2 3 4 5 6 7 8 9 10 12 14 18
python3 -I coeff_readout.py 2 --p 2 1 2 3 4 5 6 7 8 9 10 12 14 18
# p = 2, N = 2, m = 27: embeddings in which f(i,j) + g(j,l) depends on j (SAT)
python3 -I coeff_readout.py 2 --p 2 --depends 27
# controls with a witness (SAT): N = 2, m = 16 and N = 3, m = 64
python3 -I coeff_readout.py 2 16
python3 -I coeff_readout.py 3 64
# independent brute force for N = 2, without a SAT solver (mode 0: every odd p, mode 2: p = 2)
gcc -O2 -o brute_force_n2 brute_force_n2.c
for m in 1 2 3 4 5 6 7 8 9 10 12 14 18 15 16; do ./brute_force_n2 "$m" 0; ./brute_force_n2 "$m" 2; done
