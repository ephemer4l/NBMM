#!/usr/bin/env bash
# The searches behind Remark 2. Needs PySAT (pip install python-sat) and a C compiler.
set -euo pipefail
cd "$(dirname "$0")"
# N = 3, every odd p: the 36 moduli with at least two distinct prime factors and phi(m) < 27 (all UNSAT)
python3 -I coeff_readout.py 3 6 10 12 14 15 18 20 21 22 24 26 28 30 33 34 35 36 38 39 40 42 44 45 46 48 50 52 54 \
  56 60 66 70 72 78 84 90
# N = 3, every odd p: m = 1 and m = 2, and as a check of Theorem 2 the prime powers m >= 3 with phi(m) < 27 (all UNSAT)
python3 -I coeff_readout.py 3 1 2 3 4 5 7 8 9 11 13 16 17 19 23 25 27 32
# N = 2, every odd p and p = 2: every m with phi(m) < 8 (all UNSAT)
python3 -I coeff_readout.py 2 1 2 3 4 5 6 7 8 9 10 12 14 18
python3 -I coeff_readout.py 2 --p 2 1 2 3 4 5 6 7 8 9 10 12 14 18
# N = 3, p = 2: m = 1 and the prime powers with phi(m) < 27 (all UNSAT)
python3 -I coeff_readout.py 3 --p 2 1 2 3 4 5 7 8 9 11 13 16 17 19 23 25 27 32
# N = 3, p = 2: the 36 moduli with at least two distinct prime factors and phi(m) < 27 (all UNSAT). m = 72, 78
# and 84 take search_by_cases.py, and m = 90 search_by_subcases.py, which splits the cases further so that all cores work on one
# case. These take hours (README.md).
python3 -I coeff_readout.py 3 --p 2 6 10 12 14 15 18 20 21 22 24 26 28 30 33 34 35 36 38 39 40 42 44 45 46 48 \
  50 52 54 56 60 66 70
python3 -I search_by_cases.py --results rerun_by_cases.txt 72 78 84
python3 -I search_by_subcases.py --results rerun_by_subcases.txt 90
# p = 2, N = 2, m = 27: embeddings in which f(i,j) + g(j,l) depends on j (SAT)
python3 -I coeff_readout.py 2 --p 2 --depends 27
# controls with a witness (SAT): N = 2, m = 16 and N = 3, m = 64
python3 -I coeff_readout.py 2 16
python3 -I coeff_readout.py 3 64
# independent brute force for N = 2, without a SAT solver (mode 0: every odd p, mode 2: p = 2)
gcc -O2 -o brute_force_n2 brute_force_n2.c
for m in 1 2 3 4 5 6 7 8 9 10 12 14 18 15 16; do ./brute_force_n2 "$m" 0; ./brute_force_n2 "$m" 2; done
