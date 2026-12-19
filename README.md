# Homomorphic Matrix Multiplication with Sub-Cubic Ring Degree

This repository contains the code of the paper *Homomorphic Matrix Multiplication with Sub-Cubic Ring Degree* by Efe Izbudak, Kübra Kaytancı, Ferruh Özbudak and Erkay Savaş: the HElib benchmarks of Section 6, the program for Theorem 5 and the searches of Remark 2.

## Contents

The benchmarks multiply two encrypted $N \times N$ matrices over $\mathbb{F}_p$ in the BGV scheme of HElib 2.3.0, on one thread.

- `bench_nbmm` cuts the matrices into $16 \times 16$ blocks and encodes each block in the tensor factors of $\mathbb{Z}[x]/\langle \Phi_m(x) \rangle$ with $m = m_1 m_2 m_3$, so that one ciphertext-ciphertext multiplication followed by the trace of the middle factor gives a block of the product. The blocks are combined by the cubic block product or by Strassen's recursion (Algorithm 3). The product comes out in our output format, which the client decodes.
- HEMat of Zheng, Li and Wang (ePrint 2023/1649) is the baseline. It keeps the product in the input format, and to do so it converts every block of the two operands once.
- HEMat_nonsquare, the code that the published version of their paper (Designs, Codes and Cryptography 93, 2025) names, leaves the product to the client to decode, as ours does. We run our cubic block product in the ring and on the matrices of HEMat_nonsquare.
- An operation counter, preloaded into separate runs, counts the HElib operations of one product for each method.
- `bench_pow2` runs the server-side Strassen packing of Theorem 5.
- `searches/` holds the SAT searches of Remark 2.

Our programs decrypt their results and compare them with the products of the plaintext matrices. HEMat_nonsquare writes its decrypted and its plaintext products to files, and `scripts/benchmark.py` compares them.

## Requirements

- Linux on x86-64, GCC with OpenMP, CMake 3.16 or later, make, git, perl, curl or wget, and Python 3
- GMP 6.2.0 or later with its headers (`libgmp-dev` on Debian and Ubuntu)
- for the second security estimate, Sage, for which `passagemath-standard` from PyPI also works (see `notebooks/colab.ipynb`)
- for the searches, PySAT (`pip install python-sat`)

`scripts/install.sh` downloads and builds everything else. The benchmarks need about 0.5 GB of memory, and `bench_pow2` needs about 3.5 GB.

## Installation

```
git clone https://github.com/ephemer4l/NBMM.git
cd NBMM
bash scripts/install.sh
```

The script needs no root. It builds NTL 11.5.1 and HElib 2.3.0 into `deps/helib`, clones HEMat, HEMat_nonsquare and, if Sage is installed, the lattice estimator at fixed commits into `deps/`, builds the programs of `src/` into `build/` and runs one test of HEMat, `bench_nbmm`, `zlw25_nonsquare` and `bench_pow2`. When a system package is missing, it stops and prints the command that installs it. With `env HELIB=/path bash scripts/install.sh` it uses NTL and HElib from another prefix, which must hold the same versions, with NTL built with threads. The header of the script lists its other settings.

## Reproducing the results

```
bash scripts/run_all.sh
```

runs `scripts/install.sh`, which is quick once everything is built, then every benchmark of the paper with 100 timed runs each. The results go to `results/<date and time>/`, or to `results/<name>/` with `env NAME=<name> bash scripts/run_all.sh`. `env TRIALS=3 SIZES=16 bash scripts/run_all.sh` is a short check with 3 runs and $N = 16$ only. For steady timings, run it on AC power, with the CPU governor set to `performance` and nothing else running.

| In the paper | Program | Output in `results/<name>/` |
|---|---|---|
| Table 2, latency | `scripts/benchmark.py` | `tables.txt`, `timings.csv` |
| Table 3, operation counts | `scripts/benchmark.py` | `tables.txt`, `counts.csv` |
| Table 2, security estimates | `scripts/benchmark.py` with `scripts/security.py` | `tables.txt`, `rings.csv` |
| Remark 11, comparison with HEMat_nonsquare | `scripts/benchmark.py` | `tables.txt`, `timings.csv`, `counts.csv` |
| Section 6, timing of Theorem 5 | `build/bench_pow2` | `bench_pow2.txt` |
| Remark 2 | `searches/run_quick.sh`, `searches/run_paper.sh` | standard output |

### Latency and operation counts

`python3 scripts/benchmark.py` runs these configurations, where bits is the bit size of the modulus chain requested from HElib.

| $N$ | $p$ | $(m_1, m_2, m_3)$ | $n$ | bits | Methods |
|---|---|---|---|---|---|
| 16, 32 | 65537 | (17, 19, 25) | 5760 | 110 | HEMat, Cubic, Strassen |
| 16, 32 | $2^{31}-1$ | (27, 19, 25) | 6480 | 120, 150 | HEMat, Cubic, Strassen |
| 64, 128 | 65537 | (17, 19, 25) | 5760 | 170 | Cubic, Strassen |

HEMat chooses its rings and bit sizes itself. Its code has configurations for $N \in \{16, 32, 64\}$, and we run it for $N \le 32$. Our programs run in the same rings and, for $N \le 32$, request the same bit sizes. The middle factor is $m_2 = 19$ in every ring, and its trace, of degree 18, is evaluated as a tower of degrees 3 and 6.

Each program times only the homomorphic evaluation, on ciphertexts encrypted beforehand, and a latency is the mean of the 25 fastest of the 100 timed runs. Every run of our programs evaluates the same ciphertexts, and the program decrypts the product of the first run and compares it with $AB$ computed in the clear. HEMat times one product per start, so it is started 100 times. Its products are not checked here. The operation counts come from separate runs with `build/libopcount.so` (`src/opcount.cpp`) preloaded. Such a run evaluates one product, except for HEMat_nonsquare, whose start evaluates ten products, and its counts are divided by ten. The counter intercepts the member functions of `helib::Ctxt` and counts the ciphertext-ciphertext multiplications, plaintext-ciphertext multiplications, automorphisms, additions and key switchings that a program asks for. `counts.csv` also has the relinearizations, the automorphisms of ciphertext parts and the modulus switchings inside HElib. The timed runs never load the counter.

`python3 scripts/benchmark.py --help` lists the options: `--trials`, `--sizes` to run some dimensions only, `--no-counts`, `--no-sage`, `--seed` for the input matrices and `--out`.

### Comparison with HEMat_nonsquare

HEMat_nonsquare takes for $m_1, m_2, m_3$ three primes larger than the dimensions and for $p$ the least prime $p \equiv 1 \pmod m$ with $p > 2^{16}$. For $N = 16$ this gives $(17, 19, 23)$ and $p = 133723$. The benchmark runs our cubic block product in this ring with this $p$, on the first of the ten pairs of matrices that HEMat_nonsquare multiplies in each start, and times 100 products of each. For $N = 32$ HEMat_nonsquare chooses $(37, 41, 43)$ with $n = 60480$, and the comparison runs for $N = 16$.

### Security estimates

For every ring, `build/ring_info` builds the HElib context and prints the ring degree $n = \varphi(m)$, the bit size of the full modulus $Q$ (the ciphertext primes and the special primes) and HElib's estimate `securityLevel`. `scripts/security.py` gives the same instance to the lattice estimator in Sage, with dimension $n$, a power of two as modulus, whose exponent is $\log_2 Q$ rounded to the nearest integer, a dense ternary secret and a discrete Gaussian error whose standard deviation is HElib's error parameter, which is $3.2\sqrt{m}$ when $m$ is not a power of two and $3.2$ when it is. HElib's `securityLevel` approximates the LWE estimator of August 2020 with this parameter divided by $Q$ as the noise rate. The estimate of the lattice estimator is the cheapest of the primal uSVP, primal BDD, dual and dual hybrid attacks. `python3 scripts/security.py m p bits [c]` prints both estimates for any ring.

### Theorem 5

`build/bench_pow2 32768 65537 4 320 3 100` multiplies $16 \times 16$ matrices over $\mathbb{F}_{65537}$ 100 times with the server-side Strassen packing of Theorem 5, for $N_b = 1$, $k = 4$ levels and $m = 2^{15}$. The server applies the digit maps of Strassen's $\mathsf{L}$ and $\mathsf{R}$ to the two operands, multiplies once and applies the digit maps of $\mathsf{D}$. This takes $21k = 84$ automorphisms and $24k = 96$ plaintext-ciphertext multiplications, with keys for $10k = 40$ automorphisms, as in Remark 4. The program checks that the decrypted result holds $AB$ in the output slots and zeros everywhere else, and it prints HElib's security estimate, the capacity before and after the product and the times. It needs about 3.5 GB of memory.

### Remark 2

`searches/README.md` describes the searches. `bash searches/run_quick.sh` runs the ones that take minutes: every search for $N = 2$, the dependence check for $m = 27$, the two controls and the brute force `searches/brute_force_n2.c`. `bash searches/run_paper.sh` runs all of them, which takes many hours. `searches/results.txt` and the other files of results hold the runs behind the remark.

## Output

`scripts/run_all.sh` writes these files to `results/<name>/`, and they name no path outside the repository:

- `machine.txt`: the date, the CPU, its number of cores, the number of runs and the version of this repository
- `summary.txt`: the steps and how long each took
- `benchmark.txt` and `tables.txt`: the output of `scripts/benchmark.py`, and its four tables
- `timings.csv`: every timed run, one row per run
- `counts.csv`: the operation counts of one product of each method, for every counter
- `rings.csv`: the rings with both security estimates and the methods that use them
- `bench_pow2.txt`: the output of `bench_pow2` and the security estimates of its ring

## The run in the paper

`results/p8600/` is the run behind Tables 2 and 3, Remark 11 and the timing of Theorem 5 in Section 6. It ran on one thread of an Intel Core 2 Duo P8600 at 2.4 GHz with `env NAME=p8600 bash scripts/run_all.sh`, and `summary.txt` gives the time of each step: 391 minutes for `scripts/benchmark.py` and 16 minutes for `bench_pow2`. The lattice estimator was not run there, since the processor lacks the SSE4.2 instructions that current builds of NumPy need, so the estimator column of its `rings.csv` is empty. The estimates depend only on the ring and the modulus, which are the same on every machine, and the paper takes them from the run of the Colab notebook below, whose outputs are in `results/colab/`. The paper rounds the estimates down from the values of `rings.csv`. `tables.txt` and `benchmark.txt` give them with one decimal, so 149.99 appears there as 150.0. Both runs used the commit that their `machine.txt` names, 3da6663. The history of this repository was later replaced by a single commit. Apart from comments, its programs and scripts differ from 3da6663 only in the security table of `scripts/benchmark.py`, which now prints the estimates with two decimals, in the messages that the scripts print when something is missing or a step fails, and in the notebook, which now writes the output of the searches into the folder of its own run.

## Google Colab

[`notebooks/colab.ipynb`](https://colab.research.google.com/github/ephemer4l/NBMM/blob/master/notebooks/colab.ipynb) runs `scripts/run_all.sh` with 5 timed runs per benchmark, installs Sage from PyPI for the lattice estimator and runs the quick searches. Colab's machines are shared, so its times only illustrate. The operation counts, the checks of the products and the security estimates are the same on every machine.

## Layout

```
CMakeLists.txt     build of the programs in src/
src/
  bench_nbmm.cpp   our cubic block product and block Strassen
  bench_pow2.cpp   the server-side Strassen packing of Theorem 5
  ring_info.cpp    ring parameters and HElib's security estimate
  opcount.cpp      counter of HElib operations, for LD_PRELOAD
  zlw25_main.cpp   entry point for HEMat_nonsquare
scripts/
  install.sh       dependencies and build
  run_all.sh       every benchmark of the paper
  benchmark.py     latency, operation counts and the comparison with HEMat_nonsquare
  security.py      security estimates
searches/          searches of Remark 2
notebooks/         Colab notebook
results/           the run in the paper and the run of the Colab notebook
```

## Citation

```bibtex
@misc{IKOS26,
  author = {Efe Izbudak and K{\"u}bra Kaytanc{\i} and Ferruh {\"O}zbudak and Erkay Sava{\c{s}}},
  title  = {Homomorphic Matrix Multiplication with Sub-Cubic Ring Degree},
  year   = {2026},
  note   = {Manuscript}
}
```

## License

The code in this repository is released under the GNU General Public License v3.0 (see `LICENSE`). NTL, HElib, HEMat, HEMat_nonsquare and the lattice estimator, which `scripts/install.sh` downloads, keep their own licenses.
