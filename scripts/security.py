"""Security estimates of the BGV rings of the benchmarks.

A ring is given by m = m1 m2 m3, the plaintext modulus p, the bit size requested for the modulus
chain and the number c of columns of the key-switching matrices. The program build/ring_info
builds the HElib context and prints the ring degree n = phi(m), the bit size of the full modulus
(the ciphertext primes and the special primes), the width of the error and HElib's estimate.
The same LWE instance, of dimension n with the full modulus, a dense ternary secret and a
discrete Gaussian error of that width, then goes to the lattice estimator
(github.com/malb/lattice-estimator), which runs in Sage. Its estimate is the cheapest of the
primal uSVP, primal BDD, dual and dual hybrid attacks.

benchmark.py uses the two functions of this file. Run on its own, the script prints both
estimates for one ring:

    python3 scripts/security.py m p bits [c]
"""

import argparse
import os
import shutil
import subprocess
import sys
import tempfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Runs in Sage with the dimension, the bit size of the modulus, the standard deviation of the
# error and the folder of the estimator as arguments, and prints log2 of the cost of the cheapest
# attack. HElib samples a dense secret with coefficients -1, 0, 1 of probabilities 1/4, 1/2, 1/4,
# which is the centered binomial distribution of parameter 1.
ESTIMATOR_SCRIPT = """
import math
import sys

n, log_q, stdev, folder = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
sys.path.insert(0, folder)
from estimator import LWE, ND

params = LWE.Parameters(n=n, q=2**log_q, Xs=ND.CenteredBinomial(1), Xe=ND.DiscreteGaussian(stdev))
costs = []
for attack in (LWE.primal_usvp, LWE.primal_bdd, LWE.dual, LWE.dual_hybrid):
    try:
        costs.append(float(math.log2(attack(params)["rop"])))
    except Exception:
        pass
print(min(costs))
"""


def ring_info(program, m, p, bits, c=2, env=None):
    """Runs ring_info for one BGV context.

    Args:
        program: Path of the ring_info program.
        m: Cyclotomic index.
        p: Plaintext modulus.
        bits: Bit size requested for the modulus chain.
        c: Number of columns of the key-switching matrices.
        env: Environment of the process, with HElib's libraries on LD_LIBRARY_PATH.

    Returns:
        A dict with the ring degree "n", the bit size "log_q" of the full modulus, the standard
        deviation "stdev" of the error, the Hamming weight parameter "hwt" of the secret and
        HElib's estimate "helib".

    Raises:
        RuntimeError: If ring_info fails.
    """
    res = subprocess.run([program, str(m), str(p), str(bits), str(c)],
                         capture_output=True, text=True, env=env)
    names = {"PHI_M": "n", "FULL_MODULUS_BITS": "log_q", "ERROR_STDEV": "stdev",
             "SECRET_HWT": "hwt", "HELIB_SECURITY": "helib"}
    info = {}
    for line in res.stdout.splitlines():
        name, _, value = line.partition(":")
        if name in names:
            info[names[name]] = float(value)
    if res.returncode != 0 or len(info) != len(names):
        raise RuntimeError(f"ring_info {m} {p} {bits} {c} failed:\n{res.stderr[-2000:]}")
    info["n"] = int(info["n"])
    return info


def lattice_estimate(n, log_q, stdev, estimator_dir):
    """Estimates the security of an LWE instance with the lattice estimator.

    Args:
        n: Dimension, the ring degree phi(m).
        log_q: Bit size of the modulus, rounded to an integer.
        stdev: Standard deviation of the error.
        estimator_dir: Checkout of the lattice estimator.

    Returns:
        log2 of the cost of the cheapest attack, or None if Sage or the estimator is missing or
        no attack could be estimated.
    """
    if shutil.which("sage") is None or not os.path.isdir(estimator_dir):
        return None
    with tempfile.TemporaryDirectory() as tmp:
        script = os.path.join(tmp, "estimate.py")
        with open(script, "w") as f:
            f.write(ESTIMATOR_SCRIPT)
        res = subprocess.run(["sage", script, str(n), str(round(log_q)), repr(stdev), estimator_dir],
                             capture_output=True, text=True)
    try:
        return float(res.stdout.split()[-1])
    except (IndexError, ValueError):
        return None


def main():
    """Prints HElib's estimate and the lattice estimator's estimate for one ring."""
    parser = argparse.ArgumentParser(description="Security estimates of one BGV ring.")
    parser.add_argument("m", type=int, help="cyclotomic index")
    parser.add_argument("p", type=int, help="plaintext modulus")
    parser.add_argument("bits", type=int, help="bit size requested for the modulus chain")
    parser.add_argument("c", type=int, nargs="?", default=2,
                        help="columns of the key-switching matrices (default 2)")
    parser.add_argument("--build", default=os.path.join(REPO, "build"), help="build folder")
    parser.add_argument("--deps", default=os.environ.get("DEPS", os.path.join(REPO, "deps")),
                        help="folder of the dependencies (default deps)")
    args = parser.parse_args()

    helib = os.environ.get("HELIB", os.path.join(args.deps, "helib"))
    env = dict(os.environ)
    env["LD_LIBRARY_PATH"] = os.pathsep.join(
        filter(None, [os.path.join(helib, "lib"), env.get("LD_LIBRARY_PATH")]))
    info = ring_info(os.path.join(args.build, "ring_info"), args.m, args.p, args.bits, args.c, env)
    sage = lattice_estimate(info["n"], info["log_q"], info["stdev"],
                            os.path.join(args.deps, "lattice-estimator"))
    print(f"n = {info['n']}, log2 Q = {info['log_q']:.1f}, error width {info['stdev']:.2f}")
    print(f"HElib: {info['helib']:.1f}")
    print("lattice estimator: " + (f"{sage:.1f}" if sage is not None else "not available (needs Sage)"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
