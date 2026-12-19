"""Benchmarks of the paper "Homomorphic Matrix Multiplication with Sub-Cubic Ring Degree".

For each configuration (N, p) the script times one product of two encrypted N x N matrices over
F_p in HElib's BGV with HEMat of Zheng, Li and Wang (for N <= 32), with our cubic block product
and with our block Strassen, all on one thread. It counts the HElib operations of each product,
runs our cubic block product against HEMat_nonsquare of Zheng, Li and Wang in the ring and on
the matrices of HEMat_nonsquare, and estimates the security of every ring with security.py.

Our programs and HEMat_nonsquare decrypt their results and compare them with the products of the
plaintext matrices. A latency is the mean of the 25 fastest timed runs, or of all of them if
there are fewer. The operations are counted in separate runs of one product each, with
build/libopcount.so preloaded, so that no timed run carries the counter.

Usage:
    python3 scripts/benchmark.py [--trials T] [--sizes N [N ...]] [--out DIR] [--seed S]
                                 [--no-counts] [--no-sage]

The tables are printed and saved in DIR/tables.txt, next to the raw data: every timed run in
DIR/timings.csv, the counts in DIR/counts.csv and the rings in DIR/rings.csv. DIR defaults to
results/<date and time>. The output names no path outside the repository. scripts/install.sh
builds everything that the script runs.
"""

import argparse
import csv
import datetime
import os
import random
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import security

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# A latency is the mean of this many fastest runs.
FASTEST = 25

# HEMat_nonsquare multiplies this many pairs of matrices in every start (NUM_TESTS in its source).
ZLW25_TESTS = 10

# The configurations (N, p) and the ring (m1, m2, m3) for each p. HEMat chooses its rings itself,
# and our programs run in the same rings. HEMat runs for N <= 32 only.
CONFIGS = [(16, 65537), (16, 2**31 - 1), (32, 65537), (32, 2**31 - 1), (64, 65537), (128, 65537)]
RINGS = {65537: (17, 19, 25), 2**31 - 1: (27, 19, 25)}

# The counters of build/libopcount.so: those in the tables, with their column heads, and all of them.
COUNT_KEYS = ["mult", "cmult", "aut", "add", "keyswitch"]
COUNT_HEADS = ["Mult", "CMult", "Aut", "Add", "KeySw"]
ALL_COUNT_KEYS = COUNT_KEYS + ["relin", "rawaut", "modswitch"]


class Paths:
    """Locations of the programs and of the dependencies.

    Attributes:
        build: Build folder of this repository.
        deps: Folder of the dependencies that scripts/install.sh sets up.
        helib: Installation prefix of NTL and HElib.
        hemat: HEMat's program, in the build folder of its checkout.
        zlw25_dir: Checkout of HEMat_nonsquare.
    """

    def __init__(self, build, deps, helib):
        """Sets the locations from the build folder, the dependencies and the HElib prefix."""
        self.build = os.path.abspath(build)
        self.deps = os.path.abspath(deps)
        self.helib = os.path.abspath(helib)
        self.hemat = os.path.join(self.deps, "HEMat", "build", "bin", "BGV_matrix_new")
        self.zlw25_dir = os.path.join(self.deps, "HEMat_nonsquare")

    def program(self, name):
        """Returns the path of a program or library in the build folder."""
        return os.path.join(self.build, name)


def shown(path):
    """Returns a path relative to the repository if it lies inside, so that output names no outside path."""
    rel = os.path.relpath(path, REPO)
    return path if rel.startswith("..") else rel


def shown_in(message):
    """Returns a message with the paths inside the repository made relative to it."""
    return str(message).replace(REPO + os.sep, "")


def bits_for(N, p):
    """Returns the bit size requested for the modulus chain of a configuration.

    For N <= 32 these are the sizes that HEMat requests, and N >= 64 needs a longer chain.
    """
    if N > 32:
        return 170
    if p == 65537:
        return 110
    return 120 if N == 16 else 150


def program_env(paths, count_file=None, timer=None):
    """Returns the environment of a benchmark program.

    Args:
        paths: The Paths of the run.
        count_file: If given, the operation counter is preloaded and appends its counts to this
            file when the program exits.
        timer: Name of the HElib timer at whose first start the counting begins, for programs that
            time themselves with HElib's timers.

    Returns:
        A copy of os.environ with one OpenMP thread and HElib's libraries on LD_LIBRARY_PATH.
    """
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "1"
    env["LD_LIBRARY_PATH"] = os.pathsep.join(
        filter(None, [os.path.join(paths.helib, "lib"), env.get("LD_LIBRARY_PATH")]))
    if count_file:
        env["LD_PRELOAD"] = paths.program("libopcount.so")
        env["OPCOUNT_FILE"] = count_file
        if timer:
            env["OPCOUNT_TIMER"] = timer
    return env


def run_program(cmd, env, cwd=None, stdin=None):
    """Runs a program to the end and returns its standard output.

    Raises:
        RuntimeError: If the program exits with an error, with the end of its error output.
    """
    res = subprocess.run(cmd, cwd=cwd, env=env, input=stdin, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"{' '.join(cmd)} exited with status {res.returncode}\n{res.stderr[-2000:]}")
    return res.stdout


def read_counts(path, runs=1):
    """Reads the counts that the operation counter appended to a file, and deletes the file.

    Args:
        path: The file.
        runs: Number of products in the counted run. The counts are divided by it.

    Returns:
        A dict from the names of the counters to the counts per product.

    Raises:
        RuntimeError: If the file holds no counts.
    """
    lines = []
    if os.path.exists(path):
        with open(path) as f:
            lines = [line for line in f if line.startswith("OPCOUNT")]
        os.remove(path)
    if not lines:
        raise RuntimeError(f"the operation counter wrote no counts to {path}")
    counts = {}
    for field in lines[-1].split()[1:]:
        name, _, value = field.partition("=")
        if name in ALL_COUNT_KEYS:
            counts[name] = int(value) // runs
    return counts


def mean_fastest(times):
    """Returns the mean of the FASTEST smallest times, or of all of them if there are fewer."""
    best = sorted(times)[:FASTEST]
    return sum(best) / len(best)


def random_matrix(rng, N, bound):
    """Returns an N x N matrix with entries drawn uniformly from [-bound, bound]."""
    return [[rng.randint(-bound, bound) for _ in range(N)] for _ in range(N)]


def write_matrix(path, matrix):
    """Writes a matrix as lines of integers separated by spaces."""
    with open(path, "w") as f:
        f.write("\n".join(" ".join(map(str, row)) for row in matrix) + "\n")


def write_inputs(paths, rng, N, p):
    """Writes the two input matrices of a configuration where HEMat reads them.

    HEMat reads A_N.txt and B_N.txt for p = 65537, and A_N_int.txt and B_N_int.txt for
    p = 2^31 - 1, from the folder input of its checkout. Our benchmark reads the same files. The
    entries are uniform in [-(p - 1)/2, (p - 1)/2].

    Returns:
        The folder of the matrices.
    """
    folder = os.path.join(paths.deps, "HEMat", "input")
    os.makedirs(folder, exist_ok=True)
    suffix = "" if p == 65537 else "_int"
    for name in "AB":
        write_matrix(os.path.join(folder, f"{name}_{N}{suffix}.txt"), random_matrix(rng, N, p // 2))
    return folder


def write_zlw25_inputs(paths, rng, N, folder):
    """Writes the input matrices of the comparison with HEMat_nonsquare.

    HEMat_nonsquare reads ZLW25_TESTS pairs of N x N matrices from data/input of its checkout, and
    our benchmark reads the first pair from `folder`. The entries are uniform in [-30000, 30000],
    which is below half of every plaintext modulus that HEMat_nonsquare chooses.
    """
    os.makedirs(folder, exist_ok=True)
    zlw25_input = os.path.join(paths.zlw25_dir, "data", "input")
    os.makedirs(zlw25_input, exist_ok=True)
    for name in "AB":
        matrices = [random_matrix(rng, N, 30000) for _ in range(ZLW25_TESTS)]
        with open(os.path.join(zlw25_input, f"mat_{N}_{N}_{N}_{name}.txt"), "w") as f:
            for matrix in matrices:
                f.write("\n".join(" ".join(map(str, row)) for row in matrix) + "\n\n")
        # bench_nbmm adds the suffix _int to the names when p > 65537.
        for suffix in ("", "_int"):
            write_matrix(os.path.join(folder, f"{name}_{N}{suffix}.txt"), matrices[0])


def run_ours(paths, mode, N, p, ring, bits, input_dir, trials, count=False):
    """Runs our benchmark bench_nbmm.

    The trace is the trace of the middle factor, of degree m2 - 1, evaluated as a tower of two
    stages of degrees 3 and (m2 - 1)/3.

    Args:
        paths: The Paths of the run.
        mode: "cubic" or "strassen".
        N: Matrix dimension.
        p: Plaintext modulus.
        ring: The factors (m1, m2, m3) of m.
        bits: Bit size requested for the modulus chain.
        input_dir: Folder of the input matrices.
        trials: Number of timed evaluations.
        count: Count the operations of one evaluation instead of timing.

    Returns:
        A dict with the times of the evaluations in milliseconds ("times") and whether the
        decrypted result was the product ("verified"), and with the counts ("counts") if count
        is set.

    Raises:
        RuntimeError: If the program fails before it has timed the evaluations.
    """
    m1, m2, m3 = ring
    cmd = [paths.program("bench_nbmm"), mode, str(N), str(p), str(m1), str(m2), str(m3), str(bits),
           str(m2 - 1), "3", input_dir, str(1 if count else trials)]
    count_file = paths.program("opcount_bench_nbmm.txt") if count else None
    res = subprocess.run(cmd, env=program_env(paths, count_file), capture_output=True, text=True)
    result = {"times": [], "verified": False}
    for line in res.stdout.splitlines():
        words = line.split()
        if words[:1] == ["times_ms"]:
            result["times"] = [float(w) for w in words[1:]]
        elif words[:1] == ["verified"]:
            result["verified"] = words[1] == "yes"
    if not result["times"]:
        raise RuntimeError(f"{' '.join(cmd)} exited with status {res.returncode}\n{res.stderr[-2000:]}")
    if count:
        result["counts"] = read_counts(count_file)
    return result


def run_hemat(paths, N, p, trials, count=False):
    """Runs HEMat, which times one product per start with its HElib timer MatMult.

    HEMat asks on standard input for the range of the entries (0 for p = 65537 and 1 for
    p = 2^31 - 1), the dimension, the depth (only for p = 2^31 - 1, where we answer 1) and the
    number of threads.

    Args:
        paths: The Paths of the run.
        N: Matrix dimension, 16 or 32.
        p: Plaintext modulus, 65537 or 2^31 - 1.
        trials: Number of starts, each of which times one product.
        count: Count the operations of one product instead of timing.

    Returns:
        A dict with the times in milliseconds ("times"), and with the counts ("counts") if count
        is set.

    Raises:
        RuntimeError: If HEMat fails or prints no time.
    """
    answers = f"0\n{N}\n1\n" if p == 65537 else f"1\n{N}\n1\n1\n"
    count_file = paths.program("opcount_hemat.txt") if count else None
    env = program_env(paths, count_file, timer="MatMult")
    times = []
    for _ in range(1 if count else trials):
        out = run_program([paths.hemat], env, cwd=os.path.dirname(paths.hemat), stdin=answers)
        # HElib's timer prints the total time over the number of calls: "MatMult: t / 1 = t".
        for line in out.splitlines():
            if "MatMult:" in line or "MatMult_new:" in line:
                times.append(1000 * float(line.split("/ 1 =")[1].split()[0]))
                break
        else:
            raise RuntimeError("HEMat printed no time")
    result = {"times": times}
    if count:
        result["counts"] = read_counts(count_file)
    return result


def run_zlw25(paths, N, trials, count=False):
    """Runs HEMat_nonsquare until it has timed `trials` products.

    Every start multiplies ZLW25_TESTS pairs of matrices, times each product (one multiplication
    and the trace), and writes the decrypted products next to the plaintext products. The program
    chooses the ring and the plaintext modulus itself.

    Args:
        paths: The Paths of the run.
        N: Matrix dimension.
        trials: Number of timed products. The first `trials` of them are kept.
        count: Count the operations of one start instead of timing. The counts are per product.

    Returns:
        A dict with the times in milliseconds ("times"), "verified", the factors "ring" of m, the
        plaintext modulus "p", and the counts ("counts") if count is set.

    Raises:
        RuntimeError: If the program fails or does not print its times, ring and modulus.
    """
    program = paths.program("zlw25_nonsquare")
    # The program finds its data in ../../data, relative to the folder it runs in.
    cwd = os.path.join(paths.zlw25_dir, "build", "bin")
    os.makedirs(cwd, exist_ok=True)
    count_file = paths.program("opcount_zlw25.txt") if count else None
    env = program_env(paths, count_file, timer="HomMatMult")
    out_dir = os.path.join(paths.zlw25_dir, "data", "output")
    result = {"times": [], "verified": True}
    for _ in range(1 if count else -(-trials // ZLW25_TESTS)):
        out = run_program([program, str(N), str(N), str(N)], env, cwd=cwd)
        for line in out.splitlines():
            if "ctxt mult+trace time =" in line:
                result["times"].append(float(line.split("=")[1].split()[0]))
            elif line.strip().startswith("m =") and "*" in line:
                result["ring"] = tuple(int(x) for x in line.split("=")[1].split("*"))
            elif "plaintext modulus q =" in line:
                result["p"] = int(line.split("=")[1])
        # The plaintext and the decrypted products, without the lines with the test number and time.
        products = []
        for kind in ("ptxt", "ctxt"):
            with open(os.path.join(out_dir, f"{kind}_mult", f"mat_{N}_{N}_{N}_{kind}_result.txt")) as f:
                products.append([line for line in f if not line.startswith("#")])
        result["verified"] = result["verified"] and products[0] == products[1]
    if not result["times"] or "ring" not in result or "p" not in result:
        raise RuntimeError("HEMat_nonsquare did not print its times, ring and plaintext modulus")
    if count:
        result["counts"] = read_counts(count_file, runs=ZLW25_TESTS)
    else:
        result["times"] = result["times"][:trials]
    return result


def table(rows, heads, left=(0,)):
    """Formats a table with aligned columns.

    Args:
        rows: The rows, lists of strings.
        heads: The column heads.
        left: Indices of the columns that are aligned left. The others are aligned right.

    Returns:
        The lines of the table.
    """
    widths = [max(len(str(r[i])) for r in [heads] + rows) for i in range(len(heads))]

    def line(r):
        return "  ".join(str(c).ljust(w) if i in left else str(c).rjust(w)
                         for i, (c, w) in enumerate(zip(r, widths))).rstrip()

    rule = "-" * len(line(heads))
    return [line(heads), rule] + [line(r) for r in rows]


def label_key(label):
    """Sorts the labels "Method N=16 ..." by method and then by N as a number."""
    method, _, rest = label.partition(" N=")
    digits = rest.split()[0] if rest else "0"
    return method, int(digits) if digits.isdigit() else 0, rest


def fmt(value, digits=1, unit=""):
    """Formats a number with the given digits, or returns "-" for None."""
    return "-" if value is None else f"{value:.{digits}f}{unit}"


def ratio(a, b):
    """Formats a / b, or returns "-" if either is missing."""
    return "-" if a is None or b is None else f"{a / b:.2f}"


class Collector:
    """Collects the results of a run and writes the CSV files and the tables.

    Attributes:
        latency: Dict from (N, p, method) to (mean of the fastest runs, verified or None).
        counts: Dict from (N, p, method) to the counts per product.
        rings: Dict from (m1, m2, m3, p, bits) to the set of methods that use the ring.
        timing_rows: Rows of timings.csv.
        zlw25: Results of the comparison with HEMat_nonsquare, or None.
    """

    def __init__(self):
        """Starts with no results."""
        self.latency, self.counts, self.rings = {}, {}, {}
        self.timing_rows = []
        self.zlw25 = None

    def add_times(self, experiment, method, N, p, ring, times):
        """Records the times of one method in one configuration and returns their mean of the fastest."""
        for i, t in enumerate(times, 1):
            self.timing_rows.append([experiment, method, N, p, *ring, i, f"{t:.3f}"])
        return mean_fastest(times)

    def use_ring(self, ring, p, bits, label):
        """Records that a method uses a ring."""
        self.rings.setdefault(tuple(ring) + (p, bits), set()).add(label)


def main():
    """Runs the benchmarks and writes the results."""
    parser = argparse.ArgumentParser(description="Benchmarks of homomorphic matrix multiplication.")
    parser.add_argument("--trials", type=int, default=int(os.environ.get("TRIALS", "100")),
                        help="timed runs of each benchmark (default 100, or $TRIALS)")
    parser.add_argument("--sizes", type=int, nargs="+", default=[16, 32, 64, 128],
                        help="matrix dimensions (default 16 32 64 128)")
    parser.add_argument("--out", help="folder of the results (default results/<date and time>)")
    parser.add_argument("--seed", type=int, default=1, help="seed of the input matrices (default 1)")
    parser.add_argument("--no-counts", action="store_true", help="skip the operation counts")
    parser.add_argument("--no-sage", action="store_true", help="skip the lattice estimator")
    parser.add_argument("--build", default=os.path.join(REPO, "build"), help="build folder")
    parser.add_argument("--deps", default=os.environ.get("DEPS", os.path.join(REPO, "deps")),
                        help="folder of the dependencies (default deps, or $DEPS)")
    args = parser.parse_args()

    paths = Paths(args.build, args.deps, os.environ.get("HELIB", os.path.join(args.deps, "helib")))
    out = args.out or os.path.join(REPO, "results", f"{datetime.datetime.now():%Y%m%d-%H%M}")
    os.makedirs(out, exist_ok=True)
    rng = random.Random(args.seed)
    for name in ("bench_nbmm", "ring_info"):
        if not os.path.exists(paths.program(name)):
            sys.exit(f"{shown(paths.program(name))} is missing. Run scripts/install.sh first.")
    have_hemat = os.path.exists(paths.hemat)
    have_zlw25 = os.path.exists(paths.program("zlw25_nonsquare"))
    count = not args.no_counts and os.path.exists(paths.program("libopcount.so"))
    if not have_hemat:
        print(f"HEMat is missing ({shown(paths.hemat)}), so its column stays empty.")
    if not count and not args.no_counts:
        print("build/libopcount.so is missing, so there are no operation counts.")

    started = time.time()
    res = Collector()
    print(f"Writing the results to {shown(out)}\n")

    for N, p in CONFIGS:
        if N not in args.sizes:
            continue
        bits = bits_for(N, p)
        input_dir = write_inputs(paths, rng, N, p)
        print(f"N = {N}, p = {p}", flush=True)
        for method in ("HEMat", "Cubic", "Strassen"):
            if method == "HEMat" and (N > 32 or not have_hemat):
                continue
            ring = RINGS[p]
            res.use_ring(ring, p, bits, f"{method} N={N}")
            try:
                if method == "HEMat":
                    run = run_hemat(paths, N, p, args.trials)
                    verified = None
                    if count:
                        res.counts[N, p, method] = run_hemat(paths, N, p, 1, count=True)["counts"]
                else:
                    mode = method.lower()
                    run = run_ours(paths, mode, N, p, ring, bits, input_dir, args.trials)
                    verified = run["verified"]
                    if count:
                        res.counts[N, p, method] = run_ours(paths, mode, N, p, ring, bits, input_dir, 1,
                                                            count=True)["counts"]
            except (RuntimeError, OSError) as e:
                print(f"  {method:<9} failed: {shown_in(e)}", flush=True)
                continue
            mean = res.add_times("main", method, N, p, ring, run["times"])
            res.latency[N, p, method] = (mean, verified)
            check = "" if verified is None else ("  verified" if verified else "  WRONG PRODUCT")
            print(f"  {method:<9} {mean:10.1f} ms{check}", flush=True)

    if have_zlw25 and 16 in args.sizes:
        # Our cubic block product in the ring and on the matrices of HEMat_nonsquare. The comparison
        # runs for N = 16 only, since HEMat_nonsquare needs m with N^3 <= phi(m), and for N = 32 its
        # ring has degree 60480.
        N = 16
        print(f"N = {N}, ring and matrices of HEMat_nonsquare", flush=True)
        input_dir = paths.program(os.path.join("inputs", "zlw25"))
        write_zlw25_inputs(paths, rng, N, input_dir)
        try:
            zlw = run_zlw25(paths, N, args.trials)
            ring, p = zlw["ring"], zlw["p"]
            ours = run_ours(paths, "cubic", N, p, ring, 110, input_dir, args.trials)
            if count:
                zlw["counts"] = run_zlw25(paths, N, 1, count=True)["counts"]
                ours["counts"] = run_ours(paths, "cubic", N, p, ring, 110, input_dir, 1, count=True)["counts"]
        except (RuntimeError, OSError) as e:
            print(f"  failed: {shown_in(e)}", flush=True)
        else:
            res.zlw25 = {"ring": ring, "p": p, "rows": []}
            for method, run in (("HEMat_nonsquare", zlw), ("Cubic", ours)):
                mean = res.add_times("zlw25", method, N, p, ring, run["times"])
                res.zlw25["rows"].append((method, mean, run["verified"], run.get("counts")))
                print(f"  {method:<15} {mean:10.1f} ms  {'verified' if run['verified'] else 'WRONG PRODUCT'}",
                      flush=True)
            res.use_ring(ring, p, 110, "HEMat_nonsquare N=16")
            res.use_ring(ring, p, 110, "Cubic N=16 (ring of HEMat_nonsquare)")

    # Security of every ring. Requested sizes that give the same full modulus give the same
    # estimates, so those rings are merged.
    print("Security estimates", flush=True)
    env = program_env(paths)
    rings = {}
    for (m1, m2, m3, p, bits), labels in res.rings.items():
        try:
            info = security.ring_info(paths.program("ring_info"), m1 * m2 * m3, p, bits, 2, env)
        except RuntimeError as e:
            print(f"  ({m1}, {m2}, {m3}), p = {p}: {shown_in(e)}", flush=True)
            continue
        entry = rings.setdefault((m1, m2, m3, p, round(info["log_q"])), {**info, "labels": set()})
        entry["labels"] |= labels
    for entry in rings.values():
        entry["sage"] = None if args.no_sage else security.lattice_estimate(
            entry["n"], entry["log_q"], entry["stdev"], os.path.join(paths.deps, "lattice-estimator"))

    lines = tables(res, rings, args.trials)
    print("\n" + "\n".join(lines))
    write_results(out, res, rings, lines)
    print(f"\nFinished in {(time.time() - started) / 60:.0f} minutes. The results are in {shown(out)}")
    return 0


def tables(res, rings, trials):
    """Returns the lines of the four tables of a run."""
    if trials > FASTEST:
        mean = f"mean of the {FASTEST} fastest of {trials} runs"
    else:
        mean = f"mean of {'all ' if trials > 1 else ''}{trials} run{'s' if trials > 1 else ''}"
    lines = [f"Latency of one product of two encrypted N x N matrices on one thread, in ms ({mean})", ""]
    rows = []
    for N, p in CONFIGS:
        got = {m: res.latency.get((N, p, m), (None, None)) for m in ("HEMat", "Cubic", "Strassen")}
        if all(v[0] is None for v in got.values()):
            continue
        h, c, s = (got[m][0] for m in ("HEMat", "Cubic", "Strassen"))
        checks = [got[m][1] for m in ("Cubic", "Strassen") if got[m][1] is not None]
        rows.append([str(N), str(p), fmt(h), fmt(c), fmt(s), ratio(h, c), ratio(h, s), ratio(c, s),
                     "yes" if checks and all(checks) else "NO"])
    lines += table(rows, ["N", "p", "HEMat", "Cubic", "Strassen", "HEMat/Cubic", "HEMat/Strassen",
                          "Cubic/Strassen", "Verified"], left=(0, 1))

    if res.counts:
        lines += ["", "", "Operations of one product, counted in HElib: Mult ciphertext-ciphertext, CMult "
                  "plaintext-ciphertext,", "Aut automorphisms, Add additions, KeySw key switchings "
                  "(relinearizations included)", ""]
        rows = [[str(N), str(p), m] + [str(res.counts[N, p, m].get(k, 0)) for k in COUNT_KEYS]
                for N, p in CONFIGS for m in ("HEMat", "Cubic", "Strassen") if (N, p, m) in res.counts]
        lines += table(rows, ["N", "p", "Method"] + COUNT_HEADS, left=(0, 1, 2))

    if res.zlw25:
        m1, m2, m3 = res.zlw25["ring"]
        lines += ["", "", f"Same input and output format: HEMat_nonsquare and our cubic block product, N = 16, "
                  f"both in", f"the ring (m1, m2, m3) = ({m1}, {m2}, {m3}) with p = {res.zlw25['p']} and on the "
                  f"same matrices ({mean})", ""]
        rows = []
        for method, mean, verified, counts in res.zlw25["rows"]:
            rows.append([method, fmt(mean, unit=" ms")]
                        + [str(counts.get(k, 0)) if counts else "-" for k in COUNT_KEYS]
                        + ["yes" if verified else "NO"])
        lines += table(rows, ["Method", "Latency"] + COUNT_HEADS + ["Verified"])

    lines += ["", "", "Security of each ring: full modulus Q (ciphertext and special primes), dense ternary "
              "secret,", "error parameter 3.2 sqrt(m) (3.2 for a power of two), with the estimates of HElib and of the lattice estimator", ""]
    rows = []
    for (m1, m2, m3, p, _), e in rings.items():
        rows.append([f"({m1}, {m2}, {m3})", str(p), str(e["n"]), f"{e['log_q']:.0f}", fmt(e["helib"], 2),
                     fmt(e["sage"], 2), ", ".join(sorted(e["labels"], key=label_key))])
    lines += table(rows, ["(m1, m2, m3)", "p", "n", "log2 Q", "HElib", "Estimator", "Used by"], left=(0, 6))
    return lines


def write_results(out, res, rings, lines):
    """Writes tables.txt, timings.csv, counts.csv and rings.csv into the folder of the results."""
    with open(os.path.join(out, "tables.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    with open(os.path.join(out, "timings.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["experiment", "method", "N", "p", "m1", "m2", "m3", "run", "time_ms"])
        w.writerows(res.timing_rows)
    with open(os.path.join(out, "counts.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["experiment", "method", "N", "p"] + ALL_COUNT_KEYS)
        for (N, p, m), c in res.counts.items():
            w.writerow(["main", m, N, p] + [c.get(k, "") for k in ALL_COUNT_KEYS])
        if res.zlw25:
            for method, _, _, c in res.zlw25["rows"]:
                if c:
                    w.writerow(["zlw25", method, 16, res.zlw25["p"]] + [c.get(k, "") for k in ALL_COUNT_KEYS])
    with open(os.path.join(out, "rings.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["m1", "m2", "m3", "p", "n", "log2_q", "error_stdev", "helib", "estimator", "used_by"])
        for (m1, m2, m3, p, _), e in rings.items():
            w.writerow([m1, m2, m3, p, e["n"], f"{e['log_q']:.2f}", f"{e['stdev']:.4f}", f"{e['helib']:.2f}",
                        "" if e["sage"] is None else f"{e['sage']:.2f}", "; ".join(sorted(e["labels"], key=label_key))])


if __name__ == "__main__":
    sys.exit(main())
