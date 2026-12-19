"""Search for the cases of Remark 2 that take longest, the bilinear monomial embeddings of M_3(F_2) with coefficient
readout for m = 72, 78, 84 and 90. Like the other moduli with at least two distinct prime factors and phi(m) < 27,
these have none. For m = 78 and m = 90 this also follows from m = 39 and m = 45. For odd m' > 1 we have
Phi_{2m'}(x) = Phi_{m'}(-x), which is Phi_{m'}(x) modulo 2, so for p = 2 the modulus 2m' gives the same ring and the
same monomials as m'.

The encoding is that of coeff_readout.py. An embedding is given by exponents f(i,j), g(k,l) in Z/mZ and readout
exponents 0 <= c(i,l) < n, and coefficient readout says R[f(i',j) + g(k,l')][c(i,l)] = [i' = i, j = k, l' = l] modulo
p, where R[a][c] is the coefficient of x^c in the remainder of x^a modulo Phi_m(x) over Z. The program adds
restrictions that together keep one representative of every embedding, as these steps show.
  1. Permuting rows and columns makes c(0,0) the least readout exponent and row 0 and column 0 of c increasing.
  2. If c(0,1) > c(1,0), the transposition (A, B) -> (B^T, A^T) transposes c. This keeps step 1 and gives
     c(0,1) < c(1,0).
  3. The translation f + t, g - t keeps every sum and gives f(0,0) = 0.
  4. A permutation of the inner indices other than 0 keeps f(0,0) and makes f(0,1) < f(0,2).
Steps 3 and 4 change no c. The program also states that all f, all g and all c are distinct, which coefficient
readout forces anyway.

Each modulus is split into cases by the value of c(0,0), which one solver works through in turn with assumptions,
so that it keeps what it learned. Every finished case is written to the results file at once, and a second run
skips the moduli and cases that are already there, so the program can be stopped and started again at any time.

Usage:
  python3 -I search_by_cases.py                  m = 84 and m = 72 for p = 2 and N = 3
  python3 -I search_by_cases.py --check          a check of a few minutes on cases with known answers
  python3 -I search_by_cases.py --jobs 1 90 84   other moduli, one at a time
Options: --p P (default 2, 0 for every odd p), --N N (default 3), --jobs J (default: number of cores),
         --results FILE (default results_by_cases.txt next to this file), --solver NAME.
"""
import argparse, itertools, multiprocessing as mp, os, sys, time

from pysat.card import CardEnc, EncType
from pysat.formula import CNF, IDPool
from pysat.solvers import Solver, SolverNames

HERE = os.path.dirname(os.path.abspath(__file__))
OPEN_CASES = [84, 72]                  # p = 2, N = 3


# ------------------------------------------------------------------ cyclotomic remainders over Z
def poly_divexact(a, b):
    a = a[:]
    q = [0] * (len(a) - len(b) + 1)
    for d in range(len(a) - len(b), -1, -1):
        c = a[d + len(b) - 1]
        q[d] = c
        if c:
            for i, bi in enumerate(b):
                a[d + i] -= c * bi
    assert all(v == 0 for v in a), "not exact"
    return q


_cyc = {}


def cyclotomic(m):
    if m not in _cyc:
        p = [-1] + [0] * (m - 1) + [1]
        for d in range(1, m):
            if m % d == 0:
                p = poly_divexact(p, cyclotomic(d))
        _cyc[m] = p
    return _cyc[m]


def remainders(m):
    """n = phi(m) and R[a][c], the coefficient of x^c in x^a mod Phi_m over Z, for 0 <= a < m."""
    phi = cyclotomic(m)
    n = len(phi) - 1
    R, cur = [], [1] + [0] * (n - 1)
    for _ in range(m):
        R.append(cur[:])
        top = cur[n - 1]
        cur = [0] + cur[:n - 1]
        if top:
            cur = [ci - top * fi for ci, fi in zip(cur, phi)]
    assert cur == [1] + [0] * (n - 1), "x^m != 1 mod Phi_m"
    return n, R


# ------------------------------------------------------------------ the formula
def build(N, m, p):
    n, R = remainders(m)
    ok = (lambda v, d: v == d) if p == 0 else (lambda v, d: (v - d) % p == 0)
    idx = list(itertools.product(range(N), range(N)))
    pool = IDPool()
    F = {e: [pool.id(("F", e, a)) for a in range(m)] for e in idx}
    G = {e: [pool.id(("G", e, a)) for a in range(m)] for e in idx}
    C = {e: [pool.id(("C", e, c)) for c in range(n)] for e in idx}
    pairs = [(ea, eb) for ea in idx for eb in idx]
    T = {pr: [pool.id(("T", pr, s)) for s in range(m)] for pr in pairs}
    cnf = CNF()

    def exactly_one(lits):
        cnf.append(lits)
        cnf.extend(CardEnc.atmost(lits=lits, bound=1, vpool=pool, encoding=EncType.seqcounter).clauses)

    for e in idx:
        exactly_one(F[e]); exactly_one(G[e]); exactly_one(C[e])
    for pr in pairs:
        ea, eb = pr
        for a in range(m):
            for b in range(m):
                cnf.append([-F[ea][a], -G[eb][b], T[pr][(a + b) % m]])
        cnf.extend(CardEnc.atmost(lits=T[pr], bound=1, vpool=pool, encoding=EncType.seqcounter).clauses)
    allowed = {(c, d): [s for s in range(m) if ok(R[s][c], d)] for c in range(n) for d in (0, 1)}
    for (i, l) in idx:
        for pr in pairs:
            (i1, j), (k, l1) = pr
            d = 1 if (i1 == i and l1 == l and j == k) else 0
            for c in range(n):
                cnf.append([-C[(i, l)][c]] + [T[pr][s] for s in allowed[(c, d)]])

    def less(X, Y, size):   # value(X) < value(Y)
        for a in range(size):
            for b in range(a + 1):
                cnf.append([-X[a], -Y[b]])

    cnf.append([F[(0, 0)][0]])
    for e in idx:
        if e != (0, 0):
            less(C[(0, 0)], C[e], n)
    for l in range(N - 1):
        less(C[(0, l)], C[(0, l + 1)], n)
    for i in range(N - 1):
        less(C[(i, 0)], C[(i + 1, 0)], n)
    for j in range(1, N - 1):
        less(F[(0, j)], F[(0, j + 1)], m)
    if N >= 2:
        less(C[(0, 1)], C[(1, 0)], n)
    for X, size in ((F, m), (G, m), (C, n)):
        for e1, e2 in itertools.combinations(idx, 2):
            for v in range(size):
                cnf.append([-X[e1][v], -X[e2][v]])
    return n, R, ok, idx, F, G, C, cnf


def check_witness(N, m, R, ok, idx, f, g, c):
    for (i, l) in idx:
        for (i1, j) in idx:
            for (k, l1) in idx:
                d = 1 if (i1 == i and l1 == l and j == k) else 0
                if not ok(R[(f[(i1, j)] + g[(k, l1)]) % m][c[(i, l)]], d):
                    return False
    return True


# ------------------------------------------------------------------ results file
def read_done(path):
    done_cases, done_moduli = set(), {}
    if os.path.exists(path):
        for line in open(path):
            w = line.split()
            if len(w) >= 6 and w[0] == "case":      # case N p m c00 RESULT seconds
                done_cases.add((int(w[1]), int(w[2]), int(w[3]), int(w[4])))
            elif len(w) >= 5 and w[0] == "modulus":  # modulus N p m RESULT ...
                done_moduli[(int(w[1]), int(w[2]), int(w[3]))] = w[4]
    return done_cases, done_moduli


def append(path, lock, text):
    with lock:
        with open(path, "a") as fh:
            fh.write(text + "\n")
            fh.flush()
            os.fsync(fh.fileno())
    print(text, flush=True)


def stamp():
    return time.strftime("%Y-%m-%d %H:%M:%S")


# ------------------------------------------------------------------ one modulus
def run_modulus(task):
    N, p, m, path, lock, solver_name = task
    try:
        os.nice(10)
    except OSError:
        pass
    done_cases, done_moduli = read_done(path)
    if (N, p, m) in done_moduli:
        return (m, done_moduli[(N, p, m)])
    t0 = time.time()
    n, R, ok, idx, F, G, C, cnf = build(N, m, p)
    values = list(range(n - N * N, -1, -1))       # c(0,0) is the least of N^2 distinct values
    append(path, lock, f"# {stamp()} start N={N} p={p} m={m} n={n}: {len(values)} cases, solver {solver_name}")
    with Solver(name=solver_name, bootstrap_with=cnf.clauses) as S:
        for v in values:
            if (N, p, m, v) in done_cases:
                continue
            t1 = time.time()
            if S.solve(assumptions=[C[(0, 0)][v]]):
                model = set(x for x in S.get_model() if x > 0)
                f = {e: next(a for a in range(m) if F[e][a] in model) for e in idx}
                g = {e: next(a for a in range(m) if G[e][a] in model) for e in idx}
                c = {e: next(x for x in range(n) if C[e][x] in model) for e in idx}
                good = check_witness(N, m, R, ok, idx, f, g, c)
                append(path, lock, f"case {N} {p} {m} {v} SAT {time.time() - t1:.1f}")
                append(path, lock, f"modulus {N} {p} {m} EMBEDDING witness_checked={good} f={f} g={g} c={c}")
                return (m, "EMBEDDING")
            append(path, lock, f"case {N} {p} {m} {v} UNSAT {time.time() - t1:.1f}")
    append(path, lock, f"modulus {N} {p} {m} NONE {time.time() - t0:.1f} seconds, {stamp()}")
    return (m, "NONE")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("moduli", nargs="*", type=int)
    ap.add_argument("--p", type=int, default=2, help="2, or 0 for every odd p")
    ap.add_argument("--N", type=int, default=3)
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--results", default=os.path.join(HERE, "results_by_cases.txt"))
    ap.add_argument("--solver", default=None)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    names = set(k for k in vars(SolverNames) if not k.startswith("_"))
    solver = a.solver or next(s for s in ("cadical195", "cadical153", "glucose4") if s in names)

    if a.check:
        # cases with known answers: two embeddings and three cases without one
        path = os.path.join(HERE, "results_check.txt")
        if os.path.exists(path):
            os.remove(path)
        lock = mp.Manager().Lock()
        expect = [(2, 2, 27, "EMBEDDING"), (3, 0, 64, "EMBEDDING"), (2, 2, 18, "NONE"), (3, 0, 35, "NONE"),
                  (3, 2, 33, "NONE")]
        bad = 0
        for N, p, m, want in expect:
            got = run_modulus((N, p, m, path, lock, solver))[1]
            print(f"check N={N} p={p or 'odd'} m={m}: {got} (expected {want})", flush=True)
            bad += got != want
        with open(path) as fh:
            checked = all("witness_checked=True" in line for line in fh if "EMBEDDING" in line)
        print("CHECK PASSED" if bad == 0 and checked else "CHECK FAILED", flush=True)
        sys.exit(0 if bad == 0 and checked else 1)

    moduli = a.moduli or OPEN_CASES
    manager = mp.Manager()
    lock = manager.Lock()
    append(a.results, lock, f"# {stamp()} run: N={a.N} p={a.p or 'odd'} moduli {moduli}, {a.jobs} jobs, solver {solver}")
    tasks = [(a.N, a.p, m, a.results, lock, solver) for m in moduli]
    with mp.Pool(processes=max(1, min(a.jobs, len(tasks)))) as pool:
        out = dict(pool.imap_unordered(run_modulus, tasks))
    summary = ", ".join(f"m={m}: {out[m]}" for m in moduli)
    append(a.results, lock, f"# {stamp()} finished: {summary}")


if __name__ == "__main__":
    main()
