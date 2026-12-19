"""Search for bilinear monomial embeddings of M_3(F_2) with coefficient readout like search_by_cases.py, but with every case
split further, so that all cores can work on a single case. It made the runs for m = 90 with c(0,0) <= 1.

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
readout forces anyway. The formula is the one of search_by_cases.py.

Each modulus is split into cases by the value v of c(0,0), and each case into sub-cases by the value w of c(0,1),
which runs over v < w < n because the formula says c(0,0) < c(0,1). The workers take the sub-cases one at a time,
so every core has work even when a single case is left, and each worker keeps one solver, which keeps what it
learned from one sub-case to the next. Every finished sub-case is written to the results file at once, followed by
the line for its case when all of its sub-cases are finished and the line for the modulus when all of its cases
are. A second run skips everything that is already in the file, also the cases that search_by_cases.py wrote, so the
program can be stopped and started again at any time, and only the sub-cases that were running are lost. A worker
reads the file again before each sub-case, so it also skips a sub-case whose line another machine adds while the
program runs. With --reverse the sub-cases come in the opposite order, so that a second machine can start from the
other end.

Usage:
  python3 -I search_by_subcases.py 90                  m = 90 for p = 2 and N = 3
  python3 -I search_by_subcases.py --reverse 90        the same, from the other end
  python3 -I search_by_subcases.py --status 90         what is finished and what is left
  python3 -I search_by_subcases.py --check             a check of a few minutes on cases with known answers
Options: --p P (default 2, 0 for every odd p), --N N (default 3), --jobs J (default: number of cores),
         --results FILE (default results_by_subcases.txt next to this file), --solver NAME, --reverse.
"""
import argparse, ctypes, itertools, multiprocessing as mp, os, signal, sys, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool

from pysat.card import CardEnc, EncType
from pysat.formula import CNF, IDPool
from pysat.solvers import Solver, SolverNames

HERE = os.path.dirname(os.path.abspath(__file__))
OPEN_CASES = [90]                      # p = 2, N = 3
LOCK = None                            # guards the results file while workers run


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
    """The sub-cases and cases the results file records, with their seconds, and the moduli it settles."""
    subs, cases, moduli = {}, {}, {}
    if os.path.exists(path):
        with open(path) as fh:
            for line in fh:
                w = line.split()
                try:
                    if len(w) >= 8 and w[0] == "sub" and w[6] in ("SAT", "UNSAT"):     # sub N p m v w RESULT secs
                        subs[tuple(map(int, w[1:6]))] = float(w[7])
                    elif len(w) >= 7 and w[0] == "case" and w[5] in ("SAT", "UNSAT"):  # case N p m v RESULT secs
                        cases[tuple(map(int, w[1:5]))] = float(w[6])
                    elif len(w) >= 5 and w[0] == "modulus" and w[4] in ("NONE", "EMBEDDING"):
                        moduli[tuple(map(int, w[1:4]))] = w[4]                          # modulus N p m RESULT ...
                except ValueError:
                    pass
    return subs, cases, moduli


def append(path, lines):
    """Appends lines to the results file and prints them. Callers hold LOCK while workers run."""
    newline = False
    if os.path.exists(path) and os.path.getsize(path) > 0:
        with open(path, "rb") as fh:
            fh.seek(-1, os.SEEK_END)
            newline = fh.read(1) != b"\n"
    with open(path, "a") as fh:
        fh.write(("\n" if newline else "") + "".join(line + "\n" for line in lines))
        fh.flush()
        os.fsync(fh.fileno())
    for line in lines:
        print(line, flush=True)


def stamp():
    return time.strftime("%Y-%m-%d %H:%M:%S")


def cases_of(N, m):
    """n and the values of c(0,0), the least of N^2 distinct values below n, from the easiest case down."""
    n = len(cyclotomic(m)) - 1
    return n, list(range(n - N * N, -1, -1))


def units(N, p, moduli, path, name, reverse=False):
    """The sub-cases the results file does not settle yet, from the easiest case down, and within a case from
    small c(0,1) up, so that long sub-cases start early and short ones fill the end. With reverse=True the order
    is the opposite one."""
    subs, cases, done = read_done(path)
    out = []
    for m in moduli:
        if (N, p, m) in done:
            continue
        n, values = cases_of(N, m)
        for v in values:
            if (N, p, m, v) not in cases:
                out += [(N, p, m, v, w, path, name) for w in range(v + 1, n) if (N, p, m, v, w) not in subs]
    return out[::-1] if reverse else out


def progress(N, p, moduli, path):
    subs, cases, done = read_done(path)
    out = []
    for m in moduli:
        if (N, p, m) in done:
            out.append(f"m = {m}: " + ("no embedding" if done[(N, p, m)] == "NONE" else "EMBEDDING FOUND"))
            continue
        n, values = cases_of(N, m)
        left = [v for v in values if (N, p, m, v) not in cases]
        if len(left) > 4:
            detail = f"{len(left)} cases left"
        else:
            detail = "left: " + ", ".join(
                f"c00 = {v} ({sum((N, p, m, v, w) in subs for w in range(v + 1, n))} of {n - 1 - v} sub-cases done)"
                for v in left)
        out.append(f"m = {m}: {len(values) - len(left)} of {len(values)} cases finished, {detail}")
    return out


# ------------------------------------------------------------------ the workers
_solver = {}                           # in each worker: the solver of the modulus it works on, and its variables


def solver_for(N, p, m, name):
    if (N, p, m) not in _solver:
        for old in list(_solver):                  # one solver per worker, for the memory
            _solver.pop(old)[0].delete()
        n, R, ok, idx, F, G, C, cnf = build(N, m, p)
        _solver[(N, p, m)] = (Solver(name=name, bootstrap_with=cnf.clauses), (n, R, ok, idx, F, G, C))
    return _solver[(N, p, m)]


def run_unit(unit):
    """Solves the sub-case c(0,0) = v, c(0,1) = w of one modulus, unless the results file settles it already."""
    N, p, m, v, w, path, name = unit
    with LOCK:
        subs, cases, done = read_done(path)
    if (N, p, m) in done or (N, p, m, v) in cases or (N, p, m, v, w) in subs:
        return
    S, (n, R, ok, idx, F, G, C) = solver_for(N, p, m, name)
    t = time.time()
    sat = S.solve(assumptions=[C[(0, 0)][v], C[(0, 1)][w]])
    secs = time.time() - t
    with LOCK:
        if sat:
            model = set(x for x in S.get_model() if x > 0)
            f = {e: next(a for a in range(m) if F[e][a] in model) for e in idx}
            g = {e: next(a for a in range(m) if G[e][a] in model) for e in idx}
            c = {e: next(x for x in range(n) if C[e][x] in model) for e in idx}
            good = check_witness(N, m, R, ok, idx, f, g, c)
            lines = [f"sub {N} {p} {m} {v} {w} SAT {secs:.1f}", f"case {N} {p} {m} {v} SAT {secs:.1f}"]
            if (N, p, m) not in read_done(path)[2]:      # another worker may have found one meanwhile
                lines.append(f"modulus {N} {p} {m} EMBEDDING witness_checked={good} f={f} g={g} c={c}")
            append(path, lines)
            return
        append(path, [f"sub {N} {p} {m} {v} {w} UNSAT {secs:.1f}"])
        subs, cases, done = read_done(path)
        new = []
        if (N, p, m, v) not in cases and all((N, p, m, v, x) in subs for x in range(v + 1, n)):
            cases[(N, p, m, v)] = sum(subs[(N, p, m, v, x)] for x in range(v + 1, n))
            new.append(f"case {N} {p} {m} {v} UNSAT {cases[(N, p, m, v)]:.1f}")
        values = cases_of(N, m)[1]
        if (N, p, m) not in done and all((N, p, m, x) in cases for x in values):
            total = sum(cases[(N, p, m, x)] for x in values)
            new.append(f"modulus {N} {p} {m} NONE {total:.1f} seconds of solving, finished {stamp()}")
        if new:
            append(path, new)


def init_worker(lock, parent):
    global LOCK
    LOCK = lock
    signal.signal(signal.SIGINT, signal.SIG_IGN)        # Ctrl-C goes to the main process, which stops the workers
    signal.signal(signal.SIGTERM, signal.SIG_DFL)
    try:
        ctypes.CDLL(None).prctl(1, signal.SIGTERM)      # PR_SET_PDEATHSIG: end when the main process ends (Linux)
    except (OSError, AttributeError):
        pass
    if os.getppid() != parent:
        os._exit(1)
    try:
        os.nice(10)
    except OSError:
        pass


_stopping = False


def interrupt(signum, frame):
    """Stops the main process once. Further signals, which --stop and the inhibitor may send, are ignored."""
    global _stopping
    if not _stopping:
        _stopping = True
        raise KeyboardInterrupt


# ------------------------------------------------------------------ main
def main():
    global LOCK
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("moduli", nargs="*", type=int)
    ap.add_argument("--p", type=int, default=2, help="2, or 0 for every odd p")
    ap.add_argument("--N", type=int, default=3)
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--results", default=os.path.join(HERE, "results_by_subcases.txt"))
    ap.add_argument("--solver", default=None)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--reverse", action="store_true", help="the sub-cases in the opposite order")
    a = ap.parse_args()
    names = set(k for k in vars(SolverNames) if not k.startswith("_"))
    solver = a.solver or next(s for s in ("cadical195", "cadical153", "glucose4") if s in names)
    ctx = mp.get_context("fork") if "fork" in mp.get_all_start_methods() else mp.get_context()
    LOCK = ctx.Lock()

    if a.check:
        # cases with known answers: two embeddings and three cases without one
        path = os.path.join(HERE, "results_check.txt")
        if os.path.exists(path):
            os.remove(path)
        expect = [(2, 2, 27, "EMBEDDING"), (3, 0, 64, "EMBEDDING"), (2, 2, 18, "NONE"), (3, 0, 35, "NONE"),
                  (3, 2, 33, "NONE")]
        bad = 0
        for N, p, m, want in expect:
            for unit in units(N, p, [m], path, solver):
                run_unit(unit)
            got = read_done(path)[2].get((N, p, m), "UNFINISHED")
            print(f"check N={N} p={p or 'odd'} m={m}: {got} (expected {want})", flush=True)
            bad += got != want
        with open(path) as fh:
            checked = all("witness_checked=True" in line for line in fh if "EMBEDDING" in line)
        print("CHECK PASSED" if bad == 0 and checked else "CHECK FAILED", flush=True)
        sys.exit(0 if bad == 0 and checked else 1)

    moduli = a.moduli or OPEN_CASES
    if a.status:
        print("\n".join(progress(a.N, a.p, moduli, a.results)))
        return
    todo = units(a.N, a.p, moduli, a.results, solver, a.reverse)
    jobs = max(1, min(a.jobs, len(todo)))
    append(a.results, [f"# {stamp()} run: N={a.N} p={a.p or 'odd'} moduli {moduli}, {len(todo)} sub-cases left, "
                       f"{jobs} worker{'s' * (jobs > 1)}, solver {solver}" + (", from the other end" if a.reverse else "")])
    signal.signal(signal.SIGTERM, interrupt)            # the workers set their own in init_worker
    signal.signal(signal.SIGINT, interrupt)
    breaks = 0
    while todo:
        try:
            # a new lock each time, since a worker that was killed may have held the old one
            ex = ProcessPoolExecutor(max_workers=jobs, mp_context=ctx, initializer=init_worker,
                                     initargs=(ctx.Lock(), os.getpid()))
            for fut in as_completed([ex.submit(run_unit, u) for u in todo]):
                fut.result()
            ex.shutdown()
            break
        except BrokenProcessPool:
            # A worker ended in the middle of a sub-case, most likely because memory ran out. The finished
            # sub-cases are in the file, so the program goes on with one worker fewer.
            end_workers()
            breaks += 1
            if breaks == 3:
                leave(a.results, "stopped, since workers ended unexpectedly three times", N=a.N, p=a.p, moduli=moduli)
            jobs = max(1, jobs - 1)
            todo = units(a.N, a.p, moduli, a.results, solver, a.reverse)
            append(a.results, [f"# {stamp()} a worker ended unexpectedly, perhaps for lack of memory, so the run "
                               f"goes on with {jobs} worker{'s' * (jobs > 1)} and {len(todo)} sub-cases left"])
        except BaseException as e:
            # Stopped (Ctrl-C or kill) or an error.
            end_workers()
            if not isinstance(e, KeyboardInterrupt):
                traceback.print_exc()
            leave(a.results, "stopped" if isinstance(e, KeyboardInterrupt) else f"stopped by an error ({e!r})",
                  N=a.N, p=a.p, moduli=moduli)
    append(a.results, [f"# {stamp()} finished: " + "; ".join(progress(a.N, a.p, moduli, a.results))])


def end_workers():
    """Ends the workers at once. The program does not wait for them in the usual way, since that can wait forever
    for a lock that a worker held when it was killed."""
    for proc in mp.active_children():
        proc.kill()
        proc.join(5)


def leave(path, why, N, p, moduli):
    """Records why the run ended and leaves without the clean-up of the worker pool (see end_workers)."""
    append(path, [f"# {stamp()} {why}: " + "; ".join(progress(N, p, moduli, path))])
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(1)


if __name__ == "__main__":
    main()
