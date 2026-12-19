"""Search for bilinear monomial embeddings of M_N(F_p) over R_p = F_p[x]/<Phi_m(x)> with coefficient readout.

An embedding is given by exponents f(i,j), g(k,l) in Z/mZ (the monomial x^a of R_p depends only on a mod m, since
Phi_m divides x^m - 1) and readout exponents 0 <= c(i,l) < n = phi(m). With R[a][c] the coefficient of x^c in the
remainder of x^a modulo Phi_m over Z, the coefficient of x^{c(i,l)} in P_A P_B is
    sum over (i',j,k,l') of A[i'][j] B[k][l'] R[f(i',j) + g(k,l')][c(i,l)]   (mod p),
so coefficient readout holds exactly when R[f(i',j) + g(k,l')][c(i,l)] = delta(i'=i, j=k, l'=l) mod p for all
indices. The remainder of x^a modulo the monic Phi_m has integer coefficients that do not depend on p, so for an odd
prime p the condition is the integer condition R = delta unless p divides R - delta for some value of R. The script
records the values of R and, if some lie outside {-1, 0, 1}, also searches modulo the odd primes that matter.

Usage: python3 -I coeff_readout.py N m [m ...]      (prints SAT with a witness, or UNSAT, for each m)
"""
import sys, time, itertools
from pysat.formula import CNF, IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver


# ---------------------------------------------------------------- integer polynomials (lists, lowest degree first)
def poly_divexact(a, b):
    """a / b over Z for monic b dividing a."""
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
    if m in _cyc:
        return _cyc[m]
    p = [-1] + [0] * (m - 1) + [1]           # x^m - 1
    for d in range(1, m):
        if m % d == 0:
            p = poly_divexact(p, cyclotomic(d))
    _cyc[m] = p
    return p


def remainders(m):
    """R[a][c] for 0 <= a < m, 0 <= c < n: coefficient of x^c in x^a mod Phi_m over Z."""
    phi = cyclotomic(m)
    n = len(phi) - 1
    assert phi[n] == 1
    R = []
    cur = [1] + [0] * (n - 1)
    for a in range(m):
        R.append(cur[:])
        # multiply by x and reduce
        top = cur[n - 1]
        cur = [0] + cur[:n - 1]
        if top:
            for i in range(n):
                cur[i] -= top * phi[i]
    # check x^m = 1
    assert cur == [1] + [0] * (n - 1), "x^m != 1 mod Phi_m"
    return n, R


# ---------------------------------------------------------------- the SAT instance
def search(N, m, p=None, solver="cadical153", time_limit=None, sum_depends_on_j=False, symmetry=True):
    """p None: the integer condition R = delta. p a prime: the condition modulo p. With sum_depends_on_j, require that
    f(i,j) + g(j,l) is not the same for all j, for some (i,l)."""
    n, R = remainders(m)
    ok = (lambda v, d: v == d) if p is None else (lambda v, d: (v - d) % p == 0)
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
        enc = CardEnc.atmost(lits=lits, bound=1, vpool=pool, encoding=EncType.seqcounter)
        cnf.extend(enc.clauses)

    for e in idx:
        exactly_one(F[e]); exactly_one(G[e]); exactly_one(C[e])
    for pr in pairs:
        ea, eb = pr
        for a in range(m):
            for b in range(m):
                cnf.append([-F[ea][a], -G[eb][b], T[pr][(a + b) % m]])
        enc = CardEnc.atmost(lits=T[pr], bound=1, vpool=pool, encoding=EncType.seqcounter)
        cnf.extend(enc.clauses)
    # readout: if c(i,l) = c then the sum of every pair lies where R has the required value
    allowed = {}
    for c in range(n):
        for d in (0, 1):
            allowed[(c, d)] = [s for s in range(m) if ok(R[s][c], d)]
    for (i, l) in idx:
        for pr in pairs:
            (i1, j), (k, l1) = pr
            d = 1 if (i1 == i and l1 == l and j == k) else 0
            for c in range(n):
                cnf.append([-C[(i, l)][c]] + [T[pr][s] for s in allowed[(c, d)]])
    # the joint translation f + t, g - t keeps every sum: put f(0,0) = 0
    cnf.append([F[(0, 0)][0]])
    if symmetry and N >= 2:
        # Permuting the rows of A and C, the columns of B and C, and the inner index (columns of A, rows of B) maps
        # embeddings to embeddings. The readout exponents c(i,l) are distinct (two entries cannot be read from one
        # coefficient), so the rows and columns can be permuted to put the least c at (0,0) and to make row 0 and
        # column 0 of c increasing. The translation f + t, g - t, which changes no c, then gives f(0,0) = 0. The
        # f(0,j) are distinct, since A -> P_A is injective, and a permutation of the inner indices other than 0,
        # which keeps f(0,0) and every c, makes f(0,1) < ... < f(0,N-1). In the other order the translation, which
        # works modulo m, could undo the order of the f(0,j).
        def less(X, Y, size):      # value(X) < value(Y)
            for a in range(size):
                for b in range(a + 1):
                    cnf.append([-X[a], -Y[b]])
        for l in range(N - 1):
            less(C[(0, l)], C[(0, l + 1)], n)
        for i in range(N - 1):
            less(C[(i, 0)], C[(i + 1, 0)], n)
        for j in range(1, N - 1):
            less(F[(0, j)], F[(0, j + 1)], m)
    if sum_depends_on_j:
        ds = []
        for (i, l) in idx:
            pr1 = ((i, 0), (0, l))
            for j in range(1, N):
                pr2 = ((i, j), (j, l))
                d = pool.id(("D", i, l, j))
                ds.append(d)
                for s_ in range(m):
                    cnf.append([-d, -T[pr1][s_], -T[pr2][s_]])
        cnf.append(ds)
    t0 = time.time()
    with Solver(name=solver, bootstrap_with=cnf.clauses) as S:
        sat = S.solve()
        model = S.get_model() if sat else None
    dt = time.time() - t0
    if not sat:
        return dict(m=m, n=n, p=p, sat=False, time=dt, vars=pool.top, clauses=len(cnf.clauses))
    pos = set(v for v in model if v > 0)
    f = {e: next(a for a in range(m) if F[e][a] in pos) for e in idx}
    g = {e: next(a for a in range(m) if G[e][a] in pos) for e in idx}
    c = {e: next(x for x in range(n) if C[e][x] in pos) for e in idx}
    # verify the witness directly
    for (i, l) in idx:
        for (i1, j) in idx:
            for (k, l1) in idx:
                d = 1 if (i1 == i and l1 == l and j == k) else 0
                assert ok(R[(f[(i1, j)] + g[(k, l1)]) % m][c[(i, l)]], d)
    return dict(m=m, n=n, p=p, sat=True, f=f, g=g, c=c, time=dt, vars=pool.top, clauses=len(cnf.clauses))


def special_primes(m):
    """Odd primes p for which R = delta mod p has solutions with R != delta."""
    n, R = remainders(m)
    vals = set(v for row in R for v in row)
    ps = set()
    for v in vals:
        for w in (v, v - 1):
            w = abs(w)
            q = 3
            while w > 1 and q <= w:
                if w % q == 0:
                    ps.add(q)
                    while w % q == 0:
                        w //= q
                q += 2
    return sorted(vals), sorted(ps)


if __name__ == "__main__":
    args = sys.argv[1:]
    N = int(args.pop(0))
    fixed_p = None
    depends = False
    while args and args[0].startswith("--"):
        opt = args.pop(0)
        if opt == "--p":
            fixed_p = int(args.pop(0))
        elif opt == "--depends":
            depends = True
    for m in map(int, args):
        vals, ps = special_primes(m)
        for p in ([fixed_p] if fixed_p else [None] + ps):
            r = search(N, m, p, sum_depends_on_j=depends)
            tag = "SAT" if r["sat"] else "UNSAT"
            print(f"N={N} m={m} n={r['n']} values={vals} p={'odd, integer condition' if p is None else p}: {tag}"
                  f"  ({r['vars']} vars, {r['clauses']} clauses, {r['time']:.1f}s)", flush=True)
            if r["sat"]:
                print("   f =", r["f"]); print("   g =", r["g"]); print("   c =", r["c"], flush=True)
