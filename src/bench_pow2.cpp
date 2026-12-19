// bench_pow2.cpp
//
// Server-side Strassen packing of Theorem 5 (N_b = 1, m_2 = m_3 = 1) in HElib's BGV.
//
// The ring is Z[x]/Phi_m(x) with m = m_1 a power of two and p = 1 mod m, so that every slot is F_p and the
// automorphism eta = tau_5 permutes the slots in orbits of length m/4. A position t in [0, 7^k) is the slot
// eta^t(slot 0). The client places the entry X[a] of a 2^k x 2^k matrix at the position sum_h a_h 7^(h-1), where
// a_h in {0, 1, 2, 3} is the quadrant chosen at level h (0 upper left, 1 upper right, 2 lower left, 3 lower right).
// The server applies, for h = 1, ..., k, the digit map
//     Delta_h^M(P) = sum_{delta in sh(M)} mu_{h,delta} * eta^(delta 7^(h-1))(P),
//     mu_{h,delta}(t) = M[t_h][t_h - delta],
// with the left and right Strassen matrices L and R to the two operands, multiplies the two ciphertexts once, and
// applies the digit maps of the output matrix D. The result has AB at the positions of the input format and zeros
// in all other slots.
//
// The masks are encoded once, before the timed evaluation, over all primes of the modulus chain. The terms of a
// digit map, and the maps of the two operands, run in parallel with OpenMP when OMP_NUM_THREADS > 1. The rotations
// of a digit map do not share a digit decomposition (no hoisting).
//
// Usage: bench_pow2 m p k bits c trials [seed]
//   e.g. OMP_NUM_THREADS=1 bench_pow2 32768 65537 4 320 3 100
// Prints the security estimate of HElib, the bit size of the full modulus, the capacity before and after, the
// counts of operations, the time of the server's evaluation and whether the decrypted result is the format of AB.
// times_ms lists every trial in milliseconds, and mean_fastest_ms is the mean of the 25 fastest (of all if there
// are fewer), as for bench_nbmm.

#include <helib/helib.h>
#include <NTL/ZZX.h>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <random>
#include <set>
#include <stdexcept>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;
using namespace helib;

// Strassen's algorithm: rows are the products M1..M7, columns the quadrants 11, 12, 21, 22.
static const long L_[7][4] = {{1, 0, 0, 1}, {0, 0, 1, 1}, {1, 0, 0, 0}, {0, 0, 0, 1},
                              {1, 1, 0, 0}, {-1, 0, 1, 0}, {0, 1, 0, -1}};
static const long R_[7][4] = {{1, 0, 0, 1}, {1, 0, 0, 0}, {0, 1, 0, -1}, {-1, 0, 1, 0},
                              {0, 0, 0, 1}, {1, 1, 0, 0}, {0, 0, 1, 1}};
// rows are the quadrants of C, columns the products
static const long D_[4][7] = {{1, 0, 0, 1, -1, 0, 1}, {0, 0, 1, 0, 1, 0, 0},
                              {0, 1, 0, 1, 0, 0, 0}, {1, -1, 1, 0, 0, 1, 0}};

struct DigitMatrix {
  long rows, cols;  // output digits 0..rows-1, input digits 0..cols-1
  vector<vector<long>> a;
  set<long> shifts() const {  // sh(M) = {alpha - beta : M[alpha][beta] != 0}
    set<long> s;
    for (long i = 0; i < rows; i++)
      for (long j = 0; j < cols; j++)
        if (a[i][j] != 0) s.insert(i - j);
    return s;
  }
};

static DigitMatrix make(const long* data, long rows, long cols) {
  DigitMatrix M{rows, cols, vector<vector<long>>(rows, vector<long>(cols))};
  for (long i = 0; i < rows; i++)
    for (long j = 0; j < cols; j++) M.a[i][j] = data[i * cols + j];
  return M;
}

static long powmod(long b, long e, long m) {
  long r = 1;
  b %= m;
  if (b < 0) b += m;
  while (e > 0) {
    if (e & 1) r = (long)((__int128)r * b % m);
    b = (long)((__int128)b * b % m);
    e >>= 1;
  }
  return r;
}

static long invmod(long a, long m) {  // a and m coprime
  long t = 0, nt = 1, r = m, nr = a % m;
  while (nr != 0) {
    long q = r / nr;
    long tmp = t - q * nt;
    t = nt;
    nt = tmp;
    tmp = r - q * nr;
    r = nr;
    nr = tmp;
  }
  if (t < 0) t += m;
  return t;
}

static long digit(long t, long h) {  // h-th base-7 digit, h = 1, 2, ...
  for (long i = 1; i < h; i++) t /= 7;
  return t % 7;
}

static long reduce(long v, long p) {
  v %= p;
  if (v < 0) v += p;
  return v;
}

// one term mu * eta^e of a digit map
struct Step {
  long exp;  // e = 5^(delta 7^(h-1)) mod m, or 1 for delta = 0
  FatEncodedPtxt mask;
};

// one level of a digit map: the sum of its terms, computed in parallel
static Ctxt apply_level(const Ctxt& P, const vector<Step>& steps) {
  vector<Ctxt> terms(steps.size(), Ctxt(ZeroCtxtLike, P));
#pragma omp parallel for schedule(dynamic)
  for (long s = 0; s < (long)steps.size(); s++) {
    Ctxt term = P;
    if (steps[s].exp != 1) term.smartAutomorph(steps[s].exp);
    term.multByConstant(steps[s].mask);
    terms[s] = term;
  }
  Ctxt acc = terms[0];
  for (size_t s = 1; s < terms.size(); s++) acc += terms[s];
  return acc;
}

static void digit_maps(Ctxt& P, const vector<vector<Step>>& levels) {
  for (const auto& steps : levels) P = apply_level(P, steps);
}

int main(int argc, char* argv[]) {
  try {
    long m = argc > 1 ? atol(argv[1]) : 32768;
    long p = argc > 2 ? atol(argv[2]) : 65537;
    long k = argc > 3 ? atol(argv[3]) : 4;
    long bits = argc > 4 ? atol(argv[4]) : 320;
    long c = argc > 5 ? atol(argv[5]) : 3;
    long trials = argc > 6 ? atol(argv[6]) : 100;
    unsigned seed = argc > 7 ? (unsigned)atol(argv[7]) : 1;
    if (trials < 1) throw runtime_error("trials must be positive");
    long Nmat = 1L << k;
    long npos = 1;
    for (long h = 0; h < k; h++) npos *= 7;
    if (m < 8 || (m & (m - 1)) != 0 || (p - 1) % m != 0)
      throw runtime_error("m must be a power of two, at least 8, and p = 1 mod m");
    if (npos > m / 4) throw runtime_error("7^k exceeds the order m/4 of 5 modulo m");

    Context context = ContextBuilder<BGV>().m(m).p(p).r(1).bits(bits).c(c).build();
    SecKey sk(context);
    sk.GenSecKey();

    DigitMatrix L = make(&L_[0][0], 7, 4), R = make(&R_[0][0], 7, 4), D = make(&D_[0][0], 4, 7);
    long inv5 = invmod(5, m);
    auto eta_pow = [&](long d) { return d >= 0 ? powmod(5, d, m) : powmod(inv5, -d, m); };
    auto weight = [](long h) {  // 7^(h-1)
      long w = 1;
      for (long i = 1; i < h; i++) w *= 7;
      return w;
    };
    // keys for the automorphisms eta^(delta 7^(h-1)) with delta != 0
    set<long> exps;
    for (const DigitMatrix* M : {&L, &R, &D})
      for (long delta : M->shifts())
        if (delta != 0)
          for (long h = 1; h <= k; h++) exps.insert(eta_pow(delta * weight(h)));
    for (long e : exps) sk.GenKeySWmatrix(1, e, 0, 0);
    sk.setKeySwitchMap();
    const PubKey& pk = sk;
    const EncryptedArray& ea = context.getView();
    long nslots = ea.size();

    // the slot permutation of eta = tau_5, from the plaintext automorphism of the identity vector
    vector<long> idv(nslots);
    for (long i = 0; i < nslots; i++) idv[i] = i;
    NTL::ZZX f_id, f_moved;
    ea.encode(f_id, idv);
    plaintextAutomorph(f_moved, f_id, 5, m, context.getZMStar().getPhimX());
    vector<long> moved;
    ea.decode(moved, f_moved);
    vector<long> next(nslots, -1);  // the content of slot i moves to slot next[i]
    for (long j = 0; j < nslots; j++) next[moved[j]] = j;
    vector<long> slot(npos);  // slot of position t
    slot[0] = 0;
    for (long t = 1; t < npos; t++) slot[t] = next[slot[t - 1]];
    {
      set<long> seen(slot.begin(), slot.end());
      if ((long)seen.size() != npos) throw runtime_error("orbit of eta shorter than 7^k");
    }

    // random matrices with entries in [0, p)
    mt19937_64 rng(seed);
    uniform_int_distribution<long> U(0, p - 1);
    vector<vector<long>> A(Nmat, vector<long>(Nmat)), B = A, C = A;
    for (auto& row : A)
      for (auto& v : row) v = U(rng);
    for (auto& row : B)
      for (auto& v : row) v = U(rng);
    for (long i = 0; i < Nmat; i++)
      for (long j = 0; j < Nmat; j++) {
        __int128 s = 0;
        for (long l = 0; l < Nmat; l++) s += (__int128)A[i][l] * B[l][j];
        C[i][j] = (long)(s % p);
      }
    // position of the entry (i, j) in the input format
    auto pos_of = [&](long i, long j) {
      long t = 0, w = 1;
      for (long h = 1; h <= k; h++) {
        long rbit = (i >> (k - h)) & 1, cbit = (j >> (k - h)) & 1;
        t += (2 * rbit + cbit) * w;
        w *= 7;
      }
      return t;
    };
    auto encode_matrix = [&](const vector<vector<long>>& X) {
      vector<long> v(nslots, 0);
      for (long i = 0; i < Nmat; i++)
        for (long j = 0; j < Nmat; j++) v[slot[pos_of(i, j)]] = X[i][j];
      return PtxtArray(ea, v);
    };

    // the masks mu_{h,delta} of every level and shift of each digit map, encoded over all primes
    const IndexSet all_primes = context.allPrimes();
    auto masks_for = [&](const DigitMatrix& M) {
      vector<vector<Step>> levels;
      for (long h = 1; h <= k; h++) {
        vector<Step> steps;
        for (long delta : M.shifts()) {
          vector<long> v(nslots, 0);
          bool any = false;
          for (long t = 0; t < npos; t++) {
            long th = digit(t, h), beta = th - delta;
            if (th < M.rows && beta >= 0 && beta < M.cols && M.a[th][beta] != 0) {
              v[slot[t]] = reduce(M.a[th][beta], p);
              any = true;
            }
          }
          if (!any) continue;
          EncodedPtxt eptxt;
          PtxtArray(ea, v).encode(eptxt);
          steps.push_back({delta == 0 ? 1 : eta_pow(delta * weight(h)), FatEncodedPtxt(eptxt, all_primes)});
        }
        levels.push_back(std::move(steps));
      }
      return levels;
    };
    auto mL = masks_for(L), mR = masks_for(R), mD = masks_for(D);
    long n_aut = 0, n_cmult = 0;
    for (const auto* levels : {&mL, &mR, &mD})
      for (const auto& steps : *levels)
        for (const Step& st : steps) {
          n_cmult++;
          if (st.exp != 1) n_aut++;
        }

    Ctxt cA(pk), cB(pk);
    encode_matrix(A).encrypt(cA);
    encode_matrix(B).encrypt(cB);
    double cap0 = cA.capacity();

    vector<double> times;
    Ctxt result(pk);
    double cap_before_mult = 0;
    for (long tr = 0; tr < trials; tr++) {
      Ctxt x = cA, y = cB;
      auto t0 = chrono::high_resolution_clock::now();
#pragma omp parallel sections
      {
#pragma omp section
        digit_maps(x, mL);
#pragma omp section
        digit_maps(y, mR);
      }
      if (tr == 0) cap_before_mult = min(x.capacity(), y.capacity());
      x.multiplyBy(y);
      digit_maps(x, mD);
      auto t1 = chrono::high_resolution_clock::now();
      times.push_back(chrono::duration<double, milli>(t1 - t0).count());
      if (tr == 0) result = x;
    }

    PtxtArray dec(ea);
    dec.decrypt(result, sk);
    vector<long> vals;
    dec.store(vals);
    // AB at the output positions, zero in every other slot
    vector<char> is_out(nslots, 0);
    long wrong = 0, stray = 0;
    for (long i = 0; i < Nmat; i++)
      for (long j = 0; j < Nmat; j++) {
        long s = slot[pos_of(i, j)];
        is_out[s] = 1;
        if (reduce(vals[s], p) != C[i][j]) wrong++;
      }
    for (long s = 0; s < nslots; s++)
      if (!is_out[s] && reduce(vals[s], p) != 0) stray++;

    vector<double> in_order = times;
    sort(times.begin(), times.end());
    long best = min<long>(25, trials);
    double best_mean = 0, mean = 0;
    for (long i = 0; i < best; i++) best_mean += times[i];
    best_mean /= best;
    for (double t : times) mean += t;
    mean /= times.size();
    long threads = 1;
#ifdef _OPENMP
    threads = omp_get_max_threads();
#endif
    cout << "m " << m << " n " << context.getPhiM() << " p " << p << " k " << k << " N " << Nmat << " slots "
         << nslots << " threads " << threads << "\n";
    cout << "security_level " << context.securityLevel() << "\n";
    cout << "bits_requested " << bits << " bits_full_modulus " << context.bitSizeOfQ() << " c " << c << "\n";
    cout << "capacity_fresh " << cap0 << " capacity_before_mult " << cap_before_mult << " capacity_result "
         << result.capacity() << "\n";
    cout << "automorphisms " << n_aut << " cmult " << n_cmult << " mult 1 keys " << exps.size() << "\n";
    cout << "trials " << trials << " eval_ms_min " << times.front() << " eval_ms_mean_all " << mean << "\n";
    cout << "times_ms";
    for (double t : in_order) cout << ' ' << t;
    cout << "\n";
    cout << "mean_fastest_ms " << best_mean << "\n";
    bool ok = wrong == 0 && stray == 0;
    cout << "verified " << (ok ? "yes" : "no") << " wrong_entries " << wrong
         << " nonzero_other_slots " << stray << "\n";
    return ok ? 0 : 2;
  } catch (const exception& e) {
    cerr << "error: " << e.what() << "\n";
    return 1;
  }
}
