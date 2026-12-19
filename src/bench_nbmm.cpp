// bench_nbmm.cpp
//
// Times one product of two encrypted N x N matrices over F_p in HElib's BGV, with the ring
// Z[x]/Phi_m(x), m = m1 m2 m3, seen as the tensor product of the cyclotomic rings of m1, m2 and m3.
// The matrices are cut into 16 x 16 blocks. A block of A becomes sum A[i][j] x1^i y^(k0^j) and a
// block of B becomes sum B[j][k] y*_j x3^k, where x1, y and x3 generate the three factors, the
// powers y^(k0^j) form a basis of the middle factor and y*_j is its dual basis for the trace. One
// ciphertext multiplication and the trace of the middle factor then give sum C[i][k] x1^i x3^k for
// the block C of AB. The blocks are multiplied by the cubic block product (mode cubic) or by
// Strassen's recursion over the blocks (mode strassen), and the trace is evaluated as a tower of
// two stages, of degrees d2 and s/d2.
//
// Usage: bench_nbmm mode N p m1 m2 m3 bits s d2 input_dir trials
//   mode       cubic or strassen
//   N          matrix dimension, 16 times a power of two
//   p          plaintext modulus
//   m1 m2 m3   pairwise coprime factors of m, with m2 prime
//   bits       bit size of the modulus chain, as requested from HElib
//   s          degree of the trace, m2 - 1
//   d2         degree of the first stage of the tower
//   input_dir  folder with A_N.txt and B_N.txt (A_N_int.txt and B_N_int.txt when p > 65537)
//   trials     number of timed evaluations
// The program prints the ring, the time of every evaluation in milliseconds, the mean of the 25
// fastest of them (of all, if there are fewer) and whether the decrypted result of the first
// evaluation is AB.

#include <iostream>
#include <fstream>
#include <chrono>
#include <exception>
#include <string>
#include <vector>
#include <algorithm>
#include <omp.h>
#include <helib/helib.h>
#include <NTL/ZZX.h>
#include <NTL/ZZ_pX.h>
#include <NTL/mat_ZZ_p.h>

using namespace std;
using namespace helib;
using namespace NTL;

unsigned long long power_mod(unsigned long long base, unsigned long long exp, unsigned long long mod) {
    unsigned long long res = 1; 
    unsigned long long b = base % mod;
    while(exp > 0) { 
        if (exp % 2 == 1) res = (res * b) % mod; 
        exp >>= 1; 
        b = (b * b) % mod; 
    }
    return res;
}

long gcd_l(long a, long b) {
    while (b != 0) { long t = b; b = a % b; a = t; }
    return a;
}

// The automorphisms that compute_tower_trace(c, k, base_p, m) applies, for the key-switching keys.
void add_tower_shifts(long k, unsigned long long base_p, long m, vector<long>& shifts) {
    if (k <= 1) return;
    long h = k / 2;
    add_tower_shifts(h, base_p, m, shifts);
    shifts.push_back(power_mod(base_p, h, m));
    if (k % 2 == 1) shifts.push_back(power_mod(base_p, k - 1, m));
}

// Returns the sum of tau_{b^t}(c) over t = 0, ..., k - 1, where b = base_p and tau_e is x -> x^e,
// by doubling: floor(log2 k) + hw(k) - 1 automorphisms.
Ctxt compute_tower_trace(const Ctxt& c, long k, unsigned long long base_p, long m) {
    if (k <= 1) return c;
    long h = k / 2;
    Ctxt c_half = compute_tower_trace(c, h, base_p, m);
    Ctxt c_next = c_half;
    
    unsigned long long shift_power = power_mod(base_p, h, m);
    if (shift_power != 1) {
        Ctxt c_eval = c_half;
        c_eval.smartAutomorph(shift_power);
        c_next += c_eval;
    } else {
        c_next += c_half;
    }
    
    if (k % 2 == 1) {
        unsigned long long rem_power = power_mod(base_p, k - 1, m);
        if (rem_power != 1) {
            Ctxt c_rem = c;
            c_rem.smartAutomorph(rem_power);
            c_next += c_rem;
        } else {
            c_next += c;
        }
    }
    return c_next;
}

vector<vector<Ctxt>> add_mat(const vector<vector<Ctxt>>& A, const vector<vector<Ctxt>>& B) {
    long k = A.size();
    vector<vector<Ctxt>> C = A;
    for(long i=0; i<k; i++) {
        for(long j=0; j<k; j++) {
            C[i][j] += B[i][j];
        }
    }
    return C;
}

vector<vector<Ctxt>> sub_mat(const vector<vector<Ctxt>>& A, const vector<vector<Ctxt>>& B) {
    long k = A.size();
    vector<vector<Ctxt>> C = A;
    for(long i=0; i<k; i++) {
        for(long j=0; j<k; j++) {
            C[i][j] -= B[i][j];
        }
    }
    return C;
}

// Strassen's recursion on the k x k grid of blocks, k a power of two. The leaves are products of
// single blocks.
vector<vector<Ctxt>> homo_strassen(const vector<vector<Ctxt>>& X, const vector<vector<Ctxt>>& Y, long k) {
    if (k == 1) {
        vector<vector<Ctxt>> C = X;
        C[0][0].multiplyBy(Y[0][0]);
        return C;
    }
    
    long half = k / 2;
    vector<vector<Ctxt>> X11(half, vector<Ctxt>(half, X[0][0])), X12=X11, X21=X11, X22=X11;
    vector<vector<Ctxt>> Y11(half, vector<Ctxt>(half, X[0][0])), Y12=Y11, Y21=Y11, Y22=Y11;
    
    for(long i=0; i<half; i++) {
        for(long j=0; j<half; j++) {
            X11[i][j] = X[i][j];           X12[i][j] = X[i][j+half];
            X21[i][j] = X[i+half][j];      X22[i][j] = X[i+half][j+half];
            Y11[i][j] = Y[i][j];           Y12[i][j] = Y[i][j+half];
            Y21[i][j] = Y[i+half][j];      Y22[i][j] = Y[i+half][j+half];
        }
    }

    vector<vector<Ctxt>> M1, M2, M3, M4, M5, M6, M7;

    #pragma omp task shared(M1, X11, X22, Y11, Y22) if(k > 1)
    M1 = homo_strassen(add_mat(X11, X22), add_mat(Y11, Y22), half);
    
    #pragma omp task shared(M2, X21, X22, Y11) if(k > 1)
    M2 = homo_strassen(add_mat(X21, X22), Y11, half);
    
    #pragma omp task shared(M3, X11, Y12, Y22) if(k > 1)
    M3 = homo_strassen(X11, sub_mat(Y12, Y22), half);
    
    #pragma omp task shared(M4, X22, Y21, Y11) if(k > 1)
    M4 = homo_strassen(X22, sub_mat(Y21, Y11), half);
    
    #pragma omp task shared(M5, X11, X12, Y22) if(k > 1)
    M5 = homo_strassen(add_mat(X11, X12), Y22, half);
    
    #pragma omp task shared(M6, X21, X11, Y11, Y12) if(k > 1)
    M6 = homo_strassen(sub_mat(X21, X11), add_mat(Y11, Y12), half);
    
    #pragma omp task shared(M7, X12, X22, Y21, Y22) if(k > 1)
    M7 = homo_strassen(sub_mat(X12, X22), add_mat(Y21, Y22), half);

    #pragma omp taskwait

    vector<vector<Ctxt>> C(k, vector<Ctxt>(k, X[0][0]));
    vector<vector<Ctxt>> C11 = add_mat(sub_mat(add_mat(M1, M4), M5), M7);
    vector<vector<Ctxt>> C12 = add_mat(M3, M5);
    vector<vector<Ctxt>> C21 = add_mat(M2, M4);
    vector<vector<Ctxt>> C22 = add_mat(add_mat(sub_mat(M1, M2), M3), M6);

    for(long i=0; i<half; i++) {
        for(long j=0; j<half; j++) {
            C[i][j] = C11[i][j];           C[i][j+half] = C12[i][j];
            C[i+half][j] = C21[i][j];      C[i+half][j+half] = C22[i][j];
        }
    }
    return C;
}

long symmetric_mod(__int128_t val, long p) {
    __int128_t res = val % p;
    if (res < 0) res += p;
    if (res > p / 2) res -= p;
    return (long)res;
}

// The least generator of (Z/mZ)^* for a prime m.
long find_generator(long m) {
    for(long g=2; g<m; g++) {
        long val = g;
        bool ok = true;
        for(long i=1; i<m-2; i++) {
            if (val == 1) { ok = false; break; }
            val = (val * g) % m;
        }
        if (ok && (val * g) % m == 1) return g;
    }
    return 2;
}

// The exponent k0 with k0 = g mod m2 for the least generator g of (Z/m2Z)^* and k0 = 1 mod m1 m3.
// The automorphism x -> x^k0 acts on the middle factor only.
long compute_k0_ring(long m1, long m2, long m3) {
    long m13 = m1 * m3;
    long g2 = find_generator(m2);
    for(long k = 1; k <= m1 * m2 * m3; ++k) {
        if (k % m2 == g2 && k % m13 == 1) {
            return k;
        }
    }
    return 1;
}

long modInverse(long a, long m) {
    long m0 = m, t, q;
    long x0 = 0, x1 = 1;
    if (m == 1) return 0;
    a = a % m;
    if (a < 0) a += m;
    while (a > 1) {
        q = a / m;
        t = m;
        m = a % m, a = t;
        t = x0;
        x0 = x1 - q * x0;
        x1 = t;
    }
    if (x1 < 0) x1 += m0;
    return x1;
}

int main(int argc, char *argv[]) {
    try {
        if (argc != 12 || (string(argv[1]) != "cubic" && string(argv[1]) != "strassen")) {
            cerr << "usage: " << argv[0] << " cubic|strassen N p m1 m2 m3 bits s d2 input_dir trials" << endl;
            return 2;
        }
        string mode = argv[1];
        long N_global = stol(argv[2]);
        unsigned long p = stoul(argv[3]);
        
        long m1 = stol(argv[4]);
        long m2 = stol(argv[5]);
        long m3 = stol(argv[6]);
        long bits = stol(argv[7]);
        long s_trace = stol(argv[8]);
        long d2 = stol(argv[9]);
        
        long m = m1 * m2 * m3;
        long d1 = s_trace / d2;
        long k0 = compute_k0_ring(m1, m2, m3);
        
        Context context = ContextBuilder<BGV>().m(m).p(p).r(1).bits(bits).c(2).build();
        SecKey secret_key(context);
        secret_key.GenSecKey();
        
        vector<long> needed_shifts;
        add_tower_shifts(d2, k0, m, needed_shifts);
        long k0_outer = power_mod(k0, d2, m);
        add_tower_shifts(d1, k0_outer, m, needed_shifts);
        
        sort(needed_shifts.begin(), needed_shifts.end());
        needed_shifts.erase(unique(needed_shifts.begin(), needed_shifts.end()), needed_shifts.end());
        
        for (long shift : needed_shifts) {
            long s_mod = shift % m;
            if (s_mod > 1 && gcd_l(s_mod, m) == 1) {
                secret_key.GenKeySWmatrix(1, s_mod, 0, 0);
            }
        }
        secret_key.setKeySwitchMap();
        const PubKey& public_key = secret_key;

        string input_dir = argv[10];
        int num_trials = stoi(argv[11]);
        
        string suffix = (p > 65537) ? "_int" : "";
        string pathA = input_dir + "/A_" + to_string(N_global) + suffix + ".txt";
        string pathB = input_dir + "/B_" + to_string(N_global) + suffix + ".txt";

        ifstream finA(pathA); ifstream finB(pathB);
        if (!finA.is_open() || !finB.is_open()) {
            cerr << "cannot read " << pathA << " and " << pathB << endl;
            return 1;
        }

        vector<vector<long>> A_mat(N_global, vector<long>(N_global));
        vector<vector<long>> B_mat(N_global, vector<long>(N_global));
        vector<vector<long>> C_expected(N_global, vector<long>(N_global, 0));
        
        for (int i = 0; i < N_global; ++i) {
            for (int j = 0; j < N_global; ++j) {
                finA >> A_mat[i][j]; finB >> B_mat[i][j];
                A_mat[i][j] = symmetric_mod(A_mat[i][j], p);
                B_mat[i][j] = symmetric_mod(B_mat[i][j], p);
            }
        }
        finA.close(); finB.close();

        for (int i = 0; i < N_global; ++i) {
            for (int j = 0; j < N_global; ++j) {
                __int128_t sum = 0;
                for (int k = 0; k < N_global; ++k) sum += (__int128_t)A_mat[i][k] * B_mat[k][j];
                C_expected[i][j] = symmetric_mod(sum, p);
            }
        }

        long m13 = m1 * m3;
        long m12 = m1 * m2;
        long m23 = m2 * m3;

        long e1 = (m23 * modInverse(m23, m1)) % m;
        long e2 = (m13 * modInverse(m13, m2)) % m;
        long e3 = (m12 * modInverse(m12, m3)) % m;

        ZZ_pPush global_modulus_push(to_ZZ(p));

        // Gram matrix of the trace form of Q(zeta_m2) on the basis y^(k0^j): the trace of y^e is
        // m2 - 1 = s if e = 0 mod m2 and -1 otherwise. Its inverse gives the dual basis.

        mat_ZZ_p Gram;
        Gram.SetDims(s_trace, s_trace);
        for(long i = 0; i < s_trace; ++i) {
            for(long j = 0; j < s_trace; ++j) {
                long k0_i = power_mod(k0, i, m2);
                long k0_j = power_mod(k0, j, m2);
                if ((k0_i + k0_j) % m2 == 0) {
                    Gram[i][j] = conv<ZZ_p>(s_trace);
                } else {
                    Gram[i][j] = conv<ZZ_p>(-1);
                }
            }
        }
        
        mat_ZZ_p GramInv;
        inv(GramInv, Gram);

        // Encode the blocks of A in the basis and the blocks of B in the dual basis.
        long block_dim = 16;
        long M_blocks = N_global / block_dim;
        
        vector<vector<ZZX>> polyA(M_blocks, vector<ZZX>(M_blocks, to_ZZX(0)));
        vector<vector<ZZX>> polyB(M_blocks, vector<ZZX>(M_blocks, to_ZZX(0)));

        for(long b_i = 0; b_i < M_blocks; b_i++) {
            for(long b_j = 0; b_j < M_blocks; b_j++) {
                
                for(long i = 0; i < block_dim; ++i) {
                    for(long j = 0; j < block_dim; ++j) {
                        long val = A_mat[b_i * block_dim + i][b_j * block_dim + j];
                        if(val == 0) continue;
                        long exp_v_j = power_mod(k0, j, m2);
                        unsigned long long idxA = ((unsigned long long)i * e1 + (unsigned long long)exp_v_j * e2) % m;
                        
                        long current = conv<long>(conv<ZZ>(coeff(polyA[b_i][b_j], idxA)));
                        SetCoeff(polyA[b_i][b_j], idxA, symmetric_mod((__int128_t)current + val, p));
                    }
                }
                
                for(long j = 0; j < block_dim; ++j) {
                    for(long k = 0; k < block_dim; ++k) {
                        long val = B_mat[b_i * block_dim + j][b_j * block_dim + k];
                        if (val == 0) continue;
                        for(long l = 0; l < s_trace; ++l) {
                            long c_kl = symmetric_mod(conv<long>(conv<ZZ>(GramInv[j][l])), p);
                            if (c_kl == 0) continue;
                            long term = symmetric_mod((__int128_t)val * c_kl, p);
                            long exp_v_l = power_mod(k0, l, m2);
                            unsigned long long idxB = ((unsigned long long)exp_v_l * e2 + (unsigned long long)k * e3) % m;
                            
                            long current = conv<long>(conv<ZZ>(coeff(polyB[b_i][b_j], idxB)));
                            SetCoeff(polyB[b_i][b_j], idxB, symmetric_mod((__int128_t)current + term, p));
                        }
                    }
                }
                
                ZZX Phim = context.getZMStar().getPhimX();
                ZZ_pX pPhim = to_ZZ_pX(Phim);
                
                ZZ_pX polyA_p = to_ZZ_pX(polyA[b_i][b_j]);
                polyA_p %= pPhim;
                polyA[b_i][b_j] = to_ZZX(polyA_p);
                
                ZZ_pX polyB_p = to_ZZ_pX(polyB[b_i][b_j]);
                polyB_p %= pPhim;
                polyB[b_i][b_j] = to_ZZX(polyB_p);

                for(long idx=0; idx<=deg(polyA[b_i][b_j]); ++idx) {
                    long current = conv<long>(conv<ZZ>(coeff(polyA[b_i][b_j], idx)));
                    SetCoeff(polyA[b_i][b_j], idx, symmetric_mod(current, p));
                }
                polyA[b_i][b_j].normalize();

                for(long idx=0; idx<=deg(polyB[b_i][b_j]); ++idx) {
                    long current = conv<long>(conv<ZZ>(coeff(polyB[b_i][b_j], idx)));
                    SetCoeff(polyB[b_i][b_j], idx, symmetric_mod(current, p));
                }
                polyB[b_i][b_j].normalize();
            }
        }

        vector<vector<Ctxt>> ctA(M_blocks, vector<Ctxt>(M_blocks, Ctxt(public_key)));
        vector<vector<Ctxt>> ctB(M_blocks, vector<Ctxt>(M_blocks, Ctxt(public_key)));
        
        for(long i=0; i<M_blocks; i++) {
            for(long j=0; j<M_blocks; j++) {
                public_key.Encrypt(ctA[i][j], polyA[i][j]);
                public_key.Encrypt(ctB[i][j], polyB[i][j]);
            }
        }
        
        vector<double> eval_records;
        vector<vector<Ctxt>> ctC_final(M_blocks, vector<Ctxt>(M_blocks, Ctxt(public_key)));

        for (int trial = 0; trial < num_trials; trial++) {
            vector<vector<Ctxt>> ctC(M_blocks, vector<Ctxt>(M_blocks, Ctxt(public_key)));
            
            auto eval_start = chrono::high_resolution_clock::now();

            if (mode == "strassen") {
                #pragma omp parallel
                {
                    #pragma omp single
                    {
                        ctC = homo_strassen(ctA, ctB, M_blocks);
                    }
                }
            } else {
                #pragma omp parallel for collapse(2)
                for(long i=0; i<M_blocks; i++) {
                    for(long j=0; j<M_blocks; j++) {
                        for(long k=0; k<M_blocks; k++) {
                            Ctxt temp = ctA[i][k];
                            temp.multiplyBy(ctB[k][j]);
                            
                            if (k == 0) ctC[i][j] = temp;
                            else ctC[i][j] += temp;
                        }
                    }
                }
            }
            
            #pragma omp parallel for collapse(2)
            for(long i=0; i<M_blocks; i++) {
                for(long j=0; j<M_blocks; j++) {
                    Ctxt c_inner = compute_tower_trace(ctC[i][j], d2, k0, m);
                    long new_base = power_mod(k0, d2, m);
                    ctC[i][j] = compute_tower_trace(c_inner, d1, new_base, m);
                }
            }
            
            auto eval_end = chrono::high_resolution_clock::now();
            double trial_ms = chrono::duration<double, std::milli>(eval_end - eval_start).count();
            
            eval_records.push_back(trial_ms);
            if (trial == 0) ctC_final = ctC;
        }
        
        cout << "ring m " << m << " n " << context.getPhiM() << " p " << p << endl;
        cout << "times_ms";
        for (double t : eval_records) cout << ' ' << t;
        cout << endl;

        sort(eval_records.begin(), eval_records.end());
        double sum_ms = 0.0;
        int actual_k = min(25, num_trials);
        for (int i = 0; i < actual_k; i++) {
            sum_ms += eval_records[i];
        }
        double avg_best_ms = sum_ms / actual_k;
        
        cout << "mean_fastest_ms " << avg_best_ms << endl;

        // Decrypt the result of the first evaluation and compare it with sum C[i][k] x1^i x3^k.

        ZZX Phim = context.getZMStar().getPhimX();
        bool correct = true;
        
        for(long b_i = 0; b_i < M_blocks; b_i++) {
            for(long b_j = 0; b_j < M_blocks; b_j++) {
                
                ZZX polyC = to_ZZX(0);
                for(long i = 0; i < block_dim; ++i) {
                    for(long k = 0; k < block_dim; ++k) {
                        unsigned long long idxC = ((unsigned long long)i * e1 + (unsigned long long)k * e3) % m;
                        long current = symmetric_mod(conv<long>(conv<ZZ>(coeff(polyC, idxC))), p);
                        long expected_val = C_expected[b_i * block_dim + i][b_j * block_dim + k];
                        SetCoeff(polyC, idxC, symmetric_mod((__int128_t)current + expected_val, p));
                    }
                }
                
                ZZX res_trace;
                secret_key.Decrypt(res_trace, ctC_final[b_i][b_j]);
                
                ZZ_pX polyC_p = to_ZZ_pX(polyC);
                ZZ_pX pPhim = to_ZZ_pX(Phim);
                ZZ_pX expected_trace_p = polyC_p % pPhim;
                ZZ_pX actual_trace_p = to_ZZ_pX(res_trace);
                
                long max_deg = max(deg(expected_trace_p), deg(actual_trace_p));
                for (long idx = 0; idx <= max_deg; ++idx) {
                    long exp_val = symmetric_mod(conv<long>(conv<ZZ>(coeff(expected_trace_p, idx))), p);
                    long act_val = symmetric_mod(conv<long>(conv<ZZ>(coeff(actual_trace_p, idx))), p);
                    if (exp_val != act_val) {
                        correct = false;
                        break;
                    }
                }
            }
        }

        cout << "verified " << (correct ? "yes" : "no") << endl;
        return correct ? 0 : 1;
    } catch (const exception& e) {
        cerr << "error: " << e.what() << endl;
        return 1;
    }
}
