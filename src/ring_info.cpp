// ring_info.cpp
//
// Prints the parameters of the BGV context that HElib builds for m, p, bits and c: the ring degree
// phi(m), the bit size of the full modulus (the ciphertext primes and the special primes), the
// standard deviation of the error, the Hamming weight parameter of the secret key and HElib's
// security estimate. scripts/security.py passes the same parameters to the lattice estimator.
//
// Usage: ring_info m p bits c

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <helib/helib.h>

int main(int argc, char** argv)
{
    if (argc < 5) return 1;
    long m = std::atol(argv[1]), p = std::atol(argv[2]), bits = std::atol(argv[3]), c = std::atol(argv[4]);
    helib::Context context = helib::ContextBuilder<helib::BGV>().m(m).p(p).r(1).bits(bits).c(c).build();
    helib::IndexSet primes = context.getCtxtPrimes() | context.getSpecialPrimes();
    double stdev = NTL::to_double(context.getStdev());
    if (context.getZMStar().getPow2() == 0) stdev *= std::sqrt(double(m));
    std::cout << "PHI_M: " << context.getPhiM() << "\n"
              << "FULL_MODULUS_BITS: " << context.logOfProduct(primes) / std::log(2.0) << "\n"
              << "ERROR_STDEV: " << stdev << "\n"
              << "SECRET_HWT: " << context.getHwt() << "\n"
              << "HELIB_SECURITY: " << context.securityLevel() << std::endl;
    return 0;
}
