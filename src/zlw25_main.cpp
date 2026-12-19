// zlw25_main.cpp
//
// Runs matrix_nonsquare of HEMat_nonsquare (Zheng, Li and Wang) for the dimensions given on the
// command line. The main() of their BGV_matrix_new.cpp runs a fixed list of sizes, so CMakeLists.txt
// compiles that file with its main() renamed, and this file supplies main().
//
// Usage: zlw25_nonsquare m l n
// multiplies m x l by l x n matrices NUM_TESTS = 10 times. It reads
// ../../data/input/mat_<m>_<l>_<n>_A.txt and _B.txt and writes to ../../data/output, relative to
// the folder it runs in, so scripts/benchmark.py runs it in <HEMat_nonsquare>/build/bin.

#include <cstdio>
#include <cstdlib>

void matrix_nonsquare(int m, int l, int n);

int main(int argc, char** argv)
{
  if (argc != 4) {
    std::fprintf(stderr, "usage: %s m l n\n", argv[0]);
    return 2;
  }
  matrix_nonsquare(std::atoi(argv[1]), std::atoi(argv[2]), std::atoi(argv[3]));
  return 0;
}
