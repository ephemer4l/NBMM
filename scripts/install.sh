#!/usr/bin/env bash
#
# install.sh
#
# Builds everything that scripts/benchmark.py and scripts/run_all.sh run, without root. The steps:
#   1. Check the tools and libraries that the builds need: git, cmake 3.16 or later, make, GCC with OpenMP, perl,
#      tar, gzip, sha256sum, curl or wget, GMP 6.2.0 or later and python3.
#   2. Build NTL 11.5.1 and HElib 2.3.0 into $HELIB.
#   3. Clone HEMat of Zheng, Li and Wang into $DEPS/HEMat and build it with Release and -march=native.
#   4. Clone HEMat_nonsquare of Zheng, Li and Wang into $DEPS/HEMat_nonsquare.
#   5. Build the programs of this repository, HEMat_nonsquare among them, into build/.
#   6. Clone the lattice estimator into $DEPS/lattice-estimator if Sage is installed.
# Every program then runs once on a small case, so that a problem shows up now and not in the middle of a run.
# Steps that an earlier run finished are skipped, and after a failure a new run continues where the last one
# stopped. When a system package is missing, the script stops and prints the command that installs it.
#
# Usage:
#   bash scripts/install.sh
#   env JOBS=1 bash scripts/install.sh         (one compile job at a time, if memory is short)
#   env HELIB=/path bash scripts/install.sh    (NTL and HElib in another prefix, or an earlier install there)
#   env DEPS=/path bash scripts/install.sh     (the dependencies in another folder)
#   env GMP_PREFIX=/path bash scripts/install.sh   (a GMP outside the compiler's search paths)
#   env ALLOW_ROOT=1 bash scripts/install.sh   (as root, on a throwaway machine such as Colab)
#
# Every step writes its full output to a log in $DEPS/logs. When a step fails, the script prints the end of its
# log and stops.

set -euo pipefail

REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)

# ----------------------------------------------------------------------------------------------------------------
# Settings. Each one can be set from the environment, and relative paths are taken from the current folder.
# ----------------------------------------------------------------------------------------------------------------

# Folder of the dependencies: the sources of NTL and HElib, the checkouts of HEMat, HEMat_nonsquare and the
# lattice estimator, and the logs.
DEPS=${DEPS:-$REPO/deps}
case $DEPS in /*) ;; *) DEPS=$PWD/$DEPS ;; esac
# Installation prefix of NTL and HElib.
HELIB=${HELIB:-$DEPS/helib}
case $HELIB in /*) ;; *) HELIB=$PWD/$HELIB ;; esac
# Number of parallel compile jobs.
JOBS=${JOBS:-$(nproc 2> /dev/null || echo 2)}
# Prefix of GMP, needed only for a GMP outside the compiler's default search paths. Empty means the system GMP.
GMP_PREFIX=${GMP_PREFIX:-}
if [ -n "$GMP_PREFIX" ]; then
  case $GMP_PREFIX in /*) ;; *) GMP_PREFIX=$PWD/$GMP_PREFIX ;; esac
fi

SRC=$DEPS/src
LOG_DIR=$DEPS/logs

# A scratch folder for the test programs of step 1, removed when the script ends. It lies in $DEPS and not in
# /tmp, since /tmp is often mounted noexec, and then the test programs could not run.
mkdir -p "$SRC" "$LOG_DIR"
TMP_DIR=$(mktemp -d "$DEPS/check.XXXXXX")
trap 'rm -rf "$TMP_DIR"' EXIT

# NTL is pinned to the version that HElib 2.3.0 downloads in its package build, with the SHA-256 sum of the
# archive from HElib's dependencies/ntl/CMakeLists.txt and HElib's two download addresses.
NTL_VERSION=11.5.1
NTL_SHA256=210d06c31306cbc6eaf6814453c56c776d9d8e8df36d74eb306f6a523d1c6a8a
NTL_URLS=("https://libntl.org/ntl-$NTL_VERSION.tar.gz" "https://www.shoup.net/ntl/ntl-$NTL_VERSION.tar.gz")

# HElib 2.3.0 (July 2023), the latest release, pinned to the commit of its tag.
HELIB_REPO=https://github.com/homenc/HElib.git
HELIB_TAG=v2.3.0
HELIB_COMMIT=3e337a66a91a92d49de6a9505340826b0eb71081

# HEMat, the code of Zheng, Li and Wang for ePrint 2023/1649, and HEMat_nonsquare, the code that the published
# version (Designs, Codes and Cryptography 93, 2025) names, each at its latest commit.
HEMAT_REPO=https://github.com/XiaopengZheng/HEMat.git
HEMAT_COMMIT=3180f5eb80e591a2f959e14f4af952b7d603445f
ZLW25_REPO=https://github.com/XiaopengZheng/HEMat_nonsquare.git
ZLW25_COMMIT=e724834aa4e2431da4b66ba750645b7d0d142de0

# The lattice estimator, at the commit of the estimates in the paper.
ESTIMATOR_REPO=https://github.com/malb/lattice-estimator.git
ESTIMATOR_COMMIT=bef23e57c6330c20e93a0935a01db859831b0e08

# NTL, HElib, HEMat and our programs are all built with the system compilers, /usr/bin/gcc and /usr/bin/g++ when
# they exist.
if [ -x /usr/bin/gcc ]; then CC=/usr/bin/gcc; else CC=gcc; fi
if [ -x /usr/bin/g++ ]; then CXX=/usr/bin/g++; else CXX=g++; fi

# ----------------------------------------------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------------------------------------------

# Prints the heading of a step.
step() { printf '\n==> %s\n' "$*"; }

# Prints an indented line of detail.
info() { printf '    %s\n' "$*"; }

# Prints an error message and stops the script.
die() {
  printf '\nERROR: %s\n' "$*" >&2
  exit 1
}

# Runs a command and appends its output to the log $LOG_DIR/<name>.log. When the command fails, it prints the
# command and the last 40 lines of the log, and stops the script.
# Arguments: the name of the log, then the command and its arguments.
run_logged() {
  local name=$1
  shift
  local log=$LOG_DIR/$name.log
  printf '\n$ %s\n' "$*" >> "$log"
  if ! "$@" >> "$log" 2>&1; then
    printf '\nERROR: this command failed:\n  %s\nThe last lines of %s:\n\n' "$*" "$log" >&2
    tail -n 40 "$log" >&2
    exit 1
  fi
}

# Starts a fresh log $LOG_DIR/<name>.log with the date at its top.
new_log() { printf '%s\n' "$(date)" > "$LOG_DIR/$1.log"; }

# Succeeds when version $1 is at least version $2, comparing numerically field by field.
version_ge() { [ "$(printf '%s\n%s\n' "$2" "$1" | sort -V | head -n 1)" = "$2" ]; }

# Prints the folder of helibConfig.cmake in the HElib prefix, for an ordinary install and for HElib's package build.
# Fails when HElib is not installed there.
helib_cmake_dir() {
  if [ -f "$HELIB/share/cmake/helib/helibConfig.cmake" ]; then
    printf '%s\n' "$HELIB/share/cmake/helib"
  elif [ -f "$HELIB/helib_pack/share/cmake/helib/helibConfig.cmake" ]; then
    printf '%s\n' "$HELIB/helib_pack/share/cmake/helib"
  else
    return 1
  fi
}

# Prints the library path of the test runs below, the one that scripts/benchmark.py sets.
lib_path() { printf '%s\n' "$HELIB/lib:$HELIB/helib_pack/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"; }

# Downloads a URL to a file with curl or wget.
# Arguments: the URL and the output file.
download() {
  if command -v curl > /dev/null 2>&1; then
    curl -fL --retry 2 -o "$2" "$1" >> "$LOG_DIR/ntl.log" 2>&1
  else
    wget -O "$2" "$1" >> "$LOG_DIR/ntl.log" 2>&1
  fi
}

# Succeeds when the file has the SHA-256 sum of the NTL archive.
ntl_sha256_ok() { [ "$(sha256sum "$1" | awk '{print $1}')" = "$NTL_SHA256" ]; }

# Succeeds when NTL $NTL_VERSION is installed in the HElib prefix as a shared library with threads.
ntl_is_installed() {
  grep -q "NTL_VERSION \"$NTL_VERSION\"" "$HELIB/include/NTL/version.h" 2> /dev/null &&
    grep -Eq '^#define NTL_THREADS([[:space:]]|$)' "$HELIB/include/NTL/config.h" 2> /dev/null &&
    [ -e "$HELIB/lib/libntl.so" ]
}

# ----------------------------------------------------------------------------------------------------------------
# Step 1: prerequisites
# ----------------------------------------------------------------------------------------------------------------

# Lists of what is missing, with the Gentoo and Debian packages that provide it, and of other problems.
MISSING=()
ATOMS=()
DEBS=()
PROBLEMS=()

# Records a missing command together with its Gentoo and Debian packages.
# Arguments: the command and the two packages.
need_command() {
  if ! command -v "$1" > /dev/null 2>&1; then
    MISSING+=("the command $1")
    ATOMS+=("$2")
    DEBS+=("$3")
  fi
}

check_prerequisites() {
  step "Checking tools and libraries"
  if [ "$(id -u)" -eq 0 ] && [ "${ALLOW_ROOT:-0}" != 1 ]; then
    die "Run this as your normal user, not as root. Everything goes into your home directory."
  fi
  [ -f "$REPO/CMakeLists.txt" ] && [ -f "$REPO/src/bench_nbmm.cpp" ] ||
    die "install.sh must stay in the scripts folder of the repository."
  new_log prerequisites
  local log=$LOG_DIR/prerequisites.log

  need_command git dev-vcs/git git
  need_command cmake dev-build/cmake cmake
  need_command make dev-build/make make
  need_command "$CC" sys-devel/gcc gcc
  need_command "$CXX" sys-devel/gcc g++
  need_command perl dev-lang/perl perl
  need_command tar app-arch/tar tar
  need_command gzip app-arch/gzip gzip
  need_command sha256sum sys-apps/coreutils coreutils
  need_command python3 dev-lang/python python3
  if ! command -v curl > /dev/null 2>&1 && ! command -v wget > /dev/null 2>&1; then
    MISSING+=("curl or wget")
    ATOMS+=(net-misc/curl)
    DEBS+=(curl)
  fi

  # HElib 2.3.0 needs CMake 3.16 or later.
  local cmake_version=""
  if command -v cmake > /dev/null 2>&1; then
    cmake_version=$(cmake --version | awk 'NR == 1 {print $3}')
    if ! version_ge "$cmake_version" 3.16; then
      PROBLEMS+=("cmake $cmake_version is older than 3.16, which HElib needs.")
    fi
  fi

  local tmp=$TMP_DIR

  # Our benchmark compiles with -march=native and OpenMP, so the compiler must accept both.
  local cxx_version=""
  if command -v "$CXX" > /dev/null 2>&1; then
    cxx_version=$("$CXX" -dumpfullversion 2> /dev/null || "$CXX" -dumpversion)
    printf '\n== OpenMP check\n' >> "$log"
    cat > "$tmp/omp.cpp" << 'EOF'
#include <cstdio>
#include <omp.h>
int main() {
  int n = 0;
#pragma omp parallel reduction(+ : n)
  n += 1;
  std::printf("%d\n", n);
  return n > 0 ? 0 : 1;
}
EOF
    if ! "$CXX" -std=c++17 -O2 -march=native -fopenmp "$tmp/omp.cpp" -o "$tmp/omp" >> "$log" 2>&1; then
      PROBLEMS+=("$CXX cannot build an OpenMP program with -march=native (details in $log). GCC needs OpenMP support, which on Gentoo is the USE flag openmp of sys-devel/gcc.")
    elif ! "$tmp/omp" >> "$log" 2>&1; then
      PROBLEMS+=("A test program compiled in $tmp but did not run (details in $log).")
    fi
  fi

  # HElib needs GMP 6.2.0 or later. GCC depends on GMP, so on Gentoo it is always installed.
  local gmp_version=""
  local gmp_flags=()
  if [ -n "$GMP_PREFIX" ]; then
    gmp_flags=("-I$GMP_PREFIX/include" "-L$GMP_PREFIX/lib" "-Wl,-rpath,$GMP_PREFIX/lib")
  fi
  if command -v "$CXX" > /dev/null 2>&1; then
    printf '\n== GMP check\n' >> "$log"
    cat > "$tmp/gmp.cpp" << 'EOF'
#include <cstdio>
#include <gmp.h>
int main() {
  mpz_t x;
  mpz_init_set_ui(x, 1);
  mpz_clear(x);
  std::printf("%d.%d.%d\n", __GNU_MP_VERSION, __GNU_MP_VERSION_MINOR, __GNU_MP_VERSION_PATCHLEVEL);
  return 0;
}
EOF
    if ! "$CXX" ${gmp_flags[@]+"${gmp_flags[@]}"} "$tmp/gmp.cpp" -o "$tmp/gmp" -lgmp >> "$log" 2>&1; then
      MISSING+=("the GMP headers and library")
      ATOMS+=(dev-libs/gmp)
      DEBS+=(libgmp-dev)
    elif ! gmp_version=$("$tmp/gmp" 2>> "$log"); then
      PROBLEMS+=("A test program compiled in $tmp but did not run (details in $log).")
    elif ! version_ge "$gmp_version" 6.2.0; then
      PROBLEMS+=("GMP $gmp_version is older than 6.2.0, which HElib needs.")
    fi
  fi

  local python_version=""
  if command -v python3 > /dev/null 2>&1; then
    python_version=$(python3 -c 'import platform; print(platform.python_version())')
  fi

  if [ ${#MISSING[@]} -gt 0 ]; then
    printf '\nThese are missing:\n' >&2
    printf '  %s\n' "${MISSING[@]}" >&2
    if command -v apt-get > /dev/null 2>&1; then
      printf '\nOn Debian or Ubuntu they come with\n  sudo apt-get install %s\n' \
        "$(printf '%s\n' "${DEBS[@]}" | sort -u | paste -sd ' ' -)" >&2
    elif command -v emerge > /dev/null 2>&1; then
      printf '\nOn Gentoo they come with\n  emerge --ask --noreplace %s\n' \
        "$(printf '%s\n' "${ATOMS[@]}" | sort -u | paste -sd ' ' -)" >&2
    fi
    if [ ${#PROBLEMS[@]} -gt 0 ]; then
      printf '\nThere are also these problems:\n' >&2
      printf '  %s\n' "${PROBLEMS[@]}" >&2
    fi
    die "Run scripts/install.sh again once they are installed."
  fi
  if [ ${#PROBLEMS[@]} -gt 0 ]; then
    printf '\n' >&2
    printf '  %s\n' "${PROBLEMS[@]}" >&2
    die "Run scripts/install.sh again once these are fixed."
  fi

  info "git $(git --version | awk '{print $3}'), cmake $cmake_version, $(basename "$CXX") $cxx_version, GMP $gmp_version"
  info "Python $python_version"
  info "HELIB=$HELIB"
  info "DEPS=$DEPS, JOBS=$JOBS"
}

# ----------------------------------------------------------------------------------------------------------------
# Step 2: NTL and HElib
# ----------------------------------------------------------------------------------------------------------------

# Downloads the NTL archive into $SRC unless a copy with the right SHA-256 sum is there.
fetch_ntl() {
  local archive=$SRC/ntl-$NTL_VERSION.tar.gz
  if [ -f "$archive" ] && ntl_sha256_ok "$archive"; then
    info "Using the archive $archive"
    return 0
  fi
  rm -f "$archive"
  local url
  for url in "${NTL_URLS[@]}"; do
    info "Downloading $url"
    if download "$url" "$archive.part" && ntl_sha256_ok "$archive.part"; then
      mv "$archive.part" "$archive"
      return 0
    fi
    rm -f "$archive.part"
  done
  die "Could not download NTL $NTL_VERSION with the SHA-256 sum $NTL_SHA256 (details in $LOG_DIR/ntl.log)."
}

build_ntl() {
  step "NTL $NTL_VERSION in $HELIB"
  if ntl_is_installed; then
    info "Already installed."
    return 0
  fi
  new_log ntl
  fetch_ntl
  rm -rf "${SRC:?}/ntl-$NTL_VERSION"
  run_logged ntl tar -xzf "$SRC/ntl-$NTL_VERSION.tar.gz" -C "$SRC"

  # The options of HElib's package build: a shared library, GMP for the long integers, threads and thread boosting.
  # NTL's other defaults stay, among them NATIVE=on, which compiles with -march=native. -std=gnu++17 is the default
  # language standard of GCC up to version 15, and setting it keeps a newer GCC from changing it.
  local args=(PREFIX="$HELIB" SHARED=on NTL_GMP_LIP=on NTL_THREADS=on NTL_THREAD_BOOST=on CXX="$CXX"
    CXXFLAGS="-g -O2 -std=gnu++17")
  if [ -n "$GMP_PREFIX" ]; then
    args+=(GMP_PREFIX="$GMP_PREFIX")
  fi
  info "Configuring, compiling and installing (log: $LOG_DIR/ntl.log)"
  (
    cd "$SRC/ntl-$NTL_VERSION/src"
    run_logged ntl ./configure "${args[@]}"
    run_logged ntl make -j"$JOBS"
    run_logged ntl make install
  )
  ntl_is_installed || die "NTL is not where it should be after make install (log: $LOG_DIR/ntl.log)."
  info "Installed."
}

build_helib() {
  step "HElib $HELIB_TAG in $HELIB"
  if helib_cmake_dir > /dev/null; then
    info "Already installed."
    return 0
  fi
  new_log helib
  local dir=$SRC/HElib
  if [ ! -d "$dir/.git" ]; then
    info "Cloning $HELIB_REPO"
    run_logged helib git clone --depth 1 --branch "$HELIB_TAG" "$HELIB_REPO" "$dir"
  fi
  local head
  head=$(git -C "$dir" rev-parse HEAD)
  if [ "$head" != "$HELIB_COMMIT" ]; then
    die "$dir is at commit $head and not at $HELIB_TAG ($HELIB_COMMIT). Remove $dir and run scripts/install.sh again."
  fi

  # A shared library with threads, built against the NTL above and the GMP of step 1. PEDANTIC_BUILD=OFF drops
  # -Werror, so that a warning that is new in a recent GCC does not stop the build. CMAKE_INSTALL_LIBDIR=lib puts
  # libhelib.so next to libntl.so, in the folder that scripts/benchmark.py adds to LD_LIBRARY_PATH.
  local args=(-DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$HELIB" -DCMAKE_INSTALL_LIBDIR=lib
    -DCMAKE_C_COMPILER="$CC" -DCMAKE_CXX_COMPILER="$CXX" -DPACKAGE_BUILD=OFF -DNTL_DIR="$HELIB" -DENABLE_THREADS=ON
    -DBUILD_SHARED=ON -DPEDANTIC_BUILD=OFF -DENABLE_TEST=OFF)
  if [ -n "$GMP_PREFIX" ]; then
    args+=(-DGMP_DIR="$GMP_PREFIX")
  fi
  info "Configuring, compiling and installing (log: $LOG_DIR/helib.log)"
  run_logged helib cmake -S "$dir" -B "$dir/build" "${args[@]}"
  run_logged helib cmake --build "$dir/build" -j "$JOBS"
  run_logged helib cmake --install "$dir/build"
  helib_cmake_dir > /dev/null || die "HElib is not where it should be after the install (log: $LOG_DIR/helib.log)."
  info "Installed."
}

# ----------------------------------------------------------------------------------------------------------------
# Steps 3 and 4: HEMat and HEMat_nonsquare
# ----------------------------------------------------------------------------------------------------------------

# Clones a repository at a pinned commit, unless the checkout is there.
# Arguments: the name of the log, the repository, the commit and the folder.
clone_pinned() {
  if [ ! -d "$4/.git" ]; then
    info "Cloning $2 (log: $LOG_DIR/$1.log)"
    run_logged "$1" git clone "$2" "$4"
    run_logged "$1" git -C "$4" checkout --quiet --detach "$3"
  fi
  [ "$(git -C "$4" rev-parse HEAD)" = "$3" ] || die "$4 is not at commit $3. Remove it and run scripts/install.sh again."
}

setup_hemat() {
  local dir=$DEPS/HEMat
  step "HEMat in $dir"
  new_log hemat
  clone_pinned hemat "$HEMAT_REPO" "$HEMAT_COMMIT" "$dir"

  # HEMat's CMakeLists.txt sets no build type, and CMake then compiles without optimization. Here it gets Release
  # (-O3 -DNDEBUG) and -march=native, like our programs. The program lands in build/bin and reads its files from
  # ../../input and ../../bases.
  info "Configuring and compiling (log: $LOG_DIR/hemat.log)"
  run_logged hemat cmake -S "$dir" -B "$dir/build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS=-march=native \
    -DCMAKE_CXX_COMPILER="$CXX" -Dhelib_DIR="$(helib_cmake_dir)"
  run_logged hemat cmake --build "$dir/build" -j "$JOBS"

  # A test run with the 16 x 16 matrices of the repository. HEMat asks for the range of the entries, where 0 means
  # absolute values up to 32768, then for the dimension and the number of threads.
  local out=$LOG_DIR/hemat_test.txt
  info "Test run on 16 x 16 matrices"
  if ! (cd "$dir/build/bin" && printf '0\n16\n1\n' |
    env OMP_NUM_THREADS=1 LD_LIBRARY_PATH="$(lib_path)" ./BGV_matrix_new) > "$out" 2>&1 ||
    ! grep -q 'MatMult:' "$out"; then
    tail -n 20 "$out" >&2
    die "The test run of HEMat failed. Its output is in $out."
  fi
  info "Multiplication in $(awk '/MatMult:/ {printf "%.1f", $6 * 1000; exit}' "$out") ms"
}

# HEMat_nonsquare is built in step 5, from its own two source files with src/zlw25_main.cpp as main().
setup_zlw25() {
  local dir=$DEPS/HEMat_nonsquare
  step "HEMat_nonsquare in $dir"
  new_log zlw25
  clone_pinned zlw25 "$ZLW25_REPO" "$ZLW25_COMMIT" "$dir"
  info "At commit ${ZLW25_COMMIT:0:7}."
}

# ----------------------------------------------------------------------------------------------------------------
# Step 5: the programs of this repository
# ----------------------------------------------------------------------------------------------------------------

build_benchmarks() {
  local build=$REPO/build
  step "Programs of this repository in $build"
  new_log build
  # A build folder configured from another copy of the repository cannot be reused, since CMake records the
  # folder of the sources.
  if [ -f "$build/CMakeCache.txt" ] && ! grep -qxF "CMAKE_HOME_DIRECTORY:INTERNAL=$REPO" "$build/CMakeCache.txt"; then
    rm -rf "$build"
  fi
  info "Configuring and compiling (log: $LOG_DIR/build.log)"
  run_logged build cmake -S "$REPO" -B "$build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER="$CXX" \
    -Dhelib_DIR="$(helib_cmake_dir)" -DZLW25_DIR="$DEPS/HEMat_nonsquare"
  run_logged build cmake --build "$build" -j "$JOBS"

  # One evaluation of the cubic block product for N = 16 and p = 65537, on the matrices of HEMat's repository.
  local out=$LOG_DIR/bench_nbmm_test.txt
  info "Test run of bench_nbmm: cubic block product, N = 16, p = 65537"
  if ! env OMP_NUM_THREADS=1 LD_LIBRARY_PATH="$(lib_path)" "$build/bench_nbmm" \
    cubic 16 65537 17 19 25 110 18 3 "$DEPS/HEMat/input" 1 > "$out" 2>&1 || ! grep -qx 'verified yes' "$out"; then
    tail -n 20 "$out" >&2
    die "The test run of bench_nbmm failed. Its output is in $out."
  fi
  info "Evaluation in $(awk '/^mean_fastest_ms/ {printf "%.1f", $2; exit}' "$out") ms, product verified"

  # Ten products of random 16 x 16 matrices with HEMat_nonsquare, which writes the decrypted products next to
  # the plaintext products. The program finds its data in ../../data, relative to the folder it runs in.
  local dir=$DEPS/HEMat_nonsquare
  out=$LOG_DIR/zlw25_test.txt
  info "Test run of zlw25_nonsquare on 16 x 16 matrices"
  mkdir -p "$dir/build/bin" "$dir/data/input"
  python3 -c '
import random, sys
for name in "AB":
    with open(sys.argv[1] + "/mat_16_16_16_" + name + ".txt", "w") as f:
        for t in range(10):
            f.write("\n".join(" ".join(str(random.randint(-30000, 30000)) for _ in range(16)) for _ in range(16)) + "\n\n")
' "$dir/data/input"
  if ! (cd "$dir/build/bin" && env OMP_NUM_THREADS=1 LD_LIBRARY_PATH="$(lib_path)" "$build/zlw25_nonsquare" 16 16 16) \
    > "$out" 2>&1 ||
    ! cmp -s <(grep -v '^#' "$dir/data/output/ptxt_mult/mat_16_16_16_ptxt_result.txt") \
      <(grep -v '^#' "$dir/data/output/ctxt_mult/mat_16_16_16_ctxt_result.txt"); then
    tail -n 20 "$out" >&2
    die "The test run of zlw25_nonsquare failed. Its output is in $out."
  fi
  info "Multiplication in $(awk '/HomMatMult:/ {printf "%.1f", $6 * 1000; exit}' "$out") ms, products verified"

  # One evaluation of the server-side packing with m = 2^14, which needs about 1 GB of memory. The run of the
  # paper uses m = 2^15 and needs about 3.5 GB.
  out=$LOG_DIR/bench_pow2_test.txt
  info "Test run of bench_pow2: 16 x 16 matrices with m = 2^14"
  if ! env OMP_NUM_THREADS=1 LD_LIBRARY_PATH="$(lib_path)" "$build/bench_pow2" 16384 65537 4 320 3 1 > "$out" 2>&1 ||
    ! grep -q '^verified yes' "$out"; then
    tail -n 20 "$out" >&2
    die "The test run of bench_pow2 failed. Its output is in $out."
  fi
  info "Evaluation in $(awk '/^mean_fastest_ms/ {printf "%.1f", $2; exit}' "$out") ms, product verified"
  [ -f "$build/libopcount.so" ] || die "The operation counter $build/libopcount.so was not built."
}

# ----------------------------------------------------------------------------------------------------------------
# Step 6: lattice estimator
# ----------------------------------------------------------------------------------------------------------------

setup_estimator() {
  step "Lattice estimator"
  if ! command -v sage > /dev/null 2>&1; then
    info "Sage is not installed, so the security table will have HElib's estimates only."
    return 0
  fi
  new_log estimator
  clone_pinned estimator "$ESTIMATOR_REPO" "$ESTIMATOR_COMMIT" "$DEPS/lattice-estimator"
  info "In $DEPS/lattice-estimator at commit ${ESTIMATOR_COMMIT:0:7}."
}

# ----------------------------------------------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------------------------------------------

check_prerequisites
build_ntl
build_helib
setup_hemat
setup_zlw25
build_benchmarks
setup_estimator

step "Done"
# The commands below need the settings that differ from the defaults.
settings=""
[ "$DEPS" = "$REPO/deps" ] || settings+="DEPS=$DEPS "
[ "$HELIB" = "$DEPS/helib" ] || settings+="HELIB=$HELIB "
prefix=${settings:+env $settings}
info "A quick check with three runs of every benchmark:"
info "  ${prefix}python3 scripts/benchmark.py --trials 3"
info "Everything in the paper:"
info "  ${prefix}bash scripts/run_all.sh"
