#!/usr/bin/env bash
#
# run_all.sh
#
# Runs every benchmark of the paper. It first runs scripts/install.sh, which builds what is missing and tests every
# program (quickly, when everything is built), then scripts/benchmark.py (Table 2, the operation counts, the
# comparison with HEMat_nonsquare and the security estimates) and bench_pow2 for Theorem 5, with the security
# estimates of its ring. The results go to results/<name>, where the name is the date and time unless NAME sets it.
# Of the machine, machine.txt records only the CPU, and the output holds no paths outside the repository. If
# install.sh fails nothing else runs, and a failed benchmark does not stop the next one.
#
# Usage:
#   bash scripts/run_all.sh
#   env NAME=p8600 bash scripts/run_all.sh          (results in results/p8600)
#   env TRIALS=3 SIZES=16 bash scripts/run_all.sh   (a short check: 3 runs, N = 16 only)
#   env HELIB=/path bash scripts/run_all.sh         (NTL and HElib installed in another prefix)
#
# For steady timings, run on AC power with the CPU governor set to performance and nothing else running.

set -uo pipefail

REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
DEPS=${DEPS:-$REPO/deps}
HELIB=${HELIB:-$DEPS/helib}
TRIALS=${TRIALS:-100}
SIZES=${SIZES:-16 32 64 128}
NAME=${NAME:-$(date +%Y%m%d-%H%M)}
export DEPS HELIB TRIALS
read -ra sizes <<< "$SIZES"

OUT=$REPO/results/$NAME
mkdir -p "$OUT" "$DEPS/logs"

# Prints a line with the time, on the screen and in the summary.
note() { printf '%s  %s\n' "$(date +%H:%M:%S)" "$*" | tee -a "$OUT/summary.txt"; }

# Prints the minutes since the time in seconds given as the argument.
minutes() { echo $((($(date +%s) - $1) / 60)); }

{
  echo "date: $(date +%Y-%m-%d)"
  grep -m 1 'model name' /proc/cpuinfo | sed 's/^model name[[:space:]]*:[[:space:]]*/cpu: /'
  echo "cores: $(nproc)"
  echo "repository: $(git -C "$REPO" describe --always --dirty 2> /dev/null || echo unknown)"
  echo "trials: $TRIALS"
} > "$OUT/machine.txt"

note "Results go to results/$NAME"

# The output of install.sh shows paths and tool versions of the machine, so it goes to the logs of the dependencies
# and not into the results.
note "Installation and test runs (scripts/install.sh)"
if ! bash "$REPO/scripts/install.sh" 2>&1 | tee "$DEPS/logs/install.txt"; then
  note "scripts/install.sh failed, see ${DEPS#"$REPO"/}/logs/install.txt. Nothing else was run."
  exit 1
fi

note "scripts/benchmark.py with $TRIALS runs of each benchmark"
start=$(date +%s)
if python3 "$REPO/scripts/benchmark.py" --trials "$TRIALS" --sizes "${sizes[@]}" --out "$OUT" 2>&1 |
  tee "$OUT/benchmark.txt"; then
  note "scripts/benchmark.py finished in $(minutes "$start") minutes"
else
  note "scripts/benchmark.py failed after $(minutes "$start") minutes, see benchmark.txt"
fi

# The server-side packing of Theorem 5 with m = 2^15 needs about 3.5 GB of memory.
avail_kb=$(awk '/^MemAvailable:/ {print $2}' /proc/meminfo)
if [ "${avail_kb:-0}" -lt 3700000 ]; then
  note "Skipping bench_pow2, which needs about 3.5 GB of free memory"
else
  note "bench_pow2 (Theorem 5) with $TRIALS runs"
  start=$(date +%s)
  if env OMP_NUM_THREADS=1 LD_LIBRARY_PATH="$HELIB/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" \
    "$REPO/build/bench_pow2" 32768 65537 4 320 3 "$TRIALS" 2>&1 | tee "$OUT/bench_pow2.txt"; then
    note "bench_pow2 finished in $(minutes "$start") minutes"
  else
    note "bench_pow2 failed after $(minutes "$start") minutes, see bench_pow2.txt"
  fi
  python3 "$REPO/scripts/security.py" 32768 65537 320 3 2>&1 | tee -a "$OUT/bench_pow2.txt"
fi

note "Done. The results are in results/$NAME"
