#!/bin/bash
# Build and run the self-test of the QR route (tests/qr_selftest.cpp): the fast routine for the triangular
# factor (src/qr_precond.hpp) and the solver's check of it (src/qr_check.hpp), and compare the hashes it
# prints with tests/qr_selftest.expected.
#
#   tests/qr_selftest.sh [--quick]         Apple clang on macOS, g++ on Linux (flags as in the Makefile)
#   CXX=g++-15 tests/qr_selftest.sh        another compiler; GCC gets -ffp-contract=off
#   tests/qr_selftest.sh --update          rewrite tests/qr_selftest.expected from this run (full run only):
#                                          needed after a change of src/qr_precond.hpp, whose factors then
#                                          have other last bits, or of the rule of src/qr_check.hpp
#
# Environment:
#   CXX, ARCH        compiler and CPU flag (default: the native CPU)
#   EXTRA            more compiler flags
#   OMP_NUM_THREADS  threads that really run; the routine is run on 1, 2, 3, 4 and all of them
#
# The binary and the hashes of the run go to build/tests/.  Exit status 0: every case passes and every
# hash is the expected one, i.e. this build computes, bit for bit, what the reference build computed.
set -e
dir=$(cd "$(dirname "$0")" && pwd)
root=$(dirname "$dir")
update=0
args=()
quick=0
for a in "$@"; do
  case "$a" in
    --update) update=1 ;;
    --quick) quick=1; args+=("$a") ;;
    *) echo "usage: $0 [--quick] [--update]" >&2; exit 2 ;;
  esac
done
if [ "$(uname -s)" = "Darwin" ]; then
  BREW=${BREW:-/opt/homebrew}
  CXX=${CXX:-clang++}
  if [[ "$(basename "$CXX")" == g++* ]]; then
    OMP="-fopenmp -ffp-contract=off -isysroot $(xcrun --show-sdk-path) -I$BREW/include"
    LIBS="-L$BREW/lib -lmpfr -lgmp"
  else
    OMP="-Xclang -fopenmp -I$BREW/opt/libomp/include -I$BREW/include"
    LIBS="-L$BREW/opt/libomp/lib -lomp -L$BREW/lib -lmpfr -lgmp"
  fi
else
  CXX=${CXX:-g++}
  OMP="-fopenmp -ffp-contract=off"
  LIBS="-lmpfr -lgmp"
fi
case "$(uname -m)" in
  arm64|aarch64) ARCH=${ARCH:--mcpu=native} ;;
  *) ARCH=${ARCH:--march=native} ;;
esac
mkdir -p "$root/build/tests"
tag=$(basename "$CXX")
out="$root/build/tests/qr_selftest_$tag"
hashes="$out.hashes"
expected="$dir/qr_selftest.expected"
# (the command as an array of words: the folder of the tree may have a blank in its path)
cmd=("$CXX" -std=c++17 -O3 $ARCH -Wall -Wno-unknown-pragmas $OMP $EXTRA -o "$out" "$dir/qr_selftest.cpp" $LIBS)
echo "${cmd[*]}"
"${cmd[@]}"
status=0
"$out" "${args[@]}" --hashes "$hashes" || status=$?

if [ $update = 1 ]; then
  if [ $quick = 1 ] || [ $status != 0 ]; then
    echo "--update needs a full run that passes: tests/qr_selftest.expected is left as it is" >&2
    exit 1
  fi
  cp "$hashes" "$expected"
  echo "hashes: $(wc -l < "$expected" | tr -d ' ') written to tests/qr_selftest.expected"
  exit 0
fi
if [ ! -f "$expected" ]; then
  echo "hashes: tests/qr_selftest.expected is missing (tests/qr_selftest.sh --update writes it)" >&2
  exit 1
fi
# a line is "<16 hex digits>  <name of the case>"; cases are matched by name
hstatus=0
awk -v quick=$quick '
  NR == FNR { want[substr($0, 19)] = $1; nwant++; next }
  {
    name = substr($0, 19)
    if (!(name in want)) { extra++; if (!quick) print "  not in the expected file: " name }
    else if (want[name] != $1) { bad++; print "  DIFFERENT: " name ": " $1 ", expected " want[name] }
    else same++
    seen[name] = 1
  }
  END {
    for (name in want) if (!(name in seen)) { missing++; if (!quick) print "  not run: " name }
    if (bad + 0 > 0) printf "hashes: %d of %d DIFFER from tests/qr_selftest.expected: this build does NOT compute the same bits\n", bad, same + bad
    else if (quick) printf "hashes: %d compared, all equal to tests/qr_selftest.expected (%d of this run and %d of the file have no partner: --quick)\n", same, extra, missing
    else if (extra + missing > 0) printf "hashes: %d equal, but the list of cases is not that of tests/qr_selftest.expected\n", same
    else printf "hashes: all %d equal to tests/qr_selftest.expected: this build computes the same bits\n", same
    exit (bad + 0 > 0 || (!quick && extra + missing > 0)) ? 1 : 0
  }' "$expected" "$hashes" || hstatus=$?
if [ $status != 0 ] || [ $hstatus != 0 ]; then exit 1; fi
exit 0
