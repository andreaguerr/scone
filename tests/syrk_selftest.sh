#!/bin/bash
# Build and run the self-test of the double-double product S = A^T A of src/syrk_tiles.hpp (tests/syrk_selftest.cpp)
# and compare the hashes it prints with tests/syrk_selftest.expected.  tests/syrk_selftest.sh [--quick] [--update];
# docs/DEVELOPING.md, "The tests".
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
out="$root/build/tests/syrk_selftest_$tag"
hashes="$out.hashes"
expected="$dir/syrk_selftest.expected"
# (an array of words: the path of the tree may hold a blank.)  SYRK_PAR_MIN is PARMIN, 0 by default, so that tiny
# products run on several threads too; the solver's value, 1000000, runs them on one.
cmd=("$CXX" -std=c++17 -O3 $ARCH -Wall -Wno-unknown-pragmas $OMP -DSYRK_PAR_MIN=${PARMIN:-0} $EXTRA -o "$out" "$dir/syrk_selftest.cpp" $LIBS)
echo "${cmd[*]}"
"${cmd[@]}"
status=0
"$out" "${args[@]}" --hashes "$hashes" || status=$?

if [ $update = 1 ]; then
  if [ $quick = 1 ] || [ $status != 0 ]; then
    echo "--update needs a full run that passes: tests/syrk_selftest.expected is left as it is" >&2
    exit 1
  fi
  cp "$hashes" "$expected"
  echo "hashes: $(wc -l < "$expected" | tr -d ' ') written to tests/syrk_selftest.expected"
  exit 0
fi
if [ ! -f "$expected" ]; then
  echo "hashes: tests/syrk_selftest.expected is missing (tests/syrk_selftest.sh --update writes it)" >&2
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
    if (bad + 0 > 0) printf "hashes: %d of %d DIFFER from tests/syrk_selftest.expected: this build does NOT compute the same bits\n", bad, same + bad
    else if (quick) printf "hashes: %d compared, all equal to tests/syrk_selftest.expected (%d of this run and %d of the file have no partner: --quick)\n", same, extra, missing
    else if (extra + missing > 0) printf "hashes: %d equal, but the list of cases is not that of tests/syrk_selftest.expected\n", same
    else printf "hashes: all %d equal to tests/syrk_selftest.expected: this build computes the same bits\n", same
    exit (bad + 0 > 0 || (!quick && extra + missing > 0)) ? 1 : 0
  }' "$expected" "$hashes" || hstatus=$?
if [ $status != 0 ] || [ $hstatus != 0 ]; then exit 1; fi
exit 0
