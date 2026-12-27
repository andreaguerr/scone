#!/bin/bash
# Build and run the self-test of the conversion of decimal text (tests/decimal_selftest.cpp): src/decimal.hpp against
# mpfr_strtofr.  tests/decimal_selftest.sh [number of texts [seed]]; docs/DEVELOPING.md, "The tests".
set -e
dir=$(cd "$(dirname "$0")" && pwd)
root=$(dirname "$dir")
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
out="$root/build/tests/decimal_selftest_$(basename "$CXX")"
cmd=("$CXX" -std=c++17 -O3 $ARCH -Wall -Wno-unknown-pragmas $OMP $EXTRA -o "$out" "$dir/decimal_selftest.cpp" $LIBS)
echo "${cmd[*]}"
"${cmd[@]}"
exec "$out" "$@"
