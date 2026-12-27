# scone -- conic interior-point solver for S-matrix bootstrap problems
# Needs: a C++17 compiler, OpenMP, GMP, MPFR.
#   macOS:  brew install libomp gmp mpfr        (Apple clang)
#   Linux:  g++ with the GMP and MPFR headers   (Debian/Ubuntu: libgmp-dev libmpfr-dev)

UNAME := $(shell uname -s)
ARCH  ?= $(if $(filter arm64 aarch64,$(shell uname -m)),-mcpu=native,-march=native)

ifeq ($(UNAME),Darwin)
  BREW    ?= /opt/homebrew
  CXX      = clang++
  OMP      = -Xclang -fopenmp -I$(BREW)/opt/libomp/include -I$(BREW)/include
  LDFLAGS  = -L$(BREW)/opt/libomp/lib -lomp -L$(BREW)/lib -lmpfr -lgmp
else
  CXX      = g++
  # GCC fuses a*b+c across statements by default.  The double-double kernels are
  # written for the sums and products as they stand: switch that off (the explicit
  # std::fma calls are not affected).  -march=native must provide FMA.
  OMP      = -fopenmp -ffp-contract=off
  LDFLAGS  = -lmpfr -lgmp
endif

CXXFLAGS = -std=c++17 -O3 $(ARCH) -Wall -Wno-unknown-pragmas $(OMP)

# The version of the program is written in one place, the first line of the file VERSION (as in
# 0.1.0), and handed to the compiler from there: "scone --version" and the first line of every
# report name it.  Without that file the program calls itself "unreleased".
VERSION := $(shell head -n 1 VERSION 2>/dev/null | tr -cd '0-9A-Za-z.+-')
VERSION_FLAG = $(if $(VERSION),-DSCONE_VERSION='"$(VERSION)"')

HDR = src/decimal.hpp src/mp.hpp src/dd.hpp src/real.hpp src/smallmat.hpp src/syrk_tiles.hpp src/modmat.hpp src/ortho_modular.hpp src/pmp.hpp src/cone.hpp src/ipm.hpp src/sdpb_out.hpp
HDR += src/qr_precond.hpp src/qr_check.hpp src/path_file.hpp src/groups.hpp src/chol_tiles.hpp src/doubles.hpp

# (The compiler and the processor flag of the build are written to build/built_with, for "make check".)
build/scone: src/main.cpp $(HDR) $(wildcard VERSION)
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $(VERSION_FLAG) -o $@ src/main.cpp $(LDFLAGS)
	@printf 'BUILT_CXX="%s"\nBUILT_ARCH="%s"\n' '$(CXX)' '$(ARCH)' > build/built_with

# The tests to run after a build on a new machine or with a new compiler: the small problems with
# known answers (tests/run.py), and the product of the Schur complement on its own, every entry
# against exact sums and one hash per test matrix (tests/syrk_selftest.sh, built with the compiler
# and the CPU flag of this Makefile).  Both are run; the target fails if either fails.  The first
# cannot tell a product that has lost half of its digits from a correct one: the solver makes up
# for it.  The second can.
# A third part follows: the self-test of the QR route (tests/qr_selftest.sh), which does for the fast
# routine of the triangular factor, and for the check that the solver puts behind it, what the second
# does for the product: every entry of the factor against a factor computed at 640 bits, one hash per
# test matrix, and no wrong factor past the check.
# The fourth part is the self-test of the conversion of decimal text (tests/decimal_selftest.sh): src/decimal.hpp against
# mpfr_strtofr on 200000 texts.  The fifth (tests/factor_selftest.sh) does for the Cholesky factors in double-double and in
# machine numbers what the second does for the product.  The target fails if any of the five fails.
# The self-tests are built with the compiler and the processor flag with which build/scone was
# built (build/built_with), also when "make check" is given neither: a plain "make check" after
# "make ARCH=..." or "make CXX=..." tests that build, and not another one.
# (python3 -u: every line of the tests is written when it is known, also when the output goes to a file.)
check: build/scone
	@status=0; \
	python3 -u tests/run.py || status=1; \
	BUILT_CXX="$(CXX)"; BUILT_ARCH="$(ARCH)"; [ -f build/built_with ] && . ./build/built_with; \
	CXX="$$BUILT_CXX" ARCH="$$BUILT_ARCH" tests/syrk_selftest.sh || status=1; \
	CXX="$$BUILT_CXX" ARCH="$$BUILT_ARCH" tests/qr_selftest.sh || status=1; \
	CXX="$$BUILT_CXX" ARCH="$$BUILT_ARCH" tests/decimal_selftest.sh || status=1; \
	CXX="$$BUILT_CXX" ARCH="$$BUILT_ARCH" tests/factor_selftest.sh || status=1; \
	exit $$status

clean:
	rm -f build/scone build/built_with

.PHONY: check clean
