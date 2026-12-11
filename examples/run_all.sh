#!/bin/sh
# Run the examples and compare each result with its known answer.
#
#   examples/run_all.sh [path/to/scone]
#
# The default solver is build/scone of the folder above this one.  Each example runs in
# its own folder with two threads (SCONE_EXAMPLE_THREADS sets another number) and
# writes its report to out/report.txt and its results to out/out.txt and out/y.txt.
# An example passes if the solver ends with exit status 0 (solved, and certified at
# high precision) and both the bound (dualObjective of out/out.txt) and the upper bound
# on the optimum (primalObjective) lie within TOL of the answer, relative to the larger
# of 1 and the size of the answer.
#
# The example of the paper, 00_paper, runs with the command line that the paper prints,
# "scone --cone example.cone --out result", unchanged: its threads are set by the variable
# OMP_NUM_THREADS of the environment instead.  It runs in the folder out/ of the example,
# into which example.cone is copied, so that what it writes stays in out/: the report in
# out/report.txt, what the solver writes on its standard error in out/stderr.txt, and the
# results in out/result/out.txt and out/result/y.txt.  It passes if the solver ends with
# exit status 0, the last line of the report is "verdict: optimal, certified", the two
# files of result/ are written, and the two bounds of result/out.txt enclose the answer
# with a relative gap, (upper bound - bound) / max(1, |upper bound| + |bound|), of at
# most GAP, the default of --gap (two such bounds lie within TOL of the answer as well).
#
# The two examples that are SDPB matrix files are then run once more with --outDir,
# which writes the output folder that SDPB writes for the file, into out/sdpb of the
# example.  Its out.txt is compared with sdpb_out.txt of the example, the out.txt that
# SDPB itself wrote for the same file: the same lines in the same order, the same words
# in terminateReason, and the two objectives equal to TOL_SDPB.  Both solvers were asked
# for a relative gap of 1e-12 between their two objectives, and each pair encloses the
# optimum, so the objectives of the one differ from those of the other by a few times
# 1e-12 at most: ten digits are asked.  The other three numbers of out.txt (dualityGap,
# primalError, dualError) say how each solver stopped and are not compared.
set -u
TOL=1e-9
GAP=1e-12
TOL_SDPB=1e-10
here=$(cd "$(dirname "$0")" && pwd)
scone=${1:-$here/../build/scone}
threads=${SCONE_EXAMPLE_THREADS:-2}
if [ ! -x "$scone" ]; then
  echo "run_all.sh: no solver at $scone (run 'make' in the top folder first, or give the path)" >&2
  exit 2
fi
case "$scone" in /*) ;; *) scone=$(cd "$(dirname "$scone")" && pwd)/$(basename "$scone") ;; esac

passed=0
total=0
# what an exit status other than 0 means: failure STATUS REPORT
failure() {
  if [ "$1" = 132 ]; then
    echo "FAILED (exit status 132, an illegal instruction: the solver was built for another processor; see docs/INSTALL.md, \"When a check fails\")"
  elif [ "$1" -gt 128 ]; then
    echo "FAILED (exit status $1: the solver was stopped by signal $(($1 - 128)))"
  else
    echo "FAILED (exit status $1; see $2)"
  fi
}
# the value of a line "KEY = VALUE;" of an out.txt: value_of KEY FILE
value_of() { sed -n "s/^$1 *= *\\(.*\\);\$/\\1/p" "$2" 2>/dev/null; }

# example NAME OPTION FILE ANSWER
example() {
  name=$1; option=$2; file=$3; answer=$4
  total=$((total + 1))
  dir=$here/$name
  mkdir -p "$dir/out"
  rm -f "$dir/out/out.txt" "$dir/out/y.txt"
  ( cd "$dir" && "$scone" "$option" "$file" --out out --threads "$threads" > out/report.txt 2>&1 )
  status=$?
  lower=$(value_of dualObjective "$dir/out/out.txt")
  upper=$(value_of primalObjective "$dir/out/out.txt")
  verdict=ok
  if [ "$status" != 0 ]; then
    verdict=$(failure "$status" "$name/out/report.txt")
  elif [ -z "$lower" ] || [ -z "$upper" ]; then
    verdict="FAILED (no result in $name/out/out.txt)"
  elif ! awk -v lo="$lower" -v up="$upper" -v x="$answer" -v tol="$TOL" 'BEGIN {
           s = x < 0 ? -x : x; if (s < 1) s = 1
           a = lo - x; if (a < 0) a = -a
           b = up - x; if (b < 0) b = -b
           exit !(a <= tol * s && b <= tol * s) }'; then
    verdict="FAILED (the result is not within $TOL of the answer)"
  fi
  [ "$verdict" = ok ] && passed=$((passed + 1))
  if [ -n "$lower" ] && [ -n "$upper" ]; then
    awk -v name="$name" -v x="$answer" -v lo="$lower" -v up="$upper" -v verdict="$verdict" 'BEGIN {
      printf "%-26s answer %.10e  bound %.10e  upper bound %.10e  %s\n", name, x, lo, up, verdict }'
  else
    awk -v name="$name" -v x="$answer" -v verdict="$verdict" 'BEGIN {
      printf "%-26s answer %.10e  no result  %s\n", name, x, verdict }'
  fi
}

# paper NAME ANSWER: the example of the paper, with the paper's command line (see above)
paper() {
  name=$1; answer=$2
  total=$((total + 1))
  dir=$here/$name
  work=$dir/out
  mkdir -p "$work"
  rm -rf "$work/result"
  rm -f "$work/report.txt" "$work/stderr.txt"
  cp "$dir/example.cone" "$work/example.cone"
  ( cd "$work" && OMP_NUM_THREADS=$threads "$scone" --cone example.cone --out result > report.txt 2> stderr.txt )
  status=$?
  lower=$(value_of dualObjective "$work/result/out.txt")
  upper=$(value_of primalObjective "$work/result/out.txt")
  verdict=ok
  if [ "$status" != 0 ]; then
    verdict=$(failure "$status" "$name/out/report.txt and $name/out/stderr.txt")
  elif [ "$(tail -n 1 "$work/report.txt")" != "verdict: optimal, certified" ]; then
    verdict="FAILED (the last line of $name/out/report.txt is not \"verdict: optimal, certified\")"
  elif [ ! -s "$work/result/out.txt" ] || [ ! -s "$work/result/y.txt" ]; then
    verdict="FAILED (result/out.txt or result/y.txt is missing in $name/out)"
  elif [ -z "$lower" ] || [ -z "$upper" ]; then
    verdict="FAILED (no result in $name/out/result/out.txt)"
  elif ! awk -v lo="$lower" -v up="$upper" -v x="$answer" -v gap="$GAP" 'BEGIN {
           lo += 0; up += 0; x += 0
           s = (lo < 0 ? -lo : lo) + (up < 0 ? -up : up); if (s < 1) s = 1
           exit !(lo <= x && x <= up && up - lo <= gap * s) }'; then
    verdict="FAILED (the two bounds do not enclose the answer with a relative gap of at most $GAP)"
  fi
  [ "$verdict" = ok ] && passed=$((passed + 1))
  if [ -n "$lower" ] && [ -n "$upper" ]; then
    awk -v name="$name" -v x="$answer" -v lo="$lower" -v up="$upper" -v verdict="$verdict" 'BEGIN {
      printf "%-26s answer %.10e  bound %.10e  upper bound %.10e  %s\n", name, x, lo, up, verdict }'
  else
    awk -v name="$name" -v x="$answer" -v verdict="$verdict" 'BEGIN {
      printf "%-26s answer %.10e  no result  %s\n", name, x, verdict }'
  fi
}

# the names of the first six lines of an out.txt: keys FILE
keys() { sed -n '1,6p' "$1" 2>/dev/null | sed 's/ *=.*//'; }
# sdpb_folder NAME FILE: the output folder in SDPB's layout, against SDPB's own out.txt
sdpb_folder() {
  name=$1; file=$2
  total=$((total + 1))
  dir=$here/$name
  mkdir -p "$dir/out"
  rm -rf "$dir/out/sdpb"
  ( cd "$dir" && "$scone" --pmp "$file" --outDir out/sdpb --threads "$threads" > out/report_sdpb.txt 2>&1 )
  status=$?
  mine=$dir/out/sdpb/out.txt
  theirs=$dir/sdpb_out.txt
  verdict=ok
  if [ "$status" != 0 ]; then
    verdict=$(failure "$status" "$name/out/report_sdpb.txt")
  elif [ ! -s "$mine" ] || [ ! -s "$dir/out/sdpb/y.txt" ] || [ ! -s "$dir/out/sdpb/c_minus_By/c_minus_By.json" ]; then
    verdict="FAILED (out.txt, y.txt or c_minus_By/c_minus_By.json is missing in $name/out/sdpb)"
  elif [ "$(grep -c '' "$mine")" != 7 ] || [ "$(keys "$mine")" != "$(keys "$theirs")" ] ||
       [ "$(sed -n '7p' "$mine" | sed 's/ *=.*//')" != "Solver runtime" ]; then
    verdict="FAILED (out.txt does not have the seven lines of SDPB's out.txt)"
  elif [ "$(sed -n '1p' "$mine")" != "$(sed -n '1p' "$theirs")" ]; then
    verdict="FAILED (terminateReason is not SDPB's: $(value_of terminateReason "$mine"))"
  elif ! awk -v p="$(value_of primalObjective "$mine")" -v q="$(value_of primalObjective "$theirs")" \
             -v d="$(value_of dualObjective "$mine")" -v e="$(value_of dualObjective "$theirs")" -v tol="$TOL_SDPB" 'BEGIN {
           s = q < 0 ? -q : q; if (s < 1) s = 1
           a = p - q; if (a < 0) a = -a
           b = d - e; if (b < 0) b = -b
           exit !(a <= tol * s && b <= tol * s) }'; then
    verdict="FAILED (an objective is not within $TOL_SDPB of SDPB's)"
  fi
  [ "$verdict" = ok ] && passed=$((passed + 1))
  if [ -s "$mine" ]; then
    awk -v name="$name" -v p="$(value_of primalObjective "$mine")" -v q="$(value_of primalObjective "$theirs")" \
        -v d="$(value_of dualObjective "$mine")" -v e="$(value_of dualObjective "$theirs")" -v verdict="$verdict" 'BEGIN {
      a = p - q; if (a < 0) a = -a
      b = d - e; if (b < 0) b = -b
      printf "%-26s out/sdpb/out.txt against SDPB: dualObjective differs by %.1e, primalObjective by %.1e  %s\n", name, b, a, verdict }'
  else
    printf '%-26s out/sdpb/out.txt against SDPB: no out.txt  %s\n' "$name" "$verdict"
  fi
}

paper   00_paper                                1.5
example 01_toy                    --cone problem.cone 2.6
example 02_toy_sdpb               --pmp  problem.json 2.6
example 03_two_particles_2d       --cone problem.cone 4.8391906773
example 04_two_particles_2d_sdpb  --pmp  problem.json 4.8391906773
example 05_cancelling_basis       --cone problem.cone 3.287949416633158067e35
example 06_write_your_own         --cone problem.cone 0.8
examples=$total
sdpb_folder 02_toy_sdpb               problem.json
sdpb_folder 04_two_particles_2d_sdpb  problem.json

echo "$passed of $total checks passed: $examples examples (tolerance $TOL) and $((total - examples)) output folders in SDPB's layout (tolerance $TOL_SDPB); $threads threads"
[ "$passed" = "$total" ]
