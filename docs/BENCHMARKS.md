# Benchmarks: the timings of the paper, run by run

**This page was written for version 0.2.0, and "this release" on it means version 0.2.0.**
Nothing on it was measured with a later version. From version 0.3.0 on, each constraint row has by
default a weight of its own in the change of variables (`docs/HOW_IT_WORKS.md`, section 2), and
from version 1.0 on the path begins without a centring (the same page, section 3): the iterations
and times of these problems are others. To repeat a run of this page, add to its command line
`--row-weights off` with version 0.3.0, and `--direct off --row-weights off` from version 1.0 on.

This page holds the measurements behind Table 1 of the paper (arXiv:2612.18881), which compares
scone with SDPB on 24 problems in five families. It is written for a reader who wants
to check that the comparison is fair, or to repeat a timing. It gives the machine and the two
programs, the settings of SDPB for each problem and what was not searched, every run of both
solvers behind every printed time, the parts of each run of scone and its fastest options found
for each problem, how the input files were written and their checksums, and the commands that
repeat one row of each family.

**The version that was measured.** Table 1 of the paper was measured with scone 0.1.0 and SDPB
3.0.0-90-g72ad4d8b, and so was every time of sections 1 to 5 but the runs of 0.1.1 at the end
of section 5. This page was written for scone
0.2.0, whose solver is that of version 0.1.1 and which reads the cone file in format 3
(`docs/FORMAT.md`). No time on this page was measured with 0.2.0, and Table 1 has not
been timed again with 0.1.1. Which numbers of Table 1 differ with this release (section 6):

- **the 22 rows read from cone files**: on these problems this release computes what 0.1.0
  computed, the same y as 0.1.1, which wrote the same y as 0.1.0 on the cone files that were
  checked; their times were not measured again;
- **the two ten-dimensional rows**, which read SDPB's matrix files: with its default options this
  release reads them as 0.1.1 does, by another route than 0.1.0; on these files a build of 0.1.1
  took 24.6667 s and 62.1672 s against the 19.0 s and 49.0 s of Table 1: ratios to SDPB of 13 and
  10 against 17 and 13. With `--metric unitarity` it repeats the run of 0.1.0: the
  same y and the same iterations.

Contents: how this page was made and how to check it; 1. the machine and the two programs;
2. the settings of SDPB, problem by problem; 3. the runs, problem by problem; 4. the input files;
5. how to repeat one row; 6. versions 0.1.0, 0.1.1 and 0.2.0; what the records do not hold.

## How this page was made, and how to check it

The tables of this page and the files of `docs/benchmarks/` were written by a script: read
from the logs and results files of the runs, from the records of the input files and from the
paper, or computed from them. No measured or recorded number in them was typed by hand, except in
the parts added for this release (below), in the row of the table of Section 4.1 on SDPB's fastest
setting, and in the statements about versions (the introduction, sections 5 and 6). The scripts fix
only the form in which numbers are shown, three choices of presentation (the figures to which
SDPB's objectives are cut, the two thresholds of the count of slow scone runs, and the distance
from a rounding boundary that marks a rounding edge), the number of runs of a scone row, which
they check against the runs, and the rows of Table 1 (their labels and the bits asked of SDPB),
which they check against the paper, and the runs that form each row, which they select by label,
study, node type and job, as the rules below state. A scan of the scripts' own text, made with
every build of this page, lists every number written in their text strings and in the settings
at the top of the script that reads the logs, with its reason. The identifiers of the cited works
come from the bibliography of the paper. The scripts and the logs are not part of this package:
they name the machines on which the runs were made. The files of `docs/benchmarks/` hold every run,
and the rules of this section turn them into Table 1, so every row can be checked without them.

**The parts added for this release.** A draft of the paper carried these measurements in an
appendix, "Benchmark details". What that appendix had and this page did not was
added for this release, each part marked "(added for this release)" where it begins: the options of
SDPB family by family and the two faster choices for the ten-dimensional files (section 2); the
medians of the parts of each row, the exact objective of the dual bound, the table of the pions and
the best settings of scone (section 3); and how the files of each family were written (section 4).
The medians of the parts and the table of the pions were computed by a script from the files of
`docs/benchmarks/`, and agree with the printed cells of that appendix, 217 of 217. The best
settings, the exact objective and the facts about the families come from the results files of the
timing jobs and the records of the input files, which `docs/benchmarks/` does not hold; the runs are
given in their tables, and every number printed in that appendix agrees with them.

| file | what it holds |
|---|---|
| `docs/benchmarks/table1.tsv` | the 24 rows of Table 1, recomputed from the runs, with the values before rounding |
| `docs/benchmarks/runs_scone.tsv` | the 72 runs of scone behind Table 1, with the parts of each run, and 76 other runs of version 0.1.0 at the same settings in the same timing jobs (calibration runs and repeats), which enter no printed time |
| `docs/benchmarks/runs_sdpb.tsv` | the 113 runs of SDPB at the settings of Table 1, and on the pion files as written |
| `docs/benchmarks/inputs.tsv` | every file that was timed, with its size and its recorded SHA-256 |
| `docs/benchmarks/runs_0.1.1.tsv` | 217 runs on the problems of Table 1: 135 of version 0.1.1 and 82 of 0.1.0 beside it in the same jobs |

The lines at the top of each file that begin with `#` say what its columns hold. Jobs and nodes
are given by labels, the same in every file, so that a reader can see which runs shared a job or
a node.

**The check.** Table 1 below was recomputed from the runs by the rules that follow it and
compared with Table 1 of the paper, cell by cell. Cells compared: 144 (24
rows, six columns); cells that differ: 0. The script that wrote this page also recomputed the
24 rows from the files of `docs/benchmarks/` alone, with the same result.

The rows are named by family and size, in the order of Table 1 of the paper: single scalar (the
single-scalar problems), dual bound, pions (the pion problems) and two particles (the two-particle
problems). The fifth family is two matrix files from unpublished work in
ten dimensions (to appear); this page calls them the smaller and the larger ten-dimensional file.

### Table 1, recomputed from the runs

| row | unknowns | constraints | SDPB: bits | SDPB: conversion + median solve, s (solves) | SDPB: time (s) | scone: the three runs (s) | scone: time (s) | ratio (before rounding) |
|---|---|---|---|---|---|---|---|---|
| single scalar N=8 | 131 | 5571 | 320 | 1.6 + 49.6 (3) | 51.2 | 2.170040, 2.181775, 2.197130 | 2.18 | 23 (23.4671) |
| single scalar N=10 | 205 | 4957 | 384 | 1.7 + 70.3 (3) | 72.0 | 3.099371, 3.053530, 3.059658 | 3.06 | 24 (23.5320) |
| single scalar N=12 | 295 | 5855 | 600 (run as 640) | 2.0 + 130.65 (6) | 132.7 | 5.007152, 5.048298, 5.080218 | 5.05 | 26 (26.2762) |
| single scalar N=14 | 401 | 6521 | 600 (run as 640) | 2.5 + 205.0 (5) | 207.5 | 8.319784, 8.370913, 8.366459 | 8.37 | 25 (24.8014) |
| single scalar N=16 | 523 | 7254 | 600 (run as 640) | 3.0 + 303.6 (3) | 306.6 | 12.593809, 14.119964, 12.571450 | 12.6 | 24 (24.3453) |
| single scalar N=18 | 661 | 7889 | 600 (run as 640) | 3.6 + 428.6 (3) | 432.2 | 20.996545, 18.916325, 19.048871 | 19.0 | 23 (22.6890) |
| single scalar N=20 | 815 | 8659 | 600 (run as 640) | 4.6 + 616.7 (3) | 621.3 | 26.547312, 26.295389, 26.505416 | 26.5 | 23 (23.4405) |
| dual bound (0,0) | 61 | 9637 | 128 | 1.6 + 29.8 (3) | 31.4 | 1.344990, 1.330253, 1.452315 | 1.34 | 23 (23.3459) |
| dual bound (0,1) | 65 | 9637 | 128 | 1.6 + 29.9 (3) | 31.5 | 1.393568, 1.419720, 1.429249 | 1.42 | 22 (22.1875) |
| dual bound (2,1) | 124 | 10638 | 128 | 1.6 + 55.2 (3) | 56.8 | 2.859907, 2.884261, 2.868839 | 2.87 | 20 (19.7990) |
| dual bound (6,3) | 240 | 12640 | 192 | 1.9 + 106.6 (3) | 108.5 | 16.353007, 17.357994, 16.387026 | 16.4 | 6.6 (6.6211) |
| pions N=12 | 129 | 21000 | 192 | 3.1 + 188.7 (4) | 191.8 | 15.789735, 15.815185, 15.862268 | 15.8 | 12 (12.1276) |
| pions N=14 | 171 | 21000 | 192 | 3.6 + 223.4 (3) | 227.0 | 18.936423, 18.796261, 18.686163 | 18.8 | 12 (12.0769) |
| pions N=16 | 219 | 21000 | 192 | 4.1 + 269.3 (3) | 273.4 | 22.380879, 22.583113, 22.394228 | 22.4 | 12 (12.2085) |
| pions N=18 | 273 | 21000 | 192 | 4.8 + 326.0 (3) | 330.8 | 29.693244, 30.030410, 29.875614 | 29.9 | 11 (11.0726) |
| pions N=20 | 333 | 21000 | 192 | 5.4 + 387.9 (3) | 393.3 | 36.466128, 35.784575, 35.595616 | 35.8 | 11 (10.9908) |
| pions N=22 | 399 | 21000 | 192 | 6.0 + 458.3 (3) | 464.3 | 42.709604, 42.308923, 42.343273 | 42.3 | 11 (10.9651) |
| pions N=23 | 434 | 21000 | 192 | 6.4 + 500.4 (3) | 506.8 | 48.120122, 51.264356, 47.873056 | 48.1 | 11 (10.5320) |
| two particles M=32 | 158 | 1446 | 192 | 1.3 + 33.0 (3) | 34.3 | 2.372129, 2.560992, 2.378655 | 2.38 | 14 (14.4199) |
| two particles M=64 | 318 | 2459 | 192 | 1.75 + 81.75 (6) | 83.5 | 7.963830, 7.910518, 7.907913 | 7.91 | 11 (10.5556) |
| two particles M=128 | 638 | 4114 | 192 | 3.1 + 239.1 (3) | 242.2 | 36.859403, 36.889301, 37.104072 | 36.9 | 6.6 (6.5656) |
| two particles M=256 | 1278 | 7050 | 192 | 7.0 + 775.5 (3) | 782.5 | 174.167028, 175.446892, 173.429950 | 174.2 | 4.5 (4.4928) |
| ten-dimensional smaller file | 113 | 9828 | 640 | 26.7 + 298.3 (1) | 325.0 | 18.964421, 18.775703, 19.508112 | 19.0 | 17 (17.1374) |
| ten-dimensional larger file | 277 | 9828 | 640 | 63.6 + 563.8 (3) | 627.4 | 49.361625, 49.022774, 48.956779 | 49.0 | 13 (12.7981) |

- **unknowns, constraints**: as scone reports them for the file that it reads (its lines
  `variables` and `blocks`).
- **bits**: SDPB's `--precision`. SDPB computes with a multiple of 64 bits; where
  that differs from the bits asked, the bits run are given in brackets.
- **SDPB**: its conversion plus the median of its solves, with the number of solves in brackets;
  then that sum as printed.
- **scone**: its three runs, and their median as printed.
- **ratio**: as printed, and in brackets the unrounded SDPB total over the unrounded scone median
  (single scalar N=12: 26.2762; with the printed 132.7 s, 26.2861).

### The rules that make a printed time

- **scone.** A row is the three runs of one label in one job, on the node type of Table 1, with
  the options of Table 1. The labels were chosen before the runs. Other runs of the same files
  are in the records, such as the calibration runs at the start of every job and repeats under
  other labels; no printed time uses them. The time of a row is the median of its three wall
  times, printed with 2 decimals below 10 s and 1 decimal from 10 s on, half up.
- **SDPB.** The time of a row is a conversion plus the median of the solves at the quoted
  setting. Which runs enter differs by row; each row of the settings table of section 2 names its
  rule, and the runs of section 3 say which runs enter each median and why the others do not:
  - **all counted solves**: the median of the conversions of the jobs that contribute, plus the median of all counted solves at this setting (an even number takes the mean of the middle two).
  - **clean solves pooled**: the median of the conversions of the jobs that contribute, plus the median of the clean solves (see the words below).
  - **first job (conversion from the single file)**: the job that converts from the single file, its conversion plus the median of its counted solves; the second job converted from 64 parts and is not used.
  - **one job**: the one job at the quoted setting on the EPYC node, its conversion plus the median of its solves; the later repeats at the same setting are listed, not used.
  - **one solve**: the conversion of the job of the smaller ten-dimensional file plus its first solve at the quoted setting; its repeat in the same job and three repeats of the second search are listed, not used.
  - **counted** (the second search): the solve works (exit status 0, SDPB's verdict of an optimum, and both objectives within the gap asked, 1e-12, of the reference: the first search's solve of the same problem at 600 or 640 bits, or for the ten-dimensional files the first solve of the same job), it ran under the protocol (the folders that SDPB names in the node's memory, one MPI process per physical core on one node, the version, the initial scales of its setting), it passed the pace test, and it lies outside a daily maintenance window of the nodes.
  - **clean** (the pion inputs): the solve ended optimal with both objectives within 1e-15 of the optimum stored from the runs of the original work, it ran under the protocol, it passed the pace test, and it lies outside a daily maintenance window of the nodes.
  - **the pace test**: in SDPB's own table of iterations, no 20 consecutive iterations took more than 1.15 times the median time of 20 consecutive iterations of the same solve and at least 4 s more.
- **The ratio.** The printed SDPB time over the scone median before rounding, printed with 1 decimal below 9.95 and 0 decimals from 9.95 on, half up.
  With the SDPB time before rounding the printed ratio is the same in every row.

**Notes on the labels of Table 1.** These are not differences.

- **600 bits.** The paper prints `600` for the single scalar N=12 to 20: that is `--precision 600`, which SDPB runs with 640 bits (its own log: `precision(actual) = 600(640)`). The report prints the bits asked, with the bits run beside them.
- **Unknowns of the pions.** The paper prints the unknowns of the file scone reads (129 to 434); scone eliminates the 16 equalities (113 to 418, column unknowns_solver), and SDPB's best input has 113 to 418 unknowns.
- **Constraints of the dual bound.** The paper prints scone's count; SDPB's file has two more blocks (beta >= 0 and -beta >= 0, which the cone file states as one equality).
- **Numerator of the ratio.** The paper divides the printed SDPB time by the unrounded scone median. With the unrounded SDPB total the printed ratio is the same in all 24 rows.

**Rounding edges.** Cells whose unrounded value lies within a tenth of the last printed unit of a rounding boundary (half up): a rerun, or another rounding rule, could print the neighbouring value.

| row | column | unrounded | printed | boundary | distance, in units of the last printed digit |
|---|---|---|---|---|---|
| single scalar N=8 | ratio | 23.467131 | 23 | 23.5 | 0.033 |
| single scalar N=10 | ratio | 23.532042 | 24 | 23.5 | 0.032 |
| single scalar N=12 | SDPB time | 132.65 | 132.7 | 132.65 | 0.000 |
| single scalar N=18 | scone time | 19.048871 | 19.0 | 19.05 | 0.011 |
| single scalar N=20 | ratio | 23.440492 | 23 | 23.5 | 0.060 |
| dual bound (0,0) | scone time | 1.34499 | 1.34 | 1.345 | 0.001 |
| pions N=22 | scone time | 42.343273 | 42.3 | 42.35 | 0.067 |
| pions N=23 | ratio | 10.531977 | 11 | 10.5 | 0.032 |
| two particles M=32 | ratio | 14.419914 | 14 | 14.5 | 0.080 |
| two particles M=64 | ratio | 10.555567 | 11 | 10.5 | 0.056 |

### What Section 4.1 of the paper says, and what the records show

The paper is quoted in words close to its own; the last column says how far the records bear each sentence out.

| the paper says | what the records show | where | status |
|---|---|---|---|
| both solvers receive the same constraints | The same file for the ten-dimensional rows. For the single-scalar and the two-particle problems, the cone file and SDPB's matrix file were written from the same numbers; for the dual bound the cone file was derived from the matrix file number by number. For the pions SDPB's time is on its best input D, a rewritten file that was checked equivalent to A, the file as written, in exact arithmetic; scone reads the cone file written from the same numbers as A. | sections 2 and 4 | described, not yet checkable: no input file can be obtained or regenerated from this page (section 4) |
| they run on nodes of one type; the two solvers run in separate jobs, and each job reserves a whole node | A whole node for each job, all of one type. scone ran in 4 jobs on 2 nodes, SDPB in 16 jobs on 8 nodes; one node ran both, in separate jobs. | section 1 | as the paper says |
| with two AMD EPYC 7543 processors and 64 cores | So in every job behind Table 1: the processor in every job log, 64 physical cores, one thread per core. | section 1 | as the paper says |
| asked for the same accuracy | The same relative duality gap in every row. SDPB is also held, in every row, to its error thresholds, which are absolute: 1e-30 (SDPB's default) for the single-scalar problems, the pion problems and the two-particle problems; 1e-13 for the dual bound; 1e-130 for the ten-dimensional files. scone has no such thresholds (`docs/SDPB.md`). | section 2 | in part: the same gap; SDPB has its error thresholds besides |
| each timed from the start of its command to its exit, reading and writing included | scone: one command. SDPB: two commands, the conversion and the solve, each timed whole. Not timed, for both: copying the input into the node's memory. For SDPB also: cutting the matrix file into 64 parts before the conversion, in every row but the ten-dimensional ones. | section 1 | as the paper says; what is not timed is listed |
| SDPB at its fastest setting: its precision, its starting point and, for the pions, its input are the best that were found; for the ten-dimensional files two choices that would make SDPB somewhat faster are left out, the cut of the input before its conversion and SDPB's default error thresholds; with either one the ratios of Table 1 would be 16 and 11 to 12, not 17 and 13 (footnote) | The precisions and initial scales that were tried, with the agreement that each study tested, and what was not searched, are in section 2. The two faster choices are in the records (section 2, "Two faster choices for the ten-dimensional files"). Cut into 64 parts, the two files convert in about 4 and 8 s instead of 26.7 and 63.6 s, and the two ratios would be 16 and 11 to 12. With SDPB's default error thresholds SDPB ends on the smaller file at a point that violates constraints of the file; on the larger file, with the starting point used for the smaller file, one solve took 511.9 s against a median of 563.8 s at the setting of Table 1, and the ratio of the larger file would be 12. Binding one MPI process to each core, which the paper does not name and Table 1 does not use, shortened the solves of a few runs by 0.8 to 3.5 per cent. | sections 2 and 3 | in part: the cut gives 16 and 11 to 12, as the footnote says; with SDPB's default error thresholds only the larger file has a time, ratio 12, since on the smaller one SDPB's answer violates constraints (and is slower); the binding of the processes was not tried for Table 1 |
| scone with its default options, except the gap | So in all 72 runs: no option but `--gap`, for the dual bound and the pions, and `--threads 64`, which on these nodes is its default (`docs/OPTIONS.md`). | section 3 | as the paper says |
| the runs are repeated: a time of scone is the median of three runs; a time of SDPB is its conversion plus the median of three to six solves (one solve for the smaller ten-dimensional file) | scone: the median of three runs. SDPB: one conversion per job plus the median of 3 to 6 solves; for the ten-dimensional smaller file, one solve. Where the solves of a row come from two jobs (single scalar N=12, single scalar N=14, pions N=12, two particles M=64), the conversion is the median of the conversions of the two jobs. | section 3 | as the paper says; where the solves come from two jobs, the conversion is the median of two |
| the version of SDPB | 3.0.0-90-g72ad4d8b, in SDPB's own log of every run. The image that ran it was recorded by the first 16 hex digits of its checksum, in 15 of the 16 jobs. | section 1 | as the paper says; the image only in part |
| (caption of Table 1) SDPB at the precision asked, in bits | The bits asked with `--precision`. In 5 rows SDPB computed with 640 bits where 600 were asked; Table 1 above gives both. | section 2 | as the paper says; the caption does not give the bits that SDPB computed with |

The paper gives no figure for the accuracy of a ratio; section 3 shows what these records hold on it.

## 1. The machine and the two programs

Every job behind Table 1 asked for a whole node: two AMD EPYC 7543 processors with one thread
per core. The two solvers ran in separate jobs, on several nodes of this one type (table
below).

**scone.** Each job built its own program on its node, from the sources of version 0.1.0 with
their Makefile, after checking the md5 of the sources. It ran one run at a time, with
`--threads 64`, one thread per physical core, under `numactl --interleave=all` and with
`OMP_PLACES=cores OMP_PROC_BIND=spread`. The input was copied into the node's memory (a RAM
disk) before its runs, and each run wrote its output there.

**What is timed for scone.** One command, from just before `timeout numactl /usr/bin/time scone`
starts to just after it returns: the start of the process, reading the input, the change of
variables, the iterations and the certificate, the final check of y against the input file,
writing the output, and the exit. Not timed: building the program, copying the input into
memory, and copying the results away after the run.

**SDPB** (arXiv:1502.02033, arXiv:1909.09745, arXiv:2411.15300). SDPB ran from a container
image, with `apptainer exec` and `mpirun -n 64` inside it: one MPI process per physical core, on
one node, as SDPB's own log says for every run. The image was recorded as built on 5 November 2024
from SDPB's public Docker image of its master branch; no log of that step is in the records, so
the evidence of the version is SDPB's own log line, the same in every run. That string has the form that `git describe` prints: 90 commits after the
tag 3.0.0, at the commit 72ad4d8b of SDPB's repository. Of the image itself, the first
16 hex digits of its SHA-256 were recorded by 15 of the 16 jobs, the
same in all of them; the job of the ten-dimensional smaller file recorded none. The image was copied into the node's memory before the runs,
except in the job of the smaller ten-dimensional file, which ran it from the shared file system.

**What is timed for SDPB.** Two commands, each timed whole, the start of the container
included: the conversion of the matrix file by `pmp2sdp`, and the solve by `sdpb`. Every solve
started from scratch: the jobs deleted the checkpoint and output folders before each solve, and
every solve made SDPB's own timing pass, as a first run does (section 3, column "before / timing
pass"). Not
timed: copying the matrix file and the image to the node, and, in every row but the
ten-dimensional ones, cutting the matrix file into 64 parts beforehand, which lets
`pmp2sdp` work in parallel; in the runs of Table 1 the cut took 1.0 to 125.2 s (section 3,
column "conversion"). The ten-dimensional rows convert from the single file. SDPB read and
wrote in the node's memory in 78 of the 79 runs in a
median; the job of the smaller ten-dimensional file kept SDPB's output folder on the shared file
system.

**The job scripts.** The lines below are those of the job scripts that time each command. Each
script is named with the checksum that was recorded for the script that ran: by its jobs (the
second search and the pions), when its jobs were submitted (scone), or, where the jobs recorded
none, by the record of the search or of the upload of the scripts; the heading of each script
says which.

### The node and the two programs (Table 1)

|  | scone (Table 1) | SDPB (Table 1) |
|---|---|---|
| processor (as the job logs print it) | AMD EPYC 7543 32-Core Processor | AMD EPYC 7543 32-Core Processor |
| sockets x cores, threads per core | 2 x 32 cores, 1 per core (8 NUMA nodes) | 2 x 32 cores, 1 thread(s) per core |
| memory of the node | 251 GB total, 244 GB available | 251 GB total |
| jobs behind the 24 printed times | 4, each the whole node | 16 |
| distinct nodes | 2 (node B, node G) | 8 (node A, node B, node C, node D, node E, node F, node H, node I) |
| nodes that ran both solvers (in separate jobs) | node B |  |
| parallelism | 64 (the physical cores) | 64 processes, 1 node(s) (SDPB's own log, every run in a median) |
| program | scone 0.1.0: sources md5 f377dd8058eec501fd77bec0b37a536d, binary md5 and size: md5 3799c54bc09f611138529e919a0f380a, 2460496 bytes; it calls itself: scone 0.1.0 | SDPB version string in its own log: 3.0.0-90-g72ad4d8b; in the form that `git describe` prints: 90 commits after the tag 3.0.0, at the commit whose abbreviated hash is 72ad4d8b |
| build / image | g++ (Ubuntu 11.4.0-1ubuntu1~22.04.3) 11.4.0; make: exit status 0, 0 warnings; `g++ -std=c++17 -O3 -march=native -Wall -Wno-unknown-pragmas -fopenmp -ffp-contract=off -DSCONE_VERSION='"0.1.0"' -o build/scone src/main.cpp -lmpfr -lgmp` | container image: sha256, first 16 hex digits (all that was recorded): 6d10ec1c0474fbe1, recorded by 15 of the 16 jobs (the job of the ten-dimensional smaller file: none); size 315764736 bytes, recorded by the job of the dual bound |
| runs per printed time | 3 (one job, one label; chosen before the runs) | 3 to 6 solves (ten-dimensional smaller file: 1 solve); one conversion per job, and the median of the conversions where the solves come from two jobs (single scalar N=12, single scalar N=14, pions N=12, two particles M=64) |
| SDPB's output folder in the node's memory |  | 78 of 79 runs in a median (the others: on the shared file system) |

### What the clock covers: the lines of the job scripts

scone (`fzv_bench_job.sh`, md5 603cf2bc0b6e83543ebccea169b22424, as recorded when its 4 jobs were submitted):

    138: export OMP_PLACES=cores OMP_PROC_BIND=spread
    205:   t0=$(date +%s.%N)
    212:     timeout "$lim" numactl --interleave=all /usr/bin/time -f "$TIMEFMT" "$BIN" --$kind "$input" --out "$o" --threads "$NPHYS" $opts $extra > "$o/log.txt" 2> "$o/err.txt" < /dev/null
    215:   t1=$(date +%s.%N)
    291:     numactl --interleave=all cp -L "$path" "$local_in" || { echo "#### $label|COPY FAILED"; mark_line "COPY FAILED $path"; prev=""; continue; }

SDPB, single scalar, two particles, larger ten-dimensional file (second search) (`sds_job.sh`, sha256 fe92d9765b3ba7ff..., recorded by each of its 6 jobs):

    155: run() {   # run LOG SECONDS command...: the command with the store as working directory; sets RC WALL C0 C1
    ...
    158:   t0=$(date +%s.%N)
    159:   ( cd "$L" && exec timeout -k 30 "$tmo" "$@" ) > "$log" 2>&1 < /dev/null &
    ...
    163:   t1=$(date +%s.%N)
    ...
    216:   run "$log" "$tmo" apptainer exec "${BIND[@]}" "$SIF" mpirun -n "$NPHYS" pmp2sdp --precision="$prec" --input="$input" --output="$S"
    ...
    258:     sg) run "$llog" "$lim" apptainer exec "${BIND[@]}" "$SIF" mpirun -n "$NPHYS" /usr/local/bin/sdpb --precision "$prec" \
    259:             -s "$S" -o "$OD" -c "$CK" --checkpointInterval 50000 --maxRuntime 1072800 $opts ;;
    260:     *)  run "$llog" "$lim" apptainer exec "${BIND[@]}" "$SIF" mpirun -n "$NPHYS" /usr/local/bin/sdpb --precision "$prec" \
    261:             -s "$S" -o "$OD" -c "$CK" --noFinalCheckpoint --checkpointInterval 500000 --maxRuntime 1072800 $opts ;;

The two later jobs of this search, whose solves enter no printed time (they converted the matrix file from parts), ran `sds_job_v2.sh` (they recorded sha256 77e11827e9a75212...), which adds the choice of the input of the conversion; the lines quoted here are the same in both files.

SDPB, dual bound (first search) (`sdpb_fair_job.sh`, sha256 4201e190adb3196e...; its jobs recorded no checksum of the script: the record of that search gives the first 8 hex digits of this checksum for the script that ran):

    192:   t0=$(date +%s.%N)
    ...
    194:     (cd "$L" && timeout -k 30 "$tmo" apptainer exec "${BIND[@]}" "$SIF" mpirun -n "$cr" pmp2sdp --precision="$prec" --input="$input" --output="$S" > "$log" 2>&1)
    ...
    199:   t1=$(date +%s.%N)
    ...
    249:     t0=$(date +%s.%N)
    ...
    251:     (cd "$L" && timeout -k 30 "$tmo" apptainer exec "${BIND[@]}" "$SIF" mpirun $extra -n "$r" /usr/local/bin/sdpb --precision "$prec" \
    252:          -s "$S" -o "$OD" -c "$CK" --noFinalCheckpoint --checkpointInterval 500000 --maxRuntime 1072800 \
    253:          $opts > "$llog" 2>&1)
    ...
    255:     t1=$(date +%s.%N)

SDPB, pions (`mpb_sdpb_job.sh`, sha256 7de52ae26c31d149..., recorded by each of its 22 jobs):

    211: run() {   # run LOG SECONDS command...: the command with the store as working directory; sets RC and WALL
    ...
    213:   t0=$(date +%s.%N)
    214:   ( cd "$L" && exec timeout -k 30 "$tmo" "$@" ) > "$log" 2>&1 &
    ...
    218:   t1=$(date +%s.%N)
    ...
    267: run "$L/log/pmp2sdp.log" "$(left)" apptainer exec "${BIND[@]}" "$SIF" mpirun -n "$NPHYS" pmp2sdp --precision="$CPREC" --input="$SP/file_list.nsv" --output="$S"
    ...
    303:   run "$llog" $((lim + 120)) apptainer exec "${BIND[@]}" "$SIF" mpirun -n "$NPHYS" /usr/local/bin/sdpb --precision "$PREC" \
    304:       -s "$S" -o "$OD" -c "$CK" --noFinalCheckpoint --checkpointInterval 500000 --maxRuntime "$lim" $OPTS

SDPB, smaller ten-dimensional file (`sg_sdpb_job.sh`, sha256 ddbda4fac81bdb4a...; its job recorded no checksum of the script and names it version 2; this checksum was recorded when the job scripts were uploaded):

    137:   t0=$(date +%s.%N)
    ...
    141:     /usr/bin/time -f "$TFMT" -o "$log.time" apptainer exec ${BIND[@]+"${BIND[@]}"} "$SIF" mpirun -n "$np" pmp2sdp --precision="$p" --input="$in" --output="$out" > "$log" 2>&1
    ...
    144:   t1=$(date +%s.%N)
    ...
    172:   t0=$(date +%s.%N)
    ...
    174:   timeout "$TMO" /usr/bin/time -f "$TFMT" -o "$D/time.txt" apptainer exec ${BIND[@]+"${BIND[@]}"} "$SIF" mpirun -n "$r" /usr/local/bin/sdpb --precision "$p" \
    175:        -s "$sdp" -o "$D/out" -c "$ck" --checkpointInterval 50000 --maxRuntime 1072800 $opts > "$D/sdpb.log" 2>&1
    ...
    177:   t1=$(date +%s.%N)

## 2. The settings of SDPB, problem by problem

The options of SDPB for each problem are those of the work that the problem comes from, with three
changes: the precision, chosen as below; the initial matrix scales, SDPB's defaults wherever these
were faster; and, for the ten-dimensional files, lower error thresholds (below). The two-particle
problems had no earlier setting and take the options of the single-scalar problems.

These settings are favourable to SDPB, but not the most favourable possible: its precision was
searched, and two values of its initial matrix scales were compared on four families (the
single-scalar, pion and two-particle problems and the ten-dimensional files); its other options
and the number of its processes were not varied, and every run used one node ("What was not
searched", below).

### SDPB's options, family by family (added for this release)

| family | bits timed (Table 1) | bits of the work the problem comes from | gap | error thresholds | initial matrix scales | max. complementarity |
|---|---|---|---|---|---|---|
| single scalar | 320 to 600 (a) | 600 | 1e-12 | default (1e-30) | default (1e20) | 1e100 |
| dual bound | 128 to 192 | 512 | 1e-13 | 1e-13 | default (1e20) | default (1e100) |
| dual bound, exact objective (beside the 24; section 3) | 640 (b) | - | 1e-13 | 1e-13 | 1e40 | 1e300 |
| pions | 192 (c) | 1000 | 1e-15 | default (1e-30) | default (1e20) | 1e100 |
| two particles | 192 | - (no earlier setting) | 1e-12 | default (1e-30) | default (1e20) | 1e100 |
| ten-dimensional files | 640 (b) | 1200 | 1e-12 | 1e-130 at 640 bits; default at 1200 bits | 1e30 for the smaller file; default (1e20) for the larger | 1e100 |

Bits timed: `--precision` in the times of Table 1. Bits of the work: the precision with which the
work that the problem comes from ran SDPB. (a) From N=12 on, the bits of that work: 600 asked, 640
run. (b) Not known to be the lowest precision that converges. (c) On SDPB's best input; the files as
written need 448 bits (below). SDPB runs one MPI process per core. Defaults: those that
`sdpb --help` prints (below). Row by row, with the options as the job scripts passed them:

### SDPB's setting for each row (from the job logs and SDPB's own parameter blocks)

| row | bits asked (run) | initial scales | options as the job script passed them | not SDPB's default (its own log, against `sdpb --help`) | bookkeeping parameters (own log) | conversion input | solves in the median / runs at this setting | rule |
|---|---|---|---|---|---|---|---|---|
| single scalar N=8 | 320 | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-12 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-12 | maxRuntime=1072800; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | all counted solves |
| single scalar N=10 | 384 | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-12 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-12 | maxRuntime=1072800; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | all counted solves |
| single scalar N=12 | 600 (run as 640) | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-12 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-12 | maxRuntime=1072800; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 6 of 6 | all counted solves |
| single scalar N=14 | 600 (run as 640) | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-12 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-12 | maxRuntime=1072800; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 5 of 6 | all counted solves |
| single scalar N=16 | 600 (run as 640) | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-12 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-12 | maxRuntime=1072800; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | all counted solves |
| single scalar N=18 | 600 (run as 640) | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-12 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-12 | maxRuntime=1072800; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | all counted solves |
| single scalar N=20 | 600 (run as 640) | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-12 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-12 | maxRuntime=1072800; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | all counted solves |
| dual bound (0,0) | 128 | 1e20 (default) | `--dualityGapThreshold 1e-13 --primalErrorThreshold 1e-13 --dualErrorThreshold 1e-13 --maxIterations 1000` | maxIterations=1000; dualityGapThreshold=1e-13; primalErrorThreshold=1e-13; dualErrorThreshold=1e-13 | maxRuntime=1072800; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | one job |
| dual bound (0,1) | 128 | 1e20 (default) | `--dualityGapThreshold 1e-13 --primalErrorThreshold 1e-13 --dualErrorThreshold 1e-13 --maxIterations 1000` | maxIterations=1000; dualityGapThreshold=1e-13; primalErrorThreshold=1e-13; dualErrorThreshold=1e-13 | maxRuntime=1072800; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | one job |
| dual bound (2,1) | 128 | 1e20 (default) | `--dualityGapThreshold 1e-13 --primalErrorThreshold 1e-13 --dualErrorThreshold 1e-13 --maxIterations 1000` | maxIterations=1000; dualityGapThreshold=1e-13; primalErrorThreshold=1e-13; dualErrorThreshold=1e-13 | maxRuntime=1072800; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | one job |
| dual bound (6,3) | 192 | 1e20 (default) | `--dualityGapThreshold 1e-13 --primalErrorThreshold 1e-13 --dualErrorThreshold 1e-13 --maxIterations 1000` | maxIterations=1000; dualityGapThreshold=1e-13; primalErrorThreshold=1e-13; dualErrorThreshold=1e-13 | maxRuntime=1072800; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 8 | one job |
| pions N=12 | 192 | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-15 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-15 | maxRuntime=<a limit for one solve, 900 to 3237 s: the job's limit for one solve (1 solve); the time left in the job, less a margin (3 solves)>; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 4 of 4 | clean solves pooled |
| pions N=14 | 192 | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-15 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-15 | maxRuntime=<a limit for one solve, 2789 to 3233 s: the time left in the job, less a margin (3 solves)>; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | clean solves pooled |
| pions N=16 | 192 | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-15 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-15 | maxRuntime=<a limit for one solve, 2690 to 3229 s: the time left in the job, less a margin (3 solves)>; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | clean solves pooled |
| pions N=18 | 192 | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-15 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-15 | maxRuntime=<a limit for one solve, 2572 to 3228 s: the time left in the job, less a margin (3 solves)>; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | clean solves pooled |
| pions N=20 | 192 | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-15 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-15 | maxRuntime=<a limit for one solve, 2449 to 3222 s: the time left in the job, less a margin (3 solves)>; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | clean solves pooled |
| pions N=22 | 192 | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-15 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-15 | maxRuntime=<a limit for one solve, 2298 to 3215 s: the time left in the job, less a margin (3 solves)>; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | clean solves pooled |
| pions N=23 | 192 | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-15 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-15 | maxRuntime=<a limit for one solve, 2208 to 3215 s: the time left in the job, less a margin (3 solves)>; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | clean solves pooled |
| two particles M=32 | 192 | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-12 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-12 | maxRuntime=1072800; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | all counted solves |
| two particles M=64 | 192 | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-12 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-12 | maxRuntime=1072800; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 6 of 6 | all counted solves |
| two particles M=128 | 192 | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-12 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-12 | maxRuntime=1072800; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | all counted solves |
| two particles M=256 | 192 | 1e20 (default) | `--maxIterations 100000 --dualityGapThreshold 1e-12 --maxComplementarity 1e100` | maxIterations=100000; dualityGapThreshold=1e-12 | maxRuntime=1072800; checkpointInterval=500000; noFinalCheckpoint=true | from 64 parts | 3 of 3 | all counted solves |
| ten-dimensional smaller file | 640 | 1e30 | `--maxIterations 10000 --initialMatrixScalePrimal 1e30 --initialMatrixScaleDual 1e30 --maxComplementarity 1e100 --dualityGapThreshold 1e-12 --writeSolution y,z --primalErrorThreshold 1e-130 --dualErrorThreshold 1e-130` | maxIterations=10000; dualityGapThreshold=1e-12; primalErrorThreshold=1e-130; dualErrorThreshold=1e-130; initialMatrixScalePrimal=1e+30; initialMatrixScaleDual=1e+30; writeSolution=y,z | maxRuntime=1072800; checkpointInterval=50000; noFinalCheckpoint=false | from the single file | 1 of 5 | one solve |
| ten-dimensional larger file | 640 | 1e20 (default) | `--maxIterations 10000 --maxComplementarity 1e100 --dualityGapThreshold 1e-12 --writeSolution y,z --primalErrorThreshold 1e-130 --dualErrorThreshold 1e-130` | maxIterations=10000; dualityGapThreshold=1e-12; primalErrorThreshold=1e-130; dualErrorThreshold=1e-130; writeSolution=y,z | maxRuntime=1072800; checkpointInterval=50000; noFinalCheckpoint=false | from the single file | 3 of 6 | first job (conversion from the single file) |

Defaults that `sdpb --help` of the same image prints (the only defaults that were recorded):

| option | default |
|---|---|
| writeSolution | x,y |
| maxIterations | 500 |
| dualityGapThreshold | 1e-30 |
| primalErrorThreshold | 1e-30 |
| dualErrorThreshold | 1e-30 |
| initialMatrixScalePrimal | 1e+20 |
| initialMatrixScaleDual | 1e+20 |
| feasibleCenteringParameter | 0.1 |
| maxComplementarity | 1e+100 |

**The error thresholds of the ten-dimensional files.** SDPB's error thresholds are absolute.
With its defaults, SDPB ended on the smaller file with its verdict of an optimum, at a point that
an exact check found to violate constraints of the file. With 1e-130 every constraint
held. The larger file runs with the same thresholds.

### The accuracy asked of each solver

scone's `--gap` is, in its own help text, "relative duality gap to reach (SDPB's dualityGapThreshold), above 0 and below 1" (default 1e-12; the 0.1.0 source declares `double gap = 1e-12`). SDPB's thresholds are read from its own parameter block of every solve in the median.

| row | scone: relative duality gap | SDPB: dualityGapThreshold | SDPB: primalErrorThreshold | SDPB: dualErrorThreshold | SDPB solves whose own log was read |
|---|---|---|---|---|---|
| single scalar N=8 | 1e-12 (default) | 1e-12 | 1e-30 | 1e-30 | 3 of 3 |
| single scalar N=10 | 1e-12 (default) | 1e-12 | 1e-30 | 1e-30 | 3 of 3 |
| single scalar N=12 | 1e-12 (default) | 1e-12 | 1e-30 | 1e-30 | 6 of 6 |
| single scalar N=14 | 1e-12 (default) | 1e-12 | 1e-30 | 1e-30 | 5 of 5 |
| single scalar N=16 | 1e-12 (default) | 1e-12 | 1e-30 | 1e-30 | 3 of 3 |
| single scalar N=18 | 1e-12 (default) | 1e-12 | 1e-30 | 1e-30 | 3 of 3 |
| single scalar N=20 | 1e-12 (default) | 1e-12 | 1e-30 | 1e-30 | 3 of 3 |
| dual bound (0,0) | 1e-13 (--gap) | 1e-13 | 1e-13 | 1e-13 | 3 of 3 |
| dual bound (0,1) | 1e-13 (--gap) | 1e-13 | 1e-13 | 1e-13 | 3 of 3 |
| dual bound (2,1) | 1e-13 (--gap) | 1e-13 | 1e-13 | 1e-13 | 3 of 3 |
| dual bound (6,3) | 1e-13 (--gap) | 1e-13 | 1e-13 | 1e-13 | 3 of 3 |
| pions N=12 | 1e-15 (--gap) | 1e-15 | 1e-30 | 1e-30 | 4 of 4 |
| pions N=14 | 1e-15 (--gap) | 1e-15 | 1e-30 | 1e-30 | 3 of 3 |
| pions N=16 | 1e-15 (--gap) | 1e-15 | 1e-30 | 1e-30 | 3 of 3 |
| pions N=18 | 1e-15 (--gap) | 1e-15 | 1e-30 | 1e-30 | 3 of 3 |
| pions N=20 | 1e-15 (--gap) | 1e-15 | 1e-30 | 1e-30 | 3 of 3 |
| pions N=22 | 1e-15 (--gap) | 1e-15 | 1e-30 | 1e-30 | 3 of 3 |
| pions N=23 | 1e-15 (--gap) | 1e-15 | 1e-30 | 1e-30 | 3 of 3 |
| two particles M=32 | 1e-12 (default) | 1e-12 | 1e-30 | 1e-30 | 3 of 3 |
| two particles M=64 | 1e-12 (default) | 1e-12 | 1e-30 | 1e-30 | 6 of 6 |
| two particles M=128 | 1e-12 (default) | 1e-12 | 1e-30 | 1e-30 | 3 of 3 |
| two particles M=256 | 1e-12 (default) | 1e-12 | 1e-30 | 1e-30 | 3 of 3 |
| ten-dimensional smaller file | 1e-12 (default) | 1e-12 | 1e-130 | 1e-130 | 1 of 1 |
| ten-dimensional larger file | 1e-12 (default) | 1e-12 | 1e-130 | 1e-130 | 3 of 3 |

### The precision

SDPB computes with a multiple of 64 bits. The rule for the precision: the lowest
multiple at which SDPB converges and agrees, within the gap, with its result at a higher
precision; or a higher one where that is faster. The table below gives every precision that
was tried, with its verdict, its median solve and, in brackets, the agreement that the study
tested, read from the same log lines as the times. Read with it:

- **single-scalar problems.** At the two smaller sizes the lowest precision that converges is quoted. From
  the third size on, the precision of the work the problem comes from is quoted, 600 bits
  asked and 640 run: lower precisions converge as well, and were slower on this node
  (rows of the second search). Between the lowest precision that converges and 640 bits, the two
  smaller sizes were run only with the initial scales 1e30 (the first search).
- **dual bound.** Which precisions converge was established on a node of another type (rows
  `Xeon Gold 6148`); on the node of Table 1 only three precisions were run, and the quoted one is
  the fastest of them.
- **pion problems.** On SDPB's best input the lowest precision that converges at every size is quoted.
  The files as written were timed at 448 bits, which converge at every size; one step
  lower failed at the two sizes where it was tried.
- **two-particle problems.** The lowest precision that converges is quoted; one step below fails.
- **ten-dimensional.** 640 bits is not the lowest precision that converges: with SDPB's
  default scales both files also converge with fewer bits, more slowly. With the scales and
  thresholds quoted for the smaller file, nothing below 640 bits was run.

### Every precision tried, by row and setting (median solve of the optimal runs, s)

"ok" = SDPB ended "found primal-dual optimal solution" (for the ten-dimensional jobs: and exit 0); "FAILS" = it did not. Bits as asked, with the bits SDPB ran in brackets where they differ. In brackets after an "ok", the agreement that the study tested, read from the same log lines as the times: "d=p/q" (second search), the number of digits in which the primal and the dual objective agree with the reference of the study (see "counted" above), "reference" for the solve that is the reference, and for the ten-dimensional files only whether they agree within the gap; "r=x against b" (first search), the largest relative change of the two objectives against the next higher precision b that ended optimal in the same setting; "e=x" (pion inputs), the largest distance of the two objectives from the optimum stored from the runs of the original work. The ten-dimensional jobs give no agreement here (sizes and times only).

| row | study | input | initial scales | option set | node type | processes | precisions tried, highest first |
|---|---|---|---|---|---|---|---|
| single scalar N=8 | first search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 600 (640) ok 79.4 s (3 of 3); 576 ok 94.95 s (2 of 2) [r=0 against 600]; 512 ok 89.5 s (1 of 1) [r=0 against 576]; 448 ok 79.8 s (1 of 1) [r=0 against 512]; 384 ok 73.9 s (1 of 1) [r=0 against 448]; 320 ok 63.85 s (4 of 4) [r=2e-18 against 384]; 256 FAILS (1 run); 192 FAILS (1 run) |
| single scalar N=8 | first search | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 640 ok 156.2 s (1 of 1); 632 (640) ok 158.3 s (1 of 1) [r=0 against 640]; 608 (640) ok 158.2 s (1 of 1) [r=0 against 632]; 600 (640) ok 158.3 s (3 of 3) [r=0 against 608]; 584 (640) ok 158.1 s (1 of 1) [r=0 against 600]; 576 ok 149.8 s (1 of 1) [r=0 against 584]; 568 (?) FAILS (1 run); 320 ok 121.6 s (3 of 3) [r=2e-18 against 576] |
| single scalar N=8 | first search, repeated | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 320 ok 66.0 s (3 of 3) |
| single scalar N=8 | first search, repeated | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 320 ok 123.2 s (3 of 3) |
| single scalar N=8 | second search | as in Table 1 | 1e20 (default) | O1 | EPYC 7543 | 64 | 640 ok 59.3 s (1 of 1) [d=13.0/14.8]; 320 ok 49.6 s (3 of 3) [d=13.0/14.8]; 256 FAILS (1 run) |
| single scalar N=8 | second search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 320 ok 63.8 s (1 of 1) [d=17.7/19.5] |
| single scalar N=10 | first search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 600 (640) ok 101.25 s (4 of 4); 512 ok 108.9 s (1 of 1) [r=0 against 600]; 448 ok 98.4 s (1 of 1) [r=0 against 512]; 384 ok 91.1 s (3 of 3) [r=1e-16 against 448]; 320 FAILS (1 run); 256 FAILS (1 run) |
| single scalar N=10 | first search | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 600 (640) ok 202.9 s (3 of 3); 384 ok 166.9 s (3 of 3) [r=8e-17 against 600] |
| single scalar N=10 | second search | as in Table 1 | 1e20 (default) | O1 | EPYC 7543 | 64 | 640 ok 76.4 s (1 of 1) [d=12.7/14.2]; 384 ok 70.3 s (3 of 3) [d=12.7/14.2]; 320 FAILS (1 run) |
| single scalar N=10 | second search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 384 ok 91.1 s (1 of 1) [d=15.8/18.6] |
| single scalar N=12 | first search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 600 (640) ok 172.2 s (4 of 4); 512 ok 180.8 s (3 of 3) [r=9e-25 against 600]; 448 FAILS (1 run); 384 FAILS (1 run) |
| single scalar N=12 | first search | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 600 (640) ok 345.45 s (2 of 2); 512 ok 309.05 s (2 of 2) [r=4e-24 against 600] |
| single scalar N=12 | first search, repeated | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 600 (640) ok 170.7 s (2 of 2); 512 ok 180.4 s (3 of 3) [r=9e-25 against 600] |
| single scalar N=12 | first search, repeated | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 512 ok 297.55 s (2 of 2) |
| single scalar N=12 | second search | as in Table 1 | 1e20 (default) | O1 | EPYC 7543 | 64 | 600 (640) ok 130.65 s (6 of 6) [d=15.7/17.5]; 576 ok 143.3 s (1 of 1) [d=15.7/17.5]; 512 ok 140.6 s (1 of 1) [d=15.7/17.5]; 448 FAILS (1 run) |
| single scalar N=12 | second search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 600 (640) ok 164.3 s (2 of 2) [d=25.3/25.1] |
| single scalar N=14 | first search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 600 (640) ok 261.55 s (4 of 4); 576 ok 278.75 s (4 of 4) [r=1e-25 against 600]; 512 FAILS (1 run); 448 FAILS (1 run) |
| single scalar N=14 | first search | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 600 (640) ok 536.25 s (2 of 2); 576 ok 502.3 s (2 of 2) [r=3e-25 against 600] |
| single scalar N=14 | first search, repeated | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 512 FAILS (1 run) |
| single scalar N=14 | second search | as in Table 1 | 1e20 (default) | O1 | EPYC 7543 | 64 | 600 (640) ok 205.0 s (5 of 6) [d=12.5/13.9]; 576 ok 219.5 s (1 of 1) [d=12.5/13.9]; 512 FAILS (1 run) |
| single scalar N=14 | second search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 600 (640) ok 257.1 s (2 of 2) [d=25.0/25.2] |
| single scalar N=16 | first search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 600 (640) ok 384.45 s (2 of 2); 576 ok 411.35 s (2 of 2) [r=0 against 600] |
| single scalar N=16 | first search | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 600 (640) ok 834.75 s (2 of 2); 576 ok 741.7 s (1 of 1) [r=0 against 600]; 512 FAILS (1 run); 448 FAILS (1 run); 384 FAILS (1 run); 320 FAILS (1 run) |
| single scalar N=16 | first search, repeated | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 512 FAILS (1 run) |
| single scalar N=16 | first search, repeated | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 576 ok 761.1 s (1 of 1) |
| single scalar N=16 | second search | as in Table 1 | 1e20 (default) | O1 | EPYC 7543 | 64 | 600 (640) ok 303.6 s (3 of 3) [d=14.0/15.4]; 576 ok 327.2 s (1 of 1) [d=14.0/15.4]; 512 FAILS (1 run) |
| single scalar N=16 | second search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 600 (640) ok 383.9 s (1 of 1) [d=25.9/25.2] |
| single scalar N=18 | first search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 600 (640) ok 551.25 s (2 of 2); 576 ok 576.15 s (2 of 2) [r=1e-25 against 600]; 512 FAILS (1 run) |
| single scalar N=18 | first search | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 600 (640) ok 1151.7 s (1 of 1); 576 ok 1057.0 s (1 of 1) [r=0 against 600] |
| single scalar N=18 | first search, repeated | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 576 ok 1075.7 s (1 of 1) |
| single scalar N=18 | second search | as in Table 1 | 1e20 (default) | O1 | EPYC 7543 | 64 | 600 (640) ok 428.6 s (3 of 3) [d=13.7/14.9]; 576 ok 453.3 s (1 of 1) [d=13.7/14.9]; 512 FAILS (1 run) |
| single scalar N=18 | second search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 600 (640) ok 538.7 s (1 of 1) [d=25.1/26.4] |
| single scalar N=20 | first search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 600 (640) ok 777.3 s (1 of 1); 576 ok 837.7 s (2 of 2) [r=3e-25 against 600] |
| single scalar N=20 | first search | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 600 (640) ok 1651.3 s (1 of 1); 576 ok 1506.2 s (1 of 1) [r=6e-25 against 600] |
| single scalar N=20 | first search, repeated | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 600 (640) ok 765.7 s (2 of 2) |
| single scalar N=20 | first search, repeated | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 576 ok 1496.5 s (1 of 1) |
| single scalar N=20 | second search | as in Table 1 | 1e20 (default) | O1 | EPYC 7543 | 64 | 600 (640) ok 616.7 s (3 of 3) [d=14.0/15.2]; 576 ok 664.6 s (1 of 1) [d=14.0/15.2]; 512 FAILS (1 run) |
| single scalar N=20 | second search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 600 (640) ok 766.9 s (1 of 1) [d=25.3/25.1] |
| dual bound (0,0) | first search | as in Table 1 | 1e20 (default) | O2 | EPYC 7543 | 64 | 640 ok 36.8 s (1 of 1); 512 ok 41.7 s (3 of 3) [r=0 against 640]; 128 ok 29.8 s (3 of 3) [r=0 against 512] |
| dual bound (0,0) | first search | as in Table 1 | 1e20 (default) | O2 | Xeon Gold 6148 | 40 | 512 ok 71.9 s (4 of 4); 448 ok 65.6 s (1 of 1) [r=0 against 512]; 384 ok 68.5 s (1 of 1) [r=0 against 448]; 320 ok 62.0 s (1 of 1) [r=0 against 384]; 256 ok 60.6 s (1 of 1) [r=0 against 320]; 192 ok 58.2 s (1 of 1) [r=0 against 256]; 128 ok 59.8 s (4 of 4) [r=0 against 192]; 64 FAILS (1 run) |
| dual bound (0,1) | first search | as in Table 1 | 1e20 (default) | O2 | EPYC 7543 | 64 | 640 ok 38.7 s (1 of 1); 512 ok 42.6 s (3 of 3) [r=0 against 640]; 128 ok 29.9 s (3 of 3) [r=1e-22 against 512] |
| dual bound (0,1) | first search | as in Table 1 | 1e20 (default) | O2 | Xeon Gold 6148 | 40 | 512 ok 75.9 s (3 of 3); 448 ok 71.9 s (1 of 1) [r=0 against 512]; 384 ok 72.7 s (1 of 1) [r=0 against 448]; 320 ok 66.3 s (1 of 1) [r=0 against 384]; 256 ok 63.6 s (1 of 1) [r=0 against 320]; 192 ok 61.0 s (1 of 1) [r=0 against 256]; 128 ok 59.9 s (4 of 4) [r=0 against 192]; 64 FAILS (1 run) |
| dual bound (2,1) | first search | as in Table 1 | 1e20 (default) | O2 | EPYC 7543 | 64 | 640 ok 73.0 s (1 of 1); 512 ok 80.8 s (3 of 3) [r=0 against 640]; 128 ok 55.2 s (3 of 3) [r=6e-22 against 512] |
| dual bound (2,1) | first search | as in Table 1 | 1e20 (default) | O2 | Xeon Gold 6148 | 40 | 512 ok 140.6 s (3 of 3); 448 ok 135.6 s (1 of 1) [r=0 against 512]; 384 ok 139.5 s (1 of 1) [r=0 against 448]; 320 ok 123.2 s (1 of 1) [r=0 against 384]; 256 ok 121.8 s (1 of 1) [r=0 against 320]; 192 ok 118.1 s (1 of 1) [r=0 against 256]; 128 ok 116.15 s (4 of 4) [r=2e-23 against 192]; 64 FAILS (1 run) |
| dual bound (2,1) | first search, repeated | as in Table 1 | 1e20 (default) | O2 | Xeon Gold 6148 | 40 | 128 ok 112.2 s (3 of 3) |
| dual bound (6,3) | first search | as in Table 1 | 1e20 (default) | O2 | EPYC 7543 | 64 | 640 ok 140.9 s (1 of 1); 512 ok 162.0 s (4 of 4) [r=0 against 640]; 192 ok 106.6 s (3 of 3) [r=0 against 512] |
| dual bound (6,3) | first search | as in Table 1 | 1e20 (default) | O2 | Xeon Gold 6148 | 40 | 512 ok 272.05 s (4 of 4); 448 ok 255.3 s (1 of 1) [r=0 against 512]; 384 ok 248.4 s (1 of 1) [r=0 against 448]; 320 ok 242.7 s (1 of 1) [r=0 against 384]; 256 ok 231.2 s (1 of 1) [r=0 against 320]; 192 ok 221.3 s (4 of 4) [r=0 against 256]; 128 FAILS (1 run); 64 FAILS (1 run) |
| dual bound (6,3) | first search, repeated | as in Table 1 | 1e20 (default) | O2 | EPYC 7543 | 64 | 192 ok 107.3 s (4 of 4) |
| dual bound (6,3) | first search, repeated | as in Table 1 | 1e20 (default) | O2 | Xeon Gold 6148 | 40 | 192 ok 218.7 s (1 of 1) |
| pions N=12 | pion inputs | A: file as written | 1e20 (default) | O3 | EPYC 7543 | 64 | 640 ok 320.8 s (3 of 3) [e=8e-16]; 512 ok 319.1 s (1 of 1) [e=8e-16]; 448 ok 305.2 s (3 of 3) [e=8e-16]; 384 FAILS (1 run) |
| pions N=12 | pion inputs | A: file as written | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 640 ok 715.8 s (1 of 1) [e=8e-16]; 448 ok 587.3 s (3 of 3) [e=8e-16] |
| pions N=12 | pion inputs | A: file as written | 1e30 (options of 2020) | O7 | EPYC 7543 | 64 | 512 FAILS (1 run) |
| pions N=12 | pion inputs | A: file as written | 1e30 (options of 2020) | O7 | Xeon Gold 6148 | 40 | 1000 (1024) ok 2201.3 s (1 of 1) [e=9e-16] |
| pions N=12 | pion inputs | B: equalities eliminated | 1e20 (default) | O3 | EPYC 7543 | 64 | 320 ok 237.2 s (1 of 1) [e=6e-16]; 256 ok 207.55 s (4 of 4) [e=6e-16]; 192 FAILS (1 run); 128 FAILS (1 run) |
| pions N=12 | pion inputs | B: equalities eliminated | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 256 ok 459.1 s (3 of 3) [e=6e-16]; 192 FAILS (1 run) |
| pions N=12 | pion inputs | C: blocks rescaled | 1e20 (default) | O3 | EPYC 7543 | 64 | 576 ok 341.0 s (1 of 1) [e=1e-15]; 512 ok 335.8 s (1 of 1) [e=1e-15]; 448 ok 319.8 s (1 of 1) [e=1e-15]; 384 ok 283.9 s (4 of 4) [e=1e-15]; 320 FAILS (1 run); 256 FAILS (1 run) |
| pions N=12 | pion inputs | C: blocks rescaled | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 448 ok 669.0 s (1 of 1) [e=1e-15]; 384 ok 598.9 s (1 of 1) [e=1e-15]; 320 FAILS (1 run) |
| pions N=12 | pion inputs | D: best input | 1e20 (default) | O3 | EPYC 7543 | 64 | 576 ok 291.7 s (1 of 1) [e=6e-16]; 512 ok 288.1 s (1 of 1) [e=6e-16]; 448 ok 278.4 s (1 of 1) [e=6e-16]; 384 ok 243.3 s (1 of 1) [e=6e-16]; 320 ok 232.4 s (1 of 1) [e=6e-16]; 256 ok 205.3 s (1 of 1) [e=6e-16]; 192 ok 188.7 s (4 of 4) [e=6e-16]; 128 FAILS (1 run) |
| pions N=12 | pion inputs | D: best input | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 256 ok 442.0 s (1 of 1) [e=6e-16]; 192 ok 435.5 s (4 of 4) [e=6e-16] |
| pions N=12 | pion inputs | D: best input | 1e30 (options of 2020) | O7 | EPYC 7543 | 64 | 1000 (1024) ok 839.9 s (1 of 1) [e=4e-16]; 576 ok 344.1 s (1 of 1) [e=4e-16]; 512 ok 348.9 s (1 of 1) [e=4e-16]; 448 ok 327.5 s (1 of 1) [e=4e-16]; 384 ok 288.6 s (1 of 1) [e=4e-16]; 320 ok 276.4 s (1 of 1) [e=4e-16]; 256 ok 242.6 s (1 of 1) [e=4e-16]; 192 ok 225.1 s (1 of 1) [e=4e-16]; 128 FAILS (1 run) |
| pions N=12 | pion inputs | D: best input | 1e30 (options of 2020) | O7 | Xeon Gold 6148 | 40 | 576 ok 689.4 s (1 of 1) [e=4e-16]; 448 ok 620.0 s (1 of 1) [e=4e-16]; 320 ok 571.0 s (1 of 1) [e=4e-16]; 256 ok 520.3 s (1 of 1) [e=4e-16]; 192 ok 505.3 s (1 of 1) [e=4e-16]; 128 FAILS (1 run) |
| pions N=14 | pion inputs | A: file as written | 1e20 (default) | O3 | EPYC 7543 | 64 | 640 ok 386.1 s (3 of 3) [e=7e-16]; 576 ok 408.9 s (4 of 4) [e=7e-16]; 512 ok 393.2 s (1 of 1) [e=7e-16]; 448 ok 357.3 s (3 of 3) [e=7e-16] |
| pions N=14 | pion inputs | A: file as written | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 640 ok 838.0 s (1 of 1) [e=7e-16]; 576 ok 817.1 s (3 of 3) [e=7e-16]; 448 ok 713.6 s (3 of 3) [e=7e-16] |
| pions N=14 | pion inputs | D: best input | 1e20 (default) | O3 | EPYC 7543 | 64 | 576 ok 365.5 s (1 of 1) [e=9e-16]; 512 ok 353.9 s (1 of 1) [e=9e-16]; 448 ok 323.7 s (1 of 1) [e=9e-16]; 384 ok 290.7 s (1 of 1) [e=9e-16]; 320 ok 291.0 s (1 of 1) [e=9e-16]; 256 ok 265.0 s (1 of 1) [e=9e-16]; 192 ok 223.4 s (3 of 3) [e=9e-16]; 128 FAILS (1 run) |
| pions N=14 | pion inputs | D: best input | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 256 ok 543.1 s (1 of 1) [e=9e-16]; 192 ok 514.8 s (7 of 7) [e=9e-16]; 128 FAILS (1 run) |
| pions N=16 | pion inputs | A: file as written | 1e20 (default) | O3 | EPYC 7543 | 64 | 640 ok 475.6 s (3 of 3) [e=8e-16]; 576 ok 490.2 s (3 of 3) [e=8e-16]; 512 ok 471.5 s (1 of 1) [e=8e-16]; 448 ok 434.5 s (3 of 3) [e=8e-16] |
| pions N=16 | pion inputs | A: file as written | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 640 ok 1052.9 s (1 of 1) [e=8e-16]; 576 ok 1013.7 s (4 of 4) [e=8e-16]; 448 ok 893.7 s (3 of 3) [e=8e-16] |
| pions N=16 | pion inputs | B: equalities eliminated | 1e20 (default) | O3 | EPYC 7543 | 64 | 256 ok 307.9 s (1 of 1) [e=5e-16]; 192 FAILS (1 run) |
| pions N=16 | pion inputs | B: equalities eliminated | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 256 ok 781.4 s (1 of 1) [e=5e-16]; 192 FAILS (1 run) |
| pions N=16 | pion inputs | D: best input | 1e20 (default) | O3 | EPYC 7543 | 64 | 576 ok 450.8 s (1 of 1) [e=1e-15]; 512 ok 430.3 s (1 of 1) [e=1e-15]; 448 ok 393.2 s (1 of 1) [e=1e-15]; 384 ok 347.3 s (1 of 1) [e=1e-15]; 320 ok 343.0 s (1 of 1) [e=1e-15]; 256 ok 301.3 s (1 of 1) [e=1e-15]; 192 ok 269.3 s (3 of 3) [e=1e-15]; 128 FAILS (1 run) |
| pions N=16 | pion inputs | D: best input | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 192 ok 637.0 s (7 of 7) [e=1e-15] |
| pions N=18 | pion inputs | A: file as written | 1e20 (default) | O3 | EPYC 7543 | 64 | 640 ok 604.7 s (3 of 3) [e=9e-16]; 576 ok 616.1 s (5 of 5) [e=9e-16]; 512 ok 586.5 s (1 of 1) [e=9e-16]; 448 ok 529.8 s (3 of 3) [e=9e-16] |
| pions N=18 | pion inputs | A: file as written | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 640 ok 1418.2 s (1 of 1) [e=9e-16]; 576 ok 1239.15 s (6 of 6) [e=9e-16]; 448 ok 1069.2 s (3 of 3) [e=9e-16] |
| pions N=18 | pion inputs | A: file as written | 1e30 (options of 2020) | O7 | EPYC 7543 | 64 | 576 ok 754.2 s (1 of 1) [e=9e-16] |
| pions N=18 | pion inputs | A: file as written | 1e30 (options of 2020) | O7 | Xeon Gold 6148 | 40 | 576 ok 1762.2 s (1 of 1) [e=9e-16] |
| pions N=18 | pion inputs | D: best input | 1e20 (default) | O3 | EPYC 7543 | 64 | 576 ok 557.3 s (1 of 1) [e=4e-16]; 512 ok 541.4 s (1 of 1) [e=4e-16]; 448 ok 497.9 s (1 of 1) [e=4e-16]; 384 ok 434.9 s (1 of 1) [e=4e-16]; 320 ok 417.0 s (1 of 1) [e=4e-16]; 256 ok 366.8 s (1 of 1) [e=4e-16]; 192 ok 326.0 s (3 of 3) [e=4e-16]; 128 FAILS (1 run) |
| pions N=18 | pion inputs | D: best input | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 192 ok 775.7 s (5 of 5) [e=4e-16] |
| pions N=18 | pion inputs | D: best input | 1e30 (options of 2020) | O7 | EPYC 7543 | 64 | 192 ok 393.9 s (1 of 1) [e=4e-16]; 128 FAILS (1 run) |
| pions N=20 | pion inputs | A: file as written | 1e20 (default) | O3 | EPYC 7543 | 64 | 640 ok 730.2 s (3 of 3) [e=6e-16]; 576 ok 740.3 s (3 of 3) [e=6e-16]; 512 ok 689.3 s (1 of 1) [e=6e-16]; 448 ok 638.0 s (3 of 3) [e=6e-16] |
| pions N=20 | pion inputs | A: file as written | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 640 ok 1983.2 s (1 of 1) [e=6e-16]; 576 ok 1536.7 s (5 of 5) [e=6e-16]; 448 ok 1343.8 s (3 of 3) [e=6e-16] |
| pions N=20 | pion inputs | D: best input | 1e20 (default) | O3 | EPYC 7543 | 64 | 256 ok 429.2 s (1 of 1) [e=7e-16]; 192 ok 387.9 s (3 of 3) [e=7e-16]; 128 FAILS (1 run) |
| pions N=20 | pion inputs | D: best input | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 192 ok 976.5 s (6 of 6) [e=7e-16] |
| pions N=22 | pion inputs | A: file as written | 1e20 (default) | O3 | EPYC 7543 | 64 | 640 ok 884.5 s (3 of 3) [e=6e-16]; 576 ok 883.3 s (3 of 3) [e=6e-16]; 512 ok 850.7 s (1 of 1) [e=6e-16]; 448 ok 761.9 s (3 of 3) [e=6e-16] |
| pions N=22 | pion inputs | A: file as written | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 640 ok 2230.3 s (1 of 1) [e=6e-16]; 576 ok 1840.9 s (4 of 4) [e=6e-16]; 448 ok 1584.2 s (3 of 3) [e=6e-16] |
| pions N=22 | pion inputs | D: best input | 1e20 (default) | O3 | EPYC 7543 | 64 | 256 ok 511.8 s (1 of 1) [e=9e-16]; 192 ok 458.3 s (3 of 3) [e=9e-16]; 128 FAILS (1 run) |
| pions N=22 | pion inputs | D: best input | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 192 ok 1147.3 s (4 of 4) [e=9e-16] |
| pions N=23 | pion inputs | A: file as written | 1e20 (default) | O3 | EPYC 7543 | 64 | 640 ok 926.6 s (3 of 3) [e=9e-16]; 576 ok 964.3 s (4 of 4) [e=9e-16]; 512 ok 899.6 s (1 of 1) [e=9e-16]; 448 ok 754.2 s (3 of 3) [e=9e-16]; 384 FAILS (1 run) |
| pions N=23 | pion inputs | A: file as written | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 640 ok 2081.9 s (1 of 1) [e=9e-16]; 576 ok 1959.85 s (4 of 4) [e=9e-16]; 448 ok 1706.8 s (3 of 3) [e=9e-16] |
| pions N=23 | pion inputs | A: file as written | 1e30 (options of 2020) | O7 | EPYC 7543 | 64 | 576 ok 1170.6 s (1 of 1) [e=9e-16] |
| pions N=23 | pion inputs | A: file as written | 1e30 (options of 2020) | O7 | Xeon Gold 6148 | 40 | 1000 (1024) ok 7169.0 s (1 of 1) [e=9e-16]; 576 ok 2310.7 s (1 of 1) [e=9e-16] |
| pions N=23 | pion inputs | D: best input | 1e20 (default) | O3 | EPYC 7543 | 64 | 576 ok 895.9 s (1 of 1) [e=4e-16]; 512 ok 826.2 s (1 of 1) [e=4e-16]; 448 ok 702.6 s (1 of 1) [e=4e-16]; 384 ok 677.9 s (1 of 1) [e=4e-16]; 320 ok 575.4 s (1 of 1) [e=4e-16]; 256 ok 560.4 s (1 of 1) [e=4e-16]; 192 ok 500.4 s (3 of 3) [e=4e-16]; 128 FAILS (1 run) |
| pions N=23 | pion inputs | D: best input | 1e20 (default) | O3 | Xeon Gold 6148 | 40 | 192 ok 1173.55 s (6 of 6) [e=4e-16] |
| pions N=23 | pion inputs | D: best input | 1e30 (options of 2020) | O7 | EPYC 7543 | 64 | 192 ok 580.1 s (1 of 1) [e=4e-16]; 128 FAILS (1 run) |
| two particles M=32 | first search | 8x8 form | 1e30 | O6 | EPYC 7543 | 64 | 768 ok 226.2 s (1 of 1); 192 ok 71.3 s (1 of 1) [r=6e-18 against 768] |
| two particles M=32 | first search | 8x8 form | 1e30 | O6 | Xeon Gold 6148 | 40 | 768 ok 461.2 s (1 of 2); 192 ok 140.2 s (1 of 1) [r=6e-18 against 768] |
| two particles M=32 | first search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 768 ok 129.5 s (3 of 3); 640 ok 60.6 s (3 of 3) [r=0 against 768]; 192 ok 43.8 s (3 of 3) [r=5e-20 against 640] |
| two particles M=32 | first search | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 768 ok 268.8 s (3 of 3); 640 ok 124.3 s (1 of 1) [r=0 against 768]; 512 ok 108.9 s (1 of 1) [r=0 against 640]; 384 ok 102.7 s (1 of 1) [r=0 against 512]; 256 ok 86.9 s (1 of 1) [r=0 against 384]; 192 ok 79.3 s (3 of 3) [r=5e-20 against 256]; 128 FAILS (1 run) |
| two particles M=32 | second search | as in Table 1 | 1e20 (default) | O1 | EPYC 7543 | 64 | 192 ok 33.0 s (3 of 3) [d=13.5/14.9]; 128 FAILS (1 run) |
| two particles M=32 | second search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 192 ok 43.9 s (1 of 1) [d=19.3/20.7] |
| two particles M=64 | first search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 768 ok 384.7 s (1 of 1); 640 ok 166.3 s (1 of 1) [r=0 against 768]; 192 ok 109.75 s (2 of 2) [r=2e-17 against 640] |
| two particles M=64 | first search | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 640 ok 342.3 s (1 of 1); 192 ok 209.2 s (1 of 1) [r=2e-17 against 640] |
| two particles M=64 | first search, repeated | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 192 ok 109.85 s (2 of 2); 128 FAILS (1 run) |
| two particles M=64 | first search, repeated | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 192 ok 213.65 s (2 of 2); 128 FAILS (1 run) |
| two particles M=64 | second search | as in Table 1 | 1e20 (default) | O1 | EPYC 7543 | 64 | 192 ok 81.75 s (6 of 6) [d=12.9/14.2]; 128 FAILS (1 run) |
| two particles M=64 | second search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 192 ok 105.4 s (2 of 2) [d=16.7/18.0] |
| two particles M=128 | first search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 640 ok 527.7 s (1 of 1); 192 ok 306.8 s (1 of 1) [r=7e-18 against 640] |
| two particles M=128 | first search | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 192 ok 655.6 s (1 of 1) |
| two particles M=128 | first search, repeated | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 192 ok 313.2 s (1 of 1); 128 FAILS (1 run) |
| two particles M=128 | first search, repeated | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 192 ok 643.1 s (1 of 1) |
| two particles M=128 | second search | as in Table 1 | 1e20 (default) | O1 | EPYC 7543 | 64 | 192 ok 239.1 s (3 of 3) [d=12.1/13.3]; 128 FAILS (1 run) |
| two particles M=128 | second search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 192 ok 313.6 s (1 of 1) [d=17.2/18.3] |
| two particles M=256 | first search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 640 ok 1964.4 s (1 of 1); 192 ok 1046.1 s (1 of 1) [r=9e-19 against 640] |
| two particles M=256 | first search | as in Table 1 | 1e30 | O6 | Xeon Gold 6148 | 40 | 192 ok 2307.9 s (1 of 1) |
| two particles M=256 | first search, repeated | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 192 ok 1029.2 s (1 of 1); 128 FAILS (1 run) |
| two particles M=256 | second search | as in Table 1 | 1e20 (default) | O1 | EPYC 7543 | 64 | 192 ok 775.5 s (3 of 3) [d=13.0/14.2]; 128 FAILS (1 run) |
| two particles M=256 | second search | as in Table 1 | 1e30 | O6 | EPYC 7543 | 64 | 192 ok 1008.1 s (1 of 1) [d=18.0/19.1] |
| ten-dimensional smaller file | second search | as in Table 1 | 1e20 (default) | O5 | EPYC 7543 | 64 | 640 ok 332.1 s (9 of 9) [agrees]; 576 ok 353.8 s (1 of 2) [agrees]; 512 ok 340.5 s (1 of 1) [agrees]; 448 FAILS (1 run) |
| ten-dimensional smaller file | second search | as in Table 1 | 1e30 | O4 | EPYC 7543 | 64 | 640 ok 298.0 s (3 of 3) [agrees] |
| ten-dimensional smaller file | ten-dimensional jobs | as in Table 1 | 1e30 | O4 | EPYC 7543 | 64 | 640 ok 299.55 s (2 of 2) |
| ten-dimensional smaller file | ten-dimensional jobs | as in Table 1 | 1e30 | O8 | EPYC 7543 | 64 | 1200 ok 1289.5 s (1 of 1); 640 ok 314.0 s (1 of 1) |
| ten-dimensional larger file | second search | as in Table 1 | 1e20 (default) | O5 | EPYC 7543 | 64 | 640 ok 554.95 s (6 of 6) [agrees]; 576 ok 582.2 s (1 of 1) [agrees]; 512 ok 575.4 s (1 of 1) [agrees]; 448 FAILS (1 run) |
| ten-dimensional larger file | second search | as in Table 1 | 1e30 | O4 | EPYC 7543 | 64 | 640 ok 583.4 s (2 of 2) [agrees] |
| ten-dimensional larger file | ten-dimensional jobs | as in Table 1 | 1e30 | O4 | EPYC 7543 | 64 | 640 ok 593.05 s (2 of 2) |
| ten-dimensional larger file | ten-dimensional jobs | as in Table 1 | 1e30 | O8 | EPYC 7543 | 64 | 1200 ok 2220.7 s (1 of 1); 640 ok 511.9 s (1 of 1) |

Left out of this table (they are in the job logs): calibration runs of the node (single scalar N=8 at 600 bits): 23; runs of another SDPB version (3.1.0): 13; runs on the one node whose calibration run took 94.0 s, against 77.4 to 80.1 s on the other nodes of its type: 14; runs with the MPI processes bound one per core: 8. Not runs at all, and not counted anywhere: 2 entries of the pions logs that record a solve skipped for lack of time. "(n of m)": n optimal solves in the median (the second search: the counted ones; elsewhere every optimal one) of m runs.

The option sets (as the job scripts passed them; `--precision` apart):

| set | options |
|---|---|
| O1 | `--maxIterations 100000 --dualityGapThreshold 1e-12 --maxComplementarity 1e100` |
| O2 | `--dualityGapThreshold 1e-13 --primalErrorThreshold 1e-13 --dualErrorThreshold 1e-13 --maxIterations 1000` |
| O3 | `--maxIterations 100000 --dualityGapThreshold 1e-15 --maxComplementarity 1e100` |
| O4 | `--maxIterations 10000 --initialMatrixScalePrimal 1e30 --initialMatrixScaleDual 1e30 --maxComplementarity 1e100 --dualityGapThreshold 1e-12 --writeSolution y,z --primalErrorThreshold 1e-130 --dualErrorThreshold 1e-130` |
| O5 | `--maxIterations 10000 --maxComplementarity 1e100 --dualityGapThreshold 1e-12 --writeSolution y,z --primalErrorThreshold 1e-130 --dualErrorThreshold 1e-130` |
| O6 | `--maxIterations 100000 --initialMatrixScalePrimal 1e30 --initialMatrixScaleDual 1e30 --dualityGapThreshold 1e-12 --maxComplementarity 1e100` |
| O7 | `--maxIterations 100000 --initialMatrixScalePrimal 1e30 --initialMatrixScaleDual 1e30 --dualityGapThreshold 1e-15 --maxComplementarity 1e100` |
| O8 | `--maxIterations 10000 --initialMatrixScalePrimal 1e30 --initialMatrixScaleDual 1e30 --maxComplementarity 1e100 --dualityGapThreshold 1e-12 --writeSolution y,z` |

The studies: the first search is the first timing of SDPB on these problems, with the initial
scales 1e30 where the work that the problem comes from used them (the dual bound at
SDPB's default); the first search, repeated, is a later repeat of some of its settings; the second
search times the single-scalar and two-particle problems and the ten-dimensional files with SDPB's default scales; the
pion inputs are the timings of the four inputs of the pions; the ten-dimensional jobs are the
first timings of those files.

### Two faster choices for the ten-dimensional files, left out of Table 1 (added for this release)

For the ten-dimensional files Table 1 leaves out two choices that make SDPB faster.

- **The cut of the input.** SDPB converts these two files whole, while for the other families the
  matrix file is cut into 64 parts beforehand, and the cut is not timed. Cut in this way, the two
  files convert in about 4 and 8 s instead of 26.7 and 63.6 s: 4.0 to 4.3 s for the smaller file,
  and 7.9 s (in the job of Table 1, after its solves) or 7.5 s for the larger one (section 3). With
  this choice the two ratios would be 16 and 11 to 12: for the smaller file 4.1 + 298.0 = 302.1 s,
  in the job that converted it from parts, over the 18.964 s of scone, 16; for the larger file
  7.5 + 547.1 = 554.6 s, in the job that converted it from parts, over 49.023 s, 11, or
  7.9 + 563.8 = 571.7 s, with the conversion from parts of the job of Table 1, 12.
- **SDPB's default error thresholds.** Both files run with SDPB's error thresholds at 1e-130,
  because with its default thresholds SDPB ends on the smaller file at a point that violates
  constraints of the file (above). On the larger file the default thresholds, with the starting
  point used for the smaller file (set O8, the options with which the authors of the files run
  SDPB: initial scales 1e30), gave one solve of 511.9 s at 640 bits, against a median of 563.8 s
  with the setting of Table 1 (set O5, in another job) and of 593.05 s with set O4 in the same job;
  a check made after the run found that its answer satisfies every constraint of the file. That
  setting was solved once. With this choice the ratio of the larger file would be 12
  (63.6 + 511.9 = 575.5 s, over 49.023 s); the smaller file has no time with it.

### The initial matrix scales

Two values were tried: SDPB's default, 1e20, and 1e30, the value of
the earlier runs of some of these problems. Single-scalar and two-particle problems: the default was
faster and is quoted. Pions: the default, faster than the 1e30 of the runs of the
original work. Dual bound: only the default was run. Ten-dimensional files: 1e30 was
faster on the smaller file and the default on the larger, so the two files of one family are
quoted with different scales.

### The pions: SDPB's two inputs

scone reads the pion file as written, as a cone file, and eliminates its 16
equalities itself. SDPB was timed on two inputs. A is the file as written: it states each of
the 16 equalities as two opposite inequalities, so the allowed region has no
interior. D, SDPB's best input, has the equalities eliminated, which leaves 113 to 418 unknowns,
and every block rescaled as in the single-scalar files; it was checked equivalent to A in exact
arithmetic, number by number. Both solvers at the seven sizes, with the parts of scone: section 3,
"The pions: both solvers at the seven sizes". Table 1's SDPB times are on D.
Each remedy alone, B (equalities eliminated) and C (blocks rescaled), was tried at one or two
sizes only (rows B and C of the table of precisions above).

EPYC 7543, 64 processes, default scales; conversion + median of the clean solves = total (clean solves); the rule "clean solves pooled".

| Nmax | A: file as written, 448 bits (s) | iterations | D: best input, 192 bits (s) | iterations | A / D |
|---|---|---|---|---|---|
| N=12 | 3.4 + 305.2 = 308.6 (3) | 239 | 3.1 + 188.7 = 191.8 (4) | 235 | 1.61 |
| N=14 | 3.95 + 357.3 = 361.25 (3) | 234 | 3.6 + 223.4 = 227.0 (3) | 228 | 1.59 |
| N=16 | 4.45 + 434.5 = 438.95 (3) | 236 | 4.1 + 269.3 = 273.4 (3) | 230 | 1.61 |
| N=18 | 5.1 + 529.8 = 534.9 (3) | 238 | 4.8 + 326.0 = 330.8 (3) | 232 | 1.62 |
| N=20 | 5.65 + 638.0 = 643.65 (3) | 242 | 5.4 + 387.9 = 393.3 (3) | 234 | 1.64 |
| N=22 | 6.4 + 761.9 = 768.3 (3) | 242 | 6.0 + 458.3 = 464.3 (3) | 233 | 1.65 |
| N=23 | 6.95 + 754.2 = 761.15 (3) | 238 | 6.4 + 500.4 = 506.8 (3) | 232 | 1.50 |

### What was not searched

- **SDPB's other options.** None was varied besides the precision and the initial scales: not
  the centring and step parameters, `maxSharedMemory` or `procGranularity`, nor the error
  thresholds of the single-scalar, two-particle and pion problems, which are SDPB's defaults. The
  gap is the gap of the comparison.
- **The number of processes.** Always one per physical core. Fewer processes were tried only in
  early jobs on the smaller ten-dimensional file, which are not behind Table 1, and were slower.
- **The placement of the processes.** The default of the container's MPI. A few runs of the
  first search bound one process to each core; their medians were shorter by 0.8 to 3.5
  per cent than those of the default placement in the same job (the table after this list), at the
  level of the spread of repeated runs. Table 1 does not use them.
- **More than one node.** Never: every SDPB log of Table 1 says one node.
- **Other versions of SDPB.** Version 3.1.0 was run on a few sizes of the single-scalar problems; no time
  of this page uses it.
- **Other inputs.** For the pions, one elimination and one rescaling (above). For the two
  particles, SDPB reads the real form of the coupled-channel blocks; the Hermitian form of twice
  the size was slower (rows `8x8 form`).
- **Initial scales** other than 1e20 and 1e30; 1e30 on
  the dual bound.
- **Error thresholds where they decide the precision.** For the two-particle problems one step below
  the quoted precision, where SDPB reached the gap asked and went on only because of its default
  error thresholds: that precision was not run with looser thresholds. For the smaller
  ten-dimensional file, nothing below 640 bits with the scales and thresholds quoted
  for it.

### One MPI process bound to each core, against the default placement (the same job, the same converted input)

| problem | bits | node type | default placement: solves (s) | one process bound to each core: solves (s) | shorter median, per cent |
|---|---|---|---|---|---|
| dual bound (6,3) | 192 | Xeon Gold 6148 | 218.7 | 216.5 | 1.0 |
| single scalar N=8 | 320 | Xeon Gold 6148 | 122.6, 123.8, 123.2 | 121.1, 121.4, 121.1 | 1.7 |
| dual bound (6,3) | 192 | EPYC 7543 | 108.4 | 104.6 | 3.5 |
| single scalar N=8 | 320 | EPYC 7543 | 65.0, 66.1, 66.0 | 65.1, 65.5, 67.8 | 0.8 |

The medians with one process bound to each core are shorter by 0.8 to 3.5 per cent. No time of Table 1 uses them.

## 3. The runs, problem by problem

### Every scone run behind Table 1 (scone 0.1.0, AMD EPYC 7543, 64 threads)

Seconds. wall = the whole command, timed from outside (the time of Table 1; the median of the three is printed). The four parts are those scone prints: reading; preconditioning, of which the change of variables (its route and its own time); iterations (centring, path and certificate); final checks (y evaluated again against the input file). rest = wall minus the four parts (start and end of the process). QR: factorisations through an orthogonalization = fast routine + Gram-Schmidt loop (of which not asked) + refused. ladder: an entry of `--work` beyond the first one ran. eta: the certificate's (withheld for the ten-dimensional files, of which the paper gives sizes and times only). peak: GNU time's maximum resident set, MiB. The 76 other runs of version 0.1.0 at the setting of a row in the same timing jobs (calibration runs and repeats under other labels) are in runs_scone.tsv, marked in_median no.

| row | run | wall | read | preconditioning (change of variables) | iterations | checks | rest | centring + path | QR | ladder | eta | peak MiB | job, node |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| single scalar N=8 | 1 | 2.17 | 0.5 | 0.2 (exact products modulo primes: 0.14) | 0.82 | 0.30 | 0.35 | 37 + 39 | 0 = 0 + 0 (0) + 0 | no | 4.07e-07 | 565 | scone job 1, node B |
| single scalar N=8 | 2 (median) | 2.18 | 0.5 | 0.2 (exact products modulo primes: 0.14) | 0.82 | 0.33 | 0.33 | 37 + 39 | 0 = 0 + 0 (0) + 0 | no | 4.07e-07 | 567 | scone job 1, node B |
| single scalar N=8 | 3 | 2.20 | 0.5 | 0.2 (exact products modulo primes: 0.14) | 0.82 | 0.33 | 0.35 | 37 + 39 | 0 = 0 + 0 (0) + 0 | no | 4.07e-07 | 565 | scone job 1, node B |
| single scalar N=10 | 1 | 3.10 | 0.7 | 0.3 (exact products modulo primes: 0.26) | 1.23 | 0.45 | 0.42 | 40 + 36 | 0 = 0 + 0 (0) + 0 | no | 3.42e-09 | 779 | scone job 1, node B |
| single scalar N=10 | 2 | 3.05 | 0.7 | 0.3 (exact products modulo primes: 0.26) | 1.19 | 0.45 | 0.41 | 40 + 36 | 0 = 0 + 0 (0) + 0 | no | 3.42e-09 | 779 | scone job 1, node B |
| single scalar N=10 | 3 (median) | 3.06 | 0.7 | 0.3 (exact products modulo primes: 0.27) | 1.20 | 0.45 | 0.41 | 40 + 36 | 0 = 0 + 0 (0) + 0 | no | 3.42e-09 | 779 | scone job 1, node B |
| single scalar N=12 | 1 | 5.01 | 1.2 | 0.6 (exact products modulo primes: 0.56) | 1.93 | 0.77 | 0.51 | 45 + 38 | 0 = 0 + 0 (0) + 0 | no | 1.50e-07 | 1434 | scone job 1, node B |
| single scalar N=12 | 2 (median) | 5.05 | 1.2 | 0.7 (exact products modulo primes: 0.56) | 1.94 | 0.77 | 0.44 | 45 + 38 | 0 = 0 + 0 (0) + 0 | no | 1.50e-07 | 1431 | scone job 1, node B |
| single scalar N=12 | 3 | 5.08 | 1.2 | 0.7 (exact products modulo primes: 0.56) | 1.93 | 0.77 | 0.48 | 45 + 38 | 0 = 0 + 0 (0) + 0 | no | 1.50e-07 | 1430 | scone job 1, node B |
| single scalar N=14 | 1 | 8.32 | 1.8 | 0.9 (exact products modulo primes: 0.79) | 3.64 | 1.28 | 0.70 | 55 + 40 | 0 = 0 + 0 (0) + 0 | no | 2.15e-22 | 2216 | scone job 1, node B |
| single scalar N=14 | 2 | 8.37 | 1.9 | 1.0 (exact products modulo primes: 0.83) | 3.61 | 1.28 | 0.58 | 55 + 40 | 0 = 0 + 0 (0) + 0 | no | 2.15e-22 | 2211 | scone job 1, node B |
| single scalar N=14 | 3 (median) | 8.37 | 1.8 | 1.0 (exact products modulo primes: 0.83) | 3.62 | 1.27 | 0.68 | 55 + 40 | 0 = 0 + 0 (0) + 0 | no | 2.15e-22 | 2215 | scone job 1, node B |
| single scalar N=16 | 1 (median) | 12.59 | 2.7 | 1.4 (exact products modulo primes: 1.18) | 5.81 | 1.82 | 0.86 | 60 + 38 | 0 = 0 + 0 (0) + 0 | no | 8.97e-21 | 3171 | scone job 1, node B |
| single scalar N=16 | 2 | 14.12 | 3.4 | 1.4 (exact products modulo primes: 1.17) | 5.91 | 2.54 | 0.87 | 60 + 38 | 0 = 0 + 0 (0) + 0 | no | 8.97e-21 | 3173 | scone job 1, node B |
| single scalar N=16 | 3 | 12.57 | 2.7 | 1.4 (exact products modulo primes: 1.15) | 5.81 | 1.83 | 0.83 | 60 + 38 | 0 = 0 + 0 (0) + 0 | no | 8.97e-21 | 3171 | scone job 1, node B |
| single scalar N=18 | 1 | 21.00 | 4.6 | 2.0 (exact products modulo primes: 1.74) | 9.78 | 3.61 | 1.01 | 74 + 40 | 2 = 2 + 0 (0) + 0 | no | 3.42e-18 | 4620 | scone job 1, node B |
| single scalar N=18 | 2 | 18.92 | 3.7 | 2.0 (exact products modulo primes: 1.75) | 9.81 | 2.62 | 0.79 | 74 + 40 | 2 = 2 + 0 (0) + 0 | no | 3.42e-18 | 4630 | scone job 1, node B |
| single scalar N=18 | 3 (median) | 19.05 | 3.6 | 2.0 (exact products modulo primes: 1.72) | 9.90 | 2.62 | 0.93 | 74 + 40 | 2 = 2 + 0 (0) + 0 | no | 3.42e-18 | 4628 | scone job 1, node B |
| single scalar N=20 | 1 | 26.55 | 4.8 | 2.7 (exact products modulo primes: 2.35) | 14.21 | 3.59 | 1.25 | 67 + 44 | 3 = 3 + 0 (0) + 0 | no | 2.85e-16 | 6256 | scone job 1, node B |
| single scalar N=20 | 2 | 26.30 | 4.7 | 2.7 (exact products modulo primes: 2.35) | 14.17 | 3.58 | 1.15 | 67 + 44 | 3 = 3 + 0 (0) + 0 | no | 2.85e-16 | 6258 | scone job 1, node B |
| single scalar N=20 | 3 (median) | 26.51 | 4.9 | 2.7 (exact products modulo primes: 2.35) | 14.18 | 3.57 | 1.16 | 67 + 44 | 3 = 3 + 0 (0) + 0 | no | 2.85e-16 | 6253 | scone job 1, node B |
| dual bound (0,0) | 1 (median) | 1.34 | 0.5 | 0.1 (exact products modulo primes: 0.05) | 0.42 | 0.15 | 0.17 | 14 + 30 | 0 = 0 + 0 (0) + 0 | no | 6.83e-08 | 229 | scone job 3, node B |
| dual bound (0,0) | 2 | 1.33 | 0.5 | 0.1 (exact products modulo primes: 0.05) | 0.42 | 0.15 | 0.16 | 14 + 30 | 0 = 0 + 0 (0) + 0 | no | 6.83e-08 | 230 | scone job 3, node B |
| dual bound (0,0) | 3 | 1.45 | 0.6 | 0.1 (exact products modulo primes: 0.05) | 0.42 | 0.21 | 0.12 | 14 + 30 | 0 = 0 + 0 (0) + 0 | no | 6.83e-08 | 231 | scone job 3, node B |
| dual bound (0,1) | 1 | 1.39 | 0.5 | 0.1 (exact products modulo primes: 0.05) | 0.45 | 0.16 | 0.18 | 17 + 29 | 0 = 0 + 0 (0) + 0 | no | 6.52e-08 | 261 | scone job 3, node B |
| dual bound (0,1) | 2 (median) | 1.42 | 0.6 | 0.1 (exact products modulo primes: 0.06) | 0.44 | 0.16 | 0.12 | 17 + 29 | 0 = 0 + 0 (0) + 0 | no | 6.52e-08 | 262 | scone job 3, node B |
| dual bound (0,1) | 3 | 1.43 | 0.6 | 0.1 (exact products modulo primes: 0.05) | 0.44 | 0.16 | 0.13 | 17 + 29 | 0 = 0 + 0 (0) + 0 | no | 6.52e-08 | 258 | scone job 3, node B |
| dual bound (2,1) | 1 | 2.86 | 1.1 | 0.1 (exact products modulo primes: 0.10) | 0.85 | 0.39 | 0.42 | 27 + 36 | 3 = 3 + 0 (0) + 0 | no | 5.32e-05 | 582 | scone job 3, node B |
| dual bound (2,1) | 2 | 2.88 | 1.1 | 0.1 (exact products modulo primes: 0.11) | 0.86 | 0.39 | 0.43 | 27 + 36 | 3 = 3 + 0 (0) + 0 | no | 5.32e-05 | 584 | scone job 3, node B |
| dual bound (2,1) | 3 (median) | 2.87 | 1.1 | 0.1 (exact products modulo primes: 0.10) | 0.86 | 0.39 | 0.42 | 27 + 36 | 3 = 3 + 0 (0) + 0 | no | 5.32e-05 | 582 | scone job 3, node B |
| dual bound (6,3) | 1 | 16.35 | 2.8 | 5.2 (Gram-Schmidt at 768 bits: 1.59) | 6.62 | 0.99 | 0.74 | 56 + 46 | 70 = 70 + 0 (0) + 0 | no | 1.77e-18 | 1754 | scone job 3, node B |
| dual bound (6,3) | 2 | 17.36 | 3.2 | 5.6 (Gram-Schmidt at 768 bits: 1.61) | 6.57 | 1.37 | 0.62 | 56 + 46 | 70 = 70 + 0 (0) + 0 | no | 1.77e-18 | 1757 | scone job 3, node B |
| dual bound (6,3) | 3 (median) | 16.39 | 2.8 | 5.2 (Gram-Schmidt at 768 bits: 1.62) | 6.60 | 1.00 | 0.79 | 56 + 46 | 70 = 70 + 0 (0) + 0 | no | 1.77e-18 | 1755 | scone job 3, node B |
| pions N=12 | 1 | 15.79 | 3.9 | 0.4 (exact products modulo primes: 0.26) | 9.29 | 1.71 | 0.49 | 143 + 95 | 12 = 0 + 12 (9) + 0 | no | 1.36e-08 | 2795 | scone job 3, node B |
| pions N=12 | 2 (median) | 15.82 | 4.0 | 0.4 (exact products modulo primes: 0.26) | 9.34 | 1.71 | 0.37 | 143 + 95 | 12 = 0 + 12 (9) + 0 | no | 1.36e-08 | 2795 | scone job 3, node B |
| pions N=12 | 3 | 15.86 | 4.0 | 0.4 (exact products modulo primes: 0.26) | 9.38 | 1.71 | 0.37 | 143 + 95 | 12 = 0 + 12 (9) + 0 | no | 1.36e-08 | 2794 | scone job 3, node B |
| pions N=14 | 1 | 18.94 | 5.1 | 0.5 (exact products modulo primes: 0.34) | 10.74 | 2.07 | 0.53 | 128 + 90 | 6 = 0 + 6 (3) + 0 | no | 1.38e-05 | 3779 | scone job 3, node B |
| pions N=14 | 2 (median) | 18.80 | 5.1 | 0.5 (exact products modulo primes: 0.34) | 10.35 | 2.26 | 0.59 | 128 + 90 | 6 = 0 + 6 (3) + 0 | no | 1.38e-05 | 3774 | scone job 3, node B |
| pions N=14 | 3 | 18.69 | 5.1 | 0.5 (exact products modulo primes: 0.34) | 10.35 | 2.26 | 0.48 | 128 + 90 | 6 = 0 + 6 (3) + 0 | no | 1.38e-05 | 3767 | scone job 3, node B |
| pions N=16 | 1 | 22.38 | 6.3 | 0.7 (exact products modulo primes: 0.47) | 11.65 | 2.87 | 0.86 | 113 + 97 | 0 = 0 + 0 (0) + 0 | no | 2.14e-07 | 4814 | scone job 3, node B |
| pions N=16 | 2 | 22.58 | 6.4 | 0.7 (exact products modulo primes: 0.47) | 11.68 | 2.88 | 0.92 | 113 + 97 | 0 = 0 + 0 (0) + 0 | no | 2.14e-07 | 4834 | scone job 3, node B |
| pions N=16 | 3 (median) | 22.39 | 6.3 | 0.7 (exact products modulo primes: 0.47) | 11.61 | 2.88 | 0.90 | 113 + 97 | 0 = 0 + 0 (0) + 0 | no | 2.14e-07 | 4814 | scone job 3, node B |
| pions N=18 | 1 | 29.69 | 7.9 | 0.9 (exact products modulo primes: 0.63) | 16.12 | 3.59 | 1.18 | 116 + 102 | 8 = 0 + 8 (5) + 0 | no | 1.47e-14 | 6051 | scone job 3, node B |
| pions N=18 | 2 | 30.03 | 8.1 | 0.9 (exact products modulo primes: 0.63) | 16.20 | 3.57 | 1.26 | 116 + 102 | 8 = 0 + 8 (5) + 0 | no | 1.47e-14 | 6072 | scone job 3, node B |
| pions N=18 | 3 (median) | 29.88 | 8.1 | 0.9 (exact products modulo primes: 0.63) | 16.13 | 3.59 | 1.16 | 116 + 102 | 8 = 0 + 8 (5) + 0 | no | 1.47e-14 | 6075 | scone job 3, node B |
| pions N=20 | 1 | 36.47 | 9.6 | 1.2 (exact products modulo primes: 0.82) | 20.08 | 4.35 | 1.24 | 113 + 101 | 7 = 0 + 7 (4) + 0 | no | 4.19e-20 | 7561 | scone job 3, node B |
| pions N=20 | 2 (median) | 35.78 | 9.7 | 1.2 (exact products modulo primes: 0.82) | 19.32 | 4.38 | 1.18 | 113 + 101 | 7 = 0 + 7 (4) + 0 | no | 4.19e-20 | 7558 | scone job 3, node B |
| pions N=20 | 3 | 35.60 | 9.7 | 1.2 (exact products modulo primes: 0.82) | 19.24 | 4.36 | 1.10 | 113 + 101 | 7 = 0 + 7 (4) + 0 | no | 4.19e-20 | 7556 | scone job 3, node B |
| pions N=22 | 1 | 42.71 | 11.4 | 1.7 (exact products modulo primes: 1.22) | 22.99 | 5.27 | 1.35 | 106 + 104 | 6 = 0 + 6 (3) + 0 | no | 1.23e-15 | 8957 | scone job 3, node B |
| pions N=22 | 2 | 42.31 | 11.1 | 1.5 (exact products modulo primes: 1.02) | 23.09 | 5.29 | 1.33 | 106 + 104 | 6 = 0 + 6 (3) + 0 | no | 1.23e-15 | 8962 | scone job 3, node B |
| pions N=22 | 3 (median) | 42.34 | 11.4 | 1.4 (exact products modulo primes: 1.01) | 22.97 | 5.28 | 1.29 | 106 + 104 | 6 = 0 + 6 (3) + 0 | no | 1.23e-15 | 8954 | scone job 3, node B |
| pions N=23 | 1 (median) | 48.12 | 12.3 | 1.9 (exact products modulo primes: 1.39) | 27.13 | 5.68 | 1.11 | 98 + 98 | 10 = 0 + 10 (7) + 0 | no | 4.82e-16 | 9348 | scone job 3, node B |
| pions N=23 | 2 | 51.26 | 13.8 | 1.9 (exact products modulo primes: 1.39) | 26.99 | 7.46 | 1.11 | 98 + 98 | 10 = 0 + 10 (7) + 0 | no | 4.82e-16 | 9348 | scone job 3, node B |
| pions N=23 | 3 | 47.87 | 12.0 | 2.0 (exact products modulo primes: 1.55) | 27.08 | 5.68 | 1.11 | 98 + 98 | 10 = 0 + 10 (7) + 0 | no | 4.82e-16 | 9348 | scone job 3, node B |
| two particles M=32 | 1 | 2.37 | 0.4 | 0.2 (exact products modulo primes: 0.12) | 1.26 | 0.24 | 0.27 | 46 + 23 | 22 = 22 + 0 (0) + 0 | no | 1.10e-17 | 370 | scone job 1, node B |
| two particles M=32 | 2 | 2.56 | 0.5 | 0.2 (exact products modulo primes: 0.12) | 1.24 | 0.33 | 0.29 | 46 + 23 | 22 = 22 + 0 (0) + 0 | no | 1.10e-17 | 367 | scone job 1, node B |
| two particles M=32 | 3 (median) | 2.38 | 0.4 | 0.2 (exact products modulo primes: 0.12) | 1.25 | 0.26 | 0.27 | 46 + 23 | 22 = 22 + 0 (0) + 0 | no | 1.10e-17 | 368 | scone job 1, node B |
| two particles M=64 | 1 | 7.96 | 1.3 | 0.6 (exact products modulo primes: 0.42) | 4.60 | 0.87 | 0.59 | 66 + 25 | 34 = 34 + 0 (0) + 0 | no | 1.05e-11 | 1146 | scone job 1, node B |
| two particles M=64 | 2 (median) | 7.91 | 1.3 | 0.6 (exact products modulo primes: 0.42) | 4.55 | 0.87 | 0.59 | 66 + 25 | 34 = 34 + 0 (0) + 0 | no | 1.05e-11 | 1145 | scone job 1, node B |
| two particles M=64 | 3 | 7.91 | 1.3 | 0.6 (exact products modulo primes: 0.42) | 4.56 | 0.86 | 0.59 | 66 + 25 | 34 = 34 + 0 (0) + 0 | no | 1.05e-11 | 1145 | scone job 1, node B |
| two particles M=128 | 1 | 36.86 | 4.5 | 8.2 (exact products modulo primes: 1.40) | 19.92 | 3.09 | 1.15 | 85 + 27 | 46 = 46 + 0 (0) + 0 | no | 6.01e-08 | 4421 | scone job 1, node B |
| two particles M=128 | 2 (median) | 36.89 | 4.5 | 8.2 (exact products modulo primes: 1.39) | 19.91 | 3.10 | 1.18 | 85 + 27 | 46 = 46 + 0 (0) + 0 | no | 6.01e-08 | 4428 | scone job 1, node B |
| two particles M=128 | 3 | 37.10 | 4.5 | 8.4 (exact products modulo primes: 1.39) | 19.92 | 3.09 | 1.19 | 85 + 27 | 46 = 46 + 0 (0) + 0 | no | 6.01e-08 | 4420 | scone job 1, node B |
| two particles M=256 | 1 (median) | 174.17 | 13.3 | 25.3 (exact products modulo primes: 5.38) | 123.45 | 9.93 | 2.19 | 104 + 31 | 74 = 74 + 0 (0) + 0 | no | 2.29e-05 | 11643 | scone job 4, node B |
| two particles M=256 | 2 | 175.45 | 13.3 | 25.2 (exact products modulo primes: 5.36) | 124.62 | 9.94 | 2.39 | 104 + 31 | 74 = 74 + 0 (0) + 0 | no | 2.29e-05 | 11632 | scone job 4, node B |
| two particles M=256 | 3 | 173.43 | 13.2 | 25.1 (exact products modulo primes: 5.33) | 122.81 | 9.95 | 2.37 | 104 + 31 | 74 = 74 + 0 (0) + 0 | no | 2.29e-05 | 11643 | scone job 4, node B |
| ten-dimensional smaller file | 1 (median) | 18.96 | 4.3 | 3.9 (Gram-Schmidt at 768 bits: 3.70) | 7.14 | 2.98 | 0.64 | 88 + 74 | 1 = 1 + 0 (0) + 0 | no | withheld | 2373 | scone job 2, node G |
| ten-dimensional smaller file | 2 | 18.78 | 4.3 | 3.7 (Gram-Schmidt at 768 bits: 3.52) | 7.16 | 2.88 | 0.74 | 88 + 74 | 1 = 1 + 0 (0) + 0 | no | withheld | 2372 | scone job 2, node G |
| ten-dimensional smaller file | 3 | 19.51 | 4.7 | 3.8 (Gram-Schmidt at 768 bits: 3.55) | 7.13 | 3.27 | 0.61 | 88 + 74 | 1 = 1 + 0 (0) + 0 | no | withheld | 2376 | scone job 2, node G |
| ten-dimensional larger file | 1 | 49.36 | 10.1 | 16.0 (Gram-Schmidt at 768 bits: 15.55) | 14.88 | 7.05 | 1.33 | 87 + 96 | 27 = 23 + 4 (0) + 0 | yes: mp192/dd 0 it 1.01 s (continued: target reached) | withheld | 6036 | scone job 2, node G |
| ten-dimensional larger file | 2 (median) | 49.02 | 10.3 | 16.0 (Gram-Schmidt at 768 bits: 15.58) | 14.50 | 6.82 | 1.40 | 87 + 96 | 27 = 23 + 4 (0) + 0 | yes: mp192/dd 0 it 1.01 s (continued: target reached) | withheld | 6036 | scone job 2, node G |
| ten-dimensional larger file | 3 | 48.96 | 10.1 | 16.1 (Gram-Schmidt at 768 bits: 15.64) | 14.49 | 6.80 | 1.47 | 87 + 96 | 27 = 23 + 4 (0) + 0 | yes: mp192/dd 0 it 1.01 s (continued: target reached) | withheld | 6036 | scone job 2, node G |

The four parts are those of scone's report (`docs/OUTPUT.md`): reading, the change of variables
and the rest of the preparation, the iterations with the certificate, and the final check of y
against the input file. They leave out the start and the end of the process, which is why they
add up to a little less than the wall time (column rest). The change of variables took one of
its two routes (`docs/HOW_IT_WORKS.md`): exact products modulo primes, or Gram-Schmidt at
`--prec` bits. The ladder (`--work`) went beyond its first entry in one row only, the larger
ten-dimensional file, where its second entry reached the target without a further iteration.
Every run ended certified, and its bound agreed with the reference value of its file; the three runs of a row wrote the same y.txt.

### The parts of each row of scone: the medians of its three runs (added for this release)

For each row, the median over its three runs of each part of the report (the columns of the table
above), the iterations, the same in the three runs, and the whole command, the time of Table 1.
The medians are taken part by part, so the parts of one row can come from different runs; they
leave out the start and the end of the process, and add up to a little less than the whole
command. Computed from `docs/benchmarks/runs_scone.tsv`.

| row | unknowns | iterations (centring + path) | reading (s) | preconditioning (s) | iterations (s) | final checks (s) | whole command (s) |
|---|---|---|---|---|---|---|---|
| single scalar N=8 | 131 | 37 + 39 | 0.5 | 0.2 | 0.82 | 0.33 | 2.18 |
| single scalar N=10 | 205 | 40 + 36 | 0.7 | 0.3 | 1.20 | 0.45 | 3.06 |
| single scalar N=12 | 295 | 45 + 38 | 1.2 | 0.7 | 1.93 | 0.77 | 5.05 |
| single scalar N=14 | 401 | 55 + 40 | 1.8 | 1.0 | 3.62 | 1.28 | 8.37 |
| single scalar N=16 | 523 | 60 + 38 | 2.7 | 1.4 | 5.81 | 1.83 | 12.6 |
| single scalar N=18 | 661 | 74 + 40 | 3.7 | 2.0 | 9.81 | 2.62 | 19.0 |
| single scalar N=20 | 815 | 67 + 44 | 4.8 | 2.7 | 14.18 | 3.58 | 26.5 |
| dual bound (0,0) | 61 | 14 + 30 | 0.5 | 0.1 | 0.42 | 0.15 | 1.34 |
| dual bound (0,1) | 65 | 17 + 29 | 0.6 | 0.1 | 0.44 | 0.16 | 1.42 |
| dual bound (2,1) | 124 | 27 + 36 | 1.1 | 0.1 | 0.86 | 0.39 | 2.87 |
| dual bound (6,3) | 240 | 56 + 46 | 2.8 | 5.2 | 6.60 | 1.00 | 16.4 |
| pions N=12 | 129 | 143 + 95 | 4.0 | 0.4 | 9.34 | 1.71 | 15.8 |
| pions N=14 | 171 | 128 + 90 | 5.1 | 0.5 | 10.35 | 2.26 | 18.8 |
| pions N=16 | 219 | 113 + 97 | 6.3 | 0.7 | 11.65 | 2.88 | 22.4 |
| pions N=18 | 273 | 116 + 102 | 8.1 | 0.9 | 16.13 | 3.59 | 29.9 |
| pions N=20 | 333 | 113 + 101 | 9.7 | 1.2 | 19.32 | 4.36 | 35.8 |
| pions N=22 | 399 | 106 + 104 | 11.4 | 1.5 | 22.99 | 5.28 | 42.3 |
| pions N=23 | 434 | 98 + 98 | 12.3 | 1.9 | 27.08 | 5.68 | 48.1 |
| two particles M=32 | 158 | 46 + 23 | 0.4 | 0.2 | 1.25 | 0.26 | 2.38 |
| two particles M=64 | 318 | 66 + 25 | 1.3 | 0.6 | 4.56 | 0.87 | 7.91 |
| two particles M=128 | 638 | 85 + 27 | 4.5 | 8.2 | 19.92 | 3.09 | 36.9 |
| two particles M=256 | 1278 | 104 + 31 | 13.3 | 25.2 | 123.45 | 9.94 | 174.2 |
| ten-dimensional smaller file | 113 | 88 + 74 | 4.3 | 3.8 | 7.14 | 2.98 | 19.0 |
| ten-dimensional larger file | 277 | 87 + 96 | 10.1 | 16.0 | 14.50 | 6.82 | 49.0 |

### Beside the 24 problems: the exact objective of the dual bound (added for this release)

One variant of the dual bound at (6,3) was timed as a harder test, the *exact objective*: there the
values of the auxiliary functions of the dual formulation (arXiv:2106.10257) at the 500 energies
are unknowns of their own, which makes a larger problem, of 2088 unknowns. Its optimum is not a
rigorous bound. It is not a row of Table 1, and its runs are not in `docs/benchmarks/`: they come
from the results files of the timing jobs of scone 0.1.0 and of the first search of SDPB.

| solver | setting | runs (s) | time (s) | iterations | parts (s), medians of the three runs |
|---|---|---|---|---|---|
| scone 0.1.0 | default options (gap 1e-12), 64 threads; scone job 7 and scone job 9, on node B and node G | 1206.5, 1199.2, 1199.7 | 1199.7 | 93 + 52 (centring + path) | reading 17.2, preconditioning 44.2, iterations 1127.4, final checks 6.59 |
| scone 0.1.0, best setting | `--work dd,mp256 --ortho gs` (below, "The best settings of scone") | 884.2, 881.3, 877.5 | 881.3 | | |
| SDPB | 640 bits, gap 1e-13, error thresholds 1e-13, initial matrix scales 1e40, maxComplementarity 1e300; 64 processes, one job of the first search, on node C | one run: conversion 3.3 + solve 1714.8 | 1718.1 | 277 | |

scone certifies it in 1199.7 s, most of them spent in iterations beyond double-double (the entries
of `--work` after the first). The ratio to SDPB, 1718.1 s over 1199.7 s, is 1.4. It is not like for
like: the two solvers were not asked for the same accuracy (SDPB, held to its error thresholds of
1e-13, ended at a duality gap of 4.6e-14; scone was asked for 1e-12), and SDPB's time is one run.

### Every SDPB run at the setting of Table 1 (and the pions as written)

Seconds of wall time of the whole commands (container start included). The printed time of a row is its conversion plus the median of the solves marked "yes" at the setting "Table 1" (docs/benchmarks/table1.tsv); where the solves of a row come from two jobs, its conversion is the median of the conversions of those jobs. The conversion reads the matrix file cut beforehand into parts, or the single file; the cut (its seconds in brackets) is not timed. before / timing pass: seconds before SDPB's timing pass and of the pass, from SDPB's own time stamps (inside the solve).

| row | setting | in the median | job, node | bits asked | bits run | conversion (input) | solve | conversion + solve | iterations | before / timing pass | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|
| single scalar N=8 | Table 1 | yes | SDPB job 27, node A | 320 | 320 | 1.6 (from 64 parts; cut beforehand in 3.6 s, not timed) | 49.6 | 51.2 | 160 | 0 / 2 | found primal-dual optimal solution |
| single scalar N=8 | Table 1 | yes | SDPB job 27, node A | 320 | 320 | 1.6 (from 64 parts; cut beforehand in 3.6 s, not timed) | 48.9 | 50.5 | 160 | 0 / 2 | found primal-dual optimal solution |
| single scalar N=8 | Table 1 | yes | SDPB job 27, node A | 320 | 320 | 1.6 (from 64 parts; cut beforehand in 3.6 s, not timed) | 50.4 | 52.0 | 160 | 1 / 1 | found primal-dual optimal solution |
| single scalar N=10 | Table 1 | yes | SDPB job 27, node A | 384 | 384 | 1.7 (from 64 parts; cut beforehand in 4.8 s, not timed) | 71.5 | 73.2 | 160 | 0 / 2 | found primal-dual optimal solution |
| single scalar N=10 | Table 1 | yes | SDPB job 27, node A | 384 | 384 | 1.7 (from 64 parts; cut beforehand in 4.8 s, not timed) | 68.1 | 69.8 | 160 | 0 / 2 | found primal-dual optimal solution |
| single scalar N=10 | Table 1 | yes | SDPB job 27, node A | 384 | 384 | 1.7 (from 64 parts; cut beforehand in 4.8 s, not timed) | 70.3 | 72.0 | 160 | 0 / 2 | found primal-dual optimal solution |
| single scalar N=12 | Table 1 | yes | SDPB job 32, node A | 600 | 640 | 2.0 (from 64 parts; cut beforehand in 8.8 s, not timed) | 128.3 | 130.3 | 161 | 0 / 3 | found primal-dual optimal solution |
| single scalar N=12 | Table 1 | yes | SDPB job 32, node A | 600 | 640 | 2.0 (from 64 parts; cut beforehand in 8.8 s, not timed) | 133.2 | 135.2 | 161 | 0 / 4 | found primal-dual optimal solution |
| single scalar N=12 | Table 1 | yes | SDPB job 32, node A | 600 | 640 | 2.0 (from 64 parts; cut beforehand in 8.8 s, not timed) | 128.9 | 130.9 | 161 | 0 / 3 | found primal-dual optimal solution |
| single scalar N=12 | Table 1 | yes | SDPB job 27, node A | 600 | 640 | 2.0 (from 64 parts; cut beforehand in 8.8 s, not timed) | 132.4 | 134.4 | 161 | 0 / 3 | found primal-dual optimal solution |
| single scalar N=12 | Table 1 | yes | SDPB job 27, node A | 600 | 640 | 2.0 (from 64 parts; cut beforehand in 8.8 s, not timed) | 127.3 | 129.3 | 161 | 0 / 4 | found primal-dual optimal solution |
| single scalar N=12 | Table 1 | yes | SDPB job 27, node A | 600 | 640 | 2.0 (from 64 parts; cut beforehand in 8.8 s, not timed) | 132.9 | 134.9 | 161 | 0 / 3 | found primal-dual optimal solution |
| single scalar N=14 | Table 1 | yes | SDPB job 31, node C | 600 | 640 | 2.5 (from 64 parts; cut beforehand in 14.2 s, not timed) | 205.0 | 207.5 | 164 | 0 / 5 | found primal-dual optimal solution |
| single scalar N=14 | Table 1 | yes | SDPB job 31, node C | 600 | 640 | 2.5 (from 64 parts; cut beforehand in 14.2 s, not timed) | 206.1 | 208.6 | 164 | 0 / 5 | found primal-dual optimal solution |
| single scalar N=14 | Table 1 | yes | SDPB job 31, node C | 600 | 640 | 2.5 (from 64 parts; cut beforehand in 14.2 s, not timed) | 205.3 | 207.8 | 164 | 0 / 5 | found primal-dual optimal solution |
| single scalar N=14 | Table 1 | yes | SDPB job 30, node F | 600 | 640 | 2.5 (from 64 parts; cut beforehand in 14.1 s, not timed) | 203.3 | 205.8 | 164 | 0 / 5 | found primal-dual optimal solution |
| single scalar N=14 | Table 1 | no: not counted: uneven pace: 20 iterations took 32 s, median 24 s | SDPB job 30, node F | 600 | 640 | 2.5 (from 64 parts; cut beforehand in 14.1 s, not timed) | 211.9 | 214.4 | 164 | 0 / 5 | found primal-dual optimal solution |
| single scalar N=14 | Table 1 | yes | SDPB job 30, node F | 600 | 640 | 2.5 (from 64 parts; cut beforehand in 14.1 s, not timed) | 202.5 | 205.0 | 164 | 1 / 4 | found primal-dual optimal solution |
| single scalar N=16 | Table 1 | yes | SDPB job 28, node B | 600 | 640 | 3.0 (from 64 parts; cut beforehand in 21.2 s, not timed) | 303.6 | 306.6 | 170 | 1 / 7 | found primal-dual optimal solution |
| single scalar N=16 | Table 1 | yes | SDPB job 28, node B | 600 | 640 | 3.0 (from 64 parts; cut beforehand in 21.2 s, not timed) | 305.4 | 308.4 | 170 | 0 / 7 | found primal-dual optimal solution |
| single scalar N=16 | Table 1 | yes | SDPB job 28, node B | 600 | 640 | 3.0 (from 64 parts; cut beforehand in 21.2 s, not timed) | 303.6 | 306.6 | 170 | 0 / 7 | found primal-dual optimal solution |
| single scalar N=18 | Table 1 | yes | SDPB job 30, node F | 600 | 640 | 3.6 (from 64 parts; cut beforehand in 29.8 s, not timed) | 427.9 | 431.5 | 171 | 1 / 9 | found primal-dual optimal solution |
| single scalar N=18 | Table 1 | yes | SDPB job 30, node F | 600 | 640 | 3.6 (from 64 parts; cut beforehand in 29.8 s, not timed) | 428.6 | 432.2 | 171 | 1 / 9 | found primal-dual optimal solution |
| single scalar N=18 | Table 1 | yes | SDPB job 30, node F | 600 | 640 | 3.6 (from 64 parts; cut beforehand in 29.8 s, not timed) | 429.8 | 433.4 | 171 | 1 / 9 | found primal-dual optimal solution |
| single scalar N=20 | Table 1 | yes | SDPB job 28, node B | 600 | 640 | 4.6 (from 64 parts; cut beforehand in 40.8 s, not timed) | 615.4 | 620.0 | 176 | 1 / 13 | found primal-dual optimal solution |
| single scalar N=20 | Table 1 | yes | SDPB job 28, node B | 600 | 640 | 4.6 (from 64 parts; cut beforehand in 40.8 s, not timed) | 616.7 | 621.3 | 176 | 0 / 13 | found primal-dual optimal solution |
| single scalar N=20 | Table 1 | yes | SDPB job 28, node B | 600 | 640 | 4.6 (from 64 parts; cut beforehand in 40.8 s, not timed) | 616.8 | 621.4 | 176 | 0 / 13 | found primal-dual optimal solution |
| dual bound (0,0) | Table 1 | yes | SDPB job 02, node D | 128 | 128 | 1.6 (from 64 parts; cut beforehand in 1.0 s, not timed) | 30.5 | 32.1 | 160 | 0 / 1 | found primal-dual optimal solution |
| dual bound (0,0) | Table 1 | yes | SDPB job 02, node D | 128 | 128 | 1.6 (from 64 parts; cut beforehand in 1.0 s, not timed) | 29.8 | 31.4 | 160 | 0 / 1 | found primal-dual optimal solution |
| dual bound (0,0) | Table 1 | yes | SDPB job 02, node D | 128 | 128 | 1.6 (from 64 parts; cut beforehand in 1.0 s, not timed) | 29.7 | 31.3 | 160 | 0 / 1 | found primal-dual optimal solution |
| dual bound (0,1) | Table 1 | yes | SDPB job 02, node D | 128 | 128 | 1.6 (from 64 parts; cut beforehand in 1.1 s, not timed) | 29.9 | 31.5 | 162 | 0 / 1 | found primal-dual optimal solution |
| dual bound (0,1) | Table 1 | yes | SDPB job 02, node D | 128 | 128 | 1.6 (from 64 parts; cut beforehand in 1.1 s, not timed) | 30.3 | 31.9 | 162 | 0 / 1 | found primal-dual optimal solution |
| dual bound (0,1) | Table 1 | yes | SDPB job 02, node D | 128 | 128 | 1.6 (from 64 parts; cut beforehand in 1.1 s, not timed) | 29.8 | 31.4 | 162 | 1 / 1 | found primal-dual optimal solution |
| dual bound (2,1) | Table 1 | yes | SDPB job 02, node D | 128 | 128 | 1.6 (from 64 parts; cut beforehand in 2.3 s, not timed) | 55.1 | 56.7 | 176 | 0 / 2 | found primal-dual optimal solution |
| dual bound (2,1) | Table 1 | yes | SDPB job 02, node D | 128 | 128 | 1.6 (from 64 parts; cut beforehand in 2.3 s, not timed) | 55.3 | 56.9 | 176 | 1 / 1 | found primal-dual optimal solution |
| dual bound (2,1) | Table 1 | yes | SDPB job 02, node D | 128 | 128 | 1.6 (from 64 parts; cut beforehand in 2.3 s, not timed) | 55.2 | 56.8 | 176 | 0 / 2 | found primal-dual optimal solution |
| dual bound (6,3) | Table 1 | yes | SDPB job 02, node D | 192 | 192 | 1.9 (from 64 parts; cut beforehand in 5.6 s, not timed) | 107.2 | 109.1 | 189 | 0 / 3 | found primal-dual optimal solution |
| dual bound (6,3) | Table 1 | yes | SDPB job 02, node D | 192 | 192 | 1.9 (from 64 parts; cut beforehand in 5.6 s, not timed) | 106.6 | 108.5 | 189 | 1 / 2 | found primal-dual optimal solution |
| dual bound (6,3) | Table 1 | yes | SDPB job 02, node D | 192 | 192 | 1.9 (from 64 parts; cut beforehand in 5.6 s, not timed) | 105.9 | 107.8 | 189 | 1 / 2 | found primal-dual optimal solution |
| dual bound (6,3) | Table 1 | no: a later repeat at this setting | SDPB job 03, node E | 192 | 192 | 1.8 (from 64 parts; cut beforehand in 5.7 s, not timed) | 106.7 | 108.5 | 189 | 0 / 3 | found primal-dual optimal solution |
| dual bound (6,3) | Table 1 | no: a later repeat at this setting | SDPB job 03, node E | 192 | 192 | 1.8 (from 64 parts; cut beforehand in 5.7 s, not timed) | 107.0 | 108.8 | 189 | 0 / 3 | found primal-dual optimal solution |
| dual bound (6,3) | Table 1 | no: a later repeat at this setting | SDPB job 03, node E | 192 | 192 | 1.8 (from 64 parts; cut beforehand in 5.7 s, not timed) | 107.6 | 109.4 | 189 | 1 / 2 | found primal-dual optimal solution |
| dual bound (6,3) | Table 1 | no: a later repeat at this setting | SDPB job 04, node I | 192 | 192 | 1.9 (from 64 parts; cut beforehand in 5.8 s, not timed) | 108.4 | 110.3 | 189 | 0 / 2 | found primal-dual optimal solution |
| dual bound (6,3) | Table 1 | no: a later repeat at this setting, with the MPI processes bound one per core | SDPB job 04, node I | 192 | 192 | 1.9 (from 64 parts; cut beforehand in 5.8 s, not timed) | 104.6 | 106.5 | 189 | 1 / 2 | found primal-dual optimal solution |
| pions N=12 | Table 1 | yes | SDPB job 05, node A | 192 | 192 | 3.1 (from 64 parts; cut beforehand in 6.4 s, not timed) | 188.8 | 191.9 | 235 | 1 / 4 | found primal-dual optimal solution |
| pions N=12 | Table 1 | yes | SDPB job 06, node B | 192 | 192 | 3.1 (from 64 parts; cut beforehand in 7.0 s, not timed) | 188.6 | 191.7 | 235 | 1 / 3 | found primal-dual optimal solution |
| pions N=12 | Table 1 | yes | SDPB job 06, node B | 192 | 192 | 3.1 (from 64 parts; cut beforehand in 7.0 s, not timed) | 190.5 | 193.6 | 235 | 1 / 3 | found primal-dual optimal solution |
| pions N=12 | Table 1 | yes | SDPB job 06, node B | 192 | 192 | 3.1 (from 64 parts; cut beforehand in 7.0 s, not timed) | 187.8 | 190.9 | 235 | 0 / 4 | found primal-dual optimal solution |
| pions N=12 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 13, node C | 448 | 448 | 3.4 (from 64 parts; cut beforehand in 9.0 s, not timed) | 305.2 | 308.6 | 239 | 1 / 5 | found primal-dual optimal solution |
| pions N=12 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 20, node D | 448 | 448 | 3.4 (from 64 parts; cut beforehand in 7.4 s, not timed) | 305.4 | 308.8 | 239 | 1 / 6 | found primal-dual optimal solution |
| pions N=12 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 20, node D | 448 | 448 | 3.4 (from 64 parts; cut beforehand in 7.4 s, not timed) | 301.1 | 304.5 | 239 | 1 / 5 | found primal-dual optimal solution |
| pions N=14 | Table 1 | yes | SDPB job 07, node A | 192 | 192 | 3.6 (from 64 parts; cut beforehand in 9.8 s, not timed) | 220.6 | 224.2 | 228 | 0 / 5 | found primal-dual optimal solution |
| pions N=14 | Table 1 | yes | SDPB job 07, node A | 192 | 192 | 3.6 (from 64 parts; cut beforehand in 9.8 s, not timed) | 223.4 | 227.0 | 228 | 1 / 5 | found primal-dual optimal solution |
| pions N=14 | Table 1 | yes | SDPB job 07, node A | 192 | 192 | 3.6 (from 64 parts; cut beforehand in 9.8 s, not timed) | 223.9 | 227.5 | 228 | 1 / 4 | found primal-dual optimal solution |
| pions N=14 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 15, node I | 448 | 448 | 3.9 (from 64 parts; cut beforehand in 9.2 s, not timed) | 354.0 | 357.9 | 234 | 0 / 8 | found primal-dual optimal solution |
| pions N=14 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 21, node D | 448 | 448 | 4.0 (from 64 parts; cut beforehand in 9.0 s, not timed) | 357.3 | 361.3 | 234 | 1 / 7 | found primal-dual optimal solution |
| pions N=14 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 21, node D | 448 | 448 | 4.0 (from 64 parts; cut beforehand in 9.0 s, not timed) | 357.3 | 361.3 | 234 | 1 / 9 | found primal-dual optimal solution |
| pions N=16 | Table 1 | yes | SDPB job 08, node B | 192 | 192 | 4.1 (from 64 parts; cut beforehand in 13.0 s, not timed) | 269.0 | 273.1 | 230 | 0 / 6 | found primal-dual optimal solution |
| pions N=16 | Table 1 | yes | SDPB job 08, node B | 192 | 192 | 4.1 (from 64 parts; cut beforehand in 13.0 s, not timed) | 269.3 | 273.4 | 230 | 1 / 5 | found primal-dual optimal solution |
| pions N=16 | Table 1 | yes | SDPB job 08, node B | 192 | 192 | 4.1 (from 64 parts; cut beforehand in 13.0 s, not timed) | 269.6 | 273.7 | 230 | 0 / 6 | found primal-dual optimal solution |
| pions N=16 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 16, node I | 448 | 448 | 4.5 (from 64 parts; cut beforehand in 12.0 s, not timed) | 432.2 | 436.7 | 236 | 1 / 9 | found primal-dual optimal solution |
| pions N=16 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 22, node D | 448 | 448 | 4.4 (from 64 parts; cut beforehand in 11.7 s, not timed) | 440.7 | 445.1 | 236 | 1 / 13 | found primal-dual optimal solution |
| pions N=16 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 22, node D | 448 | 448 | 4.4 (from 64 parts; cut beforehand in 11.7 s, not timed) | 434.5 | 438.9 | 236 | 1 / 10 | found primal-dual optimal solution |
| pions N=18 | Table 1 | yes | SDPB job 12, node F | 192 | 192 | 4.8 (from 64 parts; cut beforehand in 14.3 s, not timed) | 324.0 | 328.8 | 232 | 1 / 6 | found primal-dual optimal solution |
| pions N=18 | Table 1 | yes | SDPB job 12, node F | 192 | 192 | 4.8 (from 64 parts; cut beforehand in 14.3 s, not timed) | 330.7 | 335.5 | 232 | 0 / 7 | found primal-dual optimal solution |
| pions N=18 | Table 1 | yes | SDPB job 12, node F | 192 | 192 | 4.8 (from 64 parts; cut beforehand in 14.3 s, not timed) | 326.0 | 330.8 | 232 | 0 / 6 | found primal-dual optimal solution |
| pions N=18 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 17, node I | 448 | 448 | 5.1 (from 64 parts; cut beforehand in 21.3 s, not timed) | 527.2 | 532.3 | 238 | 1 / 10 | found primal-dual optimal solution |
| pions N=18 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 24, node D | 448 | 448 | 5.1 (from 64 parts; cut beforehand in 13.9 s, not timed) | 529.8 | 534.9 | 238 | 0 / 10 | found primal-dual optimal solution |
| pions N=18 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 24, node D | 448 | 448 | 5.1 (from 64 parts; cut beforehand in 13.9 s, not timed) | 532.2 | 537.3 | 238 | 0 / 10 | found primal-dual optimal solution |
| pions N=20 | Table 1 | yes | SDPB job 10, node E | 192 | 192 | 5.4 (from 64 parts; cut beforehand in 18.6 s, not timed) | 384.2 | 389.6 | 234 | 0 / 8 | found primal-dual optimal solution |
| pions N=20 | Table 1 | yes | SDPB job 10, node E | 192 | 192 | 5.4 (from 64 parts; cut beforehand in 18.6 s, not timed) | 388.9 | 394.3 | 234 | 1 / 7 | found primal-dual optimal solution |
| pions N=20 | Table 1 | yes | SDPB job 10, node E | 192 | 192 | 5.4 (from 64 parts; cut beforehand in 18.6 s, not timed) | 387.9 | 393.3 | 234 | 1 / 7 | found primal-dual optimal solution |
| pions N=20 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 18, node D | 448 | 448 | 5.6 (from 64 parts; cut beforehand in 29.7 s, not timed) | 631.9 | 637.5 | 242 | 1 / 12 | found primal-dual optimal solution |
| pions N=20 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 25, node D | 448 | 448 | 5.7 (from 64 parts; cut beforehand in 17.2 s, not timed) | 638.0 | 643.7 | 242 | 1 / 14 | found primal-dual optimal solution |
| pions N=20 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 25, node D | 448 | 448 | 5.7 (from 64 parts; cut beforehand in 17.2 s, not timed) | 639.6 | 645.3 | 242 | 1 / 16 | found primal-dual optimal solution |
| pions N=22 | Table 1 | yes | SDPB job 11, node B | 192 | 192 | 6.0 (from 64 parts; cut beforehand in 25.2 s, not timed) | 458.3 | 464.3 | 233 | 1 / 8 | found primal-dual optimal solution |
| pions N=22 | Table 1 | yes | SDPB job 11, node B | 192 | 192 | 6.0 (from 64 parts; cut beforehand in 25.2 s, not timed) | 458.3 | 464.3 | 233 | 0 / 9 | found primal-dual optimal solution |
| pions N=22 | Table 1 | yes | SDPB job 11, node B | 192 | 192 | 6.0 (from 64 parts; cut beforehand in 25.2 s, not timed) | 458.1 | 464.1 | 233 | 1 / 8 | found primal-dual optimal solution |
| pions N=22 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 19, node D | 448 | 448 | 6.4 (from 64 parts; cut beforehand in 27.4 s, not timed) | 761.8 | 768.2 | 242 | 0 / 18 | found primal-dual optimal solution |
| pions N=22 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 26, node D | 448 | 448 | 6.4 (from 64 parts; cut beforehand in 27.3 s, not timed) | 761.9 | 768.3 | 242 | 1 / 21 | found primal-dual optimal solution |
| pions N=22 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 26, node D | 448 | 448 | 6.4 (from 64 parts; cut beforehand in 27.3 s, not timed) | 763.3 | 769.7 | 242 | 1 / 15 | found primal-dual optimal solution |
| pions N=23 | Table 1 | yes | SDPB job 09, node I | 192 | 192 | 6.4 (from 64 parts; cut beforehand in 25.7 s, not timed) | 500.4 | 506.8 | 232 | 1 / 9 | found primal-dual optimal solution |
| pions N=23 | Table 1 | yes | SDPB job 09, node I | 192 | 192 | 6.4 (from 64 parts; cut beforehand in 25.7 s, not timed) | 505.6 | 512.0 | 232 | 1 / 9 | found primal-dual optimal solution |
| pions N=23 | Table 1 | yes | SDPB job 09, node I | 192 | 192 | 6.4 (from 64 parts; cut beforehand in 25.7 s, not timed) | 500.1 | 506.5 | 232 | 1 / 9 | found primal-dual optimal solution |
| pions N=23 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 14, node C | 448 | 448 | 7.0 (from 64 parts; cut beforehand in 27.3 s, not timed) | 754.2 | 761.2 | 238 | 0 / 13 | found primal-dual optimal solution |
| pions N=23 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 23, node D | 448 | 448 | 6.9 (from 64 parts; cut beforehand in 24.4 s, not timed) | 753.6 | 760.5 | 238 | 0 / 14 | found primal-dual optimal solution |
| pions N=23 | A, 448 bits | no: the file as written (A), not the input of Table 1; it enters the time of A (docs/BENCHMARKS.md, section 2) | SDPB job 23, node D | 448 | 448 | 6.9 (from 64 parts; cut beforehand in 24.4 s, not timed) | 754.6 | 761.5 | 238 | 1 / 14 | found primal-dual optimal solution |
| two particles M=32 | Table 1 | yes | SDPB job 27, node A | 192 | 192 | 1.3 (from 64 parts; cut beforehand in 3.3 s, not timed) | 33.0 | 34.3 | 137 | 0 / 1 | found primal-dual optimal solution |
| two particles M=32 | Table 1 | yes | SDPB job 27, node A | 192 | 192 | 1.3 (from 64 parts; cut beforehand in 3.3 s, not timed) | 32.8 | 34.1 | 137 | 0 / 1 | found primal-dual optimal solution |
| two particles M=32 | Table 1 | yes | SDPB job 27, node A | 192 | 192 | 1.3 (from 64 parts; cut beforehand in 3.3 s, not timed) | 33.1 | 34.4 | 137 | 0 / 1 | found primal-dual optimal solution |
| two particles M=64 | Table 1 | yes | SDPB job 32, node A | 192 | 192 | 1.8 (from 64 parts; cut beforehand in 11.5 s, not timed) | 79.9 | 81.7 | 139 | 0 / 2 | found primal-dual optimal solution |
| two particles M=64 | Table 1 | yes | SDPB job 32, node A | 192 | 192 | 1.8 (from 64 parts; cut beforehand in 11.5 s, not timed) | 82.5 | 84.3 | 139 | 0 / 3 | found primal-dual optimal solution |
| two particles M=64 | Table 1 | yes | SDPB job 32, node A | 192 | 192 | 1.8 (from 64 parts; cut beforehand in 11.5 s, not timed) | 81.0 | 82.8 | 139 | 0 / 2 | found primal-dual optimal solution |
| two particles M=64 | Table 1 | yes | SDPB job 27, node A | 192 | 192 | 1.7 (from 64 parts; cut beforehand in 11.8 s, not timed) | 82.5 | 84.2 | 139 | 0 / 2 | found primal-dual optimal solution |
| two particles M=64 | Table 1 | yes | SDPB job 27, node A | 192 | 192 | 1.7 (from 64 parts; cut beforehand in 11.8 s, not timed) | 80.8 | 82.5 | 139 | 0 / 2 | found primal-dual optimal solution |
| two particles M=64 | Table 1 | yes | SDPB job 27, node A | 192 | 192 | 1.7 (from 64 parts; cut beforehand in 11.8 s, not timed) | 82.6 | 84.3 | 139 | 0 / 2 | found primal-dual optimal solution |
| two particles M=128 | Table 1 | yes | SDPB job 29, node I | 192 | 192 | 3.1 (from 64 parts; cut beforehand in 38.8 s, not timed) | 239.1 | 242.2 | 139 | 1 / 6 | found primal-dual optimal solution |
| two particles M=128 | Table 1 | yes | SDPB job 29, node I | 192 | 192 | 3.1 (from 64 parts; cut beforehand in 38.8 s, not timed) | 237.7 | 240.8 | 139 | 0 / 7 | found primal-dual optimal solution |
| two particles M=128 | Table 1 | yes | SDPB job 29, node I | 192 | 192 | 3.1 (from 64 parts; cut beforehand in 38.8 s, not timed) | 240.4 | 243.5 | 139 | 0 / 7 | found primal-dual optimal solution |
| two particles M=256 | Table 1 | yes | SDPB job 27, node A | 192 | 192 | 7.0 (from 64 parts; cut beforehand in 125.2 s, not timed) | 782.2 | 789.2 | 148 | 1 / 19 | found primal-dual optimal solution |
| two particles M=256 | Table 1 | yes | SDPB job 27, node A | 192 | 192 | 7.0 (from 64 parts; cut beforehand in 125.2 s, not timed) | 775.5 | 782.5 | 148 | 0 / 20 | found primal-dual optimal solution |
| two particles M=256 | Table 1 | yes | SDPB job 27, node A | 192 | 192 | 7.0 (from 64 parts; cut beforehand in 125.2 s, not timed) | 767.3 | 774.3 | 148 | 1 / 18 | found primal-dual optimal solution |
| ten-dimensional smaller file | Table 1 | yes | SDPB job 01, node H | 640 | 640 | 26.7 (from the single file) | 298.3 | 325.0 | 443 | 1 / 3 | found primal-dual optimal solution |
| ten-dimensional smaller file | Table 1 | no: repeat in the same job (the printed time uses the first solve only) | SDPB job 01, node H | 640 | 640 | 26.7 (from the single file) | 300.8 | 327.5 | 443 | 1 / 3 | found primal-dual optimal solution |
| ten-dimensional smaller file | Table 1 | no: a repeat of the second search, not the run that the paper quotes | SDPB job 31, node C | 640 | 640 | 28.4 (from the single file) | 302.6 | 331.0 | 443 | 0 / 3 | found primal-dual optimal solution |
| ten-dimensional smaller file | Table 1 | no: a repeat of the second search, not the run that the paper quotes | SDPB job 28, node B | 640 | 640 | 27.0 (from the single file) | 294.6 | 321.6 | 443 | 0 / 3 | found primal-dual optimal solution |
| ten-dimensional smaller file | Table 1 | no: a repeat of the second search, not the run that the paper quotes | SDPB job 33, node I | 640 | 640 | 4.1 (from 64 parts; cut beforehand in 16.3 s, not timed) | 298.0 | 302.1 | 443 | 0 / 3 | found primal-dual optimal solution |
| ten-dimensional larger file | Table 1 | yes | SDPB job 29, node I | 640 | 640 | 63.6 (from the single file) | 563.8 | 627.4 | 380 | 1 / 6 | found primal-dual optimal solution |
| ten-dimensional larger file | Table 1 | yes | SDPB job 29, node I | 640 | 640 | 63.6 (from the single file) | 562.4 | 626.0 | 380 | 0 / 7 | found primal-dual optimal solution |
| ten-dimensional larger file | Table 1 | yes | SDPB job 29, node I | 640 | 640 | 63.6 (from the single file) | 565.1 | 628.7 | 380 | 1 / 6 | found primal-dual optimal solution |
| ten-dimensional larger file | Table 1 | no: conversion from 64 parts (second job) | SDPB job 34, node A | 640 | 640 | 7.5 (from 64 parts; cut beforehand in 34.0 s, not timed) | 547.5 | 555.0 | 380 | 0 / 7 | found primal-dual optimal solution |
| ten-dimensional larger file | Table 1 | no: conversion from 64 parts (second job) | SDPB job 34, node A | 640 | 640 | 7.5 (from 64 parts; cut beforehand in 34.0 s, not timed) | 547.1 | 554.6 | 380 | 0 / 6 | found primal-dual optimal solution |
| ten-dimensional larger file | Table 1 | no: conversion from 64 parts (second job) | SDPB job 34, node A | 640 | 640 | 7.5 (from 64 parts; cut beforehand in 34.0 s, not timed) | 543.6 | 551.1 | 380 | 1 / 6 | found primal-dual optimal solution |

Conversions in a job of Table 1 that no solve of this table used: ten-dimensional smaller file: in SDPB job 28, a job of other rows of Table 1, after its solves of this file, a conversion from 64 parts of 4.0 s (the cut beforehand: 13.7 s); ten-dimensional smaller file: in SDPB job 31, a job of other rows of Table 1, after its solves of this file, a conversion from 64 parts of 4.3 s (the cut beforehand: 13.9 s); ten-dimensional larger file: in SDPB job 29, the job of Table 1, after its solves, a conversion from 64 parts of 7.9 s (the cut beforehand: 33.3 s).

Every run in a median ended with SDPB's verdict `found primal-dual optimal solution`. The runs
marked "no" enter no printed time of Table 1; the column says why. The runs of the pion files as
written (setting "A") form the times of A in section 2, and no time of Table 1. In the
ten-dimensional rows the conversion from the single file took 26.7 s and
63.6 s. From 64 parts the conversion took 4.0 to 4.3 s for the smaller
file, in other jobs, and for the larger file 7.9 s in the job of Table 1 itself,
after its solves, and 7.5 s in another job. The cut into parts that these conversions
need, which is not timed, took 13.7 to 16.3 s for the smaller file and 33.3 s for the
larger one in the job of Table 1 (34.0 s in the other job).

### How repeatable the times are: the spread of the runs behind each printed time

scone: its three runs over their median. SDPB: the solves in the median over the median solve (the conversion is one run per job). One solve for the smaller ten-dimensional file.

| row | scone min / median | scone max / median | SDPB solves | SDPB min / median | SDPB max / median |
|---|---|---|---|---|---|
| single scalar N=8 | 0.995 | 1.007 | 3 | 0.986 | 1.016 |
| single scalar N=10 | 0.998 | 1.013 | 3 | 0.969 | 1.017 |
| single scalar N=12 | 0.992 | 1.006 | 6 | 0.974 | 1.020 |
| single scalar N=14 | 0.994 | 1.001 | 5 | 0.988 | 1.005 |
| single scalar N=16 | 0.998 | 1.121 | 3 | 1.000 | 1.006 |
| single scalar N=18 | 0.993 | 1.102 | 3 | 0.998 | 1.003 |
| single scalar N=20 | 0.992 | 1.002 | 3 | 0.998 | 1.000 |
| dual bound (0,0) | 0.989 | 1.080 | 3 | 0.997 | 1.023 |
| dual bound (0,1) | 0.982 | 1.007 | 3 | 0.997 | 1.013 |
| dual bound (2,1) | 0.997 | 1.005 | 3 | 0.998 | 1.002 |
| dual bound (6,3) | 0.998 | 1.059 | 3 | 0.993 | 1.006 |
| pions N=12 | 0.998 | 1.003 | 4 | 0.995 | 1.010 |
| pions N=14 | 0.994 | 1.007 | 3 | 0.987 | 1.002 |
| pions N=16 | 0.999 | 1.008 | 3 | 0.999 | 1.001 |
| pions N=18 | 0.994 | 1.005 | 3 | 0.994 | 1.014 |
| pions N=20 | 0.995 | 1.019 | 3 | 0.990 | 1.003 |
| pions N=22 | 0.999 | 1.009 | 3 | 1.000 | 1.000 |
| pions N=23 | 0.995 | 1.065 | 3 | 0.999 | 1.010 |
| two particles M=32 | 0.997 | 1.077 | 3 | 0.994 | 1.003 |
| two particles M=64 | 1.000 | 1.007 | 6 | 0.977 | 1.010 |
| two particles M=128 | 0.999 | 1.006 | 3 | 0.994 | 1.005 |
| two particles M=256 | 0.996 | 1.007 | 3 | 0.989 | 1.009 |
| ten-dimensional smaller file | 0.990 | 1.029 | 1 | 1.000 | 1.000 |
| ten-dimensional larger file | 0.999 | 1.007 | 3 | 0.998 | 1.002 |

scone cells with a run more than 3 per cent above the median: 6 of 24; more than 6 per cent: 5 of 24. The median is never the slowest run.

### Calibration of the four scone jobs (single scalar N=8, default options, at the start of each job)

| job | node | walls (s) | median (s) |
|---|---|---|---|
| scone job 1 | node B | 2.170, 2.173, 2.179 | 2.173 |
| scone job 2 | node G | 2.145, 2.177, 2.181 | 2.177 |
| scone job 3 | node B | 2.156, 2.175, 2.188 | 2.175 |
| scone job 4 | node B | 2.143, 2.197, 2.198 | 2.197 |

Largest over smallest median of the four jobs: 1.011.

### SDPB: its calibration run on each node (single scalar N=8 at 600 bits, initial scales 1e30, 64 processes; the first search and its repeat)

Seconds of the solve. The first search ran this problem at this setting on 5 of the 7 nodes of this type that it used, and its repeat on all 4 that it used; the second search and the pion jobs ran no calibration. "not calibrated": a node of this page on which this problem never ran.

| node | calibration solves (s) | median (s) | SDPB solves of this page on it | rows of those solves | scone jobs on it |
|---|---|---|---|---|---|
| node A | 78.7 | 78.7 | 28 | single scalar N=8, single scalar N=10, single scalar N=12, pions N=12, pions N=14, two particles M=32, two particles M=64, two particles M=256 | - |
| node B | 78.3 | 78.3 | 15 | single scalar N=16, single scalar N=20, pions N=12, pions N=16, pions N=22 | scone job 1, scone job 3, scone job 4 |
| node C | 78.6 | 78.6 | 3 | single scalar N=14 | - |
| node D | 78.7 | 78.7 | 12 | dual bound (0,0), dual bound (0,1), dual bound (2,1), dual bound (6,3) | - |
| node E | 77.8, 78.2 | 78.0 | 3 | pions N=20 | - |
| node F | 77.4, 77.6 | 77.5 | 8 | single scalar N=14, single scalar N=18, pions N=18 | - |
| node G | not calibrated | - | 0 | - | scone job 2 |
| node H | not calibrated | - | 1 | ten-dimensional smaller file | - |
| node I | 79.0 | 79.0 | 9 | pions N=23, two particles M=128, ten-dimensional larger file | - |
| a node with no run of this page | 78.9, 79.4, 80.1 | 79.4 | 0 | - | - |
| the node whose runs are left out (section 2) | 94.0 | 94.0 | 0 | - | - |

On the 8 nodes of this type on which it ran (the slow node apart), the calibration solve took 77.4 to 80.1 s: the largest is 1.035 times the smallest; the largest median of a node is 1.025 times the smallest. Nodes of this page never calibrated: node G and node H.

### SDPB: the rows whose solves come from two jobs, job by job

The printed time of these rows pools the solves of the jobs (the median of the conversions plus the median of all the solves). Each job alone: its conversion plus the median of its own solves in the median.

| row | job, node | conversion (s) | solves (s) | median solve (s) | conversion + median (s) | larger / smaller job median |
|---|---|---|---|---|---|---|
| single scalar N=12 | SDPB job 27, node A | 2.0 | 132.4, 127.3, 132.9 | 132.4 | 134.4 |  |
| single scalar N=12 | SDPB job 32, node A | 2.0 | 128.3, 133.2, 128.9 | 128.9 | 130.9 | 1.027 |
| single scalar N=14 | SDPB job 30, node F | 2.5 | 203.3, 202.5 | 202.9 | 205.4 |  |
| single scalar N=14 | SDPB job 31, node C | 2.5 | 205.0, 206.1, 205.3 | 205.3 | 207.8 | 1.012 |
| pions N=12 | SDPB job 05, node A | 3.1 | 188.8 | 188.8 | 191.9 |  |
| pions N=12 | SDPB job 06, node B | 3.1 | 188.6, 190.5, 187.8 | 188.6 | 191.7 | 1.001 |
| two particles M=64 | SDPB job 27, node A | 1.7 | 82.5, 80.8, 82.6 | 82.5 | 84.2 |  |
| two particles M=64 | SDPB job 32, node A | 1.8 | 79.9, 82.5, 81.0 | 81.0 | 82.8 | 1.019 |

**How accurate a ratio is.** These runs do not repeat whole medians: each printed time is one
job's runs (scone), or the solves of one setting (SDPB), so the spread above shows the accuracy
of a ratio only indirectly. Three records bear on it. The calibration runs of scone at the start
of its jobs: their medians differ by a factor of 1.011. SDPB's calibration solve on
the nodes: 77.4 to 80.1 s on 8 nodes of this type (a factor of 1.035), apart
from one slow node whose runs are all left out (section 2), while node G and node H were never
calibrated. And the rows whose SDPB
solves come from two jobs: the larger job median is at most 1.027 times the smaller.
Section 4.1 of the paper gives no figure for the accuracy of a ratio, and this page derives none.
A draft of the paper said, in that appendix, that on 64 cores a time is good to about 3 per cent
and a ratio to about 4 per cent. Those figures come from repeated runs made before the runs of
this page, with a development build of scone that preceded 0.1.0, not from the runs of this page,
in which 6 of the 24 scone cells have a run more than 3 per cent above the median, and 5 more
than 6 per cent (above); the paper does not give them.

### The pions: both solvers at the seven sizes (added for this release)

Both solvers on the pion problems of arXiv:2011.02802, asked for a gap of 1e-15, on 64 cores: SDPB
on its two inputs (section 2), scone on the cone file. SDPB: its conversion plus the median of its
solves; its seconds per iteration are the median solve over its iterations, without the
conversion. scone 0.1.0: the medians of the three runs, part by part; the parts do not add up to
the whole command. A ratio is the printed SDPB time over the scone median before rounding, printed
as in Table 1. Computed from the files of `docs/benchmarks/`. The largest problem, N=23, is the one
that the original work reports solving in 6 h 40 min on 40 cores in 2020.

| | N=12 | N=14 | N=16 | N=18 | N=20 | N=22 | N=23 |
|---|---|---|---|---|---|---|---|
| unknowns (the file scone reads) | 129 | 171 | 219 | 273 | 333 | 399 | 434 |
| unknowns after the 16 equalities are eliminated (scone; SDPB's best input) | 113 | 155 | 203 | 257 | 317 | 383 | 418 |
| **SDPB on its best input, 192 bits, 64 processes**: conversion + median solve (s) | 191.8 | 227.0 | 273.4 | 330.8 | 393.3 | 464.3 | 506.8 |
| iterations | 235 | 228 | 230 | 232 | 234 | 233 | 232 |
| seconds per iteration (median solve / iterations) | 0.80 | 0.98 | 1.17 | 1.41 | 1.66 | 1.97 | 2.16 |
| **SDPB on the files as written, 448 bits, 64 processes**: conversion + median solve (s) | 308.6 | 361.3 | 439.0 | 534.9 | 643.7 | 768.3 | 761.2 |
| **scone 0.1.0, 64 threads**: reading (s) | 4.0 | 5.1 | 6.3 | 8.1 | 9.7 | 11.4 | 12.3 |
| preconditioning (s) | 0.4 | 0.5 | 0.7 | 0.9 | 1.2 | 1.5 | 1.9 |
| iterations (s) | 9.34 | 10.35 | 11.65 | 16.13 | 19.32 | 22.99 | 27.08 |
| final checks (s) | 1.71 | 2.26 | 2.88 | 3.59 | 4.36 | 5.28 | 5.68 |
| whole command (s) | 15.8 | 18.8 | 22.4 | 29.9 | 35.8 | 42.3 | 48.1 |
| iterations to the path (centring) | 143 | 128 | 113 | 116 | 113 | 106 | 98 |
| iterations along the path | 95 | 90 | 97 | 102 | 101 | 104 | 98 |
| SDPB on its best input over scone (Table 1) | 12 | 12 | 12 | 11 | 11 | 11 | 11 |
| SDPB on the files as written over scone | 20 | 19 | 20 | 18 | 18 | 18 | 16 |

### The best settings of scone (added for this release)

Table 1 times scone with its default options, except the gap. Its *best setting* for a problem is
the fastest setting of its documented options that was found (`docs/OPTIONS.md` documents each):
the options were tried one at a time, and then together those that gained. A best setting must
reproduce the certified interval of the default run, to within the gap. It is the fastest setting
that was tried, not the fastest there is. The settings were found with a development build of
scone that preceded 0.1.0; each was then run three times with scone 0.1.0, with 64 threads, on
nodes of the type of Table 1 (node A and node B, in three jobs of their own); the ten-dimensional
files from SDPB's matrix files, as in Table 1. Where the setting found was slower with 0.1.0 than
the default options, the default options are the best setting: single scalar N=12 (`--prec 384`:
5.83, 4.85, 5.46 s, median 5.4604 s), pions N=23 (`--prec 320 --ortho gs --no-center`: 49.55,
49.08, 49.71 s, median 49.5456 s) and two particles M=64 (`--prec 320 --ortho gs --work double,dd`:
8.61, 9.18, 8.91 s, median 8.9075 s), as they are at single scalar N=20. On 16 of the 24 problems
the best setting gains more than 5 per cent: its gain is 1.09 to 1.85. Every option of these
settings is an option of this release too (`docs/OPTIONS.md`).

Time: the median of the three runs, printed as in Table 1. Gain: the median with default options
(Table 1) over this median. Ratio: the time of SDPB in Table 1 over this median.

| row | options (besides the gap of Table 1) | the three runs (s) | time (s) | gain | ratio to SDPB |
|---|---|---|---|---|---|
| single scalar N=8 | `--prec 384 --work double,dd` | 1.89, 1.78, 1.78 | 1.78 | 1.23 | 29 |
| single scalar N=10 | `--prec 384 --work double,dd --kappa 10` | 2.64, 2.62, 2.65 | 2.64 | 1.16 | 27 |
| single scalar N=12 | default options | 5.007152, 5.048298, 5.080218 (the runs of Table 1) | 5.05 | 1.00 | 26 |
| single scalar N=14 | `--prec 384` | 8.05, 8.03, 8.00 | 8.03 | 1.04 | 26 |
| single scalar N=16 | `--prec 384` | 12.02, 12.11, 12.03 | 12.0 | 1.05 | 25 |
| single scalar N=18 | `--prec 384` | 18.38, 18.53, 18.73 | 18.5 | 1.03 | 23 |
| single scalar N=20 | default options | 26.547312, 26.295389, 26.505416 (the runs of Table 1) | 26.5 | 1.00 | 23 |
| dual bound (0,0) | `--prec 384 --work double,dd` | 1.01, 1.03, 1.02 | 1.02 | 1.31 | 31 |
| dual bound (0,1) | `--prec 384 --work double,dd` | 1.09, 1.09, 1.15 | 1.09 | 1.30 | 29 |
| dual bound (2,1) | `--prec 384 --no-center` | 2.39, 2.39, 2.67 | 2.39 | 1.20 | 24 |
| dual bound (6,3) | `--prec 384 --ortho gs --work double,dd --no-center` | 11.11, 10.47, 10.40 | 10.5 | 1.57 | 10 |
| pions N=12 | `--prec 384 --work double,dd --no-center --qr gs` | 8.54, 9.05, 8.46 | 8.54 | 1.85 | 22 |
| pions N=14 | `--prec 384 --work double,dd --no-center` | 11.39, 11.45, 12.28 | 11.5 | 1.64 | 20 |
| pions N=16 | `--prec 512 --work double,dd --no-center` | 14.20, 14.18, 14.53 | 14.2 | 1.58 | 19 |
| pions N=18 | `--prec 512 --work double,dd --no-center --qr gs` | 21.86, 21.72, 21.57 | 21.7 | 1.38 | 15 |
| pions N=20 | `--prec 384 --no-center` | 25.78, 26.42, 26.15 | 26.2 | 1.37 | 15 |
| pions N=22 | `--prec 384 --metric unitarity --no-center` | 41.93, 41.62, 41.45 | 41.6 | 1.02 | 11 |
| pions N=23 | default options | 48.120122, 51.264356, 47.873056 (the runs of Table 1) | 48.1 | 1.00 | 11 |
| two particles M=32 | `--prec 320 --ortho gs --work double,dd` | 2.39, 2.10, 2.12 | 2.12 | 1.12 | 16 |
| two particles M=64 | default options | 7.963830, 7.910518, 7.907913 (the runs of Table 1) | 7.91 | 1.00 | 11 |
| two particles M=128 | `--prec 320 --ortho gs --work double,dd` | 33.83, 33.53, 33.93 | 33.8 | 1.09 | 7.2 |
| two particles M=256 | `--prec 320 --ortho gs --work double,dd` | 155.4, 153.9, 153.6 | 153.9 | 1.13 | 5.1 |
| ten-dimensional smaller file | `--prec 256 --work double,dd` | 13.63, 13.44, 13.64 | 13.6 | 1.39 | 24 |
| ten-dimensional larger file | `--prec 256 --work dd` | 39.32, 39.14, 39.11 | 39.1 | 1.25 | 16 |
| dual bound (6,3), exact objective (beside the 24) | `--work dd,mp256 --ortho gs` | 884.2, 881.3, 877.5 | 881.3 | 1.36 | 1.9 (not like for like) |

## 4. The input files

Table 1 of the paper cites the work that each family comes from. None of the programs that
wrote these files is part of this package, and none of the files is in it: a reader can check a
file against its size and SHA-256 below, but can neither obtain nor regenerate it from this page.
For each family, how its files were written (added for this release, from the records of the
files), and what a regeneration would need:

- **Single-scalar problems** (arXiv:2605.06613). The unknowns are the coefficients of eight
  rho-expansions around different centres (arXiv:1708.06765, arXiv:2210.01502, arXiv:2506.04313)
  and of a threshold term. Unitarity is imposed at the even spins up to 26, at energies that an
  adaptive loop chose from a pool of 750. The linear inequalities state that three quantities are
  positive: the imaginary part of the amplitude, minus the contribution of the partial waves that
  unitarity already constrains (arXiv:2210.01502, arXiv:2605.06613); the curvature of the amplitude
  below threshold (arXiv:2210.01502, arXiv:2506.04313); and the scattering length of each even spin
  from 2 on (arXiv:2006.08221). The cone file and SDPB's matrix file of each size
  were written from one assembly of the constraints by the code of that work, which is not
  public. They hold the same constraints: the linear rows with the same decimal strings, and each
  unitarity constraint written in the cone file as the row of its amplitude and in the matrix
  file as SDPB's matrix. The constraints of each size are the list that the adaptive loop of that
  work selected in its last round. To regenerate them: the code of that work and the saved state
  of its adaptive loop, neither of which is public.
- **Dual bound** (arXiv:2106.10257). Unitarity enters as 2x2 matrices without negative
  eigenvalues, at 500 energies. The files are written by the program of an unpublished computation
  of this bound, in ball arithmetic, where every number carries a rigorous bound on its error. It
  writes SDPB's matrix file with 45 significant digits, and the cone file is derived from it number
  by number, so that both solvers read the same decimal strings. The cone file states one pair of
  opposite blocks of the matrix file as an equality, which scone eliminates (the labelling notes of
  Table 1, above). For each file a third program, which shares no code with either solver, computed
  an interval that contains the optimum: the reference value with which the results of both solvers
  were compared. One variant at (6,3), the exact objective, was timed beside the 24 problems
  (section 3). To regenerate them: that program and its tables, which are not public.
- **Pion problems** (arXiv:2011.02802). Unitarity is imposed on isospin 0 and 2 at the even spins
  up to 88 and on isospin 1 at the odd spins up to 89: 18000 discs, next to 3000 linear
  inequalities. The files are written from the integral tables of the original runs of that work,
  every number computed in ball arithmetic. The objective is the minimum of the coefficient g2' at
  g2 = 131/2100, the 0.062 of the published figure (that work calls g2 alpha and g2' beta). The files as written state each of the 16 equalities as two opposite inequalities. Three
  files per size: the cone file that scone reads, and SDPB's two inputs A and D (section 2). To
  regenerate them: those integral tables, which are not public, and the program that writes the
  three files, which is not in this package.
- **Two-particle problems** (arXiv:1905.06905). In the problems of Table 1 the ratio of the two
  masses is 107/100 (Section 4.2 of the paper). The unknowns are the coupling, four constants and
  the values of five discontinuities at M nodes, 5M+5 in all;
  the 7 equalities, conditions at the thresholds, are eliminated beforehand, so that both solvers
  read the same numbers, which leaves the 5M-2 unknowns of Table 1. The energies at which unitarity
  is imposed are found by exchange: the problem is solved, the solution is evaluated between the
  energies, and new energies are added where it violates unitarity, until the largest violation is
  below 1e-8. The files are written by a generator made for this comparison, from a small file of
  energies for each size that fixes the problem in exact rationals; the generator writes the same
  files again, byte for byte, from it. The cone file and SDPB's matrix file hold the same decimal
  strings. One check has an exact answer: at equal masses the optimum is 3 sqrt(3), about 5.196152
  (arXiv:1905.06905), and scone approaches it from below as the grid grows, as it must for an
  ansatz: 4.7772524 at M=8 and 5.1950586 at M=128 (problems of that check, not rows of Table 1). To
  regenerate them: the generator and the file of energies of each size, neither of which is in this
  package.
- **Ten-dimensional files.** Unpublished work (to appear). The two files are SDPB's matrix files,
  written with 300 digits, and scone reads the same files, with `--pmp`. Their constraints are
  discs, linear inequalities and 326 matrices of size 5x5 that must be positive semidefinite. As in
  the paper, this page gives their sizes and times only. They cannot be regenerated from public
  material.

**Where to obtain the files.** The input files are not distributed with scone. The table below
gives the size and the SHA-256 of each file that was timed, so that a copy obtained elsewhere can
be checked; the two ten-dimensional files are given by their sizes only, as in the paper.

**The format of the timed cone files.** The cone files that were timed were written for scone
0.1.0, and the sizes and SHA-256 below are those of the files as timed. This release reads cone
files in format 3, whose first line is `scone-cone-problem 3` (`docs/FORMAT.md`), and refuses a
file of another version at its line 1. To repeat a row with this release, give it the problem as a
cone file in format 3; such a file is not byte for byte the file that was timed, so its checksum
is not the one below. Or give scone SDPB's matrix file of the same problem, with `--pmp`: it
certifies the same problem, but takes longer than from the cone file (section 6), so its time is
not that of Table 1. The ten-dimensional rows were timed on SDPB's matrix files, with `--pmp`,
which this release reads as they are.

### The files that were timed, their size and their recorded SHA-256

SDPB's timing jobs hashed every matrix file they read. scone's timing jobs recorded the size only; the SHA-256 given for a cone file was recorded when the file was written (manifest) or uploaded, and its size equals the size timed.

| row | solver | role | file (name used by the timing jobs) | bytes | SHA-256 | recorded | checked |
|---|---|---|---|---|---|---|---|
| single scalar N=8 | scone | timed in Table 1 | `n8.cone` | 119330411 | `9d1865bfaa6d3caa616306e48ce167082f7810648d61c2628f7cb5ba409c064c` | at upload, and checked again after the upload; no checksum was taken when scone timed it (path and bytes only) | yes: checked again on arrival |
| single scalar N=8 | SDPB | timed in Table 1 | `n8.json` | 223857533 | `beb4724257fb2c2b4f9f8e822de85b3ef3c0e7a5adba0fd4acd6dcd8bb247d31` | at timing, by SDPB's job (listed in the SHA256SUMS of the folder) |  |
| single scalar N=10 | scone | timed in Table 1 | `n10.cone` | 171212128 | `42990531b571d7ba96efcd0537a470243c961a1cd6ec93b4cabf7251b967793a` | at upload, and checked again after the upload; no checksum was taken when scone timed it (path and bytes only) | yes: checked again on arrival |
| single scalar N=10 | SDPB | timed in Table 1 | `n10.json` | 316384538 | `c09f37569fbfe311a959042e32be9def558d0a94a940e1b5b6329f0ed4f5bf4f` | at timing, by SDPB's job (listed in the SHA256SUMS of the folder) |  |
| single scalar N=12 | scone | timed in Table 1 | `n12.cone` | 316711996 | `e42f9ff46ab5e1c593eb7ffb0f56750ac2f0a55f6c515cd966b84cf577f46d6d` | at upload, and checked again after the upload; no checksum was taken when scone timed it (path and bytes only) | yes: checked again on arrival |
| single scalar N=12 | SDPB | timed in Table 1 | `n12.json` | 596441146 | `07f21b5549820f5521b13f5096fff5d32256ad1e4041717f84d17d623ec13280` | at timing, by SDPB's job (listed in the SHA256SUMS of the folder) |  |
| single scalar N=14 | scone | timed in Table 1 | `n14.cone` | 508313120 | `6582ce846e8c7c1cdb22e7c90ff7550bdf9e1bc0932806a23da44c65e5c9e20d` | at upload, and checked again after the upload; no checksum was taken when scone timed it (path and bytes only) | yes: checked again on arrival |
| single scalar N=14 | SDPB | timed in Table 1 | `n14.json` | 964086218 | `402bcb36ff75e0041026a9f9085badc25705d3a331a0cced05e9f856125c60d6` | at timing, by SDPB's job (listed in the SHA256SUMS of the folder) |  |
| single scalar N=16 | scone | timed in Table 1 | `n16.cone` | 768395256 | `e2c0d9b4f49436da1bbe88384843ade0c567100356514ffc62d08f842e0dbed5` | at upload, and checked again after the upload; no checksum was taken when scone timed it (path and bytes only) | yes: checked again on arrival |
| single scalar N=16 | SDPB | timed in Table 1 | `n16.json` | 1470165427 | `33b5ff830c25946d1cb96733b4e34868bcbdbd3e6cfd486d52d06c431b3e71e0` | at timing, by SDPB's job (listed in the SHA256SUMS of the folder) |  |
| single scalar N=18 | scone | timed in Table 1 | `n18.cone` | 1089487036 | `7d7f0c89c6d97bf97e91730cda0b2f793ee9a25ede14d076b06c1bd8ff25796d` | at upload, and checked again after the upload; no checksum was taken when scone timed it (path and bytes only) | yes: checked again on arrival |
| single scalar N=18 | SDPB | timed in Table 1 | `n18.json` | 2096857750 | `a1e012936fa0b4b76c5aca83984915083282de01c43f0230adf49f0ffcfd959b` | at timing, by SDPB's job (listed in the SHA256SUMS of the folder) |  |
| single scalar N=20 | scone | timed in Table 1 | `n20.cone` | 1502112570 | `efac74e48a24f04777f1098264bbf24286a70007bbcbe581e5b035baa0058ffd` | at upload, and checked again after the upload; no checksum was taken when scone timed it (path and bytes only) | yes: checked again on arrival |
| single scalar N=20 | SDPB | timed in Table 1 | `n20.json` | 2900284675 | `ec70afb155c13dd38a4d89ffa61e88f993f8a0008482176f3449150cbb060853` | at timing, by SDPB's job (listed in the SHA256SUMS of the folder) |  |
| dual bound (0,0) | scone | timed in Table 1 | `dualL00.cone` | 13706276 | `b2a82682c707ef01eef14ac80a99b3ca7a33dba4d97bce0e22c52045a85005df` | at write (manifest of the folder; the timed dualL00.cone is its problem_eq.cone); no checksum was taken when scone timed it (path and bytes only) |  |
| dual bound (0,0) | SDPB | timed in Table 1 | `dualL00.json` | 18501542 | `a292b1555a88c73ced785fed94b809ba542522aedd49e8f1d9ef4564fade4bbf` | at timing, by SDPB's job (listed in the SHA256SUMS of the folder) | equal to the manifest |
| dual bound (0,1) | scone | timed in Table 1 | `dualL01.cone` | 15299290 | `736f346824b90171b5c219f5a1787235c1d44a9fecbdd2bfb3f1366b473c35d6` | at write (manifest of the folder; the timed dualL01.cone is its problem_eq.cone); no checksum was taken when scone timed it (path and bytes only) |  |
| dual bound (0,1) | SDPB | timed in Table 1 | `dualL01.json` | 20321376 | `a4bf2214a262f0730ab427c49875cbc552f1d839931b074da616e7e4abb9d3f7` | at timing, by SDPB's job (listed in the SHA256SUMS of the folder) | equal to the manifest |
| dual bound (2,1) | scone | timed in Table 1 | `dualL21.cone` | 29354678 | `18f40fa8122f7666ad71684c6415d445c861b31e14ff44ef4b8425f64686d716` | at write (manifest of the folder; the timed dualL21.cone is its problem_eq.cone); no checksum was taken when scone timed it (path and bytes only) |  |
| dual bound (2,1) | SDPB | timed in Table 1 | `dualL21.json` | 39987523 | `e0728d6a3e0ac868ac22cab4f360f19a20c619969fbda04467ad2059b6a67340` | at timing, by SDPB's job (listed in the SHA256SUMS of the folder) | equal to the manifest |
| dual bound (6,3) | scone | timed in Table 1 | `dualL63.cone` | 60139023 | `bccc1a9001f59d7615c5a45e8d6a362106fd045f824d881ed326711787007f92` | at write (manifest of the folder; the timed dualL63.cone is its problem_eq.cone); no checksum was taken when scone timed it (path and bytes only) |  |
| dual bound (6,3) | SDPB | timed in Table 1 | `dualL63.json` | 86579977 | `c6d08f1bdd3fa92a38d048b16f4c98bb65742e7afd3fbeead0e4206d21bda21c` | at timing, by SDPB's job (listed in the SHA256SUMS of the folder) | equal to the manifest |
| pions N=12 | scone | timed in Table 1 | `pions_N12.cone` | 1366730554 | `03fd60f022bb12bb64f40b285c7ca2634241fea978d7a123be45e61240c63284` | at write (manifest of the generator); no checksum was taken when scone timed it (path and bytes only) |  |
| pions N=12 | SDPB | timed in Table 1 | `pions_N12_D.json` | 2656172923 | `865542afc5658f21498cd8b12753fd40003e08a57153178527615040bc4aba9f` | at timing, by SDPB's job (its log does not say whether it compared the checksum with a list) | equal to the manifest |
| pions N=12 | SDPB | second time (file as written) | `pions_N12.json` | 2689047052 | `3275c52604594860a649b9b4fac3ccfa675d8e0b081bfda05a52ae0c87080572` | at timing, by SDPB's job (its log does not say whether it compared the checksum with a list) | equal to the manifest |
| pions N=14 | scone | timed in Table 1 | `pions_N14.cone` | 1841901989 | `f8a78cde750d0538451f2595c18d1edb35775bab45fa466e65f3cd864c6055d6` | at write (manifest of the generator); no checksum was taken when scone timed it (path and bytes only) |  |
| pions N=14 | SDPB | timed in Table 1 | `pions_N14_D.json` | 3634015294 | `566da7bc6eda89a47c4334e8f4134bb6fc89d5600e78faa4b8fd44f80ced569f` | at timing, by SDPB's job (its log does not say whether it compared the checksum with a list) | equal to the manifest |
| pions N=14 | SDPB | second time (file as written) | `pions_N14.json` | 3619668992 | `675cc9122e8632374cf2284af824f71c4a2455a0fa7a7ef6b873e94fbed9bc72` | at timing, by SDPB's job (its log does not say whether it compared the checksum with a list) | equal to the manifest |
| pions N=16 | scone | timed in Table 1 | `pions_N16.cone` | 2388243525 | `94e859c4e986660ef3699190c33137702292f7cc10291b8b82314254a688a0b7` | at write (manifest of the generator); no checksum was taken when scone timed it (path and bytes only) |  |
| pions N=16 | SDPB | timed in Table 1 | `pions_N16_D.json` | 4751553751 | `08ed363a94bf8f6258a7f8bdb690537f2e73729cf6fe63b0e976e5a201edaeb7` | at timing, by SDPB's job (its log does not say whether it compared the checksum with a list) | equal to the manifest |
| pions N=16 | SDPB | second time (file as written) | `pions_N16.json` | 4689278249 | `d3c3542850804d1257df62fc103861854345e8e6019eb1834ce2d74c43390e64` | at timing, by SDPB's job (its log does not say whether it compared the checksum with a list) | equal to the manifest |
| pions N=18 | scone | timed in Table 1 | `pions_N18.cone` | 3006360342 | `d404cf1f2118e554a61bed1d07b423249c5c7e9b9d79216f7e7f71ac813442ba` | at write (manifest of the generator); no checksum was taken when scone timed it (path and bytes only) |  |
| pions N=18 | SDPB | timed in Table 1 | `pions_N18_D.json` | 6008768802 | `795ec967c6b0aae1346d8d1c1ba58bf11257306b1d955cf23148d4ec245aef02` | at timing, by SDPB's job (its log does not say whether it compared the checksum with a list) | equal to the manifest |
| pions N=18 | SDPB | second time (file as written) | `pions_N18.json` | 5899085752 | `c37b503a08d21555736efa055800b18fd51cf484665bbdb1bd74f3987fc5a414` | at timing, by SDPB's job (its log does not say whether it compared the checksum with a list) | equal to the manifest |
| pions N=20 | scone | timed in Table 1 | `pions_N20.cone` | 3695535272 | `3200b3d790eac5aa58613cb72d8ef159e8dae13fda390f02ad674d58fd9ef227` | at write (manifest of the generator); no checksum was taken when scone timed it (path and bytes only) |  |
| pions N=20 | SDPB | timed in Table 1 | `pions_N20_D.json` | 7405676525 | `463ea666c805323158410e9b920e6ebb3653ce0c5d3dec685e6975987b0a8fb1` | at timing, by SDPB's job (its log does not say whether it compared the checksum with a list) | equal to the manifest |
| pions N=20 | SDPB | second time (file as written) | `pions_N20.json` | 7247662369 | `ff36629f2ff28a51426a19b685a726393828cede97fe409120517caf3dbdbe9f` | at timing, by SDPB's job (its log does not say whether it compared the checksum with a list) | equal to the manifest |
| pions N=22 | scone | timed in Table 1 | `pions_N22.cone` | 4456595006 | `daa0a5c1740ff5413ed89c132cb491b52b687d28110901fefc63146bfea339ff` | at write (manifest of the generator); no checksum was taken when scone timed it (path and bytes only) |  |
| pions N=22 | SDPB | timed in Table 1 | `pions_N22_D.json` | 8942269399 | `60cc66ec1a8270e49024dcb33f9eb60dc09de332dd56869df0acc3bcec59e2d8` | at timing, by SDPB's job (its log does not say whether it compared the checksum with a list) | equal to the manifest |
| pions N=22 | SDPB | second time (file as written) | `pions_N22.json` | 8736652845 | `14f3d53a85bdf6f53a456cac7f46aceaf85638195ff03e9023564f3374ab3069` | at timing, by SDPB's job (its log does not say whether it compared the checksum with a list) | equal to the manifest |
| pions N=23 | scone | timed in Table 1 | `pions_N23.cone` | 4860969777 | `fff29b82d4ab7cc713f1d6ba7bfeb1e64f3d5db6aed4bd311445af9456328d4b` | at write (manifest of the generator); no checksum was taken when scone timed it (path and bytes only) |  |
| pions N=23 | SDPB | timed in Table 1 | `pions_N23_D.json` | 9757121451 | `ecef4455e14a4395fa59276667504080424e0dc5f37ae6696195b5aa64ee7479` | at timing, by SDPB's job (its log does not say whether it compared the checksum with a list) | equal to the manifest |
| pions N=23 | SDPB | second time (file as written) | `pions_N23.json` | 9527733368 | `5fa84fb6cfd1ec84b047c9ef8f3a85141be28db2750600da97b8fafe44a6f6c2` | at timing, by SDPB's job (its log does not say whether it compared the checksum with a list) | equal to the manifest |
| two particles M=32 | scone | timed in Table 1 | `z2_mu107_am1_M032.red.cone` | 9913328 | `ac0d1fd734815f221a0f33882ef60fd8aee7a207b4a18da23514ee08ebe2f953` | at write (manifest), and at upload (both sides hashed); no checksum was taken when scone timed it (path and bytes only) | yes: hashed on both sides at upload, equal |
| two particles M=32 | SDPB | timed in Table 1 | `z2_mu107_am1_M032.red.pmp4.json` | 39279127 | `b4be1f8cbd0e4bd321c45abdfc4feb1c95142faf8442e0ad81386755867a26d0` | at timing, by SDPB's job (listed in the SHA256SUMS of the folder) | equal to the manifest |
| two particles M=64 | scone | timed in Table 1 | `z2_mu107_am1_M064.red.cone` | 33207107 | `f5aea45a3b6c588ccc42adf3ff387c8bbe60f1e527a0e9db769f2fedbd75d1f8` | at write (manifest), and at upload (both sides hashed); no checksum was taken when scone timed it (path and bytes only) | yes: hashed on both sides at upload, equal |
| two particles M=64 | SDPB | timed in Table 1 | `z2_mu107_am1_M064.red.pmp4.json` | 134663177 | `0f81ed54e25e87773ebea62ac9c93724d42cfad3a7c9a014f6f36f0d5ef44842` | at timing, by SDPB's job (listed in the SHA256SUMS of the folder) | equal to the manifest |
| two particles M=128 | scone | timed in Table 1 | `z2_mu107_am1_M128.red.cone` | 110269631 | `f0db9822eb9a140226e2da243077cbc6a3d731e46facc1ddb0bc2b78ba482c95` | at write (manifest), and at upload (both sides hashed); no checksum was taken when scone timed it (path and bytes only) | yes: hashed on both sides at upload, equal |
| two particles M=128 | SDPB | timed in Table 1 | `z2_mu107_am1_M128.red.pmp4.json` | 454566541 | `4b1c2bd8457baf4f19327da779d90a49f41494770b0848cd55359130aa282af8` | at timing, by SDPB's job (listed in the SHA256SUMS of the folder) | equal to the manifest |
| two particles M=256 | scone | timed in Table 1 | `z2_mu107_am1_M256.red.cone` | 365033450 | `26a43c97b753cb1e370158802629d18c36eb13c0403a6cb0688a2b44b8082135` | at write (manifest), and at upload (both sides hashed); no checksum was taken when scone timed it (path and bytes only) | yes: hashed on both sides at upload, equal |
| two particles M=256 | SDPB | timed in Table 1 | `z2_mu107_am1_M256.red.pmp4.json` | 1464082406 | `09d62caad9698332867a94f6bdf8f499d3b8881242e0cb09e44d4c59fa397be6` | at timing, by SDPB's job (listed in the SHA256SUMS of the folder) | equal to the manifest |
| ten-dimensional smaller file | scone | timed in Table 1 | `smaller ten-dimensional file` | 1682383003 | not given (unpublished work) | at timing, by SDPB's job (the same file); no checksum was taken when scone timed it (path and bytes only) |  |
| ten-dimensional smaller file | SDPB | timed in Table 1 | `smaller ten-dimensional file` | 1682383003 | not given (unpublished work) | at timing, by SDPB's job (checksum ok) |  |
| ten-dimensional larger file | scone | timed in Table 1 | `larger ten-dimensional file` | 4080188082 | not given (unpublished work) | at timing, by SDPB's job (the same file); no checksum was taken when scone timed it (path and bytes only) |  |
| ten-dimensional larger file | SDPB | timed in Table 1 | `larger ten-dimensional file` | 4080188082 | not given (unpublished work) | at timing, by SDPB's job (listed in the SHA256SUMS of the folder) |  |

Read the size together with the checksum: two earlier single-scalar cone files of other sizes
had the same names.

## 5. How to repeat one row

The commands below are those of the timed runs, for the smallest problem of each family. Run
them on a whole node, with the input in the node's memory: the timed runs read it from there,
and scone with the environment below. Their times are those of a node of the type of Table 1;
on another machine, time both solvers there.

**scone.** Set the environment of the timed runs, copy the input into memory (a RAM disk), and
time the command as a whole, from outside it, as the timed runs did:

    export OMP_PLACES=cores OMP_PROC_BIND=spread
    # single scalar N=8
    numactl --interleave=all /usr/bin/time build/scone --cone n8.cone --out <dir> --threads 64
    # dual bound (0,0)
    numactl --interleave=all /usr/bin/time build/scone --cone dualL00.cone --out <dir> --threads 64 --gap 1e-13
    # pions N=12
    numactl --interleave=all /usr/bin/time build/scone --cone pions_N12.cone --out <dir> --threads 64 --gap 1e-15
    # two particles M=32
    numactl --interleave=all /usr/bin/time build/scone --cone z2_mu107_am1_M032.red.cone --out <dir> --threads 64
    # ten-dimensional smaller file
    numactl --interleave=all /usr/bin/time build/scone --pmp <smaller ten-dimensional file> --out <dir> --threads 64

With this release, give scone the problem as a cone file in format 3 (section 4); the
ten-dimensional file is SDPB's matrix file, which it reads as it is.

**SDPB.** The conversion and the solve, each timed as a whole. The conversion read the matrix file
cut beforehand into 64 parts, listed in one file (the cut is not timed, and the helper
that made it is not part of this package); `pmp2sdp` also reads the single file, more slowly, as
it does for the ten-dimensional rows. The options after `-c <checkpoints>` are those of the job
scripts; the last ones are those of the table of section 2. `--maxRuntime` is a large number, or
for the pions a limit for one solve: in the run shown, 900 s, the job's limit for one solve; in the
other pion runs either such a limit or the time left in the job less a margin (column
maxruntime_from of `docs/benchmarks/runs_sdpb.tsv`). No run reached it.

    # single scalar N=8: 320 bits asked, conversion from 64 parts
    apptainer exec <image> mpirun -n 64 pmp2sdp --precision=320 --input=<the file that lists the 64 parts> --output=<sdp>
    apptainer exec <image> mpirun -n 64 /usr/local/bin/sdpb --precision 320 -s <sdp> -o <out> -c <checkpoints> \
        --noFinalCheckpoint --checkpointInterval 500000 --maxRuntime 1072800 --maxIterations 100000 --dualityGapThreshold 1e-12 --maxComplementarity 1e100
    # dual bound (0,0): 128 bits asked, conversion from 64 parts
    apptainer exec <image> mpirun -n 64 pmp2sdp --precision=128 --input=<the file that lists the 64 parts> --output=<sdp>
    apptainer exec <image> mpirun -n 64 /usr/local/bin/sdpb --precision 128 -s <sdp> -o <out> -c <checkpoints> \
        --noFinalCheckpoint --checkpointInterval 500000 --maxRuntime 1072800 --dualityGapThreshold 1e-13 --primalErrorThreshold 1e-13 --dualErrorThreshold 1e-13 --maxIterations 1000
    # pions N=12: 192 bits asked, conversion from 64 parts
    apptainer exec <image> mpirun -n 64 pmp2sdp --precision=192 --input=<the file that lists the 64 parts> --output=<sdp>
    apptainer exec <image> mpirun -n 64 /usr/local/bin/sdpb --precision 192 -s <sdp> -o <out> -c <checkpoints> \
        --noFinalCheckpoint --checkpointInterval 500000 --maxRuntime 900 --maxIterations 100000 --dualityGapThreshold 1e-15 --maxComplementarity 1e100
    # two particles M=32: 192 bits asked, conversion from 64 parts
    apptainer exec <image> mpirun -n 64 pmp2sdp --precision=192 --input=<the file that lists the 64 parts> --output=<sdp>
    apptainer exec <image> mpirun -n 64 /usr/local/bin/sdpb --precision 192 -s <sdp> -o <out> -c <checkpoints> \
        --noFinalCheckpoint --checkpointInterval 500000 --maxRuntime 1072800 --maxIterations 100000 --dualityGapThreshold 1e-12 --maxComplementarity 1e100
    # ten-dimensional smaller file: 640 bits asked, conversion from the single file
    apptainer exec <image> mpirun -n 64 pmp2sdp --precision=640 --input=<smaller ten-dimensional file> --output=<sdp>
    apptainer exec <image> mpirun -n 64 /usr/local/bin/sdpb --precision 640 -s <sdp> -o <out> -c <checkpoints> \
        --checkpointInterval 50000 --maxRuntime 1072800 --maxIterations 10000 --initialMatrixScalePrimal 1e30 --initialMatrixScaleDual 1e30 --maxComplementarity 1e100 --dualityGapThreshold 1e-12 --writeSolution y,z --primalErrorThreshold 1e-130 --dualErrorThreshold 1e-130

**What the timed runs printed.** A repeat should give the same verdicts and, with the same
program on the same processor model, the same iterations. scone's bound and its y.txt are then
the same to the last digit; elsewhere they agree within the gap asked. With this release the
report of each of these runs ends with the line `verdict: optimal, certified`, which 0.1.0 did not
print.

### Repeating one row of each family: what scone printed (scone 0.1.0, the median run of the cell)

The environment and the timed command are the lines of `fzv_bench_job.sh` quoted in section 1 (OMP_PLACES=cores, OMP_PROC_BIND=spread, numactl --interleave=all, the input copied into the node's memory first). Bound: the certified interval [b.y, upper], as printed in full by scone. SDPB's objectives below are cut (not rounded) to 16 figures.

| row | command (as timed) | unknowns: file -> solver | size | centring + path | change of variables | result | bound [b.y, upper] | md5 of y.txt (same in the 3 runs) | time in Table 1 (s) |
|---|---|---|---|---|---|---|---|---|---|
| single scalar N=8 | `scone --cone n8.cone --out <dir> --threads 64` | 131 -> 131 (0 equalities eliminated) | 5571 blocks, 8744 rows | 37 + 39 | exact products modulo primes | certified | [5.114286693175405130324580530783745762136e+00, 5.114286693176667840105176457782915097470e+00] | e99a901cb04358c1275c5cd5a2be7565 | 2.18 |
| dual bound (0,0) | `scone --cone dualL00.cone --out <dir> --threads 64 --gap 1e-13` | 61 -> 60 (1 equality eliminated) | 9637 blocks, 10637 rows | 14 + 30 | exact products modulo primes | certified | [-1.311565819264895373266372651235801877042e+01, -1.311565819264640669624873225003069866420e+01] | 116bb0576950431cb1b393bf15a4bc46 | 1.34 |
| pions N=12 | `scone --cone pions_N12.cone --out <dir> --threads 64 --gap 1e-15` | 129 -> 113 (16 equalities eliminated) | 21000 blocks, 39000 rows | 143 + 95 | exact products modulo primes | certified | [1.092610897321642265772427033272709835111e-02, 1.092610897321726274834090704048708196789e-02] | 2ca22680a07b1f40a085d1a0ceb63a3b | 15.8 |
| two particles M=32 | `scone --cone z2_mu107_am1_M032.red.cone --out <dir> --threads 64` | 158 -> 158 (0 equalities eliminated) | 1446 blocks, 5966 rows | 46 + 23 | exact products modulo primes | certified | [7.439345652604886046513487505728957394133e+00, 7.439345652608346609294045432946587002743e+00] | 7cdcc6c3f21899cf503b80473b7f8d9d | 2.38 |
| ten-dimensional smaller file | `scone --pmp <smaller ten-dimensional file> --out <dir> --threads 64` | 113 -> 113 (0 equalities eliminated) | 9828 blocks, 21590 rows | 88 + 74 | Gram-Schmidt at 768 bits | certified | withheld | withheld | 19.0 |

### ... and what SDPB printed (objectives: the first solve in the median)

| row | bits asked (run) | options | conversion input | verdict | iterations | primal / dual objective (out.txt) | time in Table 1 (s) |
|---|---|---|---|---|---|---|---|
| single scalar N=8 | 320 | `--maxIterations 100000 --dualityGapThreshold 1e-12 --maxComplementarity 1e100` | from 64 parts | found primal-dual optimal solution | 160 | 5.114286693182749... / 5.114286693175294... | 51.2 |
| dual bound (0,0) | 128 | `--dualityGapThreshold 1e-13 --primalErrorThreshold 1e-13 --dualErrorThreshold 1e-13 --maxIterations 1000` | from 64 parts | found primal-dual optimal solution | 160 | -13.11565819264586... / -13.11565819264839... | 31.4 |
| pions N=12 | 192 | `--maxIterations 100000 --dualityGapThreshold 1e-15 --maxComplementarity 1e100` | from 64 parts | found primal-dual optimal solution | 235 | 0.01092610897321705... / 0.01092610897321646... | 191.8 |
| two particles M=32 | 192 | `--maxIterations 100000 --dualityGapThreshold 1e-12 --maxComplementarity 1e100` | from 64 parts | found primal-dual optimal solution | 137 | 7.439345652611025... / 7.439345652604660... | 34.3 |
| ten-dimensional smaller file | 640 | `--maxIterations 10000 --initialMatrixScalePrimal 1e30 --initialMatrixScaleDual 1e30 --maxComplementarity 1e100 --dualityGapThreshold 1e-12 --writeSolution y,z --primalErrorThreshold 1e-130 --dualErrorThreshold 1e-130` | from the single file | found primal-dual optimal solution | 443 | times only | 325.0 |

**The ten-dimensional rows with this release.** The scone command of this section for the
ten-dimensional file is that of 0.1.0, which read every matrix file in one way. This release
(0.2.0), whose solver is that of 0.1.1, reads a matrix file by default with
`--metric all` (`docs/OPTIONS.md`, `--metric`), as 0.1.1 does, and on these two files that takes
another route: with 0.1.1, 64 + 73 and 91 + 90 iterations (centring + path), against 88 + 74 and
87 + 96 in Table 1, and on the smaller file a median of 24.6667 s against 19.0 s, a ratio to SDPB
of 13 against 17. To repeat the row of Table 1, add `--metric unitarity`, with which 0.1.1 reads a
matrix file as 0.1.0 did: with it 0.1.1 wrote the same y as 0.1.0 on both files, with the same
iterations (88 + 74 and 87 + 96). That was run on the Xeon node only (table below). The command for
the smaller file:

    # ten-dimensional smaller file, with this release
    numactl --interleave=all /usr/bin/time build/scone --pmp <smaller ten-dimensional file> --out <dir> --threads 64 --metric unitarity

### The ten-dimensional files with version 0.1.1, whose reading of a matrix file this release keeps

| row | program, options | node type | runs | median (s) | centring + path | the same y as 0.1.0 on this file | ratio to SDPB |
|---|---|---|---|---|---|---|---|
| ten-dimensional smaller file | 0.1.0 (Table 1), options: none | EPYC 7543 | 3 | 18.964421 | 88 + 74 | - | 17 |
| ten-dimensional smaller file | 0.1.0, options: none | Xeon Gold 6148 | 3 | 31.5773 | 88 + 74 | - | - |
| ten-dimensional smaller file | 0.1.1 (the build before its last change), options: none (--metric all) | EPYC 7543 | 3 | 24.6667 | 64 + 73 | no | 13 |
| ten-dimensional smaller file | 0.1.1 (the code of the release), options: `--metric unitarity` | Xeon Gold 6148 | 3 | 31.3900 | 88 + 74 | yes | - |
| ten-dimensional larger file | 0.1.0 (Table 1), options: none | EPYC 7543 | 3 | 49.022774 | 87 + 96 | - | 13 |
| ten-dimensional larger file | 0.1.0, options: none | Xeon Gold 6148 | 3 | 83.3263 | 87 + 96 | - | - |
| ten-dimensional larger file | 0.1.1 (the build before its last change), options: none (--metric all) | EPYC 7543 | 3 | 62.1672 | 91 + 90 | no | 10 |
| ten-dimensional larger file | 0.1.1 (the code of the release), options: `--metric unitarity` | Xeon Gold 6148 | 3 | 82.3900 | 87 + 96 | yes | - |

## 6. Versions 0.1.0, 0.1.1 and 0.2.0

Every time of Table 1, and of sections 1 to 5 but the runs of 0.1.1 at the end of section 5, was
measured with scone 0.1.0. Table 1 has not
been timed again with version 0.1.1, nor with this release (0.2.0), whose solver is that
of 0.1.1 (`CHANGELOG.md` says what this release changes). For the rows of Table 1, with this
release:

- **The 22 rows read from cone files.** On these problems this release computes what 0.1.0
  computed. 0.1.1 reads a cone file as 0.1.0 does (its changes concern matrix files: the entry of
  0.1.1 in `CHANGELOG.md`), and on one cone file of each family a build of 0.1.1 wrote the same y
  as 0.1.0, in about the time of Table 1 (third table below). This release reads the same problems
  from cone files in format 3 and writes the same y as 0.1.1. This was checked, before the release,
  on the eleven files of Table 1 that are kept on a laptop (Apple M4 Max, 8 threads):
  the dual bound at its four sizes, two particles at its four sizes, and the single scalar at N=8,
  14 and 20. On each, 0.1.1 read the file as it was timed and this release read it in format 3;
  both certified it, with the same iterations, the same y.txt, byte for byte, and the same out.txt
  but for its line of the run time. On the 377 distinct problems that the tests of the package
  write, each given to 0.1.1 in the text that it reads and to this release in format 3, the two
  ended with the same exit status (0 on 237, 1 on 106, 3 on 34), wrote the same y.txt and out.txt
  where they wrote them (but for the line of the run time), and printed the same report but for
  the times, the version, the last line of this release and one message that names the version of
  the format. The pion files were not among them (no copy on that laptop).
- **The two ten-dimensional rows**, which read SDPB's matrix files, differ with the default options
  of this release, which are those of 0.1.1 (`--metric all` for a matrix file): medians of
  24.6667 s and 62.1672 s (measured with a build of 0.1.1, below) against the 19.0 s and 49.0 s of Table 1, on a node of the type of
  Table 1, and ratios to SDPB of 13 and 10 against 17 and 13. With `--metric unitarity` this
  release repeats the run of 0.1.0: with it 0.1.1 wrote the same y as 0.1.0, with the same
  iterations (last table).

What was measured with 0.1.1, on nodes of the type of Table 1 unless a row says otherwise:

- **The cone files.** 0.1.1 reads cone files as 0.1.0 does: on one cone file of each family it
  wrote the same y as 0.1.0, in about the time of Table 1 (third table below).
- **The ten-dimensional files.** Table 1 reads SDPB's matrix files for these two rows, and there
  0.1.1, with its default options, takes longer than 0.1.0. Its default reading of a matrix file
  (`--metric all`, `docs/OPTIONS.md`) computes the exact products, discards them on these files,
  reads the file a second time and computes the change of variables by Gram-Schmidt over all rows
  (`CHANGELOG.md` of 0.1.1). The medians of three runs are 24.6667 s and
  62.1672 s, against 19.0 s and 49.0 s in Table 1, and
  the ratios to SDPB become 13 and 10. With
  `--metric unitarity`, 0.1.1 reads these files as 0.1.0 does: the same y, the same iterations,
  and the times of 0.1.0; this was measured on the Xeon node only (last table).
- **The 24 problems from SDPB's matrix files** (runs of 0.1.1 per row: 3; 2 for pions N=20), with 0.1.0
  beside it in the same job where 0.1.0 certifies from the matrix file (second table).

These runs used a build of 0.1.1 made before its last change, the second attempt on a matrix
file (`docs/SDPB.md`, "A second attempt on a matrix file"). That change acts only after a first
run without a certificate, and every one of these runs was certified at its first run. The code
of the release was timed on this node type on a few small files only, with the same y.txt
(fourth table); on the two ten-dimensional files it was run on the Xeon node, with the same y
and the same iterations as the build above. The files of the 0.1.1 package differ from the
sources of the runs marked "the code of the release" in their comments only, and both build to
the same program.

### Which code each run is (by the md5 of its sources)

| version | binary md5 | node type | runs in runs_0.1.1.tsv |
|---|---|---|---|
| 0.1.0 (sources f377dd80) | 3799c54bc09f611138529e919a0f380a | EPYC 7543 | 82 |
| 0.1.1 before its last change (sources 0e3bc60a) | 8c23438a19befd0bd0b05b0b2b61f37a | EPYC 7543 | 106 |
| 0.1.1, the code of the release (sources d8924646) | 5f5c7e654689357e48533a4caf2b1036 | EPYC 7543 | 3 |
| 0.1.1, the code of the release (sources d8924646) | eade497758a470849634f0920bf919d3 | Xeon Gold 6148 | 26 |

### The 24 rows read from SDPB's matrix files: 0.1.1 before its last change (0e3bc60a) and 0.1.0 in the same job, EPYC 7543, 64 threads

Walls in s; medians unrounded; runs of 0.1.1 per row: 3; 2 for pions N=20. "0.1.0 in the job": run in alternation on the same node; "-" where 0.1.0 does not certify from the matrix file and was not run. SDPB = Table 1's SDPB time. Table 1 scone = 0.1.0 on the cone file (ten-dimensional files: on the matrix file). Route, second reading, iterations and ladder: the first 0.1.1 run. For the pions SDPB's time is on its best input D while scone reads the file as written, so "SDPB / 0.1.1" there is not like for like.

| row | 0.1.1 walls | 0.1.1 median | 0.1.0 walls (same job) | 0.1.0 median | 0.1.1 / 0.1.0 | SDPB | SDPB / 0.1.1 | Table 1 scone | 0.1.1 / Table 1 cell | route (0.1.1) | second reading (s) | centring + path | ladder |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| single scalar N=8 | 3.71, 3.69, 3.68 | 3.688 | 5.14, 5.09, 5.11 | 5.113 | 0.721 | 51.2 | 13.88 | 2.18 | 1.691 | exact products modulo primes | - | 36 + 39 | no |
| single scalar N=10 | 5.48, 5.08, 5.05 | 5.080 | 8.06, 8.10, 7.70 | 8.064 | 0.630 | 72.0 | 14.17 | 3.06 | 1.660 | exact products modulo primes | - | 40 + 36 | no |
| single scalar N=12 | 8.75, 8.71, 8.74 | 8.738 | 15.34, 15.31, 15.39 | 15.344 | 0.569 | 132.7 | 15.19 | 5.05 | 1.731 | exact products modulo primes | - | 45 + 37 | no |
| single scalar N=14 | 14.30, 14.11, 14.14 | 14.138 | 35.86, 35.85, 36.00 | 35.856 | 0.394 | 207.5 | 14.68 | 8.37 | 1.690 | exact products modulo primes | - | 55 + 41 | no |
| single scalar N=16 | 21.42, 23.37, 21.35 | 21.415 | 92.61, 92.68, 92.68 | 92.677 | 0.231 | 306.6 | 14.32 | 12.6 | 1.700 | exact products modulo primes | - | 62 + 41 | no |
| single scalar N=18 | 30.13, 30.13, 30.20 | 30.134 | - | - | - | 432.2 | 14.34 | 19.0 | 1.582 | exact products modulo primes | - | 75 + 39 | no |
| single scalar N=20 | 41.49, 41.43, 41.37 | 41.428 | - | - | - | 621.3 | 15.00 | 26.5 | 1.563 | exact products modulo primes | - | 67 + 44 | no |
| dual bound (0,0) | 2.29, 2.27, 2.31 | 2.294 | 2.29, 2.28, 2.29 | 2.289 | 1.002 | 31.4 | 13.69 | 1.34 | 1.705 | exact products modulo primes | - | 14 + 28 | no |
| dual bound (0,1) | 2.63, 2.46, 2.41 | 2.458 | 2.47, 2.45, 2.45 | 2.450 | 1.003 | 31.5 | 12.82 | 1.42 | 1.731 | exact products modulo primes | - | 17 + 28 | no |
| dual bound (2,1) | 5.15, 5.12, 5.07 | 5.116 | 5.05, 5.12, 5.06 | 5.062 | 1.011 | 56.8 | 11.10 | 2.87 | 1.783 | exact products modulo primes | - | 28 + 36 | no |
| dual bound (6,3) | 24.71, 24.91, 24.86 | 24.858 | 25.00, 24.98, 25.32 | 24.998 | 0.994 | 108.5 | 4.36 | 16.4 | 1.517 | Gram-Schmidt at 768 bits | 7.4 | 56 + 46 | no |
| pions N=12 | 75.80, 75.76, 75.58 | 75.757 | 48.91, 49.08, 49.55 | 49.084 | 1.543 | 191.8 | 2.53 | 15.8 | 4.790 | Gram-Schmidt at 768 bits | 19.3 | 106 + 106 | yes: mp192/dd 45 it |
| pions N=14 | 94.44, 95.14, 94.94 | 94.942 | 66.69, 66.12, 66.39 | 66.394 | 1.430 | 227.0 | 2.39 | 18.8 | 5.051 | Gram-Schmidt at 768 bits | 25.0 | 106 + 96 | yes: mp192/dd 32 it |
| pions N=16 | 125.81, 126.36, 126.36 | 126.357 | 88.51, 88.59, 88.46 | 88.514 | 1.428 | 273.4 | 2.16 | 22.4 | 5.642 | Gram-Schmidt at 768 bits | 32.4 | 82 + 100 | yes: mp192/dd 40 it |
| pions N=18 | 159.81, 159.59, 159.69 | 159.687 | 118.31, 113.80, 114.30 | 114.303 | 1.397 | 330.8 | 2.07 | 29.9 | 5.345 | Gram-Schmidt at 768 bits | 39.9 | 86 + 102 | yes: mp192/dd 38 it |
| pions N=20 | 201.59, 199.97 | 200.781 | 143.60, 144.82 | 144.210 | 1.392 | 393.3 | 1.96 | 35.8 | 5.611 | Gram-Schmidt at 768 bits | 47.8 | 94 + 103 | yes: mp192/dd 37 it |
| pions N=22 | 253.30, 253.38, 252.30 | 253.298 | 181.57, 181.50, 187.85 | 181.566 | 1.395 | 464.3 | 1.83 | 42.3 | 5.982 | Gram-Schmidt at 768 bits | 57.9 | 82 + 118 | yes: mp192/dd 38 it |
| pions N=23 | 277.33, 276.83, 275.95 | 276.830 | 208.40, 207.94, 208.65 | 208.397 | 1.328 | 506.8 | 1.83 | 48.1 | 5.753 | Gram-Schmidt at 768 bits | 62.2 | 84 + 107 | yes: mp192/dd 36 it |
| two particles M=32 | 6.36, 6.47, 6.42 | 6.423 | 8.80, 8.84, 8.84 | 8.837 | 0.727 | 34.3 | 5.34 | 2.38 | 2.700 | Gram-Schmidt at 768 bits | 1.2 | 46 + 23 | no |
| two particles M=64 | 24.49, 24.45, 24.43 | 24.445 | - | - | - | 83.5 | 3.42 | 7.91 | 3.090 | Gram-Schmidt at 768 bits | 3.9 | 67 + 24 | no |
| two particles M=128 | 109.75, 110.25, 110.15 | 110.154 | - | - | - | 242.2 | 2.20 | 36.9 | 2.986 | Gram-Schmidt at 768 bits | 11.9 | 83 + 27 | no |
| two particles M=256 | 581.60, 597.86, 581.43 | 581.600 | - | - | - | 782.5 | 1.35 | 174.2 | 3.339 | Gram-Schmidt at 768 bits | 34.1 | 105 + 31 | no |
| ten-dimensional smaller file | 24.67, 24.58, 24.67 | 24.667 | 18.89, 18.87, 18.85 | 18.868 | 1.307 | 325.0 | 13.18 | 19.0 | 1.301 | Gram-Schmidt at 768 bits | 5.2 | 64 + 73 | no |
| ten-dimensional larger file | 64.77, 62.17, 61.69 | 62.167 | 49.62, 49.33, 48.85 | 49.332 | 1.260 | 627.4 | 10.09 | 49.0 | 1.268 | Gram-Schmidt at 768 bits | 12.6 | 91 + 90 | no |

### Cone files: 0.1.1 before its last change and 0.1.0 in the same job, one run each (EPYC 7543)

| cone file | 0.1.1 wall | 0.1.0 wall | same y.txt | 0.1.0 median in Table 1 | 0.1.1 / that median | Table 1 uses it |
|---|---|---|---|---|---|---|
| single scalar, N=8 | 2.23 | 2.21 | yes | 2.1818 | 1.023 | yes |
| dual bound, (0,0) | 1.38 | 1.33 | yes | 1.3450 | 1.025 | yes |
| pions, N=12 | 15.90 | 16.08 | yes | 15.8152 | 1.005 | yes |
| two particles, M=32 | 2.45 | 2.50 | yes | 2.3787 | 1.029 | yes |
| ten-dimensional, smaller file | 10.42 | 10.36 | yes | 10.2402 (0.1.0 on this cone file, not a cell of Table 1; its runs are not in `docs/benchmarks/`) | 1.017 | no (Table 1 reads SDPB's matrix file) |

### 0.1.1, the code of the release (d8924646), on EPYC 7543: one run per file

| label | row | 0.1.1, the code of the release: wall | 0.1.1 before its last change: wall (first run) | same y.txt | route |
|---|---|---|---|---|---|
| calib | calibration | 2.15 | 2.19 | yes | exact products modulo primes |
| n10pmp | single scalar, N=10 | 4.99 | 5.48 | yes | exact products modulo primes |
| n8pmp | single scalar, N=8 | 3.63 | 3.71 | yes | exact products modulo primes |

### The ten-dimensional files, SDPB's matrix files: every timed run of scone (times and counts only)

| file | program, options | node | walls (s) | median (s) | SDPB (s) | SDPB / scone | centring + path |
|---|---|---|---|---|---|---|---|
| ten-dimensional, smaller file | 0.1.0, Table 1 cell, options: none (defaults) | EPYC 7543, 64 threads | 18.96, 18.78, 19.51 | 18.964421 | 325.0 | 17.14 (prints 17) | 88 + 74 |
| ten-dimensional, smaller file | 0.1.0, other timing runs, options: none (defaults) | Xeon Gold 6148, 40 threads | 31.61, 31.58, 31.55 | 31.5773 |  |  | 88 + 74 |
| ten-dimensional, smaller file | 0.1.0 (sources f377dd80), in the same job as 0.1.1, options: none (defaults) | EPYC 7543, 64 threads | 18.89, 18.87, 18.85 | 18.8681 | 325.0 | 17.22 (prints 17) | 88 + 74 |
| ten-dimensional, smaller file | 0.1.1 before its last change (sources 0e3bc60a), options: none (defaults) | EPYC 7543, 64 threads | 24.67, 24.58, 24.67 | 24.6667 | 325.0 | 13.18 (prints 13) | 64 + 73 |
| ten-dimensional, smaller file | 0.1.1, the code of the release (sources d8924646), with debug output, options: none (defaults) | Xeon Gold 6148, 40 threads | 38.60 | 38.6000 |  |  | 64 + 73 |
| ten-dimensional, smaller file | 0.1.1, the code of the release (sources d8924646), options: none (defaults) | Xeon Gold 6148, 40 threads | 38.45, 38.61, 38.62 | 38.6100 |  |  | 64 + 73 |
| ten-dimensional, smaller file | 0.1.1, the code of the release (sources d8924646), options: `--prec 256 --work double,dd` | Xeon Gold 6148, 40 threads | 29.00, 28.98, 29.03 | 29.0000 |  |  | 64 + 72 |
| ten-dimensional, smaller file | 0.1.1, the code of the release (sources d8924646), options: `--metric unitarity` | Xeon Gold 6148, 40 threads | 31.46, 31.39, 31.34 | 31.3900 |  |  | 88 + 74 |
| ten-dimensional, smaller file | 0.1.1, the code of the release (sources d8924646), options: `--metric unitarity --prec 256 --work double,dd` | Xeon Gold 6148, 40 threads | 22.32, 22.17, 22.22 | 22.2200 |  |  | 88 + 81 |
| ten-dimensional, larger file | 0.1.0, Table 1 cell, options: none (defaults) | EPYC 7543, 64 threads | 49.36, 49.02, 48.96 | 49.022774 | 627.4 | 12.80 (prints 13) | 87 + 96 |
| ten-dimensional, larger file | 0.1.0, other timing runs, options: none (defaults) | Xeon Gold 6148, 40 threads | 83.38, 83.22, 83.33 | 83.3263 |  |  | 87 + 96 |
| ten-dimensional, larger file | 0.1.0 (sources f377dd80), in the same job as 0.1.1, options: none (defaults) | EPYC 7543, 64 threads | 49.62, 49.33, 48.85 | 49.3315 | 627.4 | 12.72 (prints 13) | 87 + 96 |
| ten-dimensional, larger file | 0.1.1 before its last change (sources 0e3bc60a), options: none (defaults) | EPYC 7543, 64 threads | 64.77, 62.17, 61.69 | 62.1672 | 627.4 | 10.09 (prints 10) | 91 + 90 |
| ten-dimensional, larger file | 0.1.1, the code of the release (sources d8924646), with debug output, options: none (defaults) | Xeon Gold 6148, 40 threads | 99.08 | 99.0800 |  |  | 91 + 90 |
| ten-dimensional, larger file | 0.1.1, the code of the release (sources d8924646), options: none (defaults) | Xeon Gold 6148, 40 threads | 98.54, 98.66, 98.72 | 98.6600 |  |  | 91 + 90 |
| ten-dimensional, larger file | 0.1.1, the code of the release (sources d8924646), options: `--prec 256 --work dd` | Xeon Gold 6148, 40 threads | 84.88, 84.67, 84.65 | 84.6700 |  |  | 91 + 90 |
| ten-dimensional, larger file | 0.1.1, the code of the release (sources d8924646), options: `--metric unitarity` | Xeon Gold 6148, 40 threads | 82.35, 82.40, 82.39 | 82.3900 |  |  | 87 + 96 |
| ten-dimensional, larger file | 0.1.1, the code of the release (sources d8924646), options: `--metric unitarity --prec 256 --work dd` | Xeon Gold 6148, 40 threads | 67.93, 67.98, 68.18 | 67.9800 |  |  | 87 + 96 |

## What the records do not hold

- The full SHA-256 of SDPB's image: the jobs recorded its first 16 hex digits only, and
  the job of the ten-dimensional smaller file recorded none; no log of how the image was made was kept.
- A checksum of the job script taken by the jobs of the dual bound and of the smaller
  ten-dimensional file (section 1 says how each script is identified).
- A checksum of a cone file taken when scone timed it: the size was recorded, and the checksum
  comes from when the file was written or uploaded (section 4).
- The versions of GMP, MPFR and libgomp, and the BIOS, the kernel and the clock settings of the
  nodes.
- The defaults of the SDPB options that `sdpb --help` does not print.
- How the MPI processes were placed in the pion runs of SDPB.
- Times of the code of the 0.1.1 release on the inputs of Table 1 on this node type, beyond the few files of
  section 6, and any time of version 0.2.0.
