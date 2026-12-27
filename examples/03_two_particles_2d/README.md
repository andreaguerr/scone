# Example 3: a two-particle bootstrap problem in two dimensions

The problem of "The S-matrix bootstrap IV: multiple amplitudes" (arXiv:1905.06905) at
equal masses: two particles of mass 1, particle 1 odd and particle 2 even under a Z2
symmetry, cubic couplings g112 and g222 = -g112. Maximise g112^2 over amplitudes that
are analytic, crossing symmetric and unitary. The 45 unknowns are g112^2, four constants
and the discontinuities of the five amplitudes at 8 energies each. The comments in
`problem.cone` name every unknown and every record: unitarity at 15 energies in each of
the two sectors (records `C 2` and `U`), conditions at the threshold (`E`), and the
limit of infinite energy (`P`).

The optimum of this file is 4.8391906773. The exact maximum of the continuum problem is
3 sqrt 3 = 5.196152... (the three-state Potts model), and the file does not approximate
it. It gives each discontinuity 8 values only, too few for the extremal amplitudes. And
it imposes unitarity at 15 energies in each sector and nowhere else; between them the
amplitudes of its solution exceed |S| = 1. It is an example of an input, not a converged
bound.

    cd examples/03_two_particles_2d
    ../../build/scone --cone problem.cone --out out --threads 2

`expected_output.txt` and `expected_out.txt` are the report and the file `out/out.txt`
of one run, with every time replaced by the letter T.

`README.md` of the top folder, "A sequence of similar problems", uses this file for a hot
start: it takes the three unitarity conditions at the energy s = 29.9 out of the file,
solves what is left, and solves the whole file from there.
