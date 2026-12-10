#!/usr/bin/env python3
"""Cross-check of every constraint kind of the native format against SDPB.

    python3 tests/cross_sdpb.py [--seeds 1,2,3] [--scone build/scone] [--sdpb-dir DIR]

For each seed a random problem with all kinds of constraints (U, D, L, E, Q, P, H, C)
is written twice: as a native .cone file, and as an SDPB matrix file in which every
constraint is spelled out as a real symmetric matrix by the TEXTBOOK embedding, not the
one scone uses internally:

    D, Q   [[t, z], [conj z, t]] as a 4 x 4 real matrix      (scone: 2 x 2)
    H      [[Re M, -Im M], [Im M, Re M]]
    C      [[1, S], [S^dagger, 1]] as an 8k... 4k x 4k real matrix   (scone: 2k x 2k)
    E      eliminated here by an explicit substitution written in exact rationals

Both are solved and the optima compared.  Needs SDPB's two programs, pmp2sdp and sdpb.  They are looked for
in the directory of --sdpb-dir if that is given, otherwise in the directory that the environment variable
SCONE_SDPB_DIR names, otherwise on the search path; mpirun, if it is on the search path, starts sdpb with
two processes.  Where the two programs are not found nothing is compared: the script says so in one line
and ends with exit status 0 (it is not part of tests/run.py, which needs no SDPB).
"""
import argparse
import json
import os
import random
import re
import shutil
import subprocess
import sys
from fractions import Fraction as Fr

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def frs(x):
    """exact decimal string of a rational whose denominator divides a power of ten"""
    assert isinstance(x, Fr)
    k = 0
    while (10 ** k) % x.denominator != 0:
        k += 1
        assert k < 80, "only decimal rationals are written"
    num = x.numerator * (10 ** k // x.denominator)
    s = str(abs(num)).rjust(k + 1, "0")
    out = s[:len(s) - k] + ("." + s[len(s) - k:] if k else "")
    return ("-" if num < 0 else "") + out


def rnd(rng, scale=1.0):
    return Fr(rng.randint(-1000, 1000), 1000) * Fr(scale).limit_denominator(1000)


class Aff:
    """affine function c0 + p.y with exact rational coefficients (real)"""
    def __init__(self, n, c0=0, p=None):
        self.n = n
        self.c0 = Fr(c0)
        self.p = [Fr(0)] * n if p is None else [Fr(x) for x in p]

    def __add__(self, o):
        o = o if isinstance(o, Aff) else Aff(self.n, o)
        return Aff(self.n, self.c0 + o.c0, [a + b for a, b in zip(self.p, o.p)])

    def __neg__(self):
        return Aff(self.n, -self.c0, [-a for a in self.p])

    def __sub__(self, o):
        return self + (-(o if isinstance(o, Aff) else Aff(self.n, o)))

    def row(self):
        return [self.c0] + self.p


def rand_aff(rng, n, c0, scale):
    return Aff(n, c0, [rnd(rng, scale) for _ in range(n)])


def build(seed, n=10):
    rng = random.Random(seed)
    cone = ["scone-cone-problem 2", f"n {n}"]
    obj = [rnd(rng) for _ in range(n)]
    cone.append("objective " + " ".join(frs(x) for x in obj) + " 0")
    blocks = []   # real symmetric matrices of Aff, for SDPB

    def zero():
        return Aff(n)

    def herm_to_real(M):
        """M: d x d of (re, im) Aff pairs (Hermitian) -> real 2d x 2d [[A, -B], [B, A]]"""
        d = len(M)
        R = [[zero() for _ in range(2 * d)] for _ in range(2 * d)]
        for i in range(d):
            for j in range(d):
                re, im = M[i][j]
                R[i][j] = re
                R[d + i][d + j] = re
                R[d + i][j] = im
                R[i][d + j] = -im
        return R

    # boundedness: every pair of variables in a disc of radius 3
    for k in range(0, n, 2):
        j = (k + 1) % n
        s = [(Fr(0), Fr(0))] * n
        s = list(s)
        s[k] = (Fr(1), Fr(0))
        s[j] = (Fr(0), Fr(1))
        cone.append("D 3 0 0 " + " ".join(f"{frs(a)} {frs(b)}" for a, b in s))
        re = Aff(n, 0, [a for a, _ in s])
        im = Aff(n, 0, [b for _, b in s])
        t = Aff(n, 3)
        blocks.append(herm_to_real([[(t, zero()), (re, -im)], [(re, im), (t, zero())]]))
    # U: |1 + i g.y| <= 1
    for _ in range(3):
        g = [(rnd(rng, 0.3), rnd(rng, 0.3)) for _ in range(n)]
        cone.append("U " + " ".join(f"{frs(a)} {frs(b)}" for a, b in g))
        gre = Aff(n, 0, [a for a, _ in g])
        gim = Aff(n, 0, [b for _, b in g])
        # S = 1 + i g.y = (1 - Im g.y) + i Re g.y
        sre, sim = Aff(n, 1) - gim, gre
        one = Aff(n, 1)
        blocks.append(herm_to_real([[(one, zero()), (sre, -sim)], [(sre, sim), (one, zero())]]))
    # D with a centre and a radius
    for _ in range(3):
        eta = Fr(rng.randint(500, 1500), 1000)
        s0 = (rnd(rng, 0.2), rnd(rng, 0.2))
        s = [(rnd(rng, 0.4), rnd(rng, 0.4)) for _ in range(n)]
        cone.append(f"D {frs(eta)} {frs(s0[0])} {frs(s0[1])} " + " ".join(f"{frs(a)} {frs(b)}" for a, b in s))
        re = Aff(n, s0[0], [a for a, _ in s])
        im = Aff(n, s0[1], [b for _, b in s])
        t = Aff(n, eta)
        blocks.append(herm_to_real([[(t, zero()), (re, -im)], [(re, im), (t, zero())]]))
    # L
    for _ in range(5):
        a = rand_aff(rng, n, 1, 0.5)
        cone.append("L " + " ".join(frs(x) for x in a.row()))
        blocks.append([[a]])
    # Q: t(y) >= |z(y)|
    for _ in range(3):
        t = rand_aff(rng, n, 1, 0.3)
        zr = rand_aff(rng, n, rnd(rng, 0.2), 0.5)
        zi = rand_aff(rng, n, rnd(rng, 0.2), 0.5)
        zz = " ".join(f"{frs(a)} {frs(b)}" for a, b in zip(zr.row(), zi.row()))
        cone.append("Q " + " ".join(frs(x) for x in t.row()) + " " + zz)
        blocks.append(herm_to_real([[(t, zero()), (zr, -zi)], [(zr, zi), (t, zero())]]))
    # P d
    for d in (3, 4):
        M = [[None] * d for _ in range(d)]
        cone.append(f"P {d}")
        for i in range(d):
            for j in range(i + 1):
                a = rand_aff(rng, n, 1 if i == j else rnd(rng, 0.2), 0.4)
                M[i][j] = M[j][i] = a
                cone.append(" ".join(frs(x) for x in a.row()))
        blocks.append(M)
    # H d
    for d in (2, 3):
        M = [[None] * d for _ in range(d)]
        cone.append(f"H {d}")
        for i in range(d):
            for j in range(i + 1):
                re = rand_aff(rng, n, 1 if i == j else rnd(rng, 0.2), 0.4)
                im = zero() if i == j else rand_aff(rng, n, rnd(rng, 0.2), 0.4)
                M[i][j] = (re, im)
                M[j][i] = (re, -im)
                cone.append(" ".join(f"{frs(a)} {frs(b)}" for a, b in zip(re.row(), im.row())))
        blocks.append(herm_to_real(M))
    # C k: complex symmetric S, norm <= 1, written for SDPB as the Hermitian [[1, S], [S^dagger, 1]]
    for k in (1, 2, 3):
        S = [[None] * k for _ in range(k)]
        cone.append(f"C {k}")
        for i in range(k):
            for j in range(i + 1):
                re = rand_aff(rng, n, rnd(rng, 0.2), 0.3)
                im = rand_aff(rng, n, rnd(rng, 0.2), 0.3)
                S[i][j] = S[j][i] = (re, im)
                cone.append(" ".join(f"{frs(a)} {frs(b)}" for a, b in zip(re.row(), im.row())))
        one, zr = Aff(n, 1), zero()
        Hm = [[None] * (2 * k) for _ in range(2 * k)]
        for i in range(k):
            for j in range(k):
                Hm[i][j] = (one if i == j else zr, zr)
                Hm[k + i][k + j] = (one if i == j else zr, zr)
                re, im = S[i][j]
                Hm[i][k + j] = (re, im)            # S
                Hm[k + j][i] = (re, -im)           # S^dagger: conj(S_ij) at (j, i)
        blocks.append(herm_to_real(Hm))
    # E: two equalities; for SDPB substitute them out exactly
    eqs = []
    for _ in range(2):
        e = rand_aff(rng, n, rnd(rng, 0.1), 1.0)
        eqs.append(e)
        cone.append("E " + " ".join(frs(x) for x in e.row()))
    return n, obj, blocks, eqs, "\n".join(cone) + "\n"


def substitute(n, obj, blocks, eqs):
    """Eliminate len(eqs) variables exactly (rationals); returns the reduced objective (with constant) and blocks."""
    rows = [[e.c0] + e.p for e in eqs]   # c0 + p.y = 0
    piv = []
    for r in range(len(rows)):
        col = max((c for c in range(1, n + 1) if c not in piv), key=lambda c: abs(rows[r][c]))
        assert rows[r][col] != 0
        piv.append(col)
        f = rows[r][col]
        rows[r] = [x / f for x in rows[r]]
        for r2 in range(len(rows)):
            if r2 != r and rows[r2][col] != 0:
                g = rows[r2][col]
                rows[r2] = [a - g * b for a, b in zip(rows[r2], rows[r])]
    free = [c for c in range(1, n + 1) if c not in piv]

    def red(row):   # row = [c0, p_1..p_n] -> [c0', p_free...]
        c0 = row[0]
        out = {c: row[c] for c in free}
        for r, col in enumerate(piv):
            a = row[col]
            if a == 0:
                continue
            c0 -= a * rows[r][0]
            for c in free:
                out[c] -= a * rows[r][c]
        return [c0] + [out[c] for c in free]

    obj_r = red([Fr(0)] + obj)
    blocks_r = [[[red(a.row()) for a in line] for line in M] for M in blocks]
    return len(free), obj_r, blocks_r


def write_pmp(path, nf, obj_r, blocks_r):
    """SDPB matrix file: variables z = (y_free..., 1); maximise obj.z; sum_k z_k M_k >= 0"""
    def s(x):
        # exact decimal expansion is not available for general rationals: 60 digits are ample here
        return format_fr(x)

    out = {"objective": [s(x) for x in obj_r[1:]] + [s(obj_r[0])],
           "normalization": ["0"] * nf + ["1"],
           "PositiveMatrixWithPrefactorArray": []}
    for M in blocks_r:
        d = len(M)
        pol = [[[[s(x)] for x in (M[i][j][1:] + [M[i][j][0]])] for j in range(d)] for i in range(d)]
        out["PositiveMatrixWithPrefactorArray"].append({"prefactor": {"base": "1", "constant": "1", "poles": []}, "polynomials": pol})
    with open(path, "w") as f:
        json.dump(out, f)


def format_fr(x, digits=90):
    sign = "-" if x < 0 else ""
    x = abs(x)
    ip = x.numerator // x.denominator
    rem = x - ip
    frac = (rem * 10 ** digits)
    fp = frac.numerator // frac.denominator
    return f"{sign}{ip}.{str(fp).rjust(digits, '0')}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", default="1,2,3")
    ap.add_argument("--scone", default=os.path.join(ROOT, "build", "scone"))
    ap.add_argument("--sdpb-dir", default=os.environ.get("SCONE_SDPB_DIR", ""),
                    help="the directory of pmp2sdp and sdpb (default: the environment variable SCONE_SDPB_DIR, or else the search path)")
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    # SDPB's programs: in the directory that was named, or on the search path
    where = (lambda name: shutil.which(name, path=a.sdpb_dir)) if a.sdpb_dir else shutil.which
    pmp2sdp, sdpb = where("pmp2sdp"), where("sdpb")
    if not pmp2sdp or not sdpb:
        print("skipped: SDPB's programs pmp2sdp and sdpb were not found %s; nothing was compared "
              "(put them on the search path, or name their directory with --sdpb-dir or the environment variable SCONE_SDPB_DIR)"
              % (("in " + a.sdpb_dir) if a.sdpb_dir else "on the search path"))
        sys.exit(0)
    mpirun = shutil.which("mpirun")
    launch = [mpirun, "-n", "2"] if mpirun else []
    out = os.path.join(ROOT, "build", "tests", "cross")
    os.makedirs(out, exist_ok=True)
    failed = 0
    for seed in [int(x) for x in a.seeds.split(",")]:
        n, obj, blocks, eqs, text = build(seed)
        cpath = os.path.join(out, f"seed{seed}.cone")
        open(cpath, "w").write(text)
        nf, obj_r, blocks_r = substitute(n, obj, blocks, eqs)
        jpath = os.path.join(out, f"seed{seed}.json")
        write_pmp(jpath, nf, obj_r, blocks_r)
        # scone on the native file
        r1 = subprocess.run([a.scone, "--cone", cpath, "--out", os.path.join(out, f"seed{seed}_scone"), "--quiet", "--threads", "2",
                             "--gap", "1e-14"], capture_output=True, text=True)
        m = re.search(r"bound: b\.y\s+=\s+(\S+)", r1.stdout)
        v_scone = float(m.group(1)) if m else float("nan")
        feas = re.search(r"(\d+) of (\d+) constraints violated", r1.stdout)
        # SDPB on the matrix file
        sdp, ck, so = (os.path.join(out, f"seed{seed}_{x}") for x in ("sdp", "ck", "sdpb"))
        for d in (sdp, ck, so):
            shutil.rmtree(d, ignore_errors=True)
        env = dict(os.environ, OMP_NUM_THREADS="1")
        r2 = subprocess.run([pmp2sdp, "--precision=512", f"--input={jpath}", f"--output={sdp}"],
                            capture_output=True, text=True, env=env)
        r3 = subprocess.run(launch + [sdpb, "--precision", "512", "-s", sdp, "-o", so, "-c", ck,
                             "--dualityGapThreshold", "1e-20", "--initialMatrixScalePrimal", "1e10", "--initialMatrixScaleDual", "1e10",
                             "--maxComplementarity", "1e100", "--verbosity", "0"], capture_output=True, text=True, env=env)
        v_sdpb = float("nan")
        reason = "no out.txt"
        try:
            txt = open(os.path.join(so, "out.txt")).read()
            v_sdpb = float(re.search(r"dualObjective\s*=\s*([-+0-9.eE]+)", txt).group(1))
            reason = re.search(r'terminateReason\s*=\s*"([^"]*)"', txt).group(1)
        except Exception:
            pass
        ok = (r1.returncode == 0 and feas is not None and feas.group(1) == "0" and reason.startswith("found primal-dual optimal")
              and abs(v_scone - v_sdpb) <= 1e-10 * max(1.0, abs(v_sdpb)))
        print(f"{'ok  ' if ok else 'FAIL'} seed {seed}: scone {v_scone:.15f}   SDPB {v_sdpb:.15f}   ({reason}; scone exit {r1.returncode})")
        if not ok:
            failed += 1
            print("\n".join("      " + ln for ln in (r1.stdout + r1.stderr).strip().split("\n")[-12:]))
            if r2.returncode or r3.returncode:
                print("      pmp2sdp/sdpb:", (r2.stderr + r3.stderr)[-600:])
        if not a.keep:
            for d in (sdp, ck):
                shutil.rmtree(d, ignore_errors=True)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
