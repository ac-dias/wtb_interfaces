#!/usr/bin/env python3
"""CP2K H(R) and S(R) (Gaussian basis, Quickstep) -> WanTiBEXOS tight-binding file and basis file.

    python3 cp2k2wtb.py PROJECT.out [-o OUTDIR] [--name cp2k] [--efermi EV] [--rmatrix]
                        [--formfactor --mesh NGX NGY NGZ [--ff-ecut 100] [--ff-spacing 0.2] [--yes]]
                        [--basis-file FILE ...]

Reads the output (log) of a CP2K run with k-points and, next to it, the
real-space matrices it writes with

    &DFT
      &KPOINTS ... &END KPOINTS            (needed: without k-points CP2K writes
                                            the matrix summed over the images)
      &PRINT
        &KS_CSR_WRITE
          REAL_SPACE T
        &END KS_CSR_WRITE
        &S_CSR_WRITE
          REAL_SPACE T
        &END S_CSR_WRITE
      &END PRINT

and writes

  <name>-<TYPE>.dat   H(R) - E0 S(R) and S(R) in the non-orthogonal WanTiBEXOS
                      layout (as siesta2wtb.py --format text, DFT= S), eV and
                      Angstrom, Fermi level 0
  basis_set-<TYPE>    bindex species x y z l m spin orbital
  <name>-<TYPE>_r.dat with --rmatrix: <m,0|r|n,R> of the basis (Angstrom), in the
                      layout of siesta2wtb.py --rmatrix (BSE_CENTER_FILE)
  <name>-<TYPE>_ff.bin with --formfactor: the form factors <m,0|exp(iQ.r)|n,R>
                      (BSE_FF_FILE), for the Q of the BSE mesh --mesh and the G
                      up to --ff-ecut eV

TYPE is NP (RKS) or SP (UKS: the up block, then the down block). There is no
SOC: CP2K has spin-orbit coupling only after the SCF (band structure, GW,
TDDFPT) and does not write that Hamiltonian.

Files (qs_scf_csr_write.F): <PROJECT>-KS_SPIN_<s>_R_<ic>-1_0.csr and
<PROJECT>-S_SPIN_1_R_<ic>-1_0.csr, one per spin and image ic, in Hartree; the
log lists the cell of each image ('KS CSR write| N periodic images'). Each
line of a text .csr is 'i j value' (1-based), i the orbital of the home cell
and j the one of the image: H_ij(R) = <i,0|H|j,R>. CP2K's images refer to the
atoms wrapped into the cell (fractional coordinates in [-1/2, 1/2), its pbc());
the blocks are moved to the R of the positions of the log (wrap_shift), the
ones basis_set-* lists (found on the overlap: with the raw image R the
orbital names fail the s-shell test, with the shifted one they pass).

Energy zero E0: the Fermi level of the log ('Fermi energy:' of the last SCF
step, with smearing), or --efermi (eV).

Orbitals: atom by atom; for each atom the sets of its basis, for each set its
shells (as in the basis file), for each shell the spherical functions
m = -l..l (sgf_symbol: p in the order y z x), the convention of sisl, so the
names of basis_set-* need no conversion. The shells come from the
'BASIS SET INFORMATION' section of the log; the atoms and the cell from
'ATOMIC COORDINATES IN ANGSTROM' and 'CELL| Vector'.

--rmatrix and --formfactor rebuild the basis from the basis file of the run
(BASIS_SET_FILE_NAME, full precision; the shells must match the log):
contracted Gaussians, coefficients on normalized primitives, each contraction
normalized, times real spherical harmonics. --rmatrix integrates numerically
(bipolar coordinates, as yaehmop2wtb.py) for the atom pairs with a non-zero
block of CP2K's S; --formfactor sums on a real-space grid (as siesta2wtb.py).
Both print the overlap of their own integration against CP2K's S, which checks
the exponents, normalization, signs and order.

Needs numpy.
"""
import argparse
import glob
import re
import sys
from pathlib import Path

import struct
import os
import numpy as np

HARTREE = 27.211386245988          # eV
BOHR = 0.529177210903              # Angstrom

ORBITAL_NAME = {(0, 0): "s",
                (1, -1): "py", (1, 0): "pz", (1, 1): "px",
                (2, -2): "dxy", (2, -1): "dyz", (2, 0): "dz2", (2, 1): "dxz", (2, 2): "dx2-y2",
                (3, -3): "fy(3x2-y2)", (3, -2): "fxyz", (3, -1): "fyz2", (3, 0): "fz3",
                (3, 1): "fxz2", (3, 2): "fz(x2-y2)", (3, 3): "fx(x2-3y2)"}


def orbital_name(l, m):
    """s, px, ..., the last column of basis_set-*"""
    return ORBITAL_NAME.get((int(l), int(m)), "l%dm%d" % (int(l), int(m)))


# ------------------------------------------------------------------ log
def read_log(path):
    """cell (A), atoms [(kind index, element, xyz A)], kinds {index: (name, basis name, [l of each
    shell])}, image cells [R] (index ic - 1), spin count, Fermi level (Hartree) and project name"""
    text = Path(path).read_text(errors="replace")
    lines = text.splitlines()
    cell = []
    for v in "abc":
        m = re.findall(r"CELL\| Vector %s \[angstrom\]:\s+(\S+)\s+(\S+)\s+(\S+)" % v, text)
        if not m:
            raise SystemExit(f"{path}: no 'CELL| Vector {v}' line")
        cell.append([float(x) for x in m[0]])
    # the log prints the cell with 3 decimals: take it from the input file when it is there
    m = re.search(r"\| Input file name\s+(\S+)", text)
    inp = Path(path).resolve().parent / m.group(1) if m else None
    exact = cell_from_input(inp) if inp is not None and inp.is_file() else None
    if exact is None:
        print("WARNING: cell from the log (3 decimals); the input file was not found or has no plain "
              "&CELL A B C / ABC", file=sys.stderr)
    else:
        cell = exact
    cell = np.array(cell)

    atoms = []
    i = next((k for k, l in enumerate(lines) if "ATOMIC COORDINATES IN ANGSTROM" in l), None)
    if i is None:
        raise SystemExit(f"{path}: no 'ATOMIC COORDINATES IN ANGSTROM' table")
    for l in lines[i + 3:]:
        p = l.split()
        if len(p) < 7 or not p[0].isdigit():
            if atoms:
                break
            continue
        atoms.append((int(p[1]), p[2], np.array([float(x) for x in p[4:7]])))

    kinds = {}
    i = next((k for k, l in enumerate(lines) if "BASIS SET INFORMATION" in l), None)
    if i is None:
        raise SystemExit(f"{path}: no 'BASIS SET INFORMATION' section")
    cur = None
    for l in lines[i + 1:]:
        if "ATOMIC KIND INFORMATION" in l or "POTENTIAL INFORMATION" in l:
            break                                       # the kinds again, with Cartesian functions
        m = re.match(r"\s+(\d+)\. Atomic kind:\s+(\S+)", l)
        if m:
            cur = int(m.group(1))
            kinds.setdefault(cur, [m.group(2), None, []])
            continue
        if cur is None:
            continue
        m = re.match(r"\s+Orbital Basis Set\s+(\S+)", l)
        if m and kinds[cur][1] is None:
            kinds[cur][1] = m.group(1)
            continue
        m = re.match(r"\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+\S+\s+\S+\s*$", l)
        if m:
            kinds[cur][2].append(int(m.group(4)))
            continue
        if re.match(r"\s*(POTENTIAL INFORMATION|MOLECULE KIND INFORMATION|\s*MODULE)", l):
            break

    m = re.findall(r"KS CSR write\|\s+(\d+) periodic images\s*\n\s*Number\s+X\s+Y\s+Z\s*\n((?:\s+\d+\s+-?\d+\s+-?\d+\s+-?\d+\s*\n)+)",
                   text)
    if not m:
        raise SystemExit(f"{path}: no 'KS CSR write| ... periodic images' table: run with &KPOINTS and "
                         "&KS_CSR_WRITE REAL_SPACE T")
    n, body = m[-1]
    images = [tuple(int(x) for x in l.split()[1:4]) for l in body.strip().splitlines()]
    if len(images) != int(n):
        raise SystemExit(f"{path}: {len(images)} images listed, the header says {n}")
    m = re.search(r"DFT\| Number of spin states\s+(\d+)", text)
    nspin = int(m.group(1)) if m else 1
    fermi = re.findall(r"Fermi energy:\s+(\S+)", text)
    proj = re.findall(r"GLOBAL\| Project name\s+(\S+)", text)
    return dict(text=text, dir=str(Path(path).resolve().parent),
                cell=cell, atoms=atoms, kinds=kinds, images=images, nspin=nspin,
                fermi=float(fermi[-1]) if fermi else None, project=proj[0] if proj else Path(path).stem)


def cell_from_input(inp):
    """the cell (A) of the &CELL section of a CP2K input: A B C vectors, or ABC (+ ALPHA_BETA_GAMMA);
    None when it is given otherwise (CELL_FILE_NAME, other units, ...)"""
    m = re.search(r"&CELL\b(.*?)&END\s+CELL", Path(inp).read_text(errors="replace"), re.S | re.I)
    if not m:
        return None
    kw = {}
    for l in m.group(1).splitlines():
        p = l.split("!")[0].split("#")[0].split()
        if p:
            kw[p[0].upper()] = p[1:]
    if "UNIT" in kw and kw["UNIT"][0].upper() not in ("ANGSTROM", "A"):
        return None
    try:
        if all(k in kw for k in "ABC"):
            return np.array([[float(x) for x in kw[k][-3:]] for k in "ABC"])
        if "ABC" in kw:
            a, b, c = (float(x) for x in kw["ABC"][-3:])
            al, be, ga = np.radians([float(x) for x in kw.get("ALPHA_BETA_GAMMA", [90, 90, 90])[-3:]])
            cx, cy = c * np.cos(be), c * (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
            return np.array([[a, 0, 0], [b * np.cos(ga), b * np.sin(ga), 0],
                             [cx, cy, np.sqrt(c * c - cx * cx - cy * cy)]])
    except ValueError:
        return None
    return None


def read_csr(path, n):
    """dense (n, n) from a text .csr of CP2K ('i j value', 1-based)"""
    M = np.zeros((n, n))
    if Path(path).stat().st_size == 0:                 # an image with no element above the threshold
        return M
    d = np.loadtxt(path, ndmin=2)
    if d.size:
        M[d[:, 0].astype(int) - 1, d[:, 1].astype(int) - 1] = d[:, 2]
    return M


def find_csr(folder, project, what, spin, ic):
    pat = str(Path(folder) / f"{project}-{what}_SPIN_{spin}_R_{ic}-*.csr")
    hits = sorted(glob.glob(pat))
    if not hits:
        raise SystemExit(f"no file {pat} (&{what}_CSR_WRITE with REAL_SPACE T; BINARY F)")
    return hits[-1]


def wrap_shift(log):
    """n_a (integer, per atom) with r'_a = r_a - n_a.cell the position CP2K's images refer to:
    the fractional coordinates taken to [-1/2, 1/2) with ANINT, as its pbc() does"""
    f = np.array([xyz for _, _, xyz in log["atoms"]]) @ np.linalg.inv(log["cell"])
    near = np.abs(np.abs(f - np.trunc(f)) - 0.5) < 1e-5
    if near.any():
        print("WARNING: an atom lies at half a lattice vector: CP2K's choice of its image may differ "
              "(check the bands)", file=sys.stderr)
    return (np.sign(f) * np.floor(np.abs(f) + 0.5)).astype(int)


def real_space(log, folder, e0):
    """{R: (H(R) - e0 S(R), S(R))} in eV, (nspin n)^2 blocks, R integer, H_ij(R) = <i,0|H|j,R>
    for the atoms at the positions of the log. CP2K's image ic holds the blocks of atom b at
    r'_b + R with r' the positions wrapped into the cell (wrap_shift); with r'_a = r_a - n_a.cell
    that block is the one of R + n_a - n_b for the positions of the log"""
    n = norb(log)
    ns = log["nspin"]
    first = np.cumsum([0] + [sum(2 * l + 1 for l in log["kinds"][k][2]) for k, _, _ in log["atoms"]])
    nat = len(log["atoms"])
    nsh = wrap_shift(log)
    out = {}

    def block(R):
        if R not in out:
            out[R] = (np.zeros((ns * n, ns * n)), np.zeros((ns * n, ns * n)))
        return out[R]

    for ic, R in enumerate(log["images"], start=1):
        S = read_csr(find_csr(folder, log["project"], "S", 1, ic), n)
        Hs = [read_csr(find_csr(folder, log["project"], "KS", s + 1, ic), n) for s in range(ns)]
        for a in range(nat):
            ia = slice(first[a], first[a + 1])
            for b in range(nat):
                ib = slice(first[b], first[b + 1])
                if not S[ia, ib].any() and not any(h[ia, ib].any() for h in Hs):
                    continue
                H, SS = block(tuple(int(x) for x in np.array(R) + nsh[a] - nsh[b]))
                for s in range(ns):
                    o = s * n
                    H[o + first[a]:o + first[a + 1], o + first[b]:o + first[b + 1]] = Hs[s][ia, ib]
                    SS[o + first[a]:o + first[a + 1], o + first[b]:o + first[b + 1]] = S[ia, ib]
    for R, (H, SS) in out.items():
        out[R] = ((H - e0 * SS) * HARTREE, SS)
    herm = max(np.abs(out[R][0] - out[tuple(-x for x in R)][0].T).max()
               for R in out if tuple(-x for x in R) in out)
    if any(tuple(-x for x in R) not in out for R in out):
        print("WARNING: some image R has no -R", file=sys.stderr)
    if herm > 1e-6:
        print(f"WARNING: H(R) - H(-R)^T up to {herm:.1e} eV", file=sys.stderr)
    return dict(sorted(out.items(), key=lambda kv: (sum(map(abs, kv[0])), kv[0])))


def norb(log):
    return sum(sum(2 * l + 1 for l in log["kinds"][k][2]) for k, _, _ in log["atoms"])


def basis_labels(log):
    """[(element, xyz A, l, m)] per orbital"""
    out = []
    for k, el, xyz in log["atoms"]:
        for l in log["kinds"][k][2]:
            out += [(el, xyz, l, m) for m in range(-l, l + 1)]
    return out


# ------------------------------------------------------------------ Gaussian basis (--rmatrix, --formfactor)
def read_basis_file(paths, wanted):
    """{(element, name): [(l, exponents (bohr^-2), coefficients)] per shell, in CP2K's order (set
    by set, in each set l = lmin..lmax and nshell(l) shells)} for the names wanted, from CP2K
    basis files (format: 'El NAME [aliases]', nset, then per set 'n lmin lmax nexp nshell...'
    and nexp lines 'exponent coefficient(shell)...')"""
    found = {}
    for path in paths:
        lines = [l.split("#")[0].strip() for l in Path(path).read_text(errors="replace").splitlines()]
        lines = [l for l in lines if l]
        i = 0
        while i < len(lines):
            p = lines[i].split()
            key = None
            if len(p) >= 2 and not p[0][0].isdigit():
                for el, name in wanted:
                    if p[0].lower() == el.lower() and name in p[1:]:
                        key = (el, name)
            if key is None or key in found:
                i += 1
                continue
            nset = int(lines[i + 1].split()[0])
            i += 2
            shells = []
            for _ in range(nset):
                q = [int(x) for x in lines[i].split()]
                lmin, lmax, nexp = q[1], q[2], q[3]
                nsh = q[4:4 + lmax - lmin + 1]
                d = np.array([[float(x) for x in lines[i + 1 + k].split()] for k in range(nexp)])
                col = 1
                for l, ns in zip(range(lmin, lmax + 1), nsh):
                    for _ in range(ns):
                        shells.append((l, d[:, 0], d[:, col]))
                        col += 1
                i += 1 + nexp
            found[key] = shells
    missing = [w for w in wanted if w not in found]
    if missing:
        raise SystemExit("basis sets not found in " + ", ".join(map(str, paths)) + ": "
                         + ", ".join(f"{e} {n}" for e, n in missing) + " (give --basis-file)")
    return found


def ylm_real(l, u):
    """real spherical harmonics m = -l..l (CP2K's spherical functions, the convention of sisl;
    plain Cartesian signs) at the unit vectors u (n, 3): (2l+1, n)"""
    x, y, z = u[:, 0], u[:, 1], u[:, 2]
    pi = np.pi
    if l == 0:
        return np.full((1, len(x)), np.sqrt(1 / (4 * pi)))
    if l == 1:
        return np.sqrt(3 / (4 * pi)) * np.array([y, z, x])
    if l == 2:
        return np.array([np.sqrt(15 / (4 * pi)) * x * y, np.sqrt(15 / (4 * pi)) * y * z,
                         np.sqrt(5 / (16 * pi)) * (3 * z * z - 1), np.sqrt(15 / (4 * pi)) * x * z,
                         np.sqrt(15 / (16 * pi)) * (x * x - y * y)])
    if l == 3:
        return np.array([np.sqrt(35 / (32 * pi)) * y * (3 * x * x - y * y), np.sqrt(105 / (4 * pi)) * x * y * z,
                         np.sqrt(21 / (32 * pi)) * y * (5 * z * z - 1), np.sqrt(7 / (16 * pi)) * z * (5 * z * z - 3),
                         np.sqrt(21 / (32 * pi)) * x * (5 * z * z - 1), np.sqrt(105 / (16 * pi)) * z * (x * x - y * y),
                         np.sqrt(35 / (32 * pi)) * x * (x * x - 3 * y * y)])
    raise SystemExit(f"l = {l} shells are not supported by --rmatrix/--formfactor")


class Species:
    """the contracted spherical Gaussians of one kind (Angstrom units): coefficients on normalized
    primitives, each contraction normalized (CP2K's norm type 2); rc where |R(r)| r < tol"""

    def __init__(self, shells, tol=1e-7):
        from math import gamma
        self.parts = []                           # (l, exponents A^-2, coefficients in A^-3/2)
        rc = 0.0
        r = np.linspace(0.01, 40.0, 8000)
        for l, a, c in shells:
            a = np.asarray(a, float) / BOHR ** 2
            prim = np.sqrt(2 * (2 * a) ** (l + 1.5) / gamma(l + 1.5))
            cc = np.asarray(c, float) * prim
            norm = np.sum(np.outer(cc, cc) * gamma(l + 1.5) / (2 * (a[:, None] + a[None, :]) ** (l + 1.5)))
            cc = cc / np.sqrt(norm)
            self.parts.append((l, a, cc))
            f = np.abs((cc[None, :] * np.exp(-np.outer(r * r, a))).sum(axis=1) * r ** l) * r
            rc = max(rc, r[np.nonzero(f > tol)[0][-1]] if np.any(f > tol) else 1.0)
        self.rc = rc
        self.norb = sum(2 * l + 1 for l, _, _ in self.parts)

    def values(self, v):
        """the orbitals at the points v (n, 3) relative to the atom: (norb, n)"""
        d = np.linalg.norm(v, axis=1)
        u = v / np.maximum(d, 1e-12)[:, None]
        out = []
        for l, a, cc in self.parts:
            R = (cc[None, :] * np.exp(-np.outer(d * d, a))).sum(axis=1) * d ** l
            out.append(R[None, :] * ylm_real(l, u))
        return np.concatenate(out)


def basis_files(log, given):
    """the basis files: --basis-file, else the BASIS_SET_FILE_NAME of the log, next to the run or
    in $CP2K_DATA_DIR"""
    import os
    if given:
        return [Path(g) for g in given]
    names = re.findall(r"GLOBAL\| Basis set file name\s+(\S+)", log["text"]) or ["BASIS_MOLOPT"]
    dirs = [Path(log["dir"])] + [Path(d) for d in (os.environ.get("CP2K_DATA_DIR"),) if d]
    out = []
    for n in dict.fromkeys(names):
        hit = next((d / n for d in dirs if (d / n).is_file()), None)
        if hit is None:
            raise SystemExit(f"basis file {n} not found in " + ", ".join(map(str, dirs)) + " (give --basis-file)")
        out.append(hit)
    return out


def species_of_atoms(log, files):
    """the Species of each atom (kinds of the log, basis sets from the files); checks the shells"""
    wanted = sorted({(log["kinds"][k][0], log["kinds"][k][1]) for k, _, _ in log["atoms"]})
    found = read_basis_file(files, wanted)
    sp = {}
    for k, (el, name, ls) in log["kinds"].items():
        if (el, name) in found:
            if [l for l, _, _ in found[(el, name)]] != ls:
                raise SystemExit(f"basis {name} of {el}: shells {[l for l, _, _ in found[(el, name)]]} in the "
                                 f"file, {ls} in the log")
            sp[k] = Species(found[(el, name)])
    return [sp[k] for k, _, _ in log["atoms"]]


def _gauss(lo, hi, h, n, cuts=()):
    """Gauss-Legendre on [lo, hi] in pieces split at the cuts (kinks of the
    integrand), graded near r = 0 (0.05, 0.1, 0.2, ... A, for the compact
    components of d and f shells) and of at most h elsewhere."""
    e = np.concatenate([0.05 * 2.0 ** np.arange(int(np.log2(h / 0.05)) + 1),
                        np.arange(h, hi + h, h), np.asarray(cuts, float)])
    e = np.unique(np.concatenate([[lo, hi], e[(e > lo + 1e-10) & (e < hi - 1e-10)]]))
    x, w = np.polynomial.legendre.leggauss(n)
    half = 0.5 * (e[1:] - e[:-1])[:, None]
    return (half * x + 0.5 * (e[1:] + e[:-1])[:, None]).ravel(), (half * w).ravel()


def _quadrature(A, B, Ra, Rb, h, n, nphi=12):
    """Points and weights over the region where both atoms' orbitals are non-zero:
    spherical about A for A = B, bipolar (r_a, r_b, phi) about the A-B axis
    otherwise (volume element r_a r_b / d)."""
    phi = 2 * np.pi * np.arange(nphi) / nphi
    d = np.linalg.norm(B - A)
    if d < 1e-8:
        r, wr = _gauss(0.0, min(Ra, Rb), h, n)
        ct, wt = np.polynomial.legendre.leggauss(10)
        st = np.sqrt(1 - ct ** 2)
        u = np.stack(np.broadcast_arrays(st[:, None] * np.cos(phi), st[:, None] * np.sin(phi),
                                         ct[:, None] + 0 * phi), -1).reshape(-1, 3)
        w = (wt[:, None] + 0 * phi).ravel() * 2 * np.pi / nphi
        return (A + r[:, None, None] * u[None]).reshape(-1, 3), (wr[:, None] * r[:, None] ** 2 * w).ravel()
    ez = (B - A) / d
    t = np.array([1.0, 0, 0]) if abs(ez[0]) < 0.9 else np.array([0, 1.0, 0])
    ex = t - ez * (t @ ez)
    ex /= np.linalg.norm(ex)
    circle = np.cos(phi)[:, None] * ex + np.sin(phi)[:, None] * np.cross(ez, ex)
    P, W = [], []
    # the r_b range [|r_a - d|, min(r_a + d, Rb)] has kinks at r_a = d and r_a = Rb - d
    ra, wa = _gauss(0.0, Ra, h, n, (d, Rb - d))
    for x, wx in zip(ra, wa):
        lo, hi = abs(x - d), min(x + d, Rb)
        if hi - lo < 1e-10:
            continue
        rb, wb = _gauss(lo, hi, h, n)
        z = (x * x - rb * rb + d * d) / (2 * d)
        rho = np.sqrt(np.clip(x * x - z * z, 0, None))
        P.append((A + z[:, None, None] * ez + rho[:, None, None] * circle).reshape(-1, 3))
        W.append(np.repeat(wx * x * rb * wb / d * 2 * np.pi / nphi, nphi))
    if not P:                               # the spheres barely touch: no common region
        return np.zeros((0, 3)), np.zeros(0)
    return np.concatenate(P), np.concatenate(W)


def position_matrix(log, sites, cells, h=1.0, n=10):
    """X[R] = <i,0| r |j,R> (A, absolute: the positions of the log) and the overlap of the same
    quadrature, for the atom pairs whose block of CP2K's S(R) is non-zero"""
    first = np.cumsum([0] + [s.norb for s in sites])
    no = int(first[-1])
    xyz = [p for _, _, p in log["atoms"]]
    X, Sq = {}, {}
    for R, (_, S) in cells.items():
        Xr, Sr = np.zeros((no, no, 3)), np.zeros((no, no))
        for a, A in enumerate(xyz):
            ia = slice(first[a], first[a + 1])
            for b, B0 in enumerate(xyz):
                ib = slice(first[b], first[b + 1])
                if not np.any(S[ia, ib]):
                    continue
                B = B0 + np.array(R) @ log["cell"]
                if np.linalg.norm(B - A) >= sites[a].rc + sites[b].rc:
                    continue
                pts, w = _quadrature(A, B, sites[a].rc, sites[b].rc, h, n)
                fa = sites[a].values(pts - A) * w
                fb = sites[b].values(pts - B)
                Sr[ia, ib] = fa @ fb.T
                for c in range(3):
                    Xr[ia, ib, c] = (fa * pts[:, c]) @ fb.T
        X[R], Sq[R] = Xr, Sr
    return X, Sq


def write_rmatrix(path, X, nspin, source):
    """seedname_r.dat layout (as siesta2wtb.py --rmatrix): integer R, then m n Re(x) Im(x)
    Re(y) Im(y) Re(z) Im(z), m (home-cell orbital) fastest; r is spin diagonal"""
    no = next(iter(X.values())).shape[0]
    zero = np.zeros(3)
    with open(path, "w") as f:
        f.write(f"cp2k2wtb.py: <m,0|r|n,R> (Angstrom) of the CP2K basis of {source}\n")
        f.write(f"{nspin * no}\n{len(X)}\n")
        for (r1, r2, r3), Xr in X.items():
            for s in range(nspin):
                for n_ in range(no):
                    for s2 in range(nspin):
                        for m in range(no):
                            x = Xr[m, n_] if s2 == s else zero
                            f.write("%5d%5d%5d%5d%5d" % (r1, r2, r3, s2 * no + m + 1, s * no + n_ + 1)
                                    + "".join("%16.10f%16.10f" % (v, 0.0) for v in x) + "\n")


# ------------------------------------------------------------------ form factors
# --formfactor: form factors of the CP2K basis, copied verbatim from the confined-orbital part of
# wtb_formfactor.py (as in siesta2wtb.py, yaehmop2wtb.py and openmx2wtb.py; if the algorithm
# changes there, change it here too). F_mn(R; Q) = <m,0| exp(iQ.r) |n,R>, r from the origin of
# the lattice (the frame of basis_set-*); Q: the vectors of the BSE mesh (--mesh, shortest images,
# as bse_q_images of WanTiBEXOS) and the G != 0 with hbar^2 G^2/2m <= --ff-ecut. Sums over a
# real-space grid (--ff-spacing) over the intersection of the spheres of the two atoms (the
# Gaussians cut where |R(r)| r < 1e-7, Species.rc). File <name>-<TYPE>_ff.bin: 'WTBFF001';
# norb, nR, nQ, ndir, nexc, mesh(3); ecut; lat(3,3); tau(3,norb); R(3,nR); Qc(3,nQ);
# complex(4) F(norb,norb,nR,nQ), F(m,n,iR,iQ) = <m,0|exp(iQ.r)|n,R>.

FF_MAGIC = b"WTBFF001"
FF_LIMIT = 1.0e9                  # bytes: above it ask before writing
HB2M2 = 3.80998212                # hbar^2/2m_e, eV A^2
TOL_IMG = 1.0e-3                  # bse_q_images; --ff-img-tol


def recip(lat):
    """rows b_i with a_i.b_j = 2 pi delta_ij"""
    return 2.0 * np.pi * np.linalg.inv(np.asarray(lat, dtype=float)).T


def direct_q(lat, mesh):
    """crystal coordinates of the shortest images q - G of every vector q of
    the mesh, all images of equal length (the choice of bse_q_images)"""
    B = recip(lat)
    mesh = np.asarray(mesh, dtype=int)
    cand = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], float)
    out = []
    for idx in np.ndindex(*mesh):
        d = np.array(idx, float) / mesh
        g = np.rint(d) + cand
        qc = d[None, :] - g
        ql = np.linalg.norm(qc @ B, axis=1)
        out.extend(qc[ql <= ql.min() * (1.0 + TOL_IMG) + 1.0e-6])
    return np.array(out)


def exchange_g(lat, ecut):
    """crystal coordinates (integers) of the G != 0 with hbar^2 G^2/2m <= ecut,
    by length"""
    if ecut <= 0:
        return np.zeros((0, 3))
    B = recip(lat)
    gmax = np.sqrt(ecut / HB2M2)
    n = [int(np.ceil(gmax / np.linalg.norm(b))) + 1 for b in B]
    h = np.array(np.meshgrid(*[np.arange(-m, m + 1) for m in n], indexing="ij")).reshape(3, -1).T
    g2 = np.sum((h @ B) ** 2, axis=1)
    keep = (g2 > 1e-12) & (HB2M2 * g2 <= ecut * (1 + 1e-5))   # as in wtb.x: whole stars of G in a rounded lattice
    h, g2 = h[keep], g2[keep]
    return h[np.lexsort((h[:, 2], h[:, 1], h[:, 0], np.round(g2, 9)))].astype(float)


def lattice_vectors(lat, tau, radius, periodic=(True, True, True)):
    """R (units of a_i) for which some pair of orbitals m (cell 0), n (cell R)
    is closer than radius_m + radius_n, by length"""
    lat = np.asarray(lat, float)
    tau = np.asarray(tau, float)
    radius = np.asarray(radius, float)
    reach = 2.0 * radius.max() + (np.linalg.norm(np.ptp(tau, axis=0)) if len(tau) > 1 else 0.0)
    # a box of lattice vectors large enough for that reach
    recl = np.linalg.norm(recip(lat), axis=1) / (2.0 * np.pi)       # 1/(plane spacing)
    nmax = [int(np.ceil(reach * recl[i])) + 1 if periodic[i] else 0 for i in range(3)]
    R = np.array(np.meshgrid(*[np.arange(-m, m + 1) for m in nmax], indexing="ij")).reshape(3, -1).T
    # per species-free test: the shortest orbital distance for each R
    d = (R @ lat)[:, None, None, :] + tau[None, None, :, :] - tau[None, :, None, :]
    ok = (np.linalg.norm(d, axis=-1) < radius[None, :, None] + radius[None, None, :]).any(axis=(1, 2))
    R = R[ok]
    return R[np.lexsort((R[:, 2], R[:, 1], R[:, 0], np.abs(R).sum(axis=1)))]


def ff_file_size(norb, nR, nQ):
    header = 8 + 8 * 4 + 8 + 9 * 8 + 3 * 8 * norb + 3 * 4 * nR + 3 * 8 * nQ
    return header + 8 * norb * norb * nR * nQ


def confirm_size(path, norb, nR, nQ, yes, ndir=None, nexc=None, hint=""):
    """print the size the form-factor file will have; above FF_LIMIT ask (or stop)"""
    size = ff_file_size(norb, nR, nQ)
    parts = "" if ndir is None else " ({} direct, {} exchange)".format(ndir, nexc)
    print("form factors: {} will take {:.3f} GB: {} orbitals, {} lattice vectors, {} Q vectors{}".format(
        path, size / 1e9, norb, nR, nQ, parts), flush=True)
    if size <= FF_LIMIT or yes:
        return True
    msg = "{} would take {:.2f} GB, more than 1 GB".format(path, size / 1e9)
    if sys.stdin is not None and sys.stdin.isatty():
        ans = input(msg + ". Write it? [y/N] ")
        if ans.strip().lower() in ("y", "yes"):
            return True
        raise SystemExit("stopped before computing the form factors")
    raise SystemExit(msg + "; run again with --yes to write it anyway (or reduce --mesh or --ff-ecut"
                     + hint + ")")


class FFWriter:
    """the form-factor file: header, then F on a memory map filled pair by pair"""

    def __init__(self, path, lat, tau, R, Qc, ndir, mesh, ecut):
        norb, nR, nQ = len(tau), len(R), len(Qc)
        self.shape = (nQ, nR, norb, norb)            # C order: m fastest = F(m,n,iR,iQ)
        with open(path, "wb") as f:
            f.write(FF_MAGIC)
            np.array([norb, nR, nQ, ndir, nQ - ndir, *mesh], dtype="<i4").tofile(f)
            np.array([ecut], dtype="<f8").tofile(f)
            np.asarray(lat, dtype="<f8").tofile(f)
            np.asarray(tau, dtype="<f8").tofile(f)
            np.asarray(R, dtype="<i4").tofile(f)
            np.asarray(Qc, dtype="<f8").tofile(f)
            self.offset = f.tell()
            f.truncate(self.offset + 8 * int(np.prod(self.shape)))
        self.F = np.memmap(path, dtype="<c8", mode="r+", offset=self.offset, shape=self.shape)

    def close(self):
        self.F.flush()
        del self.F


def read_ff(path):
    """the arrays of a form-factor file; F as a read-only memory map (nQ, nR, n, m)"""
    with open(path, "rb") as f:
        if f.read(8) != FF_MAGIC:
            raise ValueError("{} is not a WanTiBEXOS form-factor file".format(path))
        norb, nR, nQ, ndir, nexc, m1, m2, m3 = np.fromfile(f, dtype="<i4", count=8)
        ecut = float(np.fromfile(f, dtype="<f8", count=1)[0])
        lat = np.fromfile(f, dtype="<f8", count=9).reshape(3, 3)
        tau = np.fromfile(f, dtype="<f8", count=3 * norb).reshape(norb, 3)
        R = np.fromfile(f, dtype="<i4", count=3 * nR).reshape(nR, 3)
        Qc = np.fromfile(f, dtype="<f8", count=3 * nQ).reshape(nQ, 3)
        off = f.tell()
    F = np.memmap(path, dtype="<c8", mode="r", offset=off, shape=(nQ, nR, norb, norb))
    return {"lat": lat, "tau": tau, "R": R, "Qc": Qc, "ndir": int(ndir), "nexc": int(nexc),
            "mesh": (int(m1), int(m2), int(m3)), "ecut": ecut, "F": F}


class Grid:
    """real-space grid of M_i points along each lattice vector a_i"""

    def __init__(self, lat, M):
        self.lat = np.asarray(lat, float)
        self.M = np.asarray(M, dtype=int)
        self.dV = abs(np.linalg.det(self.lat)) / float(np.prod(self.M))

    @classmethod
    def with_spacing(cls, lat, spacing, minimum=(1, 1, 1)):
        lat = np.asarray(lat, float)
        M = [max(int(np.ceil(np.linalg.norm(a) / spacing)), m) for a, m in zip(lat, minimum)]
        return cls(lat, M)

    def box(self, centre, radius):
        """the index box (lo, shape) of grid points of the sphere around centre"""
        B = recip(self.lat) / (2.0 * np.pi)                   # frac = r @ B.T
        fc = np.asarray(centre, float) @ B.T
        half = radius * np.linalg.norm(B, axis=1)             # half-width in fractions of a_i
        lo = np.floor((fc - half) * self.M).astype(int)
        hi = np.ceil((fc + half) * self.M).astype(int) + 1
        return lo, hi - lo

    def points(self, lo, shape):
        """Cartesian points of the box, shape (L1, L2, L3, 3)"""
        f = [(lo[i] + np.arange(shape[i])) / self.M[i] for i in range(3)]
        F = np.stack(np.meshgrid(*f, indexing="ij"), axis=-1)
        return F @ self.lat


class Transform:
    """sum_x rho(x) exp(2 pi i Qc.x) dV on the grid, for one set of Q, by one-
    dimensional sums in x3, x2 and x1 (x = n/M, crystal coordinates)"""

    def __init__(self, grid, Qc):
        self.g = grid
        self.Qc = np.asarray(Qc, float)
        self.u3, self.i3 = np.unique(np.round(self.Qc[:, 2], 12), return_inverse=True)
        self.u2, self.i2 = np.unique(np.round(self.Qc[:, 1], 12), return_inverse=True)

    def __call__(self, rho, lo):
        """rho (P, L1, L2, L3) on the box at grid index lo -> (P, nQ)"""
        if len(self.Qc) == 0:
            return np.zeros((rho.shape[0], 0), complex)
        M = self.g.M
        L = rho.shape[1:]
        x = [(lo[i] + np.arange(L[i])) / M[i] for i in range(3)]
        E3 = np.exp(2j * np.pi * np.outer(x[2], self.u3))
        T = np.tensordot(rho, E3, axes=([3], [0]))                       # (P, L1, L2, n3)
        E2 = np.exp(2j * np.pi * np.outer(x[1], self.u2))
        V = np.einsum("pabc,bd->padc", T, E2, optimize=True)             # (P, L1, n2, n3)
        E1 = np.exp(2j * np.pi * np.outer(x[0], self.Qc[:, 0]))          # (L1, nQ)
        return np.einsum("paq,aq->pq", V[:, :, self.i2, self.i3], E1, optimize=True) * self.g.dV


class Group:
    """the orbitals of one atom: centre, radius (the largest cutoff) and their
    values (n, L1, L2, L3) on the grid box at index lo, zero outside it"""

    def __init__(self, index, centre, radius, lo, values):
        self.index = list(index)
        self.centre = np.asarray(centre, float)
        self.radius = float(radius)
        self.lo = np.asarray(lo, dtype=int)
        self.values = values


def compute(writer, grid, groups, R, Qsets, offsets=(0,)):
    """F for every pair of atoms (m in A at cell 0, n in B at cell R) into the
    writer's map, integrated over the intersection of their boxes; Qsets:
    [(Qc block, first column)] covering the file's Q list; offsets: the same F
    is written at orbital indices + each offset (the spin blocks of a
    spin-diagonal basis)"""
    lat = grid.lat
    trans = [(Transform(grid, q), c0) for q, c0 in Qsets]
    Rc = np.asarray(R) @ lat
    npair = 0
    for iR, (Ri, rc) in enumerate(zip(R, Rc)):
        shift = np.asarray(Ri) * grid.M
        for A in groups:
            for Bg in groups:
                if np.linalg.norm(Bg.centre + rc - A.centre) >= A.radius + Bg.radius:
                    continue
                loB = Bg.lo + shift
                lo = np.maximum(A.lo, loB)
                hi = np.minimum(A.lo + np.array(A.values.shape[1:]), loB + np.array(Bg.values.shape[1:]))
                if np.any(hi <= lo):
                    continue
                sa = tuple(slice(lo[i] - A.lo[i], hi[i] - A.lo[i]) for i in range(3))
                sb = tuple(slice(lo[i] - loB[i], hi[i] - loB[i]) for i in range(3))
                wA, wB = A.values[(slice(None),) + sa], Bg.values[(slice(None),) + sb]
                for ia, m in enumerate(A.index):
                    rho = np.conj(wA[ia])[None] * wB                                  # (nB, box)
                    for tr, c0 in trans:
                        f = tr(rho, lo).T.astype(np.complex64)                        # (nq, nB)
                        for off in offsets:
                            writer.F[c0:c0 + f.shape[0], iR, [j + off for j in Bg.index], m + off] = f
                npair += 1
    return npair


def formfactor_file(path, log, sites, cells, kind, mesh, ecut, spacing, yes):
    """Writes <name>-<TYPE>_ff.bin, the same F on both spin blocks for SP. Returns the grid and
    the largest |F(R; 0) - S(CP2K)| over the R of both."""
    nspin = 1 if kind == "NP" else 2
    first = np.cumsum([0] + [s.norb for s in sites])
    no = int(first[-1])
    cell = log["cell"]
    xyz = np.array([p for _, _, p in log["atoms"]])
    tau = np.repeat(xyz, [s.norb for s in sites], axis=0)
    rad = np.repeat([s.rc for s in sites], [s.norb for s in sites])
    R = lattice_vectors(cell, tau, rad)
    Qd, Qe = direct_q(cell, mesh), exchange_g(cell, ecut)
    confirm_size(path, nspin * no, len(R), len(Qd) + len(Qe), yes, len(Qd), len(Qe))
    grid = Grid.with_spacing(cell, spacing)
    groups = []
    for ia, (A, site) in enumerate(zip(xyz, sites)):
        lo, shape = grid.box(A, site.rc)
        pts = grid.points(lo, shape).reshape(-1, 3) - A
        vals = site.values(pts).astype(np.float32).reshape((site.norb,) + tuple(shape))
        groups.append(Group(range(first[ia], first[ia + 1]), A, site.rc, lo, vals))
    writer = FFWriter(path, cell, np.vstack([tau] * nspin), R, np.vstack([Qd, Qe]), len(Qd), mesh, ecut)
    compute(writer, grid, groups, R, [(Qd, 0), (Qe, len(Qd))], offsets=[s * no for s in range(nspin)])
    writer.close()
    ff = read_ff(path)
    iq0 = int(np.argmin(np.abs(Qd).sum(axis=1)))
    dS = 0.0
    for iR, Rv in enumerate(R):
        c = cells.get(tuple(int(x) for x in Rv))
        if c is not None:
            dS = max(dS, float(np.abs(np.asarray(ff["F"][iq0, iR]).T - c[1]).max()))
    return grid, dS


# ------------------------------------------------------------------ output
# ------------------------------------------------------------------ tight-binding file: text or binary (--format)
# The binary layout WTBTB001 of wtb_tbfile.py (BinaryWriter copied verbatim from it, as in siesta2wtb.py; if the
# layout changes there, change it here too): the same H(R), S(R) as the text file, in single precision and only the
# non-zero elements; wtb.x reads it with PARAMS_FORMAT= "binary" (the text file with PARAMS_FORMAT= "text").
TB_MAGIC = b'WTBTB001'
TB_VERSION = 1


def _systype(text):
    return text.strip()[:4].ljust(4).encode('ascii')


class BinaryWriter(object):
    """f = BinaryWriter(fname, systype, scissor, fermi, lattice, rvec, nbasis); f.add(i, j, reH, imH, S) per lattice
    vector in the order of rvec (1-based index arrays and the values of the stored elements); f.close()"""

    def __init__(self, fname, systype, scissor, fermi, lattice, rvec, nbasis):
        rvec = np.asarray(rvec, dtype=np.float64).reshape(-1, 3)
        self.nvec, self.nbasis, self.added, self.stored = len(rvec), int(nbasis), 0, 0
        self.f = open(fname, 'wb')
        self.f.write(TB_MAGIC + struct.pack('<iiiff', TB_VERSION, self.nbasis, self.nvec, scissor, fermi) + _systype(systype))
        self.f.write(np.asarray(lattice, dtype='<f4').reshape(3, 3).tobytes())
        self.f.write(np.ascontiguousarray(rvec.T, dtype='<f4').tobytes())

    def add(self, i, j, reH, imH, S):
        n = len(i)
        self.f.write(struct.pack('<q', n))
        self.f.write(np.asarray(i, dtype='<i4').tobytes())
        self.f.write(np.asarray(j, dtype='<i4').tobytes())
        for a in (reH, imH, S):
            self.f.write(np.asarray(a, dtype='<f4').tobytes())
        self.added += 1
        self.stored += n

    def add_block(self, reH, imH, S):
        """one lattice vector as dense (N, N) arrays [row, column]: the elements where any of the three is non-zero"""
        reH, imH, S = (np.asarray(a, dtype=np.float32) for a in (reH, imH, S))
        col, row = np.nonzero(((reH != 0) | (imH != 0) | (S != 0)).T)         # sorted by column, then row
        self.add(row + 1, col + 1, reH[row, col], imH[row, col], S[row, col])

    def close(self):
        self.f.close()
        if self.added != self.nvec:
            raise RuntimeError('%d lattice vectors written, the header says %d' % (self.added, self.nvec))


def write_tb_binary(path, kind, lat, images, scissor=0.0, fermi=0.0):
    """the binary tight-binding file from images [(Cartesian translation (A), H (N, N) [row, column] eV, S (N, N))];
    returns a short description for the log"""
    images = list(images)
    nb = np.asarray(images[0][1]).shape[0]
    w = BinaryWriter(str(path), kind, float(scissor), float(fermi), lat, [t for t, _, _ in images], nb)
    for _, H, S in images:
        H = np.asarray(H)
        w.add_block(H.real, H.imag if np.iscomplexobj(H) else np.zeros_like(H, dtype=float), np.real(S))
    w.close()
    return "binary, {} of {} elements stored, {:.1f} MB".format(w.stored, len(images) * nb * nb,
                                                                 os.path.getsize(str(path)) / 1e6)


def tb_name(path, fmt):
    """the name of the tight-binding file: the text name, or the same with .bin for the binary layout"""
    if fmt != "binary":
        return path
    p = str(path)
    stem = p[:p.rfind(".")] if "." in os.path.basename(p) else p
    return type(path)(stem + ".bin") if not isinstance(path, str) else stem + ".bin"


FORMAT_HELP = ("layout of the tight-binding file: text (PARAMS_FORMAT= \"text\" in wtb.x) or binary WTBTB001, the same "
               "name with .bin (sparse, single precision; PARAMS_FORMAT= \"binary\"; the layout of siesta2wtb.py and "
               "wtb_tbfile.py) [text]")


def write_tb(path, kind, cell, cells):
    """the layout of siesta2wtb.py --format text: the row index runs fastest,
    as hamiltonian_nort_input_read of wtb.x reads it (it skips the i j columns)"""
    nb = next(iter(cells.values()))[0].shape[0]
    with open(path, "w") as f:
        f.write(f"{kind}\n{0.0:.12e}\n{0.0:.12e}\n")
        for v in cell:
            f.write(f"{v[0]:.12e}  {v[1]:.12e}  {v[2]:.12e}\n")
        f.write(f"{nb}\n{len(cells)}\n#rcell x   rcell y   rcell z   i   j   ReH   ImH   S\n")
        for R, (H, S) in cells.items():
            r = np.array(R) @ cell
            pre = f"{r[0]:.12e}   {r[1]:.12e}   {r[2]:.12e}   "
            for j in range(nb):
                for i in range(nb):
                    f.write(f"{pre}{i + 1}   {j + 1}   {H[i, j]:.12e}   {0.0:.12e}   {S[i, j]:.12e}\n")



def write_tb_file(path, kind, lat, cells, fmt="text"):
    """the tight-binding file in the layout fmt (text: write_tb; binary: write_tb_binary); returns (path, layout)"""
    path = tb_name(path, fmt)
    if fmt == "binary":
        lat = np.asarray(lat, float)
        return path, write_tb_binary(path, kind, lat, [(np.array(R) @ lat, H, S) for R, (H, S) in cells.items()])
    write_tb(path, kind, lat, cells)
    return path, "text"

def write_basis(path, labels, spins):
    with open(path, "w") as f:
        f.write("#bindex aspecie ax ay az l m spin orbital\n")
        b = 0
        for spin in spins:
            for el, p, l, m in labels:
                b += 1
                f.write(f"{b}   {el}   {p[0]:.8f}   {p[1]:.8f}   {p[2]:.8f}   {l}   {m}   {spin}   "
                        f"{orbital_name(l, m)}\n")


# ------------------------------------------------------------------ main
# >>> wtb_orbitals
# ------------------------------------------------------------------ orbitals in real space (--orbitals)
# File <name>-<TYPE>_orb.npz, read by utils/plot_exciton.py --orbitals; layout in wtb_orbitals.py (this block is
# copied verbatim from it).
ORB_HELP = ("also write <name>-<TYPE>_orb.npz, the radial functions of the basis orbitals, to plot excitons in real "
            "space (plot_exciton.py real --orbitals)")
ORB_ONLY_HELP = ("write only the file of --orbitals: the other files in the output folder are not touched")


def ylm_basis(l, m, u):
    """real harmonic with the sign of its name (px ~ +x), m = -l..l, at the unit vectors u (n, 3)"""
    from math import factorial, pi, sqrt
    from scipy.special import lpmv
    a = abs(m)
    y = sqrt((2 * l + 1) / (4 * pi) * factorial(l - a) / factorial(l + a)) * (-1) ** a * lpmv(a, l, np.clip(u[:, 2], -1, 1))
    if m:
        ph = a * np.arctan2(u[:, 1], u[:, 0])
        y = sqrt(2.0) * y * (np.cos(ph) if m > 0 else np.sin(ph))
    return y


def radial_tables(rc, values, lms, tol=1e-5):
    """(r, f (norb, nr)) of the orbitals of one atom from values(v) -> (norb, npoints), v relative to the atom (A): each
    one along the direction where its harmonic is largest, on r = rc x^2 refined until the spline gives the values
    between the points; then compared with values() at random points, which also tests l, m, the order and the signs"""
    from scipy.interpolate import CubicSpline
    rng = np.random.default_rng(1)
    dirs = rng.normal(size=(400, 3))
    dirs /= np.linalg.norm(dirs, axis=1)[:, None]
    best = {}
    for lm in set(lms):
        y = ylm_basis(*lm, dirs)
        i = int(np.argmax(np.abs(y)))
        best[lm] = (dirs[i], y[i])

    def radial(r):
        out = np.empty((len(lms), len(r)))
        for lm, (u, y) in best.items():
            idx = [i for i, x in enumerate(lms) if x == lm]
            out[idx] = np.real(np.asarray(values(r[:, None] * u))[idx]) / y
        return out

    n = 200
    while True:
        r = 1e-5 + (rc * (1 - 1e-12) - 1e-5) * np.linspace(0, 1, n + 1) ** 2
        f = radial(r)
        mid = 0.5 * (r[1:] + r[:-1])
        scale = np.abs(f).max(axis=1)
        if np.any(scale == 0) or not np.isfinite(f).all():
            raise SystemExit("--orbitals: an orbital is zero or not finite along its own harmonic (wrong l, m?)")
        spline = CubicSpline(r, f, axis=1)
        if np.all(np.abs(spline(mid) - radial(mid)).max(axis=1) < tol * scale) or n >= 6400:
            break
        n *= 2
    v = rng.normal(size=(600, 3))
    v *= ((1e-4 + (rc - 1e-4) * rng.random(600) ** 2) / np.linalg.norm(v, axis=1))[:, None]
    d = np.linalg.norm(v, axis=1)
    y = np.array([ylm_basis(l, m, v / d[:, None]) for l, m in lms])
    dev = float((np.abs(spline(d) * y - values(v)).max(axis=1) / scale).max())
    return r, f, dev


def write_orbitals(path, lat, kind, basis_set, *channels):
    """channels: one list of atoms (the same for both spins) or two, up and down; atoms: [(centre, rc, values, number of
    orbitals)] in the order of basis_set, the file just written, which gives l and m; lengths in A. Stops when the file
    does not reproduce values()"""
    try:
        rows = [x.split() for x in open(basis_set) if x.strip() and not x.lstrip().startswith("#")]
        lms = [(int(x[5]), int(x[6])) for x in rows]
    except (OSError, ValueError, TypeError) as e:
        raise SystemExit("--orbitals needs the l, m of every orbital in basis_set: %s" % e)
    nspin = 1 if kind == "NP" else 2
    channels = [list(c) for c in channels] * (nspin if len(channels) == 1 else 1)
    if sum(a[3] for c in channels for a in c) != len(lms):
        raise SystemExit("--orbitals: the basis functions are not those of %s" % basis_set)
    tau, lm, spin, table, rs, fs, known, done, worst = [], [], [], [], [], [], {}, {}, 0.0
    for s, atoms in enumerate(channels):
        for centre, rc, values, n in atoms:
            own = tuple(lms[len(lm):len(lm) + n])
            key = (id(getattr(values, "__self__", values)), own)                 # atoms of one species: once
            if key not in done:
                done[key] = radial_tables(rc, values, own)
            r, f, dev = done[key]
            worst = max(worst, dev)
            for (l, m), fi in zip(own, f):
                tag = (len(r), rc, tuple(np.round(fi[:: max(1, len(r) // 50)] / np.abs(fi).max(), 6)), round(float(np.abs(fi).max()), 6))
                if tag not in known:
                    known[tag] = len(rs)
                    rs.append(r)
                    fs.append(fi)
                tau.append(centre)
                lm.append((l, m))
                spin.append(s)
                table.append(known[tag])
    if worst > 1e-3:
        raise SystemExit("--orbitals: the radial functions do not reproduce the orbitals (deviation %.1e): the l, m of "
                         "the basis do not match them, or they are not of the form R(r) Y_lm" % worst)
    lm = np.array(lm)
    # not compressed: read by lowdin2wtb.F90 too
    np.savez(path, format=1, lat=np.asarray(lat, float), kind=kind, tau=np.array(tau, float), l=lm[:, 0], m=lm[:, 1],
             spin=np.array(spin), table=np.array(table), start=np.cumsum([0] + [len(r) for r in rs]),
             r=np.concatenate(rs), f=np.concatenate(fs))
    print("written: %s (plot_exciton.py --orbitals; %d orbitals, %d radial functions; deviation %.1e)"
          % (path, len(tau), len(rs), worst))
# <<< wtb_orbitals


# --ff-only: the converter writes everything into a temporary folder and only the form factors are kept
_FF_ONLY = []


def ff_only_dir(dest):
    """a temporary folder inside dest for all the outputs; ff_only_finish() moves the *_ff.bin and *_orb.npz to dest and discards
    the rest, so the other files already in dest are not touched"""
    import os
    import tempfile
    dest = os.path.abspath(dest)
    os.makedirs(dest, exist_ok=True)
    tmp = tempfile.TemporaryDirectory(prefix=".ff-only-", dir=dest)
    _FF_ONLY.append((tmp, dest, os.getcwd()))
    print("--ff-only/--orbitals-only: the other files are written to a temporary folder and discarded")
    return tmp.name


def ff_only_finish():
    import os
    for tmp, dest, cwd in _FF_ONLY:
        os.chdir(cwd)
        for f in os.listdir(tmp.name):
            if f.endswith(("_ff.bin", "_orb.npz")):
                os.replace(os.path.join(tmp.name, f), os.path.join(dest, f))
                print("only {} was written".format(os.path.join(dest, f)))
        tmp.cleanup()
    del _FF_ONLY[:]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("log", help="the output of the CP2K run (the .csr files next to it)")
    ap.add_argument("-o", "--outdir", default=".", help="output folder [.]")
    ap.add_argument("--name", default="cp2k", help="prefix of the TB file [cp2k]")
    ap.add_argument("--efermi", type=float, default=None,
                    help="energy zero in eV [the Fermi level of the log]")
    ap.add_argument("--rmatrix", action="store_true",
                    help="also write <name>-<TYPE>_r.dat, the position matrix of the basis (BSE_CENTER_FILE)")
    ap.add_argument("--formfactor", action="store_true",
                    help="also write <name>-<TYPE>_ff.bin, the form factors <m,0|exp(iQ.r)|n,R> (BSE_FF_FILE)")
    ap.add_argument("--mesh", type=int, nargs=3, default=None, metavar=("NGX", "NGY", "NGZ"),
                    help="--formfactor: the k-point mesh of the BSE (required)")
    ap.add_argument("--ff-ecut", type=float, default=100.0,
                    help="--formfactor: exchange term up to hbar^2 G^2/2m <= this, eV [100]")
    ap.add_argument("--ff-spacing", type=float, default=0.2,
                    help="--formfactor: real-space grid spacing, A [0.2: the Gaussians are smooth; "
                         "F(R;0) = S to ~1e-5 for MoS2/DZVP-MOLOPT-SR]")
    ap.add_argument("--basis-file", nargs="+", default=None, metavar="FILE",
                    help="--rmatrix/--formfactor: CP2K basis file(s) [BASIS_SET_FILE_NAME of the log, "
                         "next to it or in $CP2K_DATA_DIR]")
    ap.add_argument("--yes", action="store_true",
                    help="--formfactor: write the file even when it exceeds 1 GB")
    ap.add_argument("--format", choices=("text", "binary"), default="text", help=FORMAT_HELP)
    ap.add_argument("--ff-only", action="store_true",
        help="write only the form factor file (implies --formfactor, needs --mesh): the other "
             "files in the output folder are not touched")
    ap.add_argument("--ff-img-tol", type=float, default=1.0e-3,
        help="--formfactor: relative tolerance on |q|^2 to treat periodic images of q as equivalent "
             "(they are all written) [1e-3]; raise it if wtb.x reports a q missing from the file")
    ap.add_argument("--orbitals", action="store_true", help=ORB_HELP)
    ap.add_argument("--orbitals-only", action="store_true", help=ORB_ONLY_HELP)
    a = ap.parse_args()
    if not a.ff_img_tol >= 0.0:
        ap.error("--ff-img-tol must be >= 0")
    globals()["TOL_IMG"] = a.ff_img_tol
    if a.orbitals_only:
        if a.ff_only:
            ap.error("choose --ff-only or --orbitals-only")
        a.orbitals, a.formfactor, a.rmatrix, a.format = True, False, False, "binary"
        a.outdir = ff_only_dir(a.outdir)
    if a.ff_only:
        a.formfactor, a.rmatrix, a.format = True, False, "binary"
        a.outdir = ff_only_dir(a.outdir)
    if a.formfactor and a.mesh is None:
        ap.error("--formfactor needs --mesh NGX NGY NGZ, the k-point mesh of the BSE")

    log = read_log(a.log)
    folder = Path(a.log).resolve().parent
    if a.efermi is not None:
        e0, why = a.efermi / HARTREE, "--efermi"
    elif log["fermi"] is not None:
        e0, why = log["fermi"], "Fermi level of the log"
    else:
        raise SystemExit("no 'Fermi energy:' in the log (use &SMEAR) and no --efermi")
    kind = "NP" if log["nspin"] == 1 else "SP"
    outdir = Path(a.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    cells = real_space(log, folder, e0)
    n = norb(log)
    print(f"{a.log}: {kind}, {len(log['atoms'])} atoms, {n} orbitals{' x 2 spins' if kind == 'SP' else ''}, "
          f"{len(cells)} R vectors; E0 = {e0 * HARTREE:.6f} eV ({why}); file holds H - E0 S")
    tb = outdir / f"{a.name}-{kind}.dat"
    tb, _layout = write_tb_file(tb, kind, log["cell"], cells, a.format)
    print(f"written: {tb} (PARAMS_FILE, DFT= S; {_layout})")
    bfile = outdir / f"basis_set-{kind}"
    write_basis(bfile, basis_labels(log), (0,) if kind == "NP" else (1, -1))
    print(f"written: {bfile}")
    if a.rmatrix or a.formfactor or a.orbitals:
        files = basis_files(log, a.basis_file)
        sites = species_of_atoms(log, files)
        src = ", ".join(str(f) for f in files)
    if a.orbitals:
        write_orbitals(outdir / f"{a.name}-{kind}_orb.npz", log["cell"], kind, bfile,
                       [(p, s.rc, s.values, s.norb) for (_, _, p), s in zip(log["atoms"], sites)])
    if a.rmatrix:
        X, Sq = position_matrix(log, sites, cells)
        dS = max(np.abs(Sq[R] - cells[R][1][:n, :n]).max() for R in cells)
        rfile = outdir / f"{a.name}-{kind}_r.dat"
        write_rmatrix(rfile, X, log["nspin"], Path(a.log).name)
        print(f"written: {rfile} (BSE_CENTER_FILE); basis from {src}; "
              f"max |S(quadrature) - S(CP2K)| = {dS:.1e}")
    if a.formfactor:
        ffile = outdir / f"{a.name}-{kind}_ff.bin"
        grid, dS = formfactor_file(ffile, log, sites, cells, kind, a.mesh, a.ff_ecut, a.ff_spacing, a.yes)
        print(f"written: {ffile} (BSE_FF_FILE; grid {grid.M[0]}x{grid.M[1]}x{grid.M[2]} per cell); "
              f"basis from {src}; max |F(R;0) - S(CP2K)| = {dS:.1e}")


if __name__ == "__main__":
    main()
    ff_only_finish()
