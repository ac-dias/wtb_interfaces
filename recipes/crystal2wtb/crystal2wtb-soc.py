#!/usr/bin/env python3
"""CRYSTAL H(R), S(R) + spin-orbit term of the ECPs -> WanTiBEXOS tight-binding file with SOC
(proof of concept; crystal2wtb.py is left untouched).

    pyscf-python crystal2wtb-soc.py RUN.out RUN.d12 [-o OUTDIR] [--name crystal] [--efermi EV]
                                    [--mesh N1 N2 N3]

RUN.out: the CRYSTAL properties output with the Fock/KS and overlap matrices of the cells of a
scalar (one-component) calculation, closed shell or unrestricted (H_alpha -> up-up, H_beta -> down-down;
CRYSTAL's 2NDVARIAT needs an unrestricted reference without symmetry, SPIN and SYMMREMO), as crystal2wtb.py reads it (PRINTOUT FGRED, OVERLAP; BASISSET).
RUN.d12: the CRYSTAL input of that run, for the basis set and the effective core potentials in full
precision; the ECPs with a spin-orbit part are given with INPSOC (INTERNAL or STUTTGART convention,
CRYSTAL23 manual eqs. 3.26b-3.27).

The spin-orbit term is computed here, post-SCF (as a second-variational treatment, CRYSTAL's
2NDVARIAT): the spin-orbit part of the ECPs,

    W_SO = sum_A sum_l U^SO_lA(r) P_l (L.S) P_l,   U^SO_l = sum_k C^SO_kl r^n e^(-alpha r^2),

with PySCF (libcint 'ECPso', the integrals PySCF's GHF uses: H_SO = sum_c (sigma_c/2) (-i ECPso_c)),
on a k mesh (pyscf.pbc.gto.ecp.ecp_int, lattice sums of the ECP centres) and Fourier transformed to
R (shortest image per atom pair). The basis of PySCF is built from the .d12 and matched to CRYSTAL's
(order of the components of each shell, crystal2wtb.SHELL_LM, normalization and sign; crystal2wtb.match_basis)
on the overlap: the script prints max |S_PySCF(R) - S_CRYSTAL(R)|. --rmatrix and --formfactor use the same
basis (analytic integrals, as crystal2wtb.py); --geometry takes the lattice and atoms with 12 digits from the
output of the SCF run.

Writes <name>-SOC.dat (2n x 2n: spin up block, then down; H(R) - E_F S(R), eV and Angstrom, DFT= S)
and basis_set-SOC. E_F: midgap/Fermi level of a k mesh with the electrons of the .out, or --efermi.

Not the self-consistent two-component SCF of CRYSTAL (TWOCOMPON without 2NDVARIAT): the density does
not feel the SOC. Compare with CRYSTAL's TWOCOMPON + SOC + 2NDVARIAT bands.

Needs numpy and pyscf.
"""
import argparse
import importlib.util
import itertools
import os
import re
import sys
from pathlib import Path

import struct
import numpy as np

HARTREE = 27.211386245988
BOHR = 0.529177210903
HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("crystal2wtb", HERE / "crystal2wtb.py")
c2w = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(c2w)

SYMBOLS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se "
           "Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho "
           "Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn").split()
LAT_L = {0: [0], 1: [0, 1], 2: [1], 3: [2], 4: [3], 5: [4]}   # CRYSTAL shell type -> l of its parts (SP: s, p)


# ------------------------------------------------------------------ the .d12 (basis and ECPs)
def read_d12_basis(path):
    """{conventional atomic number (Z or 200+Z): (shells [(lat, exponents, coefficients(s), [p])],
    ecp or None)} of the basis-set block of a CRYSTAL input (user-defined shells, ITYB = 0);
    ecp: (znuc, counts M M0..M4, rows (alpha, c_arep, c_so, n), convention, scale)"""
    lines = [l.split("!")[0].strip() for l in Path(path).read_text().splitlines()]
    i = 0
    # the geometry block ends at the first END; the basis block follows until "99 0"
    while lines[i].upper() != "END":
        i += 1
    i += 1
    out = {}
    while i < len(lines):
        p = lines[i].split()
        if not p:
            i += 1
            continue
        if p[:2] == ["99", "0"]:
            break
        z, nsh = int(p[0]), int(p[1])
        i += 1
        ecp = None
        if lines[i].upper().startswith(("INPUT", "INPSOC")):
            soc = lines[i].upper().startswith("INPSOC")
            conv, scale = "NONE", 1.0
            i += 1
            if soc:
                w = lines[i].split()
                conv, scale = w[0].upper(), float(w[1]) if len(w) > 1 else 1.0
                i += 1
            hdr = lines[i].split()
            znuc, counts = float(hdr[0]), [int(x) for x in hdr[1:]]
            i += 1
            rows = []
            for _ in range(sum(counts)):
                w = [float(x) for x in lines[i].split()]
                rows.append((w[0], w[1], w[2] if soc else 0.0, int(w[3] if soc else w[2])))
                i += 1
            ecp = (znuc, counts, rows, conv, scale)
        elif lines[i].upper()[:6] in ("HAYWLC", "HAYWSC", "BARTHE", "DURAND", "COLUSC", "COLULC", "STUTSC",
                                      "STUTLC", "COLUSH", "STUTSH"):
            raise SystemExit(f"{path}: internal ECP library {lines[i].split()[0]} not supported: give the ECP "
                             "with INPSOC (the parameters must be the same in CRYSTAL and here)")
        shells = []
        for _ in range(nsh):
            w = lines[i].split()
            ityb, lat, ng, scal = int(w[0]), int(w[1]), int(w[2]), float(w[4])
            if ityb != 0:
                raise SystemExit(f"{path}: only user-defined shells (ITYB = 0) are supported")
            prims = [[float(x.replace("D", "E")) for x in lines[i + 1 + k].split()] for k in range(ng)]
            e = np.array([q[0] for q in prims]) * scal ** 2
            cs = np.array([q[1] for q in prims])
            cp = np.array([q[2] for q in prims]) if lat == 1 else None
            shells.append((lat, e, cs, cp))
            i += 1 + ng
        out[z] = (shells, ecp)
    return out


def pyscf_basis(shells):
    """the shells as a PySCF basis (SP: an s and a p shell); the l of each AO block in order"""
    bas = []
    for lat, e, cs, cp in shells:
        if lat == 1:
            bas.append([0] + [[a, c] for a, c in zip(e, cs)])
            bas.append([1] + [[a, c] for a, c in zip(e, cp)])
        else:
            bas.append([LAT_L[lat][0]] + [[a, c] for a, c in zip(e, cs)])
    return bas


def pyscf_ecp(z, ecp):
    """the ECP as a PySCF ECP string (NWChem format, third column: SO coefficient in PySCF's convention,
    which is CRYSTAL's INTERNAL one)"""
    znuc, counts, rows, conv, scale = ecp
    sym = SYMBOLS[z % 200]
    nelec = int(round(z % 200 - znuc))
    lines, k = [f"{sym} nelec {nelec}"], 0
    labels = ["ul", "S", "P", "D", "F", "G"]
    for blk, cnt in enumerate(counts):
        l = blk - 1                                      # block 0: the local term
        if cnt == 0:
            continue
        lines.append(f"{sym} {labels[blk]}")
        for _ in range(cnt):
            a, c, cso, n = rows[k]
            k += 1
            if conv == "STUTTGART" and l > 0:
                cso = cso * 2.0 / (2 * l + 1)
            elif conv in ("COLUMBUS", "TOULOUSE") and l > 0:
                cso = cso * 2.0 / l
            cso *= scale
            lines.append(f"{n + 2}  {a:.10f}  {c:.10f}  {cso:.10f}" if l >= 0 else f"{n + 2}  {a:.10f}  {c:.10f}")
    return "\n".join(lines)


# ------------------------------------------------------------------ matching PySCF's AOs to CRYSTAL's
def crystal_order(path):
    """[(atom index, l, m)] of CRYSTAL's AOs and [(species, position A)] from the table LOCAL ATOMIC
    FUNCTIONS BASIS SET. CRYSTAL lists the shells only for the first atom of each basis set: an atom
    printed without shells has those of the previous atom of the same species."""
    re_atom = re.compile(r"^\s+\d+\s+([A-Za-z]{1,2})\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s*$")
    re_shell = re.compile(r"^\s+(\d+)(?:-\s*(\d+))?\s+(S|SP|P|D|F|G)\s*$")
    atoms, shells, inside = [], [], False
    with open(path, errors="replace") as f:
        for line in f:
            if not inside:
                inside = "LOCAL ATOMIC FUNCTIONS BASIS SET" in line
                continue
            m = re_atom.match(line)
            if m:
                atoms.append((m.group(1).capitalize(), np.array([float(x) for x in m.group(2, 3, 4)]) * BOHR))
                shells.append([])
                continue
            m = re_shell.match(line)
            if m and atoms:
                shells[-1].append(m.group(3))
                continue
            if atoms and line.strip() and not re.match(r"^\s+[-\d.E+]+(\s*[-\d.E+]+)*\s*$", line) \
                    and "*" not in line:
                break
    out, first = [], {}
    for ia, (sp, _) in enumerate(atoms):
        if shells[ia]:
            first.setdefault(sp, shells[ia])
        kinds = shells[ia] or first[sp]
        for kind in kinds:
            out += [(ia, l, m) for l, m in c2w.SHELL_LM[kind]]
    return out, atoms


def pyscf_order(cell):
    """[(atom, shell index, l, m)] of PySCF's AOs (spherical: p x y z, l >= 2 m = -l..l)"""
    out = []
    for ib in range(cell.nbas):
        a, l = cell.bas_atom(ib), cell.bas_angular(ib)
        for _ in range(cell.bas_nctr(ib)):
            ms = (1, -1, 0) if l == 1 else tuple(range(-l, l + 1))
            out += [(a, ib, l, m) for m in ms]
    return out


# ------------------------------------------------------------------ main pieces
def build_cell(atoms, lat, basis_d12):
    from pyscf.pbc import gto
    cell = gto.Cell()
    zmap = {}
    for z in basis_d12:
        zmap.setdefault(SYMBOLS[z % 200], z)
    cell.atom = [(sp, p) for sp, p in atoms]
    cell.a = lat
    cell.unit = "Angstrom"
    cell.basis = {SYMBOLS[z % 200]: pyscf_basis(basis_d12[z][0]) for z in basis_d12}
    ecp = {SYMBOLS[z % 200]: pyscf_ecp(z, basis_d12[z][1]) for z in basis_d12 if basis_d12[z][1] is not None}
    if ecp:
        cell.ecp = ecp
    cell.dimension = 3
    cell.verbose = 0
    cell.precision = 1e-10
    cell.build()
    return cell


def shifted(cell, R):
    c = cell.copy()
    A = cell.lattice_vectors()
    c.atom = [(cell.atom_symbol(i), cell.atom_coord(i) + np.asarray(R) @ A) for i in range(cell.natm)]
    c.unit = "Bohr"
    c.build(False, False)
    return c


def soc_real_space(cell, mesh, atom_of):
    """{R: (2, n, 2, n)} the spin-orbit Hamiltonian of the ECPs in real space, PySCF's AOs, spin blocks
    (up, down): pyscf.pbc.gto.ecp.ecp_int(..., 'ECPso') gives H_SO(k) = sum_c (sigma_c/2) (-i ECPso_c(k))
    (the operator PySCF's GHF adds); Fourier transform from a Gamma-centred mesh, shortest image per
    atom pair"""
    from pyscf.pbc.gto.ecp import ecp_int
    kfrac = np.array(list(itertools.product(*[np.arange(n) / n for n in mesh])))
    kpts = cell.get_abs_kpts(kfrac)
    W = np.asarray(ecp_int(cell, kpts, intor="ECPso"))            # (nk, 2n, 2n)
    if W.ndim == 2:
        W = W[None]
    n = W.shape[-1] // 2
    W = W.reshape(len(kfrac), 2, n, 2, n)
    A = cell.lattice_vectors()
    pos = cell.atom_coords()
    N = np.array(mesh)
    out = {}
    for Rg in itertools.product(*[range(x) for x in mesh]):
        Rg = np.array(Rg)
        ph = np.exp(-2j * np.pi * kfrac @ Rg) / len(kfrac)
        w = np.einsum("k,kxiyj->xiyj", ph, W)
        for a in range(cell.natm):
            for b in range(cell.natm):
                cands = [Rg + np.array(sh) * N for sh in itertools.product(*[(-1, 0) if x > 1 else (0,) for x in mesh])]
                d = [np.linalg.norm(pos[b] + c @ A - pos[a]) for c in cands]
                R = tuple(int(x) for x in cands[int(np.argmin(d))])
                o = out.setdefault(R, np.zeros((2, n, 2, n), complex))
                ia, ib = np.where(atom_of == a)[0], np.where(atom_of == b)[0]
                o[:, ia[:, None], :, ib[None, :]] = w[:, ia[:, None], :, ib[None, :]]
    return out


def full_cells(cells):
    """the full matrices X(R): crystal2wtb.parse_crystal_output already rebuilds them from CRYSTAL's
    lower triangles (X(R) = L(R) + L(-R)^T - diag); kept as a plain copy for compare scripts"""
    return {R: np.asarray(M, float) for R, M in cells.items()}


def tb_fermi(cells, nelec, nk=12, periodic=(True, True, False)):
    R = np.array(list(cells))
    H = np.array([v[0] for v in cells.values()])
    S = np.array([v[1] for v in cells.values()])
    grids = [np.arange(nk) / nk if p else [0.0] for p in periodic]
    ks = np.array(np.meshgrid(*grids, indexing="ij")).reshape(3, -1).T
    ev = []
    for k in ks:
        ph = np.exp(2j * np.pi * (R @ k))
        Hk, Sk = np.einsum("r,rij->ij", ph, H), np.einsum("r,rij->ij", ph, S)
        L = np.linalg.cholesky(Sk)
        ev.append(np.linalg.eigvalsh(np.linalg.solve(L, np.linalg.solve(L, Hk).conj().T)))
    ev = np.sort(np.concatenate(ev))
    nocc = int(round(nelec * len(ks)))
    vbm, cbm = ev[nocc - 1], ev[nocc]
    if cbm - vbm > 1e-3:
        return 0.5 * (vbm + cbm), f"midgap of a k mesh (VBM {vbm:.4f}, CBM {cbm:.4f} eV)"
    return vbm, "Fermi level of a k mesh (T = 0)"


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


def write_tb(path, kind, lat, cells):
    nb = next(iter(cells.values()))[0].shape[0]
    with open(path, "w") as f:
        f.write(f"{kind}\n{0.0:.12e}\n{0.0:.12e}\n")
        for v in lat:
            f.write(f"{v[0]:.12e}  {v[1]:.12e}  {v[2]:.12e}\n")
        f.write(f"{nb}\n{len(cells)}\n#rcell x   rcell y   rcell z   i   j   ReH   ImH   S\n")
        for R, (H, S) in cells.items():
            r = np.array(R) @ lat
            pre = f"{r[0]:.12e}   {r[1]:.12e}   {r[2]:.12e}   "
            for j in range(nb):
                for i in range(nb):
                    f.write(f"{pre}{i + 1}   {j + 1}   {H[i, j].real:.12e}   {H[i, j].imag:.12e}   {S[i, j]:.12e}\n")



def write_tb_file(path, kind, lat, cells, fmt="text"):
    """the tight-binding file in the layout fmt (text: write_tb; binary: write_tb_binary); returns (path, layout)"""
    path = tb_name(path, fmt)
    if fmt == "binary":
        lat = np.asarray(lat, float)
        return path, write_tb_binary(path, kind, lat, [(np.array(R) @ lat, H, S) for R, (H, S) in cells.items()])
    write_tb(path, kind, lat, cells)
    return path, "text"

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
    ap.add_argument("out", help="CRYSTAL properties output with FGRED and OVERLAP (scalar run)")
    ap.add_argument("d12", help="the CRYSTAL input of the run (basis set and INPSOC ECPs)")
    ap.add_argument("-o", "--outdir", default=".", help="output folder [.]")
    ap.add_argument("--name", default="crystal", help="prefix of the TB file [crystal]")
    ap.add_argument("--efermi", type=float, default=None, help="energy zero in eV [midgap of a k mesh]")
    ap.add_argument("--mesh", type=int, nargs=3, default=None,
                    help="k mesh of the ECPso Fourier transform [12 12 1 for slabs, 8 8 8 otherwise]")
    ap.add_argument("--geometry", default=None,
                    help="output of the SCF run, for the lattice and the atoms with 12 digits [the properties output: "
                         "lattice 5 decimals, atoms 3 decimals in bohr]")
    ap.add_argument("--rmatrix", action="store_true", help="also write <name>-SOC_r.dat, <m,0|r|n,R> of the basis (analytic)")
    ap.add_argument("--formfactor", action="store_true",
                    help="also write <name>-SOC_ff.bin, the form factors <m,0|exp(iQ.r)|n,R> of the basis for the BSE "
                         "(analytic; needs --ff-mesh)")
    ap.add_argument("--ff-mesh", type=int, nargs=3, default=None, metavar=("NGX", "NGY", "NGZ"),
                    help="--formfactor: the k-point mesh of the BSE (required; --mesh is the ECPso mesh)")
    ap.add_argument("--ff-ecut", type=float, default=100.0,
                    help="--formfactor: exchange term up to hbar^2 G^2/2m <= this, eV (periodic directions only) [100]")
    ap.add_argument("--yes", action="store_true", help="--formfactor: write the file even when it exceeds 1 GB")
    ap.add_argument("--format", choices=("text", "binary"), default="text", help=FORMAT_HELP)
    ap.add_argument("--ff-only", action="store_true",
        help="write only the form factor file (implies --formfactor, needs --ff-mesh): the other "
             "files in the output folder are not touched")
    ap.add_argument("--ff-img-tol", type=float, default=1.0e-3,
        help="--formfactor: relative tolerance on |q|^2 to treat periodic images of q as equivalent "
             "(they are all written) [1e-3]; raise it if wtb.x reports a q missing from the file")
    ap.add_argument("--orbitals", action="store_true", help=c2w.ORB_HELP)
    ap.add_argument("--orbitals-only", action="store_true", help=c2w.ORB_ONLY_HELP)
    a = ap.parse_args()
    if not a.ff_img_tol >= 0.0:
        ap.error("--ff-img-tol must be >= 0")
    c2w.TOL_IMG = a.ff_img_tol
    if a.orbitals_only:
        if a.ff_only:
            ap.error("choose --ff-only or --orbitals-only")
        a.orbitals, a.formfactor, a.rmatrix, a.format = True, False, False, "binary"
        a.outdir = ff_only_dir(a.outdir)
    if a.ff_only:
        a.formfactor, a.rmatrix, a.format = True, False, "binary"
        a.outdir = ff_only_dir(a.outdir)
    if a.formfactor and a.ff_mesh is None:
        ap.error("--formfactor needs --ff-mesh NGX NGY NGZ")

    data = c2w.parse_crystal_output(a.out)
    crow, atoms = crystal_order(a.out)
    n = len(crow)
    lat = np.array(data["lattice_vectors"])
    slab = np.linalg.norm(lat[2]) > 100.0
    S_cr = full_cells(data["overlap_cells"])
    H_cr = full_cells(data["fock_alpha_cells"])
    # an unrestricted 1c run (what CRYSTAL's 2NDVARIAT needs) gives H_alpha and H_beta: they become the
    # up-up and down-down blocks (equal for a non-magnetic system)
    Hb_cr = full_cells(data["fock_beta_cells"]) if data["fock_beta_cells"] else H_cr
    dab = max(float(np.abs(Hb_cr[R] - H_cr[R]).max()) for R in H_cr if R in Hb_cr) * HARTREE
    if data["fock_beta_cells"]:
        print(f"unrestricted 1c run: max |H_alpha - H_beta| = {dab:.1e} eV (up-up and down-down blocks)")
    if a.geometry:
        lat, pos = c2w.read_scf_geometry(a.geometry)
        if len(pos) != len(atoms) or np.abs(pos - np.array([p for _, p in atoms])).max() > 2e-3:
            raise SystemExit(f"{a.geometry}: the atoms differ from the ones of {a.out} (same run?)")
        atoms = [(sp, p) for (sp, _), p in zip(atoms, pos)]
    basis_d12 = read_d12_basis(a.d12)
    cell = build_cell(atoms, lat, basis_d12)
    # factor (scale and sign) of each CRYSTAL AO, phi_CRYSTAL = scale phi_PySCF[perm] (c2w.match_basis)
    perm, scale, dS, dz = c2w.match_basis(cell, crow, S_cr)
    print(f"basis: {n} AOs; max |S_PySCF(R) - S_CRYSTAL(R)| = {dS:.1e} (order, normalization of the basis); "
          f"max |S_PySCF| where CRYSTAL has 0 (neglected by TOLINTEG) = {dz:.1e}")
    mesh = a.mesh or ([12, 12, 1] if slab else [8, 8, 8])
    atom_of_p = np.array([x[0] for x in pyscf_order(cell)])
    Wp = soc_real_space(cell, mesh, atom_of_p)
    # to CRYSTAL's AOs: X_cr = D X_p[perm, perm] D in each spin block
    Wc = {R: W[:, perm][:, :, :, perm] * np.outer(scale, scale)[None, :, None, :] for R, W in Wp.items()}
    cells = {}
    for R in sorted(set(H_cr) | set(Wc), key=lambda R: (sum(map(abs, R)), R)):
        H = H_cr.get(R, np.zeros((n, n)))
        Hb = Hb_cr.get(R, np.zeros((n, n)))
        S = S_cr.get(R, np.zeros((n, n)))
        Hso = Wc.get(R, np.zeros((2, n, 2, n), complex)).reshape(2 * n, 2 * n)
        HH = np.block([[H, np.zeros((n, n))], [np.zeros((n, n)), Hb]]) + Hso
        SS = np.kron(np.eye(2), S)
        cells[R] = (HH * HARTREE, SS)
    soc_max = max(np.abs(W).max() for W in Wc.values()) * HARTREE
    txt = Path(a.out).read_text(errors="replace")
    m = re.search(r"N\. OF ELECTRONS PER CELL\s+(\d+)", txt)
    if a.efermi is not None:
        ef, why = a.efermi, "--efermi"
    elif m:
        ef, why = tb_fermi(cells, float(m.group(1)), periodic=(True, True, not slab))
    else:
        raise SystemExit("no 'N. OF ELECTRONS PER CELL' in the output: give --efermi")
    cells = {R: (H - ef * S, S) for R, (H, S) in cells.items()}
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    tb = out / f"{a.name}-SOC.dat"
    tb, _layout = write_tb_file(tb, "SOC", lat, cells, a.format)
    print(f"{a.out}: SOC, {len(atoms)} atoms, {n} AOs x 2 spins, {len(cells)} R vectors, ECPso mesh {mesh}; "
          f"largest SOC element {soc_max:.3f} eV; E_F = {ef:.6f} eV ({why}); file holds H - E_F S")
    with open(out / "basis_set-SOC", "w") as f:
        f.write("#bindex aspecie ax ay az l m spin orbital\n")
        b = 0
        for spin in (1, -1):
            for ia, l, mm in crow:
                b += 1
                sp, p = atoms[ia]
                f.write(f"{b}   {sp}   {p[0]:.8f}   {p[1]:.8f}   {p[2]:.8f}   {l}   {mm}   {spin}   "
                        f"{c2w.ORBITAL_NAME.get((l, mm), f'l{l}m{mm}')}\n")
    print(f"written: {tb} (PARAMS_FILE, DFT= S; {_layout}), {out / 'basis_set-SOC'}")
    if a.orbitals:
        c2w.write_orbitals(out / f"{a.name}-SOC_orb.npz", lat, "SOC", out / "basis_set-SOC",
                           c2w.atom_functions(cell, [ia for ia, _, _ in crow], perm, scale))
    if a.rmatrix:
        X, Sa = c2w.position_matrix(cell, list(cells), perm, scale)
        dd, dt = c2w.r_checks(X, Sa, np.array([atoms[ia][1] for ia, _, _ in crow]), lat)
        print(f"r checks: max |<i|r|i> - tau_i| = {dd:.1e} A; max |X_ij(R) - X_ji(-R) - R S_ij(R)| = {dt:.1e} A")
        rfile = out / f"{a.name}-SOC_r.dat"
        c2w.write_rmatrix(rfile, X, 2, Path(a.d12).name)
        print(f"written: {rfile} (BSE_CENTER_FILE)")
    if a.formfactor:
        ffile = out / f"{a.name}-SOC_ff.bin"
        periodic = [bool(np.linalg.norm(v) < 499.0) for v in lat]
        dF, _, _ = c2w.formfactor_file_crystal(str(ffile), cell, perm, scale, S_cr, "SOC", tuple(a.ff_mesh), a.ff_ecut,
                                               a.yes, periodic)
        print(f"written: {ffile} (BSE_FF_FILE; analytic); max |F(R;0) - S(R)| = {dF:.1e} (printed S)")


if __name__ == "__main__":
    main()
    ff_only_finish()
